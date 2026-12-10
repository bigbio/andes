//! Fragment-index voting on the GPU: the same counts and summed intensities as the CPU vote.
//!
//! A thread block owns one (spectrum, 4096-form partition) and walks the spectrum's queries
//! in order, so a form's `f32` intensity sum is added in the CPU's order.

/// One peak (or complement) lookup, with the bin range and tolerance the CPU computed.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct VoteQuery {
    pub mz: f64,
    pub tol_da: f64,
    pub intensity: f32,
    pub first_bin: u32,
    pub last_bin: u32,
    pub pad: u32,
}

/// A form-id span `[lo, hi)` of one precursor mass range and the blocks that cover it.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct VoteSpan {
    pub lo: u32,
    pub hi: u32,
    pub blk_lo: u32,
    pub blk_hi: u32,
}

/// One spectrum's work: its queries and spans, the form-id range they cover and the cut.
pub struct VoteSpectrum<'a> {
    pub queries: &'a [VoteQuery],
    pub spans: &'a [VoteSpan],
    pub id_lo: u32,
    pub id_hi: u32,
    pub min_matched: u16,
}

/// A form with its match count and summed matched intensity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VoteHit {
    pub id: u32,
    pub count: u16,
    pub intensity: f32,
}

/// Borrowed view of the fragment index arrays the vote reads.
pub struct VoteIndexView<'a> {
    pub bin_start: &'a [u64],
    pub block_off: &'a [u32],
    pub ids: &'a [u32],
    pub mzs: &'a [f32],
    pub n_blocks: usize,
}

#[cfg(feature = "cuda")]
pub use device::GpuVoter;

#[cfg(feature = "cuda")]
mod device {
    use std::sync::{Arc, Mutex};

    use cudarc::driver::{
        CudaContext, CudaFunction, CudaSlice, CudaStream, DeviceRepr, LaunchConfig, PushKernelArg,
        ValidAsZeroBits,
    };
    use cudarc::nvrtc::{compile_ptx_with_opts, CompileOptions};

    use super::{VoteHit, VoteIndexView, VoteQuery, VoteSpan, VoteSpectrum};
    use crate::GpuError;

    const SOURCE: &str = include_str!("vote.cu");
    const PART_BITS: u32 = 12;
    const BLOCK_THREADS: u32 = 256;
    const INITIAL_CAP: usize = 1 << 16;

    #[repr(C)]
    #[derive(Clone, Copy)]
    struct Desc {
        query_off: u32,
        n_queries: u32,
        span_off: u32,
        n_spans: u32,
        part_off: u32,
        n_parts: u32,
        id_lo: u32,
        width: u32,
        min_matched: u32,
        pad: u32,
    }

    #[repr(C)]
    #[derive(Clone, Copy, Default)]
    struct RawHit {
        spec: u32,
        id: u32,
        count: u32,
        intensity: f32,
    }

    unsafe impl DeviceRepr for VoteQuery {}
    unsafe impl DeviceRepr for VoteSpan {}
    unsafe impl DeviceRepr for Desc {}
    unsafe impl DeviceRepr for RawHit {}
    unsafe impl ValidAsZeroBits for RawHit {}

    type Loaded = (Arc<CudaStream>, CudaFunction);

    static LOADED: Mutex<Vec<(usize, Loaded)>> = Mutex::new(Vec::new());

    fn kernel_for(ordinal: usize) -> Result<Loaded, GpuError> {
        let mut loaded = LOADED.lock().unwrap_or_else(|e| e.into_inner());
        if let Some((_, l)) = loaded.iter().find(|(o, _)| *o == ordinal) {
            return Ok(l.clone());
        }
        let ctx = CudaContext::new(ordinal)?;
        let stream = ctx.default_stream();
        let ptx = compile_ptx_with_opts(
            SOURCE,
            CompileOptions {
                fmad: Some(false),
                ftz: Some(false),
                ..Default::default()
            },
        )?;
        let module = ctx.load_module(ptx)?;
        let kernel = module
            .load_function("vote_kernel")
            .map_err(|_| GpuError::MissingKernel("vote_kernel"))?;
        loaded.push((ordinal, (stream.clone(), kernel.clone())));
        Ok((stream, kernel))
    }

    /// A fragment index resident on the GPU, ready to vote batches of spectra.
    pub struct GpuVoter {
        stream: Arc<CudaStream>,
        kernel: CudaFunction,
        bin_start: CudaSlice<u64>,
        block_off: CudaSlice<u32>,
        ids: CudaSlice<u32>,
        mzs: CudaSlice<f32>,
        row_len: u32,
    }

    impl GpuVoter {
        /// Loads the kernel (compiled once per process and device) and uploads the index
        /// arrays to device `ordinal`.
        pub fn new(ordinal: usize, index: &VoteIndexView<'_>) -> Result<Self, GpuError> {
            let (stream, kernel) = kernel_for(ordinal)?;
            Ok(Self {
                bin_start: stream.clone_htod(index.bin_start)?,
                block_off: stream.clone_htod(index.block_off)?,
                ids: stream.clone_htod(index.ids)?,
                mzs: stream.clone_htod(index.mzs)?,
                row_len: (index.n_blocks + 1) as u32,
                stream,
                kernel,
            })
        }

        /// Votes every spectrum of the batch and returns its hits sorted by form id.
        pub fn vote_batch(
            &self,
            spectra: &[VoteSpectrum<'_>],
        ) -> Result<Vec<Vec<VoteHit>>, GpuError> {
            let mut queries = Vec::new();
            let mut spans = Vec::new();
            let mut part_ids = Vec::new();
            let mut descs = Vec::with_capacity(spectra.len());
            let mut max_parts = 0u32;
            for s in spectra {
                let width = s.id_hi.saturating_sub(s.id_lo);
                let parts = overlapping_parts(s.spans, s.id_lo, s.id_hi);
                descs.push(Desc {
                    query_off: queries.len() as u32,
                    n_queries: s.queries.len() as u32,
                    span_off: spans.len() as u32,
                    n_spans: s.spans.len() as u32,
                    part_off: part_ids.len() as u32,
                    n_parts: parts.len() as u32,
                    id_lo: s.id_lo,
                    width,
                    min_matched: u32::from(s.min_matched),
                    pad: 0,
                });
                queries.extend_from_slice(s.queries);
                spans.extend_from_slice(s.spans);
                max_parts = max_parts.max(parts.len() as u32);
                part_ids.extend(parts);
            }
            if spectra.is_empty() {
                return Ok(Vec::new());
            }
            if max_parts == 0 {
                return Ok(vec![Vec::new(); spectra.len()]);
            }
            let d_descs = self.stream.clone_htod(&descs)?;
            let d_queries = self.stream.clone_htod(&queries)?;
            let d_spans = self.stream.clone_htod(&spans)?;
            let d_parts = self.stream.clone_htod(&part_ids)?;
            let cfg = LaunchConfig {
                grid_dim: (max_parts, spectra.len() as u32, 1),
                block_dim: (BLOCK_THREADS, 1, 1),
                shared_mem_bytes: 0,
            };
            let mut cap = spectra.len().saturating_mul(1024).max(INITIAL_CAP);
            loop {
                let mut out = self.stream.alloc_zeros::<RawHit>(cap)?;
                let mut out_n = self.stream.alloc_zeros::<u32>(1)?;
                let cap_arg = cap as u32;
                let mut args = self.stream.launch_builder(&self.kernel);
                args.arg(&self.bin_start)
                    .arg(&self.block_off)
                    .arg(&self.ids)
                    .arg(&self.mzs)
                    .arg(&self.row_len)
                    .arg(&d_descs)
                    .arg(&d_queries)
                    .arg(&d_spans)
                    .arg(&d_parts)
                    .arg(&mut out)
                    .arg(&mut out_n)
                    .arg(&cap_arg);
                unsafe { args.launch(cfg) }?;
                let total = self.stream.clone_dtoh(&out_n)?[0] as usize;
                if total > cap {
                    cap = total;
                    continue;
                }
                let raw = self.stream.clone_dtoh(&out)?;
                let mut result = vec![Vec::new(); spectra.len()];
                for h in &raw[..total] {
                    result[h.spec as usize].push(VoteHit {
                        id: h.id,
                        count: h.count as u16,
                        intensity: h.intensity,
                    });
                }
                for hits in &mut result {
                    hits.sort_unstable_by_key(|h| h.id);
                }
                return Ok(result);
            }
        }
    }

    /// Partition offsets from `id_lo` that intersect `[id_lo, id_hi)` and a span.
    ///
    /// Charge windows are narrow and far apart, so the dense range `id_hi - id_lo` is mostly
    /// empty. The kernel launches one block per entry of this list.
    fn overlapping_parts(spans: &[super::VoteSpan], id_lo: u32, id_hi: u32) -> Vec<u32> {
        let mut parts = Vec::new();
        if id_lo >= id_hi {
            return parts;
        }
        for sp in spans {
            let lo = sp.lo.max(id_lo);
            let hi = sp.hi.min(id_hi);
            if lo >= hi {
                continue;
            }
            let first = (lo - id_lo) >> PART_BITS;
            let last = (hi - id_lo - 1) >> PART_BITS;
            for part in first..=last {
                parts.push(part);
            }
        }
        parts.sort_unstable();
        parts.dedup();
        parts
    }
}
