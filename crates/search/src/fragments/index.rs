use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::candidates::records::IndexRecord;
use crate::candidates::{
    expand_base_record_bounded, for_each_record_form_masses_bounded, record_may_have_forms_in,
    BaseRecordKey, Candidate, FormWalkTables,
};
use crate::index::SearchIndex;
use crate::params::SearchParams;
use crate::precursor::calibration::adjusted_observed_neutral_mass;
use model::mass::{H2O, ISOTOPE, PROTON};
use model::spectrum::Spectrum;
use model::tolerance::Tolerance;

struct GroupPass1 {
    forms: Vec<(f64, u32, u32)>,
    forms_per_record: Vec<u32>,
    counts: Vec<u32>,
}

/// The per-thread buffers of [`ChunkFragmentIndex::vote`]: one partition's counts, the
/// matches in vote order, the same matches grouped by partition, and the partition ends.
struct VoteBuffers {
    counts: Vec<(u16, f32)>,
    pairs: Vec<(u32, f32)>,
    grouped: Vec<(u32, f32)>,
    ends: Vec<usize>,
    queries: Vec<gpu::VoteQuery>,
    spans: Vec<gpu::VoteSpan>,
}

/// log2 of the form ids per vote partition: a partition's counts (8 bytes per form) fill
/// 32 KiB, so they stay in the L1 data cache while its matches are summed.
const VOTE_PARTITION_BITS: u32 = 12;

/// One spectrum's raw vote: form id, match count, summed matched intensity.
pub(crate) struct SpectrumVote {
    pub hits: Vec<(u32, u16, f32)>,
}

/// One spectrum's CUDA vote: the queries and spans [`ChunkFragmentIndex::fill_vote`] wrote.
#[cfg(feature = "cuda")]
pub(crate) struct VotePlan {
    queries: Vec<gpu::VoteQuery>,
    spans: Vec<gpu::VoteSpan>,
    id_lo: u32,
    id_hi: u32,
    min_matched: u16,
}

#[cfg(feature = "cuda")]
impl VotePlan {
    pub(crate) fn empty() -> Self {
        Self {
            queries: Vec::new(),
            spans: Vec::new(),
            id_lo: 0,
            id_hi: 0,
            min_matched: 1,
        }
    }
}

thread_local! {
    static VOTE_BUF: std::cell::RefCell<VoteBuffers> = const {
        std::cell::RefCell::new(VoteBuffers {
            counts: Vec::new(),
            pairs: Vec::new(),
            grouped: Vec::new(),
            ends: Vec::new(),
            queries: Vec::new(),
            spans: Vec::new(),
        })
    };
}

pub struct ChunkFragmentIndex {
    records: Vec<IndexRecord>,
    tables: FormWalkTables,
    mass_lo: f64,
    mass_hi: f64,
    form_record: Vec<u32>,
    form_k: Vec<u32>,
    form_mass: Vec<f64>,
    bin_width: f64,
    bin_start: Vec<u64>,
    ids: Vec<u32>,
    mzs: Vec<f32>,
    n_blocks: usize,
    block_first_id: Vec<u32>,
    block_off: Vec<u32>,
    form_rt_min: Vec<std::sync::OnceLock<f32>>,
    rt_sigma_min: f64,
    #[cfg(feature = "cuda")]
    voter: Option<std::sync::Mutex<gpu::GpuVoter>>,
}

/// CUDA device `--gpu` votes on: the default device.
pub const GPU_ORDINAL: usize = 0;

/// What a query needs to compute a form's calibrated RT on first use: the andes-rt model, the
/// search's cache of its raw predictions and the run's prior.
pub struct FormRtSource<'a> {
    pub db: &'a SearchIndex,
    pub params: &'a SearchParams,
    pub model: &'a crate::dia::FormRtModel,
    pub cache: &'a crate::dia::FormRtCache,
    pub prior: &'a crate::dia::DiaRtPrior,
}

/// Mean ion entries per (bin, form-id block) cell; sets the block granularity a query's
/// form-id range is cut to inside each bin.
const ENTRIES_PER_CELL: usize = 4;
/// m/z at which one bin is one fragment tolerance wide. Bins are narrower than the tolerance
/// above it, so a peak reads little more than its own tolerance window of ions.
const VOTE_BIN_REF_MZ: f64 = 500.0;

fn by_ions_from_masses(masses: &[f64], out: &mut Vec<f32>) {
    let n = masses.len();
    if n < 2 {
        return;
    }
    let mut prefix = 0.0;
    for m in &masses[..n - 1] {
        prefix += m;
        out.push((prefix + PROTON) as f32);
    }
    let mut suffix = 0.0;
    for m in masses[1..].iter().rev() {
        suffix += m;
        out.push((suffix + H2O + PROTON) as f32);
    }
}

#[inline]
fn neutral_mass(masses: &[f64]) -> f64 {
    masses.iter().sum::<f64>() + H2O
}

impl ChunkFragmentIndex {
    pub fn build(
        records: Vec<IndexRecord>,
        db: &SearchIndex,
        params: &SearchParams,
        fragment_tol: Tolerance,
        mass_lo: f64,
        mass_hi: f64,
    ) -> Self {
        let bin_width = fragment_tol.as_da(VOTE_BIN_REF_MZ).max(0.001);
        let tables = FormWalkTables::new(params);
        let records: Vec<IndexRecord> = records
            .into_par_iter()
            .filter(|rec| record_may_have_forms_in(db, &tables, rec, mass_lo, mass_hi))
            .collect();
        let n_bins = if mass_hi > 0.0 {
            ((mass_hi + PROTON + 1.0) / bin_width) as usize + 2
        } else {
            2
        };

        let n_groups = (rayon::current_num_threads() * 4).clamp(1, records.len().max(1));
        let group_len = records.len().div_ceil(n_groups).max(1);
        let groups: Vec<std::ops::Range<usize>> = (0..records.len())
            .step_by(group_len)
            .map(|a| a..(a + group_len).min(records.len()))
            .collect();

        let pass1: Vec<GroupPass1> = groups
            .par_iter()
            .map(|range| {
                let mut forms: Vec<(f64, u32, u32)> = Vec::new();
                let mut forms_per_record: Vec<u32> = Vec::with_capacity(range.len());
                let mut counts = vec![0u32; n_bins];
                let mut ions: Vec<f32> = Vec::new();
                for r in range.clone() {
                    let before = forms.len();
                    for_each_record_form_masses_bounded(
                        db,
                        params,
                        &tables,
                        &records[r],
                        mass_lo,
                        mass_hi,
                        |k, masses| {
                            forms.push((neutral_mass(masses), r as u32, k as u32));
                            ions.clear();
                            by_ions_from_masses(masses, &mut ions);
                            for &mz in &ions {
                                counts[(mz as f64 / bin_width) as usize] += 1;
                            }
                        },
                    );
                    forms_per_record.push((forms.len() - before) as u32);
                }
                GroupPass1 {
                    forms,
                    forms_per_record,
                    counts,
                }
            })
            .collect();

        let mut cursors: Vec<Vec<u32>> = Vec::with_capacity(pass1.len());
        let mut bin_start = vec![0u64; n_bins + 1];
        let mut running = vec![0u32; n_bins];
        let mut forms_by_group: Vec<Vec<(f64, u32, u32)>> = Vec::with_capacity(pass1.len());
        let mut record_form_start: Vec<u64> = Vec::with_capacity(records.len() + 1);
        record_form_start.push(0);
        for g in pass1 {
            let mut c = g.counts;
            for (slot, run) in c.iter_mut().zip(running.iter_mut()) {
                let n = *slot;
                *slot = *run;
                *run += n;
            }
            cursors.push(c);
            for n in g.forms_per_record {
                let last = *record_form_start.last().unwrap();
                record_form_start.push(last + n as u64);
            }
            forms_by_group.push(g.forms);
        }
        for b in 0..n_bins {
            bin_start[b + 1] = bin_start[b] + running[b] as u64;
        }
        drop(running);
        let n_entries = bin_start[n_bins] as usize;

        let mut all: Vec<(f64, u32, u32)> = forms_by_group.into_iter().flatten().collect();
        all.par_sort_unstable_by(|a, b| {
            a.0.partial_cmp(&b.0)
                .unwrap()
                .then(a.1.cmp(&b.1))
                .then(a.2.cmp(&b.2))
        });
        let n_forms = all.len();
        let form_record: Vec<u32> = all.par_iter().map(|f| f.1).collect();
        let form_k: Vec<u32> = all.par_iter().map(|f| f.2).collect();
        let form_mass: Vec<f64> = all.par_iter().map(|f| f.0).collect();
        let mut form_ids = vec![0u32; n_forms];
        for (id, &(_, r, k)) in all.iter().enumerate() {
            form_ids[(record_form_start[r as usize] + k as u64) as usize] = id as u32;
        }
        drop(all);
        log::debug!(
            target: "fragment-index",
            "chunk window {:.1}-{:.1} Da, {} records, {} forms, {} ion entries, {} bins",
            mass_lo,
            mass_hi,
            records.len(),
            n_forms,
            n_entries,
            n_bins
        );

        let mut entries: Vec<(u32, f32)> = vec![(0, 0.0); n_entries];
        {
            let base = entries.as_mut_ptr() as usize;
            groups
                .par_iter()
                .zip(cursors.into_par_iter())
                .for_each(|(range, mut cursor)| {
                    let mut ions: Vec<f32> = Vec::new();
                    for r in range.clone() {
                        let first = record_form_start[r] as usize;
                        for_each_record_form_masses_bounded(
                            db,
                            params,
                            &tables,
                            &records[r],
                            mass_lo,
                            mass_hi,
                            |k, masses| {
                                let form_id = form_ids[first + k];
                                ions.clear();
                                by_ions_from_masses(masses, &mut ions);
                                for &mz in &ions {
                                    let b = (mz as f64 / bin_width) as usize;
                                    let pos = bin_start[b] as usize + cursor[b] as usize;
                                    cursor[b] += 1;
                                    debug_assert!(pos < bin_start[b + 1] as usize);
                                    // SAFETY: pass 1 counted exactly these ions
                                    unsafe {
                                        (base as *mut (u32, f32)).add(pos).write((form_id, mz));
                                    }
                                }
                            },
                        );
                    }
                });
        }
        let n_blocks = (n_entries / (n_bins * ENTRIES_PER_CELL)).clamp(1, u16::MAX as usize);
        let block_first_id: Vec<u32> = (0..=n_blocks)
            .map(|k| {
                if k == 0 {
                    0
                } else if k == n_blocks {
                    n_forms as u32
                } else {
                    let edge = mass_lo + (mass_hi - mass_lo) * (k as f64) / (n_blocks as f64);
                    form_mass.partition_point(|&m| m < edge) as u32
                }
            })
            .collect();
        let mut block_off = vec![0u32; n_bins * (n_blocks + 1)];
        {
            let starts = &bin_start;
            let first = &block_first_id;
            let base = entries.as_mut_ptr() as usize;
            block_off
                .par_chunks_mut(n_blocks + 1)
                .enumerate()
                .for_each(|(b, offs)| {
                    let (lo, hi) = (starts[b] as usize, starts[b + 1] as usize);
                    // SAFETY: bins are disjoint ranges of `entries`, and no
                    let seg = unsafe {
                        std::slice::from_raw_parts_mut((base as *mut (u32, f32)).add(lo), hi - lo)
                    };
                    sort_bin_by_block(seg, first, offs);
                });
        }
        let mut ids = Vec::with_capacity(entries.len());
        let mut mzs = Vec::with_capacity(entries.len());
        for (id, mz) in entries {
            ids.push(id);
            mzs.push(mz);
        }
        #[cfg(not(feature = "cuda"))]
        if params.gpu {
            panic!("--gpu needs a binary built with --features cuda (device {GPU_ORDINAL})");
        }
        #[cfg(feature = "cuda")]
        let voter = load_voter(params.gpu, &bin_start, &block_off, &ids, &mzs, n_blocks);
        Self {
            records,
            tables,
            mass_lo,
            mass_hi,
            form_record,
            form_k,
            form_mass,
            bin_width,
            bin_start,
            ids,
            mzs,
            n_blocks,
            block_first_id,
            block_off,
            form_rt_min: Vec::new(),
            rt_sigma_min: f64::NAN,
            #[cfg(feature = "cuda")]
            voter,
        }
    }

    /// The arrays the fragment-index vote reads, on the host.
    pub fn vote_index(&self) -> gpu::VoteIndexView<'_> {
        gpu::VoteIndexView {
            bin_start: &self.bin_start,
            block_off: &self.block_off,
            ids: &self.ids,
            mzs: &self.mzs,
            n_blocks: self.n_blocks,
        }
    }

    /// Makes the DIA queries rank the vote cut with the RT term of [`crate::dia`]: a
    /// form's calibrated RT (minutes), predicted from its own sequence and mapped by the prior
    /// of the query's [`FormRtSource`], is computed the first time a query ranks the form.
    /// Forms the model cannot encode get NaN and the capped penalty.
    pub fn enable_rt(&mut self, prior: &crate::dia::DiaRtPrior) {
        self.form_rt_min = (0..self.form_mass.len())
            .map(|_| std::sync::OnceLock::new())
            .collect();
        self.rt_sigma_min = prior.sigma_min();
    }

    /// The calibrated RT (minutes) of form `id`.
    fn form_rt(&self, id: u32, rt: &FormRtSource<'_>) -> f32 {
        *self.form_rt_min[id as usize].get_or_init(|| {
            let cands = expand_base_record_bounded(
                rt.db,
                rt.params,
                &self.tables,
                &self.records[self.form_record[id as usize] as usize],
                self.mass_lo,
                self.mass_hi,
                &[self.form_k[id as usize]],
            );
            let raw = cands
                .first()
                .map_or(f32::NAN, |c| rt.cache.get_or_predict(&c.peptide, rt.model));
            rt.prior.apply(f64::from(raw)) as f32
        })
    }

    /// Rank key of the RT-aware vote cut for one form at scan RT `scan_rt_min`.
    #[inline]
    fn rt_key(&self, id: u32, votes: u16, scan_rt_min: f64, rt: &FormRtSource<'_>) -> f64 {
        let pred = f64::from(self.form_rt(id, rt));
        f64::from(votes) + crate::dia::rt_penalty(scan_rt_min - pred, self.rt_sigma_min)
    }

    pub fn n_forms(&self) -> usize {
        self.form_mass.len()
    }

    /// Forms from the fragment-ion vote. Queries and spans come from [`Self::fill_vote`],
    /// the same windows the CUDA vote uses.
    #[allow(clippy::too_many_arguments)]
    pub fn query(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
    ) -> Vec<(u32, u16)> {
        self.query_where(
            spec,
            charges,
            params,
            fragment_tol,
            top_k,
            min_matched,
            vote_peaks,
            &|_| true,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn query_where(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
        keep: &dyn Fn(f64) -> bool,
        rt: Option<&FormRtSource<'_>>,
    ) -> Vec<(u32, u16)> {
        self.query_precomputed(
            spec,
            charges,
            params,
            fragment_tol,
            top_k,
            min_matched,
            vote_peaks,
            keep,
            rt,
            None,
        )
    }

    /// [`Self::query_where`] using a vote already computed for this spectrum. `precomputed` is
    /// the `(form id, matches, summed intensity)` list [`Self::vote`] would return.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn query_precomputed(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
        keep: &dyn Fn(f64) -> bool,
        rt: Option<&FormRtSource<'_>>,
        precomputed: Option<&SpectrumVote>,
    ) -> Vec<(u32, u16)> {
        let Some(windows) = vote_context(spec, charges, params) else {
            return Vec::new();
        };
        let mut sel = if let Some(vote) = precomputed {
            vote.hits.clone()
        } else {
            self.vote(
                spec,
                &windows.ranges,
                fragment_tol,
                min_matched,
                vote_peaks,
                &windows.complements,
            )
        };
        match (
            spec.rt_seconds
                .filter(|t| params.dia && t.is_finite() && !self.form_rt_min.is_empty()),
            rt,
        ) {
            (Some(t), Some(rt)) => {
                let scan_rt_min = t / SECS_PER_MIN;
                select_top_k_kept_by(
                    &mut sel,
                    top_k,
                    |id| keep(self.form_mass[id as usize]),
                    |id, v| self.rt_key(id, v, scan_rt_min, rt),
                );
            }
            _ => {
                sel.retain(|&(id, _, _)| keep(self.form_mass[id as usize]));
                select_top_k(&mut sel, top_k)
            }
        }
        sel.into_iter().map(|(id, v, _)| (id, v)).collect()
    }

    /// The queries and spans [`Self::query_where`] would vote for this spectrum.
    #[cfg(feature = "cuda")]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn plan_for(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        vote_peaks: usize,
        min_matched: u16,
    ) -> VotePlan {
        let Some(windows) = vote_context(spec, charges, params) else {
            return VotePlan::empty();
        };
        let mut queries = Vec::new();
        let mut spans = Vec::new();
        let Some((id_lo, id_hi)) = self.fill_vote(
            spec,
            &windows.ranges,
            fragment_tol,
            vote_peaks,
            &windows.complements,
            &mut queries,
            &mut spans,
        ) else {
            return VotePlan::empty();
        };
        VotePlan {
            queries,
            spans,
            id_lo,
            id_hi,
            min_matched,
        }
    }

    /// One device launch for every plan. Empty plans contribute an empty hit list.
    #[cfg(feature = "cuda")]
    pub(crate) fn vote_plans(&self, plans: &[VotePlan]) -> Vec<SpectrumVote> {
        let Some(voter) = &self.voter else {
            return (0..plans.len())
                .map(|_| SpectrumVote { hits: Vec::new() })
                .collect();
        };
        let spectra: Vec<gpu::VoteSpectrum<'_>> = plans
            .iter()
            .map(|plan| gpu::VoteSpectrum {
                queries: &plan.queries,
                spans: &plan.spans,
                id_lo: plan.id_lo,
                id_hi: plan.id_hi,
                min_matched: plan.min_matched,
            })
            .collect();
        let guard = voter.lock().unwrap_or_else(|err| err.into_inner());
        match guard.vote_batch(&spectra) {
            Ok(all) => all
                .into_iter()
                .map(|hits| SpectrumVote {
                    hits: hits
                        .into_iter()
                        .map(|hit| (hit.id, hit.count, hit.intensity))
                        .collect(),
                })
                .collect(),
            Err(err) => gpu_stop(err),
        }
    }

    #[cfg(feature = "cuda")]
    pub(crate) fn on_gpu(&self) -> bool {
        self.voter.is_some()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn query_mass_range(
        &self,
        spec: &Spectrum,
        lo: f64,
        hi: f64,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
    ) -> Vec<(u32, u16)> {
        if lo > hi {
            return Vec::new();
        }
        let mut sel = self.vote(
            spec,
            &[(lo, hi)],
            fragment_tol,
            min_matched,
            vote_peaks,
            &[],
        );
        select_top_k(&mut sel, top_k);
        sel.into_iter().map(|(id, v, _)| (id, v)).collect()
    }

    pub fn form_mass(&self, id: u32) -> f64 {
        self.form_mass[id as usize]
    }

    #[allow(clippy::too_many_arguments)]
    /// Counts, for every form whose mass lies in one of `mass_ranges` (sorted, disjoint), the
    /// peaks of `spec` that match one of its b/y ions, and returns the forms with at least
    /// `min_matched` matches as `(form id, matches, summed matched intensity)`.
    ///
    /// The queries and spans are [`Self::fill_vote`], shared with the CUDA vote.
    fn vote(
        &self,
        spec: &Spectrum,
        mass_ranges: &[(f64, f64)],
        fragment_tol: Tolerance,
        min_matched: u16,
        vote_peaks: usize,
        complement_masses: &[f64],
    ) -> Vec<(u32, u16, f32)> {
        VOTE_BUF.with(|cell| {
            let mut buf = cell.borrow_mut();
            let VoteBuffers {
                counts,
                pairs,
                grouped,
                ends,
                queries,
                spans,
            } = &mut *buf;
            let Some((id_lo, id_hi)) = self.fill_vote(
                spec,
                mass_ranges,
                fragment_tol,
                vote_peaks,
                complement_masses,
                queries,
                spans,
            ) else {
                return Vec::new();
            };
            #[cfg(feature = "cuda")]
            if let Some(voter) = &self.voter {
                return vote_on_gpu(voter, queries, spans, id_lo, id_hi, min_matched);
            }
            self.accumulate(
                queries,
                spans,
                id_lo,
                id_hi,
                min_matched,
                counts,
                pairs,
                grouped,
                ends,
            )
        })
    }

    /// Writes the queries and spans [`Self::vote`] walks, in that order, and returns the
    /// form-id window `[id_lo, id_hi)` when at least one span is non-empty.
    ///
    /// `queries` and `spans` are cleared first. A complement whose m/z falls past the last bin
    /// is left out, as the CPU walk skips it.
    #[allow(clippy::too_many_arguments)]
    pub fn fill_vote(
        &self,
        spec: &Spectrum,
        mass_ranges: &[(f64, f64)],
        fragment_tol: Tolerance,
        vote_peaks: usize,
        complement_masses: &[f64],
        queries: &mut Vec<gpu::VoteQuery>,
        spans: &mut Vec<gpu::VoteSpan>,
    ) -> Option<(u32, u32)> {
        queries.clear();
        spans.clear();
        let n_bins = self.bin_start.len() - 1;
        for &(lo, hi) in mass_ranges {
            let a = self.form_mass.partition_point(|&m| m < lo) as u32;
            let b = self.form_mass.partition_point(|&m| m <= hi) as u32;
            if a >= b {
                continue;
            }
            spans.push(gpu::VoteSpan {
                lo: a,
                hi: b,
                blk_lo: self.block_of(a) as u32,
                blk_hi: self.block_of(b - 1) as u32,
            });
        }
        let (id_lo, id_hi) = match (spans.first(), spans.last()) {
            (Some(first), Some(last)) => (first.lo, last.hi),
            _ => return None,
        };
        let floor = vote_intensity_floor(&spec.peaks, vote_peaks);
        for &(mz, intensity) in &spec.peaks {
            if intensity < floor {
                continue;
            }
            self.push_query(queries, mz, intensity, fragment_tol, n_bins, false);
        }
        for &base in complement_masses {
            for &(mz, intensity) in &spec.peaks {
                if intensity < floor {
                    continue;
                }
                let q = base + 2.0 * PROTON - mz;
                if q <= 0.0 {
                    continue;
                }
                self.push_query(queries, q, intensity, fragment_tol, n_bins, true);
            }
        }
        Some((id_lo, id_hi))
    }

    fn block_of(&self, id: u32) -> usize {
        self.block_first_id.partition_point(|&f| f <= id) - 1
    }

    fn push_query(
        &self,
        queries: &mut Vec<gpu::VoteQuery>,
        mz: f64,
        intensity: f32,
        fragment_tol: Tolerance,
        n_bins: usize,
        clip: bool,
    ) {
        let tol_da = fragment_tol.as_da(mz);
        let Some((first_bin, last_bin)) = vote_bins(mz, tol_da, self.bin_width, n_bins, clip)
        else {
            return;
        };
        queries.push(gpu::VoteQuery {
            mz,
            tol_da,
            intensity,
            first_bin,
            last_bin,
            pad: 0,
        });
    }

    #[allow(clippy::too_many_arguments)]
    fn accumulate(
        &self,
        queries: &[gpu::VoteQuery],
        spans: &[gpu::VoteSpan],
        id_lo: u32,
        id_hi: u32,
        min_matched: u16,
        counts: &mut Vec<(u16, f32)>,
        pairs: &mut Vec<(u32, f32)>,
        grouped: &mut Vec<(u32, f32)>,
        ends: &mut Vec<usize>,
    ) -> Vec<(u32, u16, f32)> {
        let width = (id_hi - id_lo) as usize;
        let row_len = self.n_blocks + 1;
        let part_len = 1usize << VOTE_PARTITION_BITS;
        if counts.len() < part_len {
            counts.resize(part_len, (0, 0.0));
        }
        pairs.clear();
        for q in queries {
            for bb in q.first_bin as usize..=q.last_bin as usize {
                let base = self.bin_start[bb] as usize;
                let row = &self.block_off[bb * row_len..(bb + 1) * row_len];
                for sp in spans {
                    let seg_lo = base + row[sp.blk_lo as usize] as usize;
                    let seg_hi = base + row[sp.blk_hi as usize + 1] as usize;
                    for s in seg_lo..seg_hi {
                        let id = self.ids[s];
                        if id < sp.lo {
                            continue;
                        }
                        if id >= sp.hi {
                            break;
                        }
                        if (f64::from(self.mzs[s]) - q.mz).abs() <= q.tol_da {
                            pairs.push((id - id_lo, q.intensity));
                        }
                    }
                }
            }
        }
        let n_parts = (width >> VOTE_PARTITION_BITS) + 1;
        ends.clear();
        let src: &[(u32, f32)] = if n_parts == 1 {
            ends.push(pairs.len());
            pairs
        } else {
            ends.resize(n_parts, 0);
            for &(rel, _) in pairs.iter() {
                ends[(rel >> VOTE_PARTITION_BITS) as usize] += 1;
            }
            let mut at = 0;
            for e in ends.iter_mut() {
                let n = *e;
                *e = at;
                at += n;
            }
            grouped.clear();
            grouped.resize(pairs.len(), (0, 0.0));
            for &p in pairs.iter() {
                let slot = &mut ends[(p.0 >> VOTE_PARTITION_BITS) as usize];
                grouped[*slot] = p;
                *slot += 1;
            }
            grouped
        };
        let mask = (part_len - 1) as u32;
        let mut sel = Vec::new();
        let mut lo = 0;
        for &hi in ends.iter() {
            let part = &src[lo..hi];
            lo = hi;
            for &(rel, intensity) in part {
                let slot = &mut counts[(rel & mask) as usize];
                slot.0 += 1;
                slot.1 += intensity;
            }
            for &(rel, _) in part {
                let slot = &mut counts[(rel & mask) as usize];
                if slot.0 == 0 {
                    continue;
                }
                if slot.0 >= min_matched {
                    sel.push((id_lo + rel, slot.0, slot.1));
                }
                *slot = (0, 0.0);
            }
        }
        sel
    }

    pub fn materialise(
        &self,
        selected: &[(u32, u16)],
        db: &SearchIndex,
        params: &SearchParams,
        _cache: Option<&FxHashMap<BaseRecordKey, Vec<Candidate>>>,
        relabel: &dyn Fn(&mut [Candidate]),
    ) -> Vec<Candidate> {
        let mut by_record: Vec<(u32, u32)> = selected
            .iter()
            .map(|&(f, _)| (self.form_record[f as usize], self.form_k[f as usize]))
            .collect();
        by_record.sort_unstable();
        let mut out = Vec::with_capacity(by_record.len());
        let mut ks: Vec<u32> = Vec::new();
        let mut i = 0;
        while i < by_record.len() {
            let r = by_record[i].0;
            let mut j = i;
            while j < by_record.len() && by_record[j].0 == r {
                j += 1;
            }
            ks.clear();
            ks.extend(by_record[i..j].iter().map(|&(_, k)| k));
            let rec = &self.records[r as usize];
            let mut forms = expand_base_record_bounded(
                db,
                params,
                &self.tables,
                rec,
                self.mass_lo,
                self.mass_hi,
                &ks,
            );
            relabel(&mut forms);
            out.extend(forms);
            i = j;
        }
        out
    }
}

/// Opens CUDA device `ordinal`. The search command calls this before a `--gpu` run.
#[cfg(feature = "cuda")]
pub fn open_gpu(ordinal: usize) -> Result<(), gpu::GpuError> {
    gpu::open_device(ordinal)
}

/// The search command opens the device before an index is built, so a failure here is an
/// upload or launch error with no `Result` path through the chunk scorer.
#[cfg(feature = "cuda")]
fn gpu_stop(err: gpu::GpuError) -> ! {
    panic!("--gpu: {err}");
}

#[cfg(feature = "cuda")]
fn load_voter(
    enabled: bool,
    bin_start: &[u64],
    block_off: &[u32],
    ids: &[u32],
    mzs: &[f32],
    n_blocks: usize,
) -> Option<std::sync::Mutex<gpu::GpuVoter>> {
    if !enabled {
        return None;
    }
    let view = gpu::VoteIndexView {
        bin_start,
        block_off,
        ids,
        mzs,
        n_blocks,
    };
    match gpu::GpuVoter::new(GPU_ORDINAL, &view) {
        Ok(voter) => Some(std::sync::Mutex::new(voter)),
        Err(err) => gpu_stop(err),
    }
}

#[cfg(feature = "cuda")]
fn vote_on_gpu(
    voter: &std::sync::Mutex<gpu::GpuVoter>,
    queries: &[gpu::VoteQuery],
    spans: &[gpu::VoteSpan],
    id_lo: u32,
    id_hi: u32,
    min_matched: u16,
) -> Vec<(u32, u16, f32)> {
    let guard = voter.lock().unwrap_or_else(|err| err.into_inner());
    let spectrum = gpu::VoteSpectrum {
        queries,
        spans,
        id_lo,
        id_hi,
        min_matched,
    };
    match guard.vote_batch(std::slice::from_ref(&spectrum)) {
        Ok(mut hits) => hits
            .pop()
            .unwrap_or_default()
            .into_iter()
            .map(|hit| (hit.id, hit.count, hit.intensity))
            .collect(),
        Err(err) => gpu_stop(err),
    }
}

/// Bins a peak (or complement) votes in. `None` when `clip` and the m/z is past the last bin,
/// or when the window is empty.
fn vote_bins(
    mz: f64,
    tol_da: f64,
    bin_width: f64,
    n_bins: usize,
    clip: bool,
) -> Option<(u32, u32)> {
    let b = (mz / bin_width) as usize;
    if clip && b >= n_bins {
        return None;
    }
    let span = ((tol_da / bin_width).ceil() as usize).max(1);
    let first = (((mz - tol_da - VOTE_BIN_MARGIN_DA).max(0.0) / bin_width) as usize)
        .max(b.saturating_sub(span));
    let last = (((mz + tol_da + VOTE_BIN_MARGIN_DA) / bin_width) as usize)
        .min(b + span)
        .min(n_bins - 1);
    (first <= last).then_some((first as u32, last as u32))
}

/// Precursor mass ranges and open-search complement masses [`ChunkFragmentIndex::query_where`]
/// votes. `None` when no charge produces a window.
struct VoteWindows {
    ranges: smallvec::SmallVec<[(f64, f64); 16]>,
    complements: Vec<f64>,
}

fn vote_context(spec: &Spectrum, charges: &[u8], params: &SearchParams) -> Option<VoteWindows> {
    let shift_ppm = params.precursor_mass_shift_ppm;
    let mut exact: smallvec::SmallVec<[(f64, f64); 16]> = smallvec::SmallVec::new();
    for &z in charges {
        if params.dia {
            let (w_lo, w_hi) = crate::precursor::matching::dia_neutral_window(
                spec,
                z,
                &params.precursor_tolerance,
                params.chimeric_isolation_halfwidth_da,
                shift_ppm,
            );
            exact.push((
                w_lo - PRECURSOR_GATE_MARGIN_DA,
                w_hi + PRECURSOR_GATE_MARGIN_DA,
            ));
            continue;
        }
        let zf = z as f64;
        let obs = adjusted_observed_neutral_mass(spec.precursor_mz * zf - zf * PROTON, shift_ppm);
        for o in params.isotope_error_range.clone() {
            let c = obs - (o as f64) * ISOTOPE;
            let (w_lo, w_hi) = (
                c - params.precursor_tolerance.left.as_da(c),
                c + params.precursor_tolerance.right.as_da(c),
            );
            exact.push((
                w_lo - PRECURSOR_GATE_MARGIN_DA,
                w_hi + PRECURSOR_GATE_MARGIN_DA,
            ));
        }
    }
    if exact.is_empty() {
        return None;
    }
    let complement_masses = match (params.open_search.is_some(), charges.len()) {
        (true, 1) => {
            let z = f64::from(charges[0]);
            let obs = adjusted_observed_neutral_mass(spec.precursor_mz * z - z * PROTON, shift_ppm);
            vec![obs]
        }
        _ => Vec::new(),
    };
    Some(VoteWindows {
        ranges: merged_ranges(&exact),
        complements: complement_masses,
    })
}

/// `ranges` sorted by start, with overlapping or touching ranges merged.
fn merged_ranges(ranges: &[(f64, f64)]) -> smallvec::SmallVec<[(f64, f64); 16]> {
    let mut v: smallvec::SmallVec<[(f64, f64); 16]> = ranges.iter().copied().collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: smallvec::SmallVec<[(f64, f64); 16]> = smallvec::SmallVec::new();
    for (a, b) in v {
        match out.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

const PRECURSOR_GATE_MARGIN_DA: f64 = 1e-6;
/// Slack (Da) on the fragment tolerance when choosing the bins a peak votes in: far above the
/// rounding of the bin arithmetic, far below a bin, so no bin that holds a matching ion is
/// skipped.
const VOTE_BIN_MARGIN_DA: f64 = 1e-6;
const SECS_PER_MIN: f64 = 60.0;

fn sort_bin_by_block(seg: &mut [(u32, f32)], block_first_id: &[u32], offs: &mut [u32]) {
    seg.sort_unstable_by_key(|e| e.0);
    let n_blocks = offs.len() - 1;
    let mut i = 0usize;
    for k in 0..n_blocks {
        while i < seg.len() && seg[i].0 < block_first_id[k] {
            i += 1;
        }
        offs[k] = i as u32;
    }
    offs[n_blocks] = seg.len() as u32;
}

pub fn index_order_mass(s: &Spectrum) -> f64 {
    let z = s.precursor_charge.filter(|z| *z > 0).unwrap_or(2) as f64;
    s.precursor_mz * z
}

pub const INDEX_CHUNK_SIZE: usize = 20_000;

pub fn index_chunk_len<T>(rest: &[T], mass: impl Fn(&T) -> f64, span_da: f64) -> usize {
    let Some(head) = rest.first() else {
        return 0;
    };
    let first = mass(head);
    let mut take = 1;
    while take < rest.len() && take < INDEX_CHUNK_SIZE && mass(&rest[take]) - first <= span_da {
        take += 1;
    }
    take
}

pub fn covers_activation(activation: model::activation::ActivationMethod) -> bool {
    use model::activation::ActivationMethod;
    matches!(
        activation,
        ActivationMethod::CID
            | ActivationMethod::HCD
            | ActivationMethod::PQD
            | ActivationMethod::EThcD
    )
}

pub fn is_high_resolution(fragment_tol: Tolerance) -> bool {
    match fragment_tol {
        Tolerance::Ppm(_) => true,
        Tolerance::Da(d) => d <= 0.05,
    }
}

pub fn vote_peaks_for(fragment_tol: Tolerance) -> usize {
    if is_high_resolution(fragment_tol) {
        0
    } else {
        crate::params::FRAGMENT_INDEX_LOWRES_VOTE_PEAKS
    }
}

pub(crate) fn vote_intensity_floor(peaks: &[(f64, f32)], vote_peaks: usize) -> f32 {
    if vote_peaks == 0 || peaks.len() <= vote_peaks {
        return 0.0;
    }
    let mut intensities: Vec<f32> = peaks.iter().map(|p| p.1).collect();
    let (_, nth, _) = intensities.select_nth_unstable_by(vote_peaks - 1, |a, b| b.total_cmp(a));
    *nth
}

pub(crate) fn select_top_k(sel: &mut Vec<(u32, u16, f32)>, top_k: usize) {
    let order = |a: &(u32, u16, f32), b: &(u32, u16, f32)| {
        b.1.cmp(&a.1)
            .then_with(|| b.2.total_cmp(&a.2))
            .then_with(|| a.0.cmp(&b.0))
    };
    if top_k == 0 {
        sel.clear();
        return;
    }
    if sel.len() > top_k {
        sel.select_nth_unstable_by(top_k - 1, order);
        sel.truncate(top_k);
    }
    sel.sort_unstable_by(order);
}

/// Keeps the `top_k` forms with the highest `key(form, votes)`, the vote intensity breaking
/// ties and then the lower form id, sorted best first.
#[cfg(test)]
pub(crate) fn select_top_k_by(
    sel: &mut Vec<(u32, u16, f32)>,
    top_k: usize,
    key: impl Fn(u32, u16) -> f64,
) {
    if top_k == 0 {
        sel.clear();
        return;
    }
    let mut keyed: Vec<(f64, (u32, u16, f32))> = sel.iter().map(|&e| (key(e.0, e.1), e)).collect();
    let order = |a: &(f64, (u32, u16, f32)), b: &(f64, (u32, u16, f32))| {
        b.0.total_cmp(&a.0)
            .then_with(|| b.1 .2.total_cmp(&a.1 .2))
            .then_with(|| a.1 .0.cmp(&b.1 .0))
    };
    if keyed.len() > top_k {
        keyed.select_nth_unstable_by(top_k - 1, order);
        keyed.truncate(top_k);
    }
    keyed.sort_unstable_by(order);
    sel.clear();
    sel.extend(keyed.into_iter().map(|(_, e)| e));
}

/// A form ranked by the vote cut's order: higher key, then higher vote intensity, then lower id.
#[derive(Clone, Copy)]
struct Ranked(f64, (u32, u16, f32));

impl Ranked {
    fn order(&self, other: &Self) -> std::cmp::Ordering {
        self.0
            .total_cmp(&other.0)
            .then_with(|| self.1 .2.total_cmp(&other.1 .2))
            .then_with(|| other.1 .0.cmp(&self.1 .0))
    }
}

impl PartialEq for Ranked {
    fn eq(&self, other: &Self) -> bool {
        self.order(other).is_eq()
    }
}
impl Eq for Ranked {}
impl PartialOrd for Ranked {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Ranked {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.order(other)
    }
}

/// The result of `sel.retain(keep)` followed by [`select_top_k_by`]`(sel, top_k, key)`, for a
/// `key(form, votes)` that is never above `votes`: forms are visited by descending votes and
/// the visit stops once no later form can enter the top `top_k`, so `keep` and `key` run only
/// for the forms that could.
pub(crate) fn select_top_k_kept_by(
    sel: &mut Vec<(u32, u16, f32)>,
    top_k: usize,
    keep: impl Fn(u32) -> bool,
    key: impl Fn(u32, u16) -> f64,
) {
    if top_k == 0 {
        sel.clear();
        return;
    }
    sel.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let mut best: std::collections::BinaryHeap<std::cmp::Reverse<Ranked>> =
        std::collections::BinaryHeap::with_capacity(top_k + 1);
    for &e in sel.iter() {
        if let Some(worst) = best.peek().filter(|_| best.len() == top_k) {
            if f64::from(e.1) < worst.0 .0 {
                break;
            }
        }
        if !keep(e.0) {
            continue;
        }
        let r = Ranked(key(e.0, e.1), e);
        if best.len() < top_k {
            best.push(std::cmp::Reverse(r));
        } else if best.peek().is_some_and(|w| r > w.0) {
            best.pop();
            best.push(std::cmp::Reverse(r));
        }
    }
    let mut kept: Vec<Ranked> = best.into_iter().map(|r| r.0).collect();
    kept.sort_unstable_by(|a, b| b.cmp(a));
    sel.clear();
    sel.extend(kept.into_iter().map(|r| r.1));
}

#[cfg(test)]
mod select_top_k_tests {
    use super::{select_top_k, select_top_k_by, select_top_k_kept_by};

    #[test]
    fn the_bounded_cut_equals_filter_then_keyed_cut() {
        let mut x = 12345u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for round in 0..200 {
            let n = (next() % 300) as usize;
            let base: Vec<(u32, u16, f32)> = (0..n)
                .map(|i| {
                    (
                        i as u32 * 7 % 1009,
                        (next() % 12) as u16 + 3,
                        (next() % 50) as f32,
                    )
                })
                .collect();
            let pen = |id: u32| -((id % 13) as f64) * 0.75;
            let keep = |id: u32| id % 5 != 0;
            for k in [0usize, 1, 5, 40, 100, 400] {
                let mut a = base.clone();
                a.retain(|e| keep(e.0));
                select_top_k_by(&mut a, k, |id, v| f64::from(v) + pen(id));
                let mut b = base.clone();
                select_top_k_kept_by(&mut b, k, keep, |id, v| f64::from(v) + pen(id));
                assert_eq!(a, b, "round {round} top {k}");
            }
        }
    }

    #[test]
    fn a_form_at_its_predicted_rt_beats_one_with_one_more_vote_far_off_it() {
        let mut sel = vec![(1u32, 6u16, 1.0f32), (2u32, 5u16, 1.0f32)];
        let penalty = |id: u32| if id == 1 { -8.0 } else { 0.0 };
        select_top_k_by(&mut sel, 1, |id, v| f64::from(v) + penalty(id));
        assert_eq!(sel[0].0, 2);
    }

    #[test]
    fn with_no_rt_term_the_keyed_cut_equals_the_vote_cut() {
        let base = vec![
            (5u32, 3u16, 1.0f32),
            (2u32, 7u16, 4.0f32),
            (9u32, 3u16, 9.0f32),
            (4u32, 7u16, 4.0f32),
            (3u32, 1u16, 2.0f32),
        ];
        for k in 0..=6 {
            let (mut a, mut b) = (base.clone(), base.clone());
            select_top_k(&mut a, k);
            select_top_k_by(&mut b, k, |_, v| f64::from(v));
            assert_eq!(a, b, "top {k}");
        }
    }

    #[test]
    fn a_tie_is_broken_by_evidence_not_by_position_in_the_index() {
        let mut by_evidence = vec![(7u32, 5u16, 900.0f32), (3u32, 5u16, 10.0f32)];
        select_top_k(&mut by_evidence, 1);
        assert_eq!(
            by_evidence[0].0, 7,
            "with the intensity tie-break the better-supported form survives"
        );
    }

    #[test]
    fn a_higher_vote_count_still_wins_outright() {
        let mut sel = vec![(1u32, 9u16, 1.0f32), (2u32, 4u16, 5000.0f32)];
        select_top_k(&mut sel, 1);
        assert_eq!(sel[0].0, 1, "9 votes must beat 4 regardless of intensity");
    }

    #[test]
    fn ordering_is_deterministic_under_a_full_tie() {
        let mut a = vec![
            (5u32, 3u16, 1.0f32),
            (2u32, 3u16, 1.0f32),
            (9u32, 3u16, 1.0f32),
        ];
        let mut b = vec![
            (9u32, 3u16, 1.0f32),
            (5u32, 3u16, 1.0f32),
            (2u32, 3u16, 1.0f32),
        ];
        select_top_k(&mut a, 2);
        select_top_k(&mut b, 2);
        assert_eq!(a, b, "input order must not survive into the selection");
    }
}

#[cfg(test)]
mod sort_bin_by_block_tests {
    use super::sort_bin_by_block;

    #[test]
    fn sorts_by_id_and_records_block_starts() {
        let first = vec![0u32, 10, 10, 25, 40];
        let ids = [33u32, 2, 39, 10, 0, 24, 11, 2, 30, 9];
        let mut seg: Vec<(u32, f32)> = ids.iter().map(|&i| (i, i as f32)).collect();
        let mut offs = vec![0u32; first.len()];
        sort_bin_by_block(&mut seg, &first, &mut offs);
        let got: Vec<u32> = seg.iter().map(|e| e.0).collect();
        let mut want = ids.to_vec();
        want.sort_unstable();
        assert_eq!(got, want);
        for (k, &off) in offs.iter().enumerate().take(first.len() - 1) {
            assert_eq!(
                off as usize,
                got.partition_point(|&id| id < first[k]),
                "block {k}"
            );
        }
        assert_eq!(*offs.last().unwrap() as usize, ids.len());
        assert!(
            seg.iter().all(|e| e.1 == e.0 as f32),
            "entries keep their m/z"
        );
    }

    #[test]
    fn a_single_block_is_a_plain_sort() {
        let mut seg = vec![(3u32, 0.0f32), (1, 0.0), (2, 0.0)];
        let mut offs = vec![0u32; 2];
        sort_bin_by_block(&mut seg, &[0, 4], &mut offs);
        assert_eq!(seg.iter().map(|e| e.0).collect::<Vec<_>>(), vec![1, 2, 3]);
        assert_eq!(offs, vec![0, 3]);
    }
}

#[cfg(test)]
mod vote_peaks_tests {
    use super::{vote_intensity_floor, vote_peaks_for};
    use model::tolerance::Tolerance;

    #[test]
    fn high_resolution_is_never_capped() {
        assert_eq!(vote_peaks_for(Tolerance::Ppm(20.0)), 0);
        assert_eq!(vote_peaks_for(Tolerance::Da(0.02)), 0);
    }

    #[test]
    fn low_resolution_is_capped() {
        assert_eq!(
            vote_peaks_for(Tolerance::Da(0.5)),
            crate::params::FRAGMENT_INDEX_LOWRES_VOTE_PEAKS
        );
    }

    #[test]
    fn floor_admits_exactly_the_most_intense_peaks() {
        let peaks = vec![(100.0, 5.0), (200.0, 1.0), (300.0, 9.0), (400.0, 3.0)];
        let floor = vote_intensity_floor(&peaks, 2);
        let voting: Vec<f64> = peaks.iter().filter(|p| p.1 >= floor).map(|p| p.0).collect();
        assert_eq!(voting, vec![100.0, 300.0]);
    }

    #[test]
    fn no_cap_or_a_cap_above_the_peak_count_lets_every_peak_vote() {
        let peaks = vec![(100.0, 5.0), (200.0, 1.0)];
        assert_eq!(vote_intensity_floor(&peaks, 0), 0.0);
        assert_eq!(vote_intensity_floor(&peaks, 2), 0.0);
        assert_eq!(vote_intensity_floor(&peaks, 10), 0.0);
    }

    #[test]
    fn peaks_tied_at_the_cut_all_vote() {
        let peaks = vec![(100.0, 4.0), (200.0, 2.0), (300.0, 2.0), (400.0, 1.0)];
        let floor = vote_intensity_floor(&peaks, 2);
        assert_eq!(peaks.iter().filter(|p| p.1 >= floor).count(), 3);
    }
}

#[cfg(test)]
mod vote_bins_tests {
    use super::vote_bins;

    #[test]
    fn a_peak_window_stays_inside_its_tolerance_span() {
        let bin_width = 0.02;
        let tol = 0.05;
        let mz = 500.0;
        let (first, last) = vote_bins(mz, tol, bin_width, 100_000, false).unwrap();
        let span = ((tol / bin_width).ceil() as usize).max(1);
        let b = (mz / bin_width) as usize;
        assert!(first as usize + span >= b && (last as usize) <= b + span);
        assert!(first <= last);
    }

    #[test]
    fn a_complement_past_the_last_bin_is_not_a_query() {
        assert!(vote_bins(10_000.0, 0.02, 0.02, 100, true).is_none());
    }
}
