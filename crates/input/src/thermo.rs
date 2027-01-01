//! Native Thermo `.raw` reading through andes's shim over Thermo's RawFileReader (`host`):
//! scans come in blocks, one managed call per block (`scan`), and become MS2 spectra, MS1
//! scans, MS3+ product scans and scan contexts. The scan filter is read as fields (`filter`).

mod filter;
mod host;
mod scan;

use std::path::Path;

use model::scan::{Ms1Scan, NoiseProfile, ProductScan, ScanContext};
use model::{ActivationMethod, InstrumentType};

use crate::acquisition::{AcquisitionMetadata, Ms2Tally};
use crate::{Ms1Link, Spectrum};

use filter::ScanFilter;
pub use host::set_assembly_dir;
use host::Handle;
use scan::{indices_below, Analyzer, Dissociation, Failed, RawScan, Trailer};
use scan::{CENTROID, FILTER_TEXT, NOISE, PEAKS_MS1, PEAKS_MSN, TRAILERS};

#[derive(Debug, thiserror::Error)]
pub enum ThermoParseError {
    #[error("failed to open Thermo .raw '{path}': {source}{}", runtime_hint(.source))]
    Open {
        path: String,
        source: std::io::Error,
    },
}

fn runtime_hint(source: &std::io::Error) -> &'static str {
    match source.kind() {
        std::io::ErrorKind::NotFound | std::io::ErrorKind::InvalidData => "",
        _ => {
            " (opening a .raw needs the .NET 8 runtime: install it, or set DOTNET_ROOT \
              to its directory)"
        }
    }
}

pub struct ThermoRawReader {
    handle: Handle,
    path: std::path::PathBuf,
    /// Further readers of the same file: a batch of scans is read and converted by `handle` and
    /// these, each over its own contiguous part of the batch.
    helpers: Vec<Handle>,
    /// Scans read and converted ahead, in scan order, not yet taken.
    fetched: std::collections::VecDeque<FetchedScan>,
    next: usize,
    len: usize,
    ms_level_filter: Option<u8>,
    capture_run_ms1: bool,
    run_ms1: Vec<Ms1Scan>,
    capture_product_scans: bool,
    product_scans: Vec<ProductScan>,
    capture_scan_context: bool,
    scan_contexts: Vec<ScanContext>,
    capture_noise: bool,
    /// The scans read so far that could not be read, with the first reasons.
    unread: Unread,
    without_precursor: usize,
}

/// What a read converts from each scan besides the MS2 spectra.
#[derive(Clone, Copy)]
struct Capture {
    /// The MS1 scans, for the run MS1 or (`linked`) the MS1 link of the MS2 scans.
    ms1: bool,
    product: bool,
    context: bool,
    noise: bool,
    level: Option<u8>,
}

impl Capture {
    /// What the shim writes for each scan: always the MSn peaks (centroided) and the trailers
    /// the MS2 conversion reads, the MS1 peaks and the noise only when captured.
    fn flags(self) -> i32 {
        let mut flags = PEAKS_MSN | CENTROID | TRAILERS;
        if self.ms1 {
            flags |= PEAKS_MS1;
        }
        if self.noise {
            flags |= NOISE;
        }
        flags
    }
}

/// One scan, read and converted: what it gives the reader's outputs.
struct FetchedScan {
    level: u8,
    faims_cv: Option<f32>,
    ms1: Option<Ms1Scan>,
    product: Option<ProductScan>,
    ms2: Option<(Spectrum, Option<ScanContext>)>,
    /// Whether an MS2 or higher scan was asked for but has no usable precursor m/z.
    without_precursor: bool,
}

/// Scans each reader of a parallel read converts per batch.
const FETCH_SCANS_PER_READER: usize = 2048;

/// Scans the shim reads per managed call: bounds the size of one buffer.
const READ_BLOCK_SCANS: usize = 256;

fn fetch_scan(raw: &RawScan, cap: Capture) -> FetchedScan {
    let level = raw.level;
    let faims = faims_cv(raw);
    let ms1 = (level == 1 && cap.ms1).then(|| Ms1Scan {
        rt: raw.time * 60.0,
        peaks: extract_peaks(raw),
        id: raw.native_id(),
        faims_cv: faims,
        mobility: Vec::new(),
    });
    if level >= 3 && cap.product {
        return FetchedScan {
            level,
            faims_cv: faims,
            ms1,
            product: Some(product_scan(raw, cap.noise)),
            ms2: None,
            without_precursor: false,
        };
    }
    let wanted = cap.level.is_none_or(|want| want == level);
    let ms2 = wanted
        .then(|| ThermoRawReader::convert(raw))
        .flatten()
        .map(|spec| {
            let context = cap
                .context
                .then(|| scan_context(raw, &spec, faims, cap.noise));
            (spec, context)
        });
    FetchedScan {
        level,
        faims_cv: faims,
        ms1,
        product: None,
        without_precursor: wanted && level >= 2 && ms2.is_none(),
        ms2,
    }
}

/// Reasons kept for the scans a read skipped; the rest are only counted.
const MAX_UNREAD_REASONS: usize = 10;

/// The scans a read could not read and skipped: how many, and the first reasons.
#[derive(Default)]
struct Unread {
    count: usize,
    reasons: Vec<String>,
}

impl Unread {
    /// Counts `scans` scans skipped for `failed`, reported once per run.
    fn add(&mut self, scans: usize, failed: &Failed) {
        report_unread(failed);
        self.count += scans;
        if self.reasons.len() < MAX_UNREAD_REASONS {
            let scan = failed.index + 1;
            self.reasons.push(format!("scan {scan}: {}", failed.reason));
        }
    }

    fn merge(&mut self, other: Unread) {
        self.count += other.count;
        let room = MAX_UNREAD_REASONS.saturating_sub(self.reasons.len());
        self.reasons.extend(other.reasons.into_iter().take(room));
    }

    /// One debug line for a metadata probe of `path` that skipped scans.
    fn log_probe(&self, probe: &str, path: &Path) {
        if self.count > 0 {
            log::debug!(
                target: "input",
                "{probe} of {} skipped {} unreadable Thermo .raw scans",
                path.display(),
                self.count
            );
        }
    }
}

/// The scans `lo..hi` of the file, read by `handle` one block per managed call and converted
/// block by block, so that only one block of decoded scans is alive at a time; a scan the
/// shim could not read is left out and counted in `unread`.
fn fetch_range(
    handle: &Handle,
    lo: usize,
    hi: usize,
    cap: Capture,
    unread: &mut Unread,
) -> Vec<FetchedScan> {
    let flags = cap.flags();
    let mut out = Vec::with_capacity(hi.saturating_sub(lo));
    let mut at = lo;
    while at < hi {
        let n = READ_BLOCK_SCANS.min(hi - at);
        let block = read_kept(handle, at, n, 1, flags, unread);
        out.extend(block.iter().map(|raw| fetch_scan(raw, cap)));
        at += n;
    }
    out
}

/// The scans read at `count` indices from `first`, `stride` apart, without those the shim
/// could not read, which are counted in `unread`.
fn read_kept(
    handle: &Handle,
    first: usize,
    count: usize,
    stride: usize,
    flags: i32,
    unread: &mut Unread,
) -> Vec<RawScan> {
    read_block(handle, first, count, stride, flags, unread)
        .into_iter()
        .flatten()
        .collect()
}

/// The scans at `count` indices from `first`, `stride` apart, one entry per index below the
/// scan count, none when it could not be read; each such scan is counted in `unread`,
/// reported once per run, each scan with `--verbose`.
fn read_block(
    handle: &Handle,
    first: usize,
    count: usize,
    stride: usize,
    flags: i32,
    unread: &mut Unread,
) -> Vec<Option<RawScan>> {
    let n = indices_below(first, count, stride, handle.len());
    match handle.read(first, count, stride, flags) {
        Ok(scans) => {
            let mut out: Vec<Option<RawScan>> = scans
                .into_iter()
                .map(|scan| scan.map_err(|failed| unread.add(1, &failed)).ok())
                .collect();
            if out.len() < n {
                let missing = n - out.len();
                unread.add(
                    missing,
                    &Failed {
                        index: first,
                        reason: format!(
                            "the shim returned {} of {n} scans from this one",
                            out.len()
                        ),
                    },
                );
                out.extend((0..missing).map(|_| None));
            }
            out
        }
        Err(e) => {
            unread.add(
                n,
                &Failed {
                    index: first,
                    reason: format!("{n} scans from this one not read: {e}"),
                },
            );
            (0..n).map(|_| None).collect()
        }
    }
}

fn report_unread(failed: &Failed) {
    static WARNED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
    let scan = failed.index + 1;
    if !WARNED.swap(true, std::sync::atomic::Ordering::Relaxed) {
        log::warn!(
            target: "input",
            "a Thermo .raw scan could not be read and is skipped (scan {scan}: {}); \
             reported once, --verbose lists every such scan",
            failed.reason
        );
    } else {
        log::debug!(target: "input", "Thermo .raw scan {scan} not read: {}", failed.reason);
    }
}

fn master_scan(raw: &RawScan) -> Option<usize> {
    master_scan_in(raw.trailers.as_deref()?)
}

fn scan_context(raw: &RawScan, spec: &Spectrum, faims_cv: Option<f32>, noise: bool) -> ScanContext {
    ScanContext {
        id: spec.title.clone(),
        parent_id: master_scan(raw).map(|scan| with_scan_number(&spec.title, scan)),
        scan_window: scan_window(raw),
        faims_cv,
        noise: noise.then(|| reporter_noise(raw)).flatten(),
        ion_mobility: None,
    }
}

/// The MS3+ scan `raw`, linked to its parent scan by the master scan number.
fn product_scan(raw: &RawScan, noise: bool) -> ProductScan {
    let id = raw.native_id();
    let parent_id = master_scan(raw).map(|scan| with_scan_number(&id, scan));
    ProductScan {
        id,
        scan: Some(raw.index as i32 + 1),
        rt_seconds: Some(raw.time * 60.0),
        ms_level: raw.level,
        parent_id,
        precursor_mz: raw
            .filter
            .last_reaction_mz()
            .or_else(|| raw.precursor.map(|p| p.mz))
            .unwrap_or(0.0),
        windows: fragment_windows(
            raw.precursor.and_then(|p| p.isolation_window()),
            raw.trailers.as_deref().unwrap_or_default(),
        ),
        scan_window: scan_window(raw),
        peaks: extract_peaks(raw),
        noise: noise.then(|| reporter_noise(raw)).flatten(),
    }
}

impl ThermoRawReader {
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self, ThermoParseError> {
        let p = path.as_ref();
        let handle = Handle::open(p).map_err(|source| ThermoParseError::Open {
            path: p.display().to_string(),
            source,
        })?;
        let len = handle.len();
        Ok(Self {
            handle,
            path: p.to_path_buf(),
            helpers: Vec::new(),
            fetched: std::collections::VecDeque::new(),
            next: 0,
            len,
            ms_level_filter: Some(2),
            capture_run_ms1: false,
            run_ms1: Vec::new(),
            capture_product_scans: false,
            product_scans: Vec::new(),
            capture_scan_context: false,
            scan_contexts: Vec::new(),
            capture_noise: false,
            unread: Unread::default(),
            without_precursor: 0,
        })
    }

    /// Reads and converts the scans with `readers` readers of the file at once (one per
    /// thread), each over its own part of a batch; the scans come out in scan order as with
    /// one reader. A further reader that fails to open leaves the read with fewer readers.
    pub fn with_parallel_reads(mut self, readers: usize) -> Self {
        for _ in 1..readers {
            match Handle::open(&self.path) {
                Ok(h) => self.helpers.push(h),
                Err(e) => {
                    log::debug!(
                        "{}: a further reader did not open ({e}); reading with {}",
                        self.path.display(),
                        1 + self.helpers.len()
                    );
                    break;
                }
            }
        }
        self
    }

    /// The number of readers a read uses: 1, or what `with_parallel_reads` could open.
    #[doc(hidden)]
    pub fn active_readers(&self) -> usize {
        1 + self.helpers.len()
    }

    /// The number of scans read so far that could not be read and were skipped.
    pub fn skipped_count(&self) -> usize {
        self.unread.count
    }

    /// Why the first skipped scans could not be read, one line each (at most 10).
    pub fn skipped_errors(&self) -> &[String] {
        &self.unread.reasons
    }

    /// The number of MS2 and higher scans returned so far that were left out because they have
    /// no usable precursor m/z.
    pub fn without_precursor(&self) -> usize {
        self.without_precursor
    }

    pub fn with_run_ms1_capture(mut self, capture: bool) -> Self {
        self.capture_run_ms1 = capture;
        self
    }

    pub fn with_product_scan_capture(mut self, capture: bool) -> Self {
        self.capture_product_scans = capture;
        self
    }

    pub fn with_scan_context_capture(mut self, capture: bool) -> Self {
        self.capture_scan_context = capture;
        self
    }

    pub fn with_noise_capture(mut self, capture: bool) -> Self {
        self.capture_noise = capture;
        self
    }

    pub fn take_scan_contexts(&mut self) -> Vec<ScanContext> {
        std::mem::take(&mut self.scan_contexts)
    }

    pub fn take_run_ms1(&mut self) -> Vec<Ms1Scan> {
        std::mem::take(&mut self.run_ms1)
    }

    pub fn take_product_scans(&mut self) -> Vec<ProductScan> {
        std::mem::take(&mut self.product_scans)
    }

    pub fn with_all_ms_levels(mut self) -> Self {
        self.ms_level_filter = None;
        self
    }

    pub fn with_ms_level(mut self, level: Option<u8>) -> Self {
        self.ms_level_filter = level;
        self
    }

    fn capture(&self, linked: bool) -> Capture {
        Capture {
            ms1: linked || self.capture_run_ms1,
            product: self.capture_product_scans,
            context: self.capture_scan_context,
            noise: self.capture_noise,
            level: if linked {
                Some(2)
            } else {
                self.ms_level_filter
            },
        }
    }

    /// Reads and converts the next batch of scans into `fetched`: one block with one reader,
    /// else a batch split over the readers, each reading and converting a contiguous part on
    /// its own thread.
    fn fetch_batch(&mut self, cap: Capture) {
        let lo = self.next;
        if self.helpers.is_empty() {
            let hi = (lo + READ_BLOCK_SCANS).min(self.len);
            self.next = hi;
            let scans = fetch_range(&self.handle, lo, hi, cap, &mut self.unread);
            self.fetched.extend(scans);
            return;
        }
        let readers: Vec<&Handle> = std::iter::once(&self.handle).chain(&self.helpers).collect();
        let hi = (lo + FETCH_SCANS_PER_READER * readers.len()).min(self.len);
        self.next = hi;
        let per = (hi - lo).div_ceil(readers.len());
        let parts: Vec<(Vec<FetchedScan>, Unread)> = std::thread::scope(|s| {
            let workers: Vec<_> = readers
                .iter()
                .enumerate()
                .map(|(j, &reader)| {
                    let (a, b) = ((lo + j * per).min(hi), (lo + (j + 1) * per).min(hi));
                    s.spawn(move || {
                        let mut unread = Unread::default();
                        let scans = fetch_range(reader, a, b, cap, &mut unread);
                        (scans, unread)
                    })
                })
                .collect();
            workers
                .into_iter()
                .map(|w| w.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
                .collect()
        });
        for (part, unread) in parts {
            self.fetched.extend(part);
            self.unread.merge(unread);
        }
    }

    /// The next scan read and converted, in scan order; `None` after the last scan.
    fn next_fetched(&mut self, cap: Capture) -> Option<FetchedScan> {
        loop {
            if let Some(f) = self.fetched.pop_front() {
                self.without_precursor += usize::from(f.without_precursor);
                return Some(f);
            }
            if self.next >= self.len {
                return None;
            }
            self.fetch_batch(cap);
        }
    }

    /// Up to `n` scans of MS level `level`, spread over the run; scans that could not be read
    /// are skipped and counted in `skipped_count`.
    pub fn sample_level(&mut self, level: u8, n: usize) -> Vec<Spectrum> {
        let stride = (self.len / n.max(1) / 4).max(1);
        let mut kept: Vec<usize> = Vec::new();
        let mut first = 0;
        while first < self.len && kept.len() < n {
            let block = read_block(
                &self.handle,
                first,
                READ_BLOCK_SCANS,
                stride,
                0,
                &mut self.unread,
            );
            for (k, raw) in block.iter().enumerate() {
                if kept.len() < n && raw.as_ref().is_some_and(|raw| raw.level == level) {
                    kept.push(first + k * stride);
                }
            }
            first += READ_BLOCK_SCANS * stride;
        }
        let flags = PEAKS_MS1 | PEAKS_MSN | CENTROID;
        let mut unread = Unread::default();
        let sampled = kept
            .into_iter()
            .flat_map(|i| read_kept(&self.handle, i, 1, 1, flags, &mut unread))
            .map(|raw| Spectrum {
                title: raw.native_id(),
                rt_seconds: Some(raw.time * 60.0),
                scan: Some(raw.index as i32 + 1),
                peaks: extract_peaks(&raw),
                ..Default::default()
            })
            .collect();
        self.unread.merge(unread);
        sampled
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    fn convert(raw: &RawScan) -> Option<Spectrum> {
        let scan_number = raw.index as i32 + 1;

        let p = raw.precursor?;
        let precursor_mz = p.mz;
        if precursor_mz.is_nan() || precursor_mz <= 0.0 {
            return None;
        }
        let precursor_charge = model::spectrum::known_precursor_charge(i64::from(p.charge));

        let window = p.isolation_window();

        Some(Spectrum {
            title: raw.native_id(),
            precursor_mz,
            precursor_intensity: None,
            precursor_charge,
            rt_seconds: Some(raw.time * 60.0),
            scan: Some(scan_number),
            peaks: extract_peaks(raw),
            activation_method: scan_activation(raw),
            isolation_lower_offset: window.map(|w| w.1),
            isolation_upper_offset: window.map(|w| w.2),
            isolation_target_mz: window.map(|w| w.0),
            mobility_window: None,
            faims_cv: faims_cv(raw),
        })
    }

    pub fn read_with_ms1_chunked<F>(
        &mut self,
        chunk_size: usize,
        cap: usize,
        mut on_chunk: F,
    ) -> (usize, Vec<String>)
    where
        F: FnMut(Vec<Spectrum>, Ms1Link),
    {
        let mut chunk: Vec<Spectrum> = Vec::new();
        let mut ms1_peaks: Vec<Vec<(f64, f32)>> = Vec::new();
        let mut ms2_to_ms1: Vec<Option<usize>> = Vec::new();
        let mut tracker = crate::ms1::Ms1Tracker::default();
        let mut emitted_ms2 = 0usize;
        let mut skipped_higher_ms = 0usize;
        let capture = self.capture(true);

        loop {
            let capped = cap > 0 && emitted_ms2 >= cap;
            if capped && !self.capture_product_scans {
                break;
            }
            let Some(scan) = self.next_fetched(capture) else {
                break;
            };
            if capped && scan.level < 3 {
                break;
            }
            match scan.level {
                1 => {
                    let Some(ms1) = scan.ms1 else { continue };
                    let idx = ms1_peaks.len();
                    if self.capture_run_ms1 {
                        ms1_peaks.push(ms1.peaks.clone());
                        self.run_ms1.push(ms1);
                    } else {
                        ms1_peaks.push(ms1.peaks);
                    }
                    tracker.push(idx, scan.faims_cv);
                }
                level if level >= 3 => match scan.product {
                    Some(p) => self.product_scans.push(p),
                    None => skipped_higher_ms += 1,
                },
                2 => {
                    let Some((spec, context)) = scan.ms2 else {
                        continue;
                    };
                    self.scan_contexts.extend(context);
                    chunk.push(spec);
                    ms2_to_ms1.push(tracker.link(scan.faims_cv));
                    emitted_ms2 += 1;
                    if chunk.len() >= chunk_size {
                        // Carry the MS1 scans later MS2 scans can still link to.
                        let carried: Vec<Vec<(f64, f32)>> = tracker
                            .live()
                            .iter()
                            .map(|&j| ms1_peaks[j].clone())
                            .collect();
                        let link = Ms1Link {
                            ms1_peaks: std::mem::take(&mut ms1_peaks),
                            ms2_to_ms1: std::mem::take(&mut ms2_to_ms1),
                        };
                        on_chunk(std::mem::take(&mut chunk), link);
                        ms1_peaks = carried;
                        tracker.renumber_to_live();
                    }
                }
                _ => {}
            }
        }

        if !chunk.is_empty() {
            on_chunk(
                chunk,
                Ms1Link {
                    ms1_peaks,
                    ms2_to_ms1,
                },
            );
        }
        if skipped_higher_ms > 0 {
            log::info!(
                "skipped {skipped_higher_ms} MS3+ scans (not searched; \
                 e.g. TMT SPS-MS3 reporter-quant scans)"
            );
        }
        (self.unread.count, self.unread.reasons.clone())
    }
}

fn master_scan_in(trailers: &[Trailer]) -> Option<usize> {
    let value = trailers
        .iter()
        .find_map(|t| is_master_scan_label(&t.label).then(|| t.value.trim()))?;
    value.parse::<usize>().ok().filter(|&scan| scan > 0)
}

/// The m/z ranges an MS3+ scan fragments: one around each mass of its synchronous precursor
/// selection, or the `isolation` window (target, lower and upper offset) alone without one. None
/// when a mass cannot be read.
fn fragment_windows(isolation: Option<(f64, f64, f64)>, trailers: &[Trailer]) -> Vec<(f64, f64)> {
    let Some((target, lower, upper)) = isolation else {
        return Vec::new();
    };
    let Some(mut masses) = trailers
        .iter()
        .filter(|t| t.label.trim().starts_with("SPS Mass"))
        .flat_map(|t| t.value.split(','))
        .map(str::trim)
        .filter(|v| !v.is_empty())
        .map(|v| v.parse().ok().filter(|mz: &f64| mz.is_finite()))
        .collect::<Option<Vec<_>>>()
    else {
        return Vec::new();
    };
    masses.retain(|&mz| mz > 0.0);
    if masses.is_empty() {
        masses.push(target);
    }
    masses.iter().map(|m| (m - lower, m + upper)).collect()
}

fn scan_window(raw: &RawScan) -> Option<(f64, f64)> {
    let (lo, hi) = (raw.low_mz, raw.high_mz);
    (lo.is_finite() && hi > lo).then_some((lo, hi))
}

fn faims_cv(raw: &RawScan) -> Option<f32> {
    raw.cv
}

fn is_master_scan_label(label: &str) -> bool {
    label
        .trim()
        .trim_end_matches(':')
        .trim()
        .eq_ignore_ascii_case("Master Scan Number")
}

fn with_scan_number(native_id: &str, scan: usize) -> String {
    match native_id.rfind("scan=") {
        Some(pos) => {
            let rest = &native_id[pos + "scan=".len()..];
            let digits = rest.chars().take_while(char::is_ascii_digit).count();
            format!("{}scan={scan}{}", &native_id[..pos], &rest[digits..])
        }
        None => format!("controllerType=0 controllerNumber=1 scan={scan}"),
    }
}

fn reporter_noise(raw: &RawScan) -> Option<NoiseProfile> {
    let data = raw.noise.as_ref()?;
    let (mass, noise) = (data.mass.as_ref()?, data.noise.as_ref()?);
    let n = mass.len().min(noise.len());
    NoiseProfile::reporter_region((0..n).map(|j| (mass[j], noise[j])))
}

fn extract_peaks(raw: &RawScan) -> Vec<(f64, f32)> {
    let Some(peaks) = raw.peaks.as_ref() else {
        return Vec::new();
    };
    let (mz, intensity) = (&peaks.mz, &peaks.intensity);

    if mz.len() != intensity.len() {
        static WARNED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
        if !WARNED.swap(true, std::sync::atomic::Ordering::Relaxed) {
            log::warn!(
                "a scan has mismatched peak arrays (m/z {} vs intensity {}); pairing only the \
                 common prefix (reported once; --verbose lists every such scan)",
                mz.len(),
                intensity.len()
            );
        } else {
            log::debug!(
                "scan has mismatched peak arrays (m/z {} vs intensity {}); \
                 pairing only the common prefix",
                mz.len(),
                intensity.len()
            );
        }
    }
    let n = mz.len().min(intensity.len());

    crate::sanitize_peaks((0..n).map(|i| (mz[i], intensity[i])))
}

fn scan_activation(raw: &RawScan) -> Option<ActivationMethod> {
    let d = raw.precursor?.dissociation;
    activation_of(d, &raw.filter)
}

/// The activation of an MSn scan whose dissociation is `d` and whose scan filter is `filter`.
/// RawFileReader has no PQD dissociation and reports it as unknown, so an unknown one is read
/// as PQD when the last reaction of the filter is PQD.
fn activation_of(d: Dissociation, filter: &ScanFilter) -> Option<ActivationMethod> {
    if d == Dissociation::UNKNOWN {
        return filter
            .last_reaction_is_pqd()
            .then_some(ActivationMethod::PQD);
    }
    let electron = matches!(d.0, 4 | 8 | 16);
    if electron && filter.has_supplemental_collision() {
        return map_dissociation(Dissociation::ETHCD);
    }
    map_dissociation(d)
}

fn map_dissociation(d: Dissociation) -> Option<ActivationMethod> {
    match d.0 {
        1 => Some(ActivationMethod::CID),
        2 => Some(ActivationMethod::HCD),
        4 | 8 | 16 => Some(ActivationMethod::ETD),
        5 | 6 | 9 | 10 => {
            crate::mzml::log_ethcd_once();
            if crate::mzml::ethcd_as_etd_policy() {
                Some(ActivationMethod::ETD)
            } else {
                Some(ActivationMethod::EThcD)
            }
        }
        _ => None,
    }
}

fn map_analyzer(a: Analyzer) -> Option<InstrumentType> {
    match a.0 {
        1 => Some(InstrumentType::LowRes),
        4 => Some(InstrumentType::TOF),
        5 => Some(InstrumentType::QExactive),
        7 => Some(InstrumentType::OrbitrapAstral),
        _ => None,
    }
}

/// Every scan `handle` can read, in order, read with `flags`, a block per managed call, until
/// `visit` returns false.
/// Scans that could not be read are counted in `unread`.
fn for_each_scan(
    handle: &Handle,
    flags: i32,
    unread: &mut Unread,
    mut visit: impl FnMut(&RawScan) -> bool,
) {
    let mut first = 0;
    while first < handle.len() {
        for raw in read_kept(handle, first, READ_BLOCK_SCANS, 1, flags, unread) {
            if !visit(&raw) {
                return;
            }
        }
        first += READ_BLOCK_SCANS;
    }
}

/// The acquisition metadata of the first `peek_n` MS2 scans of a .raw file, with their
/// (activation, analyser) tally; nothing is recorded when the file cannot be opened.
pub fn detect_activation_instrument<P: AsRef<Path>>(path: P, peek_n: usize) -> AcquisitionMetadata {
    let Ok(handle) = Handle::open(path.as_ref()) else {
        return AcquisitionMetadata::default();
    };
    let mut tally = Ms2Tally::default();
    let mut unread = Unread::default();
    for_each_scan(&handle, 0, &mut unread, |raw| {
        if tally.scans() >= peek_n {
            return false;
        }
        if raw.level == 2 {
            tally.add(scan_activation(raw), map_analyzer(raw.analyzer));
        }
        true
    });
    unread.log_probe("the activation probe", path.as_ref());
    warn_mixed_electron_activation(&tally);
    tally.warn_mixed_cid_analysers(path.as_ref());
    AcquisitionMetadata::from_tally(tally)
}

fn warn_mixed_electron_activation(tally: &Ms2Tally) {
    let n = |m: ActivationMethod| tally.activation_count(m);
    let (etd, ethcd) = (n(ActivationMethod::ETD), n(ActivationMethod::EThcD));
    let seen = tally.scans();
    if etd > 0 && ethcd > 0 {
        log::warn!(
            "mixed electron activation in the first {seen} MS2 scans: EThcD/ETciD {ethcd}, \
             ETD {etd}. The run is routed by the dominant activation; ETD scans are scored \
             with the run's model (the fragment-ion index cannot serve c/z-only spectra). \
             Pass --model or --ethcd-activation etd to choose explicitly."
        );
    }
}

pub fn sample_ms2_meta<P: AsRef<Path>>(path: P, n: usize) -> Option<crate::Ms2MetaSample> {
    let handle = Handle::open(path.as_ref()).ok()?;
    let mut out = crate::Ms2MetaSample::default();
    let mut unread = Unread::default();
    for_each_scan(&handle, 0, &mut unread, |raw| {
        if out.n_ms2 >= n {
            return false;
        }
        if raw.level != 2 {
            return true;
        }
        out.n_ms2 += 1;
        if let Some(p) = raw.precursor {
            let ce = p.energy;
            if ce.is_finite() && ce > 0.0 {
                out.collision_energies.push(ce);
                if scan_activation(raw) == Some(ActivationMethod::CID) {
                    out.cid_normalized_collision_energies.push(ce);
                }
            }
            if p.isolation_window().is_some() {
                out.isolation_widths.push(p.width);
            }
        }
        if let Some(cv) = faims_cv(raw) {
            out.faims_cvs.push(cv);
        }
        true
    });
    unread.log_probe("the MS2 metadata sample", path.as_ref());
    Some(out)
}

/// What `filter_field_mismatches` found in one file.
#[doc(hidden)]
pub struct FilterCheck {
    /// The scans whose filter fields and filter text were compared.
    pub compared: usize,
    /// One line per scan where the fields and the text differ.
    pub mismatches: Vec<String>,
    /// The scans that could not be read, so were not compared.
    pub skipped: usize,
}

/// For checks on real files: reads every scan of the .raw file at `path` together with its
/// scan filter text, and compares what andes takes from the filter (the MS3 precursor m/z, PQD,
/// supplemental collisional activation) as read from the filter fields and as parsed from the
/// text.
#[doc(hidden)]
pub fn filter_field_mismatches<P: AsRef<Path>>(path: P) -> std::io::Result<FilterCheck> {
    let handle = Handle::open(path.as_ref())?;
    let mut compared = 0usize;
    let mut mismatches = Vec::new();
    let mut unread = Unread::default();
    for_each_scan(&handle, FILTER_TEXT, &mut unread, |raw| {
        let Some(text) = raw.filter_text.as_deref() else {
            return true;
        };
        compared += 1;
        let fields = (
            raw.filter.last_reaction_mz(),
            raw.filter.last_reaction_is_pqd(),
            raw.filter.has_supplemental_collision(),
        );
        let parsed = (
            filter::last_reaction_mz_text(text),
            crate::mzml::filter_last_reaction_is_pqd(text),
            crate::mzml::filter_has_supplemental_collision(text),
        );
        if fields != parsed {
            mismatches.push(format!(
                "scan {}: fields {fields:?}, text {parsed:?} ({text})",
                raw.index + 1
            ));
        }
        true
    });
    Ok(FilterCheck {
        compared,
        mismatches,
        skipped: unread.count,
    })
}

impl Iterator for ThermoRawReader {
    type Item = Result<Spectrum, ThermoParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        let capture = self.capture(false);
        while let Some(scan) = self.next_fetched(capture) {
            if let Some(ms1) = scan.ms1 {
                self.run_ms1.push(ms1);
            }
            if let Some(p) = scan.product {
                self.product_scans.push(p);
                continue;
            }
            if let Some((spec, context)) = scan.ms2 {
                self.scan_contexts.extend(context);
                return Some(Ok(spec));
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn open_failure_names_the_file_and_the_runtime_only_when_it_may_be_missing() {
        let host = ThermoParseError::Open {
            path: "run.raw".into(),
            source: std::io::Error::other("One of the dependent libraries is missing."),
        }
        .to_string();
        assert!(host.contains("'run.raw'"), "{host}");
        assert!(host.contains("DOTNET_ROOT"), "{host}");

        for kind in [
            std::io::ErrorKind::NotFound,
            std::io::ErrorKind::InvalidData,
        ] {
            let file = ThermoParseError::Open {
                path: "run.raw".into(),
                source: std::io::Error::new(kind, "bad file"),
            }
            .to_string();
            assert!(
                file.contains("'run.raw'") && !file.contains("DOTNET_ROOT"),
                "{file}"
            );
        }
    }

    #[test]
    fn master_scan_links_to_the_native_id_of_that_scan() {
        assert_eq!(
            with_scan_number("controllerType=0 controllerNumber=1 scan=4780", 4773),
            "controllerType=0 controllerNumber=1 scan=4773"
        );
        assert_eq!(with_scan_number("scan=12", 3), "scan=3");
        assert!(is_master_scan_label("Master Scan Number"));
        assert!(is_master_scan_label("Master Scan Number:"));
        assert!(!is_master_scan_label("Master Index"));
        let trailers = |pairs: &[(&str, &str)]| -> Vec<Trailer> {
            pairs
                .iter()
                .map(|&(label, value)| Trailer {
                    label: label.into(),
                    value: value.into(),
                })
                .collect()
        };
        assert_eq!(
            master_scan_in(&trailers(&[
                ("MS2 Isolation Width", "1.6"),
                ("Master Scan Number", " 4773 ")
            ])),
            Some(4773)
        );
        assert_eq!(
            master_scan_in(&trailers(&[("Master Scan Number", "0")])),
            None
        );
        assert_eq!(
            master_scan_in(&trailers(&[
                ("Master Scan Number", "x"),
                ("Master Scan Number", "5")
            ])),
            None
        );
    }

    #[test]
    fn the_windows_of_an_ms3_scan_are_its_sps_masses_with_the_width_of_its_isolation() {
        let trailers = |pairs: &[(&str, &str)]| -> Vec<Trailer> {
            pairs
                .iter()
                .map(|&(label, value)| Trailer {
                    label: label.into(),
                    value: value.into(),
                })
                .collect()
        };
        let isolation = Some((413.5, 1.0, 1.5));
        assert_eq!(
            fragment_windows(
                isolation,
                &trailers(&[
                    ("Master Scan Number", "12"),
                    ("SPS Masses", "413.5,500.25"),
                    ("SPS Masses Continued", "611.75, 0.00,"),
                ])
            ),
            [(412.5, 415.0), (499.25, 501.75), (610.75, 613.25)]
        );
        assert_eq!(
            fragment_windows(
                isolation,
                &trailers(&[
                    ("SPS Mass 1", "413.5"),
                    ("SPS Mass 2", "500.25"),
                    ("SPS Mass 3", "0.0")
                ])
            ),
            [(412.5, 415.0), (499.25, 501.75)]
        );
        assert_eq!(fragment_windows(isolation, &[]), [(412.5, 415.0)]);
        for (isolation, masses) in [(None, "413.5"), (isolation, "413.5,?"), (isolation, "NaN")] {
            assert_eq!(
                fragment_windows(isolation, &trailers(&[("SPS Masses", masses)])),
                Vec::<(f64, f64)>::new(),
                "{isolation:?} {masses}"
            );
        }
    }

    #[test]
    fn dissociation_maps_to_activation() {
        assert_eq!(
            map_dissociation(Dissociation(1)),
            Some(ActivationMethod::CID)
        );
        assert_eq!(
            map_dissociation(Dissociation(2)),
            Some(ActivationMethod::HCD)
        );
        for v in [4u8, 8, 16] {
            assert_eq!(
                map_dissociation(Dissociation(v)),
                Some(ActivationMethod::ETD)
            );
        }
        for v in [5u8, 6, 9, 10] {
            assert_eq!(
                map_dissociation(Dissociation(v)),
                Some(ActivationMethod::EThcD)
            );
        }
        assert_eq!(map_dissociation(Dissociation(0)), None);
    }

    fn stages(reactions: &[(f64, filter::Activation, i32)]) -> ScanFilter {
        ScanFilter {
            order: filter::Order(2),
            precision: 4,
            reactions: reactions
                .iter()
                .map(|&(mass, activation, unique)| filter::Reaction {
                    mass,
                    activation,
                    unique,
                })
                .collect(),
        }
    }

    #[test]
    fn an_unknown_dissociation_with_a_pqd_filter_is_pqd() {
        use filter::Activation;
        let pqd = stages(&[(445.12, Activation::PQD, 0)]);
        let cid = stages(&[(445.12, Activation::CID, 0)]);
        assert_eq!(
            activation_of(Dissociation::UNKNOWN, &pqd),
            Some(ActivationMethod::PQD)
        );
        assert_eq!(activation_of(Dissociation::UNKNOWN, &cid), None);
        assert_eq!(
            activation_of(Dissociation::UNKNOWN, &ScanFilter::default()),
            None
        );
        assert_eq!(
            activation_of(Dissociation(1), &pqd),
            Some(ActivationMethod::CID)
        );
        assert_eq!(
            activation_of(Dissociation(2), &ScanFilter::default()),
            Some(ActivationMethod::HCD)
        );
        assert_eq!(activation_of(Dissociation(64), &pqd), None);
    }

    #[test]
    fn an_electron_dissociation_with_a_supplemental_collision_is_ethcd() {
        use filter::Activation;
        let ethcd = stages(&[
            (551.4927978515625, Activation::ETD, 0),
            (551.4927978515625, Activation::HCD, 1),
        ]);
        assert_eq!(
            activation_of(Dissociation(4), &ethcd),
            Some(ActivationMethod::EThcD)
        );
        assert_eq!(
            activation_of(Dissociation(2), &ethcd),
            Some(ActivationMethod::HCD)
        );
        assert_eq!(
            activation_of(Dissociation(4), &ScanFilter::default()),
            Some(ActivationMethod::ETD)
        );
    }

    /// An MS2 scan with monoisotopic m/z `mz`, isolated at `target` in a window `width` wide
    /// whose centre is `offset` from it.
    fn ms2_scan(mz: f64, target: f64, width: f64, offset: f64) -> RawScan {
        RawScan {
            index: 0,
            level: 2,
            time: 1.0,
            low_mz: 100.0,
            high_mz: 1500.0,
            analyzer: Analyzer(5),
            cv: None,
            precursor: Some(scan::Precursor {
                mz,
                charge: 2,
                target,
                width,
                offset,
                dissociation: Dissociation(2),
                energy: 30.0,
            }),
            filter: ScanFilter::default(),
            filter_text: None,
            trailers: None,
            peaks: None,
            noise: None,
        }
    }

    #[test]
    fn a_fragment_scan_without_a_precursor_mz_is_marked() {
        let cap = Capture {
            ms1: false,
            product: false,
            context: false,
            noise: false,
            level: Some(2),
        };
        assert!(!fetch_scan(&ms2_scan(500.5, 500.5, 2.0, 0.0), cap).without_precursor);
        let mut scan = ms2_scan(0.0, 500.5, 2.0, 0.0);
        assert!(fetch_scan(&scan, cap).without_precursor);
        scan.precursor = None;
        assert!(fetch_scan(&scan, cap).without_precursor);
        scan.level = 1;
        assert!(!fetch_scan(&scan, cap).without_precursor);
        assert!(!fetch_scan(&scan, Capture { level: None, ..cap }).without_precursor);
    }

    /// The isolation target and its lower and upper offsets.
    fn window(s: &Spectrum) -> [Option<f64>; 3] {
        [
            s.isolation_target_mz,
            s.isolation_lower_offset,
            s.isolation_upper_offset,
        ]
    }

    #[test]
    fn the_isolation_window_is_centred_on_the_isolated_mz_not_the_monoisotopic_one() {
        let s = ThermoRawReader::convert(&ms2_scan(650.33, 650.83, 0.5, 0.0)).expect("a spectrum");
        assert_eq!(s.precursor_mz, 650.33);
        assert_eq!(window(&s), [Some(650.83), Some(0.25), Some(0.25)]);

        let shifted = ThermoRawReader::convert(&ms2_scan(650.33, 650.83, 2.0, 0.5)).unwrap();
        assert_eq!(window(&shifted), [Some(650.83), Some(0.5), Some(1.5)]);
    }

    #[test]
    fn a_scan_without_an_isolated_mz_or_width_has_no_isolation_window() {
        for (target, width) in [(0.0, 2.0), (f64::NAN, 2.0), (650.83, 0.0), (650.83, -1.0)] {
            let s = ThermoRawReader::convert(&ms2_scan(650.33, target, width, 0.0)).unwrap();
            assert_eq!(s.precursor_mz, 650.33);
            assert_eq!(window(&s), [None; 3], "{target} {width}");
        }
    }

    #[test]
    fn every_one_decimal_isolation_width_stored_in_single_precision_is_the_full_width() {
        for tenths in 1..=1000 {
            let written = f64::from(tenths) / 10.0;
            let stored = written as f32;
            let s = ThermoRawReader::convert(&ms2_scan(500.0, 500.0, f64::from(stored), 0.0))
                .expect("a spectrum");
            let [Some(target), Some(lower), Some(upper)] = window(&s) else {
                panic!("no isolation window for a width of {written} Th");
            };
            assert_eq!(target, 500.0);
            let rounding = f64::from(stored.next_up() - stored);
            assert!(
                (lower + upper - written).abs() <= rounding,
                "{written} Th read as {lower} + {upper}"
            );
        }
    }

    #[test]
    fn analyzer_maps_to_instrument() {
        assert_eq!(map_analyzer(Analyzer(1)), Some(InstrumentType::LowRes));
        assert_eq!(map_analyzer(Analyzer(4)), Some(InstrumentType::TOF));
        assert_eq!(map_analyzer(Analyzer(5)), Some(InstrumentType::QExactive));
        assert_eq!(
            map_analyzer(Analyzer(7)),
            Some(InstrumentType::OrbitrapAstral)
        );
        assert_eq!(map_analyzer(Analyzer(0)), None);
    }

    #[test]
    fn skipped_scans_are_counted_with_the_first_reasons() {
        let failed = |index: usize| Failed {
            index,
            reason: "unreadable".into(),
        };
        let mut total = Unread::default();
        total.add(256, &failed(0));
        let mut part = Unread::default();
        for i in 0..MAX_UNREAD_REASONS {
            part.add(1, &failed(300 + i));
        }
        total.merge(part);
        assert_eq!(total.count, 256 + MAX_UNREAD_REASONS);
        assert_eq!(total.reasons.len(), MAX_UNREAD_REASONS);
        assert_eq!(total.reasons[0], "scan 1: unreadable");
        assert_eq!(total.reasons[1], "scan 301: unreadable");
    }

    #[test]
    fn capture_flags_read_only_what_the_read_converts() {
        let cap = Capture {
            ms1: false,
            product: false,
            context: false,
            noise: false,
            level: Some(2),
        };
        assert_eq!(cap.flags(), PEAKS_MSN | CENTROID | TRAILERS);
        let all = Capture {
            ms1: true,
            noise: true,
            ..cap
        };
        assert_eq!(
            all.flags(),
            PEAKS_MS1 | PEAKS_MSN | CENTROID | TRAILERS | NOISE
        );
    }
}
