use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc::SyncSender;

use input::acquisition::{AcquisitionMetadata, Ms2Tally};
use input::mzml::detect_ms2_analysers;
use input::{detect_instrument_type, MgfReader, Ms1Link, MzMLReader};
use model::scan::Ms1Scan;
use model::tolerance::PrecursorTolerance;
use model::{activation::ActivationMethod, InstrumentType, Spectrum, Tolerance};
use search::precursor::calibration::{constants as cal_constants, sample_every_nth};
use search::{
    apply_shift_for_mode, apply_tightened_precursor_tolerance, learn_calibration_stats,
    CalibrationStats, PrecursorCalMode, PreparedSearch, SearchParams, SpecKey,
};

#[derive(Debug, Default)]
pub(crate) struct ParseStats {
    pub(crate) error_count: usize,
    pub(crate) first_errors: Vec<String>,
    /// The scans left out because they have no usable precursor m/z.
    pub(crate) without_precursor: usize,
}

pub(crate) fn spectrum_ext_lower(path: &std::path::Path) -> Option<String> {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    let effective: std::path::PathBuf = if is_gz {
        path.file_stem()
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|| path.to_path_buf())
    } else {
        path.to_path_buf()
    };
    effective
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.to_ascii_lowercase())
}

pub(crate) fn d_archive_run(name: &str) -> Option<&str> {
    let lower = name.to_ascii_lowercase();
    [".d.zip", ".d.tar", ".d.tar.gz", ".d.tgz", ".d.gz"]
        .iter()
        .find_map(|s| lower.strip_suffix(s))
        .and_then(|run| name.get(..run.len()))
        .filter(|run| !run.is_empty())
}

pub(crate) fn is_d_archive(path: &Path) -> bool {
    archive_run(path).is_some()
}

fn archive_run(path: &Path) -> Option<&str> {
    path.file_name()?.to_str().and_then(d_archive_run)
}

pub(crate) fn title_run(path: &Path) -> &str {
    archive_run(path)
        .or_else(|| path.file_stem()?.to_str())
        .unwrap_or("spectrum")
}

pub(crate) fn is_wiff_path(path: &Path) -> bool {
    matches!(spectrum_ext_lower(path).as_deref(), Some("wiff"))
}

pub(crate) fn input_format_flags(path: &Path) -> (bool, bool, bool, bool) {
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    let effective: std::path::PathBuf = if is_gz {
        path.file_stem()
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|| path.to_path_buf())
    } else {
        path.to_path_buf()
    };
    let ext = effective
        .extension()
        .and_then(|e| e.to_str())
        .map(|s| s.to_lowercase());
    let is_mzml = matches!(ext.as_deref(), Some("mzml"));
    let is_raw = matches!(ext.as_deref(), Some("raw"));
    let is_d = matches!(ext.as_deref(), Some("d")) || is_d_archive(path);
    let is_wiff = matches!(ext.as_deref(), Some("wiff"));
    let is_mgf = !is_mzml && !is_raw && !is_d && !is_wiff;
    (is_mzml, is_raw, is_d, is_mgf)
}

pub(crate) fn title_prefix_for(file_stem: &str) -> Option<String> {
    Some(format!("{file_stem}/"))
}

pub(crate) fn prefix_spectrum_titles(chunk: &mut [Spectrum], prefix: &str) {
    const SEPARATORS: [char; 3] = ['\t', '\n', '\r'];
    for spec in chunk.iter_mut() {
        let title = if spec.title.is_empty() {
            format!("{prefix}scan={}", spec.scan.unwrap_or(0))
        } else {
            format!("{prefix}{}", spec.title)
        };
        spec.title = if title.contains(SEPARATORS) {
            title.replace(SEPARATORS, " ")
        } else {
            title
        };
    }
}

pub(crate) fn add_mzml_skipped<R: std::io::BufRead>(
    stats: &mut ParseStats,
    reader: &MzMLReader<R>,
) {
    add_skipped(stats, reader.skipped_count(), reader.skipped_errors());
    stats.without_precursor += reader.without_precursor();
}

/// Adds the `count` spectra a reader skipped on its own, with the first of its `errors`.
pub(crate) fn add_skipped(stats: &mut ParseStats, count: usize, errors: &[String]) {
    stats.error_count += count;
    for e in errors {
        if stats.first_errors.len() < 3 {
            stats.first_errors.push(e.clone());
        }
    }
}

/// The warning about the `n` fragment scans of `path` that have no usable precursor m/z; `None` for
/// zero.
pub(crate) fn without_precursor_warning(path: &Path, n: usize) -> Option<String> {
    (n > 0).then(|| {
        format!(
            "{}: {n} fragment scans have no usable precursor m/z (in diaPASEF, no usable isolation \
             window) and are not searched. If that is not expected, check the acquisition or the \
             conversion of the file",
            path.display()
        )
    })
}

pub(crate) fn merge_parse_stats(acc: &mut ParseStats, part: ParseStats) {
    acc.error_count += part.error_count;
    acc.without_precursor += part.without_precursor;
    for e in part.first_errors {
        if acc.first_errors.len() < 10 {
            acc.first_errors.push(e);
        }
    }
}

pub(crate) fn with_first_read_error(msg: String, first_errors: &[String]) -> String {
    match first_errors.first() {
        Some(e) => format!("{msg} First read error: {e}"),
        None => msg,
    }
}

pub(crate) fn require_spectra(path: &Path, ms_level: u8, found: usize) -> Result<(), String> {
    if found > 0 {
        return Ok(());
    }
    let (is_mzml, is_raw, is_d, _) = input_format_flags(path);
    let format = if is_mzml {
        "mzML"
    } else if is_raw {
        "Thermo .raw"
    } else if is_d {
        "Bruker .d"
    } else if is_wiff_path(path) {
        "SCIEX .wiff"
    } else {
        "MGF"
    };
    Err(format!(
        "no MS{ms_level} spectra could be read from {} ({format}): the file is empty or \
         corrupt, or has no MS{ms_level} scans with a precursor m/z",
        path.display()
    ))
}

pub(crate) fn send_chunks<R, E>(
    reader: R,
    chunk_size: usize,
    bench_cap: usize,
    tx: SyncSender<Vec<Spectrum>>,
) -> ParseStats
where
    R: Iterator<Item = Result<Spectrum, E>>,
    E: std::fmt::Display,
{
    let mut stats = ParseStats::default();
    let mut chunk: Vec<Spectrum> = Vec::with_capacity(chunk_size);
    let mut total = 0usize;
    for result in reader {
        if total >= bench_cap {
            break;
        }
        match result {
            Ok(s) => {
                chunk.push(s);
                total += 1;
                if chunk.len() >= chunk_size {
                    let payload = std::mem::replace(&mut chunk, Vec::with_capacity(chunk_size));
                    if tx.send(payload).is_err() {
                        return stats;
                    }
                }
            }
            Err(e) => {
                stats.error_count += 1;
                if stats.first_errors.len() < 3 {
                    stats.first_errors.push(format!("{e}"));
                }
            }
        }
    }
    if !chunk.is_empty() {
        let _ = tx.send(chunk);
    }
    stats
}

pub(crate) fn send_linked_chunks(
    mut spectra: Vec<Spectrum>,
    ms2_to_ms1: &[Option<usize>],
    ms1: &[Ms1Scan],
    chunk_size: usize,
    tx: &SyncSender<(Vec<Spectrum>, Ms1Link)>,
) {
    for links in ms2_to_ms1.chunks(chunk_size) {
        let chunk: Vec<Spectrum> = spectra.drain(..links.len()).collect();
        let mut link = Ms1Link::default();
        let mut last: Option<usize> = None;
        for &l in links {
            link.ms2_to_ms1.push(l.map(|m| {
                if last != Some(m) {
                    link.ms1_peaks.push(ms1[m].peaks.clone());
                    last = Some(m);
                }
                link.ms1_peaks.len() - 1
            }));
        }
        if tx.send((chunk, link)).is_err() {
            return;
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct SpectrumMeta {
    pub(crate) precursor_charge: Option<i32>,
    pub(crate) num_peaks: usize,
}

pub(crate) fn scan_spectrum_metadata(
    path: &Path,
    is_mzml: bool,
    ms_level: u32,
    bench_cap: usize,
) -> Result<Vec<SpectrumMeta>, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    if input_format_flags(path).2 {
        return Ok(d_metadata(open_d_ms2(path)?, bench_cap));
    } else if is_wiff_path(path) {
        return Ok(d_metadata(open_wiff_ms2(path)?, bench_cap));
    } else if is_mzml {
        let reader = MzMLReader::new(input::open_buf_maybe_gz(path)?)
            .with_ms_level_range(ms_level, ms_level);
        for result in reader {
            if out.len() >= bench_cap {
                break;
            }
            let spec = result.map_err(|e| format!("mzML parse: {e}"))?;
            out.push(SpectrumMeta {
                precursor_charge: spec.precursor_charge,
                num_peaks: spec.peaks.len(),
            });
        }
    } else {
        let reader = MgfReader::new(input::open_buf_maybe_gz(path)?);
        for result in reader {
            if out.len() >= bench_cap {
                break;
            }
            let spec = result.map_err(|e| format!("MGF parse: {e}"))?;
            out.push(SpectrumMeta {
                precursor_charge: spec.precursor_charge,
                num_peaks: spec.peaks.len(),
            });
        }
    }
    Ok(out)
}

fn readable_spectra<E>(
    items: impl Iterator<Item = Result<Spectrum, E>>,
    bench_cap: usize,
) -> impl Iterator<Item = (usize, Spectrum)> {
    items.filter_map(Result::ok).take(bench_cap).enumerate()
}

fn d_metadata<E>(
    items: impl Iterator<Item = Result<Spectrum, E>>,
    bench_cap: usize,
) -> Vec<SpectrumMeta> {
    readable_spectra(items, bench_cap)
        .map(|(_, spec)| SpectrumMeta {
            precursor_charge: spec.precursor_charge,
            num_peaks: spec.peaks.len(),
        })
        .collect()
}

fn d_load_by_index<E>(
    items: impl Iterator<Item = Result<Spectrum, E>>,
    indices: &HashSet<usize>,
    bench_cap: usize,
) -> HashMap<usize, Spectrum> {
    let mut loaded = HashMap::new();
    for (idx, spec) in readable_spectra(items, bench_cap) {
        if indices.contains(&idx) {
            loaded.insert(idx, spec);
            if loaded.len() == indices.len() {
                break;
            }
        }
    }
    loaded
}

pub(crate) type SpectrumIter =
    Box<dyn Iterator<Item = Result<Spectrum, Box<dyn std::error::Error>>>>;

fn open_d_ms2(path: &Path) -> Result<SpectrumIter, Box<dyn std::error::Error>> {
    #[cfg(feature = "timstof")]
    {
        let reader = input::TimsTofReader::open(path)?;
        Ok(Box::new(reader.map(|r| r.map_err(|e| e.into()))))
    }
    #[cfg(not(feature = "timstof"))]
    {
        Err(format!(
            "this andes build has no Bruker .d (timsTOF) support; rebuild with \
             `--features timstof`: {}",
            path.display()
        )
        .into())
    }
}

fn open_raw_ms2(path: &Path) -> Result<SpectrumIter, Box<dyn std::error::Error>> {
    #[cfg(feature = "thermo")]
    {
        let reader = input::ThermoRawReader::open(path)?;
        Ok(Box::new(reader.map(|r| r.map_err(|e| e.into()))))
    }
    #[cfg(not(feature = "thermo"))]
    {
        Err(format!(
            "this andes build has no Thermo .raw support; rebuild with `--features thermo`: {}",
            path.display()
        )
        .into())
    }
}

fn open_wiff_ms2(path: &Path) -> Result<SpectrumIter, Box<dyn std::error::Error>> {
    #[cfg(feature = "sciex")]
    {
        let reader = input::SciexReader::open(path)?;
        Ok(Box::new(reader.map(|r| r.map_err(|e| e.into()))))
    }
    #[cfg(not(feature = "sciex"))]
    {
        Err(format!(
            "this andes build has no SCIEX .wiff support; rebuild with `--features sciex`: {}",
            path.display()
        )
        .into())
    }
}

pub(crate) fn build_spec_keys_from_metadata(
    meta: &[SpectrumMeta],
    charge_range: std::ops::RangeInclusive<u8>,
    min_peaks: u32,
) -> Vec<SpecKey> {
    search::precursor::prepass::build_spec_keys_from_counts(
        meta.iter().map(|m| (m.precursor_charge, m.num_peaks)),
        &charge_range,
        min_peaks,
    )
}

/// Every readable spectrum of `path` at `ms_level`, in file order.
///
/// Unlike [`load_spectra_by_index`] this holds no spectrum beyond the one being read, so the
/// `novo` stage can sequence a whole run without loading it. A spectrum that does not parse is
/// skipped for the formats whose readers already skip them, and ends the iteration for mzML and
/// MGF, which report the parse error.
pub(crate) fn stream_spectra(
    path: &Path,
    is_mzml: bool,
    ms_level: u32,
) -> Result<SpectrumIter, Box<dyn std::error::Error>> {
    let (_, is_raw, is_d, _) = input_format_flags(path);
    if is_d {
        open_d_ms2(path)
    } else if is_wiff_path(path) {
        open_wiff_ms2(path)
    } else if is_raw {
        open_raw_ms2(path)
    } else if is_mzml {
        let reader = MzMLReader::new(input::open_buf_maybe_gz(path)?)
            .with_ms_level_range(ms_level, ms_level);
        Ok(Box::new(reader.map(|r| {
            r.map_err(|e| -> Box<dyn std::error::Error> { format!("mzML parse: {e}").into() })
        })))
    } else {
        let reader = MgfReader::new(input::open_buf_maybe_gz(path)?);
        Ok(Box::new(reader.map(|r| {
            r.map_err(|e| -> Box<dyn std::error::Error> { format!("MGF parse: {e}").into() })
        })))
    }
}

pub(crate) fn load_spectra_by_index(
    path: &Path,
    is_mzml: bool,
    ms_level: u32,
    indices: &HashSet<usize>,
    bench_cap: usize,
) -> Result<HashMap<usize, Spectrum>, Box<dyn std::error::Error>> {
    let mut loaded = HashMap::new();
    if indices.is_empty() {
        return Ok(loaded);
    }
    if input_format_flags(path).2 {
        return Ok(d_load_by_index(open_d_ms2(path)?, indices, bench_cap));
    } else if is_wiff_path(path) {
        return Ok(d_load_by_index(open_wiff_ms2(path)?, indices, bench_cap));
    } else if is_mzml {
        let reader = MzMLReader::new(input::open_buf_maybe_gz(path)?)
            .with_ms_level_range(ms_level, ms_level);
        for (idx, result) in reader.enumerate() {
            if idx >= bench_cap {
                break;
            }
            if !indices.contains(&idx) {
                continue;
            }
            let spec = result.map_err(|e| format!("mzML parse: {e}"))?;
            loaded.insert(idx, spec);
            if loaded.len() == indices.len() {
                break;
            }
        }
    } else {
        let reader = MgfReader::new(input::open_buf_maybe_gz(path)?);
        for (idx, result) in reader.enumerate() {
            if idx >= bench_cap {
                break;
            }
            if !indices.contains(&idx) {
                continue;
            }
            let spec = result.map_err(|e| format!("MGF parse: {e}"))?;
            loaded.insert(idx, spec);
            if loaded.len() == indices.len() {
                break;
            }
        }
    }
    Ok(loaded)
}

/// The isobaric label of a run from its spectrum sample at `ms_level`, or else (MS2 searches of
/// mzML/.raw) from its MS3 sample, which `ms3` gives only when it is needed.
pub(crate) fn detect_isobaric_in(
    sample: Option<&[Spectrum]>,
    ms3: impl FnOnce() -> Option<Vec<Spectrum>>,
    ms_level: u32,
    has_ms3: bool,
    high_res: bool,
) -> Option<input::IsobaricLabel> {
    let found = sample.and_then(|sample| input::detect_isobaric(sample, high_res));
    if found.is_some() || ms_level != 2 || !has_ms3 {
        return found;
    }
    let label = input::detect_isobaric(&ms3()?, true);
    if label.is_some() {
        log::info!(target: "protocol", "isobaric reporters found in the MS3 scans (SPS-MS3)");
    }
    label
}

pub(crate) fn ms3_carries_reporters(path: &Path, is_mzml: bool, is_raw: bool) -> bool {
    if !(is_mzml || is_raw) {
        return false;
    }
    let Some(ms3) = sample_spectra(path, is_mzml, false, is_raw, 3) else {
        return false;
    };
    let found = input::detect_isobaric(&ms3, true).is_some();
    if !found && !ms3.is_empty() {
        log::info!(
            target: "protocol",
            "no isobaric reporters in a sample of {} MS3 scans",
            ms3.len()
        );
    }
    found
}

pub(crate) fn sample_ms2_meta(
    path: &Path,
    is_mzml: bool,
    is_raw: bool,
    is_d: bool,
) -> input::Ms2MetaSample {
    const SAMPLE_N: usize = 1000;
    if is_mzml {
        return input::open_buf_maybe_gz(path)
            .map(|r| input::sample_mzml_ms2_meta(r, SAMPLE_N))
            .unwrap_or_default();
    }
    #[cfg(feature = "thermo")]
    if is_raw {
        return input::thermo::sample_ms2_meta(path, SAMPLE_N).unwrap_or_default();
    }
    #[cfg(feature = "timstof")]
    if is_d {
        return input::TimsTofReader::open(path)
            .map(|r| r.sample_ms2_meta(SAMPLE_N))
            .unwrap_or_default();
    }
    #[cfg(feature = "sciex")]
    if is_wiff_path(path) {
        return input::sciex::reader::sample_ms2_meta(path, SAMPLE_N).unwrap_or_default();
    }
    let _ = (is_raw, is_d);
    input::Ms2MetaSample::default()
}

pub(crate) fn sample_spectra(
    path: &Path,
    is_mzml: bool,
    is_mgf: bool,
    is_raw: bool,
    ms_level: u32,
) -> Option<Vec<Spectrum>> {
    const SAMPLE_N: usize = 1000;
    first_spectra(path, (is_mzml, is_mgf, is_raw), ms_level, SAMPLE_N)
}

/// Up to `n` spectra at `ms_level` from the start of the file (spread over the run for the MS3
/// of a Thermo .raw); `None` when the format or the level cannot be read.
pub(crate) fn first_spectra(
    path: &Path,
    (is_mzml, is_mgf, is_raw): (bool, bool, bool),
    ms_level: u32,
    n: usize,
) -> Option<Vec<Spectrum>> {
    if is_raw {
        #[cfg(feature = "thermo")]
        {
            let level = u8::try_from(ms_level).ok()?;
            let mut reader = input::ThermoRawReader::open(path).ok()?;
            if level >= 3 {
                return Some(reader.sample_level(level, n));
            }
            let reader = reader.with_ms_level(Some(level));
            return Some(reader.filter_map(Result::ok).take(n).collect());
        }
        #[cfg(not(feature = "thermo"))]
        return None;
    }
    if input_format_flags(path).2 {
        #[cfg(feature = "timstof")]
        {
            if ms_level != 2 {
                return None;
            }
            let reader = input::TimsTofReader::open(path).ok()?;
            return Some(reader.filter_map(Result::ok).take(n).collect());
        }
        #[cfg(not(feature = "timstof"))]
        return None;
    }
    if is_wiff_path(path) {
        #[cfg(feature = "sciex")]
        {
            let level = u8::try_from(ms_level).ok();
            let reader = input::SciexReader::open(path).ok()?.with_ms_level(level);
            return Some(reader.filter_map(Result::ok).take(n).collect());
        }
        #[cfg(not(feature = "sciex"))]
        return None;
    }
    if !(is_mzml || is_mgf) {
        return None;
    }
    if is_mzml && ms_level >= 3 && spectrum_ext_lower(path).as_deref() == Some("mzml") {
        if let Some(sample) = first_spectra_parallel(path, ms_level, n) {
            return Some(sample);
        }
    }
    let indices: HashSet<usize> = (0..n).collect();
    let loaded = load_spectra_by_index(path, is_mzml, ms_level, &indices, usize::MAX).ok()?;
    Some(loaded.into_values().collect())
}

/// The first `n` spectra at `ms_level` of an uncompressed mzML file, read in parallel pieces: the
/// spectra `load_spectra_by_index` reads one by one. A run without MS3 scans is read to its end
/// either way, which the pieces do on every thread. `None` when a spectrum fails to parse (the
/// sequential read then decides).
fn first_spectra_parallel(path: &Path, ms_level: u32, n: usize) -> Option<Vec<Spectrum>> {
    let (spectra, errors) =
        input::read_spectra_parallel(path, ms_level, ms_level, rayon::current_num_threads())
            .ok()?;
    errors
        .is_empty()
        .then(|| spectra.into_iter().take(n).collect())
}

/// `want` of `items` spread evenly over all of them, in their order; every item when there are
/// no more than `want`.
pub(crate) fn strided<T>(items: Vec<T>, want: usize) -> Vec<T> {
    let len = items.len();
    let want = want.min(len);
    let mut picked = (0..want).map(|i| i * len / want).peekable();
    items
        .into_iter()
        .enumerate()
        .filter(|(i, _)| picked.next_if_eq(i).is_some())
        .map(|(_, item)| item)
        .collect()
}

/// A sample of `want` spectra spread evenly across the run; `None` when the file cannot be
/// read that way (a parse error, the MS3 of a Thermo .raw, an MS level other than 2 of a format
/// read at MS2 only), and the caller then falls back to [`first_spectra`].
pub(crate) fn sample_spectra_strided(
    path: &Path,
    is_mzml: bool,
    is_raw: bool,
    ms_level: u32,
    want: usize,
) -> Option<Vec<Spectrum>> {
    if want == 0 {
        return None;
    }
    if is_raw {
        #[cfg(feature = "thermo")]
        {
            let level = u8::try_from(ms_level).ok()?;
            if level >= 3 {
                return None;
            }
            let reader = input::ThermoRawReader::open(path)
                .ok()?
                .with_ms_level(Some(level));
            let all: Vec<Spectrum> = reader.filter_map(Result::ok).collect();
            return (!all.is_empty()).then(|| strided(all, want));
        }
        #[cfg(not(feature = "thermo"))]
        return None;
    }
    let (_, _, _, is_mgf) = input_format_flags(path);
    if !(is_mzml || is_mgf) && ms_level != 2 {
        return None;
    }
    let meta = scan_spectrum_metadata(path, is_mzml, ms_level, usize::MAX).ok()?;
    let n = meta.len();
    if n == 0 {
        return None;
    }
    let indices: HashSet<usize> = strided((0..n).collect(), want).into_iter().collect();
    let loaded = load_spectra_by_index(path, is_mzml, ms_level, &indices, usize::MAX).ok()?;
    let mut ordered: Vec<(usize, Spectrum)> = loaded.into_iter().collect();
    ordered.sort_by_key(|(i, _)| *i);
    Some(ordered.into_iter().map(|(_, s)| s).collect())
}

pub(crate) fn tolerance_ppm_display(t: Tolerance) -> Option<f64> {
    match t {
        Tolerance::Ppm(v) => Some(v),
        Tolerance::Da(_) => None,
    }
}

pub(crate) fn run_precursor_calibration(
    spectrum_path: &Path,
    is_mzml: bool,
    ms_level: u32,
    bench_cap: usize,
    params: &SearchParams,
    prepared: &mut PreparedSearch<'_>,
) -> Result<CalibrationStats, Box<dyn std::error::Error>> {
    if params.precursor_cal_mode == PrecursorCalMode::Off {
        return Ok(CalibrationStats::default());
    }

    let t_cal = std::time::Instant::now();
    let meta = scan_spectrum_metadata(spectrum_path, is_mzml, ms_level, bench_cap)?;
    let spec_keys =
        build_spec_keys_from_metadata(&meta, params.charge_range.clone(), params.min_peaks);

    if spec_keys.len() < params.cal_min_spec_keys {
        log::warn!(
            target: "calibration",
            "Precursor mass calibration skipped ({} SpecKeys < {} threshold; elapsed: {:.2}s). \
             The sample is too small for a reliable calibration pre-pass.",
            spec_keys.len(),
            params.cal_min_spec_keys,
            t_cal.elapsed().as_secs_f64()
        );
        return Ok(CalibrationStats::default());
    }

    let sampled = sample_every_nth(
        &spec_keys,
        cal_constants::SAMPLING_STRIDE,
        cal_constants::MAX_SAMPLED,
    );
    let needed: HashSet<usize> = sampled.iter().map(|k| k.spectrum_idx).collect();
    let originals = load_spectra_by_index(spectrum_path, is_mzml, ms_level, &needed, bench_cap)?;

    let stats = learn_calibration_stats(&spec_keys, &originals, prepared, params);

    if stats.has_reliable_stats() {
        log::info!(
            target: "calibration",
            "Precursor mass shift learned: {:.3} ppm from {} confident PSMs (robust sigma {:.3} ppm; elapsed: {:.2}s)",
            stats.shift_ppm,
            stats.confident_psm_count,
            stats.robust_sigma_ppm,
            t_cal.elapsed().as_secs_f64()
        );
    } else {
        log::warn!(
            target: "calibration",
            "Precursor mass calibration skipped (insufficient confident PSMs: {} with PSMs, {} below RawScore floor, {} failed |residual|>50ppm; elapsed: {:.2}s)",
            stats.queues_with_psm,
            stats.rejected_low_score,
            stats.rejected_residual,
            t_cal.elapsed().as_secs_f64()
        );
    }
    Ok(stats)
}

/// Learns the precursor calibration of each spectrum file on its own spectra: the mass shift
/// and the tightened tolerance it searches with. A Thermo `.raw` file is searched without one.
pub(crate) fn learn_file_calibrations(
    paths: &[std::path::PathBuf],
    ms_level: u32,
    bench_cap: usize,
    params: &SearchParams,
    prepared: &mut PreparedSearch<'_>,
) -> Result<Vec<(f64, PrecursorTolerance)>, Box<dyn std::error::Error>> {
    let mut out = Vec::with_capacity(paths.len());
    for (i, path) in paths.iter().enumerate() {
        if paths.len() > 1 {
            log::info!(target: "calibration", "spectrum file {}/{}", i + 1, paths.len());
        }
        let (is_mzml, is_raw, _, _) = input_format_flags(path);
        let stats = if is_raw {
            log::warn!(
                target: "calibration",
                "--precursor-cal is not yet supported for Thermo .raw input; {} is searched \
                 without calibration",
                path.display()
            );
            CalibrationStats::default()
        } else {
            run_precursor_calibration(path, is_mzml, ms_level, bench_cap, params, prepared)?
        };
        let mut p = params.clone();
        p.precursor_mass_shift_ppm = apply_shift_for_mode(p.precursor_cal_mode, stats);
        apply_tightened_precursor_tolerance(&mut p, stats);
        let (before, after) = (params.precursor_tolerance, p.precursor_tolerance);
        let ppm = |t: PrecursorTolerance| {
            tolerance_ppm_display(t.left).zip(tolerance_ppm_display(t.right))
        };
        if let (Some((l0, r0)), Some((l1, r1))) = (ppm(before), ppm(after)) {
            if (l0, r0) != (l1, r1) {
                log::info!(
                    target: "calibration",
                    "Tightened precursor tolerance for main pass: left {l0:.3} ppm -> {l1:.3} ppm, \
                     right {r0:.3} ppm -> {r1:.3} ppm"
                );
            }
        }
        out.push((p.precursor_mass_shift_ppm, p.precursor_tolerance));
    }
    Ok(out)
}

/// The id and recorded activation of each of the first 64 MS2 spectra of an mzML file.
fn peek_mzml_activations(spectrum_path: &Path) -> Vec<(String, Option<ActivationMethod>)> {
    const MAX_PEEK: usize = 64;
    let Ok(file) = input::open_buf_maybe_gz(spectrum_path) else {
        return Vec::new();
    };
    MzMLReader::new(file)
        .take(MAX_PEEK)
        .filter_map(Result::ok)
        .map(|spec| (spec.title, spec.activation_method))
        .collect()
}

/// The most frequent activation among the `peeked` first MS2 spectra of a file, with one
/// warning when they record more than one.
fn dominant_activation(peeked: &[(String, Option<ActivationMethod>)]) -> Option<ActivationMethod> {
    let mut counts: HashMap<ActivationMethod, usize> = HashMap::new();
    for m in peeked.iter().filter_map(|(_, m)| *m) {
        *counts.entry(m).or_insert(0) += 1;
    }

    if counts.is_empty() {
        return None;
    }

    let dominant = counts
        .iter()
        .max_by_key(|(&m, &n)| (n, std::cmp::Reverse(m as u8)))
        .map(|(&m, _)| m)?;

    if counts.len() > 1 {
        let mut other_pairs: Vec<(ActivationMethod, usize)> = counts
            .iter()
            .filter(|(&m, _)| m != dominant)
            .map(|(&m, &n)| (m, n))
            .collect();
        other_pairs.sort_by_key(|a| std::cmp::Reverse(a.1));
        let total: usize = counts.values().sum();
        let dominant_count = counts[&dominant];
        log::warn!(
            target: "model",
            "mixed activation methods in input ({} different methods \
             across {} peeked MS2 spectra). The run is routed by the dominant = {} ({}/{}); \
             each scan is scored with the model of its own activation (not with --model or \
             --fragmentation). Other methods present: {}",
            counts.len(),
            total,
            dominant.name(),
            dominant_count,
            total,
            other_pairs
                .iter()
                .map(|(m, n)| format!("{}={}", m.name(), n))
                .collect::<Vec<_>>()
                .join(", "),
        );
    }

    Some(dominant)
}

/// The acquisition metadata of an mzML file. The activation is the dominant one of its first MS2
/// spectra; each spectrum's activation is paired, by spectrum id, with the analyser of the
/// instrument configuration it references, so the analyser is taken among the spectra of the
/// run's activation, as for a Thermo .raw file.
fn mzml_acquisition_metadata(spectrum_path: &Path) -> AcquisitionMetadata {
    let peeked = peek_mzml_activations(spectrum_path);
    let activation = dominant_activation(&peeked);
    let Ok(file) = input::open_buf_maybe_gz(spectrum_path) else {
        return AcquisitionMetadata::unpaired(activation, None);
    };
    let analysers = detect_ms2_analysers(file);
    if analysers.is_empty() {
        let analyser = input::open_buf_maybe_gz(spectrum_path)
            .ok()
            .and_then(detect_instrument_type);
        return AcquisitionMetadata::unpaired(activation, analyser);
    }
    let by_id: HashMap<&str, Option<ActivationMethod>> =
        peeked.iter().map(|(id, m)| (id.as_str(), *m)).collect();
    let mut tally = Ms2Tally::default();
    for (id, analyser) in &analysers {
        tally.add(by_id.get(id.as_str()).copied().flatten(), *analyser);
    }
    tally.warn_mixed_cid_analysers(spectrum_path);
    AcquisitionMetadata {
        activation,
        analyser: tally.analyser_of(activation),
        tally: Some(tally),
    }
}

/// The acquisition metadata of a spectrum file: its dominant MS2 activation and analyser, with
/// the per-scan tally where the format pairs them (Thermo .raw).
pub(crate) fn detect_acquisition_metadata(spectrum_path: &Path) -> AcquisitionMetadata {
    let (is_mzml, is_raw, is_d, _is_mgf) = input_format_flags(spectrum_path);
    if is_mzml {
        mzml_acquisition_metadata(spectrum_path)
    } else if is_raw {
        #[cfg(feature = "thermo")]
        {
            input::thermo::detect_activation_instrument(spectrum_path, 64)
        }
        #[cfg(not(feature = "thermo"))]
        {
            AcquisitionMetadata::default()
        }
    } else if is_d {
        AcquisitionMetadata::unpaired(Some(ActivationMethod::CID), Some(InstrumentType::TimsTOF))
    } else if is_wiff_path(spectrum_path) {
        #[cfg(feature = "sciex")]
        {
            let (activation, analyser) =
                input::sciex::reader::detect_activation_instrument(spectrum_path);
            AcquisitionMetadata::unpaired(activation, analyser)
        }
        #[cfg(not(feature = "sciex"))]
        {
            AcquisitionMetadata::default()
        }
    } else {
        AcquisitionMetadata::default()
    }
}

pub(crate) fn compare_with_first_input(
    first_path: &Path,
    first: (Option<ActivationMethod>, Option<InstrumentType>),
    other_path: &Path,
    other: (Option<ActivationMethod>, Option<InstrumentType>),
) -> Result<Option<String>, String> {
    let class = |i: InstrumentType| {
        if i.is_high_resolution() {
            "high"
        } else {
            "low"
        }
    };
    let label = |path: &Path, i: InstrumentType| {
        crate::acquisition::analyzer_label(i, input_format_flags(path).1)
    };
    let analyzer_name =
        |path: &Path, i: Option<InstrumentType>| i.map_or("not recorded", |i| label(path, i));
    let activation_name = |a: Option<ActivationMethod>| a.map_or("not recorded", |a| a.name());
    if let (Some(a), Some(b)) = (first.1, other.1) {
        if a.is_high_resolution() != b.is_high_resolution() {
            return Err(format!(
                "--spectrum inputs differ in fragment resolution: {} is {}-resolution MS2 ({}), \
                 {} is {}-resolution MS2 ({}). The model, the fragment tolerance and the score \
                 features are chosen once per search, from the first input; search these files \
                 separately.",
                first_path.display(),
                class(a),
                label(first_path, a),
                other_path.display(),
                class(b),
                label(other_path, b),
            ));
        }
    }
    if first == other {
        return Ok(None);
    }
    Ok(Some(format!(
        "WARN: {} differs from the first input {}: analyzer {} vs {}, dominant activation {} vs \
         {}. The run-level model and tolerances come from the first input.",
        other_path.display(),
        first_path.display(),
        analyzer_name(other_path, other.1),
        analyzer_name(first_path, first.1),
        activation_name(other.0),
        activation_name(first.0),
    )))
}

#[cfg(test)]
mod acquisition_metadata_tests {
    use super::{compare_with_first_input, detect_acquisition_metadata};
    use model::{activation::ActivationMethod, InstrumentType};
    use std::path::Path;

    const HCD: Option<ActivationMethod> = Some(ActivationMethod::HCD);
    const CID: Option<ActivationMethod> = Some(ActivationMethod::CID);

    fn compare(
        first: (Option<ActivationMethod>, Option<InstrumentType>),
        other: (Option<ActivationMethod>, Option<InstrumentType>),
    ) -> Result<Option<String>, String> {
        compare_with_first_input(Path::new("a.mzML"), first, Path::new("b.mzML"), other)
    }

    #[test]
    fn identical_inputs_are_silent() {
        let q = (HCD, Some(InstrumentType::QExactive));
        assert_eq!(compare(q, q), Ok(None));
        assert_eq!(compare((None, None), (None, None)), Ok(None));
    }

    #[test]
    fn different_resolution_classes_are_an_error() {
        let err = compare(
            (HCD, Some(InstrumentType::QExactive)),
            (CID, Some(InstrumentType::LowRes)),
        )
        .unwrap_err();
        assert!(
            err.contains("a.mzML is high-resolution MS2 (Orbitrap)"),
            "{err}"
        );
        assert!(
            err.contains("b.mzML is low-resolution MS2 (ion trap)"),
            "{err}"
        );
        assert!(compare(
            (None, Some(InstrumentType::LowRes)),
            (None, Some(InstrumentType::OrbitrapAstral)),
        )
        .is_err());
    }

    #[test]
    fn same_class_differences_are_a_warning() {
        let w = compare(
            (HCD, Some(InstrumentType::QExactive)),
            (HCD, Some(InstrumentType::OrbitrapAstral)),
        )
        .unwrap()
        .unwrap();
        assert!(
            w.contains("b.mzML differs from the first input a.mzML"),
            "{w}"
        );
        assert!(w.contains("analyzer Astral vs Orbitrap"), "{w}");
        let w = compare(
            (HCD, Some(InstrumentType::QExactive)),
            (CID, Some(InstrumentType::QExactive)),
        )
        .unwrap()
        .unwrap();
        assert!(w.contains("dominant activation CID vs HCD"), "{w}");
        let w = compare((HCD, Some(InstrumentType::QExactive)), (None, None))
            .unwrap()
            .unwrap();
        assert!(w.contains("analyzer not recorded vs"), "{w}");
    }

    /// An mzML file with one ion-trap and one Orbitrap configuration and one MS2 spectrum per
    /// `(activation term, configuration)` entry of `scans`.
    fn mixed_mzml(dir: &Path, scans: &[(&str, &str)]) -> std::path::PathBuf {
        let ic = |id: &str, analyser: &str| {
            format!(
                r#"<instrumentConfiguration id="{id}"><componentList count="1"><analyzer order="1">
                <cvParam accession="{analyser}" name="" value=""/></analyzer></componentList>
                </instrumentConfiguration>"#
            )
        };
        let bda = |array: &str, b64: &str| {
            format!(
                r#"<binaryDataArray><cvParam accession="MS:1000523" name="" value=""/>
                <cvParam accession="MS:1000576" name="" value=""/>
                <cvParam accession="{array}" name="" value=""/><binary>{b64}</binary>
                </binaryDataArray>"#
            )
        };
        let spectra: String = scans
            .iter()
            .enumerate()
            .map(|(i, (activation, ic_ref))| {
                format!(
                    r#"<spectrum index="{i}" id="scan={n}" defaultArrayLength="1">
                    <cvParam accession="MS:1000511" name="ms level" value="2"/>
                    <scanList count="1"><scan instrumentConfigurationRef="{ic_ref}"/></scanList>
                    <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
                    <cvParam accession="MS:1000744" name="" value="500.5"/></selectedIon>
                    </selectedIonList><activation><cvParam accession="{activation}" name=""
                    value=""/></activation></precursor></precursorList>
                    <binaryDataArrayList count="2">{mz}{int}</binaryDataArrayList></spectrum>"#,
                    n = i + 1,
                    mz = bda("MS:1000514", "AAAAAAAAWUA="),
                    int = bda("MS:1000515", "AAAAAABAj0A="),
                )
            })
            .collect();
        let xml = format!(
            r#"<?xml version="1.0" encoding="utf-8"?><mzML xmlns="http://psi.hupo.org/ms/mzml">
            <instrumentConfigurationList count="2">{}{}</instrumentConfigurationList>
            <run id="r" defaultInstrumentConfigurationRef="OT"><spectrumList count="{}">{spectra}
            </spectrumList></run></mzML>"#,
            ic("IT", "MS:1000291"),
            ic("OT", "MS:1000484"),
            scans.len()
        );
        let path = dir.join("mixed.mzML");
        std::fs::write(&path, xml).expect("write mzML");
        path
    }

    #[test]
    fn mzml_cid_takes_the_analyser_of_its_own_scans() {
        const CID_TERM: &str = "MS:1000133";
        const HCD_TERM: &str = "MS:1000422";
        let dir = tempfile::tempdir().expect("tempdir");
        let scans: Vec<(&str, &str)> = std::iter::repeat_n((CID_TERM, "IT"), 30)
            .chain(std::iter::repeat_n((CID_TERM, "OT"), 4))
            .chain(std::iter::repeat_n((HCD_TERM, "OT"), 30))
            .collect();
        let meta = detect_acquisition_metadata(&mixed_mzml(dir.path(), &scans));
        assert_eq!(
            (meta.activation, meta.analyser),
            (CID, Some(InstrumentType::LowRes))
        );
        assert_eq!(meta.tally.as_ref().map(|t| t.scans()), Some(64));
        assert_eq!(meta.records(ActivationMethod::HCD), Some(true));
        assert_eq!(
            meta.for_activation(HCD),
            (CID, Some(InstrumentType::QExactive))
        );
    }

    #[test]
    fn mzml_with_one_analyser_keeps_it() {
        let dir = tempfile::tempdir().expect("tempdir");
        let scans = vec![("MS:1000133", "OT"); 10];
        let meta = detect_acquisition_metadata(&mixed_mzml(dir.path(), &scans));
        assert_eq!(
            (meta.activation, meta.analyser),
            (CID, Some(InstrumentType::QExactive))
        );
    }

    #[test]
    fn mgf_has_no_acquisition_metadata() {
        let meta = detect_acquisition_metadata(Path::new("no-such-file.mgf"));
        assert_eq!((meta.activation, meta.analyser), (None, None));
        assert!(meta.tally.is_none());
    }
}

#[cfg(test)]
mod require_spectra_tests {
    use super::{require_spectra, with_first_read_error, without_precursor_warning};

    #[test]
    fn the_first_read_error_is_appended() {
        assert_eq!(with_first_read_error("none.".into(), &[]), "none.");
        let m = with_first_read_error("none.".into(), &["bad table".into(), "x".into()]);
        assert_eq!(m, "none. First read error: bad table");
    }
    use std::path::Path;

    #[test]
    fn a_file_with_spectra_passes() {
        assert!(require_spectra(Path::new("run.raw"), 2, 1).is_ok());
    }

    #[test]
    fn scans_without_a_precursor_mz_are_reported_by_file_and_count() {
        assert_eq!(without_precursor_warning(Path::new("run.d"), 0), None);
        let warning = without_precursor_warning(Path::new("dir/run.d"), 7).unwrap();
        assert!(
            warning.contains("dir/run.d") && warning.contains("7 fragment scans"),
            "{warning}"
        );
    }

    #[test]
    fn an_empty_file_is_an_error_naming_the_file_and_format() {
        for (file, format) in [
            ("dir/run.raw", "Thermo .raw"),
            ("dir/run.mzML", "mzML"),
            ("dir/run.mzML.gz", "mzML"),
            ("dir/run.mgf", "MGF"),
            ("dir/run.d", "Bruker .d"),
            ("dir/run.wiff", "SCIEX .wiff"),
        ] {
            let err = require_spectra(Path::new(file), 2, 0).unwrap_err();
            assert!(err.contains(file) && err.contains(format), "{err}");
            assert!(err.contains("MS2"), "{err}");
        }
        let err = require_spectra(Path::new("run.mzML"), 3, 0).unwrap_err();
        assert!(err.contains("MS3"), "{err}");
    }
}

#[cfg(test)]
mod d_index_tests {
    use super::{d_load_by_index, d_metadata, Spectrum};
    use std::collections::HashSet;

    fn items() -> impl Iterator<Item = Result<Spectrum, String>> {
        (1..=5).map(|z| {
            if z == 2 {
                return Err("frame could not be decoded".to_string());
            }
            Ok(Spectrum {
                precursor_charge: Some(z),
                peaks: vec![(100.0, 1.0); z as usize],
                ..Default::default()
            })
        })
    }

    #[test]
    fn both_pre_passes_number_the_readable_spectra_alike() {
        let meta = d_metadata(items(), usize::MAX);
        let charges: Vec<Option<i32>> = meta.iter().map(|m| m.precursor_charge).collect();
        assert_eq!(charges, vec![Some(1), Some(3), Some(4), Some(5)]);
        let all: HashSet<usize> = (0..meta.len()).collect();
        let loaded = d_load_by_index(items(), &all, usize::MAX);
        assert_eq!(loaded.len(), meta.len());
        for (idx, m) in meta.iter().enumerate() {
            assert_eq!(loaded[&idx].precursor_charge, m.precursor_charge);
            assert_eq!(loaded[&idx].peaks.len(), m.num_peaks);
        }
    }

    #[test]
    fn the_bench_cap_counts_readable_spectra() {
        let meta = d_metadata(items(), 2);
        assert_eq!(meta.len(), 2);
        let loaded = d_load_by_index(items(), &HashSet::from([1]), 2);
        assert_eq!(loaded[&1].precursor_charge, Some(3));
        assert!(d_load_by_index(items(), &HashSet::from([2]), 2).is_empty());
    }
}

#[cfg(test)]
mod format_routing_tests {
    use super::input_format_flags;
    use std::path::Path;

    #[test]
    fn gz_is_routed_by_the_underlying_extension() {
        assert_eq!(
            input_format_flags(Path::new("x/foo.mzML.gz")),
            (true, false, false, false)
        );
        assert_eq!(
            input_format_flags(Path::new("foo.MGF.GZ")),
            (false, false, false, true)
        );
        assert_eq!(
            input_format_flags(Path::new("foo.mzML")),
            (true, false, false, false)
        );
        assert_eq!(
            input_format_flags(Path::new("foo.raw")),
            (false, true, false, false)
        );
        assert_eq!(
            input_format_flags(Path::new("run.d")),
            (false, false, true, false)
        );
        assert_eq!(
            input_format_flags(Path::new("foo.mgf")),
            (false, false, false, true)
        );
        assert_eq!(
            input_format_flags(Path::new("foo.wiff")),
            (false, false, false, false)
        );
        assert!(super::is_wiff_path(Path::new("foo.WIFF")));
    }
}

#[cfg(test)]
mod title_tests {
    use super::prefix_spectrum_titles;
    use model::Spectrum;

    fn titled(title: &str, scan: Option<i32>) -> Spectrum {
        Spectrum {
            title: title.to_string(),
            scan,
            ..Default::default()
        }
    }

    #[test]
    fn titles_get_the_prefix_and_untitled_spectra_their_scan() {
        let mut spectra = vec![titled("Scan 42", Some(42)), titled("", Some(7))];
        prefix_spectrum_titles(&mut spectra, "run/");
        assert_eq!(spectra[0].title, "run/Scan 42");
        assert_eq!(spectra[1].title, "run/scan=7");
    }

    #[test]
    fn column_and_row_separators_in_a_title_become_spaces() {
        let mut spectra = vec![titled("a\tb\r\nc", Some(1))];
        prefix_spectrum_titles(&mut spectra, "ru\tn/");
        assert_eq!(spectra[0].title, "ru n/a b  c");
    }
}

#[cfg(test)]
mod strided_sample_tests {
    use super::{first_spectra, sample_spectra_strided, strided};

    #[test]
    fn a_strided_sample_spans_the_whole_run_in_order() {
        let s = strided((0..10_000).collect::<Vec<usize>>(), 1_000);
        assert_eq!(s.len(), 1_000);
        assert_eq!(s[0], 0);
        assert_eq!(s[999], 9_990);
        assert!(s.windows(2).all(|w| w[1] - w[0] == 10));
    }

    #[test]
    fn a_sample_of_more_than_half_the_run_reaches_its_end() {
        for run in [5_001usize, 7_500, 9_999, 12_499] {
            let s = strided((0..run).collect::<Vec<usize>>(), 5_000);
            assert_eq!(s.len(), 5_000);
            assert_eq!(s[0], 0);
            assert!(s[4_999] + 3 >= run, "{} of {run}", s[4_999]);
            assert!(s.windows(2).all(|w| w[1] > w[0] && w[1] - w[0] <= 3));
        }
    }

    #[test]
    fn a_sample_larger_than_the_run_keeps_every_spectrum() {
        assert_eq!(strided(vec![1, 2, 3], 5), vec![1, 2, 3]);
        assert!(strided(Vec::<u8>::new(), 5).is_empty());
    }

    fn mgf_of(spectra: usize) -> tempfile::NamedTempFile {
        use std::io::Write;
        let mut file = tempfile::Builder::new().suffix(".mgf").tempfile().unwrap();
        for i in 0..spectra {
            write!(
                file,
                "BEGIN IONS\nTITLE=s{i}\nPEPMASS=500.25\nCHARGE=2+\n100.0 1.0\n200.0 2.0\nEND IONS\n"
            )
            .unwrap();
        }
        file.flush().unwrap();
        file
    }

    #[test]
    fn an_mgf_sample_has_the_requested_size_and_spans_the_run() {
        let file = mgf_of(6_000);
        let sample = sample_spectra_strided(file.path(), false, false, 2, 2_000).unwrap();
        assert_eq!(sample.len(), 2_000);
        assert_eq!(sample[0].title, "s0");
        assert_eq!(sample[1_999].title, "s5997");
    }

    #[test]
    fn the_first_spectra_of_an_mgf_are_as_many_as_requested() {
        let file = mgf_of(1_600);
        let first = first_spectra(file.path(), (false, true, false), 2, 1_500).unwrap();
        assert_eq!(first.len(), 1_500);
    }
}
