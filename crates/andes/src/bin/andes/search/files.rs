//! Reading and searching one input file of a search (mzML, MGF, Thermo .raw, Bruker .d): the
//! parser threads, the chunked search, monoisotopic correction and MS1/MS3 capture.

use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;
use std::thread;

use input::{Ms1Link, MzMLReader};
use model::Spectrum;
use search::fragments::index::{
    index_chunk_len, index_order_mass, INDEX_CHUNK_SIZE, INDEX_SLICE_MAX_DA,
};
use search::precursor::monoisotopic::{MonoCorrection, MonoParams};
use search::engine::OpenSpectrumShortlists;
use search::params::WindowSearch;
use search::{PreparedSearch, SearchParams, TopNQueue};

use super::calibrate::{
    calibrate_dia_rt, fragment_error_sample, recalibrate_dia_ms1, FragmentErrorMeasurer,
    DIA_PASEF_MS1_WINDOW_PPM,
};
use super::outputs::xl_precursor_snap;
use super::stream::{spawn_streamed, StreamSettings, StreamedRead, STREAM_CHANNEL_CHUNKS};
use super::{Ms1Peaks, CHUNK_SIZE};
use crate::cli::Cli;
use crate::monoisotopic::{correct_chunk, MonoDump, MonoStats};
use crate::quant::run::{QuantCollector, RunScans};
use crate::report_search_progress;
use crate::spectra::{
    input_format_flags, is_wiff_path, merge_parse_stats, prefix_spectrum_titles, require_spectra,
    send_linked_chunks, title_prefix_for, title_run, ParseStats,
};

/// The most readers a Thermo .raw read uses at once (each on its own thread).
#[cfg(feature = "thermo")]
pub(super) const THERMO_READERS_MAX: usize = 4;

/// The split counters of a search (split events, pieces built from them), read before a
/// file's chunks are searched.
fn index_split_counts(prepared: &PreparedSearch) -> (usize, usize) {
    (prepared.index_splits(), prepared.index_split_pieces())
}

/// Logs how one file's spectra were chunked for the fragment index: the width every chunk
/// started at, how many chunks were split because their index did not fit the memory budget
/// and how many pieces those splits built, counted since `before`.
fn log_index_chunks(n_spectra: usize, prepared: &PreparedSearch, before: (usize, usize)) {
    let (splits, pieces) = index_split_counts(prepared);
    log::info!(
        target: "fragment-index",
        "{n_spectra} spectra searched by precursor mass in chunks of <= {INDEX_CHUNK_SIZE} \
         spectra, start width {INDEX_SLICE_MAX_DA:.0} Da, {} chunk splits into {} pieces to \
         fit the memory budget",
        splits - before.0,
        pieces - before.1
    );
}

fn is_gzip_path(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
}

/// Minimum first parser chunk size for building the calibration sample shortlists first.
const OPEN_SAMPLE_FIRST_MIN_CHUNK: usize = 4000;
/// Minimum file spectrum count for building the calibration sample shortlists first.
const OPEN_SAMPLE_FIRST_MIN_SPECTRA: usize = 8000;

#[allow(clippy::too_many_arguments)]
fn score_mass_ordered(
    prepared: &PreparedSearch,
    mut pending: Vec<Spectrum>,
    span_da: f64,
    all_spectra: &mut Vec<Spectrum>,
    all_queues: &mut Vec<TopNQueue>,
    t_search_start: std::time::Instant,
    keep_peaks: bool,
    mut quant: Option<&mut QuantCollector>,
    measurer: &mut FragmentErrorMeasurer,
) -> Result<(), String> {
    if prepared.params.dia {
        prepared.set_dia_rt_prior(None);
    }
    let open_search = prepared.open_shortlists_enabled();
    if open_search {
        pending.sort_by(|a, b| index_order_mass(a).total_cmp(&index_order_mass(b)));
    }
    let before_tol = prepared.scorer.feature_match_tolerance();
    let before_offset = prepared.scorer.fragment_recentre_ppm();
    let mut open_shortlists: Option<Vec<OpenSpectrumShortlists>> = if open_search {
        Some(prepared.open_shortlists(&pending, prepared.params))
    } else {
        None
    };
    let materialized = prepared.materialized_len();
    measurer.measure(
        prepared,
        pending.iter(),
        Some(span_da),
        open_shortlists.as_deref(),
    )?;
    if prepared.params.dia {
        calibrate_dia_rt(prepared, &pending, span_da);
    }
    prepared.truncate_materialized(materialized);
    crate::memory::release_free_memory();
    let window_search = prepared.params.window != WindowSearch::Off;
    let order_mass = |s: &Spectrum| {
        if window_search {
            2.0 * s.precursor_mz
        } else {
            index_order_mass(s)
        }
    };
    if !open_search {
        pending.sort_by(|a, b| order_mass(a).total_cmp(&order_mass(b)));
    } else if before_tol != prepared.scorer.feature_match_tolerance()
        || before_offset != prepared.scorer.fragment_recentre_ppm()
    {
        open_shortlists = Some(prepared.open_shortlists(&pending, prepared.params));
    }
    let n_pending = pending.len();
    let splits_before = index_split_counts(prepared);
    let mut rest = pending;
    while !rest.is_empty() {
        let take = index_chunk_len(&rest, order_mass, span_da);
        let chunk: Vec<Spectrum> = rest.drain(..take).collect();
        let offset = all_spectra.len();
        let queues = match open_shortlists.as_mut() {
            Some(shortlists) => {
                let chunk_shortlists: Vec<OpenSpectrumShortlists> =
                    shortlists.drain(..take).collect();
                prepared.run_chunk_open(&chunk, offset, &chunk_shortlists, prepared.params)
            }
            None => prepared.run_chunk(&chunk, offset),
        };
        all_queues.extend(queues);
        for mut spec in chunk.into_iter() {
            if let Some(q) = quant.as_deref_mut() {
                q.on_spectrum(&spec);
            }
            if !keep_peaks {
                spec.peaks = Vec::new();
            }
            all_spectra.push(spec);
        }
        report_search_progress(all_spectra.len(), t_search_start);
    }
    log_index_chunks(n_pending, prepared, splits_before);
    if prepared.params.dia {
        prepared.set_dia_rt_prior(None);
    }
    Ok(())
}

/// What every input file of a search shares: the flags, the resolved and per-file parameters,
/// the inputs, and the switches `run` derives before the search loop.
#[derive(Clone, Copy)]
pub(super) struct FileInputs<'a> {
    pub(super) cli: &'a Cli,
    pub(super) params: &'a SearchParams,
    pub(super) file_params: &'a [SearchParams],
    pub(super) spectrum_paths: &'a [PathBuf],
    pub(super) bench_cap: usize,
    pub(super) bench_mode: bool,
    pub(super) chimeric_active: bool,
    pub(super) mono_active: bool,
    pub(super) mono_params: &'a MonoParams,
    pub(super) ms1_input: bool,
    pub(super) ms_level_u32: u32,
    pub(super) keep_peaks: bool,
    pub(super) standalone: bool,
    pub(super) t_search_start: std::time::Instant,
    pub(super) xl_ms3_capture: bool,
}

/// What the search loop accumulates over the input files.
pub(super) struct FileOutputs {
    pub(super) all_spectra: Vec<Spectrum>,
    pub(super) all_queues: Vec<TopNQueue>,
    pub(super) run_ends: Vec<usize>,
    pub(super) dia_ms1: Vec<Vec<model::scan::Ms1Scan>>,
    /// Each DIA run's scan 1/K0 tables (empty without ion mobility).
    pub(super) dia_scan_k0: Vec<input::DiaScanMobility>,
    pub(super) xl_ms3: Vec<Vec<model::scan::ProductScan>>,
    pub(super) xl_snapped: usize,
    pub(super) xl_snap_files: usize,
    pub(super) parse_stats: ParseStats,
    pub(super) mono_table: Vec<Option<MonoCorrection>>,
    pub(super) mono_stats: MonoStats,
    pub(super) mono_dump: Option<MonoDump>,
    /// The first file's streamed read, started before the candidate index was built.
    pub(super) prefetched: Option<StreamedRead>,
}

impl FileOutputs {
    /// Empty outputs for a search of `n_files` files, writing the monoisotopic dump to `mono_dump`.
    pub(super) fn new(n_files: usize, mono_dump: Option<MonoDump>) -> Self {
        FileOutputs {
            all_spectra: Vec::new(),
            all_queues: Vec::new(),
            run_ends: Vec::with_capacity(n_files),
            dia_ms1: Vec::new(),
            dia_scan_k0: Vec::new(),
            xl_ms3: Vec::new(),
            xl_snapped: 0,
            xl_snap_files: 0,
            parse_stats: ParseStats::default(),
            mono_table: Vec::new(),
            mono_stats: MonoStats::default(),
            mono_dump,
            prefetched: None,
        }
    }
}

/// Reads, searches and records one input file of `run`: its spectra and queues are appended to
/// `outputs`, its quantification scans go to `quant`.
pub(super) fn search_file<'a>(
    file_inputs: &FileInputs<'a>,
    outputs: &mut FileOutputs,
    prepared: &mut PreparedSearch<'a>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    file_idx: usize,
    input_path: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let FileInputs {
        cli,
        file_params,
        spectrum_paths,
        bench_cap,
        bench_mode,
        chimeric_active,
        mono_active,
        ms1_input,
        xl_ms3_capture,
        ..
    } = *file_inputs;
    if let Some(p) = file_params.get(file_idx) {
        prepared.params = p;
    }
    measurer.start_file(prepared);
    let remaining_cap = if bench_mode {
        bench_cap.saturating_sub(outputs.all_spectra.len())
    } else {
        usize::MAX
    };

    let (file_is_mzml, file_is_raw, file_is_d, _file_is_mgf) = input_format_flags(input_path);
    let title_prefix = title_prefix_for(title_run(input_path));

    if spectrum_paths.len() > 1 {
        log::info!(
            target: "input",
            "spectrum file {}/{}: {}",
            file_idx + 1,
            spectrum_paths.len(),
            input_path.display()
        );
    }

    let file_is_wiff = is_wiff_path(input_path);
    let file_ms1 = file_is_mzml || file_is_raw || file_is_d || file_is_wiff;
    let file_snap = xl_precursor_snap(cli.xl.is_some(), cli.ms_level, file_is_mzml, file_is_raw);
    outputs.xl_snap_files += usize::from(file_snap);
    let file_linked = file_reads_linked(cli, ms1_input, input_path);
    if (chimeric_active || mono_active) && !file_ms1 {
        return Err(format!(
            "{} only supports mzML/.raw/.d/.wiff inputs, got {}",
            if chimeric_active {
                "--chimeric"
            } else {
                "--precursor-mono"
            },
            input_path.display()
        )
        .into());
    }

    let spectra_before = outputs.all_spectra.len();
    let mut run_scans = RunScans::default();
    let locals = FileLocals {
        input_path,
        remaining_cap,
        file_is_mzml,
        file_is_d,
        file_is_wiff,
        title_prefix: &title_prefix,
        file_snap,
    };
    let route = read_route(file_inputs, quant.as_ref(), &locals, file_linked);
    let prefetched = outputs.prefetched.take().filter(|_| file_idx == 0);
    let file_stats = match route {
        ReadRoute::Linked => search_linked(
            file_inputs,
            outputs,
            prepared,
            measurer,
            quant,
            &locals,
            &mut run_scans,
        )?,
        ReadRoute::Indexed => {
            search_indexed(file_inputs, outputs, prepared, measurer, quant, &locals)?
        }
        ReadRoute::IndexedMs1 | ReadRoute::Enumerated => {
            let read_ms1 = route == ReadRoute::IndexedMs1;
            let indexed = if read_ms1 {
                search_indexed_ms1(
                    file_inputs,
                    outputs,
                    prepared,
                    measurer,
                    quant,
                    &locals,
                    &mut run_scans,
                )?
            } else {
                None
            };
            match indexed {
                Some(stats) => stats,
                None => search_enumerated(
                    file_inputs,
                    outputs,
                    prepared,
                    measurer,
                    quant,
                    &locals,
                    &mut run_scans,
                    prefetched,
                )?,
            }
        }
    };
    let FileOutputs {
        all_spectra,
        run_ends,
        dia_ms1,
        dia_scan_k0,
        xl_ms3,
        parse_stats,
        ..
    } = outputs;
    require_spectra(
        input_path,
        if file_linked { 2 } else { cli.ms_level },
        all_spectra.len() - spectra_before,
    )
    .map_err(|e| crate::spectra::with_first_read_error(e, &file_stats.first_errors))?;
    if let Some(warning) =
        crate::spectra::without_precursor_warning(input_path, file_stats.without_precursor)
    {
        log::warn!(target: "search", "{warning}");
    }
    merge_parse_stats(parse_stats, file_stats);
    if cli.window_search() {
        drop(prepared.take_dia_ms1());
    }
    if cli.dia {
        dia_scan_k0.push(prepared.take_dia_scan_mobility());
        let gated = prepared.take_dia_ms1();
        dia_ms1.push(if !gated.is_empty() {
            gated
        } else if quant.is_some() {
            run_scans.ms1.clone()
        } else {
            std::mem::take(&mut run_scans.ms1)
        });
    }
    if xl_ms3_capture {
        let ms3 = std::mem::take(&mut run_scans.ms3);
        let n = ms3.len();
        let linked = crate::xl::link_ms3(
            &all_spectra[spectra_before..],
            spectra_before,
            title_prefix.as_deref(),
            ms3,
            xl_ms3,
        );
        if n > 0 {
            log::info!(
                target: "xl",
                "{} MS3 scans, {} linked to an MS2 scan of {}",
                n,
                linked,
                input_path.display()
            );
        }
    }
    if let Some(q) = quant.as_mut() {
        q.finish_file(
            input_path,
            title_prefix.as_deref(),
            run_scans,
            all_spectra.len(),
        )?;
    }
    run_ends.push(all_spectra.len());
    Ok(())
}

/// Whether a file reads its MS1 scans with its MS2 scans: MS1 input (chimeric, monoisotopic
/// correction) of an mzML/.raw/.d file, or the cross-link precursor snap.
pub(super) fn file_reads_linked(cli: &Cli, ms1_input: bool, path: &Path) -> bool {
    let (is_mzml, is_raw, is_d, _) = input_format_flags(path);
    (ms1_input && (is_mzml || is_raw || is_d || is_wiff_path(path)))
        || xl_precursor_snap(cli.xl.is_some(), cli.ms_level, is_mzml, is_raw)
}

/// The per-file values the read-and-search helpers of `search_file` share.
#[derive(Clone, Copy)]
struct FileLocals<'l> {
    input_path: &'l Path,
    remaining_cap: usize,
    file_is_mzml: bool,
    file_is_d: bool,
    file_is_wiff: bool,
    title_prefix: &'l Option<String>,
    file_snap: bool,
}

/// The parse statistics and the run scans a parser thread returns.
type Ms1Parsed = (ParseStats, RunScans);

/// What the MS1-linked parser thread of `search_linked` owns: the file, the spectrum cap, the
/// reader settings and what to capture.
struct LinkedRead {
    spectrum_path: PathBuf,
    cap: usize,
    mslevel: u32,
    capture_ms1: bool,
    capture_context: bool,
    capture_noise: bool,
    parallel_read: bool,
    threads: usize,
    capture_product: bool,
    file_is_mzml: bool,
    file_is_d: bool,
    file_is_wiff: bool,
    #[cfg(feature = "timstof")]
    dia_mobility_slices: usize,
}

/// Parses an MS1-linked file (mzML in parallel or streamed, Bruker .d, Thermo .raw) and sends its
/// MS2 chunks, each with its MS1 link, to `tx`.
fn parse_linked(
    read: LinkedRead,
    tx: std::sync::mpsc::SyncSender<(Vec<Spectrum>, Ms1Link)>,
) -> Result<Ms1Parsed, String> {
    let LinkedRead {
        spectrum_path,
        cap,
        mslevel,
        capture_ms1,
        capture_context,
        capture_noise,
        parallel_read,
        threads,
        capture_product,
        file_is_mzml,
        file_is_d,
        file_is_wiff,
        #[cfg(feature = "timstof")]
        dia_mobility_slices,
    } = read;
    let linked = if parallel_read {
        input::mzml::read_ms1_linked_parallel(
            &spectrum_path,
            threads,
            capture_context,
            capture_noise,
            false,
        )
        .map_err(|e| format!("read mzML: {e}"))?
    } else {
        None
    };
    if let Some(read) = linked {
        send_linked_chunks(
            read.spectra,
            &read.ms2_to_ms1,
            &read.run_ms1,
            CHUNK_SIZE,
            &tx,
        );
        let scans = RunScans {
            ms1: read.run_ms1,
            ms3: Vec::new(),
            contexts: read.contexts,
            scan_mobility: input::DiaScanMobility::default(),
        };
        let stats = ParseStats {
            without_precursor: read.without_precursor,
            ..ParseStats::default()
        };
        Ok((stats, scans))
    } else if file_is_mzml {
        let mut reader = MzMLReader::new(
            input::open_buf_maybe_gz(&spectrum_path).map_err(|e| format!("open mzML: {e}"))?,
        )
        .with_ms_level_range(mslevel, mslevel)
        .with_ms1_capture(true)
        .with_run_ms1_capture(capture_ms1)
        .with_product_scan_capture(capture_product)
        .with_scan_context_capture(capture_context)
        .with_noise_capture(capture_noise);
        let (errc, errs) = reader.read_with_ms1_chunked(CHUNK_SIZE, cap, |chunk, link| {
            let _ = tx.send((chunk, link));
        });
        let scans = RunScans {
            ms1: reader.take_run_ms1(),
            ms3: reader.take_product_scans(),
            contexts: reader.take_scan_contexts(),
            scan_mobility: input::DiaScanMobility::default(),
        };
        let stats = ParseStats {
            error_count: errc,
            first_errors: errs,
            without_precursor: reader.without_precursor(),
        };
        Ok((stats, scans))
    } else if file_is_d {
        #[cfg(feature = "timstof")]
        {
            let mut reader = input::TimsTofReader::open(&spectrum_path)
                .map_err(|e| format!("open Bruker .d: {e}"))?
                .with_dia_mobility_slices(dia_mobility_slices)
                .with_run_ms1_capture(capture_ms1)
                .with_ms1_mobility(true)
                .with_scan_context_capture(capture_context);
            let (errc, errs) = reader.read_with_ms1_chunked(CHUNK_SIZE, cap, |chunk, link| {
                let _ = tx.send((chunk, link));
            });
            let scan_mobility = reader.dia_scan_mobility();
            let scans = RunScans {
                ms1: reader.take_run_ms1(),
                ms3: Vec::new(),
                contexts: reader.take_scan_contexts(),
                scan_mobility,
            };
            let stats = ParseStats {
                error_count: errc,
                first_errors: errs,
                without_precursor: reader.without_precursor(),
            };
            Ok((stats, scans))
        }
        #[cfg(not(feature = "timstof"))]
        {
            Err("this andes build has no Bruker .d (timsTOF) support; \
                 rebuild with `--features timstof`."
                .to_string())
        }
    } else if file_is_wiff {
        #[cfg(feature = "sciex")]
        {
            let mut reader = input::SciexReader::open(&spectrum_path)
                .map_err(|e| format!("open SCIEX .wiff: {e}"))?
                .with_ms_level(u8::try_from(mslevel).ok())
                .with_run_ms1_capture(capture_ms1)
                .with_scan_context_capture(capture_context);
            let (errc, errs) = reader.read_with_ms1_chunked(CHUNK_SIZE, cap, |chunk, link| {
                let _ = tx.send((chunk, link));
            });
            let scans = RunScans {
                ms1: reader.take_run_ms1(),
                ms3: Vec::new(),
                contexts: reader.take_scan_contexts(),
                scan_mobility: Default::default(),
            };
            let stats = ParseStats {
                error_count: errc,
                first_errors: errs,
                without_precursor: 0,
            };
            Ok((stats, scans))
        }
        #[cfg(not(feature = "sciex"))]
        {
            Err("this andes build has no SCIEX .wiff support; rebuild with \
                 `--features sciex`."
                .to_string())
        }
    } else {
        #[cfg(feature = "thermo")]
        {
            let mut reader = input::ThermoRawReader::open(&spectrum_path)
                .map_err(|e| format!("open Thermo .raw: {e}"))?
                .with_parallel_reads(threads.clamp(1, THERMO_READERS_MAX))
                .with_run_ms1_capture(capture_ms1)
                .with_product_scan_capture(capture_product)
                .with_scan_context_capture(capture_context)
                .with_noise_capture(capture_noise);
            let (errc, errs) = reader.read_with_ms1_chunked(CHUNK_SIZE, cap, |chunk, link| {
                let _ = tx.send((chunk, link));
            });
            let scans = RunScans {
                ms1: reader.take_run_ms1(),
                ms3: reader.take_product_scans(),
                contexts: reader.take_scan_contexts(),
                scan_mobility: input::DiaScanMobility::default(),
            };
            let stats = ParseStats {
                error_count: errc,
                first_errors: errs,
                without_precursor: reader.without_precursor(),
            };
            Ok((stats, scans))
        }
        #[cfg(not(feature = "thermo"))]
        {
            Err("this andes build has no Thermo .raw support; \
                 rebuild with `--features thermo`."
                .to_string())
        }
    }
}

/// Snaps each MS2 precursor m/z in a chunk to the nearest linked MS1 peak.
fn snap_chunk_precursors(chunk_spectra: &mut [Spectrum], chunk_link: &Ms1Link, snapped: &mut usize) {
    for (i, spec) in chunk_spectra.iter_mut().enumerate() {
        let ms1 = chunk_link
            .ms2_to_ms1
            .get(i)
            .copied()
            .flatten()
            .and_then(|m| chunk_link.ms1_peaks.get(m));
        if let Some(mz) = ms1.and_then(|p| {
            search::precursor::monoisotopic::snap_precursor_mz(
                p,
                spec.precursor_mz,
                search::crosslinks::PRECURSOR_SNAP_PPM,
                search::crosslinks::PRECURSOR_SNAP_RATIO,
            )
        }) {
            spec.precursor_mz = mz;
            *snapped += 1;
        }
    }
}

/// Runs the open search of one file after its stream has been read: finds the shortlists, measures fragment error on the calibration sample, and scores
/// the spectra in chunks.
#[allow(clippy::too_many_arguments)]
fn search_open(
    prepared: &PreparedSearch,
    pending_open: Vec<Spectrum>,
    first_open_chunk: Option<usize>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    all_spectra: &mut Vec<Spectrum>,
    all_queues: &mut Vec<TopNQueue>,
    keep_peaks: bool,
    standalone: bool,
    t_search_start: std::time::Instant,
) -> Result<(), String> {
    let sample_first = measurer.enabled
        && first_open_chunk.is_some_and(|n| n >= OPEN_SAMPLE_FIRST_MIN_CHUNK)
        && pending_open.len() >= OPEN_SAMPLE_FIRST_MIN_SPECTRA;
    let mut shortlists = if sample_first {
        let first_len = first_open_chunk.unwrap_or(0);
        let sample = fragment_error_sample(pending_open[..first_len].iter());
        let sample_shortlists = prepared.open_shortlists(&sample, prepared.params);
        measurer.measure(
            prepared,
            sample.iter(),
            None,
            Some(&sample_shortlists),
        )?;
        prepared.open_shortlists(&pending_open, prepared.params)
    } else {
        let before_tol = prepared.scorer.feature_match_tolerance();
        let before_offset = prepared.scorer.fragment_recentre_ppm();
        let mut shortlists = prepared.open_shortlists(&pending_open, prepared.params);
        if let Some(first_len) = first_open_chunk {
            measurer.measure(
                prepared,
                pending_open[..first_len].iter(),
                None,
                Some(&shortlists[..first_len]),
            )?;
        }
        if before_tol != prepared.scorer.feature_match_tolerance()
            || before_offset != prepared.scorer.fragment_recentre_ppm()
        {
            shortlists = prepared.open_shortlists(&pending_open, prepared.params);
        }
        shortlists
    };
    let mut rest = pending_open;
    while !rest.is_empty() {
        let take = CHUNK_SIZE.min(rest.len());
        let chunk: Vec<Spectrum> = rest.drain(..take).collect();
        let chunk_shortlists: Vec<OpenSpectrumShortlists> =
            shortlists.drain(..take).collect();
        let offset = all_spectra.len();
        let queues =
            prepared.run_chunk_open(&chunk, offset, &chunk_shortlists, prepared.params);
        all_queues.extend(queues);
        for mut spec in chunk.into_iter() {
            if let Some(q) = quant.as_mut() {
                q.on_spectrum(&spec);
            }
            if !keep_peaks && !standalone {
                spec.peaks = Vec::new();
            }
            all_spectra.push(spec);
        }
        report_search_progress(all_spectra.len(), t_search_start);
    }
    Ok(())
}

/// Reads a file whose MS1 scans are linked to its MS2 scans (MS1 input, or the cross-link
/// precursor snap), on a parser thread, and searches it chunk by chunk.
fn search_linked<'a>(
    file_inputs: &FileInputs<'a>,
    outputs: &mut FileOutputs,
    prepared: &mut PreparedSearch<'a>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    locals: &FileLocals<'_>,
    run_scans: &mut RunScans,
) -> Result<ParseStats, Box<dyn std::error::Error>> {
    let FileInputs {
        cli,
        params,
        chimeric_active,
        mono_active,
        mono_params,
        keep_peaks,
        standalone,
        t_search_start,
        xl_ms3_capture,
        ..
    } = *file_inputs;
    let FileOutputs {
        all_spectra,
        all_queues,
        xl_snapped,
        mono_table,
        mono_stats,
        mono_dump,
        ..
    } = outputs;
    let FileLocals {
        input_path,
        remaining_cap,
        file_is_mzml,
        file_is_d,
        file_is_wiff,
        title_prefix,
        file_snap,
        ..
    } = *locals;
    let (tx, rx) = sync_channel::<(Vec<Spectrum>, Ms1Link)>(2);
    let spectrum_path = input_path.to_path_buf();
    let cap = remaining_cap;
    let mslevel = 2;
    let capture_ms1 = quant.as_ref().is_some_and(|q| q.settings.needs_ms1());
    let capture_context = quant.is_some();
    let capture_noise = quant.as_ref().is_some_and(|q| q.settings.plex.is_some());
    let index_ordered = chimeric_active && params.fragment_index_top_k > 0 && !standalone;
    let parallel_read = index_ordered
        && file_is_mzml
        && capture_ms1
        && cap == usize::MAX
        && !is_gzip_path(input_path);
    let threads = cli.threads;
    let capture_product = xl_ms3_capture;
    #[cfg(feature = "timstof")]
    let dia_mobility_slices = cli.dia_mobility_slices;
    let read = LinkedRead {
        spectrum_path,
        cap,
        mslevel,
        capture_ms1,
        capture_context,
        capture_noise,
        parallel_read,
        threads,
        capture_product,
        file_is_mzml,
        file_is_d,
        file_is_wiff,
        #[cfg(feature = "timstof")]
        dia_mobility_slices,
    };
    let parser_handle = thread::spawn(move || parse_linked(read, tx));

    let open_search = prepared.open_shortlists_enabled();
    let mut file_offset = 0usize;
    let mut ms1_linked = 0usize;
    let mut pending: Vec<(Spectrum, Option<Ms1Peaks>)> = Vec::new();
    let mut pending_open: Vec<Spectrum> = Vec::new();
    let mut first_open_chunk: Option<usize> = None;
    for (mut chunk_spectra, chunk_link) in rx {
        if let Some(prefix) = title_prefix {
            prefix_spectrum_titles(&mut chunk_spectra, prefix);
        }
        if file_snap {
            snap_chunk_precursors(&mut chunk_spectra, &chunk_link, xl_snapped);
        }
        if mono_active {
            correct_chunk(
                &mut chunk_spectra,
                &chunk_link,
                mono_params,
                mono_table,
                mono_stats,
                mono_dump.as_mut(),
            )
            .map_err(|e| format!("write --precursor-mono-dump: {e}"))?;
        }
        if open_search {
            if first_open_chunk.is_none() {
                first_open_chunk = Some(chunk_spectra.len());
            }
            file_offset += chunk_spectra.len();
            ms1_linked += chunk_link.ms1_peaks.len();
            pending_open.extend(chunk_spectra);
            continue;
        }
        if index_ordered {
            file_offset += chunk_spectra.len();
            ms1_linked += chunk_link.ms1_peaks.len();
            for (i, spec) in chunk_spectra.into_iter().enumerate() {
                let ms1 = chunk_link
                    .ms2_to_ms1
                    .get(i)
                    .copied()
                    .flatten()
                    .and_then(|m| chunk_link.ms1_peaks.get(m))
                    .map(|peaks| {
                        let (lo, hi) =
                            search::engine::coisolation_ms1_bounds(&spec, prepared.params);
                        let a = peaks.partition_point(|p| p.0 < lo);
                        let b = peaks.partition_point(|p| p.0 <= hi);
                        peaks[a..b.max(a)].to_vec()
                    });
                pending.push((spec, ms1));
            }
            continue;
        }
        let offset = all_spectra.len();
        measurer.measure(prepared, chunk_spectra.iter(), None, None)?;
        if chimeric_active {
            let mut queues = prepared.run_chunk(&chunk_spectra, offset);
            search::engine::coisolation_pass(
                prepared,
                &chunk_spectra,
                &mut queues,
                prepared.params,
                &chunk_link,
                offset,
            );
            all_queues.extend(queues);
        } else if !standalone {
            let queues = prepared.run_chunk(&chunk_spectra, offset);
            all_queues.extend(queues);
        }
        file_offset += chunk_spectra.len();
        ms1_linked += chunk_link.ms1_peaks.len();
        for mut spec in chunk_spectra.into_iter() {
            if let Some(q) = quant.as_mut() {
                q.on_spectrum(&spec);
            }
            if !keep_peaks && !standalone {
                spec.peaks = Vec::new();
            }
            all_spectra.push(spec);
        }
        report_search_progress(all_spectra.len(), t_search_start);
    }
    if open_search {
        search_open(
            prepared,
            pending_open,
            first_open_chunk,
            &mut *measurer,
            &mut *quant,
            &mut *all_spectra,
            &mut *all_queues,
            keep_peaks,
            standalone,
            t_search_start,
        )?;
    }

    if index_ordered {
        let span_da = INDEX_SLICE_MAX_DA;
        measurer.measure(prepared, pending.iter().map(|e| &e.0), Some(span_da), None)?;
        pending.sort_by(|a, b| index_order_mass(&a.0).total_cmp(&index_order_mass(&b.0)));
        let n_pending = pending.len();
        let splits_before = index_split_counts(prepared);
        let base = all_spectra.len();
        let mut scored: Vec<Spectrum> = Vec::with_capacity(pending.len());
        let mut queues: Vec<search::psm::TopNQueue> = Vec::with_capacity(pending.len());
        let mut link = Ms1Link::default();
        let mut rest = pending;
        while !rest.is_empty() {
            let take = index_chunk_len(&rest, |e| index_order_mass(&e.0), span_da);
            let mut chunk: Vec<Spectrum> = Vec::with_capacity(take);
            for (spec, ms1) in rest.drain(..take) {
                chunk.push(spec);
                let ms1_idx = ms1.map(|peaks| {
                    link.ms1_peaks.push(peaks);
                    link.ms1_peaks.len() - 1
                });
                link.ms2_to_ms1.push(ms1_idx);
            }
            queues.extend(prepared.run_chunk(&chunk, base + scored.len()));
            scored.extend(chunk);
            report_search_progress(base + scored.len(), t_search_start);
        }
        log_index_chunks(n_pending, prepared, splits_before);
        search::engine::coisolation_pass(
            prepared,
            &scored,
            &mut queues,
            prepared.params,
            &link,
            base,
        );
        all_queues.extend(queues);
        for mut spec in scored.into_iter() {
            if let Some(q) = quant.as_mut() {
                q.on_spectrum(&spec);
            }
            if !keep_peaks {
                spec.peaks = Vec::new();
            }
            all_spectra.push(spec);
        }
    }
    let (stats, scans) = parser_handle
        .join()
        .map_err(|_| "MS1-linked parser thread panicked".to_string())??;
    *run_scans = scans;
    log::info!(
        target: if chimeric_active {
            "chimeric"
        } else if mono_active {
            "precursor-mono"
        } else {
            "xl"
        },
        "streamed {} MS2 spectra ({} MS1 scans linked) from {}",
        file_offset,
        ms1_linked,
        input_path.display()
    );
    Ok(stats)
}

/// Reads an uncompressed mzML file in parallel and searches it with the fragment-ion index.
fn search_indexed<'a>(
    file_inputs: &FileInputs<'a>,
    outputs: &mut FileOutputs,
    prepared: &mut PreparedSearch<'a>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    locals: &FileLocals<'_>,
) -> Result<ParseStats, Box<dyn std::error::Error>> {
    let FileInputs {
        cli,
        ms_level_u32,
        keep_peaks,
        t_search_start,
        ..
    } = *file_inputs;
    let FileOutputs {
        all_spectra,
        all_queues,
        ..
    } = outputs;
    let FileLocals {
        input_path,
        remaining_cap,
        title_prefix,
        ..
    } = *locals;
    let input::mzml::SpectraRead {
        mut spectra,
        errors,
        without_precursor,
    } = input::mzml::read_spectra_counted(input_path, ms_level_u32, ms_level_u32, cli.threads)
        .map_err(|e| format!("read mzML {}: {e}", input_path.display()))?;
    spectra.truncate(remaining_cap);
    if let Some(prefix) = title_prefix {
        prefix_spectrum_titles(&mut spectra, prefix);
    }
    score_mass_ordered(
        prepared,
        spectra,
        INDEX_SLICE_MAX_DA,
        all_spectra,
        all_queues,
        t_search_start,
        keep_peaks,
        quant.as_mut(),
        measurer,
    )?;
    Ok(ParseStats {
        error_count: errors.len(),
        first_errors: errors.into_iter().take(3).collect(),
        without_precursor,
    })
}

/// How a file is read and searched.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ReadRoute {
    /// MS1-linked chunks on a parser thread (`search_linked`).
    Linked,
    /// An uncompressed mzML read in parallel pieces, MS2 only (`search_indexed`).
    Indexed,
    /// An uncompressed mzML read in parallel pieces with its MS1 (and MS3) scans, for
    /// quantification or the whole-window search (`search_indexed_ms1`).
    IndexedMs1,
    /// Streamed on a parser thread (`search_enumerated`).
    Enumerated,
}

fn read_route(
    file_inputs: &FileInputs<'_>,
    quant: Option<&QuantCollector>,
    locals: &FileLocals<'_>,
    file_linked: bool,
) -> ReadRoute {
    let FileInputs {
        cli,
        params,
        standalone,
        ms_level_u32,
        xl_ms3_capture,
        ..
    } = *file_inputs;
    let path = locals.input_path;
    let parallel_mzml = params.fragment_index_top_k > 0
        && !standalone
        && !cli.dia
        && locals.file_is_mzml
        && !is_gzip_path(path);
    let needs_scans = cli.window_search()
        || quant.is_some_and(|q| q.settings.needs_ms1() || q.settings.needs_ms3());
    if file_linked {
        ReadRoute::Linked
    } else if parallel_mzml && !needs_scans {
        ReadRoute::Indexed
    } else if parallel_mzml
        && ms_level_u32 == 2
        && locals.remaining_cap == usize::MAX
        && !xl_ms3_capture
    {
        ReadRoute::IndexedMs1
    } else {
        ReadRoute::Enumerated
    }
}

/// Gives `prepared` the survey scans of a file for the whole-window search, a copy of them when
/// the quantification reads them too (`keep`); a file without any is an error.
fn install_window_ms1(
    prepared: &mut PreparedSearch,
    run_ms1: &mut Vec<model::scan::Ms1Scan>,
    keep: bool,
    path: &Path,
) -> Result<(), String> {
    if run_ms1.is_empty() {
        return Err(format!(
            "--chimeric=window needs MS1 survey scans, and {} has none",
            path.display()
        ));
    }
    prepared.set_dia_ms1(if keep {
        run_ms1.clone()
    } else {
        std::mem::take(run_ms1)
    });
    Ok(())
}

/// Reads an uncompressed mzML file in parallel pieces with its MS1 (and MS3) scans and searches
/// it with the fragment-ion index: the spectra, run scans and contexts the streamed reader of
/// `search_enumerated` gives, in the same order. `None` (nothing read or searched) when a piece
/// fails to parse; the streamed reader then reads the file and counts its errors.
fn search_indexed_ms1<'a>(
    file_inputs: &FileInputs<'a>,
    outputs: &mut FileOutputs,
    prepared: &mut PreparedSearch<'a>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    locals: &FileLocals<'_>,
    run_scans: &mut RunScans,
) -> Result<Option<ParseStats>, Box<dyn std::error::Error>> {
    let FileInputs {
        cli,
        keep_peaks,
        t_search_start,
        ..
    } = *file_inputs;
    let FileLocals {
        input_path,
        title_prefix,
        ..
    } = *locals;
    let capture_ms1 = quant.as_ref().is_some_and(|q| q.settings.needs_ms1());
    let capture_ms3 = quant.as_ref().is_some_and(|q| q.settings.needs_ms3());
    let capture_noise = quant.as_ref().is_some_and(|q| q.settings.plex.is_some());
    let Some(read) = input::mzml::read_ms1_linked_parallel(
        input_path,
        cli.threads,
        quant.is_some(),
        capture_noise,
        capture_ms3,
    )
    .map_err(|e| format!("read mzML {}: {e}", input_path.display()))?
    else {
        return Ok(None);
    };
    let without_precursor = read.without_precursor;
    let mut spectra = read.spectra;
    if let Some(prefix) = title_prefix {
        prefix_spectrum_titles(&mut spectra, prefix);
    }
    *run_scans = RunScans {
        ms1: if capture_ms1 || cli.window_search() { read.run_ms1 } else { Vec::new() },
        ms3: read.product_scans,
        contexts: read.contexts,
        scan_mobility: input::DiaScanMobility::default(),
    };
    if cli.window_search() {
        install_window_ms1(prepared, &mut run_scans.ms1, capture_ms1, input_path)?;
    }
    let FileOutputs {
        all_spectra,
        all_queues,
        ..
    } = outputs;
    score_mass_ordered(
        prepared,
        spectra,
        INDEX_SLICE_MAX_DA,
        all_spectra,
        all_queues,
        t_search_start,
        keep_peaks,
        quant.as_mut(),
        measurer,
    )?;
    Ok(Some(ParseStats {
        without_precursor,
        ..ParseStats::default()
    }))
}

/// Reads a file on a parser thread and searches it chunk by chunk.
#[allow(clippy::too_many_arguments)]
fn search_enumerated<'a>(
    file_inputs: &FileInputs<'a>,
    outputs: &mut FileOutputs,
    prepared: &mut PreparedSearch<'a>,
    measurer: &mut FragmentErrorMeasurer,
    quant: &mut Option<QuantCollector>,
    locals: &FileLocals<'_>,
    run_scans: &mut RunScans,
    prefetched: Option<StreamedRead>,
) -> Result<ParseStats, Box<dyn std::error::Error>> {
    let FileInputs {
        cli,
        params,
        ms_level_u32,
        keep_peaks,
        standalone,
        t_search_start,
        xl_ms3_capture,
        ..
    } = *file_inputs;
    let FileOutputs {
        all_spectra,
        all_queues,
        ..
    } = outputs;
    let FileLocals {
        input_path,
        remaining_cap,
        file_is_d,
        title_prefix,
        ..
    } = *locals;
    let StreamedRead {
        handle: parser_handle,
        rx,
    } = match prefetched {
        Some(read) => read,
        None => spawn_streamed(
            StreamSettings::of(
                cli,
                xl_ms3_capture,
                quant.as_ref(),
                (input_path, ms_level_u32, remaining_cap),
            ),
            STREAM_CHANNEL_CHUNKS,
        ),
    };

    let mass_ordered =
        (params.fragment_index_top_k > 0 || cli.dia || cli.window_search()) && !standalone;
    let mut pending: Vec<Spectrum> = Vec::new();
    for mut chunk in rx {
        if chunk.is_empty() {
            continue;
        }
        if let Some(prefix) = title_prefix {
            prefix_spectrum_titles(&mut chunk, prefix);
        }
        if mass_ordered {
            pending.extend(chunk);
            continue;
        }
        if !standalone {
            measurer.measure(prepared, chunk.iter(), None, None)?;
            let offset = all_spectra.len();
            let queues = prepared.run_chunk(&chunk, offset);
            all_queues.extend(queues);
        }
        for mut spec in chunk.into_iter() {
            if let Some(q) = quant.as_mut() {
                q.on_spectrum(&spec);
            }
            if !keep_peaks && !standalone {
                spec.peaks = Vec::new();
            }
            all_spectra.push(spec);
        }
        report_search_progress(all_spectra.len(), t_search_start);
    }
    let stats = match parser_handle.join() {
        Ok(Ok((stats, scans))) => {
            *run_scans = scans;
            stats
        }
        Ok(Err(e)) => return Err(format!("parser thread error: {e}").into()),
        Err(_) => return Err("parser thread panicked".into()),
    };
    if cli.dia && mass_ordered {
        if run_scans.ms1.is_empty() {
            return Err(format!(
                "--dia needs MS1 survey scans, and {} has none",
                input_path.display()
            )
            .into());
        }
        for s in &mut pending {
            s.precursor_charge = None;
        }
        prepared.set_dia_scan_mobility(std::mem::take(&mut run_scans.scan_mobility));
        prepared.set_dia_ms1(if quant.is_some() {
            run_scans.ms1.clone()
        } else {
            std::mem::take(&mut run_scans.ms1)
        });
        let span_da = INDEX_SLICE_MAX_DA;
        let ms1_ppm = if file_is_d {
            recalibrate_dia_ms1(prepared, &pending, span_da, DIA_PASEF_MS1_WINDOW_PPM)
        } else {
            prepared.set_dia_rt_prior(None);
            let materialized = prepared.materialized_len();
            measurer.measure(prepared, pending.iter(), Some(span_da), None)?;
            let ppm = recalibrate_dia_ms1(
                prepared,
                &pending,
                span_da,
                search::fragments::error::MEASURE_WINDOW_PPM,
            );
            prepared.truncate_materialized(materialized);
            ppm
        };
        measurer.set_ms1_shift_ppm(ms1_ppm);
    }
    if cli.window_search() && mass_ordered {
        let keep = quant.as_ref().is_some_and(|q| q.settings.needs_ms1());
        install_window_ms1(prepared, &mut run_scans.ms1, keep, input_path)?;
    }
    if mass_ordered {
        score_mass_ordered(
            prepared,
            pending,
            INDEX_SLICE_MAX_DA,
            all_spectra,
            all_queues,
            t_search_start,
            keep_peaks,
            quant.as_mut(),
            measurer,
        )?;
    }
    Ok(stats)
}
