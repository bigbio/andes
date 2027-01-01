//! Calibrations of a search: DIA retention times and MS1 masses, the fragment mass error per file,
//! and the end of the monoisotopic correction.

use model::Spectrum;
use search::fragments::index::{index_chunk_len, index_order_mass};
use search::precursor::monoisotopic::{MonoCorrection, MonoParams};
use search::tdc::CalibrationScore;
use search::{PreparedSearch, SearchParams, TopNQueue};

use super::GlycoIsotopeOverride;
use crate::cli::Cli;
use crate::monoisotopic::{MonoDump, MonoStats};

/// Share of a DIA run's spectra searched first, with the plain vote rank, to fit the RT prior.
const DIA_RT_CAL_FRACTION: f64 = 0.02;
/// Fewest calibration spectra (all of them in a smaller run).
const DIA_RT_CAL_MIN_SPECTRA: usize = 2_000;
/// Target-decoy q-value of the calibration winners that become RT anchors.
const DIA_RT_CAL_Q: f64 = 0.01;
const SECS_PER_MIN: f64 = 60.0;
/// Fewest calibration anchors with an MS1 mobility for a learned mobility margin of the DIA MS1
/// gate; with fewer the gate matches on m/z alone.
const DIA_MOBILITY_MIN_ANCHORS: usize = 100;
/// Quantile of the anchors' MS1 mobility error (1/K0 distance between an anchor's MS1 peak and
/// its MS2 scan's mobility slice, 0 inside the slice) that becomes the DIA MS1 gate's mobility
/// margin.
const DIA_MOBILITY_MARGIN_QUANTILE: f64 = 0.9;
/// MS1 m/z window of the diaPASEF survey-peak recentring, which runs before the fragment error
/// is measured.
pub(super) const DIA_PASEF_MS1_WINDOW_PPM: f64 = 25.0;
/// Mid-mass spectra of the DIA MS1 recentring and of the fragment offset scan: on a run whose
/// masses sit far off, the fragment measurement's own sample can hold fewer confident PSMs than
/// the measurement needs even at the right offset.
const DIA_OFFSET_SCAN_SPECTRA: usize = 20_000;

/// Calibration sample sizes in search order: the first sample (`DIA_RT_CAL_FRACTION` of the
/// run, at least `DIA_RT_CAL_MIN_SPECTRA`), then doubling up to every spectrum of the run.
pub(super) fn dia_rt_cal_sizes(n_spectra: usize) -> Vec<usize> {
    let mut n = ((n_spectra as f64 * DIA_RT_CAL_FRACTION).round() as usize)
        .max(DIA_RT_CAL_MIN_SPECTRA)
        .min(n_spectra);
    let mut sizes = vec![n];
    while n < n_spectra {
        n = (2 * n).min(n_spectra);
        sizes.push(n);
    }
    sizes
}

/// Fits the run's RT prior for the DIA vote cut and installs it on `prepared`: a deterministic
/// subsample of the run is searched with the plain vote rank, the top match of each sample
/// spectrum that is a target at q <= `DIA_RT_CAL_Q` becomes an anchor (andes-rt raw prediction
/// of its peptide, scan minutes), and [`search::dia::DiaRtPrior::fit`] maps raw
/// predictions to minutes. While the anchors are fewer than the map needs for its full
/// resolution ([`search::dia::FULL_MAP_ANCHORS`]) the sample grows (sizes of
/// `dia_rt_cal_sizes`, each adding the next spectra of the same hash order), so a short or
/// sparse run gets the anchors of a long one when its spectra hold them. With too few anchors
/// no prior is installed and the cut keeps the vote rank.
pub(super) fn calibrate_dia_rt(prepared: &PreparedSearch, spectra: &[Spectrum], span_da: f64) {
    prepared.set_dia_mobility_margin(None);
    let Some(model) = prepared.form_rt_model() else {
        return;
    };
    if spectra.is_empty() {
        return;
    }
    let t = std::time::Instant::now();
    let mut order: Vec<(u64, usize)> = (0..spectra.len())
        .map(|i| (splitmix64(i as u64), i))
        .collect();
    order.sort_unstable();
    let mut tops: Vec<(u32, f64)> = Vec::new();
    let mut top_spectra: Vec<(usize, u8)> = Vec::new();
    let learn_margin = prepared.dia_ms1_gate_tol_ppm();
    let mut excess: Vec<Option<f32>> = Vec::new();
    let mut labels: Vec<search::tdc::ScoredLabel> = Vec::new();
    let mut anchors: Vec<(f64, f64)> = Vec::new();
    let mut searched = 0;
    for n in dia_rt_cal_sizes(spectra.len()) {
        let mut part_ix: Vec<usize> = order[searched..n].iter().map(|&(_, i)| i).collect();
        part_ix.sort_by(|&a, &b| {
            index_order_mass(&spectra[a]).total_cmp(&index_order_mass(&spectra[b]))
        });
        let part: Vec<Spectrum> = part_ix.iter().map(|&i| spectra[i].clone()).collect();
        let mut start = 0;
        while start < part.len() {
            let take = index_chunk_len(&part[start..], index_order_mass, span_da);
            let chunk = &part[start..start + take];
            let queues = prepared.run_chunk_for_top(chunk, searched + start, prepared.params);
            for ((s, q), &si) in chunk.iter().zip(queues).zip(&part_ix[start..start + take]) {
                if let Some(p) = q.peek_top() {
                    let idx = p.primary_candidate_idx();
                    top_spectra.push((si, p.charge_used));
                    let rt = s
                        .rt_seconds
                        .filter(|t| t.is_finite())
                        .map_or(f64::NAN, |t| t / SECS_PER_MIN);
                    tops.push((idx, rt));
                    excess.push(learn_margin.and_then(|tol_ppm| {
                        let z = f64::from(p.charge_used);
                        let mz = prepared.candidate_peptide(idx).mass() / z
                            + model::mass::PROTON;
                        prepared.dia_ms1_mobility_excess(s, mz, tol_ppm)
                    }));
                    labels.push(search::tdc::ScoredLabel {
                        score: p.score,
                        is_decoy: prepared.candidate_is_decoy(idx),
                    });
                }
            }
            start += take;
        }
        searched = n;
        let q = search::tdc::qvalues(&labels);
        anchors = tops
            .iter()
            .zip(&labels)
            .zip(&q)
            .filter(|((top, l), q)| !l.is_decoy && **q <= DIA_RT_CAL_Q && top.1.is_finite())
            .map(|((top, _), _)| (f64::from(model(&prepared.candidate_peptide(top.0))), top.1))
            .collect();
        if anchors.len() >= search::dia::FULL_MAP_ANCHORS {
            break;
        }
    }
    let q = search::tdc::qvalues(&labels);
    let mut confident: Vec<bool> = labels
        .iter()
        .zip(&q)
        .map(|(l, q)| !l.is_decoy && *q <= DIA_RT_CAL_Q)
        .collect();
    let mut ranked_by = CalibrationScore::Search;
    if anchors.len() < search::dia::MIN_ANCHORS {
        let (by_llr, by) = search::tdc::calibration_targets(
            &labels,
            || {
                let items: Vec<(&Spectrum, u32, u8)> = top_spectra
                    .iter()
                    .zip(&tops)
                    .map(|(&(si, z), top)| (&spectra[si], top.0, z))
                    .collect();
                prepared.rich_ion_llrs(&items)
            },
            DIA_RT_CAL_Q,
            search::dia::MIN_ANCHORS,
        );
        if by == CalibrationScore::RichIonLlr {
            ranked_by = by;
            confident = vec![false; labels.len()];
            for i in by_llr {
                confident[i] = true;
            }
            anchors = tops
                .iter()
                .zip(&confident)
                .filter(|(top, c)| **c && top.1.is_finite())
                .map(|(top, _)| (f64::from(model(&prepared.candidate_peptide(top.0))), top.1))
                .collect();
        }
    }
    let ranked = ranked_by.log_note();
    if learn_margin.is_some() {
        let mut d: Vec<f32> = excess
            .iter()
            .zip(&confident)
            .filter(|(_, c)| **c)
            .filter_map(|(e, _)| *e)
            .collect();
        d.sort_by(f32::total_cmp);
        let at = |f: f64| d[((d.len() - 1) as f64 * f).round() as usize];
        if d.len() >= DIA_MOBILITY_MIN_ANCHORS {
            let margin = at(DIA_MOBILITY_MARGIN_QUANTILE);
            log::info!(
                target: "dia-ms1-mobility",
                "MS1 gate mobility margin {margin:.4} 1/K0, learned from {} anchors (quantile \
                 {DIA_MOBILITY_MARGIN_QUANTILE} of their MS1 peak's distance from the mobility slice)",
                d.len()
            );
            prepared.set_dia_mobility_margin(Some(margin));
        } else if !d.is_empty() {
            log::info!(
                target: "dia-ms1-mobility",
                "MS1 gate on m/z alone: {} anchors with an MS1 mobility (at least \
                 {DIA_MOBILITY_MIN_ANCHORS} needed for a mobility margin)",
                d.len()
            );
        }
    }
    match search::dia::DiaRtPrior::fit(&anchors) {
        Some(prior) => {
            log::info!(
                target: "dia-rt-rank",
                "RT prior from {searched} of {} spectra: {} anchors at q <= {DIA_RT_CAL_Q}{ranked} \
                 ({} within the trimming band), {} knots, sigma {:.3} min; the vote cut ranks by \
                 votes and RT [{:.1}s]",
                spectra.len(),
                prior.anchors(),
                prior.kept(),
                prior.knots(),
                prior.sigma_min(),
                t.elapsed().as_secs_f64()
            );
            prepared.set_dia_rt_prior(Some(prior));
        }
        None => log::info!(
            target: "dia-rt-rank",
            "no RT prior: {} anchors at q <= {DIA_RT_CAL_Q}{ranked} from {searched} sample \
             spectra (at least {} needed); the vote cut ranks by votes [{:.1}s]",
            anchors.len(),
            search::dia::MIN_ANCHORS,
            t.elapsed().as_secs_f64()
        ),
    }
}

fn splitmix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Measures a DIA run's MS1 m/z offset and recentres the survey peaks by it: a sample of
/// mid-mass spectra is searched with the MS1 gate widened to `window_ppm`, and the median signed
/// error of the confident PSMs' MS1 peaks within `window_ppm` becomes the shift. Returns the
/// applied shift (ppm), 0 when it was not measured.
pub(super) fn recalibrate_dia_ms1(
    prepared: &mut PreparedSearch,
    pending: &[Spectrum],
    span_da: f64,
    window_ppm: f64,
) -> f64 {
    let t = std::time::Instant::now();
    let mut refs: Vec<&Spectrum> = pending.iter().filter(|s| s.peaks.len() >= 10).collect();
    refs.sort_by(|a, b| index_order_mass(a).total_cmp(&index_order_mass(b)));
    let sample = mid_mass_sample(&refs, DIA_OFFSET_SCAN_SPECTRA);
    drop(refs);
    let mut wide = prepared.params.clone();
    wide.dia_ms1_tol_ppm = window_ppm;
    let mut queues: Vec<TopNQueue> = Vec::with_capacity(sample.len());
    let mut start = 0;
    while start < sample.len() {
        let take = index_chunk_len(&sample[start..], index_order_mass, span_da);
        queues.extend(prepared.run_chunk_for_top(&sample[start..start + take], start, &wide));
        start += take;
    }
    match search::fragments::error::dia_ms1_offset_ppm(prepared, &sample, &queues, window_ppm) {
        Some((ppm, n, by)) => {
            prepared.shift_dia_ms1_ppm(ppm);
            log::info!(
                target: "dia",
                "MS1 m/z offset {ppm:+.2} ppm from {n} confident PSMs{}; survey peaks recentred \
                 ({:.1}s)",
                by.log_note(),
                t.elapsed().as_secs_f64()
            );
            ppm
        }
        None => {
            log::info!(
                target: "dia",
                "MS1 m/z offset not measured (too few confident PSMs) ({:.1}s)",
                t.elapsed().as_secs_f64()
            );
            0.0
        }
    }
}

/// Whether a search measures each run's fragment mass error: on high-resolution MS2, outside a
/// standalone search, unless `--fragment-tol-*` fixed the fragment tolerance
/// (`tolerance_from_flag`). The automatic DIA tolerance on Orbitrap Astral MS2 is not a flag: the
/// first pass still scores at it (a fixed tolerance keeps the scorer from using the
/// measurement), but the run's error is measured and handed to the DIA pool and pass 2.
pub(super) fn measures_fragment_error(
    high_res: bool,
    tolerance_from_flag: bool,
    standalone: bool,
) -> bool {
    high_res && !tolerance_from_flag && !standalone
}

pub(super) struct FragmentErrorMeasurer {
    pub(super) enabled: bool,
    pub(super) done: bool,
    pub(super) per_file: Vec<Option<scoring_crate::psm::FragmentErrorModel>>,
    /// Each searched file's MS1 m/z offset (ppm) by which its DIA survey peaks were recentred
    /// ([`recalibrate_dia_ms1`]), 0 when it was not measured or the search is not DIA.
    pub(super) ms1_shift_ppm: Vec<f64>,
}

impl FragmentErrorMeasurer {
    /// Each of `n_runs` runs' measured fragment m/z offset (ppm), at which the DIA pool and pass 2
    /// look fragments up: the offset by which the first pass recentred the run's peaks
    /// (`RankScorer::fragment_recentre_ppm`), except under the automatic DIA tolerance, where the
    /// first pass scores at the fixed tolerance without recentring. 0 when the measurement is off
    /// (a `--fragment-tol-*` flag, low-resolution acquisition, glyco or crosslink search) or the
    /// file's measurement did not run or failed.
    pub(super) fn recentre_ppm(&self, n_runs: usize) -> Vec<f64> {
        (0..n_runs)
            .map(|f| {
                self.per_file
                    .get(f)
                    .copied()
                    .flatten()
                    .filter(|m| self.enabled && m.offset_ppm.is_finite())
                    .map_or(0.0, |m| m.offset_ppm)
            })
            .collect()
    }

    /// Each of `n_runs` runs' fragment matching tolerance (ppm) learned from its measured
    /// fragment mass-error spread (`FragmentErrorModel::feature_tolerance_ppm`), `None` for a run
    /// whose spread was not measured or when the measurement is off.
    pub(super) fn feature_tolerance_ppm(&self, n_runs: usize) -> Vec<Option<f64>> {
        (0..n_runs)
            .map(|f| {
                self.per_file
                    .get(f)
                    .copied()
                    .flatten()
                    .filter(|m| self.enabled && m.sigma_ppm.is_finite() && m.sigma_ppm > 0.0)
                    .map(|m| m.feature_tolerance_ppm())
            })
            .collect()
    }

    /// Each of `n_runs` runs' MS1 m/z offset (ppm) by which its DIA survey peaks were
    /// recentred, 0 for a run without a measurement.
    pub(super) fn ms1_recentre_ppm(&self, n_runs: usize) -> Vec<f64> {
        (0..n_runs)
            .map(|f| self.ms1_shift_ppm.get(f).copied().unwrap_or(0.0))
            .collect()
    }

    /// Records the MS1 m/z offset (ppm) applied to the current file's survey peaks.
    pub(super) fn set_ms1_shift_ppm(&mut self, ppm: f64) {
        if let Some(last) = self.ms1_shift_ppm.last_mut() {
            *last = ppm;
        }
    }

    pub(super) fn start_file(&mut self, prepared: &PreparedSearch) {
        self.done = false;
        self.per_file.push(None);
        self.ms1_shift_ppm.push(0.0);
        if self.enabled {
            prepared.set_fragment_error(None);
        }
    }

    pub(super) fn measure<'s>(
        &mut self,
        prepared: &PreparedSearch,
        spectra: impl Iterator<Item = &'s Spectrum>,
        index_span_da: Option<f64>,
        precomputed_shortlists: Option<&[search::engine::OpenSpectrumShortlists]>,
    ) -> Result<(), String> {
        if !self.enabled || self.done {
            return Ok(());
        }
        self.done = true;
        let t = std::time::Instant::now();
        let mut refs: Vec<(usize, &Spectrum)> = spectra
            .enumerate()
            .filter(|(_, s)| s.peaks.len() >= 10)
            .collect();
        refs.sort_by(|(_, a), (_, b)| index_order_mass(a).total_cmp(&index_order_mass(b)));
        let n = search::fragments::error::SAMPLE_SPECTRA.min(refs.len());
        let lo = (refs.len() / 2).saturating_sub(n / 2);
        let sample: Vec<Spectrum> = refs[lo..lo + n].iter().map(|(_, s)| (*s).clone()).collect();
        let sample_indices: Vec<usize> = refs[lo..lo + n].iter().map(|&(i, _)| i).collect();
        let sample_shortlists = if prepared.open_shortlists_enabled() {
            match precomputed_shortlists {
                Some(all) => Some(
                    sample_indices
                        .iter()
                        .map(|&i| all[i].clone())
                        .collect(),
                ),
                None => Some(prepared.open_shortlists(&sample, prepared.params)),
            }
        } else {
            None
        };
        let queues = sample_queues(
            prepared,
            &sample,
            prepared.params,
            index_span_da,
            sample_shortlists.as_deref(),
        );
        let mut result = search::fragments::error::measure_on_queues(prepared, &sample, &queues);
        if prepared.params.dia
            && prepared.scorer.recentres_fragments()
            && matches!(result, Err(search::fragments::error::NotMeasured::TooFewPsms { .. }))
        {
            let wide_refs: Vec<&Spectrum> = refs.iter().map(|&(_, s)| s).collect();
            let wide = mid_mass_sample(&wide_refs, DIA_OFFSET_SCAN_SPECTRA);
            if let Some(m) = measure_dia_offset_scan(prepared, &wide, index_span_da) {
                result = Ok(m);
            }
        }
        drop(refs);
        match result {
            Ok((m, by)) => {
                prepared.set_fragment_error(Some(m));
                if let Some(last) = self.per_file.last_mut() {
                    *last = Some(m);
                }
                log::info!(
                    target: "fragment-error",
                    "offset {:+.2} ppm, spread {:.2} ppm from {} ions of {} PSMs \
                     at 1% q{} in {} sampled spectra -> fragment peaks recentred by {:+.2} ppm, \
                     learned feature tolerance {:.1} ppm (PIN features at {:?}), ppm-Gaussian \
                     width {:.2} ppm, node-score window {:?} ({:.1}s)",
                    m.offset_ppm,
                    m.sigma_ppm,
                    m.ions,
                    m.psms,
                    by.log_note(),
                    sample.len(),
                    prepared.scorer.fragment_recentre_ppm(),
                    m.feature_tolerance_ppm(),
                    prepared.scorer.pin_match_tolerance(),
                    m.gaussian_sigma_ppm(),
                    prepared.scorer.node_score_window(),
                    t.elapsed().as_secs_f64()
                );
            }
            Err(why) => log::info!(
                target: "fragment-error",
                "not measured ({why}); the PIN features keep {:?} ({:.1}s)",
                prepared.scorer.feature_match_tolerance(),
                t.elapsed().as_secs_f64()
            ),
        }
        Ok(())
    }
}

/// The spectra of one file that fragment-error measurement samples: the middle
/// `SAMPLE_SPECTRA` by index-order mass among spectra with at least 10 peaks.
pub(super) fn fragment_error_sample<'s>(
    spectra: impl Iterator<Item = &'s Spectrum>,
) -> Vec<Spectrum> {
    let mut refs: Vec<&Spectrum> = spectra.filter(|s| s.peaks.len() >= 10).collect();
    refs.sort_by(|a, b| index_order_mass(a).total_cmp(&index_order_mass(b)));
    mid_mass_sample(&refs, search::fragments::error::SAMPLE_SPECTRA)
}

/// The `n` spectra in the middle of `refs` (sorted by index order mass), or all of them.
fn mid_mass_sample(refs: &[&Spectrum], n: usize) -> Vec<Spectrum> {
    let n = n.min(refs.len());
    let lo = (refs.len() / 2).saturating_sub(n / 2);
    refs[lo..lo + n].iter().map(|s| (*s).clone()).collect()
}

/// The top match of each `sample` spectrum under `params`, searched in index chunks of at most
/// `index_span_da` (one chunk without an index span).
fn sample_queues(
    prepared: &PreparedSearch,
    sample: &[Spectrum],
    params: &SearchParams,
    index_span_da: Option<f64>,
    shortlists: Option<&[search::engine::OpenSpectrumShortlists]>,
) -> Vec<TopNQueue> {
    let Some(span_da) = index_span_da else {
        return match shortlists {
            Some(shortlists) => {
                prepared.run_chunk_open_for_top(sample, 0, shortlists, params)
            }
            None => prepared.run_chunk_for_top(sample, 0, params),
        };
    };
    let mut queues: Vec<TopNQueue> = Vec::with_capacity(sample.len());
    let mut start = 0;
    while start < sample.len() {
        let take = index_chunk_len(&sample[start..], index_order_mass, span_da);
        queues.extend(match shortlists {
            Some(shortlists) => prepared.run_chunk_open_for_top(
                &sample[start..start + take],
                start,
                &shortlists[start..start + take],
                params,
            ),
            None => {
                prepared.run_chunk_for_top(&sample[start..start + take], start, params)
            }
        });
        start += take;
    }
    queues
}

/// A fragment error model that only recentres the fragment peaks by `offset_ppm`, with the
/// spread that gives the default ppm-Gaussian width.
fn trial_fragment_model(offset_ppm: f64) -> scoring_crate::psm::FragmentErrorModel {
    use scoring_crate::psm::error::{DEFAULT_GAUSSIAN_SIGMA_PPM, GAUSSIAN_SIGMA_SCALE};
    scoring_crate::psm::FragmentErrorModel::new(
        offset_ppm,
        DEFAULT_GAUSSIAN_SIGMA_PPM / GAUSSIAN_SIGMA_SCALE,
        0,
        0,
    )
}

/// The trial fragment offsets of [`measure_dia_offset_scan`] and their spacing: multiples of the
/// trial model's feature tolerance, so neighbouring trials overlap, from 0 out to the last one
/// whose tolerance still reaches `window_ppm`.
pub(super) fn trial_fragment_offsets(window_ppm: f64) -> (f64, Vec<f64>) {
    let step = trial_fragment_model(0.0).feature_tolerance_ppm();
    let steps = (window_ppm / step).floor() as i32;
    (step, (-steps..=steps).map(|k| f64::from(k) * step).collect())
}

/// The fragment error of a DIA run whose masses sit too far off for the plain measurement: the
/// sample is searched with the MS1 gate widened to the measurement window and the fragment peaks
/// recentred by trial offsets one trial feature tolerance apart across that window, and the
/// trial with the most confident PSMs gives the measurement (taken on the raw peaks, so it is
/// the run's offset, not the trial's residual). Leaves no fragment error installed.
fn measure_dia_offset_scan(
    prepared: &PreparedSearch,
    sample: &[Spectrum],
    index_span_da: Option<f64>,
) -> Option<(scoring_crate::psm::FragmentErrorModel, CalibrationScore)> {
    let window_ppm = search::fragments::error::MEASURE_WINDOW_PPM;
    let mut wide = prepared.params.clone();
    wide.dia_ms1_tol_ppm = window_ppm;
    let (step, trials) = trial_fragment_offsets(window_ppm);
    type Measured = (scoring_crate::psm::FragmentErrorModel, CalibrationScore);
    let mut best: Option<(f64, Measured)> = None;
    for trial in trials {
        prepared.set_fragment_error(Some(trial_fragment_model(trial)));
        let queues = sample_queues(prepared, sample, &wide, index_span_da, None);
        if let Ok(m) = search::fragments::error::measure_on_queues(prepared, sample, &queues) {
            if best.as_ref().is_none_or(|(_, b)| m.0.psms > b.0.psms) {
                best = Some((trial, m));
            }
        }
    }
    prepared.set_fragment_error(None);
    let (trial, m) = best?;
    log::info!(
        target: "fragment-error",
        "too few confident PSMs at the gate and fragment tolerances; with the MS1 gate at \
         {window_ppm:.0} ppm and trial fragment offsets every {step:.1} ppm, the {trial:+.1} ppm \
         trial gave {} confident PSMs{}",
        m.0.psms,
        m.1.log_note()
    );
    Some(m)
}

/// Ends the monoisotopic correction of the search: logs what it fitted (or turns it off when no MS2
/// could be fitted), flushes `--precursor-mono-dump`, and narrows the glyco isotope-error window for
/// the spectra with a verified monoisotope. Returns whether the correction stays on and that window.
pub(super) fn finish_mono_correction(
    cli: &Cli,
    params: &SearchParams,
    mono_params: &MonoParams,
    mono_active: bool,
    mono_stats: &MonoStats,
    mono_dump: &mut Option<MonoDump>,
    mono_table: &mut Vec<Option<MonoCorrection>>,
) -> Result<(bool, GlycoIsotopeOverride), Box<dyn std::error::Error>> {
    let mono_active = mono_active && {
        if mono_stats.fitted == 0 {
            log::warn!(
                "--precursor-mono auto: no MS2 could be fitted ({} MS2 seen, none with \
                 a linked MS1 and a known charge); precursors are left as recorded and the \
                 glyco PIN Mono columns are 0.",
                mono_stats.seen
            );
            if let Some(d) = mono_dump.take() {
                d.finish()
                    .map_err(|e| format!("flush --precursor-mono-dump: {e}"))?;
            }
            mono_table.clear();
        }
        mono_stats.fitted > 0
    };
    if mono_active {
        let hist: Vec<String> = mono_stats
            .by_shift
            .iter()
            .enumerate()
            .skip(1)
            .filter(|(_, &n)| n > 0)
            .map(|(k, n)| format!("{k}:{n}"))
            .collect();
        log::info!(
            target: "precursor-mono",
            "{} of {} MS2 fitted (linked MS1 + known charge), {} shifted \
             down [shift:count {}]",
            mono_stats.fitted,
            mono_stats.seen,
            mono_stats.shifted(),
            if hist.is_empty() {
                "-".to_string()
            } else {
                hist.join(" ")
            }
        );
        if let Some(d) = mono_dump.take() {
            d.finish()
                .map_err(|e| format!("flush --precursor-mono-dump: {e}"))?;
        }
    }
    let (window, narrowed) = crate::monoisotopic::coupled_isotope_window(
        mono_active,
        cli.isotope_error,
        params.isotope_error_range.clone(),
    );
    let glyco_isotope_override = if narrowed {
        let mask: Vec<bool> = mono_table
            .iter()
            .map(|c| {
                c.as_ref()
                    .is_some_and(|c| c.verified_within(mono_params.min_fit, *window.end()))
            })
            .collect();
        log::info!(
            target: "precursor-mono",
            "isotope-error window {}..={} -> {}..={} for the {} of {} MS2 \
             with a verified monoisotope (the others keep {}..={}; a verified monoisotope \
             needs no +2 step, which only admits the Hex+Fuc/NeuGc composition degeneracy — \
             pass --isotope-error to override)",
            params.isotope_error_range.start(),
            params.isotope_error_range.end(),
            window.start(),
            window.end(),
            mask.iter().filter(|&&v| v).count(),
            mono_stats.seen,
            params.isotope_error_range.start(),
            params.isotope_error_range.end()
        );
        Some((window, mask))
    } else {
        None
    };
    Ok((mono_active, glyco_isotope_override))
}

/// The `tune` stage: tunes the search parameters on a sample of the first file's spectra, rescored with
/// the native Percolator in a scratch folder.
pub(super) fn optimize_on_sample(
    cli: &Cli,
    spectrum_path: &std::path::Path,
    (is_mzml, is_raw, is_mgf): (bool, bool, bool),
    scratch_dir: &std::path::Path,
    (idx, scorer, fragment_tol_da, index_path): (
        &search::SearchIndex,
        &scoring_crate::RankScorer,
        f64,
        &std::path::Path,
    ),
    params: &mut SearchParams,
) -> Result<Option<crate::strategy::Tuned>, Box<dyn std::error::Error>> {
    if cli.glyco {
        return Err("a tune stage is not supported with --glyco".into());
    }
    let sample = crate::spectra::sample_spectra_strided(
        spectrum_path,
        is_mzml,
        is_raw,
        cli.ms_level as u32,
        cli.strategy_sample,
    )
    .or_else(|| {
        crate::spectra::first_spectra(
            spectrum_path,
            (is_mzml, is_mgf, is_raw),
            cli.ms_level as u32,
            cli.strategy_sample,
        )
    });
    let tuned = match sample {
        Some(sample) => {
            let optimize_dir = super::scratch_tempdir("andes-strategy-", scratch_dir)?;
            let rescorer = crate::strategy::SampleRescorer {
                memory: crate::memory::rescore_memory(
                    cli.rescore_memory_gb,
                    optimize_dir.path().to_path_buf(),
                ),
                args: output::percolator_args_with_threads(&[], cli.threads),
                dir: optimize_dir.path().to_path_buf(),
                span_da: search::fragments::index::INDEX_SLICE_MAX_DA,
            };
            let tuned = crate::strategy::optimize_parameters(
                idx,
                scorer,
                fragment_tol_da,
                &cli.db.decoy_prefix,
                index_path,
                params,
                &sample,
                &rescorer,
                cli.strategy.arm_names(),
            );
            let optimize_path = optimize_dir.path().to_path_buf();
            if let Err(e) = optimize_dir.close() {
                log::warn!(
                    "strategy: could not remove {}: {e}",
                    optimize_path.display()
                );
            }
            tuned
        }
        None => {
            log::warn!("the tune stage could not read a sample; keeping the resolved parameters");
            None
        }
    };
    Ok(tuned)
}
