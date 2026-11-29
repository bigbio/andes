//! MS1 measurement of cross-link ions: around the retention time of a match, or around the
//! predicted retention time of a transfer, each next to a decoy feature that the q-values
//! are computed against. The width of the elution peaks of a run is estimated from the run
//! itself and sets the smoothing, the prior on the apex and the extraction window.

use std::collections::BTreeMap;

use model::stats::{median_mut, Even};
use quant::decoys::{probes, Hypothesis, Probe};
use quant::envelope::{
    elution_sd_s, pattern_trace, quantify_envelope, Detection, DetectionCounts, PeakSearch,
};
use quant::evidence::Prior;
use quant::lfq::{FeatureQuant, LfqParams, LfqTarget};
use quant::ms1::Ms1RunIndex;
use rayon::prelude::*;

use super::align::{LinearAnchor, LinearKey};
use super::groups::FWHM_PER_SD;
use super::library::Library;
use super::{Evidence, Row, Settings, Spot};
use crate::quant::run::RunMs1;

/// An ion to look for in a run where no match of its elution group gave it a feature.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Transfer {
    pub(super) group: usize,
    pub(super) ion: usize,
    pub(super) run: usize,
    /// The predicted retention time and its standard deviation, in seconds.
    pub(super) rt: f64,
    pub(super) sd_s: f64,
}

/// The elution peaks of one run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct PeakScale {
    /// The standard deviation of a typical elution peak, in seconds.
    pub(super) sd_s: f64,
    /// The median time between MS1 scans, in seconds.
    pub(super) step_s: f64,
    /// How the run records a signal near the detection limit of a scan.
    pub(super) detection: Detection,
}

/// The pattern signal is smoothed with a Gaussian of this many elution-peak standard
/// deviations: narrow enough to keep neighbouring peaks apart, wide enough to average the
/// scans of one peak.
const SMOOTHING_PEAK_SDS: f64 = 0.5;
/// `gaussian_smooth` takes the width that holds this many standard deviations of its kernel.
const SMOOTHING_WIDTH_SDS: f64 = 8.0;
/// The MS2 spectrum of a match was taken while its precursor eluted, so the prior on the
/// apex around it has the full width at half maximum of a peak as standard deviation.
const MATCH_PRIOR_PEAK_SDS: f64 = FWHM_PER_SD;
/// Retention-time half-window, in seconds, in which the elution width is estimated around a
/// match.
const WIDTH_WINDOW_S: f64 = 60.0;

/// A target feature and the feature of its decoy.
pub(super) type Measured = (Option<FeatureQuant>, Option<FeatureQuant>);

/// What the measurement of the matches yields.
pub(super) struct Matched {
    /// Per match of the library, where it was looked for and what was found.
    pub(super) spots: Vec<Spot>,
    pub(super) features: Vec<Measured>,
    /// Per match, the height of the feature over the detection limit (`apex_to_limit`).
    pub(super) apex_to_limit: Vec<Option<f64>>,
    /// Per match, its fitted height over the run's detection threshold (`apex_to_threshold`).
    pub(super) apex_to_threshold: Vec<Option<f64>>,
    /// Per run, the apex retention time of each linear anchor that has a feature.
    pub(super) linear: Vec<BTreeMap<LinearKey, f64>>,
    /// Per run, the width of its elution peaks; `None` where none could be estimated.
    pub(super) scales: Vec<Option<PeakScale>>,
}

fn target_of(mono_mz: f64, charge: u8, envelope: &[f64], share: f64, rt: f64) -> LfqTarget {
    LfqTarget {
        mono_mz,
        charge,
        anchor_rt: rt,
        envelope: envelope.to_vec(),
        isotope_share: share,
    }
}

/// The extraction settings of a probe in a run of elution width `scale`.
fn params_at(settings: &Settings, scale: PeakScale, window_s: f64) -> LfqParams {
    let climb = (scale.sd_s / scale.step_s.max(f64::MIN_POSITIVE)).ceil();
    LfqParams {
        rt_window_s: window_s,
        gaussian_width_s: settings
            .params
            .gaussian_width_s
            .or(Some(SMOOTHING_WIDTH_SDS * SMOOTHING_PEAK_SDS * scale.sd_s)),
        max_apex_climb: if climb.is_finite() { climb as usize } else { 0 },
        ..settings.params.clone()
    }
}

/// The standard deviation of the prior on the apex around a match and the extraction
/// half-window, both in seconds.
fn match_prior(settings: &Settings, scale: PeakScale) -> (f64, f64) {
    let sd = MATCH_PRIOR_PEAK_SDS * scale.sd_s;
    let window = settings
        .rt_window_s
        .unwrap_or_else(|| half_window(sd, scale));
    (sd, window)
}

fn half_window(prior_sd_s: f64, scale: PeakScale) -> f64 {
    Prior {
        t_hat: 0.0,
        s: prior_sd_s,
        w_prior: scale.sd_s,
    }
    .half_window()
}

/// The width of the elution peaks of a run, the median over the pattern traces around its
/// matches, and its detection curve, from the isotopes of the same features.
fn peak_scale(ms1: &Ms1RunIndex, targets: &[LfqTarget], settings: &Settings) -> Option<PeakScale> {
    let step_s = ms1.median_scan_spacing()?;
    let params = LfqParams {
        rt_window_s: WIDTH_WINDOW_S,
        ..settings.params.clone()
    };
    let mut widths: Vec<f64> = targets
        .par_iter()
        .filter_map(|t| {
            let (rt, signal) = pattern_trace(ms1, t, &params)?;
            elution_sd_s(&rt, &signal, step_s)
        })
        .collect();
    let sd_s = median_mut(&mut widths, Even::Upper)?;
    let detection = targets
        .par_iter()
        .fold(DetectionCounts::default, |mut counts, t| {
            counts.count(ms1, t, &params);
            counts
        })
        .reduce(DetectionCounts::default, |mut a, b| {
            a.merge(&b);
            a
        })
        .fit()?;
    (sd_s.is_finite() && sd_s > 0.0).then_some(PeakScale {
        sd_s,
        step_s,
        detection,
    })
}

/// The feature at `probe`: the ion's own m/z or a decoy's, around the probe's time.
fn feature_at(
    ms1: &Ms1RunIndex,
    target: &LfqTarget,
    probe: &Probe,
    settings: &Settings,
    scale: PeakScale,
    window_s: f64,
) -> Option<FeatureQuant> {
    let at = LfqTarget {
        anchor_rt: probe.t_hat,
        ..target.clone()
    };
    let params = params_at(settings, scale, window_s);
    let search = PeakSearch {
        prior_sd_s: probe.s,
        peak_sd_s: scale.sd_s,
        detection: scale.detection,
    };
    quantify_envelope(ms1, &at, probe.mz, &params, search)
}

/// The height of the strongest isotope of a feature at its apex over the detection limit of
/// the apex scan: the smoothed pattern signal times the largest share of the envelope,
/// divided by the lowest intensity the scan records (`Ms1RunIndex::detection_limit`).
fn apex_to_limit(ms1: &Ms1RunIndex, envelope: &[f64], f: &FeatureQuant) -> Option<f64> {
    let top = envelope.iter().copied().fold(0.0f64, f64::max);
    let limit = f64::from(ms1.detection_limit(ms1.nearest_scan(f.apex_rt)?));
    let ratio = f64::from(f.apex_intensity) * top / limit;
    (ratio.is_finite() && limit > 0.0).then_some(ratio)
}

/// The points of the Simpson rule that the area of a unit Gaussian over the bounds of a
/// feature is taken with.
const SIMPSON_POINTS: usize = 64;

/// The area of a Gaussian of unit height and standard deviation `sd_s` between `left_s` and
/// `right_s` seconds from its centre.
fn gaussian_area(sd_s: f64, left_s: f64, right_s: f64) -> f64 {
    let g = |t: f64| (-0.5 * (t / sd_s).powi(2)).exp();
    let h = (right_s - left_s) / SIMPSON_POINTS as f64;
    let inner: f64 = (1..SIMPSON_POINTS)
        .map(|k| {
            let w = if k % 2 == 1 { 4.0 } else { 2.0 };
            w * g(left_s + k as f64 * h)
        })
        .sum();
    (g(left_s) + inner + g(right_s)) * h / 3.0
}

/// The fitted height of the strongest isotope of a feature at its apex over the run's
/// detection threshold there (`Detection::threshold` times the detection limit of the apex
/// scan): the envelope amplitude, which `area` holds over the traced share, times the largest
/// share of the envelope, over the area of a unit Gaussian of the run's peak width within the
/// feature's bounds. At 1, the run records that isotope at the apex half of the time; a value
/// below it is below the run's detection.
fn apex_to_threshold(
    ms1: &Ms1RunIndex,
    ion: &super::library::Ion,
    f: &FeatureQuant,
    scale: PeakScale,
) -> Option<f64> {
    let top = ion.envelope.iter().copied().fold(0.0f64, f64::max);
    let limit = f64::from(ms1.detection_limit(ms1.nearest_scan(f.apex_rt)?));
    let unit = gaussian_area(scale.sd_s, f.rt_start - f.apex_rt, f.rt_stop - f.apex_rt);
    let height = f.area * ion.isotope_share * top / unit;
    let ratio = height / (scale.detection.threshold * limit);
    (ratio.is_finite() && limit > 0.0 && unit > 0.0).then_some(ratio)
}

/// The decoy a spot competes with: the same envelope at a shifted mass and the same time.
/// The same mass at a shifted time is no decoy for a cross-link: site isomers of the pair
/// have that mass and elute elsewhere in the gradient, so such a decoy often finds a real
/// feature (on a dilution series of one cross-linked protein it held the q-value of every
/// transfer above 0.04).
fn decoy_of(all: &[Probe]) -> Option<&Probe> {
    all.iter()
        .find(|p| matches!(p.kind, Hypothesis::MassShiftDecoy(_)))
}

/// The target feature at `spot` and the feature of its decoy.
fn measure_spot(
    ms1: &Ms1RunIndex,
    lib: &Library,
    spot: &Spot,
    settings: &Settings,
    scale: PeakScale,
) -> Measured {
    let ion = &lib.ions[spot.ion];
    let target = target_of(
        ion.mono_mz,
        ion.charge,
        &ion.envelope,
        ion.isotope_share,
        spot.rt,
    );
    let Some(run_rt) = ms1.rt_range() else {
        return (None, None);
    };
    let all = probes(
        spot.ion as u32,
        spot.run as u16,
        ion.mono_mz,
        ion.charge.max(1),
        spot.rt,
        spot.sd_s,
        scale.sd_s,
        run_rt,
    );
    let at = |probe: Option<&Probe>| {
        probe.and_then(|probe| feature_at(ms1, &target, probe, settings, scale, spot.window_s))
    };
    (
        at(all.iter().find(|p| p.kind == Hypothesis::Target)),
        at(decoy_of(&all)),
    )
}

/// The apex retention time of a linear anchor: of the largest feature whose isotope pattern
/// fits, among the features around its matches.
fn linear_apex(
    ms1: &Ms1RunIndex,
    anchor: &LinearAnchor,
    settings: &Settings,
    scale: PeakScale,
) -> Option<f64> {
    let (sd, window) = match_prior(settings, scale);
    let params = params_at(settings, scale, window);
    anchor
        .rts
        .iter()
        .filter_map(|&rt| {
            let target = target_of(anchor.mono_mz, anchor.charge, &anchor.envelope, 1.0, rt);
            let search = PeakSearch {
                prior_sd_s: sd,
                peak_sd_s: scale.sd_s,
                detection: scale.detection,
            };
            quantify_envelope(ms1, &target, anchor.mono_mz, &params, search)
        })
        .filter(|f| settings.fits(f))
        .max_by(|a, b| {
            a.apex_intensity
                .total_cmp(&b.apex_intensity)
                .then(b.apex_rt.total_cmp(&a.apex_rt))
        })
        .map(|f| f.apex_rt)
}

fn by_run<T>(items: &[T], n_runs: usize, run_of: impl Fn(&T) -> usize) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); n_runs];
    for (i, item) in items.iter().enumerate() {
        out[run_of(item)].push(i);
    }
    out
}

/// Looks for a feature around every match of the library in its run, and in the same pass
/// for the linear anchors of the run, whose apex retention times the alignment is fitted on.
pub(super) fn matched(
    lib: &Library,
    anchors: &[Vec<LinearAnchor>],
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<Matched, String> {
    let mut spots: Vec<Spot> = lib
        .matches
        .iter()
        .map(|m| Spot {
            ion: m.ion,
            run: m.run,
            evidence: Evidence::Identified,
            rt: m.rt,
            sd_s: 0.0,
            window_s: 0.0,
        })
        .collect();
    let mut features: Vec<Measured> = vec![(None, None); spots.len()];
    let mut limits: Vec<Option<f64>> = vec![None; spots.len()];
    let mut thresholds: Vec<Option<f64>> = vec![None; spots.len()];
    let in_run = by_run(&spots, runs.len(), |s| s.run);
    let mut linear = vec![BTreeMap::new(); runs.len()];
    let mut scales = vec![None; runs.len()];
    for (r, run) in runs.iter().enumerate() {
        let ids = &in_run[r];
        let run_anchors = anchors.get(r).map_or(&[][..], Vec::as_slice);
        if ids.is_empty() && run_anchors.is_empty() {
            continue;
        }
        let t0 = std::time::Instant::now();
        let ms1 = run.load().map_err(|e| format!("--xl --lfq: {e}"))?;
        let mut targets: Vec<LfqTarget> = ids
            .iter()
            .map(|&i| {
                let ion = &lib.ions[spots[i].ion];
                target_of(
                    ion.mono_mz,
                    ion.charge,
                    &ion.envelope,
                    ion.isotope_share,
                    spots[i].rt,
                )
            })
            .collect();
        targets.extend(run_anchors.iter().filter_map(|a| {
            let rt = *a.rts.first()?;
            Some(target_of(a.mono_mz, a.charge, &a.envelope, 1.0, rt))
        }));
        let Some(scale) = peak_scale(&ms1, &targets, settings) else {
            log::warn!(
                target: "xl-quant",
                "{}: no elution peak width or detection curve could be estimated around its {} \
                 identifications, so nothing is quantified in it",
                run.stem,
                targets.len()
            );
            continue;
        };
        scales[r] = Some(scale);
        let (sd, window) = match_prior(settings, scale);
        for &i in ids {
            spots[i].sd_s = sd;
            spots[i].window_s = window;
        }
        let measured: Vec<(usize, Measured)> = ids
            .par_iter()
            .map(|&i| (i, measure_spot(&ms1, lib, &spots[i], settings, scale)))
            .collect();
        for (i, m) in measured {
            limits[i] = m
                .0
                .as_ref()
                .and_then(|f| apex_to_limit(&ms1, &lib.ions[spots[i].ion].envelope, f));
            thresholds[i] = m
                .0
                .as_ref()
                .and_then(|f| apex_to_threshold(&ms1, &lib.ions[spots[i].ion], f, scale));
            features[i] = m;
        }
        linear[r] = run_anchors
            .par_iter()
            .filter_map(|a| Some((a.key, linear_apex(&ms1, a, settings, scale)?)))
            .collect();
        log::debug!(
            target: "xl-quant",
            "{}: elution peak sd {:.1} s at {:.2} s between MS1 scans; detection threshold {:.2} \
             detection limits, log noise {:.2}, floor {:.2}, dropout {:.3}; {} of {} matches and {} \
             of {} linear anchors with a feature [{:.2}s]",
            run.stem,
            scale.sd_s,
            scale.step_s,
            scale.detection.threshold,
            scale.detection.noise,
            scale.detection.floor,
            scale.detection.dropout,
            ids.iter().filter(|&&i| features[i].0.is_some()).count(),
            ids.len(),
            linear[r].len(),
            run_anchors.len(),
            t0.elapsed().as_secs_f64()
        );
    }
    Ok(Matched {
        spots,
        features,
        apex_to_limit: limits,
        apex_to_threshold: thresholds,
        linear,
        scales,
    })
}

/// Where a transfer is looked for in a run of elution width `scale`: the prior on the apex
/// combines the uncertainty of the predicted retention time with the width of a peak.
fn transfer_spot(t: &Transfer, scale: PeakScale) -> Spot {
    let sd = t.sd_s.hypot(scale.sd_s);
    Spot {
        ion: t.ion,
        run: t.run,
        evidence: Evidence::Transferred,
        rt: t.rt,
        sd_s: sd,
        window_s: half_window(sd, scale),
    }
}

/// Measures every transfer around its predicted retention time, in the runs whose elution
/// width is known.
pub(super) fn transferred(
    lib: &Library,
    transfers: &[Transfer],
    scales: &[Option<PeakScale>],
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<Vec<Row>, String> {
    let mut rows: Vec<Row> = transfers
        .iter()
        .filter_map(|t| {
            let scale = scales.get(t.run).copied().flatten()?;
            Some(Row {
                group: t.group,
                spot: transfer_spot(t, scale),
                scan: 0,
                csm_score: f64::NAN,
                n_csms: 0,
                feature: None,
                decoy: None,
                score: None,
                q: None,
                lost_to: None,
                apex_to_limit: None,
                apex_to_threshold: None,
            })
        })
        .collect();
    let in_run = by_run(&rows, runs.len(), |r| r.spot.run);
    for (r, run) in runs.iter().enumerate() {
        let (ids, Some(scale)) = (&in_run[r], scales.get(r).copied().flatten()) else {
            continue;
        };
        if ids.is_empty() {
            continue;
        }
        let ms1 = run.load().map_err(|e| format!("--xl --lfq --mbr: {e}"))?;
        let measured: Vec<(usize, Measured)> = ids
            .par_iter()
            .map(|&i| (i, measure_spot(&ms1, lib, &rows[i].spot, settings, scale)))
            .collect();
        for (i, (feature, decoy)) in measured {
            rows[i].apex_to_limit = feature
                .as_ref()
                .and_then(|f| apex_to_limit(&ms1, &lib.ions[rows[i].spot.ion].envelope, f));
            rows[i].apex_to_threshold = feature
                .as_ref()
                .and_then(|f| apex_to_threshold(&ms1, &lib.ions[rows[i].spot.ion], f, scale));
            rows[i].feature = feature;
            rows[i].decoy = decoy;
        }
    }
    Ok(rows)
}

#[cfg(test)]
#[path = "tests/measure.rs"]
mod tests;
