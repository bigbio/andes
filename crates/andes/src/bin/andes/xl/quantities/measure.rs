//! MS1 measurement of cross-link ions: around the retention time of a match, or around the
//! predicted retention time of a transfer, each next to a decoy feature that the q-values
//! are computed against. The width of the elution peaks of a run is estimated from the run
//! itself and sets the smoothing, the prior on the apex and the extraction window.

use std::collections::BTreeMap;

use model::stats::{median_mut, Even};
use output::statistics::thousands;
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
use super::labelled::{self, Shifts};
use super::library::{Library, Traced};
use super::voltages::{Series, Voltages};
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
    /// The match whose feature it is transferred from, as its index in the library.
    pub(super) donor: usize,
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
    /// Per run, the retention-time shift of each channel of the labelled reagent family;
    /// `None` without a family or in a run that was not measured.
    pub(super) shifts: Vec<Option<Shifts>>,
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

/// The target of an ion as `traced` in one channel, around `rt`.
fn traced_target(traced: &Traced<'_>, rt: f64) -> LfqTarget {
    target_of(
        traced.mono_mz,
        traced.charge,
        traced.envelope,
        traced.isotope_share,
        rt,
    )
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
pub(super) fn match_prior(settings: &Settings, scale: PeakScale) -> (f64, f64) {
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

/// What a run shows of its own elution peaks: the median time between its MS1 scans, in
/// seconds, the median width of the pattern traces around its matches (`None` without a trace
/// to measure), and the counts of recorded and missed isotopes its detection curve is fitted
/// on.
struct RunShape {
    step_s: f64,
    sd_s: Option<f64>,
    counts: DetectionCounts,
}

/// The elution width and detection curve of all runs of the experiment together, for a run
/// whose matches are too few to estimate its own: the runs share the chromatography and the
/// instrument, and the detection curve is in units of each scan's own detection limit.
struct Pooled {
    sd_s: Option<f64>,
    detection: Option<Detection>,
}

/// The shape of a run from its `targets`, each traced in the series of its FAIMS voltage.
fn run_shape(
    ms1: &impl Series,
    targets: &[(Option<f32>, LfqTarget)],
    settings: &Settings,
) -> Option<RunShape> {
    let step_s = ms1.step_s()?;
    let params = LfqParams {
        rt_window_s: WIDTH_WINDOW_S,
        ..settings.params.clone()
    };
    let mut widths: Vec<f64> = targets
        .par_iter()
        .filter_map(|(voltage, t)| {
            let (rt, signal) = pattern_trace(ms1.at(*voltage)?, t, &params)?;
            elution_sd_s(&rt, &signal, step_s)
        })
        .collect();
    let sd_s = median_mut(&mut widths, Even::Upper).filter(|sd| sd.is_finite() && *sd > 0.0);
    let counts = targets
        .par_iter()
        .fold(DetectionCounts::default, |mut counts, (voltage, t)| {
            if let Some(ms1) = ms1.at(*voltage) {
                counts.count(ms1, t, &params);
            }
            counts
        })
        .reduce(DetectionCounts::default, |mut a, b| {
            a.merge(&b);
            a
        });
    Some(RunShape {
        step_s,
        sd_s,
        counts,
    })
}

impl RunShape {
    /// The run's peak scale from its own matches, with what they cannot give taken from
    /// `pooled`.
    fn scale(&self, pooled: Option<&Pooled>) -> Option<PeakScale> {
        Some(PeakScale {
            sd_s: self.sd_s.or_else(|| pooled?.sd_s)?,
            step_s: self.step_s,
            detection: self.counts.fit().or_else(|| pooled?.detection)?,
        })
    }
}

fn pooled<'a>(shapes: impl Iterator<Item = &'a RunShape>) -> Pooled {
    let mut widths = Vec::new();
    let mut counts = DetectionCounts::default();
    for shape in shapes {
        widths.extend(shape.sd_s);
        counts.merge(&shape.counts);
    }
    Pooled {
        sd_s: median_mut(&mut widths, Even::Upper),
        detection: counts.fit(),
    }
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
    ion: &Traced<'_>,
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

/// The decoy an identified spot competes with: the same envelope at a shifted mass and the
/// same time. The same mass at a shifted time is no decoy for a cross-link: site isomers of
/// the pair have that mass and elute elsewhere in the gradient, so such a decoy often finds a
/// real feature (on a dilution series of one cross-linked protein it held the q-value of every
/// transfer above 0.04).
fn decoy_of(all: &[Probe]) -> Option<&Probe> {
    all.iter()
        .find(|p| matches!(p.kind, Hypothesis::MassShiftDecoy(_)))
}

/// The target feature at `spot`, measured with the ion's values in `channel`, and the
/// feature of its decoy.
///
/// An identified spot, and a transfer whose envelope has too few isotopes to reorder, compete
/// with the envelope at a shifted mass. A transfer competes with the stronger of two decoys,
/// each the null of one way a transfer goes wrong: the envelope at a shifted mass meets the
/// ions that sit at a random m/z, as an unrelated ion can sit at the transfer's own; the
/// transfer's own isotope traces read through the reordered envelope of `zigzag` meet noise
/// that the envelope fits by chance. Neither alone is exchangeable with an absent ion: an
/// unrelated ion at the transfer's m/z has an isotope pattern of its own, which fits the
/// true envelope better than the reordered one, and the shifted mass rarely holds the noise
/// at the transfer's m/z. Taking the stronger of the two keeps the competition conservative
/// against both. All are read in the MS1 series of the spot's FAIMS voltage, and nothing is found
/// where the run has none.
fn measure_spot(
    ms1: &impl Series,
    lib: &Library,
    spot: &Spot,
    channel: usize,
    settings: &Settings,
    scale: PeakScale,
) -> Measured {
    let ion = lib.traced(spot.ion, channel);
    let target = traced_target(&ion, spot.rt);
    let Some((ms1, run_rt)) = ms1
        .at(spot.voltage)
        .and_then(|ms1| Some((ms1, ms1.rt_range()?)))
    else {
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
    let at = |probe: Option<&Probe>, t: &LfqTarget| {
        probe.and_then(|probe| feature_at(ms1, t, probe, settings, scale, spot.window_s))
    };
    let own = all.iter().find(|p| p.kind == Hypothesis::Target);
    let shifted = at(decoy_of(&all), &target);
    let reordered = zigzag(&target.envelope);
    let decoy = if spot.evidence == Evidence::Transferred && reordered != target.envelope {
        let pattern = at(
            own,
            &LfqTarget {
                envelope: reordered,
                ..target.clone()
            },
        );
        stronger(shifted, pattern, spot, settings)
    } else {
        shifted
    };
    (at(own, &target), decoy)
}

/// Of two decoy features, the one with the higher feature score at `spot`. The score is taken
/// against the larger of their two heights, which orders them as the experiment's largest
/// feature, the reference of the score, does.
fn stronger(
    a: Option<FeatureQuant>,
    b: Option<FeatureQuant>,
    spot: &Spot,
    settings: &Settings,
) -> Option<FeatureQuant> {
    let top = [&a, &b]
        .into_iter()
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    let score = |f: &Option<FeatureQuant>| {
        f.as_ref()
            .and_then(|f| super::feature_score(f, spot, top, settings))
    };
    match (score(&a), score(&b)) {
        (Some(x), Some(y)) if y > x => b,
        (None, Some(_)) => b,
        (Some(_), _) => a,
        (None, None) => a.or(b),
    }
}

/// The envelope with its isotopes in the order first, last, second, second to last, and so
/// on: the shares of the envelope in a pattern that no ion has. Noise does not know the order
/// of the isotopes, so on average this envelope fits it as well as the true one, while the
/// ion's own signal fits the true one. An envelope of one or two isotopes comes back as it was.
fn zigzag(envelope: &[f64]) -> Vec<f64> {
    let n = envelope.len();
    (0..n)
        .map(|k| {
            let i = if k % 2 == 0 { k / 2 } else { n - 1 - k / 2 };
            envelope[i]
        })
        .collect()
}

/// The apex retention time of a linear anchor: of the largest feature whose isotope pattern
/// fits, among the features around its matches, each in the MS1 series of the FAIMS voltage of its
/// match.
fn linear_apex(
    ms1: &impl Series,
    anchor: &LinearAnchor,
    settings: &Settings,
    scale: PeakScale,
) -> Option<f64> {
    let (sd, window) = match_prior(settings, scale);
    let params = params_at(settings, scale, window);
    anchor
        .rts
        .iter()
        .filter_map(|&(rt, voltage)| {
            let target = target_of(anchor.mono_mz, anchor.charge, &anchor.envelope, 1.0, rt);
            let search = PeakSearch {
                prior_sd_s: sd,
                peak_sd_s: scale.sd_s,
                detection: scale.detection,
            };
            quantify_envelope(ms1.at(voltage)?, &target, anchor.mono_mz, &params, search)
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

/// The targets of the matches `ids`, each in its own channel, and of the linear anchors of
/// one run, each with the FAIMS voltage of its spectrum.
fn run_targets(
    lib: &Library,
    spots: &[Spot],
    ids: &[usize],
    anchors: &[LinearAnchor],
) -> Vec<(Option<f32>, LfqTarget)> {
    let mut targets: Vec<(Option<f32>, LfqTarget)> = ids
        .iter()
        .map(|&i| {
            let traced = lib.traced(spots[i].ion, lib.matches[i].channel);
            (spots[i].voltage, traced_target(&traced, spots[i].rt))
        })
        .collect();
    targets.extend(anchors.iter().filter_map(|a| {
        let &(rt, voltage) = a.rts.first()?;
        let target = target_of(a.mono_mz, a.charge, &a.envelope, 1.0, rt);
        Some((voltage, target))
    }));
    targets
}

/// Measures the matches `ids`, each with the values of its own channel, and the linear anchors
/// of run `r` at its peak scale, into `out`; with a labelled reagent family, learns the run's
/// channel RT shifts from the features of the matches.
fn measure_run(
    out: &mut Matched,
    lib: &Library,
    (r, ids, anchors): (usize, &[usize], &[LinearAnchor]),
    ms1: &impl Series,
    settings: &Settings,
    scale: PeakScale,
) {
    out.scales[r] = Some(scale);
    let (sd, window) = match_prior(settings, scale);
    for &i in ids {
        out.spots[i].sd_s = sd;
        out.spots[i].window_s = window;
    }
    let spots = &out.spots;
    let measured: Vec<(usize, Measured)> = ids
        .par_iter()
        .map(|&i| {
            let channel = lib.matches[i].channel;
            (
                i,
                measure_spot(ms1, lib, &spots[i], channel, settings, scale),
            )
        })
        .collect();
    for (i, m) in measured {
        let ion = lib.traced(out.spots[i].ion, lib.matches[i].channel);
        if let (Some(f), Some(ms1)) = (m.0.as_ref(), ms1.at(out.spots[i].voltage)) {
            out.apex_to_limit[i] = apex_to_limit(ms1, ion.envelope, f);
            out.apex_to_threshold[i] = apex_to_threshold(ms1, &ion, f, scale);
        }
        out.features[i] = m;
    }
    if settings.family.is_some() {
        out.shifts[r] = Some(labelled::learn_shifts(
            ms1,
            lib,
            ids,
            &out.features,
            scale,
            settings,
        ));
    }
    out.linear[r] = anchors
        .par_iter()
        .filter_map(|a| Some((a.key, linear_apex(ms1, a, settings, scale)?)))
        .collect();
}

/// Logs the channel RT shifts of run `stem`, once every run's are pooled, when its labelled
/// reagent family carries deuterium; a family without deuterium has its one line from
/// `matched`.
fn log_shifts(stem: &str, settings: &Settings, shifts: Option<&Shifts>) {
    let (Some(family), Some(shifts)) = (settings.family.as_ref(), shifts) else {
        return;
    };
    if family.has_deuterium() {
        log::info!(
            target: "xl-quant",
            "{stem}: {}",
            labelled::shifts_message(family, shifts)
        );
    }
}

/// Warns of the matches or transfers of run `stem`, by their FAIMS `voltages`, that are not
/// measured because the run has several voltages and no MS1 scans at theirs.
fn warn_without_series(stem: &str, ms1: &Voltages, voltages: impl Iterator<Item = Option<f32>>) {
    let n = voltages.filter(|&v| ms1.at(v).is_none()).count();
    if n > 0 {
        log::warn!(
            target: "xl-quant",
            "{stem}: {} cross-link ions were identified at a FAIMS voltage, or at none, that the \
             run has no MS1 scans of; they are not measured in it",
            thousands(n)
        );
    }
}

/// Looks for a feature around every match of the library in its run, and in the same pass
/// for the linear anchors of the run, whose apex retention times the alignment is fitted on.
/// A run whose matches are too few to give its elution width or detection curve is measured
/// after the others, with what it lacks taken from all runs together.
pub(super) fn matched(
    lib: &Library,
    anchors: &[Vec<LinearAnchor>],
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<Matched, String> {
    let spots: Vec<Spot> = lib
        .matches
        .iter()
        .map(|m| Spot {
            ion: m.ion,
            run: m.run,
            evidence: Evidence::Identified,
            voltage: m.voltage,
            rt: m.rt,
            sd_s: 0.0,
            window_s: 0.0,
        })
        .collect();
    let in_run = by_run(&spots, runs.len(), |s| s.run);
    let mut out = Matched {
        features: vec![(None, None); spots.len()],
        apex_to_limit: vec![None; spots.len()],
        apex_to_threshold: vec![None; spots.len()],
        spots,
        linear: vec![BTreeMap::new(); runs.len()],
        scales: vec![None; runs.len()],
        shifts: vec![None; runs.len()],
    };
    if let Some(family) = settings.family.as_ref().filter(|f| !f.has_deuterium()) {
        log::info!(
            target: "xl-quant",
            "channel RT shifts: none, as no form of {} carries deuterium; its channels are \
             taken to co-elute in every run",
            family.name
        );
    }
    let mut shapes: Vec<Option<RunShape>> = (0..runs.len()).map(|_| None).collect();
    let mut deferred = Vec::new();
    for (r, run) in runs.iter().enumerate() {
        let ids = in_run[r].as_slice();
        let run_anchors = anchors.get(r).map_or(&[][..], Vec::as_slice);
        if ids.is_empty() && run_anchors.is_empty() {
            continue;
        }
        let t0 = std::time::Instant::now();
        let ms1 = Voltages::load(run).map_err(|e| format!("--xl --lfq: {e}"))?;
        warn_without_series(run.stem, &ms1, ids.iter().map(|&i| out.spots[i].voltage));
        let targets = run_targets(lib, &out.spots, ids, run_anchors);
        shapes[r] = run_shape(&ms1, &targets, settings);
        let Some(scale) = shapes[r].as_ref().and_then(|shape| shape.scale(None)) else {
            deferred.push(r);
            continue;
        };
        measure_run(&mut out, lib, (r, ids, run_anchors), &ms1, settings, scale);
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
            ids.iter().filter(|&&i| out.features[i].0.is_some()).count(),
            ids.len(),
            out.linear[r].len(),
            run_anchors.len(),
            t0.elapsed().as_secs_f64()
        );
    }
    measure_deferred(
        &mut out,
        lib,
        (anchors, &in_run),
        runs,
        settings,
        (&shapes, deferred),
    )?;
    labelled::pool_shifts(&mut out.shifts);
    for (run, shifts) in runs.iter().zip(&out.shifts) {
        log_shifts(run.stem, settings, shifts.as_ref());
    }
    Ok(out)
}

/// Measures the `deferred` runs, whose own matches were too few for their peak scale, with
/// what they lack from the `shapes` of all runs together.
fn measure_deferred(
    out: &mut Matched,
    lib: &Library,
    (anchors, in_run): (&[Vec<LinearAnchor>], &[Vec<usize>]),
    runs: &[RunMs1<'_>],
    settings: &Settings,
    (shapes, deferred): (&[Option<RunShape>], Vec<usize>),
) -> Result<(), String> {
    if deferred.is_empty() {
        return Ok(());
    }
    let pooled = pooled(shapes.iter().flatten());
    for r in deferred {
        let ids = in_run[r].as_slice();
        let run_anchors = anchors.get(r).map_or(&[][..], Vec::as_slice);
        let n = ids.len() + run_anchors.len();
        let Some(scale) = shapes[r]
            .as_ref()
            .and_then(|shape| shape.scale(Some(&pooled)))
        else {
            log::warn!(
                target: "xl-quant",
                "{}: no elution peak width or detection curve could be estimated around its {} \
                 identifications, nor from the other runs, so nothing is quantified in it",
                runs[r].stem,
                n
            );
            continue;
        };
        log::info!(
            target: "xl-quant",
            "{}: its {} identifications are too few to estimate its elution peak width or \
             detection curve; it is measured with those of all runs together",
            runs[r].stem,
            n
        );
        let ms1 = Voltages::load(&runs[r]).map_err(|e| format!("--xl --lfq: {e}"))?;
        measure_run(out, lib, (r, ids, run_anchors), &ms1, settings, scale);
    }
    Ok(())
}

/// Where a transfer is looked for in a run of elution width `scale`: the prior on the apex
/// combines the uncertainty of the predicted retention time with the width of a peak. `voltage` is
/// the FAIMS voltage of its donor.
fn transfer_spot(t: &Transfer, voltage: Option<f32>, scale: PeakScale) -> Spot {
    let sd = t.sd_s.hypot(scale.sd_s);
    Spot {
        ion: t.ion,
        run: t.run,
        evidence: Evidence::Transferred,
        voltage,
        rt: t.rt,
        sd_s: sd,
        window_s: half_window(sd, scale),
    }
}

/// Measures every transfer around its predicted retention time, in the runs whose elution
/// width is known, with the values of the first channel (`--mbr` takes no labelled reagent
/// family).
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
                spot: transfer_spot(t, lib.matches[t.donor].voltage, scale),
                scan: 0,
                csm_score: f64::NAN,
                n_csms: 0,
                feature: None,
                shift_s: 0.0,
                channel: 0,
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
        let ms1 = Voltages::load(run).map_err(|e| format!("--xl --lfq --mbr: {e}"))?;
        warn_without_series(run.stem, &ms1, ids.iter().map(|&i| rows[i].spot.voltage));
        let measured: Vec<(usize, Measured)> = ids
            .par_iter()
            .map(|&i| {
                (
                    i,
                    measure_spot(&ms1, lib, &rows[i].spot, 0, settings, scale),
                )
            })
            .collect();
        for (i, (feature, decoy)) in measured {
            let ion = lib.traced(rows[i].spot.ion, 0);
            if let (Some(f), Some(ms1)) = (feature.as_ref(), ms1.at(rows[i].spot.voltage)) {
                rows[i].apex_to_limit = apex_to_limit(ms1, ion.envelope, f);
                rows[i].apex_to_threshold = apex_to_threshold(ms1, &ion, f, scale);
            }
            rows[i].feature = feature;
            rows[i].decoy = decoy;
        }
    }
    Ok(rows)
}

#[cfg(test)]
#[path = "tests/measure.rs"]
mod tests;
