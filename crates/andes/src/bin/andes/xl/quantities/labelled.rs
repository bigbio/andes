//! Labelled cross-link quantification: the channels of a cross-link made with the forms of one
//! isotope-labelled reagent are fitted together over their spanning envelopes.
//!
//! A deuterated form elutes slightly before the light one, so each run learns the retention-time
//! shift of every channel from the ions identified in that channel and in the first: the shift
//! of one ion is profiled with both channels in the model (`quant::label::profile_shift`), and
//! the run's shift is the median of those of its ions once there are enough of them.

use std::collections::BTreeMap;

use output::statistics::thousands;
use quant::label::{
    learn_rt_shifts, profile_shift, FitParams, GroupProbe, DEFAULT_WIDTHS, MIN_SHIFT_PAIRS,
    SHIFT_SEARCH_PEAK_SDS,
};
use quant::ms1::Ms1RunIndex;
use rayon::prelude::*;

use super::family::Family;
use super::library::Library;
use super::measure::{Measured, PeakScale};
use super::Settings;

/// The retention-time shift of each channel of the labelled reagent family in one run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Shifts {
    /// Seconds from channel 1's apex to each channel's (0 for channel 1).
    pub(super) shift_s: Vec<f64>,
    /// Links behind each channel's shift.
    pub(super) pairs: Vec<usize>,
}

impl Shifts {
    /// No shift in any of `n` channels, learnt from no link.
    fn none(n: usize) -> Self {
        Self {
            shift_s: vec![0.0; n],
            pairs: vec![0; n],
        }
    }
}

/// The probe of ion `ion` in every channel around `t_hat`, in a run of elution width `scale`,
/// with channel `c` expected `shifts[c]` seconds from the first (0 where `shifts` ends). The
/// prior on the apex is a peak wide but no narrower than a scan, and every channel is free.
pub(super) fn probe_of(
    lib: &Library,
    ion: usize,
    t_hat: f64,
    scale: PeakScale,
    shifts: &[f64],
) -> GroupProbe {
    let ion = &lib.ions[ion];
    let n = ion.channels.len();
    let mut rt_shift: Vec<f64> = shifts.iter().copied().take(n).collect();
    rt_shift.resize(n, 0.0);
    GroupProbe {
        charge: ion.charge,
        channel_mz: ion.channels.iter().map(|c| c.mono_mz).collect(),
        envelopes: ion.channels.iter().map(|c| c.model).collect(),
        t_hat,
        s: scale.sd_s.max(scale.step_s),
        w_prior: scale.sd_s,
        rt_shift,
        free: vec![true; n],
        mobility: None,
        pinned: false,
    }
}

/// Shifts tried per elution-peak standard deviation when the MS1 scans are farther apart than
/// that: on clean signal the likelihood of a channel's shift peaks within a fraction of a peak
/// standard deviation of the true shift, and a coarser grid steps over that peak.
const SHIFT_STEPS_PER_PEAK_SD: f64 = 4.0;

/// The shifts a channel's apex is tried at, in seconds: one MS1 scan apart, or
/// `SHIFT_STEPS_PER_PEAK_SD` per elution-peak standard deviation where the scans are farther
/// apart, out to `SHIFT_SEARCH_PEAK_SDS` peak standard deviations on either side. Empty for a
/// scale without a positive scan step or peak width.
fn shift_grid(scale: PeakScale) -> Vec<f64> {
    let sd = scale.sd_s;
    let step = scale.step_s.min(sd / SHIFT_STEPS_PER_PEAK_SD);
    if !(step > 0.0 && sd > 0.0 && step.is_finite() && sd.is_finite()) {
        return Vec::new();
    }
    let half = (SHIFT_SEARCH_PEAK_SDS * sd / step).ceil() as i64;
    (-half..=half).map(|k| k as f64 * step).collect()
}

/// An ion identified in the first channel and in another one of a run.
struct Anchor {
    ion: usize,
    /// Where the first channel elutes, in seconds.
    t: f64,
    /// The other channels the ion is identified in.
    channels: Vec<usize>,
}

/// The ions of the matches `ids` of one run identified in the first channel and in at least one
/// other, each placed at the apex of the feature of its best first-channel match when its
/// isotope pattern fits, else at the retention time of that match.
fn anchors(
    lib: &Library,
    ids: &[usize],
    features: &[Measured],
    settings: &Settings,
) -> Vec<Anchor> {
    let mut by_ion: BTreeMap<usize, (Option<usize>, Vec<usize>)> = BTreeMap::new();
    for &i in ids {
        let m = &lib.matches[i];
        let (best, channels) = by_ion.entry(m.ion).or_default();
        if m.channel == 0 {
            if best.is_none_or(|b| m.score > lib.matches[b].score) {
                *best = Some(i);
            }
        } else if !channels.contains(&m.channel) {
            channels.push(m.channel);
        }
    }
    by_ion
        .into_iter()
        .filter_map(|(ion, (best, mut channels))| {
            let best = best?;
            if channels.is_empty() {
                return None;
            }
            channels.sort_unstable();
            let t = features
                .get(best)
                .and_then(|(f, _)| f.as_ref())
                .filter(|f| settings.fits(f))
                .map_or(lib.matches[best].rt, |f| f.apex_rt);
            Some(Anchor { ion, t, channels })
        })
        .collect()
}

/// The retention-time shift of each channel of the family in one run, from the matches `ids`
/// of the run and their `features` (by match): every ion identified in the first channel and in
/// another gives that channel one shift, profiled on the run's MS1, and a channel with
/// `MIN_SHIFT_PAIRS` shifts or more takes their median. A family without deuterium is not
/// fitted: its channels co-elute.
pub(super) fn learn_shifts(
    ms1: &Ms1RunIndex,
    lib: &Library,
    ids: &[usize],
    features: &[Measured],
    scale: PeakScale,
    settings: &Settings,
) -> Shifts {
    let Some(family) = settings.family.as_ref() else {
        return Shifts::none(0);
    };
    let n = family.labels.len();
    if !family.has_deuterium() {
        return Shifts::none(n);
    }
    let grid = shift_grid(scale);
    let params = FitParams {
        tol_ppm: family.tol_ppm,
        widths: DEFAULT_WIDTHS,
    };
    let zeros = vec![0.0; n];
    let estimates: Vec<(usize, f64)> = anchors(lib, ids, features, settings)
        .par_iter()
        .filter(|a| lib.ions[a.ion].channels.len() == n)
        .flat_map_iter(|a| {
            let probe = probe_of(lib, a.ion, a.t, scale, &zeros);
            a.channels
                .iter()
                .filter_map(|&c| {
                    profile_shift(ms1, &probe, 0, c, &grid, &params)
                        .filter(|s| s.is_finite())
                        .map(|s| (c, s))
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let pairs = (0..n)
        .map(|c| estimates.iter().filter(|e| e.0 == c).count())
        .collect();
    Shifts {
        shift_s: learn_rt_shifts(&estimates, n, MIN_SHIFT_PAIRS),
        pairs,
    }
}

/// What a run's `shifts` are, for its log line: each channel after the first, with the links
/// its shift was learnt from, or the count that fell short of `MIN_SHIFT_PAIRS`.
pub(super) fn shifts_message(family: &Family, shifts: &Shifts) -> String {
    let channels: Vec<String> = family
        .labels
        .iter()
        .enumerate()
        .skip(1)
        .map(|(c, label)| {
            let shift = shifts.shift_s.get(c).copied().unwrap_or(0.0);
            let pairs = shifts.pairs.get(c).copied().unwrap_or(0);
            if pairs >= MIN_SHIFT_PAIRS {
                format!(
                    "{label} {shift:+.2} s from {} links identified in both channels",
                    thousands(pairs)
                )
            } else {
                format!(
                    "{label} {shift:+.2} s ({} links identified in both channels, fewer than \
                     {MIN_SHIFT_PAIRS})",
                    thousands(pairs)
                )
            }
        })
        .collect();
    format!("channel RT shifts: {}", channels.join("; "))
}

#[cfg(test)]
#[path = "tests/labelled.rs"]
pub(super) mod tests;
