//! Labelled cross-link quantification: the channels of a cross-link made with the forms of one
//! isotope-labelled reagent are fitted together over their spanning envelopes.
//!
//! A deuterated form elutes slightly before the light one, so each run learns the retention-time
//! shift of every channel from the ions identified in that channel and in the first: the shift
//! of one ion is profiled with both channels in the model (`quant::label::profile_shift`), and
//! the run's shift is the median of those of its ions once there are enough of them.
//!
//! Each row of an identified elution group (one ion in one run) is then fitted once over every
//! channel (`fit_rows`): the matches of the ion in the run that lie in the row's window
//! identify its channels, and `quant::label::fit_channels` fits the channels with the shifts of
//! the run, keeping the channels without an identification in the model without reporting them.

use std::collections::BTreeMap;

use output::statistics::thousands;
use quant::label::{
    classify_identified, fit_channels, learn_rt_shifts, log2_ratio_cov, profile_shift,
    ChannelStatus, ClassifyParams, FitParams, GroupFit, GroupProbe, DEFAULT_WIDTHS,
    MIN_SHIFT_PAIRS, SHIFT_SEARCH_PEAK_SDS,
};
use quant::ms1::Ms1RunIndex;
use rayon::prelude::*;

use super::family::Family;
use super::groups::{Group, Peak};
use super::library::Library;
use super::measure::{Matched, Measured, PeakScale};
use super::{accepted, Evidence, Row, Settings};
use crate::quant::run::RunMs1;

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

/// The matches that identify one channel of a row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct ChannelId {
    /// The best of them, by score, as its index in the library.
    pub(super) best: usize,
    /// How many there are.
    pub(super) n_csms: u32,
}

/// The joint fit of the channels of one row and the matches that identify each channel.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct RowFit {
    /// `None` when no channel is identified or the fit fails.
    pub(super) fit: Option<GroupFit>,
    /// Per channel, the matches that identify it; `None` for a channel without one.
    pub(super) ids: Vec<Option<ChannelId>>,
}

impl RowFit {
    /// No fit and no identification in any of `n` channels.
    pub(super) fn none(n: usize) -> Self {
        Self {
            fit: None,
            ids: vec![None; n],
        }
    }
}

/// What the rows are fitted from: the library, the measured matches, the peaks of the matches,
/// the elution groups and the rows.
pub(super) struct RowInputs<'a> {
    pub(super) lib: &'a Library,
    pub(super) matched: &'a Matched,
    pub(super) peaks: &'a [Peak],
    pub(super) groups: &'a [Group],
    pub(super) rows: &'a [Row],
}

/// A row of a run to fit, at the apex of its member peak on the first channel's time, with the
/// matches that identify each of its channels.
struct RowIds {
    row: usize,
    t_ref: f64,
    ids: Vec<Option<ChannelId>>,
}

/// The apex of the peak a row stands for, on the time of the first channel: the member of its
/// elution group with the row's ion and run.
fn t_ref(input: &RowInputs<'_>, row: &Row) -> Option<f64> {
    input
        .groups
        .get(row.group)?
        .members
        .iter()
        .filter_map(|&i| input.peaks.get(i))
        .find(|p| p.ion == row.spot.ion && p.run == row.spot.run)
        .map(|p| p.rt)
}

/// The identified rows of run `r` that keep their peak, each with the matches that identify
/// each of its `n` channels: a match of the row's ion in the run identifies its channel when
/// its retention time, less the channel's shift, lies within the row's half-window of the row's
/// apex, and that apex is the nearest of the ion's rows in the run. A row whose peak is another
/// elution group's (`Row::lost_to`) is not among them, so it takes no match from that group.
fn identifications(input: &RowInputs<'_>, r: usize, shifts: &[f64], n: usize) -> Vec<RowIds> {
    let mut by_ion: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut out: Vec<RowIds> = Vec::new();
    for (k, row) in input.rows.iter().enumerate() {
        if row.spot.run != r || row.spot.evidence != Evidence::Identified || row.lost_to.is_some() {
            continue;
        }
        if let Some(t_ref) = t_ref(input, row) {
            by_ion.entry(row.spot.ion).or_default().push(out.len());
            out.push(RowIds {
                row: k,
                t_ref,
                ids: vec![None; n],
            });
        }
    }
    for (j, m) in input.lib.matches.iter().enumerate() {
        if m.run != r || m.channel >= n {
            continue;
        }
        let Some(candidates) = by_ion.get(&m.ion) else {
            continue;
        };
        let t = m.rt - shifts.get(m.channel).copied().unwrap_or(0.0);
        let Some(&nearest) = candidates.iter().min_by(|&&a, &&b| {
            (out[a].t_ref - t)
                .abs()
                .total_cmp(&(out[b].t_ref - t).abs())
        }) else {
            continue;
        };
        let entry = &mut out[nearest];
        if (t - entry.t_ref).abs() > input.rows[entry.row].spot.window_s {
            continue;
        }
        let slot = &mut entry.ids[m.channel];
        match slot {
            Some(id) => {
                id.n_csms += 1;
                if m.score > input.lib.matches[id.best].score {
                    id.best = j;
                }
            }
            None => *slot = Some(ChannelId { best: j, n_csms: 1 }),
        }
    }
    out
}

/// The joint fit of every identified row of run `r` over the channels of the family, on the
/// run's MS1 `ms1`, by row index: each at its member peak's apex, with the run's channel shifts,
/// its identified channels fitted freely and the others held in the model. Empty without a
/// family or a peak scale of the run.
pub(super) fn fit_rows_in_run(
    ms1: &Ms1RunIndex,
    r: usize,
    input: &RowInputs<'_>,
    settings: &Settings,
) -> Vec<(usize, RowFit)> {
    let (Some(family), Some(scale)) = (
        settings.family.as_ref(),
        input.matched.scales.get(r).copied().flatten(),
    ) else {
        return Vec::new();
    };
    let n = family.labels.len();
    let shifts: Vec<f64> = input
        .matched
        .shifts
        .get(r)
        .and_then(Option::as_ref)
        .map_or_else(|| vec![0.0; n], |s| s.shift_s.clone());
    let params = FitParams {
        tol_ppm: family.tol_ppm,
        widths: DEFAULT_WIDTHS,
    };
    identifications(input, r, &shifts, n)
        .into_par_iter()
        .map(|found| {
            let ion = input.rows[found.row].spot.ion;
            let identified: Vec<bool> = found.ids.iter().map(Option::is_some).collect();
            let fit = (input.lib.ions[ion].channels.len() == n)
                .then(|| probe_of(input.lib, ion, found.t_ref, scale, &shifts))
                .and_then(|probe| fit_channels(ms1, &probe, &identified, &params));
            (
                found.row,
                RowFit {
                    fit,
                    ids: found.ids,
                },
            )
        })
        .collect()
}

/// The joint fit of every row, by row index, loading the MS1 of each run with rows and a peak
/// scale once; a row of a run without a peak scale, a transfer, or a row whose peak is another
/// elution group's has no fit and no identification.
pub(super) fn fit_rows(
    input: &RowInputs<'_>,
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<Vec<RowFit>, String> {
    let n = settings.family.as_ref().map_or(0, |f| f.labels.len());
    let mut fits = vec![RowFit::none(n); input.rows.len()];
    for (r, run) in runs.iter().enumerate() {
        let scaled = input.matched.scales.get(r).copied().flatten().is_some();
        if !scaled || !input.rows.iter().any(|row| row.spot.run == r) {
            continue;
        }
        let t0 = std::time::Instant::now();
        let ms1 = run.load().map_err(|e| format!("--xl --lfq: {e}"))?;
        let fitted = fit_rows_in_run(&ms1, r, input, settings);
        log::debug!(
            target: "xl-quant",
            "{}: {} of {} rows fitted jointly over the channels [{:.2}s]",
            run.stem,
            fitted.iter().filter(|(_, f)| f.fit.is_some()).count(),
            fitted.len(),
            t0.elapsed().as_secs_f64()
        );
        for (k, fit) in fitted {
            fits[k] = fit;
        }
    }
    Ok(fits)
}

/// The value of one channel of a row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct ChannelValue {
    /// `None` for a channel without an identification.
    pub(super) status: Option<ChannelStatus>,
    /// The joint-fit quantity and its standard error, for an identified channel with a fit.
    pub(super) quantity: Option<f64>,
    pub(super) quantity_se: Option<f64>,
    /// log2 of the channel over the first and its standard error, for a channel after the
    /// first when both are `Identified`.
    pub(super) log2_ratio: Option<(f64, f64)>,
    /// Whether the value is reported as a quantity: the row is accepted, the channel is
    /// `Identified` and its quantity is positive.
    pub(super) accepted: bool,
}

/// The value of each channel of `row` from its joint `fit`: an identified channel is
/// classified on its fit (`classify_identified`), or not quantifiable without one; a channel
/// without an identification has no value.
pub(super) fn channel_values(row: &Row, fit: &RowFit, settings: &Settings) -> Vec<ChannelValue> {
    let params = ClassifyParams::default();
    let fitted = |c: usize| fit.fit.as_ref().and_then(|f| f.channels.get(c));
    let status: Vec<Option<ChannelStatus>> = fit
        .ids
        .iter()
        .enumerate()
        .map(|(c, id)| {
            id.as_ref()?;
            Some(fitted(c).map_or(ChannelStatus::NotQuantifiable, |ch| {
                classify_identified(ch, &params)
            }))
        })
        .collect();
    let row_accepted = accepted(row, settings);
    let identified = |s: Option<ChannelStatus>| s == Some(ChannelStatus::Identified);
    status
        .iter()
        .enumerate()
        .map(|(c, &s)| {
            let ch = s.and_then(|_| fitted(c));
            let quantity = ch.map(|ch| ch.quantity);
            let log2_ratio = if c >= 1 && identified(s) && identified(status[0]) {
                fit.fit.as_ref().and_then(|f| log2_ratio_cov(f, c, 0))
            } else {
                None
            };
            ChannelValue {
                status: s,
                quantity,
                quantity_se: ch.map(|ch| ch.quantity_se),
                log2_ratio,
                accepted: row_accepted && identified(s) && quantity.is_some_and(|q| q > 0.0),
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "tests/labelled.rs"]
pub(super) mod tests;
