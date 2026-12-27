//! Labelled cross-link quantification: the channels of a cross-link made with the forms of one
//! isotope-labelled reagent are fitted together over their spanning envelopes.
//!
//! A deuterated form elutes slightly before the light one, so each run learns the retention-time
//! shift of every channel from the ions identified in that channel and in the first: the shift
//! of one ion is profiled with both channels in the model (`quant::label::profile_shift`)
//! around the apex difference of the ion's own features in the two channels on one elution
//! peak (`anchors`), and the run's shift is the median of those of its ions once there are
//! enough of them. A run with too few takes the median over all runs of the search when those
//! are enough (`pool_shifts`).
//!
//! Every match is put on the time of the first channel at the ion's own shift when the match lies
//! on the elution peak that shift was profiled at, else at the run's or the pooled shift
//! (`RunTime::shift`): its feature where its elution group is formed, and the match itself
//! where it identifies a channel of a row.
//!
//! Each row of an identified elution group (one ion in one run) is then fitted once over every
//! channel (`fit_rows`): the matches of the ion in the run whose features form the row's
//! elution group, and those without a feature that lie in the row's window, identify its
//! channels, and `quant::label::fit_channels` fits the channels, each identified by a feature
//! at the shift that feature was grouped at, any other at the ion's own shift where the row
//! stands for the elution peak that shift was profiled at, else at the run's or the pooled
//! shift, keeping the channels without an identification in the model without reporting them.
//! A deuterated channel with no shift learnt at any level has no ratio.

use std::collections::BTreeMap;

use output::statistics::thousands;
use quant::label::{
    classify_identified, fit_channels, learn_rt_shifts, log2_ratio_cov, profile_shift,
    ChannelStatus, ClassifyParams, FitParams, GroupFit, GroupProbe, DEFAULT_WIDTHS,
    MIN_SHIFT_PAIRS, SHIFT_SEARCH_PEAK_SDS,
};
use rayon::prelude::*;

use super::claims::same_peak;
use super::family::Family;
use super::groups::{gap_s, Group, Peak};
use super::library::Library;
use super::measure::{match_prior, Matched, Measured, PeakScale};
use super::voltages::{Series, Voltages};
use super::{accepted, Evidence, Row, Settings};
use crate::quant::run::RunMs1;

/// Where the retention-time shift of a channel was learnt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ShiftLevel {
    /// From the ion itself, profiled at the elution peak the match or the row lies on.
    Ion,
    /// The median over the links of the run.
    Run,
    /// The median over the links of every run of the search.
    Pooled,
    /// Nowhere: the shift is 0.
    None,
}

impl ShiftLevel {
    /// The level as the feature table and its metadata write it.
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::Ion => "ion",
            Self::Run => "run",
            Self::Pooled => "pooled",
            Self::None => "none",
        }
    }
}

/// The shifts of one ion identified in the first channel and in another one of a run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct IonShift {
    pub(super) ion: usize,
    /// Where its first channel elutes, in seconds.
    pub(super) t: f64,
    /// Per channel, the ion's own profiled shift in seconds; `None` for the first channel, a
    /// channel the ion is not identified in, and where the profile fails.
    pub(super) shift_s: Vec<Option<f64>>,
}

/// The retention-time shift of each channel of the labelled reagent family in one run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Shifts {
    /// Seconds from channel 1's apex to each channel's (0 for channel 1): the run's median, the
    /// pooled one or 0, as `level` says.
    pub(super) shift_s: Vec<f64>,
    /// Where each channel's shift was learnt: `Run`, `Pooled` or `None` (always `None` for
    /// channel 1).
    pub(super) level: Vec<ShiftLevel>,
    /// The links of the run with a shift of their own, per channel.
    pub(super) pairs: Vec<usize>,
    /// The links of every run of the search with a shift of their own, per channel; 0 until
    /// `pool_shifts`.
    pub(super) pooled: Vec<usize>,
    /// The links of the run, each with its own shifts, by ion.
    pub(super) ions: Vec<IonShift>,
}

impl Shifts {
    /// No shift in any of `n` channels, learnt from no link.
    pub(super) fn none(n: usize) -> Self {
        Self {
            shift_s: vec![0.0; n],
            level: vec![ShiftLevel::None; n],
            pairs: vec![0; n],
            pooled: vec![0; n],
            ions: Vec::new(),
        }
    }

    /// The links behind channel `c`'s shift: those of every run for a pooled shift, else the
    /// run's.
    pub(super) fn links(&self, c: usize) -> usize {
        let of = |v: &[usize]| v.get(c).copied().unwrap_or(0);
        match self.level.get(c) {
            Some(ShiftLevel::Pooled) => of(&self.pooled),
            _ => of(&self.pairs),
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

/// Shifts tried per elution-peak standard deviation: the likelihood of a channel's shift is a
/// smooth function of it, as wide as the peak, so a quarter of a standard deviation places its
/// maximum between grid neighbours for the parabolas of `profile_shift` to refine.
const SHIFT_STEPS_PER_PEAK_SD: f64 = 4.0;

/// The shifts a channel's apex is tried at, in seconds: `SHIFT_STEPS_PER_PEAK_SD` per
/// elution-peak standard deviation, out to `SHIFT_SEARCH_PEAK_SDS` peak standard deviations on
/// either side, whatever the scan step. Empty for a scale without a positive peak width.
fn shift_grid(scale: PeakScale) -> Vec<f64> {
    let sd = scale.sd_s;
    if !(sd > 0.0 && sd.is_finite()) {
        return Vec::new();
    }
    let step = sd / SHIFT_STEPS_PER_PEAK_SD;
    let half = (SHIFT_SEARCH_PEAK_SDS * SHIFT_STEPS_PER_PEAK_SD).ceil() as i64;
    (-half..=half).map(|k| k as f64 * step).collect()
}

/// Where match `i` of the library is placed in its run: at the apex of its feature (by match
/// in `features`) when its isotope pattern fits, else at its retention time.
fn place_of(lib: &Library, features: &[Measured], settings: &Settings, i: usize) -> f64 {
    features
        .get(i)
        .and_then(|(f, _)| f.as_ref())
        .filter(|f| settings.fits(f))
        .map_or(lib.matches[i].rt, |f| f.apex_rt)
}

/// What puts the matches of one run on the time of the first channel: the run's channel
/// shifts, with the ions' own, and the width of its elution peaks.
#[derive(Debug, Clone, Copy)]
pub(super) struct RunTime<'a> {
    pub(super) shifts: Option<&'a Shifts>,
    pub(super) scale: Option<PeakScale>,
}

impl<'a> RunTime<'a> {
    /// Run `r` of `matched`.
    pub(super) fn of(matched: &'a Matched, r: usize) -> Self {
        Self {
            shifts: matched.shifts.get(r).and_then(Option::as_ref),
            scale: matched.scales.get(r).copied().flatten(),
        }
    }

    /// The shift of a match of ion `ion` in channel `channel` placed at `place` (`place_of`),
    /// and where it was learnt. The ion's own profiled shift (`Ion`) when the run has one for
    /// the channel and the place less that shift lies on one elution peak (`one_peak_s`) with
    /// where the ion's first channel was placed when the shift was profiled (`IonShift::t`):
    /// the match is then on the peak the shift was profiled at. A match of another peak of the
    /// ion, such as another site isomer, lies further away and takes, as every other match, the
    /// run's shift and level, or 0 at level `None` without them. The first channel has shift 0.
    pub(super) fn shift(&self, ion: usize, channel: usize, place: f64) -> ChannelShift {
        self.own_or_run(ion, channel, |d| place - d)
    }

    /// The shift of channel `channel` of a row of ion `ion` whose apex on the first channel's
    /// time is `t_ref`, and where it was learnt: the ion's own profiled shift (`Ion`) when the
    /// run has one for the channel and `t_ref` lies on one elution peak (`one_peak_s`) with
    /// `IonShift::t`, as the row then stands for the peak the shift was profiled at; else the
    /// run's shift and level, or 0 at level `None` without them. The first channel has shift 0.
    pub(super) fn row_shift(&self, ion: usize, channel: usize, t_ref: f64) -> ChannelShift {
        self.own_or_run(ion, channel, |_| t_ref)
    }

    /// The ion's own shift of `channel` (`Ion`) when `on_first` of it, a time on the first
    /// channel's time, lies within one elution peak of `IonShift::t`; else `run_shift`.
    fn own_or_run(
        &self,
        ion: usize,
        channel: usize,
        on_first: impl Fn(f64) -> f64,
    ) -> ChannelShift {
        let Some(run) = self.shifts.filter(|_| channel > 0) else {
            return self.run_shift(channel);
        };
        let near = self.scale.and_then(one_peak_s);
        let own = run
            .ions
            .binary_search_by_key(&ion, |i| i.ion)
            .ok()
            .and_then(|k| run.ions.get(k))
            .and_then(|i| {
                let d = i.shift_s.get(channel).copied().flatten()?;
                let gap = near?;
                ((on_first(d) - i.t).abs() <= gap).then_some(d)
            });
        match own {
            Some(shift_s) => ChannelShift {
                shift_s,
                level: ShiftLevel::Ion,
            },
            None => self.run_shift(channel),
        }
    }

    /// The run's shift of channel `channel` and its level, or 0 at level `None` without them
    /// and for the first channel.
    pub(super) fn run_shift(&self, channel: usize) -> ChannelShift {
        match self.shifts.filter(|_| channel > 0) {
            Some(run) => ChannelShift {
                shift_s: run.shift_s.get(channel).copied().unwrap_or(0.0),
                level: run.level.get(channel).copied().unwrap_or(ShiftLevel::None),
            },
            None => ChannelShift::NONE,
        }
    }
}

/// An ion identified in the first channel and in another one of a run.
struct Anchor {
    ion: usize,
    /// Where the first channel elutes, in seconds.
    t: f64,
    /// The FAIMS voltage of the match it is placed at.
    voltage: Option<f32>,
    /// The other channels the ion is identified in, each with where its shift is looked for:
    /// the place of its match paired with the first channel's (as for `t`) less `t`, in seconds.
    channels: Vec<(usize, f64)>,
}

/// The distance, in seconds, within which two places of an ion in a run of elution width
/// `scale` lie on one elution peak: the grouping gap of one run (`groups::gap_s` without an
/// alignment error), as two features of a run that close are one elution group. `None` for a
/// scale without a positive peak width.
fn one_peak_s(scale: PeakScale) -> Option<f64> {
    Some(gap_s(scale.sd_s, 0.0)).filter(|gap| gap.is_finite() && *gap > 0.0)
}

/// The ions of the matches `ids` of one run of elution width `scale` identified in the first
/// channel and in at least one other. Each match is placed at the apex of its feature when its
/// isotope pattern fits, else at its retention time (`place_of`). The ion is placed at its best
/// match in the first channel, and each other channel at its match nearest that place among
/// those that no match of the first channel on another elution peak (`one_peak_s` from the
/// ion's place) lies nearer, with its shift looked for around the difference of the two places:
/// a match nearer such a match of the first channel is on another peak of the ion, such as
/// another site isomer, and its difference to the ion's place is not a shift. Only a match
/// within the half-window extracted around a match (`measure::match_prior`) of the ion's place
/// is taken: one further away is not on the peak extracted around the ion's place. A channel
/// with no such match gives no anchor.
fn anchors(
    lib: &Library,
    ids: &[usize],
    features: &[Measured],
    scale: PeakScale,
    settings: &Settings,
) -> Vec<Anchor> {
    let mut by_ion: BTreeMap<usize, BTreeMap<usize, Vec<usize>>> = BTreeMap::new();
    for &i in ids {
        let m = &lib.matches[i];
        by_ion
            .entry(m.ion)
            .or_default()
            .entry(m.channel)
            .or_default()
            .push(i);
    }
    let place = |i: usize| place_of(lib, features, settings, i);
    let score = |i: usize| lib.matches[i].score;
    let peak = one_peak_s(scale);
    let (_, window) = match_prior(settings, scale);
    by_ion
        .into_iter()
        .filter_map(|(ion, by_channel)| {
            let first = by_channel.get(&0)?;
            let best =
                first
                    .iter()
                    .copied()
                    .reduce(|kept, i| if score(i) > score(kept) { i } else { kept })?;
            let t = place(best);
            let paired = |i: usize| {
                let p = place(i);
                !first.iter().any(|&l| {
                    let at = place(l);
                    peak.is_some_and(|gap| (at - t).abs() > gap) && (at - p).abs() < (t - p).abs()
                })
            };
            let channels: Vec<(usize, f64)> = by_channel
                .iter()
                .filter(|(&c, _)| c != 0)
                .filter_map(|(&c, matches)| {
                    let nearest = matches
                        .iter()
                        .copied()
                        .filter(|&i| paired(i) && (place(i) - t).abs() <= window)
                        .reduce(|kept, i| {
                            let (d, d_kept) = ((place(i) - t).abs(), (place(kept) - t).abs());
                            if d < d_kept || (d == d_kept && score(i) > score(kept)) {
                                i
                            } else {
                                kept
                            }
                        })?;
                    Some((c, place(nearest) - t))
                })
                .collect();
            (!channels.is_empty()).then_some(Anchor {
                ion,
                t,
                voltage: lib.matches[best].voltage,
                channels,
            })
        })
        .collect()
}

/// The retention-time shift of each channel of the family in one run, from the matches `ids`
/// of the run and their `features` (by match): every ion identified in the first channel and in
/// another gives that channel one shift, profiled on the run's MS1 at the FAIMS voltage of the
/// ion's best match over `shift_grid` around the
/// difference of the two channels' places (`anchors`), and a channel with `MIN_SHIFT_PAIRS`
/// shifts or more takes their median at level `Run`; one with fewer keeps 0 at level `None`
/// until `pool_shifts`. A family without deuterium is not fitted: its channels co-elute.
pub(super) fn learn_shifts(
    ms1: &impl Series,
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
    let ions: Vec<IonShift> = anchors(lib, ids, features, scale, settings)
        .par_iter()
        .filter(|a| lib.ions[a.ion].channels.len() == n)
        .map(|a| {
            let probe = probe_of(lib, a.ion, a.t, scale, &zeros);
            let mut shift_s = vec![None; n];
            for &(c, centre) in &a.channels {
                let around: Vec<f64> = grid.iter().map(|d| centre + d).collect();
                if let Some(slot) = shift_s.get_mut(c) {
                    *slot = ms1
                        .at(a.voltage)
                        .and_then(|ms1| profile_shift(ms1, &probe, 0, c, &around, &params))
                        .filter(|s| s.is_finite());
                }
            }
            IonShift {
                ion: a.ion,
                t: a.t,
                shift_s,
            }
        })
        .collect();
    let estimates = estimates_of(&ions);
    let pairs: Vec<usize> = (0..n)
        .map(|c| estimates.iter().filter(|e| e.0 == c).count())
        .collect();
    let level = pairs
        .iter()
        .enumerate()
        .map(|(c, &p)| {
            if c > 0 && p >= MIN_SHIFT_PAIRS {
                ShiftLevel::Run
            } else {
                ShiftLevel::None
            }
        })
        .collect();
    Shifts {
        shift_s: learn_rt_shifts(&estimates, n, MIN_SHIFT_PAIRS),
        level,
        pairs,
        pooled: vec![0; n],
        ions,
    }
}

/// Every shift of `ions` as (channel, seconds).
fn estimates_of(ions: &[IonShift]) -> Vec<(usize, f64)> {
    ions.iter()
        .flat_map(|i| {
            i.shift_s
                .iter()
                .enumerate()
                .filter_map(|(c, s)| Some((c, (*s)?)))
        })
        .collect()
}

/// Gives each run of the search whose own links are too few for a channel's shift the median
/// over the links of every run (`Pooled`), once those reach `MIN_SHIFT_PAIRS`, and records the
/// number of those links in every run.
pub(super) fn pool_shifts(shifts: &mut [Option<Shifts>]) {
    let n = shifts
        .iter()
        .flatten()
        .map(|s| s.shift_s.len())
        .max()
        .unwrap_or(0);
    let estimates: Vec<(usize, f64)> = shifts
        .iter()
        .flatten()
        .flat_map(|s| estimates_of(&s.ions))
        .collect();
    let pooled = learn_rt_shifts(&estimates, n, MIN_SHIFT_PAIRS);
    let links: Vec<usize> = (0..n)
        .map(|c| estimates.iter().filter(|e| e.0 == c).count())
        .collect();
    for s in shifts.iter_mut().flatten() {
        for c in 0..s.shift_s.len() {
            let pool = links.get(c).copied().unwrap_or(0);
            if let Some(p) = s.pooled.get_mut(c) {
                *p = pool;
            }
            if c > 0 && pool >= MIN_SHIFT_PAIRS && s.level.get(c) == Some(&ShiftLevel::None) {
                s.shift_s[c] = pooled.get(c).copied().unwrap_or(0.0);
                s.level[c] = ShiftLevel::Pooled;
            }
        }
    }
}

/// What a run's `shifts` are, for its log line: each channel after the first, with the links
/// its shift was learnt from, the pooled shift and its links where the run's own fell short of
/// `MIN_SHIFT_PAIRS`, or that no shift was learnt.
pub(super) fn shifts_message(family: &Family, shifts: &Shifts) -> String {
    let channels: Vec<String> = family
        .labels
        .iter()
        .enumerate()
        .skip(1)
        .map(|(c, label)| {
            let shift = shifts.shift_s.get(c).copied().unwrap_or(0.0);
            let pairs = thousands(shifts.pairs.get(c).copied().unwrap_or(0));
            let pooled = thousands(shifts.pooled.get(c).copied().unwrap_or(0));
            match shifts.level.get(c).copied().unwrap_or(ShiftLevel::None) {
                ShiftLevel::Run | ShiftLevel::Ion => {
                    format!("{label} {shift:+.2} s from {pairs} links identified in both channels")
                }
                ShiftLevel::Pooled => format!(
                    "{label} {shift:+.2} s pooled over all runs from {pooled} links identified in \
                     both channels ({pairs} in this run, fewer than {MIN_SHIFT_PAIRS})"
                ),
                ShiftLevel::None => format!(
                    "{label} {shift:+.2} s ({pairs} links identified in both channels, {pooled} \
                     in all runs, fewer than {MIN_SHIFT_PAIRS}); its ratios are written only \
                     where the ion gives its own shift"
                ),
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

/// The retention-time shift a channel of a row is fitted at, and where it was learnt.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct ChannelShift {
    /// Seconds from channel 1's apex.
    pub(super) shift_s: f64,
    pub(super) level: ShiftLevel,
}

impl ChannelShift {
    /// No shift, learnt nowhere: that of the first channel, and of every channel without the
    /// run's shifts.
    pub(super) const NONE: Self = Self {
        shift_s: 0.0,
        level: ShiftLevel::None,
    };
}

/// The joint fit of the channels of one row and the matches that identify each channel.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct RowFit {
    /// `None` when no channel is identified or the fit fails.
    pub(super) fit: Option<GroupFit>,
    /// Per channel, the matches that identify it; `None` for a channel without one.
    pub(super) ids: Vec<Option<ChannelId>>,
    /// Per channel, the shift it is fitted at; `None` for channel 1, and for every channel of a
    /// row that was not fitted.
    pub(super) shifts: Vec<Option<ChannelShift>>,
}

impl RowFit {
    /// No fit and no identification in any of `n` channels.
    pub(super) fn none(n: usize) -> Self {
        Self {
            fit: None,
            ids: vec![None; n],
            shifts: vec![None; n],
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

/// A row of a run to fit, at the apex of its peak on the first channel's time (`t_ref`), with
/// the matches that identify each of its channels and, per channel, of those that are a peak
/// (`peaks_of`) the largest placed at the ion's own shift (`ShiftLevel::Ion`), else the largest,
/// as its index in `RowInputs::peaks`.
struct RowIds {
    row: usize,
    t_ref: f64,
    ids: Vec<Option<ChannelId>>,
    peaks: Vec<Option<usize>>,
}

impl RowIds {
    /// Whether time `t`, on the first channel's time, lies within the row's half-window of its
    /// apex (`Spot::window_s`).
    fn holds(&self, rows: &[Row], t: f64) -> bool {
        (t - self.t_ref).abs() <= rows[self.row].spot.window_s
    }
}

/// The apex of the peak a row stands for, on the time of the first channel (`peaks_of`): of
/// the peaks of its elution group with the row's ion and run, the largest of the first channel,
/// which needs no shift; else the largest placed at the ion's own shift (`Peak::shift` at
/// `ShiftLevel::Ion`); else the group's member, the largest of all.
fn t_ref(input: &RowInputs<'_>, row: &Row) -> Option<f64> {
    let group = input.groups.get(row.group)?;
    let of_row = |p: &&Peak| p.ion == row.spot.ion && p.run == row.spot.run;
    let largest = |keep: &dyn Fn(&Peak) -> bool| {
        group
            .peaks
            .iter()
            .filter_map(|&i| input.peaks.get(i))
            .filter(of_row)
            .filter(|p| keep(p))
            .reduce(|kept, p| if p.area > kept.area { p } else { kept })
    };
    let channel = |p: &Peak| input.lib.matches.get(p.matched).map(|m| m.channel);
    let at_own_shift = |p: &Peak| p.shift.level == ShiftLevel::Ion;
    let member = || {
        group
            .members
            .iter()
            .filter_map(|&i| input.peaks.get(i))
            .find(of_row)
    };
    largest(&|p| channel(p) == Some(0))
        .or_else(|| largest(&at_own_shift))
        .or_else(member)
        .map(|p| p.rt)
}

/// The row of `found` (by position) each match of run `r` that is a peak (`peaks_of`)
/// identifies, by match: the row of the peak's elution group with the peak's ion, when the
/// peak lies within the row's half-window of its apex (`RowIds::holds`), as a match without a
/// feature must (`identifications`); `None` where that row is not among `found` or the peak
/// lies farther, as a group can hold peaks of one ion and run that far apart. Where that row's
/// peak is another elution group's (`Row::lost_to`), the peak identifies the row of that group
/// with the ion only when it is also that row's peak (`on_peak_of`); any other peak of the
/// group identifies no row.
fn rows_of_peaks(
    input: &RowInputs<'_>,
    r: usize,
    found: &[RowIds],
) -> BTreeMap<usize, Option<usize>> {
    let slot: BTreeMap<(usize, usize), usize> = found
        .iter()
        .enumerate()
        .map(|(s, f)| {
            let row = &input.rows[f.row];
            ((row.group, row.spot.ion), s)
        })
        .collect();
    let lost: BTreeMap<(usize, usize), usize> = input
        .rows
        .iter()
        .filter(|row| row.spot.run == r && row.spot.evidence == Evidence::Identified)
        .filter_map(|row| Some(((row.group, row.spot.ion), row.lost_to?)))
        .collect();
    let mut of_match: BTreeMap<usize, Option<usize>> = BTreeMap::new();
    for (g, group) in input.groups.iter().enumerate() {
        for p in group.peaks.iter().filter_map(|&i| input.peaks.get(i)) {
            if p.run != r {
                continue;
            }
            let owner = lost.get(&(g, p.ion)).copied();
            let row = slot
                .get(&(owner.unwrap_or(g), p.ion))
                .copied()
                .filter(|&s| {
                    found[s].holds(input.rows, p.rt)
                        && (owner.is_none() || on_peak_of(input, p, &input.rows[found[s].row]))
                });
            of_match.entry(p.matched).or_insert(row);
        }
    }
    of_match
}

/// Whether the feature of peak `p` is the peak of `row`, as the claims on a peak decide it
/// (`claims::same_peak`): the two features overlap on the first channel's time, `p`'s less the
/// shift it was placed at (`Peak::shift`) and the row's less its channel's (`Row::shift_s`),
/// or, for two features of one channel, as measured.
fn on_peak_of(input: &RowInputs<'_>, p: &Peak, row: &Row) -> bool {
    let feature = input
        .matched
        .features
        .get(p.matched)
        .and_then(|(f, _)| f.as_ref());
    let channel = input.lib.matches.get(p.matched).map(|m| m.channel);
    match (feature, channel, row.feature.as_ref()) {
        (Some(f), Some(c), Some(own)) => {
            same_peak((f, c, p.shift.shift_s), (own, row.channel, row.shift_s))
        }
        _ => false,
    }
}

/// The identified rows of run `r` that keep their peak, each with the matches that identify
/// each of its `n` channels. A match that is a peak identifies the row `rows_of_peaks` gives
/// it, so it counts where its feature was grouped. A match without a feature whose isotope
/// pattern fits identifies its channel of the ion's row in the run whose apex is nearest its
/// retention time less its shift (`RunTime::shift`), the time `peaks_of` puts a feature's apex
/// on, when it lies within that row's half-window (`RowIds::holds`). A row whose peak is
/// another elution group's (`Row::lost_to`) is not among them, so it takes no match from that
/// group. The peaks kept per channel (`RowIds::peaks`) set the shift it is fitted at
/// (`row_shifts`).
fn identifications(input: &RowInputs<'_>, r: usize, settings: &Settings, n: usize) -> Vec<RowIds> {
    let time = RunTime::of(input.matched, r);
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
                peaks: vec![None; n],
            });
        }
    }
    let of_peak = rows_of_peaks(input, r, &out);
    let rank = |k: usize| {
        let p = &input.peaks[k];
        (p.shift.level == ShiftLevel::Ion, p.area)
    };
    let peak_of: BTreeMap<usize, usize> = input
        .peaks
        .iter()
        .enumerate()
        .filter(|(_, p)| p.run == r)
        .map(|(k, p)| (p.matched, k))
        .collect();
    for (j, m) in input.lib.matches.iter().enumerate() {
        if m.run != r || m.channel >= n {
            continue;
        }
        let nearest = match of_peak.get(&j) {
            Some(&slot) => slot,
            None => {
                let place = place_of(input.lib, &input.matched.features, settings, j);
                let t = place - time.shift(m.ion, m.channel, place).shift_s;
                by_ion
                    .get(&m.ion)
                    .and_then(|candidates| {
                        candidates.iter().copied().min_by(|&a, &b| {
                            (out[a].t_ref - t)
                                .abs()
                                .total_cmp(&(out[b].t_ref - t).abs())
                        })
                    })
                    .filter(|&s| out[s].holds(input.rows, t))
            }
        };
        let Some(nearest) = nearest else {
            continue;
        };
        let found = &mut out[nearest];
        if let Some(&k) = peak_of.get(&j) {
            let kept = &mut found.peaks[m.channel];
            if !kept.is_some_and(|q| rank(q) >= rank(k)) {
                *kept = Some(k);
            }
        }
        let slot = &mut found.ids[m.channel];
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

/// The shift of each of the `n` channels of a row of a run, for every channel after the first:
/// for a channel identified by a peak, the shift that peak was put on the first channel's time
/// at (`RowIds::peaks`, `Peak::shift`), so the channel is grouped, identified and fitted at one
/// shift; for any other, `RunTime::row_shift` at the row's apex: the ion's own shift (`Ion`)
/// where the row stands for the elution peak that shift was profiled at, whichever match is
/// the best of the channel, else the run's shift and level, or 0 at level `None` without them.
fn row_shifts(
    input: &RowInputs<'_>,
    found: &RowIds,
    time: RunTime<'_>,
    n: usize,
) -> Vec<Option<ChannelShift>> {
    let ion = input.rows[found.row].spot.ion;
    let peak = |c: usize| {
        let k = found.peaks.get(c).copied().flatten()?;
        input.peaks.get(k).map(|p| p.shift)
    };
    (0..n)
        .map(|c| (c > 0).then(|| peak(c).unwrap_or_else(|| time.row_shift(ion, c, found.t_ref))))
        .collect()
}

/// The joint fit of every identified row of run `r` over the channels of the family, on the
/// run's MS1 `ms1` at the FAIMS voltage of the row's spot, by row index: each at its peak's
/// apex (`t_ref`), with the shifts of
/// `row_shifts`, its identified channels fitted freely and the others held in the model. The
/// matches identify the channels of a row after their own shifts (`identifications`). Empty
/// without a family or a peak scale of the run.
pub(super) fn fit_rows_in_run(
    ms1: &impl Series,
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
    let time = RunTime::of(input.matched, r);
    let params = FitParams {
        tol_ppm: family.tol_ppm,
        widths: DEFAULT_WIDTHS,
    };
    identifications(input, r, settings, n)
        .into_par_iter()
        .map(|found| {
            let spot = &input.rows[found.row].spot;
            let ion = spot.ion;
            let identified: Vec<bool> = found.ids.iter().map(Option::is_some).collect();
            let row_shifts = row_shifts(input, &found, time, n);
            let probe_shifts: Vec<f64> = row_shifts
                .iter()
                .map(|s| s.map_or(0.0, |s| s.shift_s))
                .collect();
            let fit = (input.lib.ions[ion].channels.len() == n)
                .then(|| probe_of(input.lib, ion, found.t_ref, scale, &probe_shifts))
                .and_then(|probe| {
                    fit_channels(ms1.at(spot.voltage)?, &probe, &identified, &params)
                });
            (
                found.row,
                RowFit {
                    shifts: if fit.is_some() {
                        row_shifts
                    } else {
                        vec![None; n]
                    },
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
        let ms1 = Voltages::load(run).map_err(|e| format!("--xl --lfq: {e}"))?;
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
    /// first when both are `Identified`, unless the channel is deuterated and no shift was
    /// learnt for it (`ratio_withheld`).
    pub(super) log2_ratio: Option<(f64, f64)>,
    /// Whether the channel would have a ratio but is fitted at a shift of 0 that was learnt
    /// nowhere (`ShiftLevel::None`) in a family with deuterium, whose channels do not co-elute.
    pub(super) ratio_withheld: bool,
    /// Whether the value is reported as a quantity: the row is accepted, the channel is
    /// `Identified` and its quantity is positive.
    pub(super) accepted: bool,
}

/// The value of each channel of `row` from its joint `fit`: an identified channel is
/// classified on its fit (`classify_identified`), or not quantifiable without one; a channel
/// without an identification has no value. In a family with deuterium, a channel fitted at a
/// shift learnt nowhere has no ratio, since its apex was taken to be channel 1's.
pub(super) fn channel_values(row: &Row, fit: &RowFit, settings: &Settings) -> Vec<ChannelValue> {
    let params = ClassifyParams::default();
    let deuterated = settings.family.as_ref().is_some_and(Family::has_deuterium);
    let unshifted = |c: usize| {
        deuterated
            && fit
                .shifts
                .get(c)
                .copied()
                .flatten()
                .is_some_and(|s| s.level == ShiftLevel::None)
    };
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
            let ratio = if c >= 1 && identified(s) && identified(status[0]) {
                fit.fit.as_ref().and_then(|f| log2_ratio_cov(f, c, 0))
            } else {
                None
            };
            let ratio_withheld = ratio.is_some() && unshifted(c);
            ChannelValue {
                status: s,
                quantity,
                quantity_se: ch.map(|ch| ch.quantity_se),
                log2_ratio: ratio.filter(|_| !ratio_withheld),
                ratio_withheld,
                accepted: row_accepted && identified(s) && quantity.is_some_and(|q| q > 0.0),
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "tests/labelled.rs"]
pub(super) mod tests;
