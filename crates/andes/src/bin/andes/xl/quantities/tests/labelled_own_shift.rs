//! Tests of the ion's own channel RT shift through the steps of `quantities::run` on one run
//! that is not aligned: the peaks of the matches, their elution groups, the identified rows and
//! the joint fit of each row, where a link's own shift groups, identifies and fits its channels
//! on the elution peak it was profiled at and nowhere else.

use super::super::super::groups::cluster;
use super::super::super::measure::match_prior;
use super::super::super::{claims, identified_rows, score_rows, Spot};
use super::*;

/// The heavy channel's own shift in the sparse runs below: further from the light channel than
/// a peak width (`groups::gap_s` of `PEAK_SD_S`, 9.4 s), so its two features are two elution
/// groups unless the heavy one is put on the light channel's time at that shift.
const OWN_SHIFT_S: f64 = -14.0;

/// The run of the matches of `lib`, all in run 0, as measured on `ms1`: each match with a
/// feature at `apex(match)` whose pattern fits and a spot at its retention time, and the run's
/// shifts learnt from those features and pooled over the run alone.
fn measured_run(
    lib: &Library,
    ms1: &Ms1RunIndex,
    apex: impl Fn(&Match) -> f64,
    settings: &Settings,
) -> Matched {
    let n = lib.matches.len();
    let features: Vec<Measured> = lib
        .matches
        .iter()
        .map(|m| (Some(feature_at(apex(m))), None))
        .collect();
    let ids: Vec<usize> = (0..n).collect();
    let mut shifts = vec![Some(learn_shifts(
        ms1, lib, &ids, &features, SCALE, settings,
    ))];
    pool_shifts(&mut shifts);
    Matched {
        spots: lib
            .matches
            .iter()
            .map(|m| Spot {
                ion: m.ion,
                run: m.run,
                evidence: Evidence::Identified,
                rt: m.rt,
                sd_s: PEAK_SD_S,
                window_s: ROW_WINDOW_S,
                voltage: None,
            })
            .collect(),
        features,
        apex_to_limit: vec![None; n],
        apex_to_threshold: vec![None; n],
        linear: Vec::new(),
        scales: vec![Some(SCALE)],
        shifts,
    }
}

/// What `quantities::run` makes of one run that is not aligned: its peaks, their elution
/// groups at the gap of its peak width (`Matched::scales`), the identified rows after scoring
/// and claims, and the joint fit of each fitted row (by row index) with the values of its
/// channels.
struct Quantified {
    peaks: Vec<Peak>,
    groups: Vec<Group>,
    rows: Vec<Row>,
    fits: Vec<(RowFit, Vec<ChannelValue>)>,
}

fn quantify(
    lib: &Library,
    ms1: &Ms1RunIndex,
    matched: &Matched,
    settings: &Settings,
) -> Quantified {
    let peaks = peaks_of(lib, matched, settings);
    let sd_s = matched
        .scales
        .first()
        .copied()
        .flatten()
        .map_or(PEAK_SD_S, |s| s.sd_s);
    let groups = cluster(&peaks, lib, gap_s(sd_s, 0.0));
    let mut rows = identified_rows(lib, matched, &peaks, &groups);
    score_rows(&mut rows, settings);
    claims::resolve(&mut rows, settings);
    let input = RowInputs {
        lib,
        matched,
        peaks: &peaks,
        groups: &groups,
        rows: &rows,
    };
    let mut fitted = fit_rows_in_run(ms1, 0, &input, settings);
    fitted.sort_by_key(|(k, _)| *k);
    let fits = fitted
        .into_iter()
        .map(|(k, fit)| {
            let values = channel_values(&rows[k], &fit, settings);
            (fit, values)
        })
        .collect();
    Quantified {
        peaks,
        groups,
        rows,
        fits,
    }
}

/// One link identified in both channels of the only run, the heavy channel `OWN_SHIFT_S` from
/// the light one at H:L 1:2: too few links for a run or pooled shift, with the features at the
/// two channels' apexes.
fn sparse_run(f: &Family) -> (Library, Ms1RunIndex, Matched) {
    let settings = settings(Some(f.clone()));
    let (lib, ms1) = labelled_run(1, f, 0.5, OWN_SHIFT_S);
    let apex = |m: &Match| light_apex(m.ion) + if m.channel == 0 { 0.0 } else { OWN_SHIFT_S };
    let matched = measured_run(&lib, &ms1, apex, &settings);
    (lib, ms1, matched)
}

/// The run's shifts of `matched`.
fn run_shifts(matched: &Matched) -> &Shifts {
    let Some(Some(s)) = matched.shifts.first() else {
        panic!("no shifts");
    };
    s
}

/// A link identified in both channels of a run with too few links for a run or pooled shift is
/// grouped, identified and fitted at its own profiled shift: its heavy feature is put on the
/// light channel's time at that shift, so the two features are one elution group and one row
/// that both matches identify, with a ratio.
#[test]
fn a_sparse_run_groups_and_fits_a_link_at_its_own_shift() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (lib, ms1, matched) = sparse_run(&f);
    let s = run_shifts(&matched);
    assert_eq!(s.level, vec![ShiftLevel::None, ShiftLevel::None], "{s:?}");
    assert_eq!(s.shift_s, vec![0.0, 0.0]);
    let Some(own) = s.ions.first().and_then(|i| i.shift_s[1]) else {
        panic!("no own shift: {s:?}");
    };
    assert!((own - OWN_SHIFT_S).abs() < 0.3, "own shift {own:+.3} s");
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(q.peaks.len(), 2);
    for p in &q.peaks {
        assert!((p.rt - light_apex(0)).abs() < 0.3, "peak {p:?}");
    }
    assert_eq!(q.groups.len(), 1, "one elution group: {:?}", q.groups);
    assert_eq!(q.fits.len(), 1, "one row");
    let (fit, values) = &q.fits[0];
    let of = |c: usize| {
        lib.matches
            .iter()
            .position(|m| m.channel == c)
            .map(|best| ChannelId { best, n_csms: 1 })
    };
    assert_eq!(fit.ids, vec![of(0), of(1)], "both matches identify the row");
    assert_eq!(
        fit.shifts,
        vec![
            None,
            Some(ChannelShift {
                shift_s: own,
                level: ShiftLevel::Ion
            })
        ]
    );
    let Some((r, _)) = values[1].log2_ratio else {
        panic!("no ratio: {values:?}");
    };
    assert!((r + 1.0).abs() < 0.1, "log2 {r:+.4}");
}

/// How far from the heavy apex, away from the light one, the best heavy match of
/// `a_row_on_the_profiled_peak_is_fitted_at_its_own_shift_whatever_its_best_match` was
/// acquired: further than a peak width (`groups::gap_s` of `PEAK_SD_S`, 9.4 s), within the
/// extraction half-window.
const TAIL_S: f64 = 11.0;

/// A row on the elution peak an ion's own shift was profiled at is fitted at that shift, even
/// when the best match of a channel was acquired on the tail of the peak without a feature of
/// its own and so identifies the channel at the run's shift.
#[test]
fn a_row_on_the_profiled_peak_is_fitted_at_its_own_shift_whatever_its_best_match() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (mut lib, ms1, _) = sparse_run(&f);
    let Some(heavy) = lib.matches.iter().find(|m| m.channel == 1).cloned() else {
        panic!("no heavy match");
    };
    let tail = lib.matches.len();
    lib.matches.push(Match {
        rt: light_apex(0) + OWN_SHIFT_S - TAIL_S,
        score: 2.0,
        scan: 99,
        ..heavy
    });
    let apex = |m: &Match| light_apex(m.ion) + if m.channel == 0 { 0.0 } else { OWN_SHIFT_S };
    let mut matched = measured_run(&lib, &ms1, apex, &settings);
    matched.features[tail] = (None, None);
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let mut shifts = vec![Some(learn_shifts(
        &ms1,
        &lib,
        &ids,
        &matched.features,
        SCALE,
        &settings,
    ))];
    pool_shifts(&mut shifts);
    matched.shifts = shifts;
    let (_, window) = match_prior(&settings, SCALE);
    for spot in &mut matched.spots {
        spot.window_s = window;
    }
    let Some(own) = run_shifts(&matched).ions.first().and_then(|i| i.shift_s[1]) else {
        panic!("no own shift: {:?}", matched.shifts);
    };
    assert!((own - OWN_SHIFT_S).abs() < 0.3, "own shift {own:+.3} s");
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(q.groups.len(), 1, "{:?}", q.groups);
    assert_eq!(q.fits.len(), 1);
    let (fit, values) = &q.fits[0];
    assert_eq!(
        fit.ids[1],
        Some(ChannelId {
            best: tail,
            n_csms: 2
        }),
        "the tail match is the heavy channel's best"
    );
    assert_eq!(
        fit.shifts[1],
        Some(ChannelShift {
            shift_s: own,
            level: ShiftLevel::Ion
        })
    );
    let Some((r, _)) = values[1].log2_ratio else {
        panic!("no ratio: {values:?}");
    };
    assert!((r + 1.0).abs() < 0.1, "log2 {r:+.4}");
}

/// Where a link's own shift was not profiled, its matches take the run's or the pooled shift
/// in grouping, identification and the fit alike.
#[test]
fn a_link_whose_own_shift_failed_takes_the_pooled_shift() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (lib, ms1, mut matched) = sparse_run(&f);
    let Some(Some(s)) = matched.shifts.first_mut() else {
        panic!("no shifts");
    };
    let Some(own) = s.ions[0].shift_s[1].take() else {
        panic!("no own shift: {s:?}");
    };
    s.shift_s[1] = own;
    s.level[1] = ShiftLevel::Pooled;
    let pooled = ChannelShift {
        shift_s: own,
        level: ShiftLevel::Pooled,
    };
    let time = RunTime::of(&matched, 0);
    assert_eq!(time.shift(0, 1, light_apex(0) + OWN_SHIFT_S), pooled);
    assert_eq!(
        time.shift(0, 0, light_apex(0)),
        ChannelShift {
            shift_s: 0.0,
            level: ShiftLevel::None
        },
        "the first channel has no shift"
    );
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(q.groups.len(), 1, "{:?}", q.groups);
    assert_eq!(q.fits.len(), 1);
    let (fit, values) = &q.fits[0];
    assert!(fit.ids.iter().all(Option::is_some), "{:?}", fit.ids);
    assert_eq!(fit.shifts, vec![None, Some(pooled)]);
    assert!(values[1].log2_ratio.is_some(), "{values:?}");
}

/// The heavy channel's shift in the site-isomer run below.
const ISOMER_SHIFT_S: f64 = -3.0;

/// One ion eluting as two site isomers `SPACING_S` apart (sites 0 at `light_apex(0)`, sites 1
/// at `light_apex(1)`), each identified in both channels of the only run at H:L 1:2, the heavy
/// channel `ISOMER_SHIFT_S` from the light one; the best light match is the first isomer's and
/// the best heavy match the second's.
fn isomer_run(f: &Family) -> (Library, Ms1RunIndex, Matched) {
    let settings = settings(Some(f.clone()));
    let one = ion(0, 3500.0, 4, f);
    let mut lib = library_of(vec![one.clone(), one], ISOMER_SHIFT_S);
    let ms1 = run(&lib, 0.5, ISOMER_SHIFT_S);
    lib.ions.truncate(1);
    for m in &mut lib.matches {
        if (m.ion, m.channel) == (0, 0) || (m.ion, m.channel) == (1, 1) {
            m.score = 2.0;
        }
        m.sites = m.ion;
        m.ion = 0;
    }
    let matched = measured_run(&lib, &ms1, isomer_apex, &settings);
    (lib, ms1, matched)
}

/// The apex of the feature of a match of `isomer_run`: its isomer's light apex, shifted by
/// `ISOMER_SHIFT_S` in the heavy channel.
fn isomer_apex(m: &Match) -> f64 {
    light_apex(m.sites) + if m.channel == 0 { 0.0 } else { ISOMER_SHIFT_S }
}

/// The best light match of one site isomer and the best heavy match of another are not one
/// link: each channel is anchored at its match nearest the light one, and a channel whose
/// nearest match lies nearer another light peak gives no anchor.
#[test]
fn a_shift_is_anchored_on_one_elution_peak_of_the_ion() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (mut lib, _, matched) = isomer_run(&f);
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let found = anchors(&lib, &ids, &matched.features, SCALE, &settings);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].t, light_apex(0));
    assert_eq!(found[0].channels, vec![(1, ISOMER_SHIFT_S)]);
    lib.matches.retain(|m| (m.sites, m.channel) != (0, 1));
    let features: Vec<Measured> = lib
        .matches
        .iter()
        .map(|m| (Some(feature_at(isomer_apex(m))), None))
        .collect();
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    assert!(
        anchors(&lib, &ids, &features, SCALE, &settings).is_empty(),
        "the only heavy match is the other isomer's"
    );
}

/// An ion's own shift, profiled on one site isomer, neither merges the other isomer's elution
/// group into the first nor moves its heavy match: that match takes the run's shift (none
/// here), so the second isomer stays a group of its own, its heavy channel identified in its
/// own row at level `None`.
#[test]
fn an_own_shift_keeps_site_isomers_apart() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (lib, ms1, matched) = isomer_run(&f);
    let s = run_shifts(&matched);
    assert_eq!(s.level[1], ShiftLevel::None);
    let Some(own) = s.ions.first().and_then(|i| i.shift_s[1]) else {
        panic!("no own shift: {s:?}");
    };
    assert!(
        (own - ISOMER_SHIFT_S).abs() < 0.3,
        "profiled on the first isomer: {own:+.3} s"
    );
    let q = quantify(&lib, &ms1, &matched, &settings);
    for p in &q.peaks {
        let m = &lib.matches[p.matched];
        let expected = if (m.sites, m.channel) == (1, 1) {
            isomer_apex(m)
        } else {
            light_apex(m.sites)
        };
        assert!(
            (p.rt - expected).abs() < 0.3,
            "isomer {} channel {}: {p:?}",
            m.sites,
            m.channel
        );
    }
    assert_eq!(q.groups.len(), 2, "{:?}", q.groups);
    for (g, group) in q.groups.iter().enumerate() {
        let sites: Vec<usize> = group
            .peaks
            .iter()
            .map(|&i| lib.matches[q.peaks[i].matched].sites)
            .collect();
        assert_eq!(sites, vec![g, g], "group {g}: both channels of one isomer");
    }
    assert_eq!(q.fits.len(), 2, "one row per isomer");
    let level = |k: usize| q.fits[k].0.shifts[1].map(|s| s.level);
    assert_eq!(level(0), Some(ShiftLevel::Ion));
    assert_eq!(level(1), Some(ShiftLevel::None));
    for (k, (fit, _)) in q.fits.iter().enumerate() {
        let sites: Vec<Option<usize>> = fit
            .ids
            .iter()
            .map(|id| id.map(|id| lib.matches[id.best].sites))
            .collect();
        assert_eq!(sites, vec![Some(k), Some(k)], "row {k}: {:?}", fit.ids);
    }
    let Some((r, _)) = q.fits[0].1[1].log2_ratio else {
        panic!("no ratio: {:?}", q.fits[0].1);
    };
    assert!((r + 1.0).abs() < 0.1, "log2 {r:+.4}");
    assert_eq!(q.fits[1].1[1].log2_ratio, None, "{:?}", q.fits[1].1);
}

/// The ion's own shift of `heavy_beside_its_own_shift`, profiled at the light apex.
const BESIDE_OWN_SHIFT_S: f64 = -14.0;
/// The run's shift of `heavy_beside_its_own_shift`.
const BESIDE_RUN_SHIFT_S: f64 = -20.0;
/// How far before the light apex the heavy feature of `heavy_beside_its_own_shift` lies.
const BESIDE_HEAVY_S: f64 = -22.0;

/// One run of `heavy_beside_its_own_shift`: the library, its measured matches, their peaks,
/// elution groups and identified rows.
struct Beside {
    lib: Library,
    matched: Matched,
    peaks: Vec<Peak>,
    groups: Vec<Group>,
    rows: Vec<Row>,
}

impl Beside {
    fn input(&self) -> RowInputs<'_> {
        RowInputs {
            lib: &self.lib,
            matched: &self.matched,
            peaks: &self.peaks,
            groups: &self.groups,
            rows: &self.rows,
        }
    }

    /// The index of the heavy channel's peak.
    fn heavy_peak(&self) -> usize {
        let Some(k) = self
            .peaks
            .iter()
            .position(|p| self.lib.matches[p.matched].channel == 1)
        else {
            panic!("no heavy peak: {:?}", self.peaks);
        };
        k
    }
}

/// One link with its light feature at `light_apex(0)` (60 s) and a larger heavy feature
/// `BESIDE_HEAVY_S` from it (38 s), in a run of elution sd 3 s (`one_peak_s` 7.06 s) whose
/// heavy channel has the run's shift `BESIDE_RUN_SHIFT_S` and the ion's own shift
/// `BESIDE_OWN_SHIFT_S` profiled at the light apex. The heavy feature, 38 s + 14 s = 52 s, lies
/// more than a peak from the own shift's peak at 60 s, so the run's shift puts it at 58 s, in
/// the light feature's elution group, as its member.
fn heavy_beside_its_own_shift(f: &Family) -> Beside {
    let settings = settings(Some(f.clone()));
    let lib = library(1, f, BESIDE_RUN_SHIFT_S);
    let light = light_apex(0);
    let scale = PeakScale { sd_s: 3.0, ..SCALE };
    let feature = |m: &Match| {
        if m.channel == 0 {
            feature_at(light)
        } else {
            quant::lfq::FeatureQuant {
                area: 2e6,
                ..feature_at(light + BESIDE_HEAVY_S)
            }
        }
    };
    let n = lib.matches.len();
    let matched = Matched {
        spots: lib
            .matches
            .iter()
            .map(|m| Spot {
                ion: m.ion,
                run: m.run,
                evidence: Evidence::Identified,
                rt: m.rt,
                sd_s: scale.sd_s,
                window_s: ROW_WINDOW_S,
                voltage: None,
            })
            .collect(),
        features: lib
            .matches
            .iter()
            .map(|m| (Some(feature(m)), None))
            .collect(),
        apex_to_limit: vec![None; n],
        apex_to_threshold: vec![None; n],
        linear: Vec::new(),
        scales: vec![Some(scale)],
        shifts: vec![Some(Shifts {
            shift_s: vec![0.0, BESIDE_RUN_SHIFT_S],
            level: vec![ShiftLevel::None, ShiftLevel::Run],
            ions: vec![IonShift {
                ion: 0,
                t: light,
                shift_s: vec![None, Some(BESIDE_OWN_SHIFT_S)],
            }],
            ..Shifts::none(2)
        })],
    };
    let peaks = peaks_of(&lib, &matched, &settings);
    let groups = cluster(&peaks, &lib, gap_s(scale.sd_s, 0.0));
    let rows = identified_rows(&lib, &matched, &peaks, &groups);
    Beside {
        lib,
        matched,
        peaks,
        groups,
        rows,
    }
}

/// A row stands for the elution peak of its first channel: where its group's largest peak is
/// a heavy feature put on the first channel's time at the run's shift, the row's apex is still
/// that of its light feature (`heavy_beside_its_own_shift`).
#[test]
fn a_rows_apex_is_its_first_channels_peak() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let run = heavy_beside_its_own_shift(&f);
    let light = light_apex(0);
    assert_eq!(run.groups.len(), 1, "{:?}", run.peaks);
    let member = &run.peaks[run.groups[0].members[0]];
    assert_eq!(
        run.lib.matches[member.matched].channel, 1,
        "the heavy peak is larger"
    );
    assert!(
        (member.rt - (light + BESIDE_HEAVY_S - BESIDE_RUN_SHIFT_S)).abs() < 1e-9,
        "{member:?}"
    );
    let found = identifications(&run.input(), 0, &settings, 2);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].t_ref, light);
}

/// A heavy channel identified by a peak is fitted at the shift that peak was grouped at, so a
/// match gets one shift in grouping, identification and the fit: in
/// `heavy_beside_its_own_shift` the heavy feature was put in the light feature's group at the
/// run's shift, and the row is fitted at that shift, although the row's apex lies on the peak
/// the ion's own shift was profiled at (`RunTime::row_shift` gives `Ion`). The heavy probe then
/// lies as far from the measured heavy apex as the heavy peak from the row's apex on the first
/// channel's time (2 s), where the ion's own shift would put it 8 s off.
#[test]
fn a_heavy_channel_is_fitted_at_the_shift_its_peak_was_grouped_at() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let run = heavy_beside_its_own_shift(&f);
    let light = light_apex(0);
    let heavy_apex = light + BESIDE_HEAVY_S;
    let k = run.heavy_peak();
    let grouped = ChannelShift {
        shift_s: BESIDE_RUN_SHIFT_S,
        level: ShiftLevel::Run,
    };
    assert_eq!(run.peaks[k].shift, grouped);
    let input = run.input();
    let found = identifications(&input, 0, &settings, 2);
    assert_eq!(found.len(), 1);
    assert!(
        found[0].ids.iter().all(Option::is_some),
        "{:?}",
        found[0].ids
    );
    assert_eq!(
        found[0].peaks[1],
        Some(k),
        "the heavy peak identifies the row"
    );
    let time = RunTime::of(&run.matched, 0);
    let own = time.row_shift(0, 1, found[0].t_ref);
    assert_eq!(own.level, ShiftLevel::Ion);
    assert_eq!(
        row_shifts(&input, &found[0], time, 2),
        vec![None, Some(grouped)]
    );
    let probe = found[0].t_ref + grouped.shift_s;
    let off = (probe - heavy_apex).abs();
    assert!(
        (off - (found[0].t_ref - run.peaks[k].rt).abs()).abs() < 1e-9,
        "probe {probe} s, heavy apex {heavy_apex} s"
    );
    assert!(
        off < (found[0].t_ref + own.shift_s - heavy_apex).abs(),
        "probe {probe} s"
    );
}

/// Of two peaks of the heavy channel in a row's elution group, the one placed at the ion's own
/// shift identifies the channel over a larger one placed at the run's shift, so the channel is
/// fitted at the ion's own shift: `heavy_beside_its_own_shift` gets a second heavy match at the
/// light apex plus the ion's own shift, whose peak, of half the first peak's area, is put in the
/// group at that shift.
#[test]
fn a_heavy_peak_at_the_ions_own_shift_identifies_the_channel_over_a_larger_one() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let mut run = heavy_beside_its_own_shift(&f);
    let light = light_apex(0);
    let k = run.heavy_peak();
    let own = ChannelShift {
        shift_s: BESIDE_OWN_SHIFT_S,
        level: ShiftLevel::Ion,
    };
    let i = run.peaks[k].matched;
    let j = run.lib.matches.len();
    let heavy = Match {
        rt: light + BESIDE_OWN_SHIFT_S,
        ..run.lib.matches[i].clone()
    };
    run.lib.matches.push(heavy);
    let spot = run.matched.spots[i].clone();
    run.matched.spots.push(spot);
    let feature = run.matched.features[i].clone();
    run.matched.features.push(feature);
    run.matched.apex_to_limit.push(None);
    run.matched.apex_to_threshold.push(None);
    let at_own = run.peaks.len();
    let smaller = Peak {
        matched: j,
        rt: light,
        shift: own,
        area: run.peaks[k].area / 2.0,
        ..run.peaks[k].clone()
    };
    run.peaks.push(smaller);
    run.groups[0].peaks.push(at_own);
    let input = run.input();
    let found = identifications(&input, 0, &settings, 2);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].peaks[1], Some(at_own), "{:?}", run.peaks);
    assert_eq!(
        row_shifts(&input, &found[0], RunTime::of(&run.matched, 0), 2),
        vec![None, Some(own)]
    );
}

#[path = "labelled_claims.rs"]
mod peak_claims;
