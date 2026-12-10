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

/// A row stands for the elution peak of its first channel: where its group's largest peak is
/// a heavy feature put on the first channel's time at the run's shift, the row's apex is still
/// that of its light feature, so the heavy channel is fitted at the ion's own shift from where
/// the light channel elutes. The heavy feature at 38 s lies more than a peak (`one_peak_s` of
/// an elution sd of 3 s, 7.06 s) from the own shift's peak at 60 s - 14 s, so the run's shift
/// of -20 s puts it at 58 s, in the light feature's elution group.
#[test]
fn a_rows_apex_is_its_first_channels_peak() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let lib = library(1, &f, -20.0);
    let light = light_apex(0);
    let scale = PeakScale { sd_s: 3.0, ..SCALE };
    let feature = |m: &Match| {
        if m.channel == 0 {
            feature_at(light)
        } else {
            quant::lfq::FeatureQuant {
                area: 2e6,
                ..feature_at(light - 22.0)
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
            shift_s: vec![0.0, -20.0],
            level: vec![ShiftLevel::None, ShiftLevel::Run],
            ions: vec![IonShift {
                ion: 0,
                t: light,
                shift_s: vec![None, Some(-14.0)],
            }],
            ..Shifts::none(2)
        })],
    };
    let peaks = peaks_of(&lib, &matched, &settings);
    let groups = cluster(&peaks, &lib, gap_s(scale.sd_s, 0.0));
    assert_eq!(groups.len(), 1, "{peaks:?}");
    let rows = identified_rows(&lib, &matched, &peaks, &groups);
    let input = RowInputs {
        lib: &lib,
        matched: &matched,
        peaks: &peaks,
        groups: &groups,
        rows: &rows,
    };
    let member = &peaks[groups[0].members[0]];
    assert_eq!(
        lib.matches[member.matched].channel, 1,
        "the heavy peak is larger"
    );
    assert!((member.rt - (light - 2.0)).abs() < 1e-9, "{member:?}");
    let found = identifications(&input, 0, &settings, 2);
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].t_ref, light);
    let time = RunTime::of(&matched, 0);
    let shift = time.row_shift(0, 1, found[0].t_ref);
    assert_eq!(shift.level, ShiftLevel::Ion);
    assert_eq!(found[0].t_ref + shift.shift_s, light - 14.0);
}

#[path = "labelled_claims.rs"]
mod peak_claims;
