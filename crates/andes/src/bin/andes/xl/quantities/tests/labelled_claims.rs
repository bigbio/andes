//! Tests of which elution group keeps a peak (`claims::resolve`) with a labelled reagent family,
//! through the steps of `quantities::run` on one run that is not aligned: the feature of a row
//! is that of one channel, and two rows are one peak where their features are on the time of
//! the first channel.

use super::*;

/// The standard deviation of the elution peaks of the run below, in seconds: two elution
/// groups are more than `groups::gap_s` of it, 7.06 s, apart.
const ELUTION_SD_S: f64 = 3.0;

/// The heavy channel's shift in the run below, learnt from the run's links.
const RUN_SHIFT_S: f64 = -14.0;

/// The light apex of the first site isomer of the run below, in seconds.
const FIRST_S: f64 = 100.0;

/// The distance of two heavy features of one elution peak that straddle the bound of the
/// elution peak an ion's own shift was profiled at (`groups::gap_s` of `ELUTION_SD_S` from
/// where it was profiled), in seconds.
const STRADDLE_S: f64 = 1.0;

/// The height of a channel at its apex where it is the larger of its isomer's two, and where
/// it is the smaller.
const LARGER: f64 = 1.2e6;
const SMALLER: f64 = 6e5;

/// The peak scale of the run below.
const NARROW: PeakScale = PeakScale {
    sd_s: ELUTION_SD_S,
    ..SCALE
};

/// One elution of a site isomer in one channel: its sites, channel, apex in seconds and height.
#[derive(Debug, Clone, Copy)]
struct Elution {
    sites: usize,
    channel: usize,
    apex: f64,
    height: f64,
}

/// A run of `ion` holding `elutions`, each a Gaussian of `ELUTION_SD_S` over the isotopes of
/// its channel's envelope, recorded above `NOISE` with background peaks at `NOISE`.
fn elution_run(ion: &Ion, elutions: &[Elution]) -> Ms1RunIndex {
    let z = f64::from(ion.charge);
    let end = elutions.iter().map(|e| e.apex).fold(0.0, f64::max) + SPACING_S;
    let scans = (0..(end / STEP_S) as usize)
        .map(|i| {
            let rt = i as f64 * STEP_S;
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for (c, ch) in ion.channels.iter().enumerate() {
                let height: f64 = elutions
                    .iter()
                    .filter(|e| e.channel == c)
                    .map(|e| e.height * (-0.5 * ((rt - e.apex) / ELUTION_SD_S).powi(2)).exp())
                    .sum();
                for off in LOWEST_OFFSET..=ch.model.highest() {
                    let v = height * ch.model.at(off);
                    if v > f64::from(NOISE) {
                        peaks.push((ch.mono_mz + f64::from(off) * ISOTOPE / z, v as f32));
                    }
                }
            }
            peaks.extend((0..50).map(|j| (300.0 + f64::from(j) * 17.3, NOISE)));
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut merged: Vec<(f64, f32)> = Vec::new();
            for p in peaks {
                match merged.last_mut() {
                    Some(l) if (p.0 - l.0).abs() < l.0 * MERGE_PPM * 1e-6 => l.1 += p.1,
                    _ => merged.push(p),
                }
            }
            Ms1Scan {
                rt,
                peaks: merged,
                ..Ms1Scan::default()
            }
        })
        .collect();
    Ms1RunIndex::new(scans)
}

/// One ion of `f` eluting as `elutions`, each identified in the only run by a match near its
/// apex with a feature there of its height as area, the heavy channel's shift learnt from the
/// run's links (`RUN_SHIFT_S`, level `Run`) and no shift of the ion's own.
fn isomers(f: &Family, elutions: &[Elution]) -> (Library, Ms1RunIndex, Matched) {
    let one = ion(0, 3500.0, 4, f);
    let ms1 = elution_run(&one, elutions);
    let mut matches: Vec<Match> = elutions
        .iter()
        .enumerate()
        .map(|(k, e)| Match {
            ion: 0,
            sites: e.sites,
            run: 0,
            rt: e.apex + HEAVY_MATCH_S,
            scan: k as i32,
            score: 1.0,
            site_margin: f64::INFINITY,
            channel: e.channel,
            voltage: None,
        })
        .collect();
    matches.sort_by(|a, b| a.rt.total_cmp(&b.rt).then(a.scan.cmp(&b.scan)));
    let lib = Library {
        ions: vec![one],
        matches,
        ..Library::default()
    };
    let n = lib.matches.len();
    let height = |m: &Match| {
        elutions
            .iter()
            .find(|e| (e.sites, e.channel) == (m.sites, m.channel))
            .map_or(0.0, |e| e.height)
    };
    let matched = Matched {
        spots: lib
            .matches
            .iter()
            .map(|m| Spot {
                ion: m.ion,
                run: m.run,
                evidence: Evidence::Identified,
                rt: m.rt,
                sd_s: ELUTION_SD_S,
                window_s: ROW_WINDOW_S,
                voltage: None,
            })
            .collect(),
        features: lib
            .matches
            .iter()
            .map(|m| {
                let at = feature_at(m.rt - HEAVY_MATCH_S);
                let area = height(m);
                (Some(quant::lfq::FeatureQuant { area, ..at }), None)
            })
            .collect(),
        apex_to_limit: vec![None; n],
        apex_to_threshold: vec![None; n],
        linear: Vec::new(),
        scales: vec![Some(NARROW)],
        shifts: vec![Some(Shifts {
            shift_s: vec![0.0, RUN_SHIFT_S],
            level: vec![ShiftLevel::None, ShiftLevel::Run],
            pairs: vec![0, MIN_SHIFT_PAIRS],
            ..Shifts::none(2)
        })],
    };
    (lib, ms1, matched)
}

/// The sites each group's peaks name, by group.
fn sites_of_groups(lib: &Library, q: &Quantified) -> Vec<Vec<usize>> {
    q.groups
        .iter()
        .map(|g| {
            g.peaks
                .iter()
                .map(|&i| lib.matches[q.peaks[i].matched].sites)
                .collect()
        })
        .collect()
}

/// Two site isomers of one ion `-RUN_SHIFT_S` apart, the heavy channel of the second eluting
/// with the light channel of the first: the first larger in the light channel, the second in
/// the heavy one, so that the features of the two groups' rows are of two channels at one raw
/// apex. On the time of the first channel the two rows are as far apart as the isomers, so
/// neither takes the peak of the other: both are fitted, each channel identified by its own
/// isomer's match, with a ratio on the side of its larger channel. The heavy form is BS3-d12,
/// whose isotopes lie clear of the light envelope: with BS3-d4 the heavy monoisotope of the
/// second isomer is one centroid with the light M+4 of the first, which the second's row does
/// not model, and its heavy channel is rightly not quantifiable.
#[test]
fn rows_of_two_channels_at_one_raw_apex_keep_their_own_peaks() {
    let f = family("BS3", "BS3-d12");
    let settings = settings(Some(f.clone()));
    let second = FIRST_S - RUN_SHIFT_S;
    let elutions = [
        Elution {
            sites: 0,
            channel: 0,
            apex: FIRST_S,
            height: LARGER,
        },
        Elution {
            sites: 0,
            channel: 1,
            apex: FIRST_S + RUN_SHIFT_S,
            height: SMALLER,
        },
        Elution {
            sites: 1,
            channel: 0,
            apex: second,
            height: SMALLER,
        },
        Elution {
            sites: 1,
            channel: 1,
            apex: second + RUN_SHIFT_S,
            height: LARGER,
        },
    ];
    let (lib, ms1, matched) = isomers(&f, &elutions);
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(sites_of_groups(&lib, &q), vec![vec![0, 0], vec![1, 1]]);
    assert_eq!(q.rows.len(), 2);
    for (k, row) in q.rows.iter().enumerate() {
        let Some(feature) = &row.feature else {
            panic!("row {k} has no feature");
        };
        assert_eq!(feature.apex_rt, FIRST_S, "row {k}: one raw apex");
        assert_eq!(row.shift_s, if k == 0 { 0.0 } else { RUN_SHIFT_S });
        assert_eq!(row.lost_to, None, "row {k} keeps its peak: {row:?}");
    }
    assert_eq!(q.fits.len(), 2, "both rows are fitted");
    for (k, (fit, values)) in q.fits.iter().enumerate() {
        let sites: Vec<Option<usize>> = fit
            .ids
            .iter()
            .map(|id| id.map(|id| lib.matches[id.best].sites))
            .collect();
        assert_eq!(sites, vec![Some(k), Some(k)], "row {k}: {:?}", fit.ids);
        let Some((r, _)) = values[1].log2_ratio else {
            panic!("row {k} has no ratio: {values:?}");
        };
        assert_eq!(r > 0.0, k == 1, "row {k}: log2 {r:+.4}");
    }
}

/// Two site isomers of one ion 9 s apart on the first channel's time, two elution groups, each
/// larger in the light channel: the features of their rows are of one channel, and the apex of
/// one lies within the bounds of the other, so one keeps the peak and the other loses it to its
/// group, as without a family.
#[test]
fn rows_of_one_channel_at_one_peak_still_resolve_it() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let second = FIRST_S + 9.0;
    let elutions = [
        Elution {
            sites: 0,
            channel: 0,
            apex: FIRST_S,
            height: LARGER,
        },
        Elution {
            sites: 0,
            channel: 1,
            apex: FIRST_S + RUN_SHIFT_S,
            height: SMALLER,
        },
        Elution {
            sites: 1,
            channel: 0,
            apex: second,
            height: LARGER,
        },
        Elution {
            sites: 1,
            channel: 1,
            apex: second + RUN_SHIFT_S,
            height: SMALLER,
        },
    ];
    let (lib, ms1, matched) = isomers(&f, &elutions);
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(sites_of_groups(&lib, &q), vec![vec![0, 0], vec![1, 1]]);
    assert_eq!(q.rows.len(), 2);
    assert!(q.rows.iter().all(|r| r.shift_s == 0.0), "{:?}", q.rows);
    let lost: Vec<Option<usize>> = q.rows.iter().map(|r| r.lost_to).collect();
    assert_eq!(lost, vec![None, Some(0)]);
    assert_eq!(
        q.fits.len(),
        1,
        "only the row that keeps the peak is fitted"
    );
}

/// Two site isomers of one ion whose heavy features lie 1 s apart on one heavy elution peak,
/// one just inside the elution peak where the ion's own shift (0 s, as when it was profiled
/// between two isomers) was profiled and one just outside, which takes the run's shift: on
/// the first channel's time they are 13 s apart, two elution groups, and their bounds do not
/// hold the other's apex there. They are one signal at one m/z all the same, so one row keeps
/// the peak and the other loses it to its group, as without a family.
#[test]
fn rows_of_one_channel_at_one_raw_peak_resolve_it_across_two_shifts() {
    let f = family("BS3", "BS3-d12");
    let settings = settings(Some(f.clone()));
    let bound = FIRST_S - gap_s(ELUTION_SD_S, 0.0);
    let elutions = [
        Elution {
            sites: 0,
            channel: 1,
            apex: bound - 0.5 * STRADDLE_S,
            height: LARGER,
        },
        Elution {
            sites: 1,
            channel: 1,
            apex: bound + 0.5 * STRADDLE_S,
            height: LARGER,
        },
    ];
    let (lib, ms1, mut matched) = isomers(&f, &elutions);
    let Some(Some(shifts)) = matched.shifts.first_mut() else {
        panic!("the run has shifts");
    };
    shifts.ions = vec![IonShift {
        ion: 0,
        t: FIRST_S,
        shift_s: vec![None, Some(0.0)],
    }];
    let q = quantify(&lib, &ms1, &matched, &settings);
    assert_eq!(sites_of_groups(&lib, &q), vec![vec![1], vec![0]]);
    let shifts: Vec<f64> = q.rows.iter().map(|r| r.shift_s).collect();
    assert_eq!(shifts, vec![0.0, RUN_SHIFT_S]);
    assert!(q.rows.iter().all(|r| r.channel == 1), "{:?}", q.rows);
    let lost: Vec<Option<usize>> = q.rows.iter().map(|r| r.lost_to).collect();
    assert!(
        lost == vec![None, Some(0)] || lost == vec![Some(1), None],
        "{lost:?}"
    );
    assert_eq!(
        q.fits.len(),
        1,
        "only the row that keeps the peak is fitted"
    );
}
