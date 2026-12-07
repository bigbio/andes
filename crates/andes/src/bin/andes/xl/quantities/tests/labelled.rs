//! Tests of labelled cross-link quantification on an in-memory run: the channel RT shift each
//! run learns from the ions identified in both channels, and the apexes put on the first
//! channel's time.

use model::mass::{ISOTOPE, PROTON};
use model::Tolerance;
use quant::envelope::Detection;
use quant::formula::Formula;
use quant::label::{ChannelEnvelope, LOWEST_OFFSET, SPAN_ISOTOPES};
use quant::lfq::LfqParams;
use quant::ms1::Ms1Scan;

use super::super::family::tests::{cli, linker, table};
use super::super::library::{ChannelIon, Ion, Match};
use super::super::measure::Matched;
use super::super::peaks_of;
use super::*;
use crate::xl::label_atoms;

const STEP_S: f64 = 1.0;
const PEAK_SD_S: f64 = 4.0;
/// Seconds between the light apexes of consecutive ions.
const SPACING_S: f64 = 40.0;
/// The light apex of the first ion, in seconds.
const FIRST_APEX_S: f64 = 60.0;
/// Heavy plus light signal of one ion at its apex.
const TOTAL: f64 = 2e6;
/// Intensity of the background peaks of every scan, below which nothing is recorded.
const NOISE: f32 = 50.0;
/// Peaks closer than this, relative to their m/z, are recorded as one.
const MERGE_PPM: f64 = 8.0;
/// Seconds from the light apex to the retention time of the light and heavy matches.
const LIGHT_MATCH_S: f64 = 1.0;
const HEAVY_MATCH_S: f64 = 0.5;

/// The synthetic runs record every peak above `NOISE`.
const DETECTION: Detection = Detection {
    floor: 0.0,
    threshold: 1.0,
    noise: 1.0,
    dropout: 0.0,
};

pub(in crate::xl::quantities) const SCALE: PeakScale = PeakScale {
    sd_s: PEAK_SD_S,
    step_s: STEP_S,
    detection: DETECTION,
};

/// The family of the reagents `light` and `heavy`, searched in that order.
pub(in crate::xl::quantities) fn family(light: &str, heavy: &str) -> Family {
    let runs = [
        table(Vec::new(), &linker(light)),
        table(Vec::new(), &linker(heavy)),
    ];
    Family::of(&runs, &cli(&[]))
        .ok()
        .flatten()
        .unwrap_or_else(|| panic!("{light}; {heavy} is one family"))
}

pub(in crate::xl::quantities) fn settings(family: Option<Family>) -> Settings {
    Settings {
        params: LfqParams {
            tol: Tolerance::Ppm(10.0),
            ..LfqParams::default()
        },
        rt_window_s: None,
        xl_fdr: 0.01,
        transfer_fdr: 0.05,
        mbr: false,
        sample_of: Vec::new(),
        family,
    }
}

/// `n` ions of 3 to 4 kDa at charges 3 to 5, each in both channels of `family`.
fn ions(n: usize, family: &Family) -> Vec<Ion> {
    (0..n)
        .map(|k| {
            let mass = 3000.0 + 1000.0 * k as f64 / n.max(2).saturating_sub(1) as f64;
            let charge = 3 + (k % 3) as u8;
            let z = f64::from(charge);
            let light = Formula::averagine(mass).envelope(SPAN_ISOTOPES);
            let channels: Vec<ChannelIon> = family
                .members
                .iter()
                .map(|m| {
                    let (deuterium, heavy) = label_atoms(m);
                    let neutral = mass + m.intact - family.members[0].intact;
                    ChannelIon {
                        mono_mz: neutral / z + PROTON,
                        envelope: light[..4]
                            .iter()
                            .map(|x| x / light[..4].iter().sum::<f64>())
                            .collect(),
                        isotope_share: 1.0,
                        model: ChannelEnvelope::spanning(
                            &light,
                            deuterium,
                            family.p_2h,
                            heavy,
                            family.p_heavy,
                        ),
                    }
                })
                .collect();
            Ion {
                pair: k,
                charge,
                mono_mz: channels[0].mono_mz,
                envelope: channels[0].envelope.clone(),
                isotope_share: 1.0,
                channels,
            }
        })
        .collect()
}

fn light_apex(k: usize) -> f64 {
    FIRST_APEX_S + SPACING_S * k as f64
}

/// A run in which each ion elutes in the light channel at `light_apex` and in every other channel
/// `shift_s` later, at `h_over_l` heavy to light.
fn run(lib: &Library, h_over_l: f64, shift_s: f64) -> Ms1RunIndex {
    let end = light_apex(lib.ions.len()) + SPACING_S;
    let amplitude = |c: usize| {
        if c == 0 {
            TOTAL / (1.0 + h_over_l)
        } else {
            TOTAL * h_over_l / (1.0 + h_over_l)
        }
    };
    let scans = (0..(end / STEP_S) as usize)
        .map(|i| {
            let rt = i as f64 * STEP_S;
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for (k, ion) in lib.ions.iter().enumerate() {
                let z = f64::from(ion.charge);
                for (c, ch) in ion.channels.iter().enumerate() {
                    let apex = light_apex(k) + if c == 0 { 0.0 } else { shift_s };
                    let g = (-0.5 * ((rt - apex) / PEAK_SD_S).powi(2)).exp();
                    for off in LOWEST_OFFSET..=ch.model.highest() {
                        let v = amplitude(c) * ch.model.at(off) * g;
                        if v > f64::from(NOISE) {
                            peaks.push((ch.mono_mz + f64::from(off) * ISOTOPE / z, v as f32));
                        }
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

/// A library of `n` ions of `family`, each identified in run 0 in both channels: the light
/// match near the light apex, the heavy one near the heavy apex `shift_s` from it.
pub(in crate::xl::quantities) fn library(n: usize, family: &Family, shift_s: f64) -> Library {
    let mut matches: Vec<Match> = (0..n)
        .flat_map(|k| {
            let at = |channel: usize, rt: f64| Match {
                ion: k,
                sites: 0,
                run: 0,
                rt,
                scan: (2 * k + channel) as i32,
                score: 1.0,
                site_margin: f64::INFINITY,
                channel,
            };
            [
                at(0, light_apex(k) + LIGHT_MATCH_S),
                at(1, light_apex(k) + shift_s + HEAVY_MATCH_S),
            ]
        })
        .collect();
    matches.sort_by(|a, b| a.ion.cmp(&b.ion).then(a.rt.total_cmp(&b.rt)));
    Library {
        ions: ions(n, family),
        matches,
        ..Library::default()
    }
}

/// A library of `n` ions in both channels of `family` and its run, the heavy channel `shift_s`
/// from the light one at `h_over_l`.
pub(in crate::xl::quantities) fn labelled_run(
    n: usize,
    family: &Family,
    h_over_l: f64,
    shift_s: f64,
) -> (Library, Ms1RunIndex) {
    let lib = library(n, family, shift_s);
    let ms1 = run(&lib, h_over_l, shift_s);
    (lib, ms1)
}

fn shifts_of(lib: &Library, ms1: &Ms1RunIndex, settings: &Settings) -> Shifts {
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let features: Vec<Measured> = vec![(None, None); ids.len()];
    learn_shifts(ms1, lib, &ids, &features, SCALE, settings)
}

#[test]
fn a_deuterated_channel_shift_is_learnt_from_the_ions_identified_in_both() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    for h_over_l in [1.0, 0.25] {
        let (lib, ms1) = labelled_run(25, &f, h_over_l, -3.0);
        let s = shifts_of(&lib, &ms1, &settings);
        assert_eq!(s.shift_s.len(), 2);
        assert_eq!(s.shift_s[0], 0.0);
        assert_eq!(s.pairs[0], 0);
        assert!(
            s.pairs[1] >= MIN_SHIFT_PAIRS,
            "H:L {h_over_l}: {:?}",
            s.pairs
        );
        assert!(
            (s.shift_s[1] + 3.0).abs() < 0.3,
            "H:L {h_over_l}: {:+.3} s from {} links",
            s.shift_s[1],
            s.pairs[1]
        );
    }
}

#[test]
fn the_shift_grid_is_no_coarser_than_a_scan_nor_a_quarter_of_a_peak_width() {
    let grid = |sd_s: f64, step_s: f64| {
        shift_grid(PeakScale {
            sd_s,
            step_s,
            ..SCALE
        })
    };
    let wide_scans = grid(4.0, 3.0);
    assert_eq!(wide_scans.len(), 25);
    assert_eq!((wide_scans[0], wide_scans[24]), (-12.0, 12.0));
    assert_eq!(wide_scans[13] - wide_scans[12], 1.0);
    let close_scans = grid(4.0, 0.5);
    assert_eq!(close_scans.len(), 49);
    assert_eq!(close_scans[24], 0.0);
    assert!(grid(4.0, 0.0).is_empty());
    assert!(grid(f64::NAN, 1.0).is_empty());
}

#[test]
fn a_shift_is_learnt_on_a_run_whose_scans_are_far_apart() {
    let f = family("BS3", "BS3-d4");
    let (lib, ms1) = labelled_run(25, &f, 1.0, -3.0);
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let features: Vec<Measured> = vec![(None, None); ids.len()];
    let sparse = PeakScale {
        step_s: 3.0,
        ..SCALE
    };
    let s = learn_shifts(&ms1, &lib, &ids, &features, sparse, &settings(Some(f)));
    assert!((s.shift_s[1] + 3.0).abs() < 0.3, "{s:?}");
}

#[test]
fn too_few_links_leave_the_shift_at_zero_and_count_them() {
    let f = family("BS3", "BS3-d4");
    let (lib, ms1) = labelled_run(15, &f, 1.0, -3.0);
    let s = shifts_of(&lib, &ms1, &settings(Some(f.clone())));
    assert_eq!(s.shift_s, vec![0.0, 0.0]);
    assert_eq!(s.pairs, vec![0, 15]);
    assert_eq!(
        shifts_message(&f, &s),
        "channel RT shifts: DSS-d4 +0.00 s (15 links identified in both channels, fewer \
         than 20)"
    );
}

#[test]
fn a_family_without_deuterium_is_not_fitted() {
    let f = family("DSA", "DSA-13C6");
    assert!(!f.has_deuterium());
    let (lib, ms1) = labelled_run(25, &f, 1.0, -3.0);
    let s = shifts_of(&lib, &ms1, &settings(Some(f)));
    assert_eq!(s, Shifts::none(2));
    assert_eq!(
        shifts_of(&lib, &ms1, &settings(None)),
        Shifts::none(0),
        "label-free"
    );
}

#[test]
fn an_ion_identified_in_one_channel_is_no_anchor() {
    let f = family("BS3", "BS3-d4");
    let (mut lib, _) = labelled_run(3, &f, 1.0, -3.0);
    lib.matches.retain(|m| !(m.ion == 1 && m.channel == 1));
    lib.matches.retain(|m| !(m.ion == 2 && m.channel == 0));
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let found = anchors(&lib, &ids, &[], &settings(Some(f)));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].ion, 0);
    assert_eq!(found[0].channels, vec![1]);
    assert_eq!(found[0].t, light_apex(0) + LIGHT_MATCH_S);
}

#[test]
fn the_message_gives_a_learnt_shift_and_its_links() {
    let f = family("BS3", "BS3-d4");
    let s = Shifts {
        shift_s: vec![0.0, -2.854],
        pairs: vec![0, 1234],
    };
    assert_eq!(
        shifts_message(&f, &s),
        "channel RT shifts: DSS-d4 -2.85 s from 1,234 links identified in both channels"
    );
}

#[test]
fn the_probe_holds_every_channel_free_around_its_apex() {
    let f = family("BS3", "BS3-d4");
    let lib = library(1, &f, -3.0);
    let narrow = PeakScale { sd_s: 0.5, ..SCALE };
    let p = probe_of(&lib, 0, 100.0, narrow, &[0.0, -2.5, 7.0]);
    assert_eq!(p.channel_mz.len(), 2);
    assert_eq!(p.channel_mz[1], lib.ions[0].channels[1].mono_mz);
    assert_eq!(p.envelopes[1], lib.ions[0].channels[1].model);
    assert_eq!(p.rt_shift, vec![0.0, -2.5]);
    assert_eq!((p.t_hat, p.s, p.w_prior), (100.0, STEP_S, 0.5));
    assert_eq!(p.free, vec![true, true]);
    assert!(!p.pinned && p.mobility.is_none());
    assert_eq!(
        probe_of(&lib, 0, 100.0, SCALE, &[]).rt_shift,
        vec![0.0, 0.0]
    );
}

#[test]
fn peaks_are_put_on_the_time_of_the_first_channel() {
    let f = family("BS3", "BS3-d4");
    let lib = library(1, &f, -3.0);
    let feature = |apex_rt: f64| quant::lfq::FeatureQuant {
        apex_rt,
        rt_start: apex_rt - 10.0,
        rt_stop: apex_rt + 10.0,
        area: 1e6,
        apex_intensity: 1e5,
        isotope_areas: vec![1.0; 4],
        cosine: 1.0,
        n_isotopes_found: 4,
        rt_delta_s: 0.0,
        n_scans: 20,
    };
    let n = lib.matches.len();
    let mut matched = Matched {
        spots: Vec::new(),
        features: lib
            .matches
            .iter()
            .map(|m| (Some(feature(m.rt)), None))
            .collect(),
        apex_to_limit: vec![None; n],
        apex_to_threshold: vec![None; n],
        linear: Vec::new(),
        scales: vec![Some(SCALE)],
        shifts: vec![None],
    };
    let settings = settings(Some(f));
    let unshifted: Vec<f64> = peaks_of(&lib, &matched, &settings)
        .iter()
        .map(|p| p.rt)
        .collect();
    assert_eq!(
        unshifted,
        lib.matches.iter().map(|m| m.rt).collect::<Vec<_>>()
    );
    matched.shifts[0] = Some(Shifts {
        shift_s: vec![0.0, -3.0],
        pairs: vec![0, 25],
    });
    for p in peaks_of(&lib, &matched, &settings) {
        let m = &lib.matches[p.matched];
        let expected = if m.channel == 0 { m.rt } else { m.rt + 3.0 };
        assert_eq!(p.rt, expected, "channel {}", m.channel);
    }
}
