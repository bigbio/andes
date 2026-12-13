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

/// Ion `k` of neutral mass `mass` in the first channel at `charge`, in every channel of
/// `family`.
fn ion(k: usize, mass: f64, charge: u8, family: &Family) -> Ion {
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
}

/// `n` ions of 3 to 4 kDa at charges 3 to 5, each in both channels of `family`.
fn ions(n: usize, family: &Family) -> Vec<Ion> {
    (0..n)
        .map(|k| {
            let mass = 3000.0 + 1000.0 * k as f64 / n.max(2).saturating_sub(1) as f64;
            ion(k, mass, 3 + (k % 3) as u8, family)
        })
        .collect()
}

fn light_apex(k: usize) -> f64 {
    FIRST_APEX_S + SPACING_S * k as f64
}

/// A run in which each ion elutes in the light channel at `light_apex` and in every other channel
/// `shift_s` later, at `h_over_l` heavy to light.
fn run(lib: &Library, h_over_l: f64, shift_s: f64) -> Ms1RunIndex {
    noisy_run(lib, (h_over_l, shift_s), 0.0, 0.0, 0)
}

/// `run` with a relative noise of `cv` (normal) on every isotope peak and an additive noise of
/// up to `floor` counts (uniform), drawn from a fixed `seed`.
fn noisy_run(
    lib: &Library,
    (h_over_l, shift_s): (f64, f64),
    cv: f64,
    floor: f64,
    seed: u64,
) -> Ms1RunIndex {
    scanned_run(lib, (h_over_l, shift_s), (cv, floor), seed, STEP_S)
}

/// `noisy_run` with the noise `(cv, floor)` and an MS1 scan every `scan_s` seconds.
fn scanned_run(
    lib: &Library,
    (h_over_l, shift_s): (f64, f64),
    (cv, floor): (f64, f64),
    seed: u64,
    scan_s: f64,
) -> Ms1RunIndex {
    let mut state = seed;
    let mut uniform = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let end = light_apex(lib.ions.len()) + SPACING_S;
    let amplitude = |c: usize| {
        if c == 0 {
            TOTAL / (1.0 + h_over_l)
        } else {
            TOTAL * h_over_l / (1.0 + h_over_l)
        }
    };
    let scans = (0..(end / scan_s) as usize)
        .map(|i| {
            let rt = i as f64 * scan_s;
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for (k, ion) in lib.ions.iter().enumerate() {
                let z = f64::from(ion.charge);
                for (c, ch) in ion.channels.iter().enumerate() {
                    let apex = light_apex(k) + if c == 0 { 0.0 } else { shift_s };
                    let g = (-0.5 * ((rt - apex) / PEAK_SD_S).powi(2)).exp();
                    for off in LOWEST_OFFSET..=ch.model.highest() {
                        let (u1, u2) = (uniform().max(1e-12), uniform());
                        let normal = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
                        let v = amplitude(c) * ch.model.at(off) * g * (1.0 + cv * normal)
                            + floor * uniform();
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
    library_of(ions(n, family), shift_s)
}

/// A library of `ions`, each identified in run 0 in both channels as in `library`.
fn library_of(ions: Vec<Ion>, shift_s: f64) -> Library {
    let n = ions.len();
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
        ions,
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
fn the_shift_grid_has_a_quarter_peak_width_step_whatever_the_scan_step() {
    let grid = |sd_s: f64, step_s: f64| {
        shift_grid(PeakScale {
            sd_s,
            step_s,
            ..SCALE
        })
    };
    for step_s in [3.0, 1.0, 0.5, 0.1] {
        let g = grid(4.0, step_s);
        assert_eq!(g.len(), 25, "scan step {step_s} s");
        assert_eq!((g[0], g[12], g[24]), (-12.0, 0.0, 12.0));
        assert_eq!(g[13] - g[12], 1.0);
    }
    let narrow = grid(0.5, 3.0);
    assert_eq!(narrow.len(), 25);
    assert_eq!((narrow[0], narrow[24]), (-1.5, 1.5));
    assert!(grid(0.0, 1.0).is_empty());
    assert!(grid(f64::NAN, 1.0).is_empty());
}

/// The neutral mass of each ion of `lib` with the shift `profile_shift` gives its heavy channel
/// on `ms1` at the light match, for the peak scale `scale`.
fn shift_per_ion(
    lib: &Library,
    ms1: &Ms1RunIndex,
    scale: PeakScale,
    f: &Family,
) -> Vec<(f64, Option<f64>)> {
    let params = FitParams {
        tol_ppm: f.tol_ppm,
        widths: DEFAULT_WIDTHS,
    };
    let grid = shift_grid(scale);
    (0..lib.ions.len())
        .map(|k| {
            let ion = &lib.ions[k];
            let mass = (ion.mono_mz - PROTON) * f64::from(ion.charge);
            let probe = probe_of(lib, k, light_apex(k) + LIGHT_MATCH_S, scale, &[0.0, 0.0]);
            (mass, profile_shift(ms1, &probe, 0, 1, &grid, &params))
        })
        .collect()
}

/// The least-squares slope of `y` on `x`.
fn slope(points: &[(f64, f64)]) -> f64 {
    let n = points.len() as f64;
    let mx = points.iter().map(|p| p.0).sum::<f64>() / n;
    let my = points.iter().map(|p| p.1).sum::<f64>() / n;
    let sxy: f64 = points.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
    let sxx: f64 = points.iter().map(|p| (p.0 - mx).powi(2)).sum();
    sxy / sxx
}

/// Every ion of 3 to 4 kDa, whichever channel dominates, gives its own shift within 0.3 s, and
/// the shifts do not drift with mass by more than 0.05 s over that kilodalton: the profile is
/// fitted to the same scans under fixed weights, and the reference apex is refitted with the
/// heavy channel in the model rather than taken from a lone fit that reads the heavy envelope.
#[test]
fn every_ion_gives_its_own_shift_without_a_mass_trend() {
    let f = family("BS3", "BS3-d4");
    let lib = library(25, &f, -3.0);
    for h_over_l in [1.0, 0.25, 4.0, 10.0] {
        for scan_s in [STEP_S, 3.0] {
            let ms1 = scanned_run(&lib, (h_over_l, -3.0), (0.0, 0.0), 0, scan_s);
            let scale = PeakScale {
                step_s: scan_s,
                ..SCALE
            };
            let per_ion = shift_per_ion(&lib, &ms1, scale, &f);
            let mut found: Vec<(f64, f64)> = Vec::new();
            for (k, &(mass, shift)) in per_ion.iter().enumerate() {
                let Some(shift) = shift else {
                    panic!(
                        "H:L {h_over_l}, scan step {}: ion {k} has no shift",
                        scale.step_s
                    );
                };
                assert!(
                    (shift + 3.0).abs() < 0.3,
                    "H:L {h_over_l}, scan step {}: ion {k} of {mass:.0} Da at {shift:+.3} s",
                    scale.step_s
                );
                found.push((mass, shift));
            }
            let trend = slope(&found) * 1000.0;
            assert!(
                trend.abs() < 0.05,
                "H:L {h_over_l}, scan step {}: {trend:+.3} s per kDa",
                scale.step_s
            );
        }
    }
}

#[test]
fn a_shift_is_learnt_on_a_run_whose_scans_are_far_apart() {
    let f = family("BS3", "BS3-d4");
    let lib = library(25, &f, -3.0);
    let ms1 = scanned_run(&lib, (1.0, -3.0), (0.0, 0.0), 0, 3.0);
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
    let mut shifts = [Some(shifts_of(&lib, &ms1, &settings(Some(f.clone()))))];
    pool_shifts(&mut shifts);
    let Some(s) = &shifts[0] else {
        panic!("no shifts");
    };
    assert_eq!(s.shift_s, vec![0.0, 0.0]);
    assert_eq!(s.level, vec![ShiftLevel::None, ShiftLevel::None]);
    assert_eq!(s.pairs, vec![0, 15]);
    assert_eq!(s.pooled, vec![0, 15]);
    assert_eq!(s.ions.len(), 15);
    assert_eq!(
        shifts_message(&f, s),
        "channel RT shifts: DSS-d4 +0.00 s (15 links identified in both channels, 15 in all \
         runs, fewer than 20); its ratios are written only where the ion gives its own shift"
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
    let found = anchors(&lib, &ids, &[], SCALE, &settings(Some(f)));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].ion, 0);
    assert_eq!(found[0].t, light_apex(0) + LIGHT_MATCH_S);
    assert_eq!(found[0].channels.len(), 1);
    assert_eq!(found[0].channels[0].0, 1);
    assert!(
        (found[0].channels[0].1 - (-3.0 + HEAVY_MATCH_S - LIGHT_MATCH_S)).abs() < 1e-9,
        "without features, the heavy shift is looked for around the matches' difference: {:?}",
        found[0].channels
    );
}

/// A heavy match nearer a second light peak than the ion's place is passed over for the
/// nearest heavy match that is not: with the light peaks at 100 s and 118 s (more than
/// `one_peak_s` of `SCALE`, 9.4 s, apart), the heavy match at 110 s belongs to the second, and
/// the one at 88 s anchors the shift.
#[test]
fn a_channel_is_anchored_at_its_nearest_match_on_the_ions_peak() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let at = |channel: usize, rt: f64, score: f64| Match {
        rt,
        score,
        channel,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![
        at(0, 100.0, 9.0),
        at(0, 118.0, 5.0),
        at(1, 110.0, 1.0),
        at(1, 88.0, 1.0),
    ];
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let found = anchors(&lib, &ids, &[], SCALE, &settings(Some(f)));
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].t, 100.0);
    assert_eq!(found[0].channels, vec![(1, -12.0)]);
}

/// A heavy match that no other light match lies nearer is still no anchor when it lies
/// further from the ion's place than the half-window extracted around a match
/// (`measure::match_prior`, 53.7 s for `SCALE`): with light matches at 100 s (the best) and
/// 135 s, the heavy match at 140 s belongs to the second and the one at 30 s, 70 s away, to no
/// peak extracted around the first.
#[test]
fn a_heavy_match_beyond_the_extraction_window_is_no_anchor() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let mut lib = library(1, &f, -3.0);
    let at = |channel: usize, rt: f64, score: f64| Match {
        rt,
        score,
        channel,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![
        at(0, 100.0, 9.0),
        at(0, 135.0, 5.0),
        at(1, 140.0, 1.0),
        at(1, 30.0, 1.0),
    ];
    let (_, window) = match_prior(&settings, SCALE);
    assert!(window < 70.0, "half-window {window:.1} s");
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    assert!(
        anchors(&lib, &ids, &[], SCALE, &settings).is_empty(),
        "the heavy match at 30 s is outside the half-window of 100 s"
    );
}

#[test]
fn a_shift_is_looked_for_around_the_apexes_of_the_two_channels_features() {
    let f = family("BS3", "BS3-d4");
    let (lib, _) = labelled_run(1, &f, 1.0, -15.0);
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let apex = |m: &Match| {
        if m.channel == 0 {
            light_apex(0)
        } else {
            light_apex(0) - 14.0
        }
    };
    let features: Vec<Measured> = lib
        .matches
        .iter()
        .map(|m| (Some(feature_at(apex(m))), None))
        .collect();
    let found = anchors(&lib, &ids, &features, SCALE, &settings(Some(f)));
    assert_eq!(found[0].t, light_apex(0));
    assert_eq!(found[0].channels, vec![(1, -14.0)]);
}

#[test]
fn the_message_gives_a_learnt_shift_and_its_links() {
    let f = family("BS3", "BS3-d4");
    let s = Shifts {
        shift_s: vec![0.0, -2.854],
        level: vec![ShiftLevel::None, ShiftLevel::Run],
        pairs: vec![0, 1234],
        ..Shifts::none(2)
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
        level: vec![ShiftLevel::None, ShiftLevel::Run],
        pairs: vec![0, 25],
        ..Shifts::none(2)
    });
    for p in peaks_of(&lib, &matched, &settings) {
        let m = &lib.matches[p.matched];
        let expected = if m.channel == 0 { m.rt } else { m.rt + 3.0 };
        assert_eq!(p.rt, expected, "channel {}", m.channel);
    }
}

/// The half-window around a row's apex in which a match identifies a channel, in seconds.
const ROW_WINDOW_S: f64 = 20.0;

/// A feature with its apex at `apex_rt` whose isotope pattern fits.
pub(in crate::xl::quantities) fn feature_at(apex_rt: f64) -> quant::lfq::FeatureQuant {
    quant::lfq::FeatureQuant {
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
    }
}

/// What the rows of `lib` in run 0 are fitted from, with the channels `shift_s` apart: a
/// feature at every match, each match one peak on the first channel's time, one elution group
/// per ion whose member is its first match, and one accepted identified row per group.
struct Fixture {
    matched: Matched,
    peaks: Vec<Peak>,
    groups: Vec<Group>,
    rows: Vec<Row>,
}

fn fixture(lib: &Library, shift_s: f64) -> Fixture {
    let n = lib.matches.len();
    let matched = Matched {
        spots: Vec::new(),
        features: lib
            .matches
            .iter()
            .map(|m| (Some(feature_at(m.rt)), None))
            .collect(),
        apex_to_limit: vec![Some(3.0); n],
        apex_to_threshold: vec![Some(2.0); n],
        linear: Vec::new(),
        scales: vec![Some(SCALE)],
        shifts: vec![Some(Shifts {
            shift_s: vec![0.0, shift_s],
            level: vec![ShiftLevel::None, ShiftLevel::Run],
            pairs: vec![0, lib.ions.len()],
            ..Shifts::none(2)
        })],
    };
    let peaks: Vec<Peak> = lib
        .matches
        .iter()
        .enumerate()
        .map(|(i, m)| Peak {
            matched: i,
            ion: m.ion,
            run: m.run,
            rt: light_apex(m.ion),
            shift: ChannelShift::NONE,
            time: None,
            component: None,
            area: 1.0,
        })
        .collect();
    let mut groups: Vec<Group> = Vec::new();
    let mut rows: Vec<Row> = Vec::new();
    for ion in 0..lib.ions.len() {
        let of_ion: Vec<usize> = (0..n).filter(|&i| peaks[i].ion == ion).collect();
        let Some(&first) = of_ion.first() else {
            continue;
        };
        rows.push(Row {
            group: groups.len(),
            spot: super::super::Spot {
                ion,
                run: 0,
                evidence: Evidence::Identified,
                rt: lib.matches[first].rt,
                sd_s: PEAK_SD_S,
                window_s: ROW_WINDOW_S,
            },
            scan: lib.matches[first].scan,
            csm_score: 1.0,
            n_csms: 1,
            feature: Some(feature_at(light_apex(ion))),
            shift_s: 0.0,
            channel: 0,
            decoy: None,
            score: Some(0.5),
            q: Some(0.0),
            lost_to: None,
            apex_to_limit: None,
            apex_to_threshold: None,
        });
        groups.push(Group {
            pair: ion,
            index: 1,
            time: None,
            members: vec![first],
            peaks: of_ion,
            support: vec![super::super::groups::Support {
                sites: 0,
                runs: 1,
                decisive_runs: 1,
                score: 1.0,
                any_score: 1.0,
            }],
            resolved: true,
            scale: (Some(0), None),
        });
    }
    let mut fx = Fixture {
        matched,
        peaks,
        groups,
        rows,
    };
    record_shifts(lib, &mut fx);
    fx
}

/// Records on each peak of `fx` the shift its match's feature, at the match's retention time,
/// is put on the first channel's time at with the shifts of `fx.matched`, as `peaks_of` does.
fn record_shifts(lib: &Library, fx: &mut Fixture) {
    for p in &mut fx.peaks {
        let m = &lib.matches[p.matched];
        p.shift = RunTime::of(&fx.matched, m.run).shift(m.ion, m.channel, m.rt);
    }
}

/// The joint fit of every row of `fixture` on `ms1` and the values of its channels, by row.
fn fit_fixture(
    lib: &Library,
    ms1: &Ms1RunIndex,
    fixture: &Fixture,
    settings: &Settings,
) -> Vec<(RowFit, Vec<ChannelValue>)> {
    let input = RowInputs {
        lib,
        matched: &fixture.matched,
        peaks: &fixture.peaks,
        groups: &fixture.groups,
        rows: &fixture.rows,
    };
    let mut fits = fit_rows_in_run(ms1, 0, &input, settings);
    fits.sort_by_key(|(k, _)| *k);
    assert_eq!(fits.len(), fixture.rows.len());
    fits.into_iter()
        .map(|(k, fit)| {
            let values = channel_values(&fixture.rows[k], &fit, settings);
            (fit, values)
        })
        .collect()
}

fn median_of(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

#[test]
fn the_joint_fit_recovers_a_heavy_to_light_ratio_of_one_to_two() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (lib, ms1) = labelled_run(25, &f, 0.5, -3.0);
    let fitted = fit_fixture(&lib, &ms1, &fixture(&lib, -3.0), &settings);
    let mut ratios = Vec::new();
    for (k, (fit, values)) in fitted.iter().enumerate() {
        assert!(fit.fit.is_some(), "ion {k}: no fit");
        assert_eq!(
            fit.ids,
            vec![
                Some(ChannelId {
                    best: 2 * k + 1,
                    n_csms: 1
                }),
                Some(ChannelId {
                    best: 2 * k,
                    n_csms: 1
                })
            ]
        );
        for v in values {
            assert_eq!(v.status, Some(ChannelStatus::Identified), "ion {k}: {v:?}");
            assert!(v.accepted, "ion {k}: {v:?}");
        }
        assert_eq!(values[0].log2_ratio, None);
        let Some((r, se)) = values[1].log2_ratio else {
            panic!("ion {k}: no ratio");
        };
        assert!(se > 0.0 && se.is_finite(), "ion {k}: se {se}");
        ratios.push(r);
    }
    let median = median_of(ratios);
    assert!((median + 1.0).abs() < 0.05, "median log2 {median:+.4}");
}

#[test]
fn a_channel_without_an_identification_is_fitted_but_has_no_value() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let h_over_l = 0.5;
    let (mut lib, ms1) = labelled_run(25, &f, h_over_l, -3.0);
    lib.matches.retain(|m| !(m.channel == 1 && m.ion % 2 == 1));
    let fitted = fit_fixture(&lib, &ms1, &fixture(&lib, -3.0), &settings);
    let truth = TOTAL / (1.0 + h_over_l) * PEAK_SD_S * (2.0 * std::f64::consts::PI).sqrt();
    for (k, (fit, values)) in fitted.iter().enumerate() {
        if k % 2 == 0 {
            assert!(values[1].log2_ratio.is_some(), "ion {k}");
            continue;
        }
        assert!(fit.fit.is_some(), "ion {k}: no fit");
        assert_eq!(fit.ids[1], None);
        let heavy = values[1];
        assert_eq!(
            (
                heavy.status,
                heavy.quantity,
                heavy.quantity_se,
                heavy.log2_ratio
            ),
            (None, None, None, None),
            "ion {k}"
        );
        assert!(!heavy.accepted);
        let Some(light) = values[0].quantity else {
            panic!("ion {k}: no light quantity");
        };
        assert!(
            (light / truth - 1.0).abs() < 0.05,
            "ion {k}: light {light:.4e} vs {truth:.4e}"
        );
        assert!(values[0].accepted);
    }
}

#[test]
fn a_four_kilodalton_d4_pair_at_one_to_four_recovers_its_ratio() {
    let f = family("BS3", "BS3-d4");
    let lib = library_of(vec![ion(0, 4000.0, 4, &f)], -3.0);
    let ms1 = run(&lib, 0.25, -3.0);
    let fitted = fit_fixture(&lib, &ms1, &fixture(&lib, -3.0), &settings(Some(f)));
    let Some((r, _)) = fitted[0].1[1].log2_ratio else {
        panic!("no ratio: {:?}", fitted[0].1);
    };
    assert!((r + 2.0).abs() < 0.05, "log2 {r:+.4}");
}

#[test]
fn a_match_identifies_the_channel_of_the_nearest_row_within_its_window() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let extra = |channel: usize, rt: f64, score: f64| Match {
        rt,
        score,
        scan: 99,
        channel,
        ..lib.matches[0].clone()
    };
    let far = light_apex(0) + 100.0;
    lib.matches.extend([
        extra(0, light_apex(0) - 2.0, 3.0),
        extra(1, far - 3.0 + 1.0, 2.0),
        extra(0, light_apex(0) + 60.0, 9.0),
        extra(0, light_apex(0) + ROW_WINDOW_S + 1.0, 9.0),
    ]);
    let mut fx = fixture(&lib, -3.0);
    for features in &mut fx.matched.features[2..] {
        *features = (None, None);
    }
    fx.groups[0].peaks = vec![0, 1];
    let mut second = fx.rows[0].clone();
    second.group = 1;
    fx.peaks.push(Peak {
        rt: far,
        ..fx.peaks[0].clone()
    });
    fx.groups.push(Group {
        members: vec![fx.peaks.len() - 1],
        peaks: vec![fx.peaks.len() - 1],
        ..fx.groups[0].clone()
    });
    fx.rows.push(second);
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let settings = settings(Some(f));
    let found = identifications(&input, 0, &settings, 2);
    assert_eq!(found.len(), 2);
    assert_eq!((found[0].row, found[0].t_ref), (0, light_apex(0)));
    assert_eq!(
        found[0].ids,
        vec![
            Some(ChannelId { best: 2, n_csms: 2 }),
            Some(ChannelId { best: 0, n_csms: 1 })
        ],
        "the best of the light matches near the first row, the heavy one on its own time"
    );
    assert_eq!((found[1].row, found[1].t_ref), (1, far));
    assert_eq!(
        found[1].ids,
        vec![None, Some(ChannelId { best: 3, n_csms: 1 })],
        "the match 60 s on is nearer the second row but outside its window"
    );
    assert!(identifications(&input, 1, &settings, 2).is_empty());
}

/// A match whose feature formed an elution group identifies the row of that group, even when
/// the match itself was acquired nearer another row of the ion: match 0 at 111 s has its
/// feature at 100 s, in the group of the first row (at 100 s), and lies nearer the second row
/// (at 120 s). A match without a feature identifies the nearest row.
#[test]
fn a_match_identifies_the_row_its_feature_was_grouped_into() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let at = |rt: f64| Match {
        rt,
        channel: 0,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![at(111.0), at(120.0), at(104.0)];
    let mut fx = fixture(&lib, -3.0);
    fx.matched.features = vec![
        (Some(feature_at(100.0)), None),
        (Some(feature_at(120.0)), None),
        (None, None),
    ];
    fx.peaks[0].rt = 100.0;
    fx.peaks[1].rt = 120.0;
    fx.groups[0].members = vec![0];
    fx.groups[0].peaks = vec![0];
    fx.groups.push(Group {
        members: vec![1],
        peaks: vec![1],
        ..fx.groups[0].clone()
    });
    let mut second = fx.rows[0].clone();
    second.group = 1;
    fx.rows.push(second);
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let found = identifications(&input, 0, &settings(Some(f)), 2);
    assert_eq!(found.len(), 2);
    assert_eq!((found[0].row, found[0].t_ref), (0, 100.0));
    assert_eq!(
        found[0].ids,
        vec![Some(ChannelId { best: 0, n_csms: 2 }), None],
        "the match of the first row's feature and the match without a feature near it"
    );
    assert_eq!((found[1].row, found[1].t_ref), (1, 120.0));
    assert_eq!(
        found[1].ids,
        vec![Some(ChannelId { best: 1, n_csms: 1 }), None]
    );
}

/// A match whose feature is a peak of the row's own elution group identifies the row only
/// within the row's half-window of its apex: a group can hold peaks of one ion and run far
/// apart, and the row is fitted at one of them. The light match at 160 s, 60 s from the row's
/// apex at 100 s and outside its window (`ROW_WINDOW_S`), scores higher than the match on the
/// row's peak but identifies no channel, so it is neither counted nor the channel's best.
#[test]
fn a_peak_of_the_rows_group_beyond_its_window_identifies_nothing() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let at = |rt: f64, score: f64| Match {
        rt,
        score,
        channel: 0,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![at(100.0, 5.0), at(160.0, 9.0)];
    let mut fx = fixture(&lib, -3.0);
    fx.matched.features = vec![
        (Some(feature_at(100.0)), None),
        (Some(feature_at(160.0)), None),
    ];
    fx.peaks[0].rt = 100.0;
    fx.peaks[1].rt = 160.0;
    fx.groups[0].members = vec![0];
    fx.groups[0].peaks = vec![0, 1];
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let found = identifications(&input, 0, &settings(Some(f)), 2);
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].row, found[0].t_ref), (0, 100.0));
    assert_eq!(
        found[0].ids,
        vec![Some(ChannelId { best: 0, n_csms: 1 }), None],
        "only the match on the row's peak identifies its light channel"
    );
    assert_eq!(found[0].peaks, vec![Some(0), None]);
}

/// Replicates of a noisy d4 pair at H:L 1:2 for the error of its ratio.
const REPLICATES: u64 = 200;

/// The z-score coverage of the log2 ratio of a 4 kDa d4 pair at H:L 1:2 over `REPLICATES`
/// draws of a relative noise `cv` and an additive noise of up to `floor` counts: the share of
/// replicates whose |log2 ratio − truth| / `log2_ratio_se` is at most 1.96, and the scatter of
/// the ratios over their mean standard error.
fn ratio_coverage(cv: f64, floor: f64) -> (f64, f64) {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let lib = library_of(vec![ion(0, 4000.0, 4, &f)], -3.0);
    let fx = fixture(&lib, -3.0);
    let truth = 0.5f64.log2();
    let draws: Vec<(f64, f64)> = (1..=REPLICATES)
        .map(|seed| {
            let ms1 = noisy_run(&lib, (0.5, -3.0), cv, floor, seed);
            let fitted = fit_fixture(&lib, &ms1, &fx, &settings);
            fitted[0].1[1]
                .log2_ratio
                .unwrap_or_else(|| panic!("seed {seed}: no ratio"))
        })
        .collect();
    let n = draws.len() as f64;
    let covered = draws
        .iter()
        .filter(|(r, se)| ((r - truth) / se).abs() <= 1.96)
        .count() as f64;
    let mean = draws.iter().map(|d| d.0).sum::<f64>() / n;
    let sd = (draws.iter().map(|d| (d.0 - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
    let mean_se = draws.iter().map(|d| d.1).sum::<f64>() / n;
    (covered / n, sd / mean_se)
}

#[test]
fn the_ratio_error_covers_additive_noise() {
    let (coverage, understated) = ratio_coverage(0.0, 1e4);
    assert!(
        (0.9..=0.98).contains(&coverage),
        "coverage {coverage:.3}, scatter / error {understated:.2}"
    );
}

/// Under a relative noise on every peak the ratio's standard error is about four times too
/// small, so 95 % intervals hold about 40 % of the replicates: the fit takes the noise of each
/// trace from its scans away from the peak, where a relative noise is absent. This test pins
/// that measured behaviour; it fails once the error
/// accounts for relative noise, and is then replaced by the coverage bounds of
/// `the_ratio_error_covers_additive_noise`.
#[test]
fn the_ratio_error_understates_relative_noise() {
    let (coverage, understated) = ratio_coverage(0.05, 0.0);
    assert!(
        (0.3..=0.5).contains(&coverage),
        "coverage {coverage:.3}, scatter / error {understated:.2}"
    );
    assert!(
        (3.0..=5.0).contains(&understated),
        "scatter / error {understated:.2}"
    );
}

#[test]
fn a_row_whose_peak_is_another_groups_identifies_nothing() {
    let f = family("BS3", "BS3-d4");
    let lib = library(1, &f, -3.0);
    let mut fx = fixture(&lib, -3.0);
    let mut owner = fx.rows[0].clone();
    owner.group = 1;
    fx.rows[0].lost_to = Some(1);
    fx.groups.push(fx.groups[0].clone());
    fx.rows.push(owner);
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let settings = settings(Some(f));
    let found = identifications(&input, 0, &settings, 2);
    assert_eq!(found.len(), 1, "only the row that keeps the peak");
    assert_eq!(found[0].row, 1);
    assert_eq!(
        found[0].ids,
        vec![
            Some(ChannelId { best: 1, n_csms: 1 }),
            Some(ChannelId { best: 0, n_csms: 1 })
        ],
        "both channels identify the row that keeps the peak"
    );
}

/// A peak of an elution group whose row lost its peak to another group identifies that
/// group's row only within the row's half-window of its apex: the light peak B at 90 s is on
/// the owner's light peak A at 80 s, but the heavy peak D of B's group, at 108 s on the light
/// channel's time, is 28 s from the owner's apex, outside its window (`ROW_WINDOW_S`), and
/// identifies no row.
#[test]
fn a_peak_of_a_lost_group_identifies_the_owner_row_only_within_its_window() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let at = |channel: usize, rt: f64, score: f64| Match {
        rt,
        score,
        channel,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![at(0, 80.0, 9.0), at(0, 90.0, 5.0), at(1, 105.0, 5.0)];
    let mut fx = fixture(&lib, -3.0);
    fx.rows[0].feature = Some(feature_at(80.0));
    for (p, rt) in fx.peaks.iter_mut().zip([80.0, 90.0, 108.0]) {
        p.rt = rt;
    }
    fx.groups[0].members = vec![0];
    fx.groups[0].peaks = vec![0];
    fx.groups.push(Group {
        members: vec![1],
        peaks: vec![1, 2],
        ..fx.groups[0].clone()
    });
    let mut lost = fx.rows[0].clone();
    lost.group = 1;
    lost.lost_to = Some(0);
    fx.rows.push(lost);
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let found = identifications(&input, 0, &settings(Some(f)), 2);
    assert_eq!(found.len(), 1, "only the row that keeps the peak");
    assert_eq!((found[0].row, found[0].t_ref), (0, 80.0));
    assert_eq!(
        found[0].ids,
        vec![Some(ChannelId { best: 0, n_csms: 2 }), None],
        "B identifies the owner's light channel; D, 28 s away, nothing"
    );
}

/// A peak of an elution group whose row lost its peak to another group identifies that
/// group's row only when it is that row's peak (`claims::same_peak`), not merely within the
/// row's half-window: the heavy peak D of B's group lies at 95 s on the light channel's time,
/// 15 s from the owner's apex at 80 s and within its window (`ROW_WINDOW_S`), but its feature
/// there, 85 s to 105 s, and the owner's, 70 s to 90 s, hold neither the other's apex, so D
/// identifies no row, while B, on the owner's peak, identifies its light channel.
#[test]
fn a_peak_of_a_lost_group_identifies_the_owner_row_only_on_its_peak() {
    let f = family("BS3", "BS3-d4");
    let mut lib = library(1, &f, -3.0);
    let at = |channel: usize, rt: f64, score: f64| Match {
        rt,
        score,
        channel,
        ..lib.matches[0].clone()
    };
    lib.matches = vec![at(0, 80.0, 9.0), at(0, 90.0, 5.0), at(1, 92.0, 5.0)];
    let mut fx = fixture(&lib, -3.0);
    fx.rows[0].feature = Some(feature_at(80.0));
    let heavy = ChannelShift {
        shift_s: -3.0,
        level: ShiftLevel::Run,
    };
    let placed = [
        (80.0, ChannelShift::NONE),
        (90.0, ChannelShift::NONE),
        (95.0, heavy),
    ];
    for (p, (rt, shift)) in fx.peaks.iter_mut().zip(placed) {
        p.rt = rt;
        p.shift = shift;
    }
    fx.groups[0].members = vec![0];
    fx.groups[0].peaks = vec![0];
    fx.groups.push(Group {
        members: vec![1],
        peaks: vec![1, 2],
        ..fx.groups[0].clone()
    });
    let mut lost = fx.rows[0].clone();
    lost.group = 1;
    lost.lost_to = Some(0);
    fx.rows.push(lost);
    let input = RowInputs {
        lib: &lib,
        matched: &fx.matched,
        peaks: &fx.peaks,
        groups: &fx.groups,
        rows: &fx.rows,
    };
    let found = identifications(&input, 0, &settings(Some(f)), 2);
    assert_eq!(found.len(), 1, "only the row that keeps the peak");
    assert_eq!((found[0].row, found[0].t_ref), (0, 80.0));
    assert_eq!(
        found[0].ids,
        vec![Some(ChannelId { best: 0, n_csms: 2 }), None],
        "B identifies the owner's light channel; D, in its window but off its peak, nothing"
    );
}

/// A heavy channel 15 s before the light one: further than `SHIFT_SEARCH_PEAK_SDS` peak
/// widths from 0, as the d4 channels of real runs can be.
const FAR_SHIFT_S: f64 = -15.0;
/// Runs of the search in `pooled_runs`.
const POOLED_RUNS: usize = 3;
/// Links identified in both channels in each of them: fewer than `MIN_SHIFT_PAIRS`, but not
/// over all runs.
const LINKS_PER_RUN: usize = 12;

/// `LINKS_PER_RUN` ions identified in both channels of each of `POOLED_RUNS` runs at H:L 1:2,
/// the heavy channel `FAR_SHIFT_S` from the light one, and each run's shifts after pooling.
fn pooled_runs(f: &Family) -> (Library, Vec<Ms1RunIndex>, Vec<Option<Shifts>>) {
    let mut lib = library(LINKS_PER_RUN, f, FAR_SHIFT_S);
    let first: Vec<Match> = lib.matches.clone();
    for r in 1..POOLED_RUNS {
        lib.matches.extend(first.iter().map(|m| Match {
            run: r,
            ..m.clone()
        }));
    }
    let settings = settings(Some(f.clone()));
    let runs: Vec<Ms1RunIndex> = (0..POOLED_RUNS)
        .map(|r| noisy_run(&lib, (0.5, FAR_SHIFT_S), 0.0, 1e3, r as u64 + 1))
        .collect();
    let mut shifts: Vec<Option<Shifts>> = runs
        .iter()
        .enumerate()
        .map(|(r, ms1)| {
            let ids: Vec<usize> = (0..lib.matches.len())
                .filter(|&i| lib.matches[i].run == r)
                .collect();
            let features: Vec<Measured> = vec![(None, None); lib.matches.len()];
            Some(learn_shifts(ms1, &lib, &ids, &features, SCALE, &settings))
        })
        .collect();
    for s in shifts.iter().flatten() {
        assert_eq!(
            s.pairs,
            vec![0, LINKS_PER_RUN],
            "every link has its own shift"
        );
        assert_eq!(s.level[1], ShiftLevel::None, "too few links in one run");
    }
    pool_shifts(&mut shifts);
    (lib, runs, shifts)
}

/// The library of run 0 of `pooled_runs`.
fn run0(f: &Family) -> Library {
    library(LINKS_PER_RUN, f, FAR_SHIFT_S)
}

/// The values of the rows of run 0 of `pooled_runs`, on its MS1 `ms1`, fitted with the run's
/// `shifts`.
fn pooled_values(
    ms1: &Ms1RunIndex,
    shifts: Shifts,
    f: &Family,
) -> Vec<(RowFit, Vec<ChannelValue>)> {
    let run0 = run0(f);
    let mut fx = fixture(&run0, FAR_SHIFT_S);
    fx.matched.shifts[0] = Some(shifts);
    record_shifts(&run0, &mut fx);
    fit_fixture(&run0, ms1, &fx, &settings(Some(f.clone())))
}

#[test]
fn a_run_with_too_few_links_takes_the_shift_pooled_over_every_run() {
    let f = family("BS3", "BS3-d4");
    let (_, _, shifts) = pooled_runs(&f);
    for (r, s) in shifts.iter().enumerate() {
        let Some(s) = s else {
            panic!("run {r}: no shifts");
        };
        assert_eq!(s.level[1], ShiftLevel::Pooled, "run {r}");
        assert_eq!(s.pooled[1], POOLED_RUNS * LINKS_PER_RUN, "run {r}");
        assert_eq!(s.links(1), POOLED_RUNS * LINKS_PER_RUN, "run {r}");
        assert!(
            (s.shift_s[1] - FAR_SHIFT_S).abs() < 0.3,
            "run {r}: {:+.3} s",
            s.shift_s[1]
        );
        assert_eq!(
            shifts_message(&f, s),
            format!(
                "channel RT shifts: DSS-d4 {:+.2} s pooled over all runs from 36 links identified \
                 in both channels (12 in this run, fewer than 20)",
                s.shift_s[1]
            )
        );
    }
}

#[test]
fn a_row_with_every_channel_identified_is_fitted_at_its_own_shift() {
    let f = family("BS3", "BS3-d4");
    let (_, runs, shifts) = pooled_runs(&f);
    let Some(s) = shifts[0].clone() else {
        panic!("no shifts");
    };
    let fitted = pooled_values(&runs[0], s.clone(), &f);
    let mut ratios = Vec::new();
    for (k, (fit, values)) in fitted.iter().enumerate() {
        assert_eq!(fit.shifts[0], None, "ion {k}: channel 1 has no shift");
        let Some(shift) = fit.shifts[1] else {
            panic!("ion {k}: no shift");
        };
        assert_eq!(shift.level, ShiftLevel::Ion, "ion {k}");
        assert_eq!(Some(shift.shift_s), s.ions[k].shift_s[1], "ion {k}");
        let Some((r, _)) = values[1].log2_ratio else {
            panic!("ion {k}: no ratio: {values:?}");
        };
        ratios.push(r);
    }
    let median = median_of(ratios);
    assert!((median + 1.0).abs() < 0.05, "median log2 {median:+.4}");
}

#[test]
fn a_pooled_shift_gives_an_unbiased_ratio_where_the_ion_gives_none() {
    let f = family("BS3", "BS3-d4");
    let (_, runs, shifts) = pooled_runs(&f);
    let Some(mut s) = shifts[0].clone() else {
        panic!("no shifts");
    };
    s.ions.clear();
    let fitted = pooled_values(&runs[0], s.clone(), &f);
    let mut ratios = Vec::new();
    for (k, (fit, values)) in fitted.iter().enumerate() {
        assert_eq!(
            fit.shifts[1],
            Some(ChannelShift {
                shift_s: s.shift_s[1],
                level: ShiftLevel::Pooled
            }),
            "ion {k}"
        );
        let Some((r, _)) = values[1].log2_ratio else {
            panic!("ion {k}: no ratio: {values:?}");
        };
        assert!(!values[1].ratio_withheld);
        ratios.push(r);
    }
    let median = median_of(ratios);
    assert!((median + 1.0).abs() < 0.05, "median log2 {median:+.4}");
}

/// A heavy channel this far from the light one, in seconds, overlaps it enough for a fit at a
/// shift of 0 to give both channels an amplitude.
const NEAR_SHIFT_S: f64 = -6.0;

/// Fitted at a shift of 0, a d4 channel 6 s from the light one reads a ratio far from the
/// truth, so a channel whose shift was learnt nowhere is written without one.
#[test]
fn a_deuterated_channel_without_a_learnt_shift_has_no_ratio() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let (lib, ms1) = labelled_run(LINKS_PER_RUN, &f, 0.5, NEAR_SHIFT_S);
    let mut fx = fixture(&lib, NEAR_SHIFT_S);
    fx.matched.shifts[0] = Some(Shifts {
        pairs: vec![0, LINKS_PER_RUN],
        pooled: vec![0, LINKS_PER_RUN],
        ..Shifts::none(2)
    });
    record_shifts(&lib, &mut fx);
    let mut unshifted = Vec::new();
    for (k, (fit, values)) in fit_fixture(&lib, &ms1, &fx, &settings).iter().enumerate() {
        assert_eq!(
            fit.shifts[1],
            Some(ChannelShift {
                shift_s: 0.0,
                level: ShiftLevel::None
            }),
            "ion {k}"
        );
        assert_eq!(values[1].log2_ratio, None, "ion {k}: {values:?}");
        assert_eq!(values[1].status, Some(ChannelStatus::Identified), "ion {k}");
        if !values[1].ratio_withheld {
            continue;
        }
        let mut learnt = fit.clone();
        learnt.shifts[1] = Some(ChannelShift {
            shift_s: 0.0,
            level: ShiftLevel::Run,
        });
        if let Some((r, _)) = channel_values(&fx.rows[k], &learnt, &settings)[1].log2_ratio {
            unshifted.push(r);
        }
    }
    assert!(
        unshifted.len() >= LINKS_PER_RUN / 2,
        "{} ratios",
        unshifted.len()
    );
    let median = median_of(unshifted);
    assert!(
        (median + 1.0).abs() > 0.5,
        "at a shift of 0 the ratio is biased: median log2 {median:+.4}"
    );
}

#[test]
fn a_row_without_a_fit_has_no_shift() {
    let f = family("BS3", "BS3-d4");
    let settings = settings(Some(f.clone()));
    let lib = library(3, &f, -3.0);
    let fx = fixture(&lib, -3.0);
    let empty = Ms1RunIndex::new(Vec::new());
    for (k, (fit, values)) in fit_fixture(&lib, &empty, &fx, &settings).iter().enumerate() {
        assert!(fit.fit.is_none(), "ion {k}: no signal, no fit");
        assert!(
            fit.ids.iter().all(Option::is_some),
            "ion {k}: {:?}",
            fit.ids
        );
        assert_eq!(fit.shifts, vec![None, None], "ion {k}");
        assert_eq!(
            values[1].status,
            Some(ChannelStatus::NotQuantifiable),
            "ion {k}"
        );
    }
}

#[path = "labelled_own_shift.rs"]
mod own_shift;
