//! Tests of the cross-link MS1 measurement: the elution width of a run, what follows from it,
//! and the decoy each spot competes with.

use model::mass::ISOTOPE;
use model::Tolerance;
use quant::ms1::Ms1Scan;

use quant::label::ChannelEnvelope;

use super::super::library::{ChannelIon, Ion, Pair};
use super::super::{feature_score, passes, score_rows};
use super::*;

const ENVELOPE: [f64; 5] = [0.15, 0.30, 0.28, 0.17, 0.10];
const MONO: f64 = 845.4321;
const CHARGE: u8 = 4;
const STEP_S: f64 = 0.5;
const PEAK_SD_S: f64 = 4.0;

fn settings() -> Settings {
    Settings {
        params: LfqParams {
            tol: Tolerance::Ppm(10.0),
            ..LfqParams::default()
        },
        rt_window_s: None,
        xl_fdr: 0.01,
        transfer_fdr: 0.05,
        mbr: true,
        sample_of: Vec::new(),
        family: None,
    }
}

fn library() -> Library {
    Library {
        pairs: vec![Pair {
            key: "DSS|AKA|GKG".into(),
            linker: "DSS".into(),
        }],
        ions: vec![Ion {
            pair: 0,
            charge: CHARGE,
            mono_mz: MONO,
            envelope: ENVELOPE.to_vec(),
            isotope_share: 0.9,
            channels: Vec::new(),
        }],
        ..Library::default()
    }
}

/// The scans of a run of 600 s with the ion eluting at each of `apexes`.
fn scans(apexes: &[f64]) -> Vec<Ms1Scan> {
    (0..(600.0 / STEP_S) as usize)
        .map(|i| {
            let rt = i as f64 * STEP_S;
            let g: f64 = apexes
                .iter()
                .map(|apex| (-0.5 * ((rt - apex) / PEAK_SD_S).powi(2)).exp())
                .sum();
            let peaks = ENVELOPE
                .iter()
                .enumerate()
                .map(|(k, share)| {
                    let mz = MONO + k as f64 * ISOTOPE / f64::from(CHARGE);
                    (mz, (1e6 * share * g) as f32)
                })
                .filter(|p| p.1 > 1.0)
                .collect();
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect()
}

/// A run of `scans(apexes)`.
fn run(apexes: &[f64]) -> Ms1RunIndex {
    Ms1RunIndex::new(scans(apexes))
}

fn spot(evidence: Evidence, ion: usize, run: usize, rt: f64) -> Spot {
    Spot {
        ion,
        run,
        evidence,
        rt,
        sd_s: 0.0,
        window_s: 0.0,
        voltage: None,
    }
}

/// The synthetic runs record every isotope above an intensity of one.
const DETECTION: Detection = Detection {
    floor: 0.0,
    threshold: 1.0,
    noise: 1.0,
    dropout: 0.0,
};

const SCALE: PeakScale = PeakScale {
    sd_s: PEAK_SD_S,
    step_s: STEP_S,
    detection: DETECTION,
};

/// The envelope of a heavy cross-link, whose last isotopes are a few percent of the largest.
const WIDE: [f64; 8] = [0.04, 0.15, 0.30, 0.28, 0.17, 0.05, 0.01, 0.003];
/// The lowest intensity the scans of `censored_run` record.
const CUT: f32 = 1000.0;

/// A run of 600 s with the ion of envelope `WIDE` eluting at each of `apexes`, among other
/// ions at the intensity `CUT`, below which nothing is recorded.
fn censored_run(apexes: &[f64]) -> Ms1RunIndex {
    let scans = (0..(600.0 / STEP_S) as usize)
        .map(|i| {
            let rt = i as f64 * STEP_S;
            let g: f64 = apexes
                .iter()
                .map(|apex| (-0.5 * ((rt - apex) / PEAK_SD_S).powi(2)).exp())
                .sum();
            let mut peaks: Vec<(f64, f32)> = (0..40).map(|j| (300.0 + f64::from(j), CUT)).collect();
            peaks.extend(WIDE.iter().enumerate().filter_map(|(k, share)| {
                let mz = MONO + k as f64 * ISOTOPE / f64::from(CHARGE);
                let v = (1e6 * share * g) as f32;
                (v >= CUT).then_some((mz, v))
            }));
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    Ms1RunIndex::new(scans)
}

/// `targets` of spectra without a FAIMS voltage.
fn unvoltaged(targets: &[LfqTarget]) -> Vec<(Option<f32>, LfqTarget)> {
    targets.iter().map(|t| (None, t.clone())).collect()
}

/// The peak scale of a run from its own matches alone.
fn peak_scale(ms1: &Ms1RunIndex, targets: &[LfqTarget], settings: &Settings) -> Option<PeakScale> {
    run_shape(ms1, &unvoltaged(targets), settings)?.scale(None)
}

#[test]
fn the_peak_scale_of_a_run_is_the_width_of_its_elution_peaks_and_its_detection_curve() {
    let apexes: Vec<f64> = (0..8).map(|k| 40.0 + 70.0 * f64::from(k)).collect();
    let ms1 = censored_run(&apexes);
    let mut targets: Vec<LfqTarget> = apexes
        .iter()
        .map(|&a| target_of(MONO, CHARGE, &WIDE, 1.0, a + 3.0))
        .collect();
    let scale = peak_scale(&ms1, &targets, &settings()).expect("scale");
    assert!(
        (scale.sd_s - PEAK_SD_S).abs() / PEAK_SD_S < 0.05,
        "{scale:?}"
    );
    assert!((scale.step_s - STEP_S).abs() < 1e-9);
    let d = scale.detection;
    assert!(
        (d.threshold - 1.0).abs() < 0.15 && d.noise < 0.2 && d.floor < 0.05,
        "{d:?}"
    );
    assert_eq!(
        peak_scale(&ms1, &targets[..1], &settings()),
        None,
        "too few isotopes near the limit"
    );
    targets.clear();
    assert_eq!(peak_scale(&ms1, &targets, &settings()), None);
    let without_censoring = run(&[100.0, 300.0]);
    let narrow = [target_of(MONO, CHARGE, &ENVELOPE, 1.0, 97.0)];
    assert_eq!(peak_scale(&without_censoring, &narrow, &settings()), None);
}

#[test]
fn a_run_with_too_few_matches_takes_the_scale_of_all_runs_together() {
    let apexes: Vec<f64> = (0..8).map(|k| 40.0 + 70.0 * f64::from(k)).collect();
    let targets: Vec<LfqTarget> = apexes
        .iter()
        .map(|&a| target_of(MONO, CHARGE, &WIDE, 1.0, a + 3.0))
        .collect();
    let rich =
        run_shape(&censored_run(&apexes), &unvoltaged(&targets), &settings()).expect("shape");
    let poor_run = censored_run(&apexes[..1]);
    let poor = run_shape(&poor_run, &unvoltaged(&targets[..1]), &settings()).expect("shape");
    assert!(poor.sd_s.is_some() && poor.counts.fit().is_none());
    assert_eq!(poor.scale(None), None, "too few isotopes near the limit");
    let together = pooled([&rich, &poor].into_iter());
    let scale = poor.scale(Some(&together)).expect("scale");
    assert_eq!(
        scale.sd_s,
        poor.sd_s.expect("own width"),
        "its own width is kept"
    );
    assert_eq!(Some(scale.detection), together.detection);
    let own = rich.scale(None).expect("scale");
    assert_eq!(
        rich.scale(Some(&together)),
        Some(own),
        "a run that has its own keeps it"
    );
    let empty = pooled(std::iter::empty());
    assert!(empty.sd_s.is_none() && empty.detection.is_none());
    assert_eq!(poor.scale(Some(&empty)), None);
}

#[test]
fn the_smoothing_and_the_climb_follow_the_peak_width() {
    let scale = PeakScale {
        sd_s: 6.0,
        step_s: 0.4,
        detection: DETECTION,
    };
    let p = params_at(&settings(), scale, 50.0);
    assert_eq!(p.rt_window_s, 50.0);
    assert_eq!(p.gaussian_width_s, Some(8.0 * 0.5 * 6.0));
    assert_eq!(p.max_apex_climb, 15);
    let given = Settings {
        params: LfqParams {
            gaussian_width_s: Some(12.0),
            ..settings().params
        },
        ..settings()
    };
    assert_eq!(params_at(&given, scale, 50.0).gaussian_width_s, Some(12.0));
}

#[test]
fn a_match_is_looked_for_within_a_peak_width_of_its_spectrum() {
    let scale = PeakScale {
        sd_s: 5.0,
        step_s: 0.5,
        detection: DETECTION,
    };
    let (sd, window) = match_prior(&settings(), scale);
    assert!((sd - FWHM_PER_SD * 5.0).abs() < 1e-12);
    assert!((window - (4.0 * sd + 4.0 * 5.0)).abs() < 1e-9);
    let given = Settings {
        rt_window_s: Some(33.0),
        ..settings()
    };
    assert_eq!(match_prior(&given, scale), (sd, 33.0));
}

#[test]
fn a_transfer_is_looked_for_within_the_prediction_error_and_a_peak_width() {
    let scale = PeakScale {
        sd_s: 3.0,
        step_s: 0.5,
        detection: DETECTION,
    };
    let t = Transfer {
        group: 5,
        ion: 7,
        run: 2,
        rt: 1234.0,
        sd_s: 4.0,
        donor: 0,
    };
    let s = transfer_spot(&t, None, scale);
    assert_eq!((s.ion, s.run, s.evidence), (7, 2, Evidence::Transferred));
    assert_eq!(s.rt, 1234.0);
    assert!((s.sd_s - 5.0).abs() < 1e-12);
    assert!((s.window_s - (4.0 * 5.0 + 4.0 * 3.0)).abs() < 1e-9);
    let exact = transfer_spot(&Transfer { sd_s: 0.0, ..t }, None, scale);
    assert!(
        (exact.sd_s - 3.0).abs() < 1e-12,
        "the apex of another charge in the run"
    );
}

#[test]
fn a_spot_competes_with_the_same_envelope_at_a_shifted_mass_and_the_same_time() {
    for evidence in [Evidence::Identified, Evidence::Transferred] {
        for ion in 0..20 {
            let s = spot(evidence, ion, 3, 3000.0);
            let all = probes(
                s.ion as u32,
                s.run as u16,
                MONO,
                CHARGE,
                s.rt,
                5.0,
                4.0,
                (0.0, 6000.0),
            );
            let decoy = decoy_of(&all).expect("decoy");
            assert!(matches!(decoy.kind, Hypothesis::MassShiftDecoy(_)));
            assert_eq!(decoy.t_hat, 3000.0);
            assert!((decoy.mz - MONO).abs() > 1.0);
        }
    }
    assert_eq!(decoy_of(&[]), None);
}

#[test]
fn a_spot_is_measured_at_its_peak_and_its_decoy_finds_nothing() {
    let ms1 = run(&[100.0]);
    let lib = library();
    let s = settings();
    let (sd, window) = match_prior(&s, SCALE);
    let mut id = spot(Evidence::Identified, 0, 0, 94.0);
    (id.sd_s, id.window_s) = (sd, window);
    let (feature, decoy) = measure_spot(&ms1, &lib, &id, 0, &s, SCALE);
    let feature = feature.expect("feature");
    assert!((feature.apex_rt - 100.0).abs() <= 1.0, "{feature:?}");
    assert!(feature.cosine > 0.999);
    let expected = 1e6 * PEAK_SD_S * (2.0 * std::f64::consts::PI).sqrt() / 0.9;
    assert!(
        (feature.area - expected).abs() / expected < 0.03,
        "{} vs {expected}",
        feature.area
    );
    assert_eq!(decoy, None);
    let far = transfer_spot(
        &Transfer {
            group: 0,
            ion: 0,
            run: 0,
            rt: 400.0,
            sd_s: 3.0,
            donor: 0,
        },
        None,
        SCALE,
    );
    assert_eq!(measure_spot(&ms1, &lib, &far, 0, &s, SCALE), (None, None));
}

#[test]
fn a_spot_is_measured_in_the_scans_of_its_faims_voltage() {
    let interleaved: Vec<Ms1Scan> = scans(&[100.0])
        .into_iter()
        .flat_map(|mut scan| {
            scan.faims_cv = Some(-45.0);
            let other = Ms1Scan {
                rt: scan.rt + 0.5 * STEP_S,
                peaks: (0..40).map(|j| (300.0 + f64::from(j), CUT)).collect(),
                faims_cv: Some(-60.0),
                ..Ms1Scan::default()
            };
            [scan, other]
        })
        .collect();
    let lib = library();
    let s = settings();
    let (sd, window) = match_prior(&s, SCALE);
    let mut id = spot(Evidence::Identified, 0, 0, 94.0);
    (id.sd_s, id.window_s, id.voltage) = (sd, window, Some(-45.0));
    let expected = 1e6 * PEAK_SD_S * (2.0 * std::f64::consts::PI).sqrt() / 0.9;

    let together = Ms1RunIndex::new(interleaved.clone());
    let area = measure_spot(&together, &lib, &id, 0, &s, SCALE)
        .0
        .map_or(0.0, |f| f.area);
    assert!(
        area < 0.9 * expected,
        "the scans of the other voltage hold no signal of the ion: {area} vs {expected}"
    );

    let split = Voltages::of(Ms1RunIndex::new(interleaved));
    let feature = measure_spot(&split, &lib, &id, 0, &s, SCALE)
        .0
        .expect("feature");
    assert!((feature.apex_rt - 100.0).abs() <= 1.0, "{feature:?}");
    assert!(
        (feature.area - expected).abs() / expected < 0.03,
        "{} vs {expected}",
        feature.area
    );

    id.voltage = Some(-60.0);
    assert_eq!(measure_spot(&split, &lib, &id, 0, &s, SCALE).0, None);
    id.voltage = Some(-75.0);
    assert_eq!(
        measure_spot(&split, &lib, &id, 0, &s, SCALE),
        (None, None),
        "the run has no scans at this voltage"
    );
}

#[test]
fn a_spot_is_measured_with_the_values_of_its_own_channel() {
    let ms1 = run(&[100.0]);
    let mut lib = library();
    let channel = |mono_mz: f64| ChannelIon {
        mono_mz,
        envelope: ENVELOPE.to_vec(),
        isotope_share: 0.9,
        model: ChannelEnvelope::spanning(&ENVELOPE, 0, 1.0, 0, 1.0),
    };
    let elsewhere = MONO - 3.1;
    lib.ions[0].mono_mz = elsewhere;
    lib.ions[0].channels = vec![channel(elsewhere), channel(MONO)];
    let s = settings();
    let (sd, window) = match_prior(&s, SCALE);
    let mut id = spot(Evidence::Identified, 0, 0, 94.0);
    (id.sd_s, id.window_s) = (sd, window);
    let heavy = measure_spot(&ms1, &lib, &id, 1, &s, SCALE)
        .0
        .expect("the feature of the channel at the ion's m/z");
    assert!((heavy.apex_rt - 100.0).abs() <= 1.0, "{heavy:?}");
    assert_eq!(measure_spot(&ms1, &lib, &id, 0, &s, SCALE).0, None);
    let traced = lib.traced(0, 1);
    assert_eq!((traced.mono_mz, traced.charge), (MONO, CHARGE));
}

#[test]
fn a_run_measured_with_a_deuterated_family_learns_its_channel_shifts() {
    use super::super::labelled::tests::{family, labelled_run, settings, SCALE};
    use quant::label::MIN_SHIFT_PAIRS;
    let f = family("BS3", "BS3-d4");
    let (lib, ms1) = labelled_run(25, &f, 1.0, -3.0);
    let ids: Vec<usize> = (0..lib.matches.len()).collect();
    let n = ids.len();
    let empty = || Matched {
        spots: lib
            .matches
            .iter()
            .map(|m| spot(Evidence::Identified, m.ion, m.run, m.rt))
            .collect(),
        features: vec![(None, None); n],
        apex_to_limit: vec![None; n],
        apex_to_threshold: vec![None; n],
        linear: vec![BTreeMap::new()],
        scales: vec![None],
        shifts: vec![None],
    };
    let mut labelled = empty();
    let with_family = settings(Some(f));
    measure_run(
        &mut labelled,
        &lib,
        (0, &ids, &[]),
        &ms1,
        &with_family,
        SCALE,
    );
    let Some(shifts) = labelled.shifts[0].as_ref() else {
        panic!("no channel RT shifts with a family");
    };
    assert!(shifts.pairs[1] >= MIN_SHIFT_PAIRS, "{shifts:?}");
    assert!((shifts.shift_s[1] + 3.0).abs() < 0.3, "{shifts:?}");
    let mut label_free = empty();
    measure_run(
        &mut label_free,
        &lib,
        (0, &ids, &[]),
        &ms1,
        &settings(None),
        SCALE,
    );
    assert_eq!(label_free.shifts[0], None);
    assert_eq!(label_free.features, labelled.features);
}

#[test]
fn two_matches_along_one_peak_give_the_same_feature() {
    let ms1 = run(&[100.0]);
    let lib = library();
    let s = settings();
    let (sd, window) = match_prior(&s, SCALE);
    let at = |rt: f64| {
        let mut id = spot(Evidence::Identified, 0, 0, rt);
        (id.sd_s, id.window_s) = (sd, window);
        measure_spot(&ms1, &lib, &id, 0, &s, SCALE)
            .0
            .expect("feature")
    };
    let (early, late) = (at(95.0), at(106.0));
    assert_eq!(early.apex_rt, late.apex_rt);
    assert!((early.area - late.area).abs() / early.area < 1e-6);
}

#[test]
fn a_linear_anchor_enters_with_the_apex_of_its_largest_feature() {
    let ms1 = run(&[100.0]);
    let anchor = |rts: &[f64], mono_mz: f64| LinearAnchor {
        key: (1, CHARGE),
        rts: rts.iter().map(|&rt| (rt, None)).collect(),
        mono_mz,
        charge: CHARGE,
        envelope: ENVELOPE.to_vec(),
    };
    let apex = linear_apex(&ms1, &anchor(&[105.0], MONO), &settings(), SCALE).expect("apex");
    assert!((apex - 100.0).abs() <= 1.0, "{apex}");
    assert_eq!(
        linear_apex(&ms1, &anchor(&[105.0], MONO + 3.0), &settings(), SCALE),
        None
    );
    assert_eq!(
        linear_apex(&ms1, &anchor(&[], MONO), &settings(), SCALE),
        None
    );
}

#[test]
fn a_linear_anchor_matched_on_a_tail_and_at_its_peak_is_anchored_at_the_peak() {
    let scans = (0..(1200.0 / STEP_S) as usize)
        .map(|i| {
            let rt = i as f64 * STEP_S;
            let main = (-0.5 * ((rt - 300.0) / PEAK_SD_S).powi(2)).exp();
            let late = 0.02 * (-0.5 * ((rt - 700.0) / PEAK_SD_S).powi(2)).exp();
            let peaks = ENVELOPE
                .iter()
                .enumerate()
                .map(|(k, share)| {
                    let mz = MONO + k as f64 * ISOTOPE / f64::from(CHARGE);
                    (mz, (1e7 * share * (main + late)) as f32)
                })
                .filter(|p| p.1 > 1.0)
                .collect();
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    let ms1 = Ms1RunIndex::new(scans);
    let anchor = LinearAnchor {
        key: (1, CHARGE),
        rts: vec![(703.0, None), (296.0, None)],
        mono_mz: MONO,
        charge: CHARGE,
        envelope: ENVELOPE.to_vec(),
    };
    let apex = linear_apex(&ms1, &anchor, &settings(), SCALE).expect("apex");
    assert!(
        (apex - 300.0).abs() <= 1.0,
        "the best match is on the late feature: {apex}"
    );
}

#[test]
fn the_area_of_a_unit_gaussian_is_its_integral_over_the_bounds() {
    let whole = gaussian_area(4.0, -40.0, 40.0);
    assert!(
        (whole - 4.0 * (2.0 * std::f64::consts::PI).sqrt()).abs() < 1e-6,
        "{whole}"
    );
    let half = gaussian_area(4.0, 0.0, 40.0);
    assert!((half - whole / 2.0).abs() < 1e-6);
}

#[test]
fn a_feature_at_the_detection_threshold_reads_one() {
    let ms1 = censored_run(&[100.0]);
    let ion = Traced {
        mono_mz: MONO,
        charge: CHARGE,
        envelope: &WIDE,
        isotope_share: 0.9,
    };
    let scale = PeakScale {
        sd_s: PEAK_SD_S,
        step_s: STEP_S,
        detection: Detection {
            floor: 0.1,
            threshold: 2.5,
            noise: 0.8,
            dropout: 0.0,
        },
    };
    let reach = 2.354_820_045 * PEAK_SD_S;
    let unit = gaussian_area(PEAK_SD_S, -reach, reach);
    let top = WIDE.iter().copied().fold(0.0f64, f64::max);
    let at_threshold = 2.5 * f64::from(CUT) * unit / (0.9 * top);
    let feature = |area: f64| FeatureQuant {
        apex_rt: 100.0,
        rt_start: 100.0 - reach,
        rt_stop: 100.0 + reach,
        area,
        apex_intensity: 0.0,
        isotope_areas: Vec::new(),
        cosine: 1.0,
        n_isotopes_found: 0,
        rt_delta_s: 0.0,
        n_scans: 0,
    };
    let one = apex_to_threshold(&ms1, &ion, &feature(at_threshold), scale).expect("ratio");
    assert!((one - 1.0).abs() < 1e-6, "{one}");
    let half = apex_to_threshold(&ms1, &ion, &feature(at_threshold / 2.0), scale).expect("ratio");
    assert!((half - 0.5).abs() < 1e-6, "{half}");
}

#[test]
fn the_zigzag_envelope_takes_the_isotopes_from_both_ends() {
    assert_eq!(
        zigzag(&[1.0, 2.0, 3.0, 4.0, 5.0]),
        vec![1.0, 5.0, 2.0, 4.0, 3.0]
    );
    assert_eq!(zigzag(&[1.0, 2.0, 3.0, 4.0]), vec![1.0, 4.0, 2.0, 3.0]);
    assert_eq!(
        zigzag(&[1.0, 2.0]),
        vec![1.0, 2.0],
        "too few isotopes to reorder"
    );
    assert!(zigzag(&[]).is_empty());
}

/// The isotope pattern of an unrelated ion of the transfers' charge: shaped like a peptide's,
/// and not the transfers' own.
const UNRELATED: [f64; 5] = [0.20, 0.32, 0.25, 0.15, 0.08];

/// `n` absent ions, transferred into a run that holds none of them. Ion `i` is looked for at
/// m/z `MONO + 4 i` around `40 + 12 i` s. Every fourth one has an unrelated ion at its own
/// m/z and at the m/z of its shifted-mass decoy, every fourth one at its own m/z only, every
/// fourth one at the decoy's m/z only, and every fourth one nothing: an unrelated ion is as
/// likely at a transfer's m/z as at a random one.
fn absent_transfers(n: usize) -> (Ms1RunIndex, Library, Vec<Spot>) {
    let s = settings();
    let ions: Vec<Ion> = (0..n)
        .map(|i| Ion {
            pair: 0,
            charge: CHARGE,
            mono_mz: MONO + 4.0 * i as f64,
            envelope: ENVELOPE.to_vec(),
            isotope_share: 0.9,
            channels: Vec::new(),
        })
        .collect();
    let mut clusters: Vec<(f64, f64)> = Vec::new();
    let mut spots = Vec::new();
    for (i, ion) in ions.iter().enumerate() {
        let rt = 40.0 + 12.0 * i as f64;
        let mut transfer = spot(Evidence::Transferred, i, 0, rt);
        (transfer.sd_s, transfer.window_s) = match_prior(&s, SCALE);
        let shifted_mz = probes(
            i as u32,
            0,
            ion.mono_mz,
            CHARGE,
            rt,
            transfer.sd_s,
            PEAK_SD_S,
            (0.0, 1e4),
        )
        .into_iter()
        .find(|p| matches!(p.kind, Hypothesis::MassShiftDecoy(_)))
        .expect("decoy")
        .mz;
        if i % 4 < 2 {
            clusters.push((ion.mono_mz, rt));
        }
        if i % 4 == 0 || i % 4 == 2 {
            clusters.push((shifted_mz, rt));
        }
        spots.push(transfer);
    }
    let end_s = 40.0 + 12.0 * n as f64 + 60.0;
    let scans = (0..(end_s / STEP_S) as usize)
        .map(|k| {
            let t = k as f64 * STEP_S;
            let mut peaks: Vec<(f64, f32)> = clusters
                .iter()
                .flat_map(|&(mz, apex)| {
                    let g = (-0.5 * ((t - apex) / PEAK_SD_S).powi(2)).exp();
                    UNRELATED.iter().enumerate().map(move |(j, share)| {
                        (
                            mz + j as f64 * ISOTOPE / f64::from(CHARGE),
                            (1e6 * share * g) as f32,
                        )
                    })
                })
                .filter(|p| p.1 > 1.0)
                .collect();
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt: t,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    let lib = Library { ions, ..library() };
    (Ms1RunIndex::new(scans), lib, spots)
}

#[test]
fn an_unrelated_ion_at_the_transfer_mz_is_no_transfer() {
    let n = 40;
    let (ms1, lib, spots) = absent_transfers(n);
    let s = settings();
    let mut rows: Vec<Row> = spots
        .iter()
        .map(|spot| {
            let (feature, decoy) = measure_spot(&ms1, &lib, spot, 0, &s, SCALE);
            Row {
                group: 0,
                spot: spot.clone(),
                scan: 0,
                csm_score: f64::NAN,
                n_csms: 0,
                feature,
                shift_s: 0.0,
                channel: 0,
                decoy,
                score: None,
                q: None,
                lost_to: None,
                apex_to_limit: None,
                apex_to_threshold: None,
            }
        })
        .collect();
    let at_own = rows.iter().filter(|r| r.feature.is_some()).count();
    assert_eq!(
        at_own,
        n / 2,
        "the unrelated ions at the transfers' own m/z are measured"
    );
    let fits = |r: &Row| r.feature.as_ref().is_some_and(|f| s.fits(f));
    assert!(
        rows.iter().filter(|r| fits(r)).count() >= n / 4,
        "and their pattern fits"
    );
    let pattern_only = rows.iter().filter(|r| r.spot.ion % 4 == 1).all(|r| {
        let reordered = LfqTarget {
            envelope: zigzag(&ENVELOPE),
            ..target_of(MONO, CHARGE, &ENVELOPE, 0.9, r.spot.rt)
        };
        let probe = Probe {
            kind: Hypothesis::Target,
            mz: lib.ions[r.spot.ion].mono_mz,
            t_hat: r.spot.rt,
            s: r.spot.sd_s,
            w_prior: PEAK_SD_S,
        };
        let decoy = feature_at(&ms1, &reordered, &probe, &s, SCALE, r.spot.window_s);
        decoy.map_or(0.0, |d| d.cosine) < r.feature.as_ref().map_or(0.0, |f| f.cosine)
    });
    assert!(
        pattern_only,
        "the reordered envelope alone loses to an unrelated ion's pattern"
    );
    score_rows(&mut rows, &s);
    let accepted = rows.iter().filter(|r| passes(r, &s)).count();
    assert_eq!(
        accepted,
        0,
        "{:?}",
        rows.iter().map(|r| r.q).collect::<Vec<_>>()
    );
}

/// A run of `n` transfers, the even ones present and the odd ones absent. A present ion elutes
/// at its m/z and predicted time with its own envelope; an absent one has an unrelated ion at
/// its own m/z, at its decoy's, at both or at neither, as in `absent_transfers`, eluting half a
/// to two and a half prior widths from the predicted time. The heights of both are spread over
/// three orders of magnitude. Every scan also holds noise centroids at random m/z.
fn mixed_transfers(n: usize) -> (Ms1RunIndex, Library, Vec<Spot>, Vec<bool>) {
    const NOISE_PER_SCAN: usize = 30;
    let s = settings();
    let ions: Vec<Ion> = (0..n)
        .map(|i| Ion {
            pair: 0,
            charge: CHARGE,
            mono_mz: MONO + 4.0 * i as f64,
            envelope: ENVELOPE.to_vec(),
            isotope_share: 0.9,
            channels: Vec::new(),
        })
        .collect();
    let mut clusters: Vec<(f64, f64, f64, &[f64])> = Vec::new();
    let mut spots = Vec::new();
    let mut present = Vec::new();
    for (i, ion) in ions.iter().enumerate() {
        let rt = 40.0 + 12.0 * i as f64;
        let mut transfer = spot(Evidence::Transferred, i, 0, rt);
        (transfer.sd_s, transfer.window_s) = match_prior(&s, SCALE);
        let shifted_mz = probes(
            i as u32,
            0,
            ion.mono_mz,
            CHARGE,
            rt,
            transfer.sd_s,
            PEAK_SD_S,
            (0.0, 1e4),
        )
        .into_iter()
        .find(|p| matches!(p.kind, Hypothesis::MassShiftDecoy(_)))
        .map_or(ion.mono_mz, |p| p.mz);
        let is_present = i % 2 == 0;
        let height = 10f64.powf(3.0 + 3.0 * ((i / 2) * 37 % (n / 2)) as f64 / (n / 2) as f64);
        if is_present {
            clusters.push((ion.mono_mz, rt, height, &ENVELOPE));
        } else {
            let k = (i / 2) % 4;
            let side = if (i / 8) % 2 == 0 { 1.0 } else { -1.0 };
            let offset = side * transfer.sd_s * (0.5 + 2.0 * ((i / 2) * 13 % 20) as f64 / 20.0);
            if k < 2 {
                clusters.push((ion.mono_mz, rt + offset, height, &UNRELATED));
            }
            if k == 0 || k == 2 {
                clusters.push((shifted_mz, rt + offset, height, &UNRELATED));
            }
        }
        spots.push(transfer);
        present.push(is_present);
    }
    let span_mz = 4.0 * n as f64 + 10.0;
    let end_s = 40.0 + 12.0 * n as f64 + 60.0;
    let mut state = 7u64;
    let scans = (0..(end_s / STEP_S) as usize)
        .map(|k| {
            let t = k as f64 * STEP_S;
            let mut peaks: Vec<(f64, f32)> = clusters
                .iter()
                .flat_map(|&(mz, apex, height, shares)| {
                    let g = (-0.5 * ((t - apex) / PEAK_SD_S).powi(2)).exp();
                    shares.iter().enumerate().map(move |(j, share)| {
                        (
                            mz + j as f64 * ISOTOPE / f64::from(CHARGE),
                            (height * share * g) as f32,
                        )
                    })
                })
                .filter(|p| p.1 > 1.0)
                .collect();
            for _ in 0..NOISE_PER_SCAN {
                let u =
                    (model::hash::splitmix64_next(&mut state) >> 11) as f64 / (1u64 << 53) as f64;
                let v =
                    (model::hash::splitmix64_next(&mut state) >> 11) as f64 / (1u64 << 53) as f64;
                peaks.push((MONO - 5.0 + u * span_mz, (300.0 + 1200.0 * v) as f32));
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt: t,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    let lib = Library { ions, ..library() };
    (Ms1RunIndex::new(scans), lib, spots, present)
}

/// In a run where a quarter of the transfers are absent ions with an unrelated ion at their m/z,
/// the share of absent ions among the transfers accepted at any q-value stays below it: the
/// competition against the stronger of two decoys is conservative, not anti-conservative.
#[test]
fn the_accepted_transfers_of_a_mixed_run_hold_the_transfer_fdr() {
    let n = 160;
    let (ms1, lib, spots, present) = mixed_transfers(n);
    let s = settings();
    let mut rows: Vec<Row> = spots
        .iter()
        .map(|spot| {
            let (feature, decoy) = measure_spot(&ms1, &lib, spot, 0, &s, SCALE);
            Row {
                group: 0,
                spot: spot.clone(),
                scan: 0,
                csm_score: f64::NAN,
                n_csms: 0,
                feature,
                shift_s: 0.0,
                channel: 0,
                decoy,
                score: None,
                q: None,
                lost_to: None,
                apex_to_limit: None,
                apex_to_threshold: None,
            }
        })
        .collect();
    score_rows(&mut rows, &s);
    let mut most = 0;
    for limit in [0.05, 0.1, 0.2, 0.3, 0.5, 1.0] {
        let accepted: Vec<usize> = (0..n)
            .filter(|&i| rows[i].feature.is_some() && rows[i].q.is_some_and(|q| q <= limit))
            .collect();
        let false_accepted = accepted.iter().filter(|&&i| !present[i]).count();
        assert!(
            false_accepted as f64 <= limit * accepted.len() as f64,
            "at q <= {limit}: {false_accepted} of {} accepted are absent",
            accepted.len()
        );
        most = most.max(accepted.len() - false_accepted);
    }
    assert!(most >= n / 4, "{most} present ions accepted at some q");
}

/// The measured transfers of the mixed run split by presence into two runs: run 0 receives
/// the present ions, run 1 only absent ones.
fn split_transfers(n: usize, s: &Settings) -> Vec<Row> {
    let (ms1, lib, spots, present) = mixed_transfers(n);
    spots
        .iter()
        .zip(&present)
        .map(|(spot, &is_present)| {
            let (feature, decoy) = measure_spot(&ms1, &lib, spot, 0, s, SCALE);
            Row {
                group: 0,
                spot: Spot {
                    run: usize::from(!is_present),
                    ..spot.clone()
                },
                scan: 0,
                csm_score: f64::NAN,
                n_csms: 0,
                feature,
                shift_s: 0.0,
                channel: 0,
                decoy,
                score: None,
                q: None,
                lost_to: None,
                apex_to_limit: None,
                apex_to_threshold: None,
            }
        })
        .collect()
}

/// Two runs of one sample (an SDRF source name) compete together: their q-values are those of
/// one competition over the transfers of both, and a sample of its own keeps a run apart.
#[test]
fn the_runs_of_one_sample_compete_for_their_transfers_together() {
    let n = 160;
    let together = Settings {
        sample_of: vec![0, 0],
        ..settings()
    };
    let mut rows = split_transfers(n, &together);
    score_rows(&mut rows, &together);
    let max_apex = rows
        .iter()
        .flat_map(|r| [r.feature.as_ref(), r.decoy.as_ref()])
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    let pairs: Vec<quant::tdc::Pair> = rows
        .iter()
        .map(|r| {
            let score = |f: &Option<FeatureQuant>| {
                f.as_ref()
                    .and_then(|f| feature_score(f, &r.spot, max_apex, &together))
            };
            quant::tdc::Pair {
                target: score(&r.feature),
                decoy: score(&r.decoy),
            }
        })
        .collect();
    let q: Vec<Option<f64>> = rows.iter().map(|r| r.q).collect();
    assert_eq!(q, quant::tdc::picked_qvalues(&pairs));
    let apart = Settings {
        sample_of: vec![0, 1],
        ..settings()
    };
    let mut by_sample = split_transfers(n, &apart);
    score_rows(&mut by_sample, &apart);
    let mut by_run = split_transfers(n, &settings());
    score_rows(&mut by_run, &settings());
    assert_eq!(
        by_sample.iter().map(|r| r.q).collect::<Vec<_>>(),
        by_run.iter().map(|r| r.q).collect::<Vec<_>>(),
        "a sample of one run competes as the run alone"
    );
}

/// The transfers of the mixed run split by presence into two runs: run 0 receives the present
/// ions, run 1 only absent ones, as a run of another sample would. Each run's competition is
/// its own: the q-values of each run are those of a competition of its pairs alone, so run 1
/// does not hide the transfers of run 0, and the absent ions of run 1 are not accepted at 5 %.
#[test]
fn a_run_of_absent_transfers_does_not_hide_the_transfers_of_another() {
    let n = 160;
    let s = settings();
    let mut rows = split_transfers(n, &s);
    score_rows(&mut rows, &s);
    let accepted = |run: usize, limit: f64| {
        rows.iter()
            .filter(|r| r.spot.run == run && r.feature.is_some() && r.q.is_some_and(|q| q <= limit))
            .count()
    };
    assert!(
        accepted(0, 0.05) >= n / 4,
        "{} present ions accepted at q <= 0.05",
        accepted(0, 0.05)
    );
    assert_eq!(accepted(1, 0.05), 0, "absent ions accepted at q <= 0.05");
    let max_apex = rows
        .iter()
        .flat_map(|r| [r.feature.as_ref(), r.decoy.as_ref()])
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    for run in [0, 1] {
        let of_run: Vec<&Row> = rows.iter().filter(|r| r.spot.run == run).collect();
        let pairs: Vec<quant::tdc::Pair> = of_run
            .iter()
            .map(|r| {
                let score = |f: &Option<FeatureQuant>| {
                    f.as_ref()
                        .and_then(|f| feature_score(f, &r.spot, max_apex, &s))
                };
                quant::tdc::Pair {
                    target: score(&r.feature),
                    decoy: score(&r.decoy),
                }
            })
            .collect();
        let joint: Vec<Option<f64>> = of_run.iter().map(|r| r.q).collect();
        assert_eq!(
            joint,
            quant::tdc::picked_qvalues(&pairs),
            "the q-values of run {run} beside the other run and in its own competition"
        );
    }
}

#[test]
fn a_transfer_competes_with_its_own_signal_read_through_a_scrambled_envelope() {
    let ms1 = run(&[100.0]);
    let lib = library();
    let s = settings();
    let mut transfer = spot(Evidence::Transferred, 0, 0, 98.0);
    (transfer.sd_s, transfer.window_s) = match_prior(&s, SCALE);
    let (feature, decoy) = measure_spot(&ms1, &lib, &transfer, 0, &s, SCALE);
    let feature = feature.expect("feature");
    assert!(feature.cosine > 0.999, "{feature:?}");
    let identified = Spot {
        evidence: Evidence::Identified,
        ..transfer.clone()
    };
    let (_, shifted) = measure_spot(&ms1, &lib, &identified, 0, &s, SCALE);
    assert_eq!(shifted, None, "the shifted mass finds nothing in this run");
    let decoy = decoy.expect("the scrambled envelope reads the transfer's own signal");
    assert!(decoy.cosine < feature.cosine - 0.05, "{decoy:?}");
}
