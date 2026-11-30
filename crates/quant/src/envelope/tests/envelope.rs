use super::*;
use crate::ms1::Ms1Scan;
use model::Tolerance;

const ENVELOPE: [f64; 7] = [0.08, 0.20, 0.27, 0.22, 0.13, 0.07, 0.03];
const MONO: f64 = 912.4567;
const CHARGE: u8 = 4;
const HEIGHT: f64 = 1e6;
const SIGMA_S: f64 = 4.0;
/// The prior on the apex around an anchor that is within the elution peak, and the width
/// of the peaks of the run.
const SEARCH: PeakSearch = search(2.0 * SIGMA_S);

/// The detection curve of the synthetic runs: a value is recorded from the detection limit of
/// its scan on (a threshold of one, in units of that limit), with unit noise and no dropout.
/// The scans leave out isotope centroids of intensity one or below; that cutoff is not the
/// limit, which the index estimates from the centroids that remain, and in a sparse scan the
/// limit can be set by a weak isotope of the feature itself.
const DETECTION: Detection = Detection {
    floor: 0.0,
    threshold: 1.0,
    noise: 1.0,
    dropout: 0.0,
};

const fn search(prior_sd_s: f64) -> PeakSearch {
    PeakSearch {
        prior_sd_s,
        peak_sd_s: SIGMA_S,
        detection: DETECTION,
    }
}

struct Elution {
    apex_s: f64,
    height: f64,
    isotopes: Vec<(usize, f64)>,
}

fn pattern(apex_s: f64, height: f64) -> Elution {
    Elution {
        apex_s,
        height,
        isotopes: ENVELOPE.iter().copied().enumerate().collect(),
    }
}

fn run(elutions: &[Elution]) -> Ms1RunIndex {
    let scans = (0..240)
        .map(|i| {
            let rt = i as f64;
            let mut peaks: Vec<(f64, f32)> = vec![(400.0, 50.0), (1500.0, 50.0)];
            for k in 0..ENVELOPE.len() {
                let mz = MONO + k as f64 * ISOTOPE / f64::from(CHARGE);
                let mut inten = 0.0;
                for e in elutions {
                    let g = (-0.5 * ((rt - e.apex_s) / SIGMA_S).powi(2)).exp();
                    for &(iso, share) in &e.isotopes {
                        if iso == k {
                            inten += e.height * share * g;
                        }
                    }
                }
                if inten > 1.0 {
                    peaks.push((mz, inten as f32));
                }
            }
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

fn target(anchor_rt: f64) -> LfqTarget {
    LfqTarget {
        mono_mz: MONO,
        charge: CHARGE,
        anchor_rt,
        envelope: ENVELOPE.to_vec(),
        isotope_share: 1.0,
    }
}

fn params() -> LfqParams {
    LfqParams {
        tol: Tolerance::Ppm(10.0),
        rt_window_s: 60.0,
        ..LfqParams::default()
    }
}

/// The area under a Gaussian elution of unit envelope: height * sigma * sqrt(2 pi).
fn gaussian_area(height: f64) -> f64 {
    height * SIGMA_S * (2.0 * std::f64::consts::PI).sqrt()
}

#[test]
fn a_wide_envelope_with_a_weak_monoisotopic_peak_is_quantified_on_all_isotopes() {
    let index = run(&[pattern(100.0, HEIGHT)]);
    let t = target(97.0);
    let f = quantify_envelope(&index, &t, t.mono_mz, &params(), SEARCH).expect("feature");
    assert!((f.apex_rt - 100.0).abs() <= 1.0, "{f:?}");
    assert!(f.cosine > 0.999, "{f:?}");
    assert_eq!(f.n_isotopes_found, 7);
    let expected = gaussian_area(HEIGHT);
    assert!(
        (f.area - expected).abs() / expected < 0.03,
        "{} vs {expected}",
        f.area
    );
    assert!((f.rt_delta_s - 3.0).abs() <= 1.0, "{f:?}");
}

#[test]
fn the_area_is_the_amplitude_over_the_isotope_share() {
    let index = run(&[pattern(100.0, HEIGHT)]);
    let whole = target(100.0);
    let part = LfqTarget {
        isotope_share: 0.8,
        ..whole.clone()
    };
    let a = quantify_envelope(&index, &whole, MONO, &params(), SEARCH).expect("feature");
    let b = quantify_envelope(&index, &part, MONO, &params(), SEARCH).expect("feature");
    assert!((b.area - a.area / 0.8).abs() / a.area < 1e-12);
}

#[test]
fn an_isotope_another_ion_adds_to_does_not_inflate_the_quantity() {
    let clean = run(&[pattern(100.0, HEIGHT)]);
    let interfered = run(&[
        pattern(100.0, HEIGHT),
        Elution {
            apex_s: 100.0,
            height: 3.0 * HEIGHT,
            isotopes: vec![(3, ENVELOPE[3])],
        },
    ]);
    let t = target(100.0);
    let a = quantify_envelope(&clean, &t, MONO, &params(), SEARCH).expect("feature");
    let b = quantify_envelope(&interfered, &t, MONO, &params(), SEARCH).expect("feature");
    let summed: f64 = b.isotope_areas.iter().sum();
    assert!(
        summed > 1.5 * a.area,
        "the plain sum is inflated: {summed} vs {}",
        a.area
    );
    assert!(
        (b.area - a.area).abs() / a.area < 0.05,
        "{} vs {}",
        b.area,
        a.area
    );
    assert!(b.cosine < a.cosine);
}

#[test]
fn a_predicted_anchor_finds_the_pattern_near_it_and_not_a_larger_one_far_away() {
    let index = run(&[pattern(100.0, HEIGHT), pattern(150.0, 20.0 * HEIGHT)]);
    let t = target(108.0);
    let wide = LfqParams {
        rt_window_s: 80.0,
        ..params()
    };
    let near = quantify_envelope(&index, &t, MONO, &wide, search(5.0)).expect("feature");
    assert!((near.apex_rt - 100.0).abs() <= 1.0, "{near:?}");
    let far = target(145.0);
    let other = quantify_envelope(&index, &far, MONO, &wide, search(5.0)).expect("feature");
    assert!((other.apex_rt - 150.0).abs() <= 1.0, "{other:?}");
}

#[test]
fn a_scan_where_one_isotope_alone_has_signal_is_not_taken_for_the_pattern() {
    let index = run(&[
        pattern(110.0, HEIGHT),
        Elution {
            apex_s: 95.0,
            height: HEIGHT,
            isotopes: vec![(2, 1.0)],
        },
    ]);
    let t = target(102.0);
    let f = quantify_envelope(&index, &t, MONO, &params(), search(10.0)).expect("feature");
    assert!((f.apex_rt - 110.0).abs() <= 1.0, "{f:?}");
}

#[test]
fn a_shifted_decoy_mass_finds_nothing() {
    let index = run(&[pattern(100.0, HEIGHT)]);
    let t = target(100.0);
    let p = params();
    assert!(quantify_envelope(&index, &t, MONO + p.decoy_mz_shift, &p, SEARCH).is_none());
}

#[test]
fn the_apex_of_a_noisy_peak_is_found_from_an_anchor_on_its_flank() {
    let scans = (0..240)
        .map(|i| {
            let rt = i as f64;
            let g = (-0.5 * ((rt - 100.0) / SIGMA_S).powi(2)).exp();
            let jitter = if i % 2 == 0 { 1.5 } else { 0.5 };
            let mut peaks: Vec<(f64, f32)> = ENVELOPE
                .iter()
                .enumerate()
                .map(|(k, share)| {
                    let mz = MONO + k as f64 * ISOTOPE / f64::from(CHARGE);
                    (mz, (HEIGHT * share * g * jitter) as f32)
                })
                .filter(|p| p.1 > 1.0)
                .collect();
            peaks.extend([(400.0, 50.0), (1500.0, 50.0)]);
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    let index = Ms1RunIndex::new(scans);
    let smoothed = LfqParams {
        gaussian_width_s: Some(8.0 * 0.5 * SIGMA_S),
        ..params()
    };
    let f =
        quantify_envelope(&index, &target(94.0), MONO, &smoothed, SEARCH).expect("feature");
    assert!((f.apex_rt - 100.0).abs() <= 2.0, "{f:?}");
    assert!(f.rt_start <= 93.0 && f.rt_stop >= 107.0, "{f:?}");
    let expected = gaussian_area(HEIGHT);
    assert!(
        (f.area - expected).abs() / expected < 0.1,
        "{} vs {expected}",
        f.area
    );
}

fn gaussian_trace(sd_s: f64, step_s: f64, noise: bool) -> (Vec<f64>, Vec<f32>) {
    let n = (120.0 / step_s) as usize;
    (0..n)
        .map(|i| {
            let rt = i as f64 * step_s;
            let g = (-0.5 * ((rt - 60.0) / sd_s).powi(2)).exp();
            let jitter = if !noise {
                1.0
            } else if i % 2 == 0 {
                1.6
            } else {
                0.4
            };
            (rt, (1e5 * g * jitter) as f32)
        })
        .unzip()
}

#[test]
fn the_elution_width_is_read_from_the_autocorrelation() {
    for sd in [2.0, 5.0, 9.0] {
        let (rt, signal) = gaussian_trace(sd, 0.5, false);
        let got = elution_sd_s(&rt, &signal, 0.5).expect("width");
        assert!((got - sd).abs() / sd < 0.05, "{got} vs {sd}");
    }
}

#[test]
fn the_elution_width_does_not_depend_on_scan_to_scan_noise_or_on_the_scan_spacing() {
    let (rt, signal) = gaussian_trace(5.0, 0.5, true);
    let noisy = elution_sd_s(&rt, &signal, 0.5).expect("width");
    assert!((noisy - 5.0).abs() / 5.0 < 0.1, "{noisy}");
    let uneven: (Vec<f64>, Vec<f32>) = {
        let (rt, signal) = gaussian_trace(5.0, 0.25, false);
        rt.into_iter()
            .zip(signal)
            .enumerate()
            .filter(|(i, _)| i % 3 != 1)
            .map(|(_, p)| p)
            .unzip()
    };
    let got = elution_sd_s(&uneven.0, &uneven.1, 0.5).expect("width");
    assert!((got - 5.0).abs() / 5.0 < 0.05, "{got}");
}

#[test]
fn a_trace_without_a_peak_has_no_elution_width() {
    let rt: Vec<f64> = (0..200).map(|i| i as f64 * 0.5).collect();
    assert_eq!(elution_sd_s(&rt, &vec![0.0; 200], 0.5), None);
    assert_eq!(elution_sd_s(&rt, &vec![100.0; 200], 0.5), None);
    assert_eq!(elution_sd_s(&rt[..4], &[1.0, 2.0, 1.0, 0.0], 0.5), None);
    assert_eq!(elution_sd_s(&rt, &[1.0, 2.0], 0.5), None);
    assert_eq!(elution_sd_s(&rt, &vec![1.0; 200], 0.0), None);
    assert_eq!(elution_sd_s(&[], &[], 0.5), None);
    assert_eq!(
        elution_sd_s(&[0.0, 1.0], &[1.0, 1.0], 1e-20),
        None,
        "a grid finer than any run"
    );
}

/// A plateau whose autocorrelation falls to half of that at one step between the last two lags
/// of half the trace is still read.
#[test]
fn the_elution_width_is_read_at_the_last_lag_of_half_the_trace() {
    let rt: Vec<f64> = (0..9).map(f64::from).collect();
    let signal = [0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0];
    let sd = elution_sd_s(&rt, &signal, 1.0).expect("width");
    let crossing: f64 = 3.5;
    let expected = ((crossing * crossing - 1.0) / (4.0 * std::f64::consts::LN_2)).sqrt();
    assert!((sd - expected).abs() < 1e-9, "{sd} vs {expected}");
}

/// A pattern of one scan, with no neighbour inside its bounds, has no duration to integrate
/// and gives no feature rather than its height as an area.
#[test]
fn a_peak_of_one_scan_gives_no_feature() {
    let mut scans: Vec<Ms1Scan> = (0..40)
        .map(|i| Ms1Scan {
            rt: f64::from(i) * 30.0,
            peaks: vec![(400.0, 50.0), (1500.0, 50.0)],
            ..Ms1Scan::default()
        })
        .collect();
    let mut spike: Vec<(f64, f32)> = ENVELOPE
        .iter()
        .enumerate()
        .map(|(k, e)| (MONO + k as f64 * ISOTOPE / f64::from(CHARGE), (HEIGHT * e) as f32))
        .collect();
    spike.extend([(400.0, 50.0), (1500.0, 50.0)]);
    spike.sort_by(|a, b| a.0.total_cmp(&b.0));
    scans[20].peaks = spike;
    let index = Ms1RunIndex::new(scans);
    let t = target(600.0);
    let p = LfqParams {
        rt_window_s: 300.0,
        ..params()
    };
    assert_eq!(quantify_envelope(&index, &t, MONO, &p, SEARCH), None);
}

#[test]
fn a_weak_feature_is_integrated_as_widely_as_a_strong_one() {
    let strong = run(&[pattern(100.0, HEIGHT)]);
    let weak = run(&[pattern(100.0, HEIGHT / 1000.0)]);
    let t = target(100.0);
    let a = quantify_envelope(&strong, &t, MONO, &params(), SEARCH).expect("feature");
    let b = quantify_envelope(&weak, &t, MONO, &params(), SEARCH).expect("feature");
    assert_eq!((a.rt_start, a.rt_stop), (b.rt_start, b.rt_stop));
    assert!((a.rt_stop - a.apex_rt - BOUND_PEAK_SDS * SIGMA_S).abs() <= 1.0, "{a:?}");
    assert!((a.area / b.area - 1000.0).abs() / 1000.0 < 0.05, "{} vs {}", a.area, b.area);
}

#[test]
fn a_neighbouring_peak_ends_the_integration_at_the_valley() {
    let index = run(&[pattern(100.0, HEIGHT), pattern(100.0 + 4.0 * SIGMA_S, HEIGHT)]);
    let wide = PeakSearch {
        peak_sd_s: 2.0 * SIGMA_S,
        ..SEARCH
    };
    let reach = BOUND_PEAK_SDS * wide.peak_sd_s;
    let f = quantify_envelope(&index, &target(100.0), MONO, &params(), wide).expect("feature");
    assert!((f.apex_rt - 100.0).abs() <= 1.0, "{f:?}");
    let valley = 100.0 + 2.0 * SIGMA_S;
    assert!(f.rt_stop >= valley && f.rt_stop <= valley + 3.0, "{f:?}");
    assert!(
        f.rt_stop < f.apex_rt + reach - 5.0,
        "the valley ends it, not the reach: {f:?}"
    );
    assert!((f.apex_rt - f.rt_start - reach).abs() <= 1.0, "{f:?}");
}

#[test]
fn the_amplitude_of_exact_areas_is_their_sum_and_ignores_one_inflated_isotope() {
    let areas: Vec<f64> = ENVELOPE.iter().map(|e| 5e6 * e).collect();
    assert!((envelope_amplitude(&areas, &ENVELOPE) - 5e6).abs() < 1e-3);
    let mut inflated = areas.clone();
    inflated[1] *= 4.0;
    assert!((envelope_amplitude(&inflated, &ENVELOPE) - 5e6).abs() < 1e-3);
    assert_eq!(envelope_amplitude(&[0.0; 7], &ENVELOPE), 0.0);
    assert_eq!(envelope_amplitude(&areas, &[0.0; 7]), 0.0);
}

#[test]
fn isotopes_below_the_detection_limit_do_not_lower_the_amplitude() {
    let mut areas: Vec<f64> = ENVELOPE.iter().map(|e| 5e6 * e).collect();
    for weak in [0, 5, 6] {
        areas[weak] = 0.0;
    }
    assert!((envelope_amplitude(&areas, &ENVELOPE) - 5e6).abs() < 1e-3);
    let least_squares: f64 = areas.iter().zip(&ENVELOPE).map(|(a, e)| a * e).sum::<f64>()
        / ENVELOPE.iter().map(|e| e * e).sum::<f64>();
    assert!(
        least_squares < 0.97 * 5e6,
        "a least-squares fit is pulled down: {least_squares}"
    );
}

/// A Gaussian trace of `height` on a one-second grid around 60 s, as an instrument records
/// it: the scans where it is below `limit` have no centroid. Returns the retention times, the
/// recorded trace, the trace without censoring and the detection limit of every scan.
fn censored_trace(height: f64, limit: f64) -> (Vec<f64>, Vec<f32>, Vec<f32>, Vec<f64>) {
    let rt: Vec<f64> = (0..121).map(f64::from).collect();
    let full: Vec<f32> = rt
        .iter()
        .map(|&t| (height * (-0.5 * ((t - 60.0) / SIGMA_S).powi(2)).exp()) as f32)
        .collect();
    let recorded = full
        .iter()
        .map(|&v| if f64::from(v) >= limit { v } else { 0.0 })
        .collect();
    (rt, recorded, full, vec![limit; 121])
}

fn bounds_at_60() -> PeakBounds {
    let reach = (BOUND_PEAK_SDS * SIGMA_S).round() as usize;
    PeakBounds {
        apex: 60,
        left: 60 - reach,
        right: 60 + reach,
    }
}

#[test]
fn the_log_normal_cdf_matches_the_normal_distribution_into_both_tails() {
    for (z, expected) in [(0.0f64, 0.5f64), (-3.0, 0.001_349_9), (2.0, 0.977_25)] {
        assert!(
            (log_normal_cdf(z).exp() - expected).abs() / expected < 1e-4,
            "{z}"
        );
    }
    assert!(
        (log_normal_cdf(-30.0) - (-454.321_2)).abs() < 0.01,
        "{}",
        log_normal_cdf(-30.0)
    );
}

/// A trace censored exactly at the detection limit: a detection curve with little noise.
const EXACT_CUT: Detection = Detection {
    floor: 0.0,
    threshold: 1.0,
    noise: 0.05,
    dropout: 0.0,
};

#[test]
fn the_detection_curve_is_recovered_from_its_counts() {
    let truth = Detection {
        floor: 0.25,
        threshold: 3.0,
        noise: 0.6,
        dropout: 0.03,
    };
    let mut counts = DetectionCounts::default();
    for b in 0..counts.recorded.len() {
        let p = truth.recorded((b as f64 + 0.5) * DETECTION_STEP_LIMITS);
        counts.recorded[b] = (10_000.0 * p).round() as u32;
        counts.missed[b] = 10_000 - counts.recorded[b];
    }
    let d = counts.fit().expect("curve");
    assert!((d.floor - 0.25).abs() < 0.02, "{d:?}");
    assert!(
        (d.threshold - 3.0).abs() < 0.1 && (d.noise - 0.6).abs() < 0.05,
        "{d:?}"
    );
    assert!((d.dropout - 0.03).abs() < 0.01, "{d:?}");
    let strong = d.log_missed(1e6);
    assert!(strong.is_finite() && (strong - d.dropout.ln()).abs() < 0.01, "{strong}");
    let mut twice = counts.clone();
    twice.merge(&counts);
    assert_eq!(twice.recorded[30], 2 * counts.recorded[30]);
    assert_eq!(DetectionCounts::default().fit(), None);
}

/// The envelope of a heavy cross-link, whose last isotopes are a few percent of the largest.
const WIDE: [f64; 8] = [0.04, 0.15, 0.30, 0.28, 0.17, 0.05, 0.01, 0.003];

#[test]
fn the_isotopes_of_a_strong_feature_are_counted_against_the_detection_limit() {
    let mut scans = Vec::new();
    for i in 0..240 {
        let rt = i as f64;
        let g = (-0.5 * ((rt - 100.0) / SIGMA_S).powi(2)).exp();
        let mut peaks: Vec<(f64, f32)> = (0..40).map(|j| (300.0 + j as f64, 1000.0)).collect();
        for (k, share) in WIDE.iter().enumerate() {
            let v = 1e6 * share * g;
            if v >= 1000.0 {
                peaks.push((MONO + k as f64 * ISOTOPE / f64::from(CHARGE), v as f32));
            }
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        scans.push(Ms1Scan {
            rt,
            peaks,
            ..Ms1Scan::default()
        });
    }
    let index = Ms1RunIndex::new(scans);
    let mut counts = DetectionCounts::default();
    let wide = LfqTarget {
        envelope: WIDE.to_vec(),
        ..target(100.0)
    };
    counts.count(&index, &wide, &params());
    let (recorded, missed): (u32, u32) = (counts.recorded.iter().sum(), counts.missed.iter().sum());
    assert!(
        recorded > 0 && missed > 0,
        "{recorded} recorded, {missed} missed"
    );
    let below: u32 = counts.recorded[..(1.0 / DETECTION_STEP_LIMITS) as usize]
        .iter()
        .sum();
    assert_eq!(below, 0, "nothing below the cut is recorded");
}

#[test]
fn the_censored_area_of_a_peak_far_above_the_limit_is_its_integral() {
    let (rt, recorded, _, limits) = censored_trace(1e6, 50.0);
    let b = bounds_at_60();
    let area = censored_area(&rt, &recorded, &limits, b, SIGMA_S, EXACT_CUT);
    let integral = integrate(&rt, &recorded, b.left, b.right);
    assert!(
        (area - integral).abs() / integral < 0.005,
        "{area} vs {integral}"
    );
}

#[test]
fn the_flanks_of_a_weak_peak_below_the_limit_do_not_lower_its_censored_area() {
    let (rt, recorded, full, limits) = censored_trace(100.0, 50.0);
    let b = bounds_at_60();
    let truth = integrate(&rt, &full, b.left, b.right);
    let zeros = integrate(&rt, &recorded, b.left, b.right);
    assert!(
        zeros < 0.85 * truth,
        "the recorded scans alone lose the flanks: {zeros} vs {truth}"
    );
    let area = censored_area(&rt, &recorded, &limits, b, SIGMA_S, EXACT_CUT);
    assert!((area - truth).abs() / truth < 0.05, "{area} vs {truth}");
}

#[test]
fn one_centroid_among_scans_without_one_bounds_the_peak_by_the_detection_limit() {
    let (rt, _, _, limits) = censored_trace(0.0, 50.0);
    let mut spike = vec![0.0f32; rt.len()];
    spike[60] = 60.0;
    let b = bounds_at_60();
    let area = censored_area(&rt, &spike, &limits, b, SIGMA_S, EXACT_CUT);
    let shape: Vec<f32> = rt
        .iter()
        .map(|&t| (-0.5 * ((t - 60.0) / SIGMA_S).powi(2)).exp() as f32)
        .collect();
    let unit = integrate(&rt, &shape, b.left, b.right);
    let fitted_to_the_centroid = 60.0 * unit;
    assert!(
        area < 0.9 * fitted_to_the_centroid,
        "{area} vs {fitted_to_the_centroid}"
    );
    assert!(area < 1.1 * 50.0 * unit, "no higher than the limit: {area}");
    let noisy = censored_area(&rt, &spike, &limits, b, SIGMA_S, DETECTION);
    assert!(
        noisy < 0.2 * fitted_to_the_centroid,
        "with noise at the limit it is noise: {noisy}"
    );
    assert_eq!(
        censored_area(&rt, &vec![0.0; rt.len()], &limits, b, SIGMA_S, EXACT_CUT),
        0.0
    );
}

#[test]
fn the_pattern_is_checked_on_the_recorded_areas_and_the_quantity_restores_the_flanks() {
    let height = 3000.0 / 0.27;
    let scans = (0..240)
        .map(|i| {
            let rt = i as f64;
            let g = (-0.5 * ((rt - 100.0) / SIGMA_S).powi(2)).exp();
            let mut peaks: Vec<(f64, f32)> =
                (0..40).map(|j| (300.0 + f64::from(j), 1000.0)).collect();
            for (k, share) in ENVELOPE.iter().enumerate() {
                let v = height * share * g;
                if v >= 1000.0 {
                    peaks.push((MONO + k as f64 * ISOTOPE / f64::from(CHARGE), v as f32));
                }
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect();
    let index = Ms1RunIndex::new(scans);
    let exact = PeakSearch {
        detection: EXACT_CUT,
        ..SEARCH
    };
    let f = quantify_envelope(&index, &target(100.0), MONO, &params(), exact).expect("feature");
    let recorded: f64 = f.isotope_areas.iter().sum();
    let truth = gaussian_area(height) * 0.98;
    assert!(recorded < 0.8 * truth, "the recorded areas lose the flanks: {recorded} vs {truth}");
    assert!((f.area - truth).abs() / truth < 0.1, "{} vs {truth}", f.area);
    let of_recorded = cosine(&f.isotope_areas, &ENVELOPE);
    assert!((f64::from(f.cosine) - of_recorded).abs() < 1e-6, "{} vs {of_recorded}", f.cosine);
    assert!(
        f.cosine < 0.99,
        "the weak isotopes were never recorded, unlike the envelope fit: {}",
        f.cosine
    );
}
