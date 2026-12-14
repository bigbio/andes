use model::mass::ISOTOPE;
use model::Tolerance;

use crate::ms1::Ms1RunIndex;
use crate::xic::{cosine, find_peak, integrate, smooth_trace};

#[derive(Debug, Clone)]
pub struct LfqParams {
    pub tol: Tolerance,
    pub rt_window_s: f64,
    pub gaussian_width_s: Option<f64>,
    pub n_isotopes: usize,
    pub min_cosine: f32,
    pub decoy_mz_shift: f64,
    pub max_apex_climb: usize,
    pub min_mono_share: f64,
}

impl Default for LfqParams {
    fn default() -> Self {
        Self {
            tol: Tolerance::Ppm(10.0),
            rt_window_s: 60.0,
            gaussian_width_s: None,
            n_isotopes: 4,
            min_cosine: 0.7,
            decoy_mz_shift: 11.0,
            max_apex_climb: 12,
            min_mono_share: 0.3,
        }
    }
}

#[derive(Debug, Clone)]
pub struct LfqTarget {
    pub mono_mz: f64,
    pub charge: u8,
    pub anchor_rt: f64,
    pub envelope: Vec<f64>,
    pub isotope_share: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FeatureQuant {
    pub apex_rt: f64,
    pub rt_start: f64,
    pub rt_stop: f64,
    pub area: f64,
    pub apex_intensity: f32,
    pub isotope_areas: Vec<f64>,
    pub cosine: f32,
    pub n_isotopes_found: u32,
    pub rt_delta_s: f64,
    pub n_scans: u32,
}

pub fn quantify(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    params: &LfqParams,
) -> Option<FeatureQuant> {
    quantify_at(index, target, target.mono_mz, params)
}

pub fn quantify_decoy(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    params: &LfqParams,
) -> Option<FeatureQuant> {
    quantify_at(
        index,
        target,
        target.mono_mz + params.decoy_mz_shift,
        params,
    )
}

/// The scans of the extraction window of a target, their retention times, and the traces of
/// its isotopes over them.
pub(crate) struct IsotopeTraces {
    pub window: std::ops::Range<usize>,
    pub rt: Vec<f64>,
    pub traces: Vec<Vec<f32>>,
}

/// The traces of the first `n_isotopes` isotopes of `target` at `mono_mz` over the scans
/// within `params.rt_window_s` of its anchor; `None` when the window holds no scan.
pub(crate) fn isotope_traces(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    mono_mz: f64,
    n_isotopes: usize,
    params: &LfqParams,
) -> Option<IsotopeTraces> {
    let z = f64::from(target.charge.max(1));
    let window = index.scan_window(
        target.anchor_rt - params.rt_window_s,
        target.anchor_rt + params.rt_window_s,
    );
    if window.is_empty() {
        return None;
    }
    let rt: Vec<f64> = window.clone().map(|i| index.rt(i)).collect();
    let traces: Vec<Vec<f32>> = (0..n_isotopes)
        .map(|k| {
            let mz = mono_mz + k as f64 * ISOTOPE / z;
            index.xic(mz, params.tol.as_da(mz), window.clone())
        })
        .collect();
    Some(IsotopeTraces { window, rt, traces })
}

fn quantify_at(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    mono_mz: f64,
    params: &LfqParams,
) -> Option<FeatureQuant> {
    let n_iso = params.n_isotopes.max(1);
    let IsotopeTraces { window, rt, traces } =
        isotope_traces(index, target, mono_mz, n_iso, params)?;
    let anchor_scan = index.nearest_scan(target.anchor_rt)?;
    let anchor = anchor_scan.clamp(window.start, window.end - 1) - window.start;

    let smooth = smooth_trace(&rt, &traces[0], params.gaussian_width_s);
    let peak = find_peak(&smooth, anchor, params.max_apex_climb)?;
    let mut apex_intensity = traces[0][peak.apex];
    if apex_intensity <= 0.0 {
        apex_intensity = traces[0][peak.left..=peak.right]
            .iter()
            .copied()
            .fold(0.0f32, f32::max);
    }
    if apex_intensity <= 0.0 {
        return None;
    }

    let isotope_areas: Vec<f64> = traces
        .iter()
        .map(|t| integrate(&rt, t, peak.left, peak.right))
        .collect();
    let n_found = isotope_areas.iter().take_while(|a| **a > 0.0).count() as u32;
    let theo = &target.envelope[..n_iso.min(target.envelope.len())];
    let cos = cosine(&isotope_areas, theo) as f32;
    let traced: f64 = isotope_areas.iter().sum();
    if let Some(&theo_mono) = theo.first() {
        let theo_total: f64 = theo.iter().sum();
        if theo_mono > 0.0 && traced > 0.0 && theo_total > 0.0 {
            let share = (isotope_areas[0] / traced) / (theo_mono / theo_total);
            if share < params.min_mono_share {
                return None;
            }
        }
    }

    Some(FeatureQuant {
        apex_rt: rt[peak.apex],
        rt_start: rt[peak.left],
        rt_stop: rt[peak.right],
        area: traced / target.isotope_share,
        apex_intensity,
        isotope_areas,
        cosine: cos,
        n_isotopes_found: n_found,
        rt_delta_s: rt[peak.apex] - target.anchor_rt,
        n_scans: (peak.right - peak.left + 1) as u32,
    })
}

pub fn feature_score(fq: &FeatureQuant, rt_window_s: f64, max_apex: f32) -> f32 {
    let cos = fq.cosine.clamp(0.0, 1.0);
    let prox = (1.0 - (fq.rt_delta_s.abs() / rt_window_s.max(1e-9)).min(1.0)) as f32;
    let height = if max_apex > 0.0 {
        (fq.apex_intensity / max_apex).clamp(0.0, 1.0).sqrt()
    } else {
        0.0
    };
    cos * cos * cos * prox.powf(1.0 / 3.0) * height
}

pub fn competition_score(fq: &FeatureQuant, params: &LfqParams, max_apex: f32) -> Option<f32> {
    if !fq.cosine.is_finite() || fq.cosine < params.min_cosine {
        return None;
    }
    let score = feature_score(fq, params.rt_window_s, max_apex);
    score.is_finite().then_some(score)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ms1::Ms1Scan;

    fn synthetic_run() -> (Ms1RunIndex, LfqTarget) {
        let env = [0.5, 0.3, 0.15, 0.05];
        let mono = 600.3;
        let scans = (0..200)
            .map(|i| {
                let rt = i as f64;
                let g = (-0.5 * ((rt - 100.0) / 4.0).powi(2)).exp();
                let mut peaks: Vec<(f64, f32)> = vec![(400.0, 50.0), (900.0, 50.0)];
                for (k, e) in env.iter().enumerate() {
                    let inten = (1e6 * e * g) as f32;
                    if inten > 1.0 {
                        peaks.push((mono + k as f64 * ISOTOPE / 2.0, inten));
                    }
                }
                peaks.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                Ms1Scan {
                    rt,
                    peaks,
                    ..Ms1Scan::default()
                }
            })
            .collect();
        let target = LfqTarget {
            mono_mz: mono,
            charge: 2,
            anchor_rt: 97.0,
            envelope: env.to_vec(),
            isotope_share: 1.0,
        };
        (Ms1RunIndex::new(scans), target)
    }

    #[test]
    fn quantifies_the_synthetic_peak() {
        let (index, target) = synthetic_run();
        let params = LfqParams::default();
        let fq = quantify(&index, &target, &params).expect("feature");
        assert!((fq.apex_rt - 100.0).abs() <= 1.0, "{fq:?}");
        assert!(fq.rt_start < 95.0 && fq.rt_stop > 105.0, "{fq:?}");
        assert!(fq.cosine > 0.99, "{fq:?}");
        assert_eq!(fq.n_isotopes_found, 4);
        assert!(
            (fq.isotope_areas[0] - 5.01e6).abs() / 5.01e6 < 0.03,
            "{fq:?}"
        );
        assert!((fq.area - 1.0e7).abs() / 1.0e7 < 0.03, "{fq:?}");
        assert!((fq.rt_delta_s - 3.0).abs() <= 1.0);
    }

    #[test]
    fn area_is_the_traced_sum_over_the_isotope_share() {
        let (index, target) = synthetic_run();
        let params = LfqParams::default();
        let four = quantify(&index, &target, &params).expect("feature");
        assert_eq!(four.area, four.isotope_areas.iter().sum::<f64>());
        let share = 0.871_108_790_48;
        let partial = LfqTarget {
            isotope_share: share,
            ..target
        };
        let whole = quantify(&index, &partial, &params).expect("feature");
        assert_eq!(whole.area, four.area / share);
        assert_eq!(
            FeatureQuant {
                area: four.area,
                ..whole
            },
            four
        );
    }

    #[test]
    fn decoy_twin_finds_nothing_and_scores_zero() {
        let (index, target) = synthetic_run();
        let params = LfqParams::default();
        assert!(quantify_decoy(&index, &target, &params).is_none());
        let fq = quantify(&index, &target, &params).unwrap();
        let s = feature_score(&fq, params.rt_window_s, fq.apex_intensity);
        assert!(s > 0.9, "{s}");
    }

    #[test]
    fn gaussian_detection_preserves_area_and_treats_twins_identically() {
        let (real, target) = synthetic_run();
        let params = LfqParams {
            gaussian_width_s: Some(60.0),
            ..LfqParams::default()
        };
        let scans = (0..real.len())
            .map(|i| {
                let mut peaks = real.peaks(i).to_vec();
                peaks.extend(
                    real.peaks(i)
                        .iter()
                        .map(|&(mz, intensity)| (mz + params.decoy_mz_shift, intensity)),
                );
                Ms1Scan {
                    rt: real.rt(i),
                    peaks,
                    ..Ms1Scan::default()
                }
            })
            .collect();
        let index = Ms1RunIndex::new(scans);
        let feature = quantify(&index, &target, &params).unwrap();
        assert_eq!(
            Some(feature.clone()),
            quantify_decoy(&index, &target, &params)
        );
        let expected = 1e6 * 4.0 * (2.0 * std::f64::consts::PI).sqrt();
        assert!((feature.area / expected - 1.0).abs() < 0.01);
        assert_eq!(feature.apex_rt, 100.0);
    }

    #[test]
    fn envelope_filter_applies_before_target_decoy_competition() {
        use crate::tdc::{picked_qvalues, Pair};
        let (index, target) = synthetic_run();
        let params = LfqParams::default();
        let mut good = quantify(&index, &target, &params).unwrap();
        good.cosine = 0.9;
        let mut bad = good.clone();
        bad.cosine = 0.6;
        bad.apex_intensity *= 1000.0;
        let max_apex = bad.apex_intensity;
        assert!(
            feature_score(&bad, params.rt_window_s, max_apex)
                > feature_score(&good, params.rt_window_s, max_apex)
        );
        let eligible = competition_score(&good, &params, max_apex);
        let ineligible = competition_score(&bad, &params, max_apex);
        assert!(eligible.is_some());
        assert_eq!(ineligible, None);
        let mut pairs = vec![
            Pair {
                target: eligible,
                decoy: ineligible
            };
            100
        ];
        pairs.extend(vec![
            Pair {
                target: ineligible,
                decoy: eligible
            };
            100
        ]);
        let q = picked_qvalues(&pairs);
        assert!(q[..100].iter().all(|&q| q == Some(1.0)));
        assert!(q[100..].iter().all(Option::is_none));
    }

    #[test]
    fn a_missing_monoisotope_is_not_the_target() {
        let (real, _) = synthetic_run();
        let target = LfqTarget {
            mono_mz: 600.3 - ISOTOPE / 2.0,
            charge: 2,
            anchor_rt: 97.0,
            envelope: vec![0.5, 0.3, 0.15, 0.05],
            isotope_share: 1.0,
        };
        let scans: Vec<Ms1Scan> = (0..real.len())
            .map(|i| {
                let mut peaks = real.peaks(i).to_vec();
                let mono = peaks
                    .iter()
                    .find(|p| (p.0 - 600.3).abs() < 1e-6)
                    .map_or(0.0, |p| p.1);
                if mono > 0.0 {
                    peaks.push((target.mono_mz, mono * 0.01));
                }
                Ms1Scan {
                    rt: real.rt(i),
                    peaks,
                    ..Ms1Scan::default()
                }
            })
            .collect();
        let index = Ms1RunIndex::new(scans);
        let lenient = LfqParams {
            min_mono_share: 0.0,
            ..LfqParams::default()
        };
        assert!(quantify(&index, &target, &lenient).is_some());
        assert!(quantify(&index, &target, &LfqParams::default()).is_none());
    }

    #[test]
    fn outside_the_run_is_none() {
        let (index, mut target) = synthetic_run();
        target.anchor_rt = 5000.0;
        assert!(quantify(&index, &target, &LfqParams::default()).is_none());
    }
}
