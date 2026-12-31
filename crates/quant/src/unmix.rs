use model::mass::ISOTOPE;
use model::stats::{median_mad, median_mut, Even, MAD_TO_SD};

use crate::nnls::nnls;

pub const MAX_INTERFERENCE: f64 = 0.8;
pub const MIN_FIT_SCANS: usize = 100;
const ENVELOPE_PPM: f64 = 10.0;
const ENVELOPE_ISOTOPES: std::ops::RangeInclusive<i32> = -1..=8;
const DENSITY_HALF_WIDTH: f64 = 5.0;
const BISQUARE_K: f64 = 4.685;
const START_ROUNDS: usize = 50;
const ROBUST_ROUNDS: usize = 8;
const N_COEF: usize = 5;
const MIN_MAD: f64 = 1e-6;
const MIN_DEVIATION: f64 = 1e-6;
const SLOPE_ROUNDS: usize = 8;

#[derive(Debug, Clone, PartialEq)]
pub struct ScanInput {
    pub charge: u8,
    pub reporters: Vec<f32>,
    pub pic: f64,
    pub window: Option<WindowRecord>,
    pub protein: Option<u32>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WindowRecord {
    pub total: f64,
    pub precursor: f64,
    pub hidden: f64,
}

impl WindowRecord {
    pub fn precursor_fraction(&self) -> f64 {
        if self.total > 0.0 {
            (self.precursor / self.total).clamp(0.0, 1.0)
        } else {
            1.0
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Survey<'a> {
    pub rt: f64,
    pub peaks: &'a [(f64, f32)],
    pub detection_limit: f32,
}

fn window_sums(peaks: &[(f64, f32)], lo: f64, hi: f64, mono_mz: f64, charge: u8) -> (f64, f64) {
    let start = peaks.partition_point(|p| p.0 < lo);
    let end = start + peaks[start..].partition_point(|p| p.0 <= hi);
    let window = &peaks[start..end];
    let total: f64 = window.iter().map(|p| p.1 as f64).sum();
    let z = charge.max(1) as f64;
    let mut envelope = 0.0;
    for i in ENVELOPE_ISOTOPES {
        let expected = mono_mz + i as f64 * ISOTOPE / z;
        if expected < lo || expected > hi {
            continue;
        }
        let tol = expected * ENVELOPE_PPM * 1e-6;
        let a = window.partition_point(|p| p.0 < expected - tol);
        let best = window[a..]
            .iter()
            .take_while(|p| p.0 <= expected + tol)
            .map(|p| p.1 as f64)
            .fold(0.0, f64::max);
        envelope += best;
    }
    (total, envelope.min(total))
}

fn centroid_density(peaks: &[(f64, f32)], centre: f64) -> f64 {
    let lo = peaks.partition_point(|p| p.0 < centre - DENSITY_HALF_WIDTH);
    let hi = peaks.partition_point(|p| p.0 <= centre + DENSITY_HALF_WIDTH);
    (hi - lo) as f64 / (2.0 * DENSITY_HALF_WIDTH)
}

pub fn window_record(
    prev: Option<Survey<'_>>,
    next: Option<Survey<'_>>,
    rt: f64,
    lo: f64,
    hi: f64,
    mono_mz: f64,
    charge: u8,
) -> Option<WindowRecord> {
    if hi.partial_cmp(&lo) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let weight_prev = match (prev, next) {
        (Some(p), Some(n)) if n.rt > p.rt => ((n.rt - rt) / (n.rt - p.rt)).clamp(0.0, 1.0),
        (Some(_), Some(_)) => 0.5,
        (Some(_), None) => 1.0,
        (None, Some(_)) => 0.0,
        (None, None) => return None,
    };
    let centre = 0.5 * (lo + hi);
    let mut rec = WindowRecord {
        total: 0.0,
        precursor: 0.0,
        hidden: 0.0,
    };
    for (scan, w) in [(prev, weight_prev), (next, 1.0 - weight_prev)] {
        let Some(s) = scan else { continue };
        if w <= 0.0 {
            continue;
        }
        let (total, precursor) = window_sums(s.peaks, lo, hi, mono_mz, charge);
        rec.total += w * total;
        rec.precursor += w * precursor;
        rec.hidden += w * s.detection_limit as f64 * centroid_density(s.peaks, centre) * (hi - lo);
    }
    Some(rec)
}

#[derive(Debug, Clone, PartialEq)]
pub struct InterferenceModel {
    pub precursor: [f64; 3],
    pub co_isolated: f64,
    pub hidden: f64,
    pub n: usize,
    pub r2_log: f64,
}

fn charge_class(z: u8) -> usize {
    match z {
        0..=2 => 0,
        3 => 1,
        _ => 2,
    }
}

fn design_row(s: &ScanInput) -> Option<[f64; N_COEF]> {
    let w = s.window?;
    if !(s.pic.is_finite() && s.pic > 0.0) {
        return None;
    }
    let f = w.precursor_fraction();
    let mut row = [0.0; N_COEF];
    row[charge_class(s.charge)] = s.pic * f;
    row[3] = s.pic * (1.0 - f);
    row[4] = if w.hidden.is_finite() { w.hidden } else { 0.0 };
    Some(row)
}

fn summed(r: &[f32]) -> f64 {
    r.iter().map(|&v| (v as f64).max(0.0)).sum()
}

fn solve(rows: &[[f64; N_COEF]], y: &[f64], weight: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let a: Vec<f64> = rows
        .iter()
        .zip(weight)
        .flat_map(|(row, w)| row.map(|v| v * w))
        .collect();
    let b: Vec<f64> = y.iter().zip(weight).map(|(v, w)| v * w).collect();
    let beta = nnls(&a, y.len(), N_COEF, &b, 50 * N_COEF);
    let predicted = rows
        .iter()
        .map(|row| dot(row, &beta).max(f64::MIN_POSITIVE))
        .collect();
    (beta, predicted)
}

fn least_deviation_weights(y: &[f64], predicted: &[f64], scale: &[f64]) -> Vec<f64> {
    y.iter()
        .zip(predicted)
        .zip(scale)
        .map(|((y, p), s)| 1.0 / (s * ((y - p).abs() / s).max(MIN_DEVIATION).sqrt()))
        .collect()
}

fn bisquare_weights(y: &[f64], predicted: &[f64]) -> Option<Vec<f64>> {
    let resid: Vec<f64> = y.iter().zip(predicted).map(|(y, p)| (y / p).ln()).collect();
    let (centre, raw_mad) = median_mad(&resid, Even::Upper)?;
    let mad = (MAD_TO_SD * raw_mad).max(MIN_MAD);
    Some(
        resid
            .iter()
            .zip(predicted)
            .map(|(r, p)| {
                let u = (r - centre) / (BISQUARE_K * mad);
                (1.0 - u * u).max(0.0) / p
            })
            .collect(),
    )
}

impl InterferenceModel {
    pub fn fit(scans: &[ScanInput]) -> Option<Self> {
        let mut rows = Vec::with_capacity(scans.len());
        let mut y = Vec::with_capacity(scans.len());
        let mut current = Vec::with_capacity(scans.len());
        let mut yields: [Vec<f64>; 3] = Default::default();
        for s in scans {
            let total = summed(&s.reporters);
            if let Some(row) = design_row(s).filter(|_| total > 0.0) {
                rows.push(row);
                y.push(total);
                current.push((charge_class(s.charge), s.pic));
                yields[charge_class(s.charge)].push(total / s.pic);
            }
        }
        let m = rows.len();
        if m < MIN_FIT_SCANS {
            return None;
        }
        let start = yields.map(|mut class| median_mut(&mut class, Even::Upper));
        let scale = current
            .iter()
            .map(|&(class, pic)| Some(pic * start[class]?))
            .collect::<Option<Vec<f64>>>()?;
        let level: Vec<f64> = scale.iter().map(|s| 1.0 / s).collect();
        let (mut beta, mut predicted) = solve(&rows, &y, &level);
        for _ in 1..START_ROUNDS {
            let weight = least_deviation_weights(&y, &predicted, &scale);
            (beta, predicted) = solve(&rows, &y, &weight);
        }
        for _ in 0..ROBUST_ROUNDS {
            let weight = bisquare_weights(&y, &predicted)?;
            (beta, predicted) = solve(&rows, &y, &weight);
        }
        if beta.iter().all(|&v| v <= 0.0) {
            return None;
        }
        let logs: Vec<(f64, f64)> = y
            .iter()
            .zip(&predicted)
            .map(|(t, p)| (t.ln(), p.ln()))
            .collect();
        let mean = logs.iter().map(|l| l.0).sum::<f64>() / m as f64;
        let ss_tot: f64 = logs.iter().map(|l| (l.0 - mean).powi(2)).sum();
        let ss_res: f64 = logs.iter().map(|l| (l.0 - l.1).powi(2)).sum();
        Some(Self {
            precursor: [beta[0], beta[1], beta[2]],
            co_isolated: beta[3],
            hidden: beta[4],
            n: m,
            r2_log: if ss_tot > 0.0 {
                1.0 - ss_res / ss_tot
            } else {
                0.0
            },
        })
    }

    pub fn interference(&self, scan: &ScanInput) -> Option<f64> {
        let row = design_row(scan)?;
        let beta = self.coefficients();
        let predicted = dot(&row, &beta);
        if predicted <= 0.0 {
            return None;
        }
        let own = row[charge_class(scan.charge)] * beta[charge_class(scan.charge)];
        Some((1.0 - own / predicted).clamp(0.0, MAX_INTERFERENCE))
    }

    fn coefficients(&self) -> [f64; N_COEF] {
        [
            self.precursor[0],
            self.precursor[1],
            self.precursor[2],
            self.co_isolated,
            self.hidden,
        ]
    }
}

fn dot(row: &[f64; N_COEF], beta: &[f64]) -> f64 {
    row.iter().zip(beta).map(|(a, b)| a * b).sum()
}

pub fn background_profile(scans: &[ScanInput]) -> Option<Vec<f64>> {
    let n = scans.first()?.reporters.len();
    let mut sum = vec![0.0f64; n];
    for s in scans.iter().filter(|s| s.reporters.len() == n) {
        for (acc, &v) in sum.iter_mut().zip(&s.reporters) {
            *acc += (v as f64).max(0.0);
        }
    }
    let total: f64 = sum.iter().sum();
    (total > 0.0).then(|| sum.iter().map(|v| v / total).collect())
}

#[derive(Debug, Clone, PartialEq)]
pub struct Unmixed {
    pub interference: f32,
    pub reporters: Vec<f32>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Strength {
    Fixed(f64),
    Learned,
}

fn raw_shares(reporters: &[f32]) -> Option<Vec<f64>> {
    let total = summed(reporters);
    (total > 0.0).then(|| {
        reporters
            .iter()
            .map(|&v| (v as f64).max(0.0) / total)
            .collect()
    })
}

pub fn learn_strength(scans: &[ScanInput], eil: &[Option<f64>], profile: &[f64]) -> Option<f64> {
    let n = profile.len();
    let mut groups: std::collections::BTreeMap<u32, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, s) in scans.iter().enumerate() {
        if let (Some(g), Some(_)) = (s.protein, eil[i]) {
            if s.reporters.len() == n && summed(&s.reporters) > 0.0 {
                groups.entry(g).or_default().push(i);
            }
        }
    }
    struct Term {
        q: Vec<f64>,
        r: Vec<f64>,
        e_ref: f64,
        e: f64,
        w: f64,
    }
    let mut terms: Vec<Term> = Vec::new();
    for members in groups.values().filter(|m| m.len() >= 2) {
        let q: Vec<Vec<f64>> = members
            .iter()
            .map(|&i| raw_shares(&scans[i].reporters).unwrap_or_else(|| vec![0.0; n]))
            .collect();
        let e: Vec<f64> = members.iter().map(|&i| eil[i].unwrap_or(0.0)).collect();
        let c: Vec<f64> = e.iter().map(|e| (1.0 - e).powi(2)).collect();
        let mass: f64 = c.iter().sum();
        let mut sum_q = vec![0.0; n];
        for (qk, ck) in q.iter().zip(&c) {
            for (a, &v) in sum_q.iter_mut().zip(qk) {
                *a += ck * v;
            }
        }
        let sum_e: f64 = c.iter().zip(&e).map(|(c, e)| c * e).sum();
        for (k, qk) in q.into_iter().enumerate() {
            let c_ref = mass - c[k];
            if c_ref <= 0.0 {
                continue;
            }
            terms.push(Term {
                r: sum_q
                    .iter()
                    .zip(&qk)
                    .map(|(&a, &v)| (a - c[k] * v) / c_ref)
                    .collect(),
                q: qk,
                e_ref: (sum_e - c[k] * e[k]) / c_ref,
                e: e[k],
                w: c_ref / (c_ref + 1.0),
            });
        }
    }
    let mut lambda = 1.0f64;
    let mut info = (0.0f64, 0.0f64);
    for _ in 0..SLOPE_ROUNDS {
        let (mut num, mut den) = (0.0f64, 0.0f64);
        info = (0.0, 0.0);
        for t in &terms {
            let keep = 1.0 - lambda * t.e_ref;
            let (mut xy, mut xx) = (0.0, 0.0);
            for ((&b, &r), &q) in profile.iter().zip(&t.r).zip(&t.q) {
                let clean = (r - lambda * t.e_ref * b) / keep;
                let x = t.e * (b - clean);
                xy += x * (q - clean);
                xx += x * x;
            }
            num += t.w * xy;
            den += t.w * xx;
            info.0 += t.w * xx;
            info.1 += (t.w * xx) * (t.w * xx);
        }
        if den <= 0.0 {
            return None;
        }
        lambda = (num / den).clamp(0.0, 1.0);
    }
    (info.0 * info.0 / info.1 >= MIN_FIT_SCANS as f64).then_some(lambda)
}

#[derive(Debug, Clone, PartialEq)]
pub struct UnmixRun {
    pub model: Option<InterferenceModel>,
    pub strength: f64,
    /// The run's mean channel profile, which the interference is removed with.
    pub background: Vec<f64>,
    pub scans: Vec<Option<Unmixed>>,
}

impl UnmixRun {
    /// The unmixed reporters of a scan of the run that the model was not fitted on; `None`
    /// without a model or an isolation-window record.
    pub fn unmix(&self, scan: &ScanInput) -> Option<Unmixed> {
        let interference = self.model.as_ref()?.interference(scan)?;
        Some(remove(scan, interference, self.strength, &self.background))
    }
}

/// The reporters of `scan` less the share `interference` of their sum, times `strength`, spread
/// over the channels as in the `background` profile.
fn remove(scan: &ScanInput, interference: f64, strength: f64, background: &[f64]) -> Unmixed {
    let total = summed(&scan.reporters);
    let reporters = scan
        .reporters
        .iter()
        .zip(background)
        .map(|(&v, &p)| ((v as f64) - strength * interference * total * p).max(0.0) as f32)
        .collect();
    Unmixed {
        interference: interference as f32,
        reporters,
    }
}

pub fn unmix_run(scans: &[ScanInput], strength: Strength) -> UnmixRun {
    let fitted = InterferenceModel::fit(scans).zip(background_profile(scans));
    let Some((model, profile)) = fitted else {
        return UnmixRun {
            model: None,
            strength: 0.0,
            background: Vec::new(),
            scans: vec![None; scans.len()],
        };
    };
    let eil: Vec<Option<f64>> = scans.iter().map(|s| model.interference(s)).collect();
    let lambda = match strength {
        Strength::Fixed(l) => l.clamp(0.0, 1.0),
        Strength::Learned => learn_strength(scans, &eil, &profile).unwrap_or(1.0),
    };
    let out = scans
        .iter()
        .zip(&eil)
        .map(|(s, eil)| eil.map(|eil| remove(s, eil, lambda, &profile)))
        .collect();
    UnmixRun {
        model: Some(model),
        strength: lambda,
        background: profile,
        scans: out,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn survey(rt: f64, peaks: &[(f64, f32)]) -> Survey<'_> {
        Survey {
            rt,
            peaks,
            detection_limit: 10.0,
        }
    }

    #[test]
    fn window_record_interpolates_between_the_bordering_scans() {
        let before = [
            (499.0, 5.0f32),
            (500.0, 100.0),
            (500.2, 50.0),
            (500.5017, 50.0),
        ];
        let after = [(500.0, 300.0f32), (500.2, 50.0), (500.5017, 150.0)];
        let rec = window_record(
            Some(survey(10.0, &before)),
            Some(survey(20.0, &after)),
            15.0,
            499.8,
            500.6,
            500.0,
            2,
        )
        .unwrap();
        assert!((rec.precursor - 300.0).abs() < 1e-9, "{rec:?}");
        assert!((rec.total - 350.0).abs() < 1e-9, "{rec:?}");
        assert!((rec.precursor_fraction() - 300.0 / 350.0).abs() < 1e-12);
        let dens_before = 4.0 / 10.0;
        let dens_after = 3.0 / 10.0;
        let expect = 0.5 * 10.0 * dens_before * 0.8 + 0.5 * 10.0 * dens_after * 0.8;
        assert!((rec.hidden - expect).abs() < 1e-9, "{rec:?}");
    }

    #[test]
    fn window_record_needs_a_bordering_scan_and_a_window() {
        assert_eq!(window_record(None, None, 1.0, 1.0, 2.0, 1.5, 2), None);
        let p = [(500.0, 1.0f32)];
        assert_eq!(
            window_record(Some(survey(0.0, &p)), None, 1.0, 2.0, 2.0, 1.5, 2),
            None
        );
        let one = window_record(Some(survey(0.0, &p)), None, 1.0, 499.0, 501.0, 500.0, 1).unwrap();
        assert_eq!(one.precursor_fraction(), 1.0);
    }

    fn synthetic(n: usize) -> Vec<ScanInput> {
        let (a, b, c) = (1.0, 0.5, 2.0);
        (0..n)
            .map(|i| {
                let pic = 1e5 * (1.0 + (i % 7) as f64);
                let f = 0.3 + 0.7 * ((i * 37) % 100) as f64 / 100.0;
                let hidden = 1e4 * ((i * 13) % 5) as f64;
                let total = a * pic * f + b * pic * (1.0 - f) + c * hidden;
                let reporters = vec![(total / 4.0) as f32; 4];
                ScanInput {
                    charge: 2,
                    reporters,
                    pic,
                    window: Some(WindowRecord {
                        total: 1000.0,
                        precursor: 1000.0 * f,
                        hidden,
                    }),
                    protein: None,
                }
            })
            .collect()
    }

    #[test]
    fn fit_recovers_the_generating_model() {
        let scans = synthetic(400);
        let m = InterferenceModel::fit(&scans).unwrap();
        assert!((m.precursor[0] - 1.0).abs() < 1e-6, "{m:?}");
        assert!((m.co_isolated - 0.5).abs() < 1e-6, "{m:?}");
        assert!((m.hidden - 2.0).abs() < 1e-6, "{m:?}");
        assert!(m.r2_log > 0.999, "{m:?}");
        let s = &scans[5];
        let w = s.window.unwrap();
        let f = w.precursor_fraction();
        let own = s.pic * f;
        let total = own + 0.5 * s.pic * (1.0 - f) + 2.0 * w.hidden;
        let eil = m.interference(s).unwrap();
        assert!((eil - (1.0 - own / total).min(MAX_INTERFERENCE)).abs() < 1e-6);
    }

    #[test]
    fn nearly_empty_scans_do_not_pull_the_yields_to_zero() {
        let mut scans = synthetic(400);
        for s in scans.iter_mut().step_by(20) {
            for r in &mut s.reporters {
                *r *= 1e-3;
            }
        }
        let m = InterferenceModel::fit(&scans).unwrap();
        assert!((m.precursor[0] - 1.0).abs() < 1e-6, "{m:?}");
        assert!((m.co_isolated - 0.5).abs() < 1e-6, "{m:?}");
        assert!((m.hidden - 2.0).abs() < 1e-6, "{m:?}");
    }

    fn mostly_pure(every: usize) -> Vec<ScanInput> {
        (0..400)
            .map(|i| {
                let share = if i % every == 0 { 0.5 } else { 1.0 };
                let total = 1e5 * (share + 0.5 * (1.0 - share));
                ScanInput {
                    charge: 2,
                    reporters: vec![(total / 4.0) as f32; 4],
                    pic: 1e5,
                    window: Some(WindowRecord {
                        total: 1000.0,
                        precursor: 1000.0 * share,
                        hidden: 0.0,
                    }),
                    protein: None,
                }
            })
            .collect()
    }

    fn assert_co_isolated_yield(scans: &[ScanInput], unchanged: usize) {
        let m = InterferenceModel::fit(scans).unwrap();
        assert!((m.precursor[0] - 1.0).abs() < 1e-6, "{m:?}");
        assert!((m.co_isolated - 0.5).abs() < 1e-6, "{m:?}");
        let interference = m.interference(&scans[unchanged]).unwrap();
        assert!((interference - 1.0 / 3.0).abs() < 1e-6, "{interference}");
    }

    #[test]
    fn a_run_of_mostly_pure_scans_keeps_the_co_isolated_yield() {
        assert_co_isolated_yield(&mostly_pure(4), 0);
    }

    #[test]
    fn one_bright_scan_does_not_hide_the_co_isolated_yield() {
        let mut scans = mostly_pure(10);
        for r in &mut scans[0].reporters {
            *r *= 1000.0 / 75.0;
        }
        assert_co_isolated_yield(&scans, 10);
    }

    fn two_charges() -> Vec<ScanInput> {
        synthetic(400)
            .into_iter()
            .enumerate()
            .map(|(i, scan)| {
                let (charge, own) = if i % 4 == 0 { (4, 0.15) } else { (2, 1.0) };
                let precursor = 800.0 + 2.0 * ((i * 37) % 100) as f64;
                let share = precursor / 1000.0;
                let total = scan.pic * (own * share + 0.5 * (1.0 - share));
                ScanInput {
                    charge,
                    reporters: vec![(total / 4.0) as f32; 4],
                    window: Some(WindowRecord {
                        total: 1000.0,
                        precursor,
                        hidden: 0.0,
                    }),
                    ..scan
                }
            })
            .collect()
    }

    fn assert_two_charges(scans: &[ScanInput], unchanged: usize) {
        let m = InterferenceModel::fit(scans).unwrap();
        assert!((m.precursor[0] - 1.0).abs() < 1e-6, "{m:?}");
        assert!((m.precursor[2] - 0.15).abs() < 1e-6, "{m:?}");
        assert!((m.co_isolated - 0.5).abs() < 1e-6, "{m:?}");
        let share = scans[unchanged].window.unwrap().precursor_fraction();
        let foreign = 0.5 * (1.0 - share);
        let expect = foreign / (0.15 * share + foreign);
        let interference = m.interference(&scans[unchanged]).unwrap();
        assert!((interference - expect).abs() < 1e-6, "{interference}");
    }

    #[test]
    fn a_minority_charge_keeps_its_lower_yield() {
        assert_two_charges(&two_charges(), 0);
    }

    #[test]
    fn bright_scans_do_not_remove_a_minority_charge() {
        let mut scans = two_charges();
        for s in scans.iter_mut().step_by(20) {
            for r in &mut s.reporters {
                *r *= 20.0;
            }
        }
        assert_two_charges(&scans, 4);
    }

    #[test]
    fn too_few_scans_are_not_fitted() {
        let run = unmix_run(&synthetic(MIN_FIT_SCANS - 1), Strength::Fixed(1.0));
        assert!(run.model.is_none());
        assert!(run.scans.iter().all(Option::is_none));
    }

    #[test]
    fn interference_is_removed_with_the_run_profile() {
        let mut scans = synthetic(400);
        scans[0].reporters = vec![400.0, 100.0, 100.0, 100.0];
        let run = unmix_run(&scans, Strength::Fixed(1.0));
        let (model, out) = (run.model.unwrap(), run.scans);
        let eil = model.interference(&scans[0]).unwrap();
        let profile = background_profile(&scans).unwrap();
        let u = out[0].as_ref().unwrap();
        assert!((u.interference as f64 - eil).abs() < 1e-6);
        for (k, (&v, &p)) in scans[0].reporters.iter().zip(&profile).enumerate() {
            let expect = ((v as f64) - eil * 700.0 * p).max(0.0);
            assert!((u.reporters[k] as f64 - expect).abs() < 1e-2, "{k}");
        }
        assert!(u.reporters[1] / u.reporters[0] < 0.25);
    }

    #[test]
    fn a_scan_outside_the_fit_is_unmixed_as_one_inside_it() {
        let scans = synthetic(400);
        for strength in [Strength::Fixed(1.0), Strength::Learned] {
            let run = unmix_run(&scans, strength);
            assert!(run.scans.iter().any(Option::is_some));
            for (scan, fitted) in scans.iter().zip(&run.scans) {
                assert_eq!(run.unmix(scan), *fitted);
            }
        }
        let few = unmix_run(&scans[..MIN_FIT_SCANS - 1], Strength::Learned);
        assert_eq!(few.unmix(&scans[0]), None);
    }

    #[test]
    fn scans_without_a_window_record_are_left_out() {
        let mut scans = synthetic(400);
        scans[3].window = None;
        let out = unmix_run(&scans, Strength::Fixed(1.0)).scans;
        assert!(out[3].is_none());
        assert!(out[4].is_some());
    }

    fn proteins(share: f64) -> (Vec<ScanInput>, Vec<Option<f64>>, Vec<f64>) {
        let bg = vec![0.25; 4];
        let mut scans = Vec::new();
        let mut eil = Vec::new();
        for i in 0..300usize {
            let g = i % 30;
            let mut truth = [0.1; 4];
            truth[g % 4] = 0.7;
            let e = 0.05 + 0.7 * ((i * 53) % 100) as f64 / 100.0;
            let mix = share * e;
            let reporters = (0..4)
                .map(|k| (1000.0 * ((1.0 - mix) * truth[k] + mix * bg[k])) as f32)
                .collect();
            scans.push(ScanInput {
                charge: 2,
                reporters,
                pic: 1.0,
                window: None,
                protein: Some(g as u32),
            });
            eil.push(Some(e));
        }
        (scans, eil, bg)
    }

    #[test]
    fn learned_strength_is_full_when_the_interference_is_real() {
        let (scans, eil, bg) = proteins(1.0);
        let l = learn_strength(&scans, &eil, &bg).unwrap();
        assert!((l - 1.0).abs() < 0.02, "{l}");
    }

    #[test]
    fn learned_strength_follows_the_share_that_is_real() {
        let (scans, eil, bg) = proteins(0.5);
        let l = learn_strength(&scans, &eil, &bg).unwrap();
        assert!((l - 0.5).abs() < 0.05, "{l}");
    }

    #[test]
    fn learned_strength_is_zero_when_the_estimates_are_noise() {
        let (scans, eil, bg) = proteins(0.0);
        let l = learn_strength(&scans, &eil, &bg).unwrap();
        assert!(l < 0.05, "{l}");
    }

    #[test]
    fn learned_strength_needs_scans_that_share_proteins() {
        let (mut scans, eil, bg) = proteins(1.0);
        for (i, s) in scans.iter_mut().enumerate() {
            s.protein = Some(i as u32);
        }
        assert_eq!(learn_strength(&scans, &eil, &bg), None);
    }
}
