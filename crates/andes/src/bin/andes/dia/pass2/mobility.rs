//! Ion mobility for pass 2 (diaPASEF): each nominee's measured apex 1/K0 against its predicted
//! 1/K0 under a per-run calibration learned from the run's confident targets, as the
//! `p2_im_err` and `p2_im_missing` columns. They exist only when a CCS source predicted the
//! nominees.

use std::collections::BTreeMap;

use model::stats::{median_mad, median_mut, Even, MAD_TO_SD};
use quant::Ms1RunIndex;
use rayon::prelude::*;

use super::{confident, ms1, window_by, Nominee, Pass2, Place};

/// The mobility columns of the pass-2 table, after the joint-model columns.
pub(crate) const COLUMNS: [&str; 2] = ["p2_im_err", "p2_im_missing"];
/// Calibration pairs (confident targets with a predicted and a measured 1/K0) a run needs for
/// a linear fit, slope and offset.
const MIN_FIT_PAIRS: usize = 200;
/// Calibration pairs a run needs for an offset-only fit (slope 1); with fewer the run has no
/// calibration and its rows have no `p2_im_err`.
const MIN_OFFSET_PAIRS: usize = 50;
/// Floor (Vs/cm2) of a run's 1/K0 residual spread.
const MIN_SIGMA_K0: f64 = 0.002;
/// Cap (sigmas) of `p2_im_err`.
const IM_ERR_CAP_SIGMAS: f64 = 10.0;
/// Most reweighting iterations of the L1 line fit.
const L1_MAX_ITERATIONS: usize = 60;
/// Change of the slope (dimensionless) and of the offset (Vs/cm2) below which the L1 line fit
/// has converged.
const L1_CONVERGED: f64 = 1e-9;
/// Floor (Vs/cm2) of an absolute residual in the L1 weights, so a point on the line gets a
/// finite weight.
const L1_MIN_RESID_K0: f64 = 1e-4;

/// A run's map from predicted to measured 1/K0 (`a * pred + b`, Vs/cm2) and the robust spread
/// `sigma` (Vs/cm2) of the measured values around it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct K0Calibration {
    pub(super) a: f64,
    pub(super) b: f64,
    pub(super) sigma: f64,
    /// Slope and offset were fitted; otherwise the slope is 1 and only the offset was fitted.
    pub(super) linear: bool,
}

impl K0Calibration {
    fn apply(&self, pred: f64) -> f64 {
        self.a * pred + self.b
    }
}

/// The calibration of `pairs` (predicted, measured 1/K0): an L1 line with at least
/// [`MIN_FIT_PAIRS`] pairs, the median offset at slope 1 with at least [`MIN_OFFSET_PAIRS`],
/// else `None`. `sigma` is the MAD of the residuals as a standard deviation, at least
/// [`MIN_SIGMA_K0`]. The pairs must be finite.
pub(super) fn calibrate(pairs: &[(f64, f64)]) -> Option<K0Calibration> {
    if pairs.len() < MIN_OFFSET_PAIRS {
        return None;
    }
    let line = if pairs.len() >= MIN_FIT_PAIRS {
        l1_line(pairs)
    } else {
        None
    };
    let (a, b, linear) = match line {
        Some((a, b)) => (a, b, true),
        None => {
            let mut d: Vec<f64> = pairs.iter().map(|&(p, m)| m - p).collect();
            (1.0, median_mut(&mut d, Even::Mean)?, false)
        }
    };
    let resid: Vec<f64> = pairs.iter().map(|&(p, m)| m - (a * p + b)).collect();
    let (_, mad) = median_mad(&resid, Even::Mean)?;
    Some(K0Calibration {
        a,
        b,
        sigma: (MAD_TO_SD * mad).max(MIN_SIGMA_K0),
        linear,
    })
}

/// Weighted least-squares line `(slope, offset)` of `pairs` with weights `w`; `None` when the
/// predicted values have no weighted spread.
fn weighted_line(pairs: &[(f64, f64)], w: &[f64]) -> Option<(f64, f64)> {
    let (mut s, mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (&(x, y), &wi) in pairs.iter().zip(w) {
        s += wi;
        sx += wi * x;
        sy += wi * y;
        sxx += wi * x * x;
        sxy += wi * x * y;
    }
    let det = s * sxx - sx * sx;
    (det.is_finite() && det > 0.0).then(|| {
        let a = (s * sxy - sx * sy) / det;
        (a, (sy - a * sx) / s)
    })
}

/// Least-absolute-deviation line `(slope, offset)` of `pairs` by iteratively reweighted least
/// squares: weights `1 / max(|residual|, L1_MIN_RESID_K0)`, at most [`L1_MAX_ITERATIONS`]
/// rounds, stopping when slope and offset move by less than [`L1_CONVERGED`].
fn l1_line(pairs: &[(f64, f64)]) -> Option<(f64, f64)> {
    let mut w = vec![1.0; pairs.len()];
    let (mut a, mut b) = weighted_line(pairs, &w)?;
    for _ in 0..L1_MAX_ITERATIONS {
        for (wi, &(x, y)) in w.iter_mut().zip(pairs) {
            *wi = (y - (a * x + b)).abs().max(L1_MIN_RESID_K0).recip();
        }
        let (na, nb) = weighted_line(pairs, &w)?;
        let converged = (na - a).abs() < L1_CONVERGED && (nb - b).abs() < L1_CONVERGED;
        (a, b) = (na, nb);
        if converged {
            break;
        }
    }
    Some((a, b))
}

/// `p2_im_err` and `p2_im_missing` of one run's rows from their predicted 1/K0 `pred` and
/// measured apex 1/K0 `meas`: `|meas - cal(pred)| / sigma`, capped at [`IM_ERR_CAP_SIGMAS`].
/// A row without both values, or every row without `cal`, is missing and gets the median of
/// the run's other rows (0 when none has a value); targets and decoys are treated alike.
pub(super) fn run_columns(
    pred: &[f64],
    meas: &[Option<f64>],
    cal: Option<&K0Calibration>,
) -> (Vec<f32>, Vec<f32>) {
    let vals: Vec<Option<f64>> = pred
        .iter()
        .zip(meas)
        .map(|(&p, m)| {
            let c = cal?;
            let m = m.filter(|v| v.is_finite())?;
            p.is_finite()
                .then(|| ((m - c.apply(p)).abs() / c.sigma).min(IM_ERR_CAP_SIGMAS))
        })
        .collect();
    let mut present: Vec<f64> = vals.iter().flatten().copied().collect();
    let fill = median_mut(&mut present, Even::Mean).unwrap_or(0.0);
    let err = vals.iter().map(|v| v.unwrap_or(fill) as f32).collect();
    let missing = vals.iter().map(|v| f32::from(u8::from(v.is_none()))).collect();
    (err, missing)
}

/// Adds the [`COLUMNS`] to `p2`, the pass-2 columns of `noms`, run by run: the measured apex
/// 1/K0 of every row inside a window at its `p2_rtstar` ([`ms1::apex_mobility`], with the run's
/// MS1 tolerance and scan half-window), the run's calibration from its confident own targets
/// ([`calibrate`]), then [`run_columns`]. A run without MS1 ion mobility has no calibration.
/// Logs one calibration line per run.
pub(crate) fn add_mobility(noms: &[Nominee], p2: &mut Pass2, ms1: &[Option<Ms1RunIndex>]) {
    let n = noms.len();
    let (ok, rt_star) = (p2.col("p2_ok"), p2.col("p2_rtstar"));
    let mut err = vec![0f32; n];
    let mut missing = vec![0f32; n];
    let mut by_run: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, nom) in noms.iter().enumerate() {
        by_run.entry(nom.run).or_default().push(i);
    }
    for (run, idx) in by_run {
        let source = ms1
            .get(run as usize)
            .and_then(Option::as_ref)
            .filter(|m| m.has_mobility())
            .zip(p2.ms1_window.get(run as usize).copied());
        let meas: Vec<Option<f64>> = idx
            .par_iter()
            .map(|&i| {
                let (m1, (ppm, half)) = source?;
                if ok[i] > 0.0 {
                    ms1::apex_mobility(m1, &noms[i], f64::from(rt_star[i]), ppm, half)
                } else {
                    None
                }
            })
            .collect();
        let pairs: Vec<(f64, f64)> = idx
            .iter()
            .zip(&meas)
            .filter_map(|(&i, m)| {
                let nom = &noms[i];
                let own_target = !nom.decoy && !nom.xfer && nom.confident;
                let m = m.filter(|v| v.is_finite())?;
                (own_target && nom.pred_k0.is_finite()).then_some((nom.pred_k0, m))
            })
            .collect();
        let cal = calibrate(&pairs);
        match (&cal, source.is_some()) {
            (Some(c), _) => log::info!(
                target: "dia",
                "run {run}: mobility calibration 1/K0 = {:.4} * pred {:+.4} (pairs {}{}, \
                 sigma {:.4} Vs/cm2)",
                c.a,
                c.b,
                pairs.len(),
                if c.linear { "" } else { ", offset only" },
                c.sigma
            ),
            (None, true) => log::info!(
                target: "dia",
                "run {run}: no mobility calibration (pairs {} < {MIN_OFFSET_PAIRS})",
                pairs.len()
            ),
            (None, false) => log::info!(
                target: "dia",
                "run {run}: no mobility calibration (no MS1 ion mobility)"
            ),
        }
        let pred: Vec<f64> = idx.iter().map(|&i| noms[i].pred_k0).collect();
        let (e, m) = run_columns(&pred, &meas, cal.as_ref());
        for (k, &i) in idx.iter().enumerate() {
            err[i] = e[k];
            missing[i] = m[k];
        }
    }
    p2.mobility = Some([err, missing]);
}

/// A charge sibling: added for another charge of a nominated peptidoform, so it has no
/// nominating mobility window, and it has a predicted 1/K0.
fn placeable_sibling(n: &Nominee) -> bool {
    n.xfer && !n.mobility.is_finite() && n.pred_k0.is_finite()
}

/// Places run `run`'s charge siblings among `places` (`at[k]` is the window of `noms[k]`, from
/// [`super::window_of`]): each goes to the window whose 1/K0 range holds its calibrated
/// predicted 1/K0, the m/z window first as before. The calibration is [`calibrate`] of
/// (predicted 1/K0, centre 1/K0 of the window) over the run's confident own targets, applied
/// alike to targets and decoys. Without windows that carry a 1/K0 range, without siblings or
/// without a calibration, `at` is unchanged.
pub(super) fn place_siblings(
    run: usize,
    places: &[Place],
    noms: &[&Nominee],
    at: &mut [Option<usize>],
) {
    if places.iter().all(|p| p.k0.is_none()) || !noms.iter().any(|n| placeable_sibling(n)) {
        return;
    }
    let pairs: Vec<(f64, f64)> = noms
        .iter()
        .zip(at.iter())
        .filter_map(|(n, w)| {
            let (lo, hi) = places.get((*w)?)?.k0?;
            let own = confident(n) && !n.decoy && n.mobility.is_finite();
            (own && n.pred_k0.is_finite()).then_some((n.pred_k0, 0.5 * (lo + hi)))
        })
        .collect();
    let Some(cal) = calibrate(&pairs) else {
        log::info!(
            target: "dia",
            "run {run}: charge siblings placed by m/z only ({} slice pairs, too few for a \
             1/K0 calibration)",
            pairs.len()
        );
        return;
    };
    let (mut placed, mut moved) = (0usize, 0usize);
    for (n, w) in noms.iter().zip(at.iter_mut()) {
        if !placeable_sibling(n) {
            continue;
        }
        let k = window_by(places, n.prec_mz, cal.apply(n.pred_k0), |p| p.k0);
        placed += usize::from(k.is_some());
        moved += usize::from(k != *w);
        *w = k;
    }
    log::info!(
        target: "dia",
        "run {run}: {placed} charge siblings placed by predicted 1/K0 = {:.4} * pred {:+.4} \
         (slice pairs {}{}, sigma {:.4} Vs/cm2), {moved} in another mobility slice than by m/z \
         alone",
        cal.a,
        cal.b,
        pairs.len(),
        if cal.linear { "" } else { ", offset only" },
        cal.sigma
    );
}
