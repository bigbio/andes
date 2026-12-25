//! Per-run retention-time calibration for DIA pass 2: cubic ridge regression of observed apex RT
//! on predicted RT and amino-acid composition over a run's confident targets, plus the robust
//! MAD-based spread estimator shared with mass-error calibration.

use model::stats::MAD_TO_SD;

use super::{confident, Nominee};

/// L2 regularisation added to the diagonal of the RT ridge normal matrix (dimensionless).
const RIDGE_LAMBDA: f64 = 1e-3;
/// Pivot magnitude below which the RT ridge system counts as singular.
const PIVOT_MIN: f64 = 1e-12;
/// Canonical residue letters whose per-peptide counts enter the RT ridge design matrix.
const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
/// Share of a run's nominee RT span used as the fallback RT prior spread when a run has too few
/// confident targets to measure it: 0.5 min on a 15-min gradient (dimensionless).
const RT_SIGMA_FALLBACK_SPAN: f64 = 1.0 / 30.0;
/// Last-resort RT prior spread (min) when a run has too few confident targets and its nominee RT
/// span is not finite and positive.
const RT_SIGMA_FALLBACK_MIN: f64 = 0.5;
/// Number of RT ridge design terms: cubic predicted-RT basis (4) plus 20 residue counts.
const RT_TERMS: usize = 4 + 20;

/// Ridge fit of the observed apex RT on predicted RT (cubic) and residue counts over the
/// confident targets of one run; returns the calibrated RT of every nominee given and the
/// robust spread (min) of the fit residuals.
pub(super) fn calibrate_rt(noms: &[&Nominee]) -> (Vec<f64>, f64) {
    let design = |n: &Nominee| -> [f64; RT_TERMS] {
        let mut x = [0.0; RT_TERMS];
        let p = n.pred_rt;
        x[0] = 1.0;
        x[1] = p;
        x[2] = p * p;
        x[3] = p * p * p;
        for b in n.seq.bytes() {
            if let Some(k) = AA.iter().position(|&a| a == b) {
                x[4 + k] += 1.0;
            }
        }
        x
    };
    let mut a = [[0.0f64; RT_TERMS]; RT_TERMS];
    let mut v = [0.0f64; RT_TERMS];
    let mut n_fit = 0usize;
    for n in noms.iter().filter(|n| rt_fit_member(n)) {
        let x = design(n);
        for i in 0..RT_TERMS {
            v[i] += x[i] * n.apex_rt;
            for j in 0..RT_TERMS {
                a[i][j] += x[i] * x[j];
            }
        }
        n_fit += 1;
    }
    let beta = if n_fit > RT_TERMS {
        for (i, row) in a.iter_mut().enumerate() {
            row[i] += RIDGE_LAMBDA;
        }
        solve(a, v)
    } else {
        None
    };
    let cal: Vec<f64> = noms
        .iter()
        .map(|n| match beta {
            Some(b) => design(n).iter().zip(b.iter()).map(|(x, c)| x * c).sum(),
            None => n.pred_rt,
        })
        .collect();
    let mut res: Vec<f64> = noms
        .iter()
        .zip(&cal)
        .filter(|(n, _)| rt_fit_member(n))
        .map(|(n, c)| n.apex_rt - c)
        .collect();
    let sigma = robust_sigma(&mut res).unwrap_or_else(|| fallback_sigma(noms));
    (cal, sigma)
}

/// Fallback RT prior spread (min) when a run has too few confident targets:
/// [`RT_SIGMA_FALLBACK_SPAN`] times the finite `apex_rt` span of the run's own nominees, or
/// [`RT_SIGMA_FALLBACK_MIN`] when that span is not finite and positive.
fn fallback_sigma(noms: &[&Nominee]) -> f64 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for n in noms.iter().filter(|n| !n.xfer && n.apex_rt.is_finite()) {
        lo = lo.min(n.apex_rt);
        hi = hi.max(n.apex_rt);
    }
    let span = hi - lo;
    if span.is_finite() && span > 0.0 {
        RT_SIGMA_FALLBACK_SPAN * span
    } else {
        RT_SIGMA_FALLBACK_MIN
    }
}

/// `MAD_TO_SD` x median absolute deviation; `None` for fewer than 50 values.
pub(super) fn robust_sigma(v: &mut [f64]) -> Option<f64> {
    if v.len() < 50 {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let med = v[v.len() / 2];
    let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
    dev.sort_by(f64::total_cmp);
    Some(MAD_TO_SD * dev[dev.len() / 2])
}

/// A confident target with an andes-rt prediction: a row of the RT ridge.
fn rt_fit_member(n: &Nominee) -> bool {
    confident(n) && !n.rt_missing && n.pred_rt.is_finite()
}

/// Gaussian elimination with partial pivoting; `None` when singular.
fn solve(mut a: [[f64; RT_TERMS]; RT_TERMS], mut b: [f64; RT_TERMS]) -> Option<[f64; RT_TERMS]> {
    for c in 0..RT_TERMS {
        let p = (c..RT_TERMS).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs()))?;
        if a[p][c].abs() < PIVOT_MIN {
            return None;
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..RT_TERMS {
            let f = a[r][c] / a[c][c];
            #[allow(
                clippy::needless_range_loop,
                reason = "rows r and c of one matrix: an iterator over a[r] cannot also read a[c]"
            )]
            for k in c..RT_TERMS {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; RT_TERMS];
    for r in (0..RT_TERMS).rev() {
        let s: f64 = (r + 1..RT_TERMS).map(|k| a[r][k] * x[k]).sum();
        x[r] = (b[r] - s) / a[r][r];
    }
    Some(x)
}
