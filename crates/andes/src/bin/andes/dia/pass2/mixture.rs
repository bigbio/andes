//! Own share of each ion in a joint mixture of the rows of one isolation window over the raw
//! peaks of their quantity windows. As in Specter [cite:peckner2018_specter], co-fragmented
//! precursors are separated by a non-negative linear fit of their predicted spectra to the
//! observed peaks; here the fit spans each row's elution profile over its quantity window.
//!
//! The candidates are the window's confident and transferred target rows ([`confident`] or
//! transferred). Every peak a candidate's ion meets in a cycle of its quantity window is one
//! observation, shared by every candidate whose ion meets the same peak in the same cycle; a
//! predicted ion without a peak is an observation of 0 for its row alone. A candidate p
//! predicts `a_p × pred_pj × g_p(c)` at its ion j in cycle c, with `g_p` a Gaussian at the
//! centre of its quantity window whose full width at half maximum is the run's learned width.
//! An observation is the peak less the mean background of the candidates' ions on it, floored
//! at 0. The amplitudes `a` are the non-negative least-squares fit over the window (coordinate
//! descent). Two ions of one row can meet the same peak; the fit then uses the row's summed
//! coefficient on that peak, so each peak is one equation. Any other target row is fitted alone
//! against its own ions and takes its part of the peaks it shares with the candidates.
//!
//! A row's deconvolved ion area sums, over its quantity window, the ion's intensity above its
//! background times the row's share of the peak (its prediction over the summed prediction on
//! the peak). The ion's own share is that area over the ion's plain area, at most 1; the study
//! scales each ion by its median own share over the runs. Decoys take no part.

use std::collections::HashMap;
use std::ops::Range;

use super::{confident, Nominee, Trace, TOP_IONS};

/// Coordinate-descent sweeps at most per window.
const MAX_SWEEPS: usize = 100;
/// Convergence: the amplitude change of a sweep, weighted by each row's prediction norm, at
/// most this fraction of the weighted amplitudes.
const CONVERGED: f64 = 1e-4;
/// Full width at half maximum over the standard deviation of a Gaussian.
const FWHM_PER_SD: f64 = 2.354_820_045;
const NO_PEAK: u32 = u32::MAX;

/// One target row of a window with a quantity window: its ions' intensities and peak ids over
/// the window's cycles (cycle-major, `nj` ions each).
pub(super) struct MixRow {
    member: bool,
    start: i64,
    len: usize,
    nj: usize,
    pred: [f32; TOP_IONS],
    bg: [f32; TOP_IONS],
    x: Vec<f32>,
    peak: Vec<u32>,
}

/// The mixture row of target `n` over its quantity window `win` of trace `t`, with its ions'
/// backgrounds per cycle `bg`.
pub(super) fn mix_row(n: &Nominee, t: &Trace, win: &Range<usize>, bg: &[f32; TOP_IONS]) -> MixRow {
    let nj = n.ions.len().min(TOP_IONS);
    let mut pred = [0f32; TOP_IONS];
    for (p, &(_, i)) in pred.iter_mut().zip(&n.ions) {
        *p = i;
    }
    let mut x = Vec::with_capacity(win.len() * nj);
    let mut peak = Vec::with_capacity(win.len() * nj);
    for c in win.clone() {
        x.extend_from_slice(&t.x[c][..nj]);
        peak.extend_from_slice(&t.peak[c][..nj]);
    }
    MixRow {
        member: confident(n) || n.xfer,
        start: (t.c0 + win.start as isize) as i64,
        len: win.len(),
        nj,
        pred,
        bg: *bg,
        x,
        peak,
    }
}

/// Own share of each ion: the deconvolved area over the plain area `area`, at most 1; NaN (no
/// fit, which the study counts as 1) where the predicted intensity `pred` is not positive, as
/// [`fit_window`] leaves such an ion out; 1 where the plain area is not positive.
pub(super) fn own_shares(area: &[f32; TOP_IONS], mixed: &[f32; TOP_IONS], pred: &[f32]) -> [f32; TOP_IONS] {
    let mut own = [1f32; TOP_IONS];
    for (j, ((o, &a), &d)) in own.iter_mut().zip(area).zip(mixed).enumerate() {
        let p = pred.get(j).copied().unwrap_or(0.0);
        if !(p > 0.0 && p.is_finite()) {
            *o = f32::NAN;
        } else if a > 0.0 {
            *o = (f64::from(d) / f64::from(a)).min(1.0) as f32;
        }
    }
    own
}

/// The deconvolved ion areas of one window's rows, aligned with `rows`, and the sweeps taken.
pub(super) fn fit_window(rows: &[MixRow], half: usize) -> (Vec<[f32; TOP_IONS]>, usize) {
    let sd = (half as f64 / FWHM_PER_SD).max(0.5);
    let mut key_ix: HashMap<u64, u32> = HashMap::new();
    let (mut y, mut bg_sum, mut hits): (Vec<f64>, Vec<f64>, Vec<u32>) = (Vec::new(), Vec::new(), Vec::new());
    let mut off = vec![0usize];
    let (mut e_obs, mut e_coef, mut e_ion, mut e_c): (Vec<u32>, Vec<f64>, Vec<u8>, Vec<u32>) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for row in rows {
        let mid = (row.len as f64 - 1.0) / 2.0;
        for c in 0..row.len {
            let z = (c as f64 - mid) / sd;
            let g = (-0.5 * z * z).exp();
            for j in 0..row.nj {
                let p = f64::from(row.pred[j]);
                if !(p > 0.0 && p.is_finite()) {
                    continue;
                }
                let id = row.peak[c * row.nj + j];
                let obs = if id == NO_PEAK {
                    NO_PEAK
                } else {
                    let key = ((row.start + c as i64) as u64) << 32 | u64::from(id);
                    let o = *key_ix.entry(key).or_insert_with(|| {
                        y.push(0.0);
                        bg_sum.push(0.0);
                        hits.push(0);
                        (y.len() - 1) as u32
                    });
                    if row.member {
                        y[o as usize] = f64::from(row.x[c * row.nj + j]);
                        bg_sum[o as usize] += f64::from(row.bg[j]);
                        hits[o as usize] += 1;
                    }
                    o
                };
                e_obs.push(obs);
                e_coef.push(p * g);
                e_ion.push(j as u8);
                e_c.push(c as u32);
            }
        }
        off.push(e_obs.len());
    }
    let yp: Vec<f64> = (0..y.len())
        .map(|o| if hits[o] == 0 { 0.0 } else { (y[o] - bg_sum[o] / f64::from(hits[o])).max(0.0) })
        .collect();
    let n = rows.len();
    let own_y = |u: usize, e: usize| -> f64 {
        let row = &rows[u];
        let j = e_ion[e] as usize;
        (f64::from(row.x[e_c[e] as usize * row.nj + j]) - f64::from(row.bg[j])).max(0.0)
    };
    let (mut f_obs, mut f_coef, mut f_own): (Vec<u32>, Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new(), Vec::new());
    let mut f_off = vec![0usize];
    let mut e_f = vec![0u32; e_obs.len()];
    let mut den = vec![0f64; n];
    let mut order: Vec<usize> = Vec::new();
    for u in 0..n {
        order.clear();
        order.extend((off[u]..off[u + 1]).filter(|&e| e_obs[e] != NO_PEAK));
        order.sort_unstable_by_key(|&e| e_obs[e]);
        let mut k = 0;
        while k < order.len() {
            let o = e_obs[order[k]];
            let (mut coef, mut own, mut m) = (0.0, 0.0, 0.0);
            while k < order.len() && e_obs[order[k]] == o {
                let e = order[k];
                coef += e_coef[e];
                own += own_y(u, e);
                m += 1.0;
                e_f[e] = f_obs.len() as u32;
                k += 1;
            }
            f_obs.push(o);
            f_coef.push(coef);
            f_own.push(own / m);
            den[u] += coef * coef;
        }
        f_off.push(f_obs.len());
        den[u] += (off[u]..off[u + 1])
            .filter(|&e| e_obs[e] == NO_PEAK)
            .map(|e| e_coef[e] * e_coef[e])
            .sum::<f64>();
    }
    let mut amp = vec![0f64; n];
    let mut mu = vec![0f64; y.len()];
    for u in 0..n {
        if den[u] <= 0.0 {
            continue;
        }
        let member = rows[u].member;
        let num: f64 = (f_off[u]..f_off[u + 1])
            .map(|f| f_coef[f] * if member { yp[f_obs[f] as usize] } else { f_own[f] })
            .sum();
        amp[u] = (num / den[u]).max(0.0);
        if member {
            for f in f_off[u]..f_off[u + 1] {
                mu[f_obs[f] as usize] += amp[u] * f_coef[f];
            }
        }
    }
    let members: Vec<usize> = (0..n).filter(|&u| rows[u].member && den[u] > 0.0).collect();
    let mut sweeps = 0;
    for _ in 0..MAX_SWEEPS {
        sweeps += 1;
        let (mut change, mut scale) = (0.0, 0.0);
        for &u in &members {
            let mut num = 0.0;
            for f in f_off[u]..f_off[u + 1] {
                let o = f_obs[f] as usize;
                num += f_coef[f] * (yp[o] - mu[o] + amp[u] * f_coef[f]);
            }
            let new = (num / den[u]).max(0.0);
            let d = new - amp[u];
            if d != 0.0 {
                for f in f_off[u]..f_off[u + 1] {
                    mu[f_obs[f] as usize] += d * f_coef[f];
                }
                amp[u] = new;
            }
            change += d.abs() * den[u].sqrt();
            scale += new * den[u].sqrt();
        }
        if change <= CONVERGED * scale {
            break;
        }
    }
    let out = (0..n)
        .map(|u| {
            let member = rows[u].member;
            let mut area = [0f32; TOP_IONS];
            for e in off[u]..off[u + 1] {
                if e_obs[e] == NO_PEAK {
                    continue;
                }
                let o = e_obs[e] as usize;
                let mine = amp[u] * e_coef[e];
                let total = if member { mu[o] } else { mu[o] + amp[u] * f_coef[e_f[e] as usize] };
                let share = if total > 0.0 {
                    mine / total
                } else if member && hits[o] > 0 {
                    1.0 / f64::from(hits[o])
                } else {
                    1.0
                };
                area[e_ion[e] as usize] += (own_y(u, e) * share) as f32;
            }
            area
        })
        .collect();
    (out, sweeps)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(start: i64, x: Vec<f32>, peak: Vec<u32>, pred: &[f32], member: bool) -> MixRow {
        let nj = pred.len();
        let mut p = [0f32; TOP_IONS];
        p[..nj].copy_from_slice(pred);
        MixRow {
            member,
            start,
            len: x.len() / nj,
            nj,
            pred: p,
            bg: [0.0; TOP_IONS],
            x,
            peak,
        }
    }

    #[test]
    fn a_lone_row_keeps_its_areas() {
        let r = row(10, vec![2.0, 1.0, 4.0, 2.0, 2.0, 1.0], vec![1, 2, 3, 4, 5, 6], &[1.0, 0.5], true);
        let (out, _) = fit_window(&[r], 3);
        assert_eq!(out[0][..2], [8.0, 4.0]);
    }

    #[test]
    fn a_shared_peak_is_split_by_the_fitted_amplitudes() {
        let a = row(0, vec![10.0, 14.0], vec![7, 1], &[1.0, 1.0], true);
        let b = row(0, vec![10.0, 4.0], vec![7, 2], &[1.0, 1.0], true);
        let (out, _) = fit_window(&[a, b], 1);
        let (sa, sb) = (out[0][0], out[1][0]);
        assert!((sa + sb - 10.0).abs() < 1e-3, "the shared peak is split, not doubled");
        assert!(sa > 2.0 * sb, "the stronger row gets the larger share: {sa} {sb}");
        assert_eq!(out[0][1], 14.0);
    }

    #[test]
    fn a_row_outside_the_candidates_takes_signal_only_for_itself() {
        let c = row(0, vec![10.0, 10.0], vec![7, 1], &[1.0, 1.0], true);
        let o = row(0, vec![10.0, 0.0], vec![7, NO_PEAK], &[1.0, 1.0], false);
        let (out, _) = fit_window(&[c, o], 1);
        assert_eq!(out[0][0], 10.0, "the candidate keeps its whole peak");
        assert!(out[1][0] < 10.0, "the other row shares the candidate's peak");
    }

    #[test]
    fn two_ions_of_a_row_on_one_peak_are_one_equation() {
        let a = row(0, vec![6.4, 6.4], vec![7, 7], &[1.0, 1.0], true);
        let b = row(0, vec![4.0, 6.4], vec![2, 7], &[1.0, 0.1], true);
        let (out, sweeps) = fit_window(&[a, b], 1);
        assert!((out[1][1] - 0.4).abs() < 1e-4, "B takes 0.4 of the shared peak: {}", out[1][1]);
        assert!((out[0][0] - 3.0).abs() < 1e-4 && (out[0][1] - 3.0).abs() < 1e-4, "{:?}", &out[0][..2]);
        assert_eq!(out[1][0], 4.0);
        assert!(sweeps < 10, "exact fit converges quickly: {sweeps}");
    }

    #[test]
    fn own_share_is_deconvolved_over_plain_area_at_most_one() {
        let mut area = [0f32; TOP_IONS];
        let mut mixed = [0f32; TOP_IONS];
        area[..3].copy_from_slice(&[10.0, 4.0, 0.0]);
        mixed[..3].copy_from_slice(&[5.0, 6.0, 3.0]);
        let own = own_shares(&area, &mixed, &[1.0, 1.0, 1.0]);
        assert_eq!(own[..3], [0.5, 1.0, 1.0]);
    }

    #[test]
    fn an_ion_without_a_prediction_has_no_own_share() {
        let r = row(0, vec![4.0, 6.0], vec![1, 2], &[1.0, 0.0], true);
        let (out, _) = fit_window(&[r], 1);
        let mut area = [0f32; TOP_IONS];
        area[..2].copy_from_slice(&[4.0, 6.0]);
        let own = own_shares(&area, &out[0], &[1.0, 0.0]);
        assert_eq!(own[0], 1.0);
        assert!(own[1].is_nan(), "the skipped ion keeps its area in the study: {}", own[1]);
    }
}
