//! Continuous library-matched apex selection for DIA pass 2.
//!
//! Scores each valid traced cycle by smoothing square-root fragment intensities with a Gaussian
//! kernel scaled to the run's learned peak width and taking the matched-filter projection onto
//! the predicted library weighted by its cosine correlation. Also decides when a nominee's
//! calibrated retention time lies far enough from the first trace centre to trace it again.

use super::{DIV_EPS, FWHM_PER_SD, HALF_CYCLES, TOP_IONS};

/// Half-width of the Gaussian smoothing kernel in units of its standard deviation.
const KERNEL_REACH_SDS: f64 = 2.0;
/// Relative tolerance within which apex scores count as tied so rounding of the smoothed sums
/// does not break a tie (dimensionless).
const APEX_TIE_REL: f64 = 1e-9;

/// Per-cycle continuous library-matched apex score over a trace's cycles.
///
/// Transforms each valid cycle's intensities with `sqrt`, smooths each ion across valid
/// neighbours with a Gaussian kernel of FWHM `max(fwhm, 1.0)` cycles and half-width
/// `max(1, ceil(2 sigma))`, projects onto the unit vector `u` of `sqrt(max(lib, 0))`, and scales
/// by the non-negative cosine correlation with `u`. Invalid cycles and traces with zero library
/// norm receive `0.0`.
pub(super) fn apex_scores(
    x: &[[f32; TOP_IONS]],
    valid: &[bool],
    nj: usize,
    lib: &[f32],
    fwhm: f64,
) -> Vec<f64> {
    let n_cyc = x.len().min(valid.len());
    let nj = nj.min(TOP_IONS).min(lib.len());
    let mut scores = vec![0.0; n_cyc];
    if n_cyc == 0 || nj == 0 {
        return scores;
    }

    let mut u = [0.0f64; TOP_IONS];
    let mut u_sq = 0.0;
    for (uj, &lj) in u.iter_mut().zip(lib.iter()).take(nj) {
        let v = f64::from(lj);
        if v.is_finite() && v > 0.0 {
            let s = v.sqrt();
            *uj = s;
            u_sq += s * s;
        }
    }
    let u_norm = u_sq.sqrt();
    if u_norm <= 0.0 {
        return scores;
    }
    for uj in u.iter_mut().take(nj) {
        *uj /= u_norm;
    }

    let mut y = vec![[0.0f64; TOP_IONS]; n_cyc];
    for ((yk, &ok), row) in y.iter_mut().zip(valid.iter()).zip(x.iter()).take(n_cyc) {
        if !ok {
            continue;
        }
        for (ykj, &xj) in yk.iter_mut().zip(row.iter()).take(nj) {
            let v = f64::from(xj);
            if v.is_finite() && v > 0.0 {
                *ykj = v.sqrt();
            }
        }
    }

    let sigma = fwhm.max(1.0) / FWHM_PER_SD;
    let r = ((KERNEL_REACH_SDS * sigma).ceil() as usize).max(1);
    let r_eff = r.min(n_cyc.saturating_sub(1));
    let mut kernel = vec![0.0; r_eff + 1];
    for (d, w) in kernel.iter_mut().enumerate() {
        let z = d as f64 / sigma;
        *w = (-0.5 * z * z).exp();
    }

    for (k, sk) in scores.iter_mut().enumerate() {
        if !valid[k] {
            continue;
        }
        let lo = k.saturating_sub(r_eff);
        let hi = k.saturating_add(r_eff).min(n_cyc - 1);
        let mut ys = [0.0f64; TOP_IONS];
        let mut w_sum = 0.0;
        for (kk, (&ok, ykk)) in valid[lo..=hi].iter().zip(&y[lo..=hi]).enumerate() {
            if !ok {
                continue;
            }
            let w = kernel[(lo + kk).abs_diff(k)];
            w_sum += w;
            for (ysj, &yj) in ys.iter_mut().zip(ykk.iter()).take(nj) {
                *ysj += w * yj;
            }
        }
        if w_sum <= 0.0 {
            continue;
        }
        let (mut m, mut ys_sq) = (0.0, 0.0);
        for (&ysj, &uj) in ys.iter().zip(&u).take(nj) {
            let v = ysj / w_sum;
            m += v * uj;
            ys_sq += v * v;
        }
        let c = m / (ys_sq.sqrt() + DIV_EPS);
        *sk = m * c.max(0.0);
    }

    scores
}

/// Largest finite apex score over valid cycles, or `0.0` when none is positive.
pub(super) fn max_score(s: &[f64], valid: &[bool]) -> f64 {
    s.iter()
        .zip(valid)
        .filter_map(|(&v, &ok)| (ok && v.is_finite() && v > 0.0).then_some(v))
        .fold(0.0, f64::max)
}

/// The valid cycles `k` whose window `k ± margin` lies inside the valid traced cycles: an apex
/// there keeps its quantity window inside the trace, so an apex at the trace edge cannot win
/// over the same peak seen whole in another trace.
pub(super) fn interior(valid: &[bool], margin: usize) -> Vec<bool> {
    let ok = |k: usize| valid.get(k).copied().unwrap_or(false);
    (0..valid.len())
        .map(|k| ok(k) && k >= margin && ok(k - margin) && ok(k + margin))
        .collect()
}

/// The [`interior`] cycles of a trace (`x`, `valid`) with at least one of the first `nj` ions
/// present: an apex candidate holds fragment signal itself, not only the kernel's share of a
/// neighbour's.
pub(super) fn candidates(
    x: &[[f32; TOP_IONS]],
    valid: &[bool],
    nj: usize,
    margin: usize,
) -> Vec<bool> {
    let nj = nj.min(TOP_IONS);
    interior(valid, margin)
        .into_iter()
        .enumerate()
        .map(|(k, ok)| {
            ok && x
                .get(k)
                .is_some_and(|row| row[..nj].iter().any(|&v| v > 0.0))
        })
        .collect()
}

/// Index of the valid cycle with the largest positive finite score in `s`.
///
/// Scores within a relative [`APEX_TIE_REL`] of the largest count as tied; ties go to the cycle
/// nearest `centre` and then to the lower index. Returns `None` when no valid cycle has `s > 0`.
pub(super) fn best_cycle(s: &[f64], valid: &[bool], centre: usize) -> Option<usize> {
    let n = s.len().min(valid.len());
    let max_s = max_score(&s[..n], &valid[..n]);
    if max_s <= 0.0 {
        return None;
    }
    let threshold = max_s * (1.0 - APEX_TIE_REL);
    (0..n)
        .filter(|&k| valid[k] && s[k].is_finite() && s[k] > 0.0 && s[k] >= threshold)
        .min_by_key(|&k| (k.abs_diff(centre), k))
}

/// Whether the calibrated cycle `c_cal` lies outside the peak-bearing interior of a trace centred
/// at `c_first` for a run peak half-width of `half` cycles.
pub(super) fn far_from_trace(c_first: usize, c_cal: usize, half: usize) -> bool {
    c_first.abs_diff(c_cal) > HALF_CYCLES.saturating_sub(half)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dia::pass2::CYCLES;

    #[test]
    fn ties_in_presence_go_to_the_intensity_apex() {
        let lib = [1.0f32, 0.5, 0.25, 0.1, 0.05, 0.02];
        let mut x = vec![[0.0f32; TOP_IONS]; CYCLES];
        let valid = [true; CYCLES];
        for (k, row) in x.iter_mut().enumerate().take(43).skip(30) {
            let p = (10.0 - (k as f64 - 38.0).abs()).max(1.0) as f32;
            for (slot, &l) in row.iter_mut().zip(lib.iter()) {
                *slot = l * p;
            }
        }
        for half in [2usize, 3, 5] {
            let s = apex_scores(&x, &valid, lib.len(), &lib, half as f64);
            assert_eq!(best_cycle(&s, &valid, HALF_CYCLES), Some(38), "half {half}");
        }
    }

    #[test]
    fn a_wrong_pattern_loses_to_a_library_match_of_equal_summed_intensity() {
        let lib = [1.0f32, 0.5, 0.25, 0.1, 0.05, 0.02];
        let mut x = vec![[0.0f32; TOP_IONS]; CYCLES];
        let valid = [true; CYCLES];
        for row in x.iter_mut().take(25).skip(20) {
            row[0] = 1.92e6;
        }
        for row in x.iter_mut().take(55).skip(50) {
            for (slot, &l) in row.iter_mut().zip(lib.iter()) {
                *slot = 1e6 * l;
            }
        }
        let s = apex_scores(&x, &valid, lib.len(), &lib, 3.0);
        assert!(s[22] < s[52], "s[22]={} vs s[52]={}", s[22], s[52]);
        assert_eq!(best_cycle(&s, &valid, HALF_CYCLES), Some(52));
    }

    #[test]
    fn no_signal_has_no_apex() {
        let lib = [1.0f32, 0.5, 0.25];
        let zero = vec![[0.0f32; TOP_IONS]; CYCLES];
        let all_valid = [true; CYCLES];
        let s = apex_scores(&zero, &all_valid, lib.len(), &lib, 3.0);
        assert_eq!(best_cycle(&s, &all_valid, HALF_CYCLES), None);

        let mut sig = vec![[0.0f32; TOP_IONS]; CYCLES];
        for row in &mut sig {
            for (slot, &l) in row.iter_mut().zip(lib.iter()) {
                *slot = 100.0 * l;
            }
        }
        let none_valid = [false; CYCLES];
        let s = apex_scores(&sig, &none_valid, lib.len(), &lib, 3.0);
        assert_eq!(best_cycle(&s, &none_valid, HALF_CYCLES), None);
    }

    #[test]
    fn ties_go_to_the_centre() {
        let lib = [1.0f32, 0.5, 0.25, 0.1, 0.05, 0.02];
        let mut x = vec![[0.0f32; TOP_IONS]; CYCLES];
        let valid = [true; CYCLES];
        for row in &mut x {
            for (slot, &l) in row.iter_mut().zip(lib.iter()) {
                *slot = 100.0 * l;
            }
        }
        let s = apex_scores(&x, &valid, lib.len(), &lib, 3.0);
        assert_eq!(best_cycle(&s, &valid, HALF_CYCLES), Some(HALF_CYCLES));
    }

    #[test]
    fn an_apex_at_the_trace_edge_loses_to_the_whole_peak_inside() {
        let lib = [1.0f32, 0.5, 0.25, 0.1, 0.05, 0.02];
        let mut x = vec![[0.0f32; TOP_IONS]; CYCLES];
        let valid = [true; CYCLES];
        for (slot, &l) in x[0].iter_mut().zip(lib.iter()) {
            *slot = 1e5 * l;
        }
        for row in x.iter_mut().take(43).skip(37) {
            for (slot, &l) in row.iter_mut().zip(lib.iter()) {
                *slot = 1e4 * l;
            }
        }
        let s = apex_scores(&x, &valid, lib.len(), &lib, 2.55);
        assert_eq!(best_cycle(&s, &valid, HALF_CYCLES), Some(0));
        let inner = interior(&valid, 2);
        assert!(!inner[0] && !inner[1] && inner[2] && !inner[CYCLES - 2] && inner[CYCLES - 3]);
        assert_eq!(best_cycle(&s, &inner, HALF_CYCLES), Some(39));
        let mut edge_only = vec![[0.0f32; TOP_IONS]; CYCLES];
        edge_only[0] = x[0];
        let s = apex_scores(&edge_only, &valid, lib.len(), &lib, 2.55);
        let cand = candidates(&edge_only, &valid, lib.len(), 2);
        assert!(s[3] > 0.0 && !cand[3], "kernel share only, no ion present");
        assert_eq!(best_cycle(&s, &cand, HALF_CYCLES), None);
        assert_eq!(best_cycle(&s, &valid, HALF_CYCLES), Some(0));
        let mut gap = valid;
        gap[41] = false;
        assert!(!interior(&gap, 2)[39] && interior(&gap, 2)[38]);
    }

    #[test]
    fn far_from_trace_scales_with_the_peak_width() {
        assert!(!far_from_trace(100, 100 + HALF_CYCLES - 3, 3));
        assert!(far_from_trace(100, 100 + HALF_CYCLES - 2, 3));
        assert!(!far_from_trace(100, 100 - (HALF_CYCLES - 3), 3));
        assert!(far_from_trace(100, 100 - (HALF_CYCLES - 2), 3));
    }
}
