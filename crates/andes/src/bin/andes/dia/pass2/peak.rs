//! Fragment peak-group evidence for pass 2: reference-ion and pairwise co-elution, apex-summed
//! library cosine with interference clipping, fragment mass errors at the apex and across cycles,
//! and run-level fragment mass-error sampling from confident targets.

use model::stats::{median_mut, Even};

use super::{
    pearson, Nominee, Trace, Window, CYCLES, ION_CORR_HALF_WIDTHS, ION_CORR_MIN_CYCLES, NO_PEAK,
    PPM_SCALE, TOP_IONS, TOP_SUBSET,
};

/// An ion more than twice its library-scaled share is treated as interfered (dimensionless).
const CLIP_FACTOR: f64 = 2.0;
/// Maximum number of highest correlations against the reference ion averaged in `p2_ref_cor`.
const REF_COR_TOP: usize = 4;

/// Mass error (ppm) of ion `j` at traced cycle `k`; `None` when the cycle or peak is absent or
/// out of bounds, or when the shifted target m/z is not positive.
fn ion_ppm_error(
    w: &Window,
    n: &Nominee,
    t: &Trace,
    k: usize,
    j: usize,
    shift: f64,
) -> Option<f64> {
    if k >= CYCLES || !t.valid[k] || k >= t.x.len() || k >= t.peak.len() || j >= TOP_IONS {
        return None;
    }
    let inten = t.x[k][j];
    if !inten.is_finite() || inten <= 0.0 {
        return None;
    }
    let pk = t.peak[k][j];
    if pk == NO_PEAK {
        return None;
    }
    let c = usize::try_from(t.c0 + k as isize).ok()?;
    let scan = w.scans.get(c)?;
    let &(obs_mz, _) = scan.get(pk as usize)?;
    let target = n.ions.get(j)?.0 * shift;
    if !obs_mz.is_finite() || !target.is_finite() || target <= 0.0 {
        return None;
    }
    Some((obs_mz - target) / target * PPM_SCALE)
}

/// Fragment mass errors (ppm) of the present ions at the valid traced cycle nearest `n.apex_rt`.
pub(super) fn apex_errors(w: &Window, n: &Nominee, t: &Trace, shift: f64) -> Vec<f64> {
    if !n.apex_rt.is_finite() || w.rt.is_empty() {
        return Vec::new();
    }
    let Some(near) = (0..CYCLES).filter(|&k| t.valid[k]).min_by(|&a, &b| {
        (t.rt(w, a) - n.apex_rt)
            .abs()
            .total_cmp(&(t.rt(w, b) - n.apex_rt).abs())
    }) else {
        return Vec::new();
    };
    let nj = n.ions.len().min(TOP_IONS);
    (0..nj)
        .filter_map(|j| ion_ppm_error(w, n, t, near, j, shift))
        .collect()
}

/// Reference-ion co-elution (`p2_ref_cor`) and median pairwise correlation (`p2_pair_med`) over
/// per-ion raw intensity traces; transforms each active ion to `sqrt(x)` and returns `(0.0, 0.0)`
/// with fewer than two active ions or fewer than [`ION_CORR_MIN_CYCLES`] cycles.
fn reference_correlations(traces: &[Vec<f64>]) -> (f64, f64) {
    let Some(first) = traces.first() else {
        return (0.0, 0.0);
    };
    let n_cyc = first.len();
    if n_cyc < ION_CORR_MIN_CYCLES {
        return (0.0, 0.0);
    }
    let active: Vec<Vec<f64>> = traces
        .iter()
        .filter(|tr| tr.len() == n_cyc && tr.iter().any(|&v| v.is_finite() && v > 0.0))
        .map(|tr| {
            tr.iter()
                .map(|&v| {
                    if v.is_finite() && v > 0.0 {
                        v.sqrt()
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect();
    let m = active.len();
    if m < 2 {
        return (0.0, 0.0);
    }
    let mut mat = vec![vec![0.0; m]; m];
    let mut pairs = Vec::with_capacity(m * (m - 1) / 2);
    for i in 0..m {
        for j in (i + 1)..m {
            let r = pearson(&active[i], &active[j]);
            mat[i][j] = r;
            mat[j][i] = r;
            pairs.push(r);
        }
    }
    let mut ref_idx = 0usize;
    let mut best_sum = f64::NEG_INFINITY;
    for (j, row) in mat.iter().enumerate() {
        let s: f64 = row
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != j)
            .map(|(_, &r)| r)
            .sum();
        if s > best_sum {
            best_sum = s;
            ref_idx = j;
        }
    }
    let mut ref_cors: Vec<f64> = mat[ref_idx]
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != ref_idx)
        .map(|(_, &r)| r)
        .collect();
    ref_cors.sort_by(|a, b| b.total_cmp(a));
    let take = REF_COR_TOP.min(m - 1);
    let ref_cor = ref_cors[..take].iter().sum::<f64>() / take as f64;
    let pair_med = median_mut(&mut pairs, Even::Mean).unwrap_or(0.0);
    (ref_cor, pair_med)
}

/// Cosine similarity between `sqrt(a)` and `sqrt(w)` (non-positive entries floored at 0); 0 when
/// either vector has zero norm.
fn sqrt_cosine(a: &[f64], w: &[f64]) -> f64 {
    let (mut num, mut na, mut nw) = (0.0, 0.0, 0.0);
    for (&ai, &wi) in a.iter().zip(w) {
        let sa = if ai.is_finite() && ai > 0.0 {
            ai.sqrt()
        } else {
            0.0
        };
        let sw = if wi.is_finite() && wi > 0.0 {
            wi.sqrt()
        } else {
            0.0
        };
        num += sa * sw;
        na += sa * sa;
        nw += sw * sw;
    }
    let den = (na * nw).sqrt();
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

/// Unclipped and interference-clipped square-root library cosines of summed apex intensities `a`
/// against predicted weights `w`; `(0.0, 0.0)` when no ion has positive observed intensity.
fn library_cosines(a: &[f64], w: &[f64]) -> (f64, f64) {
    let cos_sum = sqrt_cosine(a, w);
    let mut ratios: Vec<f64> = a
        .iter()
        .zip(w)
        .filter(|(&ai, &wi)| ai.is_finite() && ai > 0.0 && wi.is_finite() && wi > 0.0)
        .map(|(&ai, &wi)| ai / wi)
        .collect();
    let cos_clip = match median_mut(&mut ratios, Even::Mean) {
        Some(s) => {
            let clipped: Vec<f64> = a
                .iter()
                .zip(w)
                .map(|(&ai, &wi)| {
                    if wi.is_finite() && wi > 0.0 {
                        ai.min(CLIP_FACTOR * s * wi)
                    } else {
                        0.0
                    }
                })
                .collect();
            sqrt_cosine(&clipped, w)
        }
        None => 0.0,
    };
    (cos_sum, cos_clip)
}

/// Root-mean-square and absolute mean of fragment mass errors `errors` (ppm) in units of
/// `frag_sd`; both fall back to `frag_ppm / frag_sd` when `errors` is empty.
fn mass_error_stats(errors: &[f64], frag_sd: f64, frag_ppm: f64) -> (f64, f64) {
    if errors.is_empty() {
        let fb = frag_ppm / frag_sd;
        return (fb, fb);
    }
    let n = errors.len() as f64;
    let mean = errors.iter().sum::<f64>() / n;
    let rms = (errors.iter().map(|e| e * e).sum::<f64>() / n).sqrt();
    (rms / frag_sd, mean.abs() / frag_sd)
}

/// Seven fragment peak-group columns for a row at apex cycle `cs` with learned half-width `half`,
/// fragment m/z shift `shift` and run mass-error spread `frag_sd`, in order:
/// `[p2_ref_cor, p2_pair_med, p2_cos_sum, p2_cos_clip, p2_ppm_rms, p2_ppm_mean, p2_ppm_cyc]`.
pub(super) fn fragment_columns(
    w: &Window,
    n: &Nominee,
    t: &Trace,
    cs: usize,
    half: usize,
    shift: f64,
    frag_sd: f64,
) -> [f64; 7] {
    let ppm_fb = w.frag_ppm / frag_sd;
    if cs >= CYCLES || !t.valid[cs] || cs >= t.x.len() || cs >= t.peak.len() {
        return [0.0, 0.0, 0.0, 0.0, ppm_fb, ppm_fb, ppm_fb];
    }
    let nj = n.ions.len().min(TOP_IONS);
    let reach = ION_CORR_HALF_WIDTHS.saturating_mul(half);
    let corr_cycles: Vec<usize> = (cs.saturating_sub(reach)
        ..=cs.saturating_add(reach).min(CYCLES - 1))
        .filter(|&k| k < t.x.len() && t.valid[k])
        .collect();
    let n_sub = nj.min(TOP_SUBSET);
    let traces: Vec<Vec<f64>> = (0..n_sub)
        .map(|j| corr_cycles.iter().map(|&k| f64::from(t.x[k][j])).collect())
        .collect();
    let (ref_cor, pair_med) = reference_correlations(&traces);

    let apex_half = half.div_ceil(2).max(1);
    let apex_cycles: Vec<usize> = (cs.saturating_sub(apex_half)
        ..=cs.saturating_add(apex_half).min(CYCLES - 1))
        .filter(|&k| k < t.x.len() && t.valid[k])
        .collect();
    let a: Vec<f64> = (0..nj)
        .map(|j| apex_cycles.iter().map(|&k| f64::from(t.x[k][j])).sum())
        .collect();
    let w_pred: Vec<f64> = n.ions[..nj].iter().map(|&(_, p)| f64::from(p)).collect();
    let (cos_sum, cos_clip) = library_cosines(&a, &w_pred);

    let apex_errs: Vec<f64> = (0..nj)
        .filter_map(|j| ion_ppm_error(w, n, t, cs, j, shift))
        .collect();
    let (ppm_rms, ppm_mean) = mass_error_stats(&apex_errs, frag_sd, w.frag_ppm);

    let mut sd_sum = 0.0;
    let mut n_cyc = 0usize;
    for j in 0..nj {
        let errs: Vec<f64> = apex_cycles
            .iter()
            .filter_map(|&k| ion_ppm_error(w, n, t, k, j, shift))
            .collect();
        if errs.len() >= 2 {
            let len = errs.len() as f64;
            let m = errs.iter().sum::<f64>() / len;
            let sd = (errs.iter().map(|e| (e - m) * (e - m)).sum::<f64>() / len).sqrt();
            sd_sum += sd;
            n_cyc += 1;
        }
    }
    let ppm_cyc = if n_cyc > 0 {
        (sd_sum / n_cyc as f64) / frag_sd
    } else {
        ppm_fb
    };
    [
        ref_cor, pair_med, cos_sum, cos_clip, ppm_rms, ppm_mean, ppm_cyc,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_cor_is_high_for_co_eluting_ions_and_ignores_one_interferer() {
        let base = [0.0, 1.0, 4.0, 9.0, 16.0, 9.0, 4.0, 1.0, 0.0];
        let scales = [1.0, 0.5, 0.25, 0.1, 0.05];
        let mut traces: Vec<Vec<f64>> = scales
            .iter()
            .map(|&s| base.iter().map(|&v| v * s).collect())
            .collect();
        traces.push(vec![16.0, 9.0, 4.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
        let (ref_cor, pair_med) = reference_correlations(&traces);
        assert!(ref_cor > 0.99, "ref_cor {ref_cor}");
        assert!(
            pair_med < ref_cor,
            "pair_med {pair_med} vs ref_cor {ref_cor}"
        );
        assert_eq!(
            reference_correlations(&vec![vec![1.0, 2.0, 3.0]; 4]),
            (0.0, 0.0)
        );
        assert_eq!(
            reference_correlations(&[base.to_vec(), vec![0.0; 9]]),
            (0.0, 0.0)
        );
    }

    #[test]
    fn cosine_is_one_for_a_library_match_and_clipping_rescues_an_interfered_ion() {
        let w = [1.0, 0.5, 0.25, 0.1];
        let mut a: Vec<f64> = w.iter().map(|&v| 1000.0 * v).collect();
        let (cos_sum, cos_clip) = library_cosines(&a, &w);
        assert!((cos_sum - 1.0).abs() < 1e-12, "cos_sum {cos_sum}");
        assert!((cos_clip - 1.0).abs() < 1e-12, "cos_clip {cos_clip}");

        a[1] = 50_000.0;
        let (cos_sum, cos_clip) = library_cosines(&a, &w);
        let expected_clip = (1.35 + 0.5_f64.sqrt()) / (2.35 * 1.85_f64).sqrt();
        assert!(
            cos_clip > cos_sum,
            "cos_clip {cos_clip} vs cos_sum {cos_sum}"
        );
        assert!(cos_clip > 0.98, "cos_clip {cos_clip}");
        assert!(
            (cos_clip - expected_clip).abs() < 1e-12,
            "cos_clip {cos_clip} vs {expected_clip}"
        );
        assert_eq!(library_cosines(&[0.0; 4], &w), (0.0, 0.0));
    }

    #[test]
    fn mass_error_columns_are_in_spread_units() {
        let (rms, mean) = mass_error_stats(&[1.0, -1.0, 1.0, -1.0], 2.0, 7.0);
        assert!((rms - 0.5).abs() < 1e-12, "rms {rms}");
        assert!(mean.abs() < 1e-12, "mean {mean}");

        let (rms, mean) = mass_error_stats(&[3.0, 3.0], 1.5, 7.0);
        assert!((rms - 2.0).abs() < 1e-12, "rms {rms}");
        assert!((mean - 2.0).abs() < 1e-12, "mean {mean}");

        let (rms, mean) = mass_error_stats(&[], 2.0, 7.0);
        let fb = 7.0 / 2.0;
        assert!((rms - fb).abs() < 1e-12, "rms {rms}");
        assert!((mean - fb).abs() < 1e-12, "mean {mean}");

        let (rms, mean) = mass_error_stats(&[], 2.0, 21.0);
        assert!((rms - 10.5).abs() < 1e-12, "rms {rms}");
        assert!((mean - 10.5).abs() < 1e-12, "mean {mean}");
    }
}
