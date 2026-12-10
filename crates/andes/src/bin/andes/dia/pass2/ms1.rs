//! MS1 precursor evidence for pass 2: run-level monoisotopic mass-error sampling, per-row MS1
//! peak-group features (intensity, isotope count, apex offset, MS1-MS2 trace correlation,
//! isotope-envelope cosine and monoisotopic mass error), and MS1 elution-window quantity.

use model::mass::{ISOTOPE, PROTON};
use quant::formula::Formula;
use quant::Ms1RunIndex;

use super::{ms1_quantity, pearson, Nominee, MS1_ISOTOPES, PPM_SCALE, SECS_PER_MIN};

/// Width (Vs/cm2) of the 1/K0 bins of the profiles of [`apex_mobility`], about one native TIMS
/// scan.
const K0_BIN: f64 = 0.001;
/// Width (bins of [`K0_BIN`]) of the box that smooths each 1/K0 profile of [`apex_mobility`].
const K0_BOX_BINS: usize = 5;
/// Most bins of [`K0_BIN`] (2 Vs/cm2, wider than any TIMS 1/K0 range) the profiles of
/// [`apex_mobility`] span; a wider span means a corrupt 1/K0 and gives no measurement.
const MAX_K0_SPAN_BINS: usize = 2000;

/// Most intense positive peak `(m/z, intensity)` within `tol_ppm` of `mz` in MS1 scan `s`;
/// `None` when `mz` is not positive or no positive peak lies in the window.
fn best_peak(ms1: &Ms1RunIndex, s: usize, mz: f64, tol_ppm: f64) -> Option<(f64, f64)> {
    if !mz.is_finite() || mz <= 0.0 || s >= ms1.len() {
        return None;
    }
    let peaks = &ms1.scan(s).peaks;
    let tol = mz * tol_ppm * PPM_SCALE.recip();
    let lo = peaks.partition_point(|p| p.0 < mz - tol);
    peaks[lo..]
        .iter()
        .take_while(|p| p.0 <= mz + tol)
        .filter(|p| p.0.is_finite() && p.1.is_finite() && p.1 > 0.0)
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map(|p| (p.0, f64::from(p.1)))
}

/// Monoisotopic mass error (ppm) of nominee `n` in the MS1 scan nearest `rt_min` (minutes);
/// `None` when `ms1` is empty, `rt_min` or `n.prec_mz` is invalid, or no monoisotopic peak lies
/// within `tol_ppm`.
pub(super) fn mono_error(ms1: &Ms1RunIndex, n: &Nominee, rt_min: f64, tol_ppm: f64) -> Option<f64> {
    if !rt_min.is_finite() || !n.prec_mz.is_finite() || n.prec_mz <= 0.0 {
        return None;
    }
    let s = ms1.nearest_scan(rt_min * SECS_PER_MIN)?;
    let (obs_mz, _) = best_peak(ms1, s, n.prec_mz, tol_ppm)?;
    Some((obs_mz - n.prec_mz) / n.prec_mz * PPM_SCALE)
}

/// Expected [`MS1_ISOTOPES`]-peak isotope envelope for unmodified sequence `seq` at precursor
/// `prec_mz` and `charge`; any mass difference from the unmodified sequence is placed on the
/// first residue as averagine atoms.
fn expected_envelope(seq: &str, prec_mz: f64, charge: u8) -> Vec<f64> {
    let z = f64::from(charge.max(1));
    let neutral = (prec_mz - PROTON) * z;
    let unmodified = Formula::peptide(seq.bytes().map(|r| (r, 0.0))).monoisotopic_mass();
    let delta = if neutral.is_finite() && unmodified.is_finite() {
        neutral - unmodified
    } else {
        0.0
    };
    Formula::peptide(
        seq.bytes()
            .enumerate()
            .map(|(i, r)| (r, if i == 0 { delta } else { 0.0 })),
    )
    .envelope(usize::from(MS1_ISOTOPES))
}

/// Plain cosine similarity of observed isotope intensities `obs` against expected envelope
/// `exp`; 0 when either vector has zero norm.
fn isotope_cosine(obs: &[f64], exp: &[f64]) -> f64 {
    let (mut num, mut no, mut ne) = (0.0, 0.0, 0.0);
    for (&o, &e) in obs.iter().zip(exp) {
        let o = if o.is_finite() && o > 0.0 { o } else { 0.0 };
        let e = if e.is_finite() && e > 0.0 { e } else { 0.0 };
        num += o * e;
        no += o * o;
        ne += e * e;
    }
    let den = (no * ne).sqrt();
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

/// MS1 quantity of a row over the retention times `rt_lo_min..=rt_hi_min` (minutes), matching
/// precursor isotope peaks within `ms1_ppm`.
pub(super) fn ms1_row_quantity(
    ms1: &Ms1RunIndex,
    n: &Nominee,
    rt_lo_min: f64,
    rt_hi_min: f64,
    ms1_ppm: f64,
) -> Option<f64> {
    let len = ms1.len();
    let first_at = |rt_s: f64, inclusive: bool| {
        let (mut lo, mut hi) = (0usize, len);
        while lo < hi {
            let mid = (lo + hi) / 2;
            let before = if inclusive {
                ms1.rt(mid) < rt_s
            } else {
                ms1.rt(mid) <= rt_s
            };
            if before {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        lo
    };
    let (s0, s1) = (
        first_at(rt_lo_min * SECS_PER_MIN, true),
        first_at(rt_hi_min * SECS_PER_MIN, false),
    );
    if s0 >= s1 {
        return None;
    }
    let z = f64::from(n.charge.max(1));
    let at = |s: usize, mz: f64| -> f32 {
        let peaks = &ms1.scan(s).peaks;
        let tol = mz * ms1_ppm * PPM_SCALE.recip();
        let lo = peaks.partition_point(|p| p.0 < mz - tol);
        peaks[lo..]
            .iter()
            .take_while(|p| p.0 <= mz + tol)
            .map(|p| p.1)
            .fold(0.0, f32::max)
    };
    let mono: Vec<f32> = (s0..s1).map(|s| at(s, n.prec_mz)).collect();
    let m1: Vec<f32> = (s0..s1).map(|s| at(s, n.prec_mz + ISOTOPE / z)).collect();
    ms1_quantity(&mono, &m1, 0..mono.len())
}

/// The `2 * ms1_half + 1` MS1 scans centred on the first scan at or after `rt_star` (minutes),
/// clamped to the run (an edge scan repeats); empty for a run without MS1 scans.
fn scans_around(ms1: &Ms1RunIndex, rt_star: f64, ms1_half: usize) -> Vec<usize> {
    let len = ms1.len();
    if len == 0 {
        return Vec::new();
    }
    let rt_s = rt_star * SECS_PER_MIN;
    let (mut lo, mut hi) = (0usize, len);
    while lo < hi {
        let mid = (lo + hi) / 2;
        if ms1.rt(mid) < rt_s {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    let c1 = lo;
    (0..=2 * ms1_half)
        .map(|d| c1.saturating_add(d).saturating_sub(ms1_half).min(len - 1))
        .collect()
}

/// Adds to `out` the (1/K0 bin, intensity) of every positive peak of one MS1 scan within
/// `tol_ppm` of `mz`; `k0` holds the 1/K0 of each of the m/z-sorted `peaks`.
fn mobility_peaks(
    peaks: &[(f64, f32)],
    k0: &[f32],
    mz: f64,
    tol_ppm: f64,
    out: &mut Vec<(i64, f64)>,
) {
    let tol = mz * tol_ppm * PPM_SCALE.recip();
    let lo = peaks.partition_point(|p| p.0 < mz - tol);
    for (p, &k) in peaks[lo..]
        .iter()
        .zip(&k0[lo..])
        .take_while(|(p, _)| p.0 <= mz + tol)
    {
        if p.1.is_finite() && p.1 > 0.0 && k.is_finite() && k > 0.0 {
            out.push(((f64::from(k) / K0_BIN).floor() as i64, f64::from(p.1)));
        }
    }
}

/// Intensity profile of `peaks` (1/K0 bin, intensity) over `n_bins` bins from bin `first`,
/// smoothed by a centred box of [`K0_BOX_BINS`] bins (bins outside the profile count as 0).
fn smoothed_profile(peaks: &[(i64, f64)], first: i64, n_bins: usize) -> Vec<f64> {
    let mut raw = vec![0.0f64; n_bins];
    for &(b, v) in peaks {
        if let Some(slot) = usize::try_from(b - first).ok().and_then(|k| raw.get_mut(k)) {
            *slot += v;
        }
    }
    let reach = K0_BOX_BINS / 2;
    (0..n_bins)
        .map(|k| {
            let window = &raw[k.saturating_sub(reach)..(k + reach + 1).min(n_bins)];
            window.iter().sum::<f64>() / K0_BOX_BINS as f64
        })
        .collect()
}

/// Measured apex 1/K0 (Vs/cm2) of nominee `n` in the MS1 scans of [`ms1_columns`] around
/// `rt_star` (minutes): the monoisotopic (M0) and M+1 peaks within `ms1_ppm` of their m/z give
/// two intensity profiles over 1/K0 bins of [`K0_BIN`], each smoothed by a box of
/// [`K0_BOX_BINS`] bins; their geometric mean per bin is high only where both isotopes are, so
/// an interferer of the same m/z without the M+1 does not pull it. Returns the
/// intensity-weighted centroid of that combined profile over the bins around its maximum that
/// stay at or above half of it. Scans without a 1/K0 per peak are skipped; `None` when M0 or
/// M+1 has no peak, or the combined profile is empty.
pub(super) fn apex_mobility(
    ms1: &Ms1RunIndex,
    n: &Nominee,
    rt_star: f64,
    ms1_ppm: f64,
    ms1_half: usize,
) -> Option<f64> {
    if !rt_star.is_finite() || !n.prec_mz.is_finite() || n.prec_mz <= 0.0 {
        return None;
    }
    let m1_mz = n.prec_mz + ISOTOPE / f64::from(n.charge.max(1));
    let mut scans = scans_around(ms1, rt_star, ms1_half);
    scans.dedup();
    let mut m0: Vec<(i64, f64)> = Vec::new();
    let mut m1: Vec<(i64, f64)> = Vec::new();
    for s in scans {
        let (peaks, k0) = (ms1.peaks(s), ms1.mobility(s));
        if k0.len() != peaks.len() {
            continue;
        }
        mobility_peaks(peaks, k0, n.prec_mz, ms1_ppm, &mut m0);
        mobility_peaks(peaks, k0, m1_mz, ms1_ppm, &mut m1);
    }
    if m0.is_empty() || m1.is_empty() {
        return None;
    }
    let reach = (K0_BOX_BINS / 2) as i64;
    let first = m0.iter().chain(&m1).map(|p| p.0).min()? - reach;
    let last = m0.iter().chain(&m1).map(|p| p.0).max()? + reach;
    let n_bins = usize::try_from(last - first).ok()? + 1;
    if n_bins > MAX_K0_SPAN_BINS {
        return None;
    }
    let p0 = smoothed_profile(&m0, first, n_bins);
    let p1 = smoothed_profile(&m1, first, n_bins);
    let both: Vec<f64> = p0.iter().zip(&p1).map(|(a, b)| (a * b).sqrt()).collect();
    let (top, &max) = both
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))?;
    if !max.is_finite() || max <= 0.0 {
        return None;
    }
    let half = max * 0.5;
    let (mut lo, mut hi) = (top, top);
    while lo > 0 && both[lo - 1] >= half {
        lo -= 1;
    }
    while hi + 1 < n_bins && both[hi + 1] >= half {
        hi += 1;
    }
    let (mut sum, mut moment) = (0.0f64, 0.0f64);
    for (k, &v) in both.iter().enumerate().take(hi + 1).skip(lo) {
        sum += v;
        moment += v * ((first + k as i64) as f64 + 0.5) * K0_BIN;
    }
    (sum > 0.0).then_some(moment / sum)
}

/// MS1 columns at the fragment apex: (log intensity, isotopes seen, apex offset, trace corr,
/// isotope-envelope cosine, monoisotopic mass error in units of `ms1_sd`), using tolerance
/// `ms1_ppm` and scan half-window `ms1_half`.
#[allow(clippy::too_many_arguments)]
pub(super) fn ms1_columns(
    ms1: &Ms1RunIndex,
    n: &Nominee,
    rt_star: f64,
    tt: &[f64],
    tr: &[f32],
    ms1_sd: f64,
    ms1_ppm: f64,
    ms1_half: usize,
) -> [f64; 6] {
    let ppm_fallback = ms1_ppm / ms1_sd;
    if ms1.is_empty() {
        return [0.0, 0.0, 0.0, 0.0, 0.0, ppm_fallback];
    }
    let scans = scans_around(ms1, rt_star, ms1_half);
    let z = f64::from(n.charge.max(1));
    let mono_peaks: Vec<Option<(f64, f64)>> = scans
        .iter()
        .map(|&s| best_peak(ms1, s, n.prec_mz, ms1_ppm))
        .collect();
    let mono: Vec<f64> = mono_peaks
        .iter()
        .map(|p| p.map_or(0.0, |(_, i)| i))
        .collect();
    let mid = ms1_half.saturating_sub(1)..=(ms1_half + 1).min(mono.len() - 1);
    let log_i = (mono[mid.clone()].iter().copied().fold(0.0, f64::max) + 1.0).log10();
    let distinct: Vec<usize> = mid
        .clone()
        .filter(|&d| d == *mid.start() || scans[d] != scans[d - 1])
        .collect();
    let mut obs = [0.0f64; MS1_ISOTOPES as usize];
    let mut iso = 0usize;
    for (k, slot) in obs.iter_mut().enumerate() {
        let sum: f64 = if k == 0 {
            distinct.iter().map(|&d| mono[d]).sum()
        } else {
            let mz = n.prec_mz + (k as f64) * ISOTOPE / z;
            distinct
                .iter()
                .map(|&d| best_peak(ms1, scans[d], mz, ms1_ppm).map_or(0.0, |(_, i)| i))
                .sum()
        };
        *slot = sum;
        if sum > 0.0 {
            iso += 1;
        }
    }
    let env = expected_envelope(&n.seq, n.prec_mz, n.charge);
    let ms1_cos = isotope_cosine(&obs, &env);
    let best_mono = mid
        .clone()
        .filter_map(|d| mono_peaks[d])
        .max_by(|a, b| a.1.total_cmp(&b.1));
    let ms1_ppm_err = match best_mono {
        Some((obs_mz, _)) if n.prec_mz.is_finite() && n.prec_mz > 0.0 => {
            ((obs_mz - n.prec_mz) / n.prec_mz * PPM_SCALE).abs() / ms1_sd
        }
        _ => ppm_fallback,
    };
    let mut apex = 0usize;
    for k in 1..mono.len() {
        if mono[k] > mono[apex] {
            apex = k;
        }
    }
    let off = (apex as f64 - ms1_half as f64).abs();
    let frag: Vec<f64> = scans
        .iter()
        .map(|&s| {
            if tt.is_empty() || tr.is_empty() {
                return 0.0;
            }
            let t = ms1.rt(s) / SECS_PER_MIN;
            let k = tt.partition_point(|&x| x < t);
            if k == 0 {
                f64::from(tr[0])
            } else if k >= tt.len() || k >= tr.len() {
                f64::from(tr[tr.len() - 1])
            } else {
                let (t0, t1) = (tt[k - 1], tt[k]);
                let f = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
                f64::from(tr[k - 1]) + f * (f64::from(tr[k]) - f64::from(tr[k - 1]))
            }
        })
        .collect();
    [
        log_i,
        iso as f64,
        off,
        pearson(&frag, &mono),
        ms1_cos,
        ms1_ppm_err,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isotope_cosine_is_one_for_the_expected_envelope() {
        let base = Formula::peptide(b"PEPTIDEK".iter().map(|&r| (r, 0.0)));
        let prec_mz = base.monoisotopic_mass() / 2.0 + PROTON;
        let expected = expected_envelope("PEPTIDEK", prec_mz, 2);
        assert_eq!(expected.len(), usize::from(MS1_ISOTOPES));
        let scaled: Vec<f64> = expected.iter().map(|&v| 7.5 * v).collect();
        let cos_match = isotope_cosine(&scaled, &expected);
        assert!((cos_match - 1.0).abs() < 1e-9, "got {cos_match}");
        let mono_only = isotope_cosine(&[1.0, 0.0, 0.0, 0.0], &expected);
        assert!(mono_only < 0.95, "got {mono_only}");
        assert_eq!(isotope_cosine(&[0.0; 4], &expected), 0.0);
    }
}
