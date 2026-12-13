//! Centroiding of profile-mode spectra on the fly: local maxima with an
//! intensity-weighted m/z.

pub(super) fn log_profile_centroid_once() {
    use std::sync::atomic::{AtomicBool, Ordering};
    static WARNED: AtomicBool = AtomicBool::new(false);
    if WARNED
        .compare_exchange(false, true, Ordering::Relaxed, Ordering::Relaxed)
        .is_ok()
    {
        log::info!(
            "profile-mode spectra detected (MS:1000128) — centroiding peaks on the fly \
             (local-max + intensity-weighted m/z). For best results pre-centroid during \
             conversion (e.g. the converter's peak-picking option)."
        );
    }
}

/// Largest m/z step between two samples of one profile peak, in units of the local sampling
/// step: a longer step is a gap where the writer dropped zero or sub-threshold samples, and
/// the samples beyond it belong to another peak. Three steps tolerate one or two missing
/// samples inside a peak.
const MAX_GAP_STEPS: f64 = 3.0;

/// Sampling step around sample `i`: the smallest positive m/z distance between consecutive
/// samples within two samples of it, or 0 when there is none. Looking past the immediate
/// neighbours lets a sample stranded between two gaps take the step of the peaks around it.
fn sampling_step(profile: &[(f64, f32)], i: usize) -> f64 {
    let last = profile.len() - 1;
    let step = (i.saturating_sub(2)..(i + 2).min(last))
        .map(|j| profile[j + 1].0 - profile[j].0)
        .filter(|&d| d > 0.0)
        .fold(f64::INFINITY, f64::min);
    if step.is_finite() {
        step
    } else {
        0.0
    }
}

/// Collapses each local maximum of a profile and the samples that fall away from it on both
/// sides into one centroid. A neighbour more than [`MAX_GAP_STEPS`] sampling steps away, or
/// beyond either end of the profile, counts as absent (intensity 0), both when testing for a
/// maximum and when extending a peak.
pub(super) fn centroid_profile(profile: &[(f64, f32)]) -> Vec<(f64, f32)> {
    let n = profile.len();
    if n < 3 {
        return profile.to_vec();
    }
    let mut out: Vec<(f64, f32)> = Vec::new();
    let mut i = 0usize;
    while i < n {
        let max_gap = MAX_GAP_STEPS * sampling_step(profile, i);
        let joined = |a: usize, b: usize| profile[b].0 - profile[a].0 <= max_gap;
        let prev = if i > 0 && joined(i - 1, i) {
            profile[i - 1].1
        } else {
            0.0
        };
        let next = if i + 1 < n && joined(i, i + 1) {
            profile[i + 1].1
        } else {
            0.0
        };
        let cur = profile[i].1;
        if cur > 0.0 && cur >= prev && cur > next {
            let mut l = i;
            while l > 0
                && profile[l - 1].1 <= profile[l].1
                && profile[l - 1].1 > 0.0
                && joined(l - 1, l)
            {
                l -= 1;
            }
            let mut r = i;
            while r + 1 < n
                && profile[r + 1].1 <= profile[r].1
                && profile[r + 1].1 > 0.0
                && joined(r, r + 1)
            {
                r += 1;
            }
            let mut wsum = 0f64;
            let mut msum = 0f64;
            let mut apex = 0f32;
            for &(m, it) in &profile[l..=r] {
                wsum += it as f64;
                msum += m * it as f64;
                if it > apex {
                    apex = it;
                }
            }
            if wsum > 0.0 {
                out.push((msum / wsum, apex));
            }
            i = r + 1;
        } else {
            i += 1;
        }
    }
    out
}
