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

/// Largest m/z step between two samples of one profile peak, in units of the sampling step at
/// its apex: a longer step is a gap where the writer dropped zero or sub-threshold samples, and
/// the samples beyond it belong to another peak. Three steps tolerate one or two missing
/// samples inside a peak.
const MAX_GAP_STEPS: f64 = 3.0;

/// Sampling step at sample `i`: the smaller positive m/z distance to its neighbours, or 0 when
/// neither is positive (no sample is then joined to the apex).
fn sampling_step(profile: &[(f64, f32)], i: usize) -> f64 {
    let left = profile[i].0 - profile[i - 1].0;
    let right = profile[i + 1].0 - profile[i].0;
    match (left > 0.0, right > 0.0) {
        (true, true) => left.min(right),
        (true, false) => left,
        (false, true) => right,
        (false, false) => 0.0,
    }
}

pub(super) fn centroid_profile(profile: &[(f64, f32)]) -> Vec<(f64, f32)> {
    let n = profile.len();
    if n < 3 {
        return profile.to_vec();
    }
    let mut out: Vec<(f64, f32)> = Vec::new();
    let mut i = 1usize;
    while i < n - 1 {
        let (prev, cur, next) = (profile[i - 1].1, profile[i].1, profile[i + 1].1);
        if cur > 0.0 && cur >= prev && cur > next {
            let max_gap = MAX_GAP_STEPS * sampling_step(profile, i);
            let joined = |a: usize, b: usize| profile[b].0 - profile[a].0 <= max_gap;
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
