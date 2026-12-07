//! Fit modes shared by labelled peptides and labelled cross-links: a fit at the elution profile
//! of the identified channels, a fit of every channel that keeps the identified channels' own
//! fits, a channel's RT shift profiled against the reference channel, and the log2 ratio of two
//! channels with the covariance of their amplitudes.

use super::fit::{fit_group, FitParams, GroupFit, GroupProbe};
use crate::ms1::Ms1RunIndex;

/// LLR a channel fitted alone must reach for its apex to enter a shift or width estimate.
pub const MIN_WIDTH_LLR: f64 = 25.0;
/// Fewest shift estimates of a channel for its RT shift; fewer leave it at 0.
pub const MIN_SHIFT_PAIRS: usize = 20;
/// Half-range of the shift profile, in elution-peak standard deviations.
pub const SHIFT_SEARCH_PEAK_SDS: f64 = 3.0;

/// `probe` with only component `c` free: every other component is held at amplitude 0.
pub fn alone(probe: &GroupProbe, c: usize) -> GroupProbe {
    let mut p = probe.clone();
    p.free = (0..p.channel_mz.len()).map(|k| k == c).collect();
    p
}

/// A fit at the elution profile of the identified components: `fit` with only the components
/// marked in `identified` free gives the apex and width, `fit` of every component pinned at
/// that apex and width gives the amplitudes, and the result keeps the profile's `rt_z`.
/// Returns the pinned fit and the pinned probe; `None` when either fit fails or `identified`
/// does not cover every component of `probe`.
pub fn fit_at_profile<T>(
    probe: &GroupProbe,
    identified: &[bool],
    fit: impl Fn(&GroupProbe) -> Option<(GroupFit, T)>,
) -> Option<((GroupFit, T), GroupProbe)> {
    if identified.len() != probe.channel_mz.len() {
        return None;
    }
    let mut shape = probe.clone();
    shape.free = identified.to_vec();
    let (profile, _) = fit(&shape)?;
    let mut pinned = probe.clone();
    pinned.t_hat = profile.t0;
    pinned.w_prior = profile.w;
    pinned.pinned = true;
    let (mut group, extra) = fit(&pinned)?;
    group.rt_z = profile.rt_z;
    Some(((group, extra), pinned))
}

/// The fit of every component of `probe` given which are identified: `None` when none is,
/// the free fit when all are, else the fit at the identified components' profile whose
/// identified channels, and the amplitude covariances between identified components, are
/// taken from the free fit when it succeeds.
pub fn fit_channels(
    ms1: &Ms1RunIndex,
    probe: &GroupProbe,
    identified: &[bool],
    params: &FitParams,
) -> Option<GroupFit> {
    let n = probe.channel_mz.len();
    if identified.len() != n || !identified.iter().any(|&x| x) {
        return None;
    }
    if identified.iter().all(|&x| x) {
        return fit_group(ms1, probe, params);
    }
    let ((mut group, ()), _) = fit_at_profile(probe, identified, |p| {
        fit_group(ms1, p, params).map(|f| (f, ()))
    })?;
    let Some(free) = fit_group(ms1, probe, params) else {
        return Some(group);
    };
    for (c, (ch, f)) in group.channels.iter_mut().zip(&free.channels).enumerate() {
        if identified[c] {
            *ch = f.clone();
        }
    }
    if group.amplitude_cov.len() == n * n && free.amplitude_cov.len() == n * n {
        for i in (0..n).filter(|&i| identified[i]) {
            for j in (0..n).filter(|&j| identified[j]) {
                group.amplitude_cov[i * n + j] = free.amplitude_cov[i * n + j];
            }
        }
    }
    Some(group)
}

/// The RT shift of component `c` against component `reference`, in seconds: the apex and width
/// of `reference` fitted alone (kept when its LLR reaches `MIN_WIDTH_LLR`) are pinned, both
/// components are fitted at each shift of `grid_s` (ascending), and the best shift is refined
/// with a parabola through its neighbours. Both `reference` and `c` stay free at every shift, so
/// the envelope of one is not read as the other's signal; every other component is held at
/// amplitude 0. `None` when the reference fit fails, the best shift lies at an edge of the grid,
/// or `c` then falls below `MIN_WIDTH_LLR`.
pub fn profile_shift(
    ms1: &Ms1RunIndex,
    probe: &GroupProbe,
    reference: usize,
    c: usize,
    grid_s: &[f64],
    params: &FitParams,
) -> Option<f64> {
    let n = probe.channel_mz.len();
    if reference >= n || c >= n || c == reference || grid_s.len() < 3 {
        return None;
    }
    let fr = fit_group(ms1, &alone(probe, reference), params).filter(|f| f.llr >= MIN_WIDTH_LLR)?;
    let mut p = probe.clone();
    p.t_hat = fr.t0;
    p.w_prior = fr.w;
    p.pinned = true;
    p.free = (0..n).map(|k| k == reference || k == c).collect();
    p.rt_shift.resize(n, 0.0);
    let mut llr = Vec::with_capacity(grid_s.len());
    let mut llr_c = Vec::with_capacity(grid_s.len());
    for &delta in grid_s {
        p.rt_shift[c] = delta;
        let fit = fit_group(ms1, &p, params);
        llr.push(fit.as_ref().map_or(f64::NEG_INFINITY, |f| f.llr));
        llr_c.push(
            fit.as_ref()
                .map_or(f64::NEG_INFINITY, |f| f.channels[c].llr),
        );
    }
    let k = (0..llr.len()).max_by(|&a, &b| llr[a].total_cmp(&llr[b]))?;
    if k == 0 || k + 1 == llr.len() || !llr[k].is_finite() || llr_c[k] < MIN_WIDTH_LLR {
        return None;
    }
    let (x0, x1, x2) = (grid_s[k - 1], grid_s[k], grid_s[k + 1]);
    let (y0, y1, y2) = (llr[k - 1], llr[k], llr[k + 1]);
    if !(y0.is_finite() && y2.is_finite()) {
        return Some(x1);
    }
    let den = (x0 - x1) * (x0 - x2) * (x1 - x2);
    if den == 0.0 {
        return Some(x1);
    }
    let a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den;
    let b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den;
    let vertex = -b / (2.0 * a);
    if a >= 0.0 || !vertex.is_finite() {
        return Some(x1);
    }
    Some(vertex.clamp(x0.min(x2), x0.max(x2)))
}

/// log2(amplitude of `c` / amplitude of `reference`) and its standard error, including the
/// covariance of the two amplitudes and conditional on the fitted apex and width. `None` unless
/// both amplitudes are positive and the fit's covariance covers exactly its channels (a fit
/// whose satellites were folded into their parents does not). When the fit's normal matrix was
/// singular its covariance is 0 and the error is the diagonal-only one of `log2_ratio`.
pub fn log2_ratio_cov(fit: &GroupFit, c: usize, reference: usize) -> Option<(f64, f64)> {
    let n = fit.channels.len();
    if c >= n || reference >= n || fit.amplitude_cov.len() != n * n {
        return None;
    }
    let (fc, fr) = (&fit.channels[c], &fit.channels[reference]);
    let (ac, ar) = (fc.amplitude, fr.amplitude);
    if ac <= 0.0 || ar <= 0.0 {
        return None;
    }
    let cov = fit.amplitude_cov[c * n + reference];
    let var =
        (fc.amplitude_se / ac).powi(2) + (fr.amplitude_se / ar).powi(2) - 2.0 * cov / (ac * ar);
    let ln2 = std::f64::consts::LN_2;
    Some(((ac / ar).log2(), var.max(0.0).sqrt() / ln2))
}

#[cfg(test)]
#[path = "tests/modes.rs"]
mod tests;
