//! Fit modes shared by labelled peptides and labelled cross-links: a fit at the elution profile
//! of the identified channels, a fit of every channel that keeps the identified channels' own
//! fits, a channel's RT shift profiled against the reference channel, and the log2 ratio of two
//! channels with the covariance of their amplitudes.

use super::fit::{fit_group, FitParams, GroupFit, GroupProbe, ShiftTraces};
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

/// Parabolas fitted after the one through a grid's best point and its neighbours, each through
/// points a quarter as far apart as the last, so the maximum is placed to a 16th of the grid step.
const REFINE_ROUNDS: usize = 2;

/// The vertex of the parabola through `(x[i], y[i])`, kept within `x[0]..=x[2]`; `None` when the
/// three points are not concave or the vertex is not finite.
fn parabola_vertex(x: [f64; 3], y: [f64; 3]) -> Option<f64> {
    if !y.iter().all(|v| v.is_finite()) {
        return None;
    }
    let den = (x[0] - x[1]) * (x[0] - x[2]) * (x[1] - x[2]);
    if den == 0.0 {
        return None;
    }
    let a = (x[2] * (y[1] - y[0]) + x[1] * (y[0] - y[2]) + x[0] * (y[2] - y[1])) / den;
    let b =
        (x[2] * x[2] * (y[0] - y[1]) + x[1] * x[1] * (y[2] - y[0]) + x[0] * x[0] * (y[1] - y[2]))
            / den;
    let vertex = -b / (2.0 * a);
    (a < 0.0 && vertex.is_finite()).then(|| vertex.clamp(x[0].min(x[2]), x[0].max(x[2])))
}

/// Apexes of the reference tried on either side of the apex of its lone fit, a quarter of a peak
/// width apart: one width on either side, while the signal of the other component pulls the lone
/// fit off by a fraction of a width.
const APEX_STEPS_PER_SIDE: i32 = 4;
/// Rounds that refit the reference's apex at the other component's apex and then that
/// component's shift at the new apex, after the first shift profile.
const APEX_ROUNDS: usize = 2;

/// The maximum of `f` over the ascending `grid`: its best point refined by a parabola through
/// its neighbours and `REFINE_ROUNDS` more around the vertex. `None` when the best point
/// is at an edge of the grid or not finite.
fn grid_maximum(grid: &[f64], f: impl Fn(f64) -> f64) -> Option<f64> {
    let y: Vec<f64> = grid.iter().map(|&x| f(x)).collect();
    let k = (0..y.len()).max_by(|&a, &b| y[a].total_cmp(&y[b]))?;
    if k == 0 || k + 1 == y.len() || !y[k].is_finite() {
        return None;
    }
    let (x0, x1, x2) = (grid[k - 1], grid[k], grid[k + 1]);
    let mut best = (x1, y[k]);
    let mut x = parabola_vertex([x0, x1, x2], [y[k - 1], y[k], y[k + 1]]).unwrap_or(x1);
    let mut h = (x1 - x0).min(x2 - x1) / 4.0;
    for _ in 0..REFINE_ROUNDS {
        let xs = [x - h, x, x + h];
        let ys = xs.map(&f);
        for (&xi, &yi) in xs.iter().zip(&ys) {
            if yi > best.1 {
                best = (xi, yi);
            }
        }
        x = parabola_vertex(xs, ys).unwrap_or(best.0);
        h /= 4.0;
    }
    Some(if f(x) >= best.1 { x } else { best.0 })
}

/// The RT shift of component `c` against component `reference`, in seconds: both components
/// are fitted at the width of `reference` fitted alone (kept when its LLR reaches
/// `MIN_WIDTH_LLR`), to the same scans under the same trace weights at every apex and shift, so
/// the likelihood is smooth in both. The shift is profiled over `grid_s` (ascending) at the
/// lone fit's apex, then the apex of `reference` is refitted at the apex of `c` and the shift
/// at the new apex, `APEX_ROUNDS` times; this is done under the noise weights, then again
/// under the robust weights of that solution. Each maximum is refined with parabolas. Both
/// `reference` and `c` stay free throughout, so the envelope of one is not read as the
/// other's signal; every other component is held at amplitude 0. `None` when the reference fit
/// fails, a best shift or apex lies at an edge of its grid, or `c` then falls below
/// `MIN_WIDTH_LLR` in `fit_group`.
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
    let max_shift = grid_s.iter().fold(0.0f64, |m, &d| m.max(d.abs()));
    let traces = ShiftTraces::read(ms1, &p, params, max_shift)?;
    let shifted = |delta: f64| {
        let mut s = p.rt_shift.clone();
        s[c] = delta;
        s
    };
    let step = fr.w / f64::from(APEX_STEPS_PER_SIDE);
    let solve = |weights: &[f64], mut t_ref: f64| -> Option<(f64, f64)> {
        let shift_at = |t: f64| grid_maximum(grid_s, |d| traces.llr(t, &shifted(d), weights));
        let mut delta = shift_at(t_ref)?;
        for _ in 0..APEX_ROUNDS {
            let t_c = t_ref + delta;
            let apexes: Vec<f64> = (-APEX_STEPS_PER_SIDE..=APEX_STEPS_PER_SIDE)
                .map(|k| t_ref + f64::from(k) * step)
                .collect();
            t_ref = grid_maximum(&apexes, |t| traces.llr(t, &shifted(t_c - t), weights))?;
            delta = shift_at(t_ref)?;
        }
        Some((t_ref, delta))
    };
    let (t_noise, d_noise) = solve(traces.noise_weights(), fr.t0)?;
    let robust = traces.robust_weights(t_noise, &shifted(d_noise));
    let (t_ref, shift) = solve(&robust, t_noise)?;
    p.t_hat = t_ref;
    p.rt_shift[c] = shift;
    let fit = fit_group(ms1, &p, params)?;
    (fit.channels[c].llr >= MIN_WIDTH_LLR).then_some(shift)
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
