//! Where the isolation windows of a DIA run sit on the m/z and mobility axes, and which window
//! each pass-2 precursor is extracted in.

use model::Spectrum;

use crate::dia::joint::DEFAULT_PRESENT_PPM;

/// Where a window sits.
#[derive(Clone, Copy, Debug)]
pub(super) struct Place {
    /// Isolation target (Th).
    pub(super) centre: f64,
    /// Isolation range (Th), lower and upper bound.
    pub(super) iso: (f64, f64),
    pub(super) mobility: Option<(u32, u32)>,
    /// 1/K0 range (Vs/cm2) of the mobility window, low to high; `None` without a scan table.
    pub(super) k0: Option<(f64, f64)>,
    /// Index of the window's first spectrum.
    pub(super) first: u32,
}

/// Isolation target (Th) of a window's spectrum: its isolation target, else its precursor m/z.
pub(super) fn isolation_target(s: &Spectrum) -> f64 {
    s.isolation_target_mz.unwrap_or(s.precursor_mz)
}

/// Isolation range of a window's spectrum: target minus its lower offset to target plus its
/// upper offset; `None` when the offsets are missing.
pub(super) fn isolation_range(s: &Spectrum) -> Option<(f64, f64)> {
    let t = isolation_target(s);
    let off = |o: Option<f64>| o.filter(|v| v.is_finite() && *v >= 0.0);
    match (off(s.isolation_lower_offset), off(s.isolation_upper_offset)) {
        (Some(lo), Some(hi)) if lo + hi > 0.0 => Some((t - lo, t + hi)),
        _ => None,
    }
}

/// Isolation reach (Th) either side of the target of a window whose spectrum gives no isolation
/// offsets: half the median spacing of the run's distinct finite window targets `centres`, so
/// adjacent windows meet halfway. `None` with fewer than two distinct targets.
pub(super) fn layout_reach(centres: &[f64]) -> Option<f64> {
    let mut c: Vec<f64> = centres.iter().copied().filter(|v| v.is_finite()).collect();
    c.sort_by(f64::total_cmp);
    c.dedup();
    let mut gaps: Vec<f64> = c.windows(2).map(|w| w[1] - w[0]).collect();
    if gaps.is_empty() {
        return None;
    }
    gaps.sort_by(f64::total_cmp);
    let n = gaps.len();
    let median = if n % 2 == 1 {
        gaps[n / 2]
    } else {
        0.5 * (gaps[n / 2 - 1] + gaps[n / 2])
    };
    Some(0.5 * median)
}

/// Isolation range of a window with target `t` and offsets `iso` (from [`isolation_range`]):
/// the offsets when present, else [`layout_reach`] `reach` either side of the target, else (a
/// run with a single window and no offsets) the whole m/z axis.
pub(super) fn window_range(t: f64, iso: Option<(f64, f64)>, reach: Option<f64>) -> (f64, f64) {
    match (iso, reach) {
        (Some(r), _) => r,
        (None, Some(h)) => (t - h, t + h),
        (None, None) => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// The window of a nominee at precursor `mz` and `mobility` (NaN without one) among `places`,
/// one [`Place`] per window: of the windows whose isolation range holds `mz` (within the
/// default presence window [`DEFAULT_PRESENT_PPM`], as the search widens a window by its precursor
/// tolerance; adjacent windows may leave sub-mTh gaps), the first by
/// (mobility outside the window, m/z distance to the centre, distance to the window's mobility
/// centre, first spectrum index). Without mobility on either side the mobility keys are equal,
/// so the nearest centre wins.
pub(super) fn window_of(places: &[Place], mz: f64, mobility: f64) -> Option<usize> {
    window_by(places, mz, mobility, |p| {
        p.mobility.map(|(lo, hi)| (f64::from(lo), f64::from(hi)))
    })
}

/// [`window_of`] with the mobility `at` on the axis of `range` (each window's mobility range on
/// that axis, low to high; `None` without one).
pub(super) fn window_by(
    places: &[Place],
    mz: f64,
    at: f64,
    range: impl Fn(&Place) -> Option<(f64, f64)>,
) -> Option<usize> {
    let key = |p: &Place| {
        let (outside, dmob) = match range(p) {
            Some((lo, hi)) if at.is_finite() => (at < lo || at > hi, (0.5 * (lo + hi) - at).abs()),
            _ => (false, 0.0),
        };
        (outside, (p.centre - mz).abs(), dmob, p.first)
    };
    places
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            let tol = mz * DEFAULT_PRESENT_PPM * 1e-6;
            mz >= p.iso.0 - tol && mz <= p.iso.1 + tol
        })
        .min_by(|(_, a), (_, b)| {
            let (ka, kb) = (key(a), key(b));
            ka.0.cmp(&kb.0)
                .then(ka.1.total_cmp(&kb.1))
                .then(ka.2.total_cmp(&kb.2))
                .then(ka.3.cmp(&kb.3))
        })
        .map(|(w, _)| w)
}

/// The rows of each of `n` windows, `at[k]` being row `k`'s window, in row order.
pub(super) fn rows_by_window(at: &[Option<usize>], n: usize) -> Vec<Vec<usize>> {
    let mut by_win = vec![Vec::new(); n];
    for (k, w) in at.iter().enumerate() {
        if let Some(w) = *w {
            by_win[w].push(k);
        }
    }
    by_win
}

/// The 1/K0 range (Vs/cm2) of spectrum `s`'s mobility window in the run's scan tables `table`.
pub(super) fn slice_k0(
    table: Option<&input::DiaScanMobility>,
    s: &Spectrum,
) -> Option<(f64, f64)> {
    let (lo, hi) = table?.k0_range(usize::try_from(s.scan?).ok()?, s.mobility_window?)?;
    Some((f64::from(lo), f64::from(hi)))
}
