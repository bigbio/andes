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

/// Isolation range (Th) of a window with target `t` whose spectrum gives no isolation offsets,
/// from the run's distinct finite window targets `layout` (sorted ascending): from the midpoint
/// with the next lower target to the midpoint with the next higher one, so adjacent windows meet
/// without a gap however unevenly they are spaced. An edge window reaches as far on its outer
/// side as on its inner one. The whole m/z axis with no other target (a run with a single
/// window); an empty range at a non-finite `t`.
pub(super) fn layout_range(t: f64, layout: &[f64]) -> (f64, f64) {
    if !t.is_finite() {
        return (t, t);
    }
    let i = layout.partition_point(|&c| c < t);
    let below = i.checked_sub(1).map(|j| layout[j]);
    let above = layout[i..].iter().copied().find(|&c| c > t);
    match (below, above) {
        (Some(b), Some(a)) => (0.5 * (b + t), 0.5 * (t + a)),
        (Some(b), None) => (0.5 * (b + t), t + 0.5 * (t - b)),
        (None, Some(a)) => (t - 0.5 * (a - t), 0.5 * (t + a)),
        (None, None) => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// Isolation range of a window with target `t` and offsets `iso` (from [`isolation_range`]):
/// the offsets when present, else its place among the run's window targets `layout`
/// ([`layout_range`]).
pub(super) fn window_range(t: f64, iso: Option<(f64, f64)>, layout: &[f64]) -> (f64, f64) {
    iso.unwrap_or_else(|| layout_range(t, layout))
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
