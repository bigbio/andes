//! A target row's quantity window moved to its anchor: the precursor's retention time in the run
//! expected from the study's other runs (`andes quant extract`, [`crate::dia::transfer`]). When
//! the window reached from the row's best cycle does not hold the anchor, the row may have
//! integrated another peak than the study's other runs did. The window reached from the valid
//! traced cycle nearest the anchor ([`row_quantity`]) replaces it when the row's ions co-elute
//! better there: the mean co-elution correlation of its [`CO_ELUTING_IONS`] best co-eluting ions
//! is higher in the anchored window than in its own.

use std::ops::Range;

use super::quantity::row_quantity;
use super::{RowQuant, Trace, CO_ELUTING_IONS, CYCLES};

/// Mean of the [`CO_ELUTING_IONS`] highest finite ion correlations of a quantity; NaN without one.
fn co_elution(q: &RowQuant) -> f64 {
    let Some(ions) = &q.ions else {
        return f64::NAN;
    };
    let mut c: Vec<f64> = ions.corr[..usize::from(ions.n)]
        .iter()
        .map(|&v| f64::from(v))
        .filter(|v| v.is_finite())
        .collect();
    c.sort_by(|a, b| b.total_cmp(a));
    c.truncate(CO_ELUTING_IONS);
    if c.is_empty() {
        f64::NAN
    } else {
        c.iter().sum::<f64>() / c.len() as f64
    }
}

/// The row's quantity and window at `anchor` (minutes; `tt` the traced cycles' RT) in place of
/// its own quantity `own` over the window `own_window`; `None` (keep the own) without an own
/// window, when the own window holds the anchor, when the anchor lies outside the valid traced
/// cycles, when the window reached from it has no contained peak, or when the ions co-elute no
/// better there.
pub(super) fn moved_to_anchor(
    t: &Trace,
    nj: usize,
    tt: &[f64; CYCLES],
    anchor: f64,
    half: usize,
    own: &RowQuant,
    own_window: Option<&Range<usize>>,
) -> Option<(RowQuant, Range<usize>)> {
    let w = own_window?;
    if !anchor.is_finite() || (tt[w.start]..=tt[w.end - 1]).contains(&anchor) {
        return None;
    }
    let valid: Vec<usize> = (0..CYCLES).filter(|&k| t.valid[k]).collect();
    let (&first, &last) = (valid.first()?, valid.last()?);
    if !(tt[first]..=tt[last]).contains(&anchor) {
        return None;
    }
    let k = valid
        .iter()
        .copied()
        .min_by(|&a, &b| (tt[a] - anchor).abs().total_cmp(&(tt[b] - anchor).abs()))?;
    let (q, win) = row_quantity(t, nj, k, half);
    let win = win?;
    (co_elution(&q) > co_elution(own)).then_some((q, win))
}
