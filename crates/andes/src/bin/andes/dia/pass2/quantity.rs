//! Per-row quantities of pass 2: the quantity window, each ion's area above its background and
//! co-elution correlation, the fragment and MS1 quantities (module doc of `pass2`).

use std::ops::Range;

use super::{
    pearson, IonQuant, RowQuant, Trace, CO_ELUTING_IONS, CYCLES, ION_CORR_HALF_WIDTHS,
    ION_CORR_MIN_CYCLES, QUANT_BACKGROUND_MIN_CYCLES, QUANT_BACKGROUND_REACH_HALF_WIDTHS,
    QUANT_TOP_FRAGMENTS, TOP_IONS,
};

/// The traced cycles of the quantity window of a row whose best cycle is `best`: from `best`,
/// step to the largest `consensus` within ± `half` valid cycles until it stays (the apex), then
/// the apex ± `half`. `None` when `best` is not a valid cycle or the window leaves the valid
/// cycles (the peak is not contained).
pub(super) fn quant_window(
    valid: &[bool; CYCLES],
    consensus: &[f32],
    best: usize,
    half: usize,
) -> Option<Range<usize>> {
    let ok = |k: usize| k < CYCLES && valid[k];
    if !ok(best) {
        return None;
    }
    let value = |k: usize| consensus.get(k).copied().unwrap_or(0.0);
    let mut apex = best;
    for _ in 0..CYCLES {
        let next = (apex.saturating_sub(half)..=(apex + half).min(CYCLES - 1))
            .filter(|&k| ok(k))
            .max_by(|&a, &b| value(a).total_cmp(&value(b)).then(b.cmp(&a)))
            .unwrap_or(apex);
        if value(next) <= value(apex) {
            break;
        }
        apex = next;
    }
    let lo = apex.checked_sub(half)?;
    let hi = apex + half;
    (ok(lo) && ok(hi)).then_some(lo..hi + 1)
}

/// The quantity window moved onto the ions that co-elute best: of the first [`TOP_IONS`]
/// `traces`, the [`CO_ELUTING_IONS`] with the highest `corr` (lower index on ties) are summed
/// per cycle, each less its background from `areas` and floored at 0, and the apex becomes the
/// cycle within `window`'s apex ± `half` where that sum is largest (the apex stays on ties).
/// `window` is returned unchanged when the moved window would leave the `valid` cycles.
pub(super) fn recentred(
    traces: &[Vec<f32>],
    valid: &[bool; CYCLES],
    areas: &[Option<(f64, f64)>],
    corr: &[f64],
    window: Range<usize>,
    half: usize,
) -> Range<usize> {
    let ok = |k: usize| k < CYCLES && valid[k];
    let mut ions: Vec<usize> = (0..traces.len().min(TOP_IONS).min(corr.len())).collect();
    ions.sort_by(|&a, &b| corr[b].total_cmp(&corr[a]).then(a.cmp(&b)));
    ions.truncate(CO_ELUTING_IONS);
    let value = |k: usize| -> f64 {
        ions.iter()
            .map(|&j| {
                let background = areas.get(j).copied().flatten().map_or(0.0, |a| a.1);
                let x = traces[j].get(k).map_or(0.0, |&v| f64::from(v));
                (x - background).max(0.0)
            })
            .sum()
    };
    let apex = (window.start + window.end - 1) / 2;
    let mut best = (apex, value(apex));
    for k in (apex.saturating_sub(half)..=(apex + half).min(CYCLES - 1)).filter(|&k| ok(k)) {
        let v = value(k);
        if v > best.1 {
            best = (k, v);
        }
    }
    match best.0.checked_sub(half) {
        Some(lo) if best.0 != apex && ok(lo) && ok(best.0 + half) => lo..best.0 + half + 1,
        _ => window,
    }
}

/// The `valid` cycles at most [`QUANT_BACKGROUND_REACH_HALF_WIDTHS`] × `half` from the apex of
/// `window` and more than `half` outside it: where [`ion_areas`] measures the background.
fn background_cycles(valid: &[bool], window: &Range<usize>, half: usize) -> Vec<usize> {
    let apex = (window.start + window.end - 1) / 2;
    let reach = QUANT_BACKGROUND_REACH_HALF_WIDTHS * half;
    (apex.saturating_sub(reach)..=apex + reach)
        .filter(|&k| valid.get(k).copied().unwrap_or(false))
        .filter(|&k| k + half < window.start || k >= window.end + half)
        .collect()
}

/// Each trace's (summed intensity over `window` less its background and floored at 0 per
/// cycle, background per cycle); `None` for a trace that does not cover the window. The
/// background of a trace is its median over the `valid` cycles at most
/// [`QUANT_BACKGROUND_REACH_HALF_WIDTHS`] × `half` from the apex and more than `half` outside the
/// window; 0 with fewer than [`QUANT_BACKGROUND_MIN_CYCLES`] such cycles.
pub(crate) fn ion_areas(
    traces: &[Vec<f32>],
    valid: &[bool],
    window: Range<usize>,
    half: usize,
) -> Vec<Option<(f64, f64)>> {
    if window.is_empty() {
        return vec![None; traces.len()];
    }
    let background_cycles = background_cycles(valid, &window, half);
    traces
        .iter()
        .map(|tr| {
            let x = tr.get(window.clone())?;
            let background = if background_cycles.len() < QUANT_BACKGROUND_MIN_CYCLES {
                0.0
            } else {
                let mut b: Vec<f64> = background_cycles
                    .iter()
                    .filter_map(|&k| tr.get(k).map(|&v| f64::from(v)))
                    .collect();
                model::stats::median_mut(&mut b, model::stats::Even::Mean).unwrap_or(0.0)
            };
            let above: f64 = x
                .iter()
                .map(|&v| (f64::from(v) - background).max(0.0))
                .sum();
            Some((above, background))
        })
        .collect()
}

/// Fragment quantity over `window` (the apex ± `half`): the summed intensity there of the first
/// [`QUANT_TOP_FRAGMENTS`] of `traces` (most intense predicted first), each above its
/// background ([`ion_areas`]), and how many of them have signal above background. `None` (and
/// 0) without signal above background.
#[cfg(test)]
pub(crate) fn fragment_quantity(
    traces: &[Vec<f32>],
    valid: &[bool],
    window: Range<usize>,
    half: usize,
) -> (Option<f64>, u8) {
    let top = &traces[..traces.len().min(QUANT_TOP_FRAGMENTS)];
    fragment_sum(&ion_areas(top, valid, window, half))
}

/// The summed area of the ions with signal above background and their number; `None` (and 0)
/// without any.
pub(super) fn fragment_sum(areas: &[Option<(f64, f64)>]) -> (Option<f64>, u8) {
    let mut total = 0f64;
    let mut n_frag = 0u8;
    for &(above, _) in areas.iter().take(QUANT_TOP_FRAGMENTS).flatten() {
        if above > 0.0 && above.is_finite() {
            total += above;
            n_frag += 1;
        }
    }
    if n_frag == 0 || !total.is_finite() || total <= 0.0 {
        return (None, 0);
    }
    (Some(total), n_frag)
}

/// Pearson correlation of each trace with the sum of the other traces over the valid cycles
/// of `apex` ± `reach`; 0 with fewer than [`ION_CORR_MIN_CYCLES`] such cycles.
pub(super) fn ion_correlations(
    traces: &[Vec<f32>],
    valid: &[bool],
    apex: usize,
    reach: usize,
) -> Vec<f64> {
    let cycles: Vec<usize> = (apex.saturating_sub(reach)..=apex + reach)
        .filter(|&k| valid.get(k).copied().unwrap_or(false))
        .collect();
    if cycles.len() < ION_CORR_MIN_CYCLES {
        return vec![0.0; traces.len()];
    }
    let at = |tr: &Vec<f32>, k: usize| f64::from(tr.get(k).copied().unwrap_or(0.0));
    let total: Vec<f64> = cycles
        .iter()
        .map(|&k| traces.iter().map(|tr| at(tr, k)).sum())
        .collect();
    traces
        .iter()
        .map(|tr| {
            let own: Vec<f64> = cycles.iter().map(|&k| at(tr, k)).collect();
            let rest: Vec<f64> = own.iter().zip(&total).map(|(o, t)| t - o).collect();
            pearson(&own, &rest)
        })
        .collect()
}

/// MS1 quantity over `window`: the summed intensity of the monoisotopic and M+1 traces;
/// `None` without monoisotopic signal there.
pub(crate) fn ms1_quantity(mono: &[f32], m1: &[f32], window: Range<usize>) -> Option<f64> {
    let end = window.end.min(mono.len()).min(m1.len());
    let w = window.start.min(end)..end;
    let sum = |v: &[f32]| -> f64 { v[w.clone()].iter().map(|&x| f64::from(x)).sum() };
    let (s_mono, s_m1) = (sum(mono), sum(m1));
    (s_mono > 0.0 && (s_mono + s_m1).is_finite()).then_some(s_mono + s_m1)
}

/// Half-width of the widened quantity window around the recentred apex, in multiples of the
/// run's quantity half-window (dimensionless); the recentred window is kept when the widened one
/// would leave the valid trace or leave too few cycles for a background estimate where the
/// recentred one has enough.
const QUANT_WINDOW_FACTOR: usize = 2;

/// Fragment quantity of a traced row with its window (module doc of `pass2`). The ions'
/// correlations are those at the window found first; the areas are those of the window after
/// [`recentred`].
pub(super) fn row_quantity(
    t: &Trace,
    nj: usize,
    best: usize,
    half: usize,
) -> (RowQuant, Option<Range<usize>>) {
    let consensus: Vec<f32> = (0..CYCLES)
        .map(|k| (0..nj).map(|j| t.x[k][j]).sum())
        .collect();
    let Some(first) = quant_window(&t.valid, &consensus, best, half) else {
        return (RowQuant::default(), None);
    };
    let traces: Vec<Vec<f32>> = (0..nj)
        .map(|j| (0..CYCLES).map(|k| t.x[k][j]).collect())
        .collect();
    let first_areas = ion_areas(&traces, &t.valid, first.clone(), half);
    let apex = (first.start + first.end - 1) / 2;
    let corr = ion_correlations(&traces, &t.valid, apex, ION_CORR_HALF_WIDTHS * half);
    let win = recentred(&traces, &t.valid, &first_areas, &corr, first.clone(), half);
    let win = {
        let c = (win.start + win.end - 1) / 2;
        let h = QUANT_WINDOW_FACTOR * half;
        let ok = |k: usize| k < CYCLES && t.valid[k];
        let enough = |w: &Range<usize>| {
            background_cycles(&t.valid, w, half).len() >= QUANT_BACKGROUND_MIN_CYCLES
        };
        match c.checked_sub(h) {
            Some(lo) if ok(lo) && ok(c + h) && (enough(&(lo..c + h + 1)) || !enough(&win)) => {
                lo..c + h + 1
            }
            _ => win,
        }
    };
    let areas = if win == first {
        first_areas
    } else {
        ion_areas(&traces, &t.valid, win.clone(), half)
    };
    let (frag, n_frag) = fragment_sum(&areas);
    let mut ions = IonQuant {
        n: nj.min(TOP_IONS) as u8,
        ..IonQuant::default()
    };
    for (j, (a, c)) in areas.iter().zip(&corr).take(TOP_IONS).enumerate() {
        let (area, background) = a.unwrap_or((0.0, 0.0));
        ions.area[j] = area as f32;
        ions.background[j] = background as f32;
        ions.corr[j] = *c as f32;
    }
    (
        RowQuant {
            frag,
            n_frag,
            ms1: None,
            ions: Some(ions),
            place: None,
            ion_own: None,
        },
        Some(win),
    )
}
