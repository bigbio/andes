//! Normalisation of a study's quantities across runs (the `quantity_normalized` column), see the
//! parent module doc.

use std::collections::BTreeSet;

use output::dia::quantities::DiaQuantRow;

use super::precursor_key;

/// Precursors quantified in every normalised run that median-level normalisation needs, and
/// the fewest per bin of a retention-time normalisation curve.
pub(super) const MIN_SHARED_PRECURSORS: usize = 20;
/// Ratio between successive candidate bin counts of the retention-time normalisation curves
/// (1, 2, 3, 5, 8, 13, ...), tried up to the evidence limit; the data choose one by two-fold
/// cross-validation ([`rt_bins`]).
const RT_NORM_BIN_STEP: f64 = 1.6;

/// A precursor's quantified runs: (run, log2 quantity, apex retention time in minutes).
type Cells = Vec<(usize, f64, f64)>;

/// Sets `quantity_normalized` of every row (module doc); `rt_min[i]` is the apex retention time
/// of `rows[i]` in its run (minutes, NaN when unknown). Returns each run's median-level factor
/// (`None` for a run left unscaled), runs by `stems` order.
pub(crate) fn normalise(rows: &mut [DiaQuantRow], rt_min: &[f32], stems: &[String]) -> Vec<Option<f64>> {
    use std::collections::BTreeMap;
    let run_of: BTreeMap<&str, usize> = stems.iter().enumerate().map(|(i, s)| (s.as_str(), i)).collect();
    let mut by_key: BTreeMap<(String, u8), Cells> = BTreeMap::new();
    for (i, r) in rows.iter().enumerate() {
        if let (Some(&run), Some(v)) = (run_of.get(r.filename.as_str()), r.quantity) {
            if v > 0.0 && v.is_finite() {
                let rt = rt_min.get(i).map_or(f64::NAN, |&t| f64::from(t));
                by_key
                    .entry((r.peptide.clone(), r.charge))
                    .or_default()
                    .push((run, v.log2(), rt));
            }
        }
    }
    let n_runs = stems.len();
    let mut active: BTreeSet<usize> = by_key.values().flatten().map(|c| c.0).collect();
    let shared = loop {
        if active.len() < 2 {
            break Vec::new();
        }
        let shared: Vec<(&(String, u8), &Cells)> = by_key
            .iter()
            .filter(|(_, v)| active.iter().all(|r| v.iter().any(|c| c.0 == *r)))
            .collect();
        if shared.len() >= MIN_SHARED_PRECURSORS {
            break shared;
        }
        let score = |r: usize| {
            let mut overlap = 0usize;
            let mut total = 0usize;
            for v in by_key.values() {
                if v.iter().any(|c| c.0 == r) {
                    total += 1;
                    overlap += usize::from(v.iter().any(|c| c.0 != r && active.contains(&c.0)));
                }
            }
            (overlap, total, std::cmp::Reverse(r))
        };
        if let Some(drop) = active.iter().copied().min_by_key(|&r| score(r)) {
            active.remove(&drop);
        }
    };
    let mut level: Vec<Option<f64>> = vec![None; n_runs];
    let mut curves: Vec<Option<RtCurve>> = (0..n_runs).map(|_| None).collect();
    if !shared.is_empty() {
        let precursors: Vec<Precursor> = shared
            .iter()
            .map(|((peptide, charge), v)| {
                let cells: Vec<&(usize, f64, f64)> = v.iter().filter(|c| active.contains(&c.0)).collect();
                let mean = cells.iter().map(|c| c.1).sum::<f64>() / cells.len() as f64;
                Precursor {
                    half: precursor_key(peptide, *charge, false) & 1 == 1,
                    cells: cells.iter().map(|c| (c.0, c.2, c.1 - mean)).collect(),
                }
            })
            .collect();
        let all: Vec<&Precursor> = precursors.iter().collect();
        let mut fit = fit_runs(&all, &active, n_runs);
        let stable = stable_half(&precursors, &fit);
        let mut n_stable = precursors.len();
        if stable.len() >= MIN_SHARED_PRECURSORS && stable.len() < precursors.len() {
            n_stable = stable.len();
            fit = fit_runs(&stable, &active, n_runs);
        }
        let bins = &fit.bins;
        if bins.score_one.is_nan() {
            log::info!(
                target: "dia",
                "quantities: median-level normalisation over the {n_stable} most stable of the {} \
                 precursors quantified in every normalised run (too few for \
                 {MIN_SHARED_PRECURSORS} per retention-time bin and half)",
                shared.len()
            );
        } else {
            log::info!(
                target: "dia",
                "quantities: retention-time normalisation over {} bins of the {n_stable} most \
                 stable of the {} precursors quantified in every normalised run (two-fold \
                 cross-validation, held-out median |deviation| {:.4} with 1 bin, {:.4} with {})",
                bins.chosen,
                shared.len(),
                bins.score_one,
                bins.score_chosen,
                bins.chosen
            );
        }
        level = fit.level;
        curves = fit.curves;
    }
    for (r, s) in stems.iter().enumerate() {
        match (level[r], &curves[r]) {
            (Some(l), Some(c)) => log::info!(
                target: "dia",
                "quantities, run {s}: median-level factor {:.4}, over retention time {:.4} to {:.4}",
                l.exp2(),
                c.log2.iter().copied().fold(f64::INFINITY, f64::min).exp2(),
                c.log2.iter().copied().fold(f64::NEG_INFINITY, f64::max).exp2()
            ),
            (Some(l), None) => log::info!(
                target: "dia",
                "quantities, run {s}: median-level factor {:.4} (no apex retention times)",
                l.exp2()
            ),
            _ => log::info!(
                target: "dia",
                "quantities, run {s}: left unscaled (fewer than {MIN_SHARED_PRECURSORS} \
                 quantified precursors shared with the other runs)"
            ),
        }
    }
    for (i, r) in rows.iter_mut().enumerate() {
        let run = run_of.get(r.filename.as_str()).copied();
        let rt = rt_min.get(i).map_or(f64::NAN, |&t| f64::from(t));
        let d = run.and_then(|k| match (&curves[k], level[k]) {
            (Some(c), _) if rt.is_finite() => Some(c.at(rt)),
            (_, l) => l,
        });
        let f = d.map_or(1.0, f64::exp2);
        r.quantity_normalized = r.quantity.filter(|v| *v > 0.0 && v.is_finite()).map(|v| v / f);
    }
    level.into_iter().map(|l| l.map(f64::exp2)).collect()
}

/// A precursor quantified in every normalised run: its cross-validation half and, per run,
/// (run, apex retention time in minutes, log2 deviation from its mean over the runs).
struct Precursor {
    half: bool,
    cells: Vec<(usize, f64, f64)>,
}

/// Normalisation of every run fitted over a set of precursors.
struct RunFit {
    level: Vec<Option<f64>>,
    curves: Vec<Option<RtCurve>>,
    bins: RtBins,
}

impl RunFit {
    /// The log2 factor of run `r` at `rt_min`: its curve, or its median level without a time.
    fn at(&self, r: usize, rt_min: f64) -> Option<f64> {
        match (&self.curves[r], self.level[r]) {
            (Some(c), _) if rt_min.is_finite() => Some(c.at(rt_min)),
            (_, l) => l,
        }
    }
}

/// Median levels and retention-time curves of the `active` runs over `precursors`, the bin
/// count chosen by [`rt_bins`].
fn fit_runs(precursors: &[&Precursor], active: &BTreeSet<usize>, n_runs: usize) -> RunFit {
    let mut dev: Vec<Vec<(f64, f64, bool)>> = vec![Vec::new(); n_runs];
    for p in precursors {
        for &(run, rt, d) in &p.cells {
            dev[run].push((rt, d, p.half));
        }
    }
    let mut level: Vec<Option<f64>> = vec![None; n_runs];
    let mut curves: Vec<Option<RtCurve>> = (0..n_runs).map(|_| None).collect();
    for &r in active {
        let mut d: Vec<f64> = dev[r].iter().map(|p| p.1).collect();
        level[r] = model::stats::median_mut(&mut d, model::stats::Even::Mean);
    }
    let bins = rt_bins(&dev, active);
    for &r in active {
        let timed: Vec<(f64, f64)> = dev[r].iter().filter(|p| p.0.is_finite()).map(|p| (p.0, p.1)).collect();
        curves[r] = rt_curve(timed, bins.chosen);
    }
    RunFit { level, curves, bins }
}

/// The more stable half of `precursors`: within each of the `fit.bins.chosen` equal-count
/// retention-time strata (precursors ordered by their mean apex time, those without a time
/// one more stratum), those whose variance over the runs of the deviation left after `fit` is
/// at most the stratum's median. Precursors that change between runs (the regulated ones) pull
/// a fit over all precursors away from the unchanged majority; refitting on the stable half
/// keeps them out, and the strata keep every retention time represented.
fn stable_half<'p>(precursors: &'p [Precursor], fit: &RunFit) -> Vec<&'p Precursor> {
    let variance = |p: &Precursor| {
        let res: Vec<f64> = p.cells.iter().map(|&(r, rt, d)| d - fit.at(r, rt).unwrap_or(0.0)).collect();
        let mean = res.iter().sum::<f64>() / res.len() as f64;
        res.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / res.len() as f64
    };
    let mean_rt = |p: &Precursor| {
        let t: Vec<f64> = p.cells.iter().map(|c| c.1).filter(|t| t.is_finite()).collect();
        t.iter().sum::<f64>() / t.len() as f64
    };
    let mut timed: Vec<(f64, usize)> = Vec::new();
    let mut untimed: Vec<usize> = Vec::new();
    for (i, p) in precursors.iter().enumerate() {
        match mean_rt(p) {
            t if t.is_finite() => timed.push((t, i)),
            _ => untimed.push(i),
        }
    }
    timed.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let bins = fit.bins.chosen.clamp(1, timed.len().max(1));
    let (size, extra) = (timed.len() / bins, timed.len() % bins);
    let mut strata: Vec<Vec<usize>> = Vec::with_capacity(bins + 1);
    let mut start = 0;
    for b in 0..bins {
        let end = start + size + usize::from(b < extra);
        strata.push(timed[start..end].iter().map(|t| t.1).collect());
        start = end;
    }
    strata.push(untimed);
    let mut keep = Vec::new();
    for s in strata.iter().filter(|s| !s.is_empty()) {
        let var: Vec<f64> = s.iter().map(|&i| variance(&precursors[i])).collect();
        let Some(cut) = model::stats::median_mut(&mut var.clone(), model::stats::Even::Mean) else { continue };
        keep.extend(s.iter().zip(&var).filter(|(_, v)| **v <= cut).map(|(&i, _)| i));
    }
    keep.sort_unstable();
    keep.into_iter().map(|i| &precursors[i]).collect()
}

/// A run's log2 normalisation factor over retention time: the median deviation of each
/// equal-count bin at the bin's mean retention time, linearly interpolated between bins and
/// constant beyond the outer ones.
struct RtCurve {
    centre_min: Vec<f64>,
    log2: Vec<f64>,
}

impl RtCurve {
    fn at(&self, rt_min: f64) -> f64 {
        let c = &self.centre_min;
        let i = c.partition_point(|&x| x <= rt_min);
        if i == 0 {
            return self.log2[0];
        }
        if i == c.len() {
            return self.log2[c.len() - 1];
        }
        let span = c[i] - c[i - 1];
        if span <= 0.0 {
            return self.log2[i];
        }
        let w = (rt_min - c[i - 1]) / span;
        self.log2[i - 1] + w * (self.log2[i] - self.log2[i - 1])
    }
}

/// The curve of `points` (retention time in minutes, log2 deviation) over `bins` equal-count
/// bins (the first `len % bins` one point larger); `None` without points.
fn rt_curve(mut points: Vec<(f64, f64)>, bins: usize) -> Option<RtCurve> {
    if points.is_empty() {
        return None;
    }
    points.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let bins = bins.clamp(1, points.len());
    let (size, extra) = (points.len() / bins, points.len() % bins);
    let mut centre_min = Vec::with_capacity(bins);
    let mut log2 = Vec::with_capacity(bins);
    let mut start = 0;
    for b in 0..bins {
        let end = start + size + usize::from(b < extra);
        let part = &points[start..end];
        centre_min.push(part.iter().map(|p| p.0).sum::<f64>() / part.len() as f64);
        let mut d: Vec<f64> = part.iter().map(|p| p.1).collect();
        log2.push(model::stats::median_mut(&mut d, model::stats::Even::Mean).unwrap_or(0.0));
        start = end;
    }
    Some(RtCurve { centre_min, log2 })
}

/// The bin count of the normalisation curves and its held-out scores.
struct RtBins {
    chosen: usize,
    score_one: f64,
    score_chosen: f64,
}

/// Chooses the number of retention-time bins by two-fold cross-validation over the candidates
/// 1, then each about [`RT_NORM_BIN_STEP`] times the previous: the shared precursors are split
/// in halves by their key, the curves of every active run are fitted on one half and scored on
/// the other (median absolute residual of the deviations, both directions, all runs pooled),
/// and the lowest score wins (fewer bins on ties). A bin count is a candidate only when every
/// bin of every half holds at least [`MIN_SHARED_PRECURSORS`] precursors. `dev[r]` holds run
/// `r`'s (retention time, deviation, half) of the shared precursors.
fn rt_bins(dev: &[Vec<(f64, f64, bool)>], active: &BTreeSet<usize>) -> RtBins {
    let timed = |r: usize, h: bool| -> Vec<(f64, f64)> {
        dev[r].iter().filter(|p| p.0.is_finite() && p.2 == h).map(|p| (p.0, p.1)).collect()
    };
    let smallest_half = active
        .iter()
        .flat_map(|&r| [timed(r, false).len(), timed(r, true).len()])
        .min()
        .unwrap_or(0);
    let mut best = RtBins {
        chosen: 1,
        score_one: f64::NAN,
        score_chosen: f64::NAN,
    };
    let mut candidates = vec![1usize];
    while let Some(&last) = candidates.last() {
        let next = ((last as f64 * RT_NORM_BIN_STEP).round() as usize).max(last + 1);
        if next * MIN_SHARED_PRECURSORS > smallest_half {
            break;
        }
        candidates.push(next);
    }
    for b in candidates.into_iter().filter(|&b| b * MIN_SHARED_PRECURSORS <= smallest_half) {
        let mut residuals = Vec::new();
        for h in [false, true] {
            for &r in active {
                let Some(c) = rt_curve(timed(r, h), b) else { continue };
                residuals.extend(timed(r, !h).iter().map(|p| (p.1 - c.at(p.0)).abs()));
            }
        }
        let Some(score) = model::stats::median_mut(&mut residuals, model::stats::Even::Mean) else {
            continue;
        };
        if b == 1 {
            best = RtBins {
                chosen: 1,
                score_one: score,
                score_chosen: score,
            };
        } else if score < best.score_chosen {
            best.chosen = b;
            best.score_chosen = score;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dia::study::tests::qrow;

    #[test]
    fn median_normalisation_over_shared_precursors() {
        let stems: Vec<String> = ["A", "B", "C"].iter().map(|s| s.to_string()).collect();
        let mut rows = Vec::new();
        for p in 0..25 {
            let base = 1000.0 * (1 + p) as f64;
            rows.push(qrow("A", &format!("P{p}"), base));
            rows.push(qrow("B", &format!("P{p}"), 2.0 * base));
            rows.push(qrow("C", &format!("P{p}"), 0.5 * base));
        }
        for p in 0..10 {
            rows.push(qrow("B", &format!("X{p}"), 1e9));
        }
        let mut missing = qrow("C", "M0", 1.0);
        missing.quantity = None;
        rows.push(missing);
        let f = normalise(&mut rows, &[f32::NAN; 86], &stems);
        for (got, want) in f.iter().zip([1.0, 2.0, 0.5]) {
            assert!((got.unwrap() - want).abs() < 1e-9, "{got:?} vs {want}");
        }
        for p in 0..25 {
            let n: Vec<f64> = rows
                .iter()
                .filter(|r| r.peptide == format!("P{p}"))
                .map(|r| r.quantity_normalized.unwrap())
                .collect();
            assert!(n.iter().all(|v| (v - n[0]).abs() < 1e-6 * n[0]), "{n:?}");
        }
        assert!(rows
            .iter()
            .filter(|r| r.peptide.starts_with('X'))
            .all(|r| r.quantity_normalized == Some(5e8)));
        assert_eq!(rows.last().unwrap().quantity_normalized, None, "missing stays missing");
        assert!(rows.iter().flat_map(|r| r.quantity_normalized).all(|v| v > 0.0 && v.is_finite()));
    }

    #[test]
    fn regulated_precursors_do_not_pull_the_normalisation() {
        let stems: Vec<String> = ["A1", "A2", "B1", "B2"].iter().map(|s| s.to_string()).collect();
        let mut state = 7u64;
        let mut noise = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 33) as f64 / f64::from(1u32 << 31) - 0.5) * 0.4
        };
        let mut rows = Vec::new();
        for p in 0..300 {
            let regulated = p % 5 < 2;
            for (k, s) in stems.iter().enumerate() {
                let up = if regulated && k >= 2 { 1.0 } else { 0.0 };
                rows.push(qrow(s, &format!("P{p}"), 1000.0 * (up + noise()).exp2()));
            }
        }
        let n = rows.len();
        let f = normalise(&mut rows, &vec![f32::NAN; n], &stems);
        let worst = f.iter().map(|l| l.unwrap().log2().abs()).fold(0.0, f64::max);
        assert!(worst < 0.06, "{f:?}");
    }

    #[test]
    fn run_without_shared_precursors_is_left_unscaled() {
        let stems: Vec<String> = ["A", "B", "C"].iter().map(|s| s.to_string()).collect();
        let mut rows = Vec::new();
        for p in 0..30 {
            let base = 100.0 * (1 + p) as f64;
            rows.push(qrow("A", &format!("P{p}"), base));
            rows.push(qrow("B", &format!("P{p}"), 4.0 * base));
            rows.push(qrow("C", &format!("Q{p}"), 3.0 * base));
        }
        let f = normalise(&mut rows, &[f32::NAN; 90], &stems);
        assert!((f[0].unwrap() - 0.5).abs() < 1e-9);
        assert!((f[1].unwrap() - 2.0).abs() < 1e-9);
        assert_eq!(f[2], None);
        for r in &rows {
            if r.filename == "C" {
                assert_eq!(r.quantity_normalized, r.quantity);
            }
        }
        let mut alone = vec![qrow("A", "P0", 7.0)];
        assert_eq!(normalise(&mut alone, &[f32::NAN], &stems), vec![None; 3]);
        assert_eq!(alone[0].quantity_normalized, Some(7.0));
    }

    #[test]
    fn retention_time_drift_is_normalised_away() {
        let stems: Vec<String> = ["A", "B"].iter().map(|s| s.to_string()).collect();
        let mut rows = Vec::new();
        let mut rt = Vec::new();
        let n = 600;
        for p in 0..n {
            let t = 20.0 * p as f64 / n as f64;
            let base = 1000.0 * (1 + p % 37) as f64;
            rows.push(qrow("A", &format!("P{p}"), base));
            rows.push(qrow("B", &format!("P{p}"), base * (t / 10.0).exp2()));
            rt.extend([t as f32, t as f32]);
        }
        let spread = |rows: &[DiaQuantRow]| {
            let lr: Vec<f64> = (n / 10..n - n / 10)
                .map(|p| (rows[2 * p + 1].quantity_normalized.unwrap() / rows[2 * p].quantity_normalized.unwrap()).log2())
                .collect();
            lr.iter().fold(0f64, |m, v| m.max(v.abs()))
        };
        let mut flat = rows.clone();
        normalise(&mut flat, &vec![f32::NAN; rt.len()], &stems);
        assert!(spread(&flat) > 0.7, "median-level leaves the drift: {}", spread(&flat));
        normalise(&mut rows, &rt, &stems);
        assert!(spread(&rows) < 0.1, "drift left: {}", spread(&rows));
    }

    #[test]
    fn rt_curve_interpolates_between_bin_centres() {
        let pts: Vec<(f64, f64)> = (0..40).map(|i| (f64::from(i), if i < 20 { 0.0 } else { 1.0 })).collect();
        let c = rt_curve(pts, 2).unwrap();
        assert_eq!(c.centre_min, vec![9.5, 29.5]);
        assert_eq!(c.at(-5.0), 0.0);
        assert_eq!(c.at(19.5), 0.5);
        assert_eq!(c.at(100.0), 1.0);
        assert!(rt_curve(Vec::new(), 3).is_none());
        assert_eq!(rt_curve(vec![(1.0, 2.0)], 5).unwrap().log2, vec![2.0]);
    }
}
