//! DIA-NN-style interference removal before the precursor-level q, with every rule estimated
//! from the run.

use std::collections::HashMap;

use model::Spectrum;
use onnx_infer::predictors::form::{Mass, H2O, PROTON};
use rayon::prelude::*;

use crate::dia::rt::NONE;

/// The interference pool of a run ends at the first block of best scores whose decoys reach
/// this share of its targets: below it, a new precursor is more likely false than true.
const POOL_LOCAL_FDR: f64 = 0.5;
/// Decoys per block of the local false share ([`POOL_LOCAL_FDR`]): with 50, the block's decoy
/// count has a Poisson error of about 14 %.
const POOL_BLOCK_DECOYS: usize = 50;
/// Fragment m/z bin (Th) of interference removal.
const INTERFERENCE_BIN: f64 = 0.02;

/// b/y fragment m/z bins of a precursor, sorted and distinct: charge 1, and 2 for a precursor of
/// charge 3 or more.
fn fragment_bins(mass: &Mass, charge: u8) -> Vec<i64> {
    let total: f64 = mass.res.iter().sum::<f64>() + mass.nterm;
    let mut prefix = mass.nterm;
    let mut out = Vec::new();
    for r in &mass.res[..mass.res.len().saturating_sub(1)] {
        prefix += r;
        for z in 1..=if charge >= 3 { 2u8 } else { 1 } {
            let zf = z as f64;
            for neutral in [total - prefix + H2O, prefix] {
                out.push(((neutral + zf * PROTON) / zf / INTERFERENCE_BIN).round() as i64);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// DIA-NN-style interference removal, blind to labels: a precursor is removed when a
/// higher-scoring precursor of the same run, whose best row is in the same isolation window, an
/// overlapping mobility slice and within `rule.1` seconds of RT, shares at least `rule.0` of its
/// b/y fragment m/z. Returns, per precursor key, whether it is removed.
pub(super) fn interference_removed(
    windows: &mut HashMap<(u32, i64), Vec<Coeluting>>,
    n_keys: usize,
    rule: (f64, f64),
) -> Vec<bool> {
    let mut removed = vec![false; n_keys];
    for ps in windows.values_mut() {
        let hits = interfered(ps, rule);
        for (p, hit) in ps.iter().zip(hits) {
            removed[p.key] = hit;
        }
    }
    removed
}

/// Precursor keys that interference removal takes out, each run on its own and with rules
/// estimated from that run ([`estimate_interference`], [`estimate_neighbours`]): `keys`
/// maps `(run, peptide form, charge)` to a key, `rows` and `line_of` are the scored PIN rows and
/// their PIN lines, `q0` the precursor q before removal.
pub(super) fn removed_keys(
    keys: &HashMap<(String, String, u8), u32>,
    rows: &[(u32, f64, bool, String)],
    line_of: &[usize],
    q0: &[Option<(f64, bool, f64)>],
    table: &crate::dia::rt::PinTable,
    spectra: &[Spectrum],
) -> Vec<bool> {
    let mut run_of = vec![0u32; keys.len()];
    let mut runs: HashMap<&str, u32> = HashMap::new();
    for ((run, _, _), k) in keys {
        let n = runs.len() as u32;
        run_of[*k as usize] = *runs.entry(run.as_str()).or_insert(n);
    }
    let mut best: Vec<Vec<(f64, bool, f64)>> = vec![Vec::new(); runs.len()];
    for (k, p) in q0.iter().enumerate() {
        if let Some(p) = p {
            best[run_of[k] as usize].push(*p);
        }
    }
    let cuts: Vec<PoolCut> = best.into_iter().map(pool_cut).collect();
    let floor: Vec<f64> = cuts.iter().map(|c| c.floor).collect();
    let mut windows = coeluting_windows(rows, line_of, q0, &run_of, &floor, table, spectra);
    let mut removed = vec![false; keys.len()];
    let mut by_run: std::collections::BTreeMap<u32, HashMap<(u32, i64), Vec<Coeluting>>> =
        Default::default();
    for (k, v) in windows.drain() {
        by_run.entry(k.0).or_default().insert(k, v);
    }
    let run_name: HashMap<u32, &str> = runs.iter().map(|(n, &i)| (i, *n)).collect();
    let spans = run_spectra(rows, line_of, &run_of, table);
    for (run, mut windows) in by_run {
        let name = run_name.get(&run).copied().unwrap_or_default();
        log::info!(target: "dia", "interference pool, run {name}: {}", cuts[run as usize]);
        let e = estimate_interference(&windows);
        log::info!(target: "dia", "interference removal, run {name}: {e}");
        if let Some(rule) = e.rule {
            let hit = interference_removed(&mut windows, keys.len(), rule);
            log::info!(
                target: "dia",
                "interference removal, run {name} (shared fragments >= {}, RT within {} s): \
                 {} precursors removed",
                rule.0,
                rule.1,
                hit.iter().filter(|r| **r).count()
            );
            for (r, h) in removed.iter_mut().zip(hit) {
                *r |= h;
            }
        }
        let mut pool: Vec<&Coeluting> = windows.values().flatten().collect();
        pool.sort_by(|a, b| a.rt.total_cmp(&b.rt));
        let pairs = neighbour_pairs(&pool);
        let own = spans.get(&run).map_or(&spectra[..0], |r| &spectra[r.clone()]);
        let e = estimate_neighbours(&pool, &pairs, cycle_seconds(own));
        log::info!(target: "dia", "sequence-neighbour competition, run {name}: {e}");
        if let Some(drt) = e.drt {
            let hit = neighbour_removed(&pool, &pairs, drt, &removed);
            let n = hit.len();
            for k in hit {
                removed[k] = true;
            }
            log::info!(
                target: "dia",
                "sequence-neighbour competition, run {name} (RT within {drt:.2} s, any \
                 isolation window): {n} further precursors removed"
            );
        }
    }
    removed
}

/// Range of spectrum indices of each run (by run index `run_of`), from the first to the last
/// spectrum its scored rows point to; a search keeps each run's spectra contiguous.
fn run_spectra(
    rows: &[(u32, f64, bool, String)],
    line_of: &[usize],
    run_of: &[u32],
    table: &crate::dia::rt::PinTable,
) -> HashMap<u32, std::ops::Range<usize>> {
    let mut span: HashMap<u32, (usize, usize)> = HashMap::new();
    for (r, &line) in rows.iter().zip(line_of) {
        let spec = table.rows[line].spec;
        if spec == NONE {
            continue;
        }
        let e = span
            .entry(run_of[r.0 as usize])
            .or_insert((spec as usize, spec as usize));
        (e.0, e.1) = (e.0.min(spec as usize), e.1.max(spec as usize));
    }
    span.into_iter().map(|(k, (lo, hi))| (k, lo..hi + 1)).collect()
}

/// The run's acquisition cycle (s): the median RT gap between consecutive spectra of one
/// isolation window (centre and width) and mobility slice, from one run's spectra. `None`
/// without two such spectra.
fn cycle_seconds(spectra: &[Spectrum]) -> Option<f64> {
    let mut by_window: HashMap<(i64, i64, (u32, u32)), Vec<f64>> = HashMap::new();
    let centi = |x: f64| (x * MZ_KEY_PER_TH).round() as i64;
    for s in spectra {
        let Some(rt) = s.rt_seconds else { continue };
        let width =
            s.isolation_lower_offset.unwrap_or(0.0) + s.isolation_upper_offset.unwrap_or(0.0);
        by_window
            .entry((
                centi(s.isolation_target_mz.unwrap_or(s.precursor_mz)),
                centi(width),
                s.mobility_window.unwrap_or((0, u32::MAX)),
            ))
            .or_default()
            .push(rt);
    }
    let mut gaps: Vec<f64> = Vec::new();
    for rts in by_window.values_mut() {
        rts.sort_by(f64::total_cmp);
        gaps.extend(rts.windows(2).map(|w| w[1] - w[0]).filter(|g| *g > 0.0));
    }
    if gaps.is_empty() {
        return None;
    }
    let mid = gaps.len() / 2;
    Some(*gaps.select_nth_unstable_by(mid, f64::total_cmp).1)
}

/// Bare sequence with I read as L: I and L are isobaric, so sequences equal this way are one
/// signal, never neighbours.
fn il_sequence(seq: &str) -> Vec<u8> {
    seq.bytes()
        .map(|c| if c == b'I' { b'L' } else { c })
        .collect()
}

/// Pairs `(i, j)`, `i < j`, of one run's pool (`pool`) whose bare sequences are neighbours: the
/// same length, not equal with I and L alike, and either one residue apart or the same residues
/// in another order. Such pairs explain much of each other's fragments by construction, at
/// precursor masses up to one residue apart. Found by hashing each sequence under its residue
/// composition and under each one-residue mask.
fn neighbour_pairs(pool: &[&Coeluting]) -> Vec<(usize, usize)> {
    let seqs: Vec<Vec<u8>> = pool.iter().map(|p| il_sequence(&p.seq)).collect();
    let mut buckets: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    for (i, s) in seqs.iter().enumerate() {
        let mut composition = s.clone();
        composition.sort_unstable();
        composition.insert(0, b'#');
        buckets.entry(composition).or_default().push(i);
        for k in 0..s.len() {
            let mut masked = s.clone();
            masked[k] = b'*';
            buckets.entry(masked).or_default().push(i);
        }
    }
    let mut out: Vec<(usize, usize)> = buckets
        .values()
        .flat_map(|b| {
            b.iter()
                .enumerate()
                .flat_map(move |(n, &i)| b[n + 1..].iter().map(move |&j| (i.min(j), i.max(j))))
        })
        .filter(|&(i, j)| seqs[i] != seqs[j])
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// Whether two pool precursors' mobility slices overlap.
fn mobility_overlap(p: &Coeluting, x: &Coeluting) -> bool {
    slices_overlap(p.mob, x.mob)
}

/// Whether two mobility slices (first and last scan) overlap.
fn slices_overlap(a: (u32, u32), b: (u32, u32)) -> bool {
    !(b.1 <= a.0 || a.1 <= b.0)
}

/// How [`count_pairs`] counts a pair at equal RT.
#[derive(Clone, Copy)]
enum Ties {
    /// Both sides are one group: each unordered pair once, by position.
    Same,
    /// Counted from this side.
    Counted,
    /// Counted from the other side.
    Skipped,
}

/// Adds, for every RT `t` of `from` (sorted), the RTs of `to` (sorted) in `[t + k * cycle,
/// t + (k + 1) * cycle)` to `all[k]` and those [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s later to
/// `null`; `ties` says whether an RT of `to` equal to `t` counts.
fn count_pairs(
    from: &[f64],
    to: &[f64],
    ties: Ties,
    cycle: f64,
    all: &mut [usize],
    null: &mut usize,
) {
    for (a, &t) in from.iter().enumerate() {
        let after = |x: f64| to.partition_point(|&r| r < x);
        let start = match ties {
            Ties::Same => after(t).max(a + 1),
            Ties::Counted => after(t),
            Ties::Skipped => to.partition_point(|&r| r <= t),
        };
        let at = |x: f64| after(x).max(start);
        for (k, n) in all.iter_mut().enumerate() {
            *n += at(t + (k + 1) as f64 * cycle) - at(t + k as f64 * cycle);
        }
        *null += at(t + NULL_MAX_DRT) - at(t + NULL_MIN_DRT);
    }
}

/// Pairs of one run's pool (`pool`) whose mobility slices overlap ([`mobility_overlap`]), the
/// pairs the sequence-neighbour rule can act on, by |dRT| bin of `cycle` s (`nb` bins from 0),
/// and those [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s apart; each unordered pair once. A run without
/// mobility has one slice, and every pair counts.
fn overlapping_pair_counts(pool: &[&Coeluting], cycle: f64, nb: usize) -> (Vec<usize>, usize) {
    let mut slices: Vec<(u32, u32)> = pool.iter().map(|p| p.mob).collect();
    slices.sort_unstable();
    slices.dedup();
    let mut rts: Vec<Vec<f64>> = vec![Vec::new(); slices.len()];
    for p in pool {
        if let Ok(g) = slices.binary_search(&p.mob) {
            rts[g].push(p.rt);
        }
    }
    for r in &mut rts {
        r.sort_by(f64::total_cmp);
    }
    (0..slices.len())
        .into_par_iter()
        .map(|g| {
            let (mut all, mut null) = (vec![0usize; nb], 0usize);
            let own = &rts[g];
            for (h, (&slice, other)) in slices.iter().zip(&rts).enumerate().skip(g) {
                if !slices_overlap(slices[g], slice) {
                    continue;
                }
                if h == g {
                    count_pairs(own, own, Ties::Same, cycle, &mut all, &mut null);
                } else {
                    count_pairs(own, other, Ties::Counted, cycle, &mut all, &mut null);
                    count_pairs(other, own, Ties::Skipped, cycle, &mut all, &mut null);
                }
            }
            (all, null)
        })
        .reduce(
            || (vec![0usize; nb], 0usize),
            |(mut a, null_a), (b, null_b)| {
                for (x, y) in a.iter_mut().zip(&b) {
                    *x += y;
                }
                (a, null_a + null_b)
            },
        )
}

/// Keys of one run's pool precursors (`pool`) that a higher-scoring sequence neighbour
/// (`pairs`, [`neighbour_pairs`]) within `drt` s of RT and an overlapping mobility slice, in any
/// isolation window, beats. Decided from the highest score down: only precursors that stay can
/// remove, so a removed variant does not take out its own neighbours. Precursors already
/// removed (`already`, by key; missing keys count as kept) neither remove nor are returned.
fn neighbour_removed(
    pool: &[&Coeluting],
    pairs: &[(usize, usize)],
    drt: f64,
    already: &[bool],
) -> Vec<usize> {
    let mut of: Vec<Vec<usize>> = vec![Vec::new(); pool.len()];
    for &(i, j) in pairs {
        if (pool[i].rt - pool[j].rt).abs() <= drt && mobility_overlap(pool[i], pool[j]) {
            of[i].push(j);
            of[j].push(i);
        }
    }
    let mut order: Vec<usize> = (0..pool.len()).collect();
    order.sort_by(|&a, &b| pool[b].score.total_cmp(&pool[a].score));
    let gone = |a: usize| already.get(pool[a].key).copied().unwrap_or(false);
    let mut out: Vec<bool> = (0..pool.len()).map(gone).collect();
    for &a in &order {
        if gone(a) {
            continue;
        }
        out[a] = of[a]
            .iter()
            .any(|&c| !out[c] && pool[c].score > pool[a].score);
    }
    (0..pool.len())
        .filter(|&a| out[a] && !gone(a))
        .map(|a| pool[a].key)
        .collect()
}

/// The sequence-neighbour co-elution window of one run, and the evidence behind it.
struct NeighbourEstimate {
    /// `None`: neighbours co-elute little more often than chance, and nothing is removed.
    drt: Option<f64>,
    /// Acquisition cycle (s), the |dRT| bin.
    cycle: f64,
    /// Neighbour pairs in the pool with overlapping mobility slices, and those within one cycle
    /// of RT.
    neighbours: usize,
    at_zero: usize,
    /// Share of all pool pairs that are neighbours: within one cycle, and [`NULL_MIN_DRT`]-
    /// [`NULL_MAX_DRT`] s apart.
    rate0: f64,
    null_rate: f64,
    /// Why removal is off, if it is.
    off: Option<String>,
}

impl std::fmt::Display for NeighbourEstimate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let rule = match self.drt {
            Some(drt) => format!("RT within {drt:.2} s"),
            None => format!("off, {}", self.off.as_deref().unwrap_or("no rule")),
        };
        write!(
            f,
            "{rule} (cycle {:.2} s, {} neighbour pairs, {} within one cycle; neighbour share of \
             pairs {:.2e} within one cycle over {:.2e} {NULL_MIN_DRT}-{NULL_MAX_DRT} s apart)",
            self.cycle, self.neighbours, self.at_zero, self.rate0, self.null_rate
        )
    }
}

/// Estimates the RT window within which sequence neighbours (`pairs`) of one run's pool (`pool`,
/// sorted by RT) are one signal, without labels and from RT alone. Only pairs whose mobility
/// slices overlap count, as only they compete in [`neighbour_removed`]. |dRT| is binned by the
/// acquisition cycle (`cycle`), since precursors of one elution in different isolation windows
/// are sampled up to a cycle apart. In each bin, the share of all pool pairs that are neighbours
/// is compared with that share [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s apart, where pairs cannot
/// co-elute. The window is the
/// start of the first two non-empty bins whose excess share is at or below [`FADE_SHARE`] of
/// the first bin's, at least one cycle.
///
/// Removal is off without a cycle, with a cycle that would need more than
/// [`MAX_NEIGHBOUR_DRT_BINS`] bins over [`DRT_SPAN`], with fewer than [`MIN_NULL_PAIRS`] null
/// pairs or [`MIN_HITS_AT_ZERO`] neighbour pairs within one cycle, an excess there under
/// [`MIN_EXCESS_OVER_NULL`] times the null share, or an excess that does not fade within
/// [`DRT_SPAN`] s.
fn estimate_neighbours(
    pool: &[&Coeluting],
    pairs: &[(usize, usize)],
    cycle: Option<f64>,
) -> NeighbourEstimate {
    let mut e = NeighbourEstimate {
        drt: None,
        cycle: cycle.unwrap_or(f64::NAN),
        neighbours: pairs.len(),
        at_zero: 0,
        rate0: f64::NAN,
        null_rate: f64::NAN,
        off: None,
    };
    let Some(cycle) = cycle.filter(|c| c.is_finite() && *c > 0.0) else {
        e.off = Some("no acquisition cycle".into());
        return e;
    };
    let bins = (DRT_SPAN / cycle).ceil();
    if bins > MAX_NEIGHBOUR_DRT_BINS as f64 {
        e.off = Some(format!(
            "acquisition cycle {cycle:.2e} s is below {:.2} s",
            DRT_SPAN / MAX_NEIGHBOUR_DRT_BINS as f64
        ));
        return e;
    }
    let nb = (bins as usize).max(2);
    let rts: Vec<f64> = pool.iter().map(|p| p.rt).collect();
    let (all, all_null) = overlapping_pair_counts(pool, cycle, nb);
    let competing: Vec<(usize, usize)> = pairs
        .iter()
        .copied()
        .filter(|&(i, j)| mobility_overlap(pool[i], pool[j]))
        .collect();
    e.neighbours = competing.len();
    let (mut near, mut near_null) = (vec![0usize; nb], 0usize);
    for &(i, j) in &competing {
        let dt = (rts[i] - rts[j]).abs();
        let k = (dt / cycle) as usize;
        if k < nb {
            near[k] += 1;
        } else if (NULL_MIN_DRT..NULL_MAX_DRT).contains(&dt) {
            near_null += 1;
        }
    }
    e.at_zero = near[0];
    if all_null < MIN_NULL_PAIRS {
        e.off = Some(format!(
            "fewer than {MIN_NULL_PAIRS} pairs {NULL_MIN_DRT}-{NULL_MAX_DRT} s apart"
        ));
        return e;
    }
    e.null_rate = near_null as f64 / all_null as f64;
    let rate: Vec<f64> = (0..nb)
        .map(|k| near[k] as f64 / all[k].max(1) as f64)
        .collect();
    e.rate0 = rate[0];
    if near[0] < MIN_HITS_AT_ZERO {
        e.off = Some(format!(
            "fewer than {MIN_HITS_AT_ZERO} neighbour pairs within one cycle"
        ));
        return e;
    }
    let excess: Vec<f64> = rate.iter().map(|r| r - e.null_rate).collect();
    if excess[0] <= 0.0 || excess[0] < MIN_EXCESS_OVER_NULL * e.null_rate {
        e.off = Some("neighbours co-elute little more often than chance".into());
        return e;
    }
    let cut = FADE_SHARE * excess[0];
    let filled: Vec<usize> = (1..nb).filter(|&k| all[k] > 0).collect();
    match filled
        .windows(2)
        .find(|w| excess[w[0]] <= cut && excess[w[1]] <= cut)
    {
        Some(w) => e.drt = Some(w[0] as f64 * cycle),
        None => {
            e.off = Some(format!(
                "the neighbour excess does not fade within {DRT_SPAN} s"
            ))
        }
    }
    e
}

/// The precursors of one run that take part in interference removal, learned from its decoys.
#[derive(Debug)]
pub(super) struct PoolCut {
    /// Lowest best score in the pool; `-inf` when the pool holds every precursor.
    pub(super) floor: f64,
    /// Precursors in the pool, and the largest precursor q among them.
    size: usize,
    q: f64,
    /// Precursors of the run, and its decoys.
    total: usize,
    decoys: usize,
}

impl std::fmt::Display for PoolCut {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let how = if self.floor == f64::NEG_INFINITY {
            "all precursors, the local false share never reaches 50 %".to_string()
        } else {
            format!(
                "down to the local false share of 50 %, precursor q <= {:.3}",
                self.q
            )
        };
        write!(
            f,
            "{} of {} precursors ({} decoys), {how}",
            self.size, self.total, self.decoys
        )
    }
}

/// The pool of one run from the `(best score, is decoy, q)` of its precursors: in decreasing
/// score (decoys first on ties), blocks of [`POOL_BLOCK_DECOYS`] decoys and the targets among
/// them; the pool ends before the first block whose decoys reach [`POOL_LOCAL_FDR`] of its
/// targets, and above the best score of that block, so a score tied across the boundary stays
/// out. Without such a block (fewer decoys than one block, or none that false) the pool holds
/// every precursor. Targets and decoys enter by the same score floor.
pub(super) fn pool_cut(mut best: Vec<(f64, bool, f64)>) -> PoolCut {
    best.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
    let decoys = best.iter().filter(|p| p.1).count();
    let (mut start, mut d, mut t) = (0usize, 0usize, 0usize);
    let mut end = best.len();
    for (i, p) in best.iter().enumerate() {
        if p.1 {
            d += 1;
        } else {
            t += 1;
        }
        if d == POOL_BLOCK_DECOYS {
            if d as f64 >= POOL_LOCAL_FDR * t as f64 {
                end = start;
                break;
            }
            (start, d, t) = (i + 1, 0, 0);
        }
    }
    let floor = if end == best.len() {
        f64::NEG_INFINITY
    } else {
        best[..end]
            .iter()
            .map(|p| p.0)
            .filter(|&s| s > best[end].0)
            .fold(f64::INFINITY, f64::min)
    };
    let pool: Vec<&(f64, bool, f64)> = best.iter().filter(|p| p.0 >= floor).collect();
    PoolCut {
        floor,
        size: pool.len(),
        q: pool.iter().map(|p| p.2).fold(0.0, f64::max),
        total: best.len(),
        decoys,
    }
}

/// The best row of each precursor whose best score is at least its run's pool floor
/// ([`pool_cut`], `floor` by run index), grouped by run and isolation window, for
/// [`interference_removed`] and [`estimate_interference`].
pub(super) fn coeluting_windows(
    rows: &[(u32, f64, bool, String)],
    line_of: &[usize],
    q0: &[Option<(f64, bool, f64)>],
    run_of: &[u32],
    floor: &[f64],
    table: &crate::dia::rt::PinTable,
    spectra: &[Spectrum],
) -> HashMap<(u32, i64), Vec<Coeluting>> {
    let n = q0.len();
    let mut best_row: Vec<Option<usize>> = vec![None; n];
    for (i, (k, s, _, _)) in rows.iter().enumerate() {
        let b = &mut best_row[*k as usize];
        if b.is_none_or(|b| *s > rows[b].1) {
            *b = Some(i);
        }
    }
    let mut by_window: HashMap<(u32, i64), Vec<Coeluting>> = HashMap::new();
    for key in 0..n {
        let (Some(i), Some((score, _, _))) = (best_row[key], q0[key]) else {
            continue;
        };
        if score < floor[run_of[key] as usize] {
            continue;
        }
        let r = &table.rows[line_of[i]];
        if r.spec == NONE || r.form == NONE {
            continue;
        }
        let s = &spectra[r.spec as usize];
        let Some(rt) = s.rt_seconds else { continue };
        let form = &table.forms[r.form as usize];
        let frags = fragment_bins(&form.1, r.charge);
        if frags.is_empty() {
            continue;
        }
        let w = (s.isolation_target_mz.unwrap_or(s.precursor_mz) * MZ_KEY_PER_TH).round() as i64;
        by_window
            .entry((run_of[key], w))
            .or_default()
            .push(Coeluting {
                key,
                score,
                rt,
                mob: s.mobility_window.unwrap_or((0, u32::MAX)),
                seq: form.0.seq.clone(),
                frags,
            });
    }
    by_window
}

/// The best row of a precursor in one isolation window of one run, for [`interfered`].
pub(super) struct Coeluting {
    key: usize,
    score: f64,
    rt: f64,
    mob: (u32, u32),
    /// Bare sequence: forms of one peptide share fragments by construction.
    seq: String,
    /// Sorted, distinct fragment m/z bins.
    frags: Vec<i64>,
}

/// Whether each precursor of one window (sorted here by RT) has a higher-scoring one within
/// `rule.1` s of RT, in an overlapping mobility slice, holding at least `rule.0` of its fragments.
/// Forms of the same sequence never remove each other, as in [`estimate_interference`].
fn interfered(ps: &mut [Coeluting], rule: (f64, f64)) -> Vec<bool> {
    ps.sort_by(|a, b| a.rt.total_cmp(&b.rt));
    (0..ps.len())
        .map(|a| {
            let p = &ps[a];
            let lo = ps.partition_point(|x| x.rt < p.rt - rule.1);
            ps[lo..]
                .iter()
                .take_while(|x| x.rt <= p.rt + rule.1)
                .any(|x| {
                    if x.score <= p.score
                        || x.mob.1 <= p.mob.0
                        || p.mob.1 <= x.mob.0
                        || x.seq == p.seq
                    {
                        return false;
                    }
                    let shared = p.frags.iter().filter(|f| x.frags.binary_search(f).is_ok());
                    shared.count() as f64 >= rule.0 * p.frags.len() as f64
                })
        })
        .collect()
}

/// Pairs further apart in RT than this (s) cannot co-elute: their fragment share is the null.
const NULL_MIN_DRT: f64 = 60.0;
/// Pairs are formed up to this RT gap (s).
const NULL_MAX_DRT: f64 = 200.0;
/// Isolation-window centres are keyed at this many bins per Th (0.01 Th), finer than any
/// window spacing.
const MZ_KEY_PER_TH: f64 = 100.0;
/// |dRT| bin (s) and span (s) over which the excess sharing is traced.
const DRT_BIN: f64 = 0.5;
const DRT_SPAN: f64 = 20.0;
/// Most acquisition-cycle bins of |dRT| over [`DRT_SPAN`] in the sequence-neighbour estimate: a
/// shorter cycle (0.05 s), such as one set by a spurious RT gap, turns the estimate off before
/// any bin is allocated.
const MAX_NEIGHBOUR_DRT_BINS: usize = 400;
/// The shared-fragment step removes nothing unless the high-share rate of pairs at the same RT
/// exceeds the null rate by this factor: below it, co-eluting precursors share fragments little
/// more than chance.
const MIN_EXCESS_OVER_NULL: f64 = 5.0;
/// Fewest pairs [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s apart, the null, for a run-wide estimate: at
/// the null rates seen (about 0.001), fewer pairs leave the null rate resting on a handful of hits.
const MIN_NULL_PAIRS: usize = 1000;
/// Fewest co-eluting high-share (or neighbour) pairs in the first |dRT| bin for an estimate:
/// with fewer, the excess in that bin has a Poisson error above 20 %.
const MIN_HITS_AT_ZERO: usize = 20;
/// The excess over the null has faded once two consecutive filled |dRT| bins fall to this
/// share of the excess in the first bin; the RT window ends there.
const FADE_SHARE: f64 = 0.05;

/// An estimated interference rule and the evidence behind it.
pub(crate) struct InterferenceEstimate {
    /// `None`: the run shows no co-elution signal to act on, and nothing is removed.
    pub(crate) rule: Option<(f64, f64)>,
    /// Pairs [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s apart, the null.
    null_pairs: usize,
    /// Null 0.999 quantile of the share: a pair at or above it is a hit.
    s_ref: f64,
    /// Null rate of hits, and the hit rate above it in the first |dRT| bin.
    null_rate: f64,
    excess0: f64,
    /// Why removal is off, if it is.
    off: Option<String>,
}

impl std::fmt::Display for InterferenceEstimate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let rule = match self.rule {
            Some((fr, drt)) => format!("{fr}:{drt}"),
            None => format!("off, {}", self.off.as_deref().unwrap_or("no rule")),
        };
        write!(
            f,
            "{rule} ({} null pairs, hit share {:.3}, hit rate {:.4} over a null {:.4} at 0 s)",
            self.null_pairs, self.s_ref, self.excess0, self.null_rate
        )
    }
}

/// Estimates the shared-fragment rule (share F, RT window DRT) from the run, without labels,
/// over pairs of pool precursors in one window with overlapping mobility slices (share = shared
/// fragment bins over the lower-scoring one's).
/// Pairs of one bare sequence (charge states, modified forms) are skipped: they share fragments
/// at any RT gap, so they would raise the null's top share without being chance.
///
/// - Pairs [`NULL_MIN_DRT`]-[`NULL_MAX_DRT`] s apart cannot co-elute; their 0.999 share quantile
///   is `s_ref`, and their rate of shares >= `s_ref` the null rate.
/// - DRT: the hit rate (share >= `s_ref`) in 0.5 s bins of |dRT|, less the null rate, falls as
///   pairs stop co-eluting. DRT is the start of the first two non-empty bins at or below
///   [`FADE_SHARE`] of the first bin's excess, at least 1 s. Empty bins (gaps on the acquisition
///   cycle) are skipped.
/// - F: the smallest F in 0.20, 0.25 .. 0.80 at which the pairs within DRT that chance alone
///   would put at share >= F (the null rate at F) are at most 1% of those observed.
///
/// Removal is off (no rule) with fewer than 1000 null pairs or 20 hits in the first bin, an
/// excess there under [`MIN_EXCESS_OVER_NULL`] times the null rate, an excess that does not fade
/// within 20 s, or no F that meets the 1% bound.
pub(super) fn estimate_interference(
    windows: &HashMap<(u32, i64), Vec<Coeluting>>,
) -> InterferenceEstimate {
    let mut pairs: Vec<(f64, f64)> = Vec::new();
    for ps in windows.values() {
        let mut ix: Vec<usize> = (0..ps.len()).collect();
        ix.sort_by(|&a, &b| ps[a].rt.total_cmp(&ps[b].rt));
        for (n, &a) in ix.iter().enumerate() {
            for &c in &ix[n + 1..] {
                let (p, x) = (&ps[a], &ps[c]);
                let dt = x.rt - p.rt;
                if dt > NULL_MAX_DRT {
                    break;
                }
                if x.mob.1 <= p.mob.0 || p.mob.1 <= x.mob.0 || x.seq == p.seq {
                    continue;
                }
                let low = if p.score < x.score { p } else { x };
                let shared = p
                    .frags
                    .iter()
                    .filter(|f| x.frags.binary_search(f).is_ok())
                    .count();
                pairs.push((dt, shared as f64 / low.frags.len() as f64));
            }
        }
    }
    estimate_from_pairs(&pairs)
}

/// The rule of [`estimate_interference`] from `(|dRT|, share)` pairs.
fn estimate_from_pairs(pairs: &[(f64, f64)]) -> InterferenceEstimate {
    let mut e = InterferenceEstimate {
        rule: None,
        null_pairs: 0,
        s_ref: f64::NAN,
        null_rate: f64::NAN,
        excess0: f64::NAN,
        off: None,
    };
    let mut null: Vec<f64> = pairs
        .iter()
        .filter(|p| p.0 >= NULL_MIN_DRT)
        .map(|p| p.1)
        .collect();
    e.null_pairs = null.len();
    if null.len() < MIN_NULL_PAIRS {
        e.off = Some(format!(
            "fewer than {MIN_NULL_PAIRS} pairs {NULL_MIN_DRT}-{NULL_MAX_DRT} s apart"
        ));
        return e;
    }
    null.sort_by(f64::total_cmp);
    let quantile = |q: f64| {
        let h = (null.len() - 1) as f64 * q;
        let (lo, hi) = (h.floor() as usize, h.ceil() as usize);
        null[lo] + (null[hi] - null[lo]) * (h - lo as f64)
    };
    let null_at =
        |s: f64| (null.len() - null.partition_point(|&x| x < s)) as f64 / null.len() as f64;
    e.s_ref = quantile(0.999);
    e.null_rate = null_at(e.s_ref);
    let nb = (DRT_SPAN / DRT_BIN) as usize;
    let (mut n, mut hits) = (vec![0usize; nb], vec![0usize; nb]);
    for &(dt, s) in pairs {
        let k = (dt / DRT_BIN) as usize;
        if k < nb {
            n[k] += 1;
            hits[k] += usize::from(s >= e.s_ref);
        }
    }
    let excess: Vec<f64> = (0..nb)
        .map(|k| hits[k] as f64 / n[k].max(1) as f64 - e.null_rate)
        .collect();
    e.excess0 = excess[0];
    if hits[0] < MIN_HITS_AT_ZERO {
        e.off = Some(format!(
            "fewer than {MIN_HITS_AT_ZERO} high-share pairs at the same RT"
        ));
        return e;
    }
    if excess[0] < MIN_EXCESS_OVER_NULL * e.null_rate {
        e.off = Some("co-eluting pairs share fragments little more than chance".into());
        return e;
    }
    let cut = FADE_SHARE * excess[0];
    let filled: Vec<usize> = (1..nb).filter(|&k| n[k] > 0).collect();
    let Some(k) = filled
        .windows(2)
        .find(|w| excess[w[0]] <= cut && excess[w[1]] <= cut)
        .map(|w| w[0])
    else {
        e.off = Some(format!(
            "the excess share does not fade within {DRT_SPAN} s"
        ));
        return e;
    };
    let drt = (k as f64 * DRT_BIN).max(1.0);
    let near: Vec<f64> = pairs.iter().filter(|p| p.0 <= drt).map(|p| p.1).collect();
    let f = (0..=12)
        .map(|i| ((0.2 + 0.05 * i as f64) * 100.0).round() / 100.0)
        .find(|&f| {
            let observed = near.iter().filter(|&&s| s >= f).count() as f64;
            observed > 0.0 && null_at(f) * near.len() as f64 <= 0.01 * observed
        });
    match f {
        Some(f) => e.rule = Some((f, drt)),
        None => e.off = Some("no F up to 0.8 keeps chance pairs under 1%".into()),
    }
    e
}

#[cfg(test)]
#[path = "tests/interference.rs"]
mod tests;
