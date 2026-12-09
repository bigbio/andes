//! Charge siblings of the pass-2 nominees: the other charges of each nominated peptidoform in
//! its run whose precursor m/z lies in an isolation window of the run, kept only at charges the
//! run's confident target nominees support, and the (peptidoform, charge) pairs that still need
//! an MS2 prediction.

use std::collections::{BTreeMap, HashMap, HashSet};

use model::Spectrum;
use onnx_infer::predictors::form::{H2O, PROTON};

use crate::dia::rt::PinTable;

use super::{run_windows, CONFIDENT_LLR};
use crate::dia::joint::DEFAULT_PRESENT_PPM;

/// The minimum share of a run's confident target nominees a charge needs before other
/// peptidoforms get a sibling at it; a property of the run's charge distribution, applied to
/// target and decoy sibling sources alike.
const SIBLING_CHARGE_SHARE: f64 = 0.01;

/// Isolation ranges (Th) of each run's windows, by run, as pass 2 places nominees in them
/// ([`run_windows`]).
pub(super) fn isolation_ranges(spectra: &[Spectrum], run_ends: &[usize]) -> Vec<Vec<(f64, f64)>> {
    let run_of = |s: usize| run_ends.partition_point(|&e| e <= s);
    let windows = crate::dia::windows(spectra, run_ends).1;
    (0..run_ends.len().max(1))
        .map(|run| {
            run_windows(&windows, spectra, run, &run_of, DEFAULT_PRESENT_PPM)
                .into_iter()
                .map(|(_, w)| w.iso)
                .collect()
        })
        .collect()
}

/// Every other charge, within the pool table's charge range, of each nominated
/// (peptidoform, run) that is not itself nominated in that run and whose precursor m/z lies in
/// an isolation range of the run (`iso`, by run; within [`DEFAULT_PRESENT_PPM`] as in
/// [`super::window_of`]), as (index into `want`, charge); the first nominee of a peptidoform
/// and run is the source.
pub(super) fn charge_siblings(
    table: &PinTable,
    want: &[usize],
    run_of: &(impl Fn(usize) -> usize + Sync),
    iso: &[Vec<(f64, f64)>],
) -> Vec<(usize, u8)> {
    let key = |i: usize| (table.rows[i].form, run_of(table.rows[i].spec as usize));
    let mut nominated: HashMap<(u32, usize), Vec<u8>> = HashMap::new();
    for &i in want {
        nominated.entry(key(i)).or_default().push(table.rows[i].charge);
    }
    let (lo, hi) = table
        .rows
        .iter()
        .map(|r| r.charge)
        .filter(|&z| z != 0)
        .fold((u8::MAX, 0u8), |(a, b), z| (a.min(z), b.max(z)));
    let mut seen: HashSet<(u32, usize)> = HashSet::new();
    let mut out = Vec::new();
    for (k, &i) in want.iter().enumerate() {
        let fr = key(i);
        if !seen.insert(fr) {
            continue;
        }
        let have = &nominated[&fr];
        let ranges = iso.get(fr.1).map_or(&[][..], Vec::as_slice);
        let mass = &table.forms[fr.0 as usize].1;
        let neutral = mass.res.iter().sum::<f64>() + mass.nterm + H2O;
        for z in lo..=hi {
            let mz = neutral / f64::from(z) + PROTON;
            let tol = mz * DEFAULT_PRESENT_PPM * 1e-6;
            let inside = ranges.iter().any(|&(a, b)| mz >= a - tol && mz <= b + tol);
            if !have.contains(&z) && inside {
                out.push((k, z));
            }
        }
    }
    out
}

/// The (run, charge) pairs supported by the run's confident target nominees: rows of `want`
/// that are targets with `llr` above [`CONFIDENT_LLR`]. A charge is supported in a run when it
/// holds at least [`SIBLING_CHARGE_SHARE`] of the run's confident target nominees.
pub(super) fn supported_charges(
    table: &PinTable,
    want: &[usize],
    llr: &[f64],
    run_of: &(impl Fn(usize) -> usize + Sync),
) -> HashSet<(usize, u8)> {
    let mut per_run: HashMap<usize, (usize, HashMap<u8, usize>)> = HashMap::new();
    for &i in want {
        let r = &table.rows[i];
        let confident = !r.decoy && llr[i] > CONFIDENT_LLR;
        if !confident {
            continue;
        }
        let (n, by_charge) = per_run.entry(run_of(r.spec as usize)).or_default();
        *n += 1;
        *by_charge.entry(r.charge).or_default() += 1;
    }
    let mut out = HashSet::new();
    for (run, (n, by_charge)) in per_run {
        for (z, c) in by_charge {
            if c as f64 >= SIBLING_CHARGE_SHARE * n as f64 {
                out.insert((run, z));
            }
        }
    }
    out
}

/// The `siblings` (from [`charge_siblings`]) whose charge is supported in their run
/// (`support`, from [`supported_charges`]); the sibling's own source row plays no part.
pub(super) fn at_supported_charges(
    table: &PinTable,
    want: &[usize],
    run_of: &(impl Fn(usize) -> usize + Sync),
    support: &HashSet<(usize, u8)>,
    siblings: Vec<(usize, u8)>,
) -> Vec<(usize, u8)> {
    siblings
        .into_iter()
        .filter(|&(k, z)| support.contains(&(run_of(table.rows[want[k]].spec as usize), z)))
        .collect()
}

/// The supported charges of `support` grouped by charge set with their number of runs, as in
/// `z2/3 in 10 runs, z2/3/4 in 2 runs`; `none` when no run supports a charge.
pub(super) fn charge_support_summary(support: &HashSet<(usize, u8)>) -> String {
    let mut by_run: BTreeMap<usize, Vec<u8>> = BTreeMap::new();
    for &(run, z) in support {
        by_run.entry(run).or_default().push(z);
    }
    let mut sets: BTreeMap<Vec<u8>, usize> = BTreeMap::new();
    for mut zs in by_run.into_values() {
        zs.sort_unstable();
        *sets.entry(zs).or_default() += 1;
    }
    let mut out = Vec::new();
    for (zs, n) in &sets {
        let zs: Vec<String> = zs.iter().map(u8::to_string).collect();
        let runs = if *n == 1 { "run" } else { "runs" };
        out.push(format!("z{} in {n} {runs}", zs.join("/")));
    }
    if out.is_empty() {
        "none".to_string()
    } else {
        out.join(", ")
    }
}

/// The distinct (peptidoform, charge) pairs of `siblings` (from [`charge_siblings`]) that
/// `held` says have no prediction yet, sorted.
pub(super) fn sibling_pairs(
    table: &PinTable,
    want: &[usize],
    siblings: &[(usize, u8)],
    held: impl Fn(u32, u8) -> bool,
) -> Vec<(u32, u8)> {
    let mut pairs: Vec<(u32, u8)> = siblings
        .iter()
        .map(|&(k, z)| (table.rows[want[k]].form, z))
        .filter(|&(f, z)| !held(f, z))
        .collect();
    pairs.sort_unstable();
    pairs.dedup();
    pairs
}
