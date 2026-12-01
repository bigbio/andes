//! The anchor of each target precursor in a run of a DIA study: its retention time in the run
//! expected from the study's other runs ([`crate::dia::pass2`] moves a quantity window that does
//! not hold it). Each run's own pass-2 targets (the search's pass-2 table, before transfer) are
//! observations (precursor, run, pass-2 best-cycle RT `p2_rtstar`). The study's runs are aligned
//! on the confident ones only (`p2_dia_llr` above the confident level of pass 2) with
//! [`quant::align::align`], the alignment of match between runs. A precursor's anchor in run r is
//! then the median over its other runs, confident or not, of their observations mapped to the
//! consensus time and onto r.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use output::dia::pass2::read_pass2_keys;
use quant::align::{align, AlignParams, Observation};

use crate::dia::study::precursor_key;

/// Target rows of one run's pass-2 table: precursor keys, best-cycle RTs (min) and whether each
/// is confident. A key appears at most once.
pub(super) struct RunApexes {
    pub(super) keys: Vec<u128>,
    pub(super) apex_rt: Vec<f64>,
    pub(super) confident: Vec<bool>,
}

impl RunApexes {
    /// The targets of a run's pass-2 table at `path`, the first row of each key.
    pub(super) fn read(path: &Path) -> Result<Self, String> {
        let t = read_pass2_keys(path, ["p2_dia_llr", "p2_rtstar"])?;
        let keys: Vec<u128> = (0..t.decoy.len())
            .map(|i| precursor_key(&t.peptide[i], t.charge[i], t.decoy[i]))
            .collect();
        let llr: Vec<f64> = t.features[0].iter().map(|&v| v as f64).collect();
        let rt: Vec<f64> = t.features[1].iter().map(|&v| v as f64).collect();
        Ok(Self::targets(&keys, &t.decoy, &llr, &rt))
    }

    /// The targets of a run's keys (`keys` from [`crate::dia::study::precursor_key`]), the first
    /// row of each key.
    fn targets(keys: &[u128], decoy: &[bool], dia_llr: &[f64], apex_rt: &[f64]) -> Self {
        let mut seen = HashSet::new();
        let keep: Vec<usize> = (0..keys.len())
            .filter(|&i| !decoy[i] && apex_rt[i].is_finite() && seen.insert(keys[i]))
            .collect();
        RunApexes {
            keys: keep.iter().map(|&i| keys[i]).collect(),
            apex_rt: keep.iter().map(|&i| apex_rt[i]).collect(),
            confident: keep
                .iter()
                .map(|&i| dia_llr[i] > crate::dia::pass2::CONFIDENT_LLR)
                .collect(),
        }
    }
}

/// The anchors in run `me` of `runs` (one entry per study run, study order) of the precursors in
/// `wanted`: key -> RT (min). A precursor seen in no other run aligned with `me` has none.
pub(super) fn study_anchors(runs: &[RunApexes], me: usize, wanted: &HashSet<u128>) -> HashMap<u128, f64> {
    let mut index: HashMap<u128, u32> = HashMap::new();
    let mut obs = Vec::new();
    for (r, run) in runs.iter().enumerate() {
        for ((&k, &rt), _) in run.keys.iter().zip(&run.apex_rt).zip(&run.confident).filter(|(_, &c)| c) {
            let n = index.len() as u32;
            let p = *index.entry(k).or_insert(n);
            obs.push(Observation {
                precursor: p,
                run: r as u16,
                rt,
            });
        }
    }
    let a = align(&obs, index.len(), runs.len(), &AlignParams::default());
    let (Some(home), Some(onto)) = (a.component(me as u16), a.maps.get(me).cloned().flatten()) else {
        return HashMap::new();
    };
    let mut seen: HashMap<u128, Vec<f64>> = HashMap::new();
    for (r, run) in runs.iter().enumerate() {
        if r == me || a.component(r as u16) != Some(home) {
            continue;
        }
        let Some(map) = a.maps[r].as_ref() else {
            continue;
        };
        for (&k, &rt) in run.keys.iter().zip(&run.apex_rt) {
            if wanted.contains(&k) {
                seen.entry(k).or_default().push(onto.apply(map.invert(rt)));
            }
        }
    }
    seen.into_iter()
        .filter_map(|(k, mut v)| {
            v.sort_by(f64::total_cmp);
            let n = v.len();
            let m = if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) };
            m.is_finite().then_some((k, m))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(keys: &[u128], apex_rt: Vec<f64>) -> RunApexes {
        RunApexes {
            keys: keys.to_vec(),
            confident: vec![true; keys.len()],
            apex_rt,
        }
    }

    #[test]
    fn anchor_follows_the_other_runs_through_their_drift() {
        let n = 400usize;
        let keys: Vec<u128> = (0..n as u128).collect();
        let base: Vec<f64> = (0..n).map(|i| 5.0 + 50.0 * i as f64 / n as f64).collect();
        let shifted = |s: f64| base.iter().map(|t| t + s).collect::<Vec<_>>();
        let mut runs = vec![run(&keys, shifted(0.0)), run(&keys, shifted(1.0)), run(&keys, shifted(-0.5))];
        runs[0].apex_rt[200] = 50.0;
        let wanted: HashSet<u128> = keys.iter().copied().collect();
        let anchors = study_anchors(&runs, 0, &wanted);
        let a = anchors[&200];
        assert!((a - base[200]).abs() < 0.1, "anchor {a} against {}", base[200]);
        assert!((anchors[&100] - base[100]).abs() < 0.1);
    }

    #[test]
    fn a_precursor_seen_only_in_the_run_has_no_anchor() {
        let n = 400usize;
        let keys: Vec<u128> = (0..n as u128).collect();
        let apex: Vec<f64> = (0..n).map(|i| 5.0 + 50.0 * i as f64 / n as f64).collect();
        let mut runs: Vec<RunApexes> = (0..3).map(|_| run(&keys, apex.clone())).collect();
        runs[0].keys.push(9999);
        runs[0].apex_rt.push(30.0);
        runs[0].confident.push(true);
        let wanted: HashSet<u128> = [9999].into_iter().collect();
        assert!(!study_anchors(&runs, 0, &wanted).contains_key(&9999));
        assert!(study_anchors(&runs, 1, &wanted).contains_key(&9999));
    }

    #[test]
    fn a_precursor_not_confident_anywhere_is_anchored_by_the_confident_alignment() {
        let n = 400usize;
        let keys: Vec<u128> = (0..n as u128).collect();
        let base: Vec<f64> = (0..n).map(|i| 5.0 + 50.0 * i as f64 / n as f64).collect();
        let shifted = |s: f64| base.iter().map(|t| t + s).collect::<Vec<_>>();
        let mut runs = vec![run(&keys, shifted(0.0)), run(&keys, shifted(1.0)), run(&keys, shifted(1.0))];
        for r in &mut runs {
            r.confident[150] = false;
        }
        runs[1].apex_rt[150] = 40.0;
        runs[2].apex_rt[150] = 40.0;
        let wanted: HashSet<u128> = [150].into_iter().collect();
        let a = study_anchors(&runs, 0, &wanted)[&150];
        assert!((a - 39.0).abs() < 0.1, "anchor {a}");
    }
}
