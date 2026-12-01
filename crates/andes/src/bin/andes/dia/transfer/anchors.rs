//! The anchor of each target precursor in a run of a DIA study: its retention time in the run
//! expected from the study's other runs ([`crate::dia::pass2`] moves a quantity window that does
//! not hold it). Each run's confident target nominees (pool `dia_llr` above the confident level
//! of pass 2) are observations (precursor, run, nominating scan RT); the study's runs are
//! aligned on them ([`quant::align::align`], the alignment of match between runs), and a
//! precursor's anchor in run r is the median over its other runs of their observations, each
//! mapped to the consensus time, mapped onto r ([`quant::align::Alignment::predict_excluding`]).

use std::collections::HashMap;

use quant::align::{align, AlignParams, Observation};

/// Confident target nominees of one run: precursor keys and nominating scan RTs (min).
pub(super) struct RunApexes {
    pub(super) keys: Vec<u128>,
    pub(super) apex_rt: Vec<f64>,
}

impl RunApexes {
    /// The confident targets of a run's nominee keys (`keys` from
    /// [`crate::dia::study::precursor_key`]).
    pub(super) fn confident(keys: &[u128], decoy: &[bool], dia_llr: &[f64], apex_rt: &[f64]) -> Self {
        let keep: Vec<usize> = (0..keys.len())
            .filter(|&i| !decoy[i] && dia_llr[i] > crate::dia::pass2::CONFIDENT_LLR && apex_rt[i].is_finite())
            .collect();
        RunApexes {
            keys: keep.iter().map(|&i| keys[i]).collect(),
            apex_rt: keep.iter().map(|&i| apex_rt[i]).collect(),
        }
    }
}

/// Each precursor's anchor in run `me` of `runs` (one entry per study run, study order): key ->
/// RT (min). A precursor seen only in `me`, or in runs outside `me`'s aligned component, has none.
pub(super) fn study_anchors(runs: &[RunApexes], me: usize) -> HashMap<u128, f64> {
    let mut index: HashMap<u128, u32> = HashMap::new();
    let mut obs = Vec::new();
    for (r, run) in runs.iter().enumerate() {
        let mut seen = std::collections::HashSet::new();
        for (&k, &rt) in run.keys.iter().zip(&run.apex_rt) {
            if !seen.insert(k) {
                continue;
            }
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
    index
        .into_iter()
        .filter_map(|(k, p)| Some((k, a.predict_excluding(p, me as u16)?.0)))
        .filter(|(_, rt)| rt.is_finite())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn anchor_follows_the_other_runs_through_their_drift() {
        let n = 400usize;
        let keys: Vec<u128> = (0..n as u128).collect();
        let base: Vec<f64> = (0..n).map(|i| 5.0 + 50.0 * i as f64 / n as f64).collect();
        let run = |shift: f64| RunApexes {
            keys: keys.clone(),
            apex_rt: base.iter().map(|t| t + shift).collect(),
        };
        let mut runs = vec![run(0.0), run(1.0), run(-0.5)];
        runs[0].apex_rt[200] = 50.0;
        let anchors = study_anchors(&runs, 0);
        let a = anchors[&200];
        assert!((a - base[200]).abs() < 0.1, "anchor {a} against {}", base[200]);
        assert!((anchors[&100] - base[100]).abs() < 0.1);
    }

    #[test]
    fn a_precursor_seen_only_in_the_run_has_no_anchor() {
        let n = 400usize;
        let keys: Vec<u128> = (0..n as u128).collect();
        let apex: Vec<f64> = (0..n).map(|i| 5.0 + 50.0 * i as f64 / n as f64).collect();
        let mut runs: Vec<RunApexes> = (0..3)
            .map(|_| RunApexes {
                keys: keys.clone(),
                apex_rt: apex.clone(),
            })
            .collect();
        runs[0].keys.push(9999);
        runs[0].apex_rt.push(30.0);
        assert!(!study_anchors(&runs, 0).contains_key(&9999));
        assert!(study_anchors(&runs, 1).contains_key(&9999));
    }
}
