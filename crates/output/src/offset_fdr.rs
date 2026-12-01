//! FDR conditioned on the mass-offset group of an open search.
//!
//! Groups are built from the accepted target offsets, calibrated and split exactly as the
//! mass-offset report does; each group is estimated by its own target-decoy competition and a
//! PSM keeps `max(global q, group q)`.

use std::collections::HashMap;
use std::path::Path;

use crate::fdr::class::{class_tdc_q, ClassCount, ClassMethod};
use crate::offsets::{
    calibration, corrected_delta, measured_precision, offset_peaks, read_pin_offsets, PinOffset,
    MIN_PEAK_PSMS,
};
use crate::percolator::PercolatorPsm;

/// Fewest decoys for a group to be re-estimated; below it the global q stands unchanged.
const MIN_DECOYS: usize = 20;

/// Label of the offsets that fall outside every peak.
const OUTSIDE: &str = "outside every peak";

/// Offset-group assignment of every target and decoy of one run.
#[derive(Debug, Clone, Default)]
pub struct OffsetGroups {
    labels: Vec<String>,
    index: HashMap<String, u32>,
    pub peaks: usize,
    pub precision: f64,
}

impl OffsetGroups {
    fn group_index(&self, psm_id: &str) -> u32 {
        self.index.get(psm_id).copied().unwrap_or(0)
    }

    fn label_of(&self, group: u32) -> &str {
        self.labels
            .get(group as usize)
            .map_or(OUTSIDE, String::as_str)
    }

    /// Label of the group a PSM was assigned to.
    pub fn label(&self, psm_id: &str) -> &str {
        self.label_of(self.group_index(psm_id))
    }

    pub fn len(&self) -> usize {
        self.index.len()
    }

    pub fn is_empty(&self) -> bool {
        self.index.is_empty()
    }
}

fn peak_median(sorted: &[f64]) -> f64 {
    sorted[sorted.len() / 2]
}

/// Groups the offsets of the accepted targets at `fdr` into peaks and assigns every target and
/// decoy to the nearest peak within one precision; the rest share the "outside every peak" group.
pub fn groups_from_pin(
    pin_path: &Path,
    targets: &HashMap<String, PercolatorPsm>,
    decoys: &HashMap<String, PercolatorPsm>,
    fdr: f64,
) -> std::io::Result<OffsetGroups> {
    let rows = read_pin_offsets(pin_path)?;
    let accepted: Vec<&PinOffset> = rows
        .iter()
        .filter(|r| !r.decoy && targets.get(&r.psm_id).is_some_and(|p| p.q_value <= fdr))
        .collect();
    if accepted.is_empty() {
        return Ok(OffsetGroups::default());
    }
    let cal = calibration(&accepted);
    let corrected = |r: &PinOffset| corrected_delta(r, cal.shift(&r.run));
    let mut deltas: Vec<f64> = accepted.iter().map(|r| corrected(r)).collect();
    let precision = measured_precision(&deltas);
    deltas.sort_by(f64::total_cmp);
    let mut labels = vec![OUTSIDE.to_string()];
    let mut bounds: Vec<(f64, f64, u32)> = Vec::new();
    for range in offset_peaks(&deltas, precision) {
        if range.len() < MIN_PEAK_PSMS {
            continue;
        }
        let values = &deltas[range];
        let centre = peak_median(values);
        labels.push(format!("offset {centre:+.4} Da"));
        bounds.push((values[0], values[values.len() - 1], (labels.len() - 1) as u32));
    }
    let peaks = bounds.len();
    let mut index = HashMap::new();
    for row in &rows {
        let known = if row.decoy {
            decoys.contains_key(&row.psm_id)
        } else {
            targets.contains_key(&row.psm_id)
        };
        if !known {
            continue;
        }
        let delta = corrected(row);
        let best = bounds
            .iter()
            .map(|(lo, hi, group)| ((lo - delta).max(delta - hi).max(0.0), *group))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let group = match best {
            Some((distance, group)) if distance <= precision => group,
            _ => 0,
        };
        index.insert(row.psm_id.clone(), group);
    }
    Ok(OffsetGroups {
        labels,
        index,
        peaks,
        precision,
    })
}

/// Recomputes the q-value within each group; a PSM keeps the larger of the global and group q.
pub fn apply_offset_fdr(
    targets: &mut HashMap<String, PercolatorPsm>,
    decoys: &HashMap<String, PercolatorPsm>,
    groups: &OffsetGroups,
) -> Vec<ClassCount> {
    let rank = |p: &PercolatorPsm| p.score.unwrap_or(-p.q_value);
    type GroupRows = (Vec<(f64, usize)>, Vec<f64>);
    let mut by_group: HashMap<u32, GroupRows> = HashMap::new();
    for (i, p) in targets.values().enumerate() {
        by_group
            .entry(groups.group_index(&p.psm_id))
            .or_default()
            .0
            .push((rank(p), i));
    }
    for p in decoys.values() {
        by_group
            .entry(groups.group_index(&p.psm_id))
            .or_default()
            .1
            .push(rank(p));
    }
    let mut raised = vec![f64::NEG_INFINITY; targets.len()];
    let mut counts = Vec::with_capacity(by_group.len());
    for (group, (ts, ds)) in by_group {
        let applied = ds.len() >= MIN_DECOYS;
        if applied {
            for (t, q) in ts.iter().zip(class_tdc_q(&ts, &ds)) {
                raised[t.1] = q;
            }
        }
        counts.push(ClassCount {
            class: groups.label_of(group).to_string(),
            targets: ts.len(),
            decoys: ds.len(),
            method: if applied {
                ClassMethod::ClassTdc
            } else {
                ClassMethod::Global
            },
            pi0: 1.0,
        });
    }
    for (p, q) in targets.values_mut().zip(raised) {
        p.q_value = p.q_value.max(q);
    }
    counts.sort_by(|a, b| b.targets.cmp(&a.targets).then(a.class.cmp(&b.class)));
    counts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::percolator::PercolatorPsm;

    fn psm(id: &str, score: f64, q: f64) -> (String, PercolatorPsm) {
        (
            id.to_string(),
            PercolatorPsm {
                pooled_q_value: None,
                psm_id: id.to_string(),
                q_value: q,
                pep: 0.0,
                score: Some(score),
                peptide: "K.PEPTIDEK.A".into(),
                proteins: "PEPTIDEK".into(),
            },
        )
    }

    fn pin(rows: &[(bool, &str, f64)]) -> tempfile::NamedTempFile {
        use std::io::Write;
        let mut f = tempfile::NamedTempFile::new().unwrap();
        writeln!(
            f,
            "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tisotope_error\tDeltaMass\tAbsDeltaMass\tOpenSite\tPeptide\tProteins"
        )
        .unwrap();
        for (i, (decoy, id, delta)) in rows.iter().enumerate() {
            writeln!(
                f,
                "{id}\t{}\t{}\t1000.0\t1000.0\t0\t{delta}\t{}\t0\tK.PEPTIDEK.A\tP",
                if *decoy { -1 } else { 1 },
                i + 1,
                delta.abs()
            )
            .unwrap();
        }
        f
    }

    fn leaked(prefix: &str, n: usize) -> Vec<&'static str> {
        (0..n)
            .map(|i| Box::leak(format!("{prefix}{i}").into_boxed_str()) as &str)
            .collect()
    }

    #[test]
    fn psms_of_one_offset_share_a_group() {
        let (t, d) = (leaked("t", 6), leaked("d", 6));
        let mut rows = vec![];
        for i in 0..6 {
            rows.push((false, t[i], 15.9949 + 0.0002 * i as f64));
            rows.push((true, d[i], 15.9950));
        }
        let file = pin(&rows);
        let targets: HashMap<String, PercolatorPsm> = (0..6)
            .map(|i| psm(&format!("t{i}"), 10.0 + i as f64, 0.005))
            .collect();
        let decoys: HashMap<String, PercolatorPsm> =
            (0..6).map(|i| psm(&format!("d{i}"), 9.0 + i as f64, 0.005)).collect();
        let groups = groups_from_pin(file.path(), &targets, &decoys, 0.01).unwrap();
        assert_eq!(groups.peaks, 1);
        assert_eq!(groups.len(), 12);
        let labels: std::collections::HashSet<u32> = groups.index.values().copied().collect();
        assert_eq!(labels.len(), 1, "{labels:?}");
    }

    #[test]
    fn a_singleton_offset_does_not_become_a_group() {
        let (t, d) = (leaked("t", 4), leaked("d", 4));
        let mut rows = vec![];
        for i in 0..4 {
            rows.push((false, t[i], 79.9663));
            rows.push((true, d[i], 79.9664));
        }
        rows.push((false, "solo", 42.0106));
        let file = pin(&rows);
        let targets: HashMap<String, PercolatorPsm> = (0..4)
            .map(|i| psm(&format!("t{i}"), 10.0, 0.005))
            .chain(std::iter::once(psm("solo", 5.0, 0.005)))
            .collect();
        let decoys: HashMap<String, PercolatorPsm> =
            (0..4).map(|i| psm(&format!("d{i}"), 9.0, 0.005)).collect();
        let groups = groups_from_pin(file.path(), &targets, &decoys, 0.01).unwrap();
        assert_eq!(groups.peaks, 1);
        assert_eq!(groups.label("solo"), OUTSIDE);
    }

    #[test]
    fn only_accepted_offsets_build_the_peaks() {
        let t = leaked("t", 6);
        let mut rows: Vec<(bool, &str, f64)> = (0..6).map(|i| (false, t[i], 15.9949)).collect();
        rows.push((false, "rejected", 42.0106));
        rows.push((false, "rejected2", 42.0107));
        let file = pin(&rows);
        let mut targets: HashMap<String, PercolatorPsm> = (0..6)
            .map(|i| psm(&format!("t{i}"), 10.0, 0.005))
            .collect();
        targets.extend([psm("rejected", 1.0, 0.5), psm("rejected2", 1.0, 0.5)]);
        let groups = groups_from_pin(file.path(), &targets, &HashMap::new(), 0.01).unwrap();
        assert_eq!(groups.peaks, 1, "the rejected offsets do not form a peak");
        assert_eq!(groups.label("rejected"), OUTSIDE);
        assert_eq!(groups.label("rejected2"), OUTSIDE);
    }

    #[test]
    fn a_group_with_enough_decoys_raises_the_q_of_its_targets() {
        let (t, d, u) = (leaked("t", 100), leaked("d", 20), leaked("u", 40));
        let mut rows: Vec<(bool, &str, f64)> = (0..100).map(|i| (false, t[i], 15.9949)).collect();
        rows.extend((0..20).map(|i| (true, d[i], 15.9950)));
        rows.extend((0..40).map(|i| (false, u[i], 79.9663)));
        let file = pin(&rows);
        let mut targets: HashMap<String, PercolatorPsm> = (0..100)
            .map(|i| psm(&format!("t{i}"), 10.0 - i as f64 * 0.01, 0.005))
            .chain((0..40).map(|i| psm(&format!("u{i}"), 20.0 + i as f64, 0.005)))
            .collect();
        let decoys: HashMap<String, PercolatorPsm> = (0..20)
            .map(|i| psm(&format!("d{i}"), 9.9 + i as f64 * 0.001, 0.005))
            .collect();
        let groups = groups_from_pin(file.path(), &targets, &decoys, 0.01).unwrap();
        assert_eq!(groups.peaks, 2);
        let before: HashMap<String, f64> =
            targets.iter().map(|(id, p)| (id.clone(), p.q_value)).collect();
        let counts = apply_offset_fdr(&mut targets, &decoys, &groups);
        let deamidated = counts
            .iter()
            .find(|c| c.class.starts_with("offset +15.99"))
            .expect("the deamidation group");
        assert_eq!(deamidated.method, ClassMethod::ClassTdc);
        assert!(
            targets.get("t0").unwrap().q_value > before["t0"],
            "the crowded group raises its targets' q"
        );
        assert_eq!(
            targets.get("u0").unwrap().q_value,
            before["u0"],
            "a group without decoys keeps the global q"
        );
        let loose = counts
            .iter()
            .find(|c| c.class.starts_with("offset +79.96"))
            .expect("the phospho group");
        assert_eq!(loose.method, ClassMethod::Global);
    }
}
