//! One MS1 peak of an ion in a run belongs to one elution group.
//!
//! A transfer is looked for around a predicted retention time, and the largest feature near
//! it can be the peak of another elution group of the same peptide pair: of the site isomer
//! that elutes next to it, or of the group itself under a second name. Without a rule the
//! peak is then a quantity of both groups. On a dilution series of one cross-linked protein,
//! 444 pairs of accepted values were one peak under two groups, each with a transfer among
//! the two.
//!
//! Among the rows of one ion and run whose features are one peak, the row with the best claim
//! keeps it: an identification before a transfer, then the higher feature score, then the
//! apex closer to where it was looked for. The others are not quantities; they stay in the
//! table and name the group that has the peak.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use quant::lfq::FeatureQuant;

use super::{passes, Evidence, Row, Settings};

/// Whether two features of one ion in one run are the same peak: the apex of one lies within
/// the bounds of the other.
fn same_peak(a: &FeatureQuant, b: &FeatureQuant) -> bool {
    let within =
        |x: &FeatureQuant, y: &FeatureQuant| x.rt_start <= y.apex_rt && y.apex_rt <= x.rt_stop;
    within(a, b) || within(b, a)
}

/// Orders two rows by their claim on a peak, the better one first.
fn by_claim(a: &Row, b: &Row) -> Ordering {
    let identified = |r: &Row| r.spot.evidence == Evidence::Identified;
    let score = |r: &Row| r.score.unwrap_or(f32::NEG_INFINITY);
    let off = |r: &Row| {
        r.feature
            .as_ref()
            .map_or(f64::INFINITY, |f| f.rt_delta_s.abs())
    };
    identified(b)
        .cmp(&identified(a))
        .then(score(b).total_cmp(&score(a)))
        .then(off(a).total_cmp(&off(b)))
        .then(a.group.cmp(&b.group))
}

/// Gives every peak to the row with the best claim and marks the other rows that passed
/// with the group that has it (`Row::lost_to`). Returns how many rows lost their peak.
pub(super) fn resolve(rows: &mut [Row], settings: &Settings) -> usize {
    let mut by_ion_run: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (i, row) in rows.iter().enumerate() {
        if passes(row, settings) {
            by_ion_run
                .entry((row.spot.ion, row.spot.run))
                .or_default()
                .push(i);
        }
    }
    let mut lost = 0;
    for mut candidates in by_ion_run.into_values() {
        if candidates.len() < 2 {
            continue;
        }
        candidates.sort_by(|&a, &b| by_claim(&rows[a], &rows[b]).then(a.cmp(&b)));
        let mut kept: Vec<usize> = Vec::new();
        for c in candidates {
            let owner =
                kept.iter()
                    .copied()
                    .find(|&k| match (&rows[k].feature, &rows[c].feature) {
                        (Some(a), Some(b)) => same_peak(a, b),
                        _ => false,
                    });
            match owner {
                Some(k) if rows[k].group != rows[c].group => {
                    rows[c].lost_to = Some(rows[k].group);
                    lost += 1;
                }
                _ => kept.push(c),
            }
        }
    }
    lost
}

#[cfg(test)]
#[path = "tests/claims.rs"]
mod tests;
