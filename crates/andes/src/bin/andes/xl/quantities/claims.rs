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
//!
//! With a labelled reagent family the feature of a row is that of one channel, measured at
//! the channel's m/z on its own time, while the row stands for the elution peak of all its
//! channels on the time of the first channel, where its group was formed and where the joint
//! fit measures it. Two rows of one ion and run are therefore compared there: each feature,
//! bounds and apex, less the shift of its channel (`Row::shift_s`). Two features of different
//! channels at one raw apex then lie as far apart as their channels' shifts differ, as the
//! elution peaks their rows stand for do. Two features of one channel are one signal at one
//! m/z, so they are also one peak where they overlap as measured, even when the ion's own
//! shift placed one of them and the run's shift the other. Without a family every channel is
//! the first, every shift is 0, and the features are compared as measured.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use quant::lfq::FeatureQuant;

use super::{passes, Evidence, Row, Settings};

/// A feature of a row, the channel it was measured in (`Row::channel`) and that channel's
/// shift in seconds (`Row::shift_s`).
pub(super) type Placed<'a> = (&'a FeatureQuant, usize, f64);

/// Whether two features of one ion in one run are the same peak: the apex of one lies within
/// the bounds of the other on the time of the first channel, or, for two features of one
/// channel, as measured.
pub(super) fn same_peak(
    (a, a_channel, a_shift): Placed<'_>,
    (b, b_channel, b_shift): Placed<'_>,
) -> bool {
    let within = |x: &FeatureQuant, dx: f64, y: &FeatureQuant, dy: f64| {
        let apex = y.apex_rt - dy;
        x.rt_start - dx <= apex && apex <= x.rt_stop - dx
    };
    let overlap = |da: f64, db: f64| within(a, da, b, db) || within(b, db, a, da);
    overlap(a_shift, b_shift) || (a_channel == b_channel && overlap(0.0, 0.0))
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
                        (Some(a), Some(b)) => same_peak(
                            (a, rows[k].channel, rows[k].shift_s),
                            (b, rows[c].channel, rows[c].shift_s),
                        ),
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
