//! Elution groups: the chromatographic peaks of a cross-linked peptide pair across the runs,
//! and the link sites of each.
//!
//! Matches of one peptide pair that differ in the linked residues have one mass. They are one
//! elution peak when the search could not tell the sites apart, and two peaks when the pair
//! exists as two site isomers. The features of the matches are therefore grouped on the
//! common time scale of the aligned runs, without regard to their sites: features closer
//! than a peak width plus the alignment error are one group, measured once. A group whose
//! matches agree on the sites is site-resolved when no other group of the pair has more
//! support for those sites; any other group is reported with the sites its matches name but
//! does not enter a residue pair's quantity.

use std::collections::BTreeMap;

use model::stats::{median_mut, Even};

use super::library::Library;

/// The full width at half maximum of a Gaussian peak in standard deviations: 2 sqrt(2 ln 2).
pub(super) const FWHM_PER_SD: f64 = 2.354_820_045_030_949;

/// Two features of one elution peak in two runs differ by the alignment error of both runs;
/// this many standard deviations of that difference are allowed between neighbours of a
/// group, on top of the width of a peak.
const GAP_ALIGN_SDS: f64 = 3.0;

/// A match places its link decisively when its best link site scores at least this much
/// better than any other site of the same peptides (`Match::site_margin`), in units of the
/// peptide score.
///
/// Calibrated on a synthetic peptide library with designated link residues (Matzinger et al.,
/// DSSO, searched with K, S, T, Y and the protein N-terminus): of 2,765 target matches at a
/// 5 % q-value whose peptides have another possible site, the 14 with a margin below 4 named
/// the designated residue in 10 cases (71 %); from 4 on, 99 % did, the rate of all matches.
pub(super) const DECISIVE_SITE_MARGIN: f64 = 4.0;

/// The feature of an accepted match in its run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Peak {
    /// The match, as its index in the library.
    pub(super) matched: usize,
    pub(super) ion: usize,
    pub(super) run: usize,
    /// The apex in the run, in seconds.
    pub(super) rt: f64,
    /// The apex on the common time scale, in seconds; `None` in a run that is not aligned.
    pub(super) time: Option<f64>,
    pub(super) area: f64,
}

/// What the matches of a group say for one assignment of link sites.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Support {
    /// The sites, as their index in the library.
    pub(super) sites: usize,
    /// The runs with a match that assigns them.
    pub(super) runs: usize,
    /// The runs with a match that places them decisively (`DECISIVE_SITE_MARGIN`).
    pub(super) decisive_runs: usize,
    /// The best score of such a match.
    pub(super) score: f64,
}

/// One elution peak of a peptide pair across the runs.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Group {
    pub(super) pair: usize,
    /// 1-based position among the groups of its pair.
    pub(super) index: u32,
    /// The median apex of its members on the common time scale, in seconds; `None` for a
    /// group of a run that is not aligned.
    pub(super) time: Option<f64>,
    /// The peaks that are quantified, as indices into the peaks: of each ion and run the
    /// largest.
    pub(super) members: Vec<usize>,
    /// Every peak of the group.
    pub(super) peaks: Vec<usize>,
    /// The link sites its matches assign, the best supported first; never empty.
    pub(super) support: Vec<Support>,
    /// Whether the group stands for its first sites alone.
    pub(super) resolved: bool,
}

impl Group {
    /// The sites the group is reported with.
    pub(super) fn sites(&self) -> usize {
        self.support[0].sites
    }
}

/// The largest distance, in seconds, between neighbouring features of one group.
pub(super) fn gap_s(peak_sd_s: f64, align_sd_s: f64) -> f64 {
    FWHM_PER_SD * peak_sd_s + GAP_ALIGN_SDS * std::f64::consts::SQRT_2 * align_sd_s
}

fn support_of(ids: &[usize], peaks: &[Peak], lib: &Library) -> Vec<Support> {
    let mut by_sites: BTreeMap<usize, (Vec<usize>, Vec<usize>, f64)> = BTreeMap::new();
    for &i in ids {
        let m = &lib.matches[peaks[i].matched];
        let entry = by_sites
            .entry(m.sites)
            .or_insert((Vec::new(), Vec::new(), f64::NEG_INFINITY));
        if !entry.0.contains(&m.run) {
            entry.0.push(m.run);
        }
        if m.site_margin >= DECISIVE_SITE_MARGIN && !entry.1.contains(&m.run) {
            entry.1.push(m.run);
        }
        entry.2 = entry.2.max(m.score);
    }
    let mut support: Vec<Support> = by_sites
        .into_iter()
        .map(|(sites, (runs, decisive, score))| Support {
            sites,
            runs: runs.len(),
            decisive_runs: decisive.len(),
            score,
        })
        .collect();
    support.sort_by(|a, b| stronger(b, a).then(a.sites.cmp(&b.sites)));
    support
}

/// Orders support by the runs with a decisive match, then by all runs, then by the best score.
fn stronger(a: &Support, b: &Support) -> std::cmp::Ordering {
    a.decisive_runs
        .cmp(&b.decisive_runs)
        .then(a.runs.cmp(&b.runs))
        .then(a.score.total_cmp(&b.score))
}

fn group_of(pair: usize, ids: &[usize], peaks: &[Peak], lib: &Library) -> Group {
    let mut largest: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    for &i in ids {
        let p = &peaks[i];
        largest
            .entry((p.ion, p.run))
            .and_modify(|kept| {
                if p.area > peaks[*kept].area {
                    *kept = i;
                }
            })
            .or_insert(i);
    }
    let members: Vec<usize> = largest.into_values().collect();
    let mut times: Vec<f64> = members.iter().filter_map(|&i| peaks[i].time).collect();
    Group {
        pair,
        index: 0,
        time: median_mut(&mut times, Even::Upper),
        members,
        peaks: ids.to_vec(),
        support: support_of(ids, peaks, lib),
        resolved: false,
    }
}

/// A group is resolved when the matches that place their link decisively assign one pair of
/// sites, at least one does, and no other group has more support for those sites. A match
/// whose site margin is below `DECISIVE_SITE_MARGIN` neither confirms nor contradicts.
fn resolve(groups: &mut [Group]) {
    let mut owner: BTreeMap<usize, (Support, usize)> = BTreeMap::new();
    for (g, group) in groups.iter().enumerate() {
        for s in &group.support {
            owner
                .entry(s.sites)
                .and_modify(|kept| {
                    if stronger(s, &kept.0).is_gt() {
                        *kept = (*s, g);
                    }
                })
                .or_insert((*s, g));
        }
    }
    for (g, group) in groups.iter_mut().enumerate() {
        let mut placing = group.support.iter().filter(|s| s.decisive_runs > 0);
        group.resolved = match (placing.next(), placing.next()) {
            (Some(only), None) => {
                only.sites == group.sites()
                    && owner.get(&only.sites).is_some_and(|kept| kept.1 == g)
            }
            _ => false,
        };
    }
}

/// Groups the peaks of each peptide pair: sorted by time, a distance above `gap_s` between
/// neighbours starts a new group. The peaks of a run that is not aligned are grouped among
/// themselves, on the run's own time.
pub(super) fn cluster(peaks: &[Peak], lib: &Library, gap_s: f64) -> Vec<Group> {
    let mut parts: BTreeMap<(usize, Option<usize>), Vec<usize>> = BTreeMap::new();
    for (i, p) in peaks.iter().enumerate() {
        let own_run = p.time.map_or(Some(p.run), |_| None);
        parts
            .entry((lib.ions[p.ion].pair, own_run))
            .or_default()
            .push(i);
    }
    let at = |i: usize| peaks[i].time.unwrap_or(peaks[i].rt);
    let mut groups: Vec<Group> = Vec::new();
    for ((pair, _), mut ids) in parts {
        ids.sort_by(|&a, &b| at(a).total_cmp(&at(b)).then(a.cmp(&b)));
        let mut start = 0;
        for k in 1..=ids.len() {
            if k == ids.len() || at(ids[k]) - at(ids[k - 1]) > gap_s {
                groups.push(group_of(pair, &ids[start..k], peaks, lib));
                start = k;
            }
        }
    }
    let mut seen: BTreeMap<usize, u32> = BTreeMap::new();
    for group in &mut groups {
        let n = seen.entry(group.pair).or_insert(0);
        *n += 1;
        group.index = *n;
    }
    resolve(&mut groups);
    groups
}

#[cfg(test)]
#[path = "tests/groups.rs"]
mod tests;
