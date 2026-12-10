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

use super::labelled::ChannelShift;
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
///
/// The margin includes the secondary-site penalty of the search, so a lysine is decisive over
/// a serine, threonine or tyrosine unless the spectrum favours that residue by more than the
/// penalty less this margin. The library's designated residues are lysines and cannot test
/// how often that choice is wrong; a search with lysine as the only site assumes the same.
pub(super) const DECISIVE_SITE_MARGIN: f64 = 4.0;

/// The feature of an accepted match in its run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Peak {
    /// The match, as its index in the library.
    pub(super) matched: usize,
    pub(super) ion: usize,
    pub(super) run: usize,
    /// The apex in the run, in seconds, on the time of the first channel of a labelled
    /// reagent family: the apex less the RT shift of its match (`labelled::RunTime::shift`).
    pub(super) rt: f64,
    /// The shift `rt` was put on the first channel's time at, and where it was learnt; no
    /// shift, at level `None`, without a labelled reagent family and in its first channel.
    pub(super) shift: ChannelShift,
    /// The apex on the common time scale, in seconds; `None` in a run that is not aligned.
    pub(super) time: Option<f64>,
    /// The alignment component whose time scale `time` is on; `None` in a run that is not
    /// aligned.
    pub(super) component: Option<u32>,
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
    /// The best score of such a match; negative infinity when no match places them
    /// decisively.
    pub(super) score: f64,
    /// The best score of any match that assigns them, which orders sites that no match
    /// places decisively.
    pub(super) any_score: f64,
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
    /// The time scale its peaks are on (`Scale`).
    pub(super) scale: Scale,
}

/// The time scale of a peak: `(None, Some(component))` for a peak on the common time scale of
/// an alignment component, `(Some(run), None)` for a peak of a run that is not aligned, on the
/// run's own time. Peaks and groups on different scales are never compared.
pub(super) type Scale = (Option<usize>, Option<u32>);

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
    type Tally = (Vec<usize>, Vec<usize>, f64, f64);
    let mut by_sites: BTreeMap<usize, Tally> = BTreeMap::new();
    for &i in ids {
        let m = &lib.matches[peaks[i].matched];
        let entry = by_sites.entry(m.sites).or_insert((
            Vec::new(),
            Vec::new(),
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ));
        if !entry.0.contains(&m.run) {
            entry.0.push(m.run);
        }
        if m.site_margin >= DECISIVE_SITE_MARGIN {
            if !entry.1.contains(&m.run) {
                entry.1.push(m.run);
            }
            entry.2 = entry.2.max(m.score);
        }
        entry.3 = entry.3.max(m.score);
    }
    let mut support: Vec<Support> = by_sites
        .into_iter()
        .map(|(sites, (runs, decisive, score, any_score))| Support {
            sites,
            runs: runs.len(),
            decisive_runs: decisive.len(),
            score,
            any_score,
        })
        .collect();
    support.sort_by(|a, b| stronger(b, a).then(a.sites.cmp(&b.sites)));
    support
}

/// Orders support for the ownership of its sites between groups: by the runs with a decisive
/// match, then by all runs, then by the best score of a decisive match. The score of a match
/// below `DECISIVE_SITE_MARGIN` does not enter.
fn claim(a: &Support, b: &Support) -> std::cmp::Ordering {
    a.decisive_runs
        .cmp(&b.decisive_runs)
        .then(a.runs.cmp(&b.runs))
        .then(a.score.total_cmp(&b.score))
}

/// Orders the support of one group as `claim` does, then by the best score of any match, which
/// only orders the sites a group is reported with.
fn stronger(a: &Support, b: &Support) -> std::cmp::Ordering {
    claim(a, b).then(a.any_score.total_cmp(&b.any_score))
}

fn group_of(pair: usize, scale: Scale, ids: &[usize], peaks: &[Peak], lib: &Library) -> Group {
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
        scale,
    }
}

/// A group is resolved when the matches that place their link decisively assign one pair of
/// sites, at least one does, and it has more support for those sites than any other group on
/// its time scale (`claim`); two groups with equal support for the sites both stay unresolved.
/// A match whose site margin is below `DECISIVE_SITE_MARGIN` neither confirms nor contradicts.
/// Groups on two scales hold disjoint runs, so they do not compete for sites.
fn resolve(groups: &mut [Group]) {
    let mut owner: BTreeMap<(Scale, usize), (Support, Option<usize>)> = BTreeMap::new();
    for (g, group) in groups.iter().enumerate() {
        for s in &group.support {
            owner
                .entry((group.scale, s.sites))
                .and_modify(|kept| match claim(s, &kept.0) {
                    std::cmp::Ordering::Greater => *kept = (*s, Some(g)),
                    std::cmp::Ordering::Equal => kept.1 = None,
                    std::cmp::Ordering::Less => {}
                })
                .or_insert((*s, Some(g)));
        }
    }
    for (g, group) in groups.iter_mut().enumerate() {
        let mut placing = group.support.iter().filter(|s| s.decisive_runs > 0);
        group.resolved = match (placing.next(), placing.next()) {
            (Some(only), None) => {
                only.sites == group.sites()
                    && owner
                        .get(&(group.scale, only.sites))
                        .is_some_and(|kept| kept.1 == Some(g))
            }
            _ => false,
        };
    }
}

/// Groups the peaks of each peptide pair: sorted by time, a distance above `gap_s` between
/// neighbours starts a new group. Peaks are grouped only with peaks on the same time scale:
/// those of one alignment component together, those of a run that is not aligned among
/// themselves, on the run's own time.
pub(super) fn cluster(peaks: &[Peak], lib: &Library, gap_s: f64) -> Vec<Group> {
    let mut parts: BTreeMap<(usize, Scale), Vec<usize>> = BTreeMap::new();
    for (i, p) in peaks.iter().enumerate() {
        let scale = match (p.time, p.component) {
            (Some(_), Some(component)) => (None, Some(component)),
            _ => (Some(p.run), None),
        };
        parts
            .entry((lib.ions[p.ion].pair, scale))
            .or_default()
            .push(i);
    }
    let at = |i: usize| peaks[i].time.unwrap_or(peaks[i].rt);
    let mut groups: Vec<Group> = Vec::new();
    for ((pair, scale), mut ids) in parts {
        ids.sort_by(|&a, &b| at(a).total_cmp(&at(b)).then(a.cmp(&b)));
        let mut start = 0;
        for k in 1..=ids.len() {
            if k == ids.len() || at(ids[k]) - at(ids[k - 1]) > gap_s {
                groups.push(group_of(pair, scale, &ids[start..k], peaks, lib));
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
