//! The decoy status of each link site of a merged crosslink candidate.
//!
//! Candidates that are one peptidoform merge into one `XlPeptide` whatever their proteins, and
//! the search relabels a decoy candidate whose sequence equals a target's as a target. A link
//! site that only the decoy-protein occurrences carry (a protein N-terminus, or a C-terminal
//! lysine, that only a decoy protein has) is still a hypothesis no target protein holds, so it
//! keeps the decoy label: the status is taken per site, from the occurrences that carry it.

use std::collections::HashMap;

use xl::sites::LinkSite;

use super::{candidate_key, XlPeptide};

/// Adds `from` to `into`, keeping each site once.
pub(super) fn add_sites(into: &mut Vec<LinkSite>, from: &[LinkSite]) {
    for s in from {
        if !into.contains(s) {
            into.push(*s);
        }
    }
}

/// Sets `is_decoy` and `target_sites` of each peptide from `targets[i]`, the link sites (of
/// either end) that the occurrences of `peptides[i]` in target proteins carry.
///
/// A site is a target hypothesis when a target occurrence carries it. When the linker keeps I
/// and L apart (`fold_il` false), peptides that differ only there are separate candidates of the
/// same fragment masses, so a site also counts as target when a target occurrence of such a
/// twin carries it. `is_decoy` is set when no site of the peptide is a target hypothesis, and
/// `target_sites` lists the target sites only when some sites are and others are not.
pub(super) fn settle(peptides: &mut [XlPeptide], mut targets: Vec<Vec<LinkSite>>, fold_il: bool) {
    if !fold_il {
        add_twin_targets(peptides, &mut targets);
    }
    for (p, t) in peptides.iter_mut().zip(targets) {
        let all: Vec<LinkSite> = p
            .sites
            .iter()
            .chain(p.sites_end2.iter().flatten())
            .copied()
            .collect();
        let mut target: Vec<LinkSite> = Vec::new();
        add_sites(&mut target, &all);
        target.retain(|s| t.contains(s));
        p.is_decoy = target.is_empty();
        p.target_sites =
            (!target.is_empty() && all.iter().any(|s| !t.contains(s))).then(|| target.into());
    }
}

/// Adds to the target sites of each peptide with a site that no target occurrence carries the
/// target sites of its I/L twins (the peptides of the same key with I folded to L).
fn add_twin_targets(peptides: &[XlPeptide], targets: &mut [Vec<LinkSite>]) {
    let all_target = |i: usize| {
        let p = &peptides[i];
        p.sites
            .iter()
            .chain(p.sites_end2.iter().flatten())
            .all(|s| targets[i].contains(s))
    };
    let mut open: HashMap<String, Vec<usize>> = HashMap::new();
    for i in (0..peptides.len()).filter(|&i| !all_target(i)) {
        open.entry(candidate_key(&peptides[i].peptide, true))
            .or_default()
            .push(i);
    }
    if open.is_empty() {
        return;
    }
    let mut union: HashMap<&str, Vec<LinkSite>> = HashMap::new();
    for (i, p) in peptides.iter().enumerate() {
        if targets[i].is_empty() {
            continue;
        }
        if let Some((key, _)) = open.get_key_value(&candidate_key(&p.peptide, true)) {
            add_sites(union.entry(key.as_str()).or_default(), &targets[i]);
        }
    }
    for (key, members) in &open {
        if let Some(sites) = union.get(key.as_str()) {
            for &i in members {
                add_sites(&mut targets[i], sites);
            }
        }
    }
}
