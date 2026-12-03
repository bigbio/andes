//! The site margins of a chosen cross-link candidate against the other candidates of the same
//! two peptides. A heterobifunctional linker has two end assignments, which are scored apart,
//! so the margin that `score_peptide` takes over the sites of one end does not see the sites
//! the other assignment links: K of the first peptide to D of the second against D of the first
//! to K of the second has one mass, and with no fragment to tell them apart both score alike.

use model::peptide::Peptide;
use xl::crosslinker::Crosslinker;
use xl::sites::LinkSite;

use super::PeptideHit;

/// `alpha` and `beta` with each site margin capped by the lead of that peptide's score over its
/// score in another candidate of the same two peptides (`others`, each as its two hits) that
/// links it at another position. The same two sites in swapped order are the same residue pair
/// and no alternative; for one peptide linked to itself, only another pair of positions is.
pub(super) fn capped_by_alternatives<'a>(
    mut alpha: PeptideHit,
    mut beta: PeptideHit,
    others: impl IntoIterator<Item = (&'a PeptideHit, &'a PeptideHit)>,
) -> (PeptideHit, PeptideHit) {
    for (a, b) in others {
        let same_peptides =
            (a.pep == alpha.pep && b.pep == beta.pep) || (a.pep == beta.pep && b.pep == alpha.pep);
        if !same_peptides {
            continue;
        }
        let mut chosen = [(alpha.pep, alpha.site.pos), (beta.pep, beta.site.pos)];
        let mut other = [(a.pep, a.site.pos), (b.pep, b.site.pos)];
        chosen.sort_unstable();
        other.sort_unstable();
        if chosen == other {
            continue;
        }
        for hit in [&mut alpha, &mut beta] {
            for alt in [a, b] {
                if alt.pep == hit.pep && alt.site.pos != hit.site.pos {
                    let lead = hit.score - alt.score;
                    hit.site_margin = Some(hit.site_margin.map_or(lead, |m| m.min(lead)));
                }
            }
        }
    }
    (alpha, beta)
}

/// The best score at the position of `chosen` minus the best score at any other position,
/// from the best score of each site in `by_site`; `None` when no other position was scored.
/// A terminus and the residue it sits on are one position: their fragments are the same, so
/// they always tie and say nothing about where the link is.
pub(super) fn site_margin(by_site: &[f32], sites: &[LinkSite], chosen: &LinkSite) -> Option<f32> {
    let mut best = f32::NEG_INFINITY;
    let mut other = f32::NEG_INFINITY;
    for (site, &s) in sites.iter().zip(by_site) {
        if site.pos == chosen.pos {
            best = best.max(s);
        } else {
            other = other.max(s);
        }
    }
    (other.is_finite() && best.is_finite()).then_some(best - other)
}

/// The score a serine, threonine or tyrosine site of an amine-selective end loses against a lysine,
/// so that a lysine that ties one on the spectrum leads it by `penalty`.
pub(super) fn site_penalty(
    penalty: f32,
    p: &Peptide,
    site: &LinkSite,
    linker: &Crosslinker,
    end: usize,
) -> f32 {
    let e = &linker.ends[end];
    let selective_amine = e.reacts_with(b'K') && !e.reacts_with(b'G');
    if penalty == 0.0 || site.n_term || site.c_term || !selective_amine {
        return 0.0;
    }
    match p.residues.get(site.pos).map(|aa| aa.residue) {
        Some(b'S' | b'T' | b'Y') => penalty,
        _ => 0.0,
    }
}

#[cfg(test)]
#[path = "tests/orientation.rs"]
mod tests;
