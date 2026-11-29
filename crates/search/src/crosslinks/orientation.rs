//! The site margins of a chosen cross-link candidate against the other candidates of the same
//! two peptides. A heterobifunctional linker has two end assignments, which are scored apart,
//! so the margin that `score_peptide` takes over the sites of one end does not see the sites
//! the other assignment links: K of the first peptide to D of the second against D of the first
//! to K of the second has one mass, and with no fragment to tell them apart both score alike.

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

#[cfg(test)]
#[path = "tests/orientation.rs"]
mod tests;
