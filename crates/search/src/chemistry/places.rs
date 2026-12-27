//! Where the peptides of the chemistry stage lie in the target database: a pass-2 candidate
//! comes from an entry that holds one peptide, and these are the proteins and positions that
//! peptide has in the search.

use aho_corasick::AhoCorasick;
use model::isomers::fold_isoleucine_bytes;
use model::modification::ModLocation;
use model::protein::{Protein, ProteinDb};
use model::Enzyme;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use crate::candidates::{compute_cleavage_positions, has_met_cleaved_walk, Candidate};
use crate::params::SearchParams;

/// A peptide's place in the target database: the index of the protein among the targets and
/// the 0-based start of the peptide in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ProteinPlace {
    pub protein: usize,
    pub start: usize,
}

struct Hit {
    pattern: usize,
    place: ProteinPlace,
    digested: bool,
    protein_n_term: bool,
}

/// The places of each candidate in `db`, by protein and start. `anchors` are the peptides the
/// stage searched, targets first and their decoys behind them in the same order.
///
/// A target is looked up by its own residues, a decoy by the residues its target has at the
/// same position, so both name the proteins of the target. I and L are the same residue here.
/// Places the digest of `params` gives are preferred to other occurrences; a candidate with a
/// protein N-terminal modification keeps only places at a protein N-terminus, and in a variant
/// or chain entry only places that cover what sets the entry apart count. A candidate without a
/// place in `db` (an entrapment peptide) gets none.
pub(crate) fn protein_places(
    candidates: &[Candidate],
    anchors: &[Vec<u8>],
    db: &ProteinDb,
    params: &SearchParams,
) -> Vec<Vec<ProteinPlace>> {
    let texts: Vec<Option<Vec<u8>>> = candidates
        .iter()
        .map(|c| looked_up_residues(c, anchors))
        .collect();
    let mut patterns: Vec<&[u8]> = texts.iter().flatten().map(Vec::as_slice).collect();
    patterns.sort_unstable();
    patterns.dedup();
    if patterns.is_empty() {
        return vec![Vec::new(); candidates.len()];
    }
    let matcher = match AhoCorasick::new(&patterns) {
        Ok(matcher) => matcher,
        Err(e) => {
            log::warn!(
                target: "chemistry",
                "the proteins of the chemistry-stage peptides could not be looked up ({e}); each \
                 row names only the proteins its peptide was first found in"
            );
            return vec![Vec::new(); candidates.len()];
        }
    };
    let hits: Vec<Vec<Hit>> = db
        .proteins
        .par_iter()
        .enumerate()
        .map(|(i, p)| hits_in(i, p, &matcher, params))
        .collect();
    let mut by_pattern: FxHashMap<&[u8], Vec<Hit>> = FxHashMap::default();
    for hit in hits.into_iter().flatten() {
        by_pattern
            .entry(patterns[hit.pattern])
            .or_default()
            .push(hit);
    }
    candidates
        .iter()
        .zip(&texts)
        .map(|(c, text)| {
            let hits = text
                .as_deref()
                .and_then(|t| by_pattern.get(t))
                .map_or(&[][..], Vec::as_slice);
            places_of(hits, has_protein_n_term_mod(c))
        })
        .collect()
}

/// The I/L-folded residues a candidate is looked up by, see [`protein_places`].
fn looked_up_residues(c: &Candidate, anchors: &[Vec<u8>]) -> Option<Vec<u8>> {
    if !c.is_decoy {
        let own: Vec<u8> = c.peptide.residues.iter().map(|aa| aa.residue).collect();
        return Some(fold_isoleucine_bytes(&own));
    }
    let anchor = anchors.get(c.protein_index.checked_sub(anchors.len())?)?;
    let start = c.start_offset_in_protein;
    let span = anchor.get(start..start + c.peptide.residues.len())?;
    Some(fold_isoleucine_bytes(span))
}

fn has_protein_n_term_mod(c: &Candidate) -> bool {
    c.peptide
        .residues
        .iter()
        .filter_map(|aa| aa.mod_.as_ref())
        .flat_map(|m| m.components())
        .any(|m| m.location == ModLocation::ProtNTerm)
}

fn places_of(hits: &[Hit], protein_n_term: bool) -> Vec<ProteinPlace> {
    let kept = |digested: bool| -> Vec<ProteinPlace> {
        hits.iter()
            .filter(|h| (h.digested || !digested) && (h.protein_n_term || !protein_n_term))
            .map(|h| h.place)
            .collect()
    };
    let digested = kept(true);
    if digested.is_empty() {
        kept(false)
    } else {
        digested
    }
}

fn hits_in(index: usize, p: &Protein, matcher: &AhoCorasick, params: &SearchParams) -> Vec<Hit> {
    let folded = fold_isoleucine_bytes(&p.sequence);
    let mut found = matcher.find_overlapping_iter(&folded).peekable();
    if found.peek().is_none() {
        return Vec::new();
    }
    let cuts = compute_cleavage_positions(&p.sequence, params.enzyme, &params.extra_enzymes);
    let met = has_met_cleaved_walk(p);
    let mut hits: Vec<Hit> = found
        .filter(|m| is_own_span(p, m.start() as u32, m.end() as u32))
        .map(|m| {
            let protein_n_term = m.start() == 0 || (met && m.start() == 1);
            Hit {
                pattern: m.pattern().as_usize(),
                place: ProteinPlace {
                    protein: index,
                    start: m.start(),
                },
                digested: is_digested(m.range(), protein_n_term, &cuts, params),
                protein_n_term,
            }
        })
        .collect();
    hits.sort_unstable_by_key(|h| (h.place.start, h.pattern));
    hits
}

/// Whether a span belongs to the entry `p`: in a variant or chain entry it covers what sets
/// the entry apart from its canonical one.
fn is_own_span(p: &Protein, start: u32, end: u32) -> bool {
    let variant = p.variant_parts();
    let len = p.sequence.len() as u32;
    (variant.is_empty() || variant.iter().any(|v| v.covered_by(start, end)))
        && p.chain_ends().is_none_or(|c| c.covered_by(start, end, len))
}

/// Whether the digest of `params` gives the span `at`: enough of its ends are cleavage sites
/// (`cuts`) or protein ends.
fn is_digested(
    at: std::ops::Range<usize>,
    protein_n_term: bool,
    cuts: &[u32],
    params: &SearchParams,
) -> bool {
    if params.enzyme == Enzyme::NonSpecific || params.extra_enzymes.contains(&Enzyme::NonSpecific) {
        return true;
    }
    let n = protein_n_term || cuts.binary_search(&(at.start as u32)).is_ok();
    let c = cuts.binary_search(&(at.end as u32)).is_ok();
    u8::from(n) + u8::from(c) >= params.num_tolerable_termini
}
