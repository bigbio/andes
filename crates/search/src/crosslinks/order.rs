//! The order in which a spectrum's candidate peptides and pairs compete, with ties settled by
//! evidence and then by a hash that carries no information on target or decoy origin.

use model::hash::{fnv1a64, fnv1a64_extend};

use super::{MassPair, PairKind, PeptideHit, XlCandidates};

/// A candidate peptide pair of a spectrum, before one is chosen.
pub(super) struct PairCand {
    pub(super) a: PeptideHit,
    pub(super) b: PeptideHit,
    pub(super) score: f32,
    pub(super) pair: MassPair,
}

/// A stable order among peptides of equal score that carries no information on whether they are
/// targets or decoys: an FNV-1a hash of the residues, each modification with its position, and
/// the link site.
/// Decoys sit after the targets in the database, so ordering ties by peptide index would hand
/// every tie to a target and undercount the false targets the decoys stand for.
pub(super) fn hit_order_key(table: &XlCandidates, h: &PeptideHit) -> u64 {
    let k = peptide_order_key(table, h.pep);
    let k = fnv1a64_extend(k, (h.site.pos as u64).to_le_bytes());
    fnv1a64_extend(k, [u8::from(h.site.n_term), u8::from(h.site.c_term)])
}

/// The part of `hit_order_key` that depends on the peptide alone: its residues and each
/// modification with its position.
fn peptide_order_key(table: &XlCandidates, pep: u32) -> u64 {
    let p = &table.peptides[pep as usize].peptide;
    let mut k = fnv1a64(p.residues.iter().map(|aa| aa.residue));
    for (i, aa) in p.residues.iter().enumerate() {
        if let Some(m) = aa.mod_ {
            k = fnv1a64_extend(k, (i as u64).to_le_bytes());
            k = fnv1a64_extend(k, m.mass_delta.to_bits().to_le_bytes());
        }
    }
    k
}

/// An order among peptide pairs of equal score that carries no information on whether they are
/// targets or decoys and does not depend on which peptide is named first.
pub(super) fn row_pair_order_key(table: &XlCandidates, a: u32, b: u32) -> u64 {
    let (ka, kb) = (peptide_order_key(table, a), peptide_order_key(table, b));
    fnv1a64_extend(ka.min(kb), ka.max(kb).to_le_bytes())
}

/// The order in which a spectrum's candidate pairs compete, the better pair last: the pair score,
/// then a pair whose two peptides both have doublets, then the stronger peptide's score, then the
/// pair closer to the monoisotopic precursor, then `hit_order_key` of the two peptides, so that
/// a tie is never settled by database order.
pub(super) fn pair_order(table: &XlCandidates, x: &PairCand, y: &PairCand) -> std::cmp::Ordering {
    let full = |c: &PairCand| c.pair.kind == PairKind::Full;
    let stronger = |c: &PairCand| c.a.score.max(c.b.score);
    let pair_key = |c: &PairCand| {
        let (ka, kb) = (hit_order_key(table, &c.a), hit_order_key(table, &c.b));
        fnv1a64_extend(ka.min(kb), ka.max(kb).to_le_bytes())
    };
    x.score
        .total_cmp(&y.score)
        .then(full(x).cmp(&full(y)))
        .then(stronger(x).total_cmp(&stronger(y)))
        .then(y.pair.iso.unsigned_abs().cmp(&x.pair.iso.unsigned_abs()))
        .then_with(|| pair_key(y).cmp(&pair_key(x)))
}
