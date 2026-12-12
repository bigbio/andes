//! Shrinks a searched crosslink candidate table to the peptides its results name, so that the
//! stages after the search (FDR, rescoring, writers, quantification) do not keep the whole
//! table and its fragment index alive.

use xl::pair::MassIndex;

use super::{XlCandidates, XlSpectrumResult};

impl XlCandidates {
    /// Drops the search-time structures (the open-mass fragment index and its key map) and
    /// every peptide that no CSM or oracle pair of `results` names, and renumbers the peptide
    /// ids of `results` to the kept table. The kept peptides keep their relative order, so the
    /// new ids compare as the old ones did and every lookup by id reads the same peptide. Only
    /// for a table whose search is finished: `results` must be every result that indexes it.
    pub fn retain_for(&mut self, results: &mut [XlSpectrumResult]) {
        let mut keep: Vec<u32> = results.iter().flat_map(peptide_ids).collect();
        keep.sort_unstable();
        keep.dedup();
        let new_id = |pep: u32| keep.partition_point(|&k| k < pep) as u32;
        for r in results.iter_mut() {
            if let Some(c) = r.csm.as_mut() {
                c.alpha.pep = new_id(c.alpha.pep);
                c.beta.pep = new_id(c.beta.pep);
            }
            if let Some((i, j, _)) = r.oracle.as_mut().and_then(|o| o.best.as_mut()) {
                *i = new_id(*i);
                *j = new_id(*j);
            }
        }
        let mut peptides = Vec::with_capacity(keep.len());
        let mut wanted = keep.iter().peekable();
        for (i, p) in std::mem::take(&mut self.peptides).into_iter().enumerate() {
            if wanted.next_if_eq(&&(i as u32)).is_some() {
                peptides.push(p);
            }
        }
        self.index = MassIndex::new(peptides.iter().map(|p| p.peptide.mass()).collect());
        self.peptides = peptides;
        self.open = None;
    }
}

/// The table ids `r` holds: its CSM's two peptides and the best pair its oracle scored.
fn peptide_ids(r: &XlSpectrumResult) -> impl Iterator<Item = u32> + '_ {
    let csm = r.csm.iter().flat_map(|c| [c.alpha.pep, c.beta.pep]);
    let oracle = r
        .oracle
        .iter()
        .filter_map(|o| o.best)
        .flat_map(|(i, j, _)| [i, j]);
    csm.chain(oracle)
}
