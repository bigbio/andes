//! Building a `PreparedSearch`: over a memory-mapped or in-memory index, with the open-search
//! shortlist path when it is on.

use std::sync::atomic::{AtomicU64, AtomicUsize};
use std::sync::{Mutex, RwLock};

use model::amino_acid::set::AminoAcidSet;
use model::enzyme::Enzyme;
use scoring_crate::psm::RankScorer;

use super::dedup::*;
use super::{MmapAccumulator, PreparedSearch};
use crate::candidates::records::MmapCandidateIndex;
use crate::index::SearchIndex;
use crate::params::SearchParams;

impl<'a> PreparedSearch<'a> {
    pub fn prepare_mmap(
        idx: &'a SearchIndex,
        params: &'a SearchParams,
        scorer: &'a RankScorer,
        fragment_tolerance_da: f64,
        decoy_prefix: &str,
        index_path: &std::path::Path,
    ) -> std::io::Result<Self> {
        let (mmap_index, was_built) =
            MmapCandidateIndex::open_or_build(index_path, idx, params, decoy_prefix)?;
        if mmap_index.is_empty() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!(
                    "the digest built no candidate peptides (enzyme {}, extra enzymes {}, \
                     length {}..{}, max missed cleavages {}, termini {}); check --enzyme, \
                     --min-length, --max-length, --max-missed-cleavages and the database",
                    params.enzyme.name(),
                    params.extra_enzymes.len(),
                    params.min_length,
                    params.max_length,
                    params.max_missed_cleavages,
                    params.num_tolerable_termini,
                ),
            ));
        }
        if was_built {
            log::info!(
                target: "candidate-index",
                "built and cached {} records → {}",
                mmap_index.len(),
                index_path.display()
            );
        } else {
            log::info!(
                target: "candidate-index",
                "reusing cached index ({} records) from {}",
                mmap_index.len(),
                index_path.display()
            );
        }
        Ok(Self::over_index(idx, params, scorer, fragment_tolerance_da, mmap_index))
    }

    pub fn prepare_in_memory(
        idx: &'a SearchIndex,
        params: &'a SearchParams,
        scorer: &'a RankScorer,
        fragment_tolerance_da: f64,
        decoy_prefix: &str,
    ) -> std::io::Result<Self> {
        let mmap_index = MmapCandidateIndex::build_in_memory(idx, params, decoy_prefix)?;
        Ok(Self::over_index(idx, params, scorer, fragment_tolerance_da, mmap_index))
    }

    fn over_index(
        idx: &'a SearchIndex,
        params: &'a SearchParams,
        scorer: &'a RankScorer,
        fragment_tolerance_da: f64,
        mmap_index: MmapCandidateIndex,
    ) -> Self {
        let mut aa_set_for_scoring: AminoAcidSet = params.aa_set.clone();
        if params.enzyme != Enzyme::NoCleavage && params.enzyme != Enzyme::NonSpecific {
            aa_set_for_scoring.register_enzyme(params.enzyme, 0.95, 0.95);
        }
        let target_bare_seqs = build_target_bare_seqs(&mmap_index, idx);
        PreparedSearch {
            idx,
            params,
            scorer,
            fragment_tolerance_da,
            candidates: Vec::new(),
            mmap_index,
            mmap_accum: Mutex::new(MmapAccumulator::default()),
            chunk_prep_nanos: AtomicU64::new(0),
            index_budget: super::INDEX_BUDGET.get().copied(),
            memory_release: super::MEMORY_RELEASE.get().copied(),
            index_splits: AtomicUsize::new(0),
            index_split_pieces: AtomicUsize::new(0),
            open_rescore_attempts: AtomicUsize::new(0),
            open_rescore_wins: AtomicUsize::new(0),
            aa_set_for_scoring,
            ms1_link: None,
            dia_ms1: Vec::new(),
            dia_ms1_bins: Vec::new(),
            dia_ms1_by_voltage: Vec::new(),
            dia_scan_mobility: input::DiaScanMobility::default(),
            dia_mobility_margin: std::sync::RwLock::new(None),
            target_bare_seqs,
            candidate_filter: None,
            per_scan: None,
            form_rt_model: None,
            dia_rt_prior: RwLock::new(None),
            form_rt_cache: crate::dia::FormRtCache::default(),
            frag_pred_cache: crate::fragments::predictions::FragPredCache::default(),
        }
    }
}
