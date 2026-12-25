//! Unit tests of the chunk search: how many PSMs a charge search keeps for the merge.

use super::*;
use crate::index::SearchIndex;
use model::{AminoAcidSetBuilder, Protein, ProteinDb};
use scoring_crate::psm::ions::predict_by_ions;

const BASE: &[u8] = b"DAFLGSVYEW";

/// `BASE` with two residues swapped, for every pair: 45 peptides of one mass.
fn isobaric_peptides() -> Vec<Vec<u8>> {
    let mut all = Vec::new();
    for i in 0..BASE.len() {
        for j in i + 1..BASE.len() {
            let mut p = BASE.to_vec();
            p.swap(i, j);
            p.push(b'R');
            all.push(p);
        }
    }
    all
}

/// The number of PSMs one search under the strong score keeps of a doubly charged spectrum with
/// 45 candidates.
fn kept(top_n: u32, keep_pools: bool) -> usize {
    let mut sequence = b"GK".to_vec();
    for p in isobaric_peptides() {
        sequence.extend(p);
    }
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: String::new(),
            sequence,
            annotation: None,
        }],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let mut params =
        SearchParams::default_tryptic(AminoAcidSetBuilder::new_standard().build().unwrap());
    params.score_mode = ScoreMode::Strong;
    params.top_n_psms_per_spectrum = top_n;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    let residues = [BASE, b"R"].concat();
    let truth = Peptide::new(
        residues
            .iter()
            .map(|&r| model::AminoAcid::standard(r).unwrap())
            .collect(),
        b'R',
        b'D',
    );
    let mut peaks: Vec<(f64, f32)> = predict_by_ions(&truth, 1..=1)
        .into_iter()
        .enumerate()
        .map(|(i, ion)| (ion.mz, 100.0 + i as f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let spectrum = Spectrum {
        title: "isobaric".into(),
        precursor_mz: (truth.mass() + 2.0 * PROTON) / 2.0,
        precursor_intensity: None,
        precursor_charge: Some(2),
        rt_seconds: None,
        scan: None,
        peaks,
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
    };
    let mode = ChunkMode {
        complete_later: false,
        top_only: false,
        keep_pools,
    };
    let found = prepared.run_chunk_inner(&[spectrum], 0, &params, mode);
    found[0].0.len()
}

#[test]
fn a_charge_search_keeps_one_psm_more_than_top_n_under_the_strong_score() {
    for top_n in [1, 24, 25, 30] {
        assert_eq!(
            kept(top_n, false),
            top_n as usize,
            "whole search, --top-n {top_n}"
        );
        assert_eq!(
            kept(top_n, true),
            top_n as usize + 1,
            "charge search, --top-n {top_n}"
        );
    }
}
