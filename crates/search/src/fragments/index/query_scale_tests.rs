//! Equivalence tests for the slice query peak scaling.

use super::*;
use crate::candidates::records::base_peptide_records;
use crate::candidates::{expand_base_record_bounded, FormWalkTables};
use crate::index::SearchIndex;
use model::amino_acid::set::AminoAcidSetBuilder;
use model::protein::{Protein, ProteinDb};
use model::tolerance::Tolerance;
use model::Spectrum;

#[test]
fn scaling_peaks_matches_recentring_the_spectrum() {
    let aa_set = match AminoAcidSetBuilder::new_standard().build() {
        Ok(set) => set,
        Err(e) => panic!("standard amino-acid set: {e}"),
    };
    let mut params = SearchParams::default_tryptic(aa_set);
    params.min_length = 3;
    params.max_length = 20;
    params.max_missed_cleavages = 0;
    params.fragment_index_top_k = 100;
    let open = crate::params::OpenSearch {
        delta_min: -100.0,
        delta_max: 300.0,
        top_k: 100,
    };
    params.precursor_tolerance = open.precursor_tolerance();
    params.open_search = Some(open);
    params.isotope_error_range = 0..=2;
    params.max_variable_mods_per_peptide = 0;

    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: String::new(),
            sequence: b"AAAPEPTIDEKAAAGAAAGAAA".to_vec(),
            annotation: None,
        }],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let records = base_peptide_records(&idx, &params, "XXX");
    assert!(!records.is_empty());
    let tables = FormWalkTables::new(&params);
    let cand = expand_base_record_bounded(
        &idx,
        &params,
        &tables,
        &records[0],
        0.0,
        5000.0,
        &[0],
    );
    assert_eq!(cand.len(), 1, "the open amino-acid set has one form per record");
    let cand = &cand[0];
    let masses: Vec<f64> = cand
        .peptide
        .residues
        .iter()
        .map(|aa| aa.mass + aa.mod_.as_ref().map_or(0.0, |m| m.mass_delta))
        .collect();
    let mut ions: Vec<f32> = Vec::new();
    by_ions_from_masses(&masses, &mut ions);
    assert!(ions.len() >= 3);
    let mut peaks: Vec<(f64, f32)> = ions
        .iter()
        .map(|&mz| (f64::from(mz), 1000.0f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let spec = Spectrum {
        title: "scale-test".into(),
        precursor_mz: cand.peptide.mass() / 2.0 + PROTON,
        precursor_charge: Some(2),
        peaks,
        activation_method: Some(model::activation::ActivationMethod::HCD),
        ..Default::default()
    };
    let lo = 0.0;
    let hi = 5000.0;
    let index = ChunkFragmentIndex::build(
        records,
        &idx,
        &params,
        Tolerance::Ppm(20.0),
        lo,
        hi,
    );
    let scale = 1.0 / (1.0 + 2.3e-6);
    let keep = |_: f64| true;
    let scaled = index.query_where_ranked(
        &spec,
        &[2],
        &params,
        Tolerance::Ppm(20.0),
        100,
        3,
        0,
        &keep,
        None,
        scale,
    );
    let mut recentred = spec.clone();
    for peak in &mut recentred.peaks {
        peak.0 *= scale;
    }
    let expected = index.query_where_ranked(
        &recentred,
        &[2],
        &params,
        Tolerance::Ppm(20.0),
        100,
        3,
        0,
        &keep,
        None,
        1.0,
    );
    assert!(!scaled.is_empty());
    assert_eq!(scaled.len(), expected.len());
    for (a, b) in scaled.iter().zip(&expected) {
        assert_eq!(a.0, b.0);
        assert_eq!(a.1, b.1);
        assert_eq!(a.2.to_bits(), b.2.to_bits());
    }
    let prepared = match super::prepare_open_query(
        &spec,
        2,
        &params,
        Tolerance::Ppm(20.0),
        0,
        scale,
    ) {
        Some(query) => query,
        None => panic!("open query prepared"),
    };
    let ranked = index.query_prepared_ranked(&prepared, Tolerance::Ppm(20.0), 100, 3);
    assert_eq!(ranked.len(), scaled.len());
    for (a, b) in ranked.iter().zip(&scaled) {
        assert_eq!(a.0, b.0);
        assert_eq!(a.1, b.1);
        assert_eq!(a.2.to_bits(), b.2.to_bits());
    }
    let prepared_one = match super::prepare_open_query(
        &recentred,
        2,
        &params,
        Tolerance::Ppm(20.0),
        0,
        1.0,
    ) {
        Some(query) => query,
        None => panic!("centred open query prepared"),
    };
    let ranked_one = index.query_prepared_ranked(&prepared_one, Tolerance::Ppm(20.0), 100, 3);
    assert_eq!(ranked_one.len(), expected.len());
    for (a, b) in ranked_one.iter().zip(&expected) {
        assert_eq!(a.0, b.0);
        assert_eq!(a.1, b.1);
        assert_eq!(a.2.to_bits(), b.2.to_bits());
    }
}
