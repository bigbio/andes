//! Engine-level ordering test for the competition pass: it must see the widened
//! strong-score pool before the search trims to `top_n`.

use super::*;
use model::{
    AminoAcid, AminoAcidSetBuilder, EntryKind, EntryOrigin, PriorTier, Protein, ProteinAnnotation,
    ProteinDb,
};
use scoring_crate::psm::ions::predict_by_ions;
use std::sync::Arc;

fn peptide(residues: &[u8]) -> Peptide {
    let aas: Vec<AminoAcid> = residues
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    Peptide::new(aas, b'K', b'K')
}

fn spectrum(precursor_mz: f64, charge: i32, labelled: &Peptide) -> Spectrum {
    let mut peaks: Vec<(f64, f32)> = predict_by_ions(labelled, 1..=1)
        .into_iter()
        .map(|ion| (ion.mz, 100.0_f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    Spectrum {
        title: "competition".into(),
        precursor_mz,
        precursor_intensity: None,
        precursor_charge: Some(charge),
        rt_seconds: None,
        scan: None,
        peaks,
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
    }
}

#[test]
fn competition_sees_the_pool_before_top_n_truncation() {
    // The two peptides differ by the isobaric I/L, so both are candidates for the same
    // precursor and carry the same fragment masses.
    let reference = peptide(b"DAFLGSFLYEYIR");
    let variant = peptide(b"DAFLGSFLYEYLR");
    assert_eq!(reference.mass().to_bits(), variant.mass().to_bits());

    let origin = EntryOrigin {
        kind: EntryKind::Variant,
        family: Arc::from("P1"),
        feature: Arc::from("I8L"),
        variant_delta_da: 0.0,
        knockoff_of: None,
        source: None,
        tier: PriorTier::Catalogue,
    };
    let db = ProteinDb {
        proteins: vec![
            Protein {
                accession: "P1".into(),
                description: String::new(),
                sequence: b"DAFLGSFLYEYIRK".to_vec(),
                annotation: None,
            },
            Protein {
                accession: "V1".into(),
                description: String::new(),
                sequence: b"DAFLGSFLYEYLRK".to_vec(),
                annotation: Some(Arc::new(
                    ProteinAnnotation::new(Vec::new(), None).with_origin(Some(origin)),
                )),
            },
        ],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.charge_range = 2..=2;
    params.fragment_index_top_k = 10;
    params.score_mode = crate::params::ScoreMode::Strong;
    params.top_n_psms_per_spectrum = 1;
    params.competitive_scoring = true;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();

    let mz = (reference.mass() + 2.0 * PROTON) / 2.0;
    let mut queues = prepared.run_chunk(&[spectrum(mz, 2, &reference)], 0);
    assert_eq!(queues.len(), 1);
    let psms = queues.remove(0).drain_into_vec();
    assert!(!psms.is_empty(), "no PSM retained");

    // With the pre-competition trim, top_n=1 leaves a single explanation and its
    // posterior is 1.0. Competing against the variant/reference twin gives 0.5.
    for psm in &psms {
        assert!(
            psm.features.competition_posterior < 1.0,
            "competition saw only one explanation (posterior {})",
            psm.features.competition_posterior
        );
    }
    assert!(
        psms.iter().any(|p| p.features.competition_class <= 1),
        "expected a reference or variant explanation in the retained pool"
    );
}
