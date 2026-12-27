//! The open search places a mass offset on a residue, and refines it from the fragment ions, with
//! the fragment tolerance of the run.
mod common;
use common::ion_trap_scorer;

use model::tolerance::Tolerance;
use model::{AminoAcid, AminoAcidSetBuilder, Peptide, Protein, ProteinDb, Spectrum, H2O, PROTON};
use search::params::OpenSearch;
use search::{PreparedSearch, SearchIndex, SearchParams};

/// The planted offset, in Da (phosphorylation).
const OFFSET_DA: f64 = 79.96633;
/// The precursor's mass error, in Da: 17 ppm of the 1162.6 Da peptide.
const PRECURSOR_ERROR_DA: f64 = 0.02;
/// The residue that carries the offset, from 0.
const SITE: usize = 5;

/// The b/y ladder of `sequence` with the offset on `SITE`, and two intense peaks 0.3 Da above the
/// two ions that the offset on the next residue would give.
fn planted_spectrum(sequence: &[u8]) -> Spectrum {
    let residues: Vec<AminoAcid> = sequence
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    let base: Vec<f64> = residues.iter().map(|a| a.mass).collect();
    let n = base.len();
    let mass = |span: std::ops::Range<usize>, site: usize| -> f64 {
        let offset = if span.contains(&site) { OFFSET_DA } else { 0.0 };
        base[span].iter().sum::<f64>() + offset
    };
    let b = |k: usize, site: usize| mass(0..k, site) + PROTON;
    let y = |k: usize, site: usize| mass(k..n, site) + H2O + PROTON;
    let mut peaks: Vec<(f64, f32)> = (1..n)
        .flat_map(|k| [(b(k, SITE), 1000.0), (y(k, SITE), 1000.0)])
        .collect();
    peaks.push((b(SITE + 1, SITE + 1) + 0.3, 3000.0));
    peaks.push((y(SITE + 1, SITE + 1) + 0.3, 3000.0));
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let neutral = Peptide::new(residues, b'_', b'-').mass() + OFFSET_DA + PRECURSOR_ERROR_DA;
    Spectrum {
        title: "planted".into(),
        precursor_mz: neutral / 2.0 + PROTON,
        precursor_charge: Some(2),
        scan: Some(1),
        peaks,
        ..Default::default()
    }
}

/// The best PSM's (site from 1, offset) for the planted spectrum of a target and of its decoy.
fn placed(tolerance: Tolerance) -> Vec<(u16, f64)> {
    let protein = Protein {
        accession: "P1".into(),
        description: String::new(),
        sequence: b"LVNELTEFAK".to_vec(),
        annotation: None,
    };
    let idx = SearchIndex::from_target_db(
        &ProteinDb {
            proteins: vec![protein],
        },
        "XXX",
    );
    assert_eq!(idx.db.proteins.len(), 2, "a target and its decoy");
    let mut params =
        SearchParams::default_tryptic(AminoAcidSetBuilder::new_standard().build().unwrap());
    let open = OpenSearch {
        delta_min: -100.0,
        delta_max: 300.0,
        top_k: 5,
    };
    params.precursor_tolerance = open.precursor_tolerance();
    params.open_search = Some(open);
    params.fragment_index_top_k = 5;
    params.charge_range = 2..=2;
    params.isotope_error_range = 0..=0;
    let mut scorer = ion_trap_scorer();
    scorer.set_fragment_tol_override(Some(tolerance));
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.5, "XXX")
        .expect("build the in-memory candidate index");
    let spectra: Vec<Spectrum> = idx
        .db
        .proteins
        .iter()
        .map(|p| planted_spectrum(&p.sequence))
        .collect();
    let shortlists = prepared.open_shortlists(&spectra, &params);
    prepared
        .run_chunk_open(&spectra, 0, &shortlists, &params)
        .into_iter()
        .map(|queue| {
            let psms = queue.into_rank_sorted_vec();
            let f = &psms.first().expect("the planted peptide is found").features;
            (f.open_site, f64::from(f.open_delta))
        })
        .collect()
}

#[test]
fn a_high_resolution_open_search_places_and_refines_the_offset_at_the_run_tolerance() {
    for tolerance in [Tolerance::Ppm(20.0), Tolerance::Da(0.02)] {
        for (row, (site, delta)) in placed(tolerance).into_iter().enumerate() {
            assert_eq!(usize::from(site), SITE + 1, "{tolerance:?}, protein {row}");
            assert!(
                (delta - OFFSET_DA).abs() < 0.002,
                "{tolerance:?}, protein {row}: offset {delta} keeps the precursor's error"
            );
        }
    }
}

#[test]
fn a_low_resolution_open_search_keeps_the_offset_of_the_precursor() {
    for (row, (_, delta)) in placed(Tolerance::Da(0.5)).into_iter().enumerate() {
        assert!(
            (delta - OFFSET_DA - PRECURSOR_ERROR_DA).abs() < 1e-4,
            "protein {row}: {delta}"
        );
    }
}
