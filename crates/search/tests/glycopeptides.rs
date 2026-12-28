//! The glycopeptide search on synthetic spectra: the precursor window, exact ties between a
//! target and a decoy, and the proteins of a shared glycopeptide.
mod common;
use common::*;

use glyco::glycan::db::GlycanComp;
use model::protein::{Protein, ProteinDb};
use model::tolerance::PrecursorTolerance;
use model::{AminoAcid, Peptide, Spectrum, Tolerance, H2O, PROTON};
use scoring_crate::psm::ions::predict_by_ions;
use search::candidates::Candidate;
use search::glycopeptides::{glyco_search_run, FullGlycoPsm, GlycoCandidates, GlycoConfig};
use search::psm::tie_key_of;
use search::{FileCalibration, PreparedSearch, SearchIndex, SearchParams};

const FRAGMENT_TOL_PPM: f64 = 20.0;
const PEPTIDE: &[u8] = b"NATSVELFDAQK";
/// N 114.04293, A 71.03711, T 101.04768, S 87.03203, V 99.06841, E 129.04259, L 113.08406,
/// F 147.06841, D 115.02694, A 71.03711, Q 128.05858, K 128.09496: the residue masses of PEPTIDE.
const PEPTIDE_RESIDUES_DA: f64 = 1_303.640_81;

fn glycan() -> GlycanComp {
    GlycanComp::from_counts(2, 3, 0, 0, 0, 0)
}

fn protein(accession: &str, sequence: &[u8]) -> Protein {
    Protein {
        accession: accession.into(),
        description: String::new(),
        sequence: sequence.to_vec(),
        annotation: None,
    }
}

/// A doubly charged spectrum of a peptide of PEPTIDE's composition with the core glycan, its
/// precursor `offset_ppm` too heavy. It holds HexNAc oxonium ions and peaks above every b and y
/// ion, so all peptides of that composition score the same.
fn spectrum(offset_ppm: f64) -> Spectrum {
    let mass = (PEPTIDE_RESIDUES_DA + H2O + glycan().mass) * (1.0 + offset_ppm * 1e-6);
    let mut peaks = vec![(138.0550, 100.0), (204.0867, 100.0)];
    peaks.extend((0..12).map(|i| (1_400.5 + 7.0 * f64::from(i), 100.0)));
    Spectrum {
        title: "glyco".into(),
        precursor_mz: mass / 2.0 + PROTON,
        precursor_intensity: None,
        precursor_charge: Some(2),
        rt_seconds: None,
        scan: Some(1),
        peaks,
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    }
}

/// `spectrum(0.0)` with the b and y ions of PEPTIDE.
fn spectrum_with_ladder() -> Spectrum {
    let residues = PEPTIDE
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    let peptide = Peptide::new(residues, b'-', b'-');
    let mut spec = spectrum(0.0);
    spec.peaks.extend(
        predict_by_ions(&peptide, 1..=1)
            .iter()
            .map(|ion| (ion.mz, 1_000.0)),
    );
    spec.peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    spec
}

fn search(
    proteins: Vec<Protein>,
    spectrum: Spectrum,
    precursor_tol_ppm: f64,
    cfg: GlycoConfig,
) -> (Vec<Candidate>, Vec<FullGlycoPsm>) {
    let idx = SearchIndex::from_prebuilt(ProteinDb { proteins }, "XXX", None);
    let scorer = ion_trap_scorer();
    let mut params = SearchParams::default_tryptic(aa_set());
    params.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(precursor_tol_ppm));
    params.isotope_error_range = 0..=0;
    let prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, FRAGMENT_TOLERANCE_DA, "XXX")
            .expect("build the in-memory candidate index");
    let table = GlycoCandidates::from_index(&prepared, cfg.core);
    let hits = glyco_search_run(
        &[spectrum],
        &prepared,
        &table,
        &[glycan()],
        FRAGMENT_TOL_PPM,
        cfg,
    )
    .into_iter()
    .flat_map(|r| r.hits)
    .collect();
    (table.candidates().to_vec(), hits)
}

fn full_list() -> GlycoConfig {
    GlycoConfig {
        full_glycan_db: true,
        ..GlycoConfig::default()
    }
}

#[test]
fn the_precursor_tolerance_bounds_the_glycopeptide_mass_error() {
    let found = |offset_ppm: f64, tol_ppm: f64| {
        let (_, hits) = search(
            vec![protein("P1", PEPTIDE)],
            spectrum(offset_ppm),
            tol_ppm,
            full_list(),
        );
        !hits.is_empty()
    };
    assert!(found(0.0, 5.0));
    assert!(found(3.0, 5.0));
    assert!(
        !found(10.0, 5.0),
        "10 ppm off is outside a 5 ppm precursor tolerance"
    );
    assert!(
        found(40.0, 100.0),
        "40 ppm off is inside a 100 ppm precursor tolerance"
    );
    assert!(!found(120.0, 100.0));
}

#[test]
fn each_file_is_searched_with_its_own_precursor_calibration() {
    let found = |shift_ppm: f64| {
        let calibration = |end: usize, shift_ppm: f64| FileCalibration {
            end,
            shift_ppm,
            tolerance: PrecursorTolerance::symmetric(Tolerance::Ppm(5.0)),
        };
        let cfg = GlycoConfig {
            calibrations: vec![calibration(1, shift_ppm), calibration(2, -shift_ppm)],
            ..full_list()
        };
        let (_, hits) = search(vec![protein("P1", PEPTIDE)], spectrum(50.0), 100.0, cfg);
        !hits.is_empty()
    };
    assert!(found(50.0), "the calibration removes a 50 ppm offset");
    assert!(!found(0.0), "50 ppm off is outside the calibrated 5 ppm");
}

#[test]
fn an_exact_tie_goes_to_the_decoy_as_often_as_to_the_target() {
    let core = b"SVELFDAQ";
    let permutation = |shift: usize| {
        let mut seq = b"NAT".to_vec();
        seq.extend(core.iter().cycle().skip(shift).take(core.len()));
        seq.push(b'K');
        seq
    };
    let (mut pairs, mut decoys) = (0, 0);
    for target in 0..5 {
        for decoy in (0..5).filter(|&d| d != target) {
            let (candidates, hits) = search(
                vec![
                    protein("P1", &permutation(target)),
                    protein("XXX_P1", &permutation(decoy)),
                ],
                spectrum(0.0),
                20.0,
                full_list(),
            );
            assert_eq!(candidates.len(), 2);
            assert_eq!(hits.len(), 1);
            let winner = &candidates[hits[0].psm.primary_candidate_idx() as usize];
            assert_eq!(
                Some(tie_key_of(winner)),
                candidates.iter().map(tie_key_of).min(),
                "the tie is decided by the key of the main search"
            );
            pairs += 1;
            decoys += usize::from(winner.is_decoy);
        }
    }
    assert_eq!(pairs, 20);
    assert_eq!(decoys, 10, "each pair is searched both ways round");
}

#[test]
fn a_shared_glycopeptide_lists_each_of_its_proteins_once() {
    let repeated = [PEPTIDE, PEPTIDE].concat();
    let inside = [b"MASGLDPR".as_slice(), PEPTIDE].concat();
    let (candidates, hits) = search(
        vec![
            protein("P1", PEPTIDE),
            protein("P2", &inside),
            protein("P3", &repeated),
            protein("P4", b"NATSVEIFDAQK"),
            protein("P5", b"NATVSELFDAQK"),
            protein("XXX_P1", b"NATQADFLEVSK"),
        ],
        spectrum_with_ladder(),
        20.0,
        full_list(),
    );
    assert_eq!(hits.len(), 1);
    let mut proteins: Vec<usize> = hits[0]
        .psm
        .candidate_idxs
        .iter()
        .map(|&i| candidates[i as usize].protein_index)
        .collect();
    proteins.sort_unstable();
    assert_eq!(
        proteins,
        vec![0, 1, 2, 3],
        "the I/L twin is the same glycopeptide; a permutation or a decoy is not"
    );
}
