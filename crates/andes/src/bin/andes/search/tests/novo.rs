use super::*;
use model::amino_acid::AminoAcid;
use model::peptide::Peptide;

fn candidate(sequence: &str, is_decoy: bool) -> Candidate {
    let residues = sequence
        .bytes()
        .map(|r| AminoAcid::standard(r).expect("a standard residue"))
        .collect();
    Candidate {
        peptide: Peptide::new(residues, b'K', b'D'),
        protein_index: 0,
        start_offset_in_protein: 0,
        is_decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    }
}

#[test]
fn a_candidate_is_read_in_the_form_the_peptide_writes_itself() {
    let candidate = candidate("PEPTIDEK", false);
    let written = candidate.peptide.to_string();
    assert_eq!(written, "K.PEPTIDEK.D", "the form peptide_of has to read");
    let read = peptide_of(&candidate).expect("the decoder reads the candidate");
    assert_eq!(read.sequence, "PEPTIDEK");
}

#[test]
fn a_decoy_candidate_is_read_by_the_same_call() {
    let target = peptide_of(&candidate("PEPTIDEK", false)).expect("target");
    let decoy = peptide_of(&candidate("PEPTIDEK", true)).expect("decoy");
    assert_eq!(target.sequence, decoy.sequence);
}

fn spectrum(precursor_mz: f64) -> Spectrum {
    Spectrum {
        title: "r.1.1".to_string(),
        precursor_mz,
        precursor_intensity: None,
        precursor_charge: Some(2),
        rt_seconds: None,
        scan: Some(1),
        peaks: vec![],
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    }
}

fn match_at(charge: u8, isotope_offset: i8, override_mz: Option<f64>) -> search::psm::PsmMatch {
    search::psm::PsmMatch {
        spectrum_idx: 0,
        candidate_idxs: vec![0].into(),
        charge_used: charge,
        mass_error_ppm: 0.0,
        score: 1.0,
        rank_score: 1.0,
        edge_score: 0,
        activation_method: None,
        features: search::psm::PsmFeatures::default(),
        isotope_offset,
        precursor_mz_override: override_mz,
        site_evidence: None,
        tie_key: 0,
        co_isolated: false,
    }
}

/// The neutral mass of a PSM matched at no isotope offset, with no replaced precursor, is the
/// plain charge-deconvoluted precursor: the case every other case is a correction of.
#[test]
fn the_plain_precursor_is_the_deconvoluted_mass() {
    let psm = match_at(2, 0, None);
    let mass = precursor_mass(&psm, &spectrum(500.0));
    assert!(
        (mass - (500.0 - PROTON) * 2.0).abs() < 1e-9,
        "got {mass}, expected the deconvoluted mass"
    );
}

/// A PSM matched one isotope spacing up was selected against a precursor whose monoisotope was
/// misassigned by one, so the mass the decoder is conditioned on comes down by one spacing. Before
/// this correction the decoder was told a mass about a dalton away from the peptidoform it was
/// shown.
#[test]
fn an_isotope_offset_comes_off_the_conditioned_mass() {
    let plain = precursor_mass(&match_at(2, 0, None), &spectrum(500.0));
    let shifted = precursor_mass(&match_at(2, 1, None), &spectrum(500.0));
    assert!(
        (plain - shifted - ISOTOPE).abs() < 1e-9,
        "one spacing apart: {plain} and {shifted}"
    );
    let twice = precursor_mass(&match_at(2, 2, None), &spectrum(500.0));
    assert!((plain - twice - 2.0 * ISOTOPE).abs() < 1e-9, "two spacings");
    let down = precursor_mass(&match_at(2, -1, None), &spectrum(500.0));
    assert!(
        down > plain,
        "a negative offset raises the mass: {down} against {plain}"
    );
}

/// A search that replaced the precursor records it on the PSM, and every output writer resolves
/// the replacement; the decoder now reads the same one, not the m/z the file reported.
#[test]
fn a_replaced_precursor_is_the_one_the_decoder_reads() {
    let psm = match_at(2, 0, Some(600.0));
    let mass = precursor_mass(&psm, &spectrum(500.0));
    assert!(
        (mass - (600.0 - PROTON) * 2.0).abs() < 1e-9,
        "got {mass}, expected the replaced precursor's mass"
    );
}

/// The mass is the one the PIN's own columns are computed from: `ExpMass` less the isotope
/// spacings of the match. A decoder conditioned on a different quantity from the one the run
/// scored the PSM against would score it against a precursor no other column agrees with.
#[test]
fn the_mass_is_the_pins_own_experimental_mass_less_the_offset() {
    for (charge, offset, replaced) in [
        (2u8, 0i8, None),
        (3, 1, None),
        (2, -1, Some(450.25)),
        (4, 2, Some(301.5)),
    ] {
        let spec = spectrum(500.0);
        let psm = match_at(charge, offset, replaced);
        let mz = replaced.unwrap_or(spec.precursor_mz);
        let charge_f = f64::from(charge);
        let pin_exp_mass = mz * charge_f - charge_f * PROTON;
        let expected = pin_exp_mass - f64::from(offset) * ISOTOPE;
        let got = precursor_mass(&psm, &spec);
        assert!(
            (got - expected).abs() < 1e-9,
            "charge {charge}, offset {offset}: got {got}, the PIN's is {expected}"
        );
    }
}
