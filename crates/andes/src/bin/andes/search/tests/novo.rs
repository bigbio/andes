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
