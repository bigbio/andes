use super::*;
use crate::psm::PsmMatch;
use model::amino_acid::AminoAcid;
use model::modification::{ModLocation, Modification};
use model::peptide::Peptide;
use model::ResidueSpec;

fn seq_peptide(bytes: &[u8]) -> Peptide {
    let residues: Vec<AminoAcid> = bytes
        .iter()
        .filter_map(|&b| AminoAcid::standard(b))
        .collect();
    Peptide::new(residues, b'R', b'K')
}

fn cand_with_peptide(peptide: Peptide) -> Candidate {
    Candidate {
        peptide,
        protein_index: 0,
        start_offset_in_protein: 0,
        is_decoy: false,
        is_protein_n_term: false,
        is_protein_c_term: false,
    }
}

fn credit(cand: &Candidate, enz: Enzyme) -> i32 {
    enzyme_cleavage_credit(
        cand,
        enz,
        enz.is_c_term(),
        enz.is_n_term(),
        10,
        -100,
        1,
        -1000,
    )
}

fn flanked(seq: &[u8], pre: u8, post: u8) -> Candidate {
    let residues: Vec<AminoAcid> = seq.iter().filter_map(|&b| AminoAcid::standard(b)).collect();
    cand_with_peptide(Peptide::new(residues, pre, post))
}

#[test]
fn n_term_enzyme_peptide_credit_reads_the_first_residue() {
    assert_eq!(credit(&flanked(b"DAAAG", b'G', b'D'), Enzyme::AspN), 11);
    assert_eq!(credit(&flanked(b"AAAAG", b'D', b'D'), Enzyme::AspN), -990);
    assert_eq!(credit(&flanked(b"DAAAG", b'G', b'A'), Enzyme::AspN), -99);
    assert_eq!(credit(&flanked(b"KAAAG", b'G', b'K'), Enzyme::LysN), 11);
}

#[test]
fn c_term_enzyme_credit_reads_the_last_residue() {
    assert_eq!(credit(&flanked(b"AAAAR", b'K', b'G'), Enzyme::Trypsin), 11);
    assert_eq!(
        credit(&flanked(b"AAAAG", b'G', b'G'), Enzyme::Trypsin),
        -1100
    );
}

fn psm(primary: u32, rank: f32, pin: f32) -> PsmMatch {
    PsmMatch {
        spectrum_idx: 0,
        candidate_idxs: smallvec::smallvec![primary],
        charge_used: 2,
        mass_error_ppm: 0.0,
        score: pin,
        rank_score: rank,
        edge_score: (rank - pin) as i32,
        activation_method: None,
        features: Default::default(),
        isotope_offset: 0,
        precursor_mz_override: None,
        co_isolated: false,
        site_evidence: None,
        tie_key: 0,
    }
}

fn a_target_and_three_decoys_of_which_two_equal_it() -> (Vec<Candidate>, FoldedSet) {
    let cand = |seq: &[u8], is_decoy: bool| Candidate {
        peptide: seq_peptide(seq),
        protein_index: 0,
        start_offset_in_protein: 0,
        is_decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    };
    let cands = vec![
        cand(b"PEPTIDEK", false),
        cand(b"PEPTIDEK", true),
        cand(b"EDITPEPK", true),
        cand(b"PEPTLDEK", true),
    ];
    (cands, folded_set(vec![b"PEPTIDEK".as_slice()]))
}

#[test]
fn a_decoy_equal_to_a_target_with_i_and_l_alike_is_left_out_and_the_others_stay() {
    let (mut cands, targets) = a_target_and_three_decoys_of_which_two_equal_it();
    drop_collision_decoys(&mut cands, &targets);
    let left: Vec<(Vec<u8>, bool)> = cands
        .iter()
        .map(|c| {
            (
                c.peptide.residues.iter().map(|a| a.residue).collect(),
                c.is_decoy,
            )
        })
        .collect();
    assert_eq!(
        left,
        [(b"PEPTIDEK".to_vec(), false), (b"EDITPEPK".to_vec(), true)]
    );
}

#[test]
fn a_decoy_record_equal_to_a_target_is_left_out_as_its_candidates_are() {
    let protein = |accession: &str, sequence: &[u8]| model::Protein {
        accession: accession.into(),
        description: String::new(),
        sequence: sequence.to_vec(),
        annotation: None,
    };
    let db = model::ProteinDb {
        proteins: vec![
            protein("P1", b"MAPEPTIDEKAA"),
            protein("XXX_P1", b"PEPTLDEKEDITPEPK"),
        ],
    };
    let idx = SearchIndex::from_target_db_with_strategy(
        &db,
        "XXX",
        None,
        crate::decoy::DecoyStrategy::None,
        0,
    );
    let params = SearchParams::default_tryptic(
        model::AminoAcidSetBuilder::new_standard()
            .build()
            .expect("the standard residues"),
    );
    let mut records = MmapCandidateIndex::build_in_memory(&idx, &params, "XXX")
        .expect("an index in memory")
        .records();
    let decoys = |records: &[IndexRecord]| -> Vec<(u32, u16)> {
        let mut at: Vec<(u32, u16)> = records
            .iter()
            .filter(|r| r.is_decoy())
            .map(|r| (r.start_offset, r.length))
            .collect();
        at.sort_unstable();
        at
    };
    let targets = records.iter().filter(|r| !r.is_decoy()).count();
    assert_eq!(decoys(&records), [(0, 8), (0, 16), (8, 8)]);

    drop_collision_decoy_records(
        &mut records,
        &idx,
        &folded_set(vec![b"PEPTIDEK".as_slice()]),
    );

    assert_eq!(decoys(&records), [(0, 16), (8, 8)]);
    assert_eq!(records.iter().filter(|r| !r.is_decoy()).count(), targets);
}

#[test]
fn collision_decoy_relabeled_as_target_genuine_decoy_kept() {
    let (mut cands, targets) = a_target_and_three_decoys_of_which_two_equal_it();
    relabel_collision_decoys_with(&mut cands, &targets);
    assert!(!cands[0].is_decoy, "target unchanged");
    assert!(!cands[1].is_decoy, "collision decoy relabeled to target");
    assert!(cands[2].is_decoy, "genuine decoy left as decoy");
    assert!(
        !cands[3].is_decoy,
        "a decoy equal to a target with I and L folded is relabeled to target"
    );
}

#[test]
fn a_folded_set_answers_for_folded_sequences_whatever_the_order_and_repeats_of_its_spans() {
    let spans: Vec<&[u8]> = ["PEPTIDEK", "AAK", "PEPTLDEK", "PEPTIDEK", "IIK", "AAK"]
        .iter()
        .map(|s| s.as_bytes())
        .collect();
    let set = folded_set(spans);
    for present in ["PEPTLDEK", "AAK", "LLK"] {
        assert!(set.contains(present.as_bytes()), "{present}");
    }
    for absent in ["PEPTIDEK", "IIK", "AK", "PEPTLDE"] {
        assert!(!set.contains(absent.as_bytes()), "{absent}");
    }
}

#[test]
fn dedup_uses_rank_score_not_pin_score() {
    let pep = seq_peptide(b"PEPTK");
    let cands = vec![cand_with_peptide(pep.clone())];
    let psms = vec![psm(0, 100.4, 99.6), psm(0, 120.0, 99.6)];
    let out = dedup_pepseq_score(psms, &cands);
    assert_eq!(out.len(), 2, "different rank_score keys must not merge");
}

#[test]
fn dedup_distinguishes_mod_state() {
    let mut ox = seq_peptide(b"PEPMK");
    ox.residues[3].mod_ = Some(model::modification::leak_mod(Modification {
        name: "Ox".into(),
        mass_delta: 15.99491,
        residue: ResidueSpec::Specific(b'M'),
        location: ModLocation::Anywhere,
        fixed: false,
        accession: None,
        neutral_losses: Vec::new(),
        loss_class: 0,
        annotated_site_mass: None,
        blocks_cleavage: false,
        parts: Vec::new(),
        diagnostic_ions: Vec::new(),
    }));
    let cands = vec![
        cand_with_peptide(seq_peptide(b"PEPMK")),
        cand_with_peptide(ox),
    ];
    let psms = vec![psm(0, 50.0, 50.0), psm(1, 50.0, 50.0)];
    let out = dedup_pepseq_score(psms, &cands);
    assert_eq!(out.len(), 2, "mod-aware pepSeq keys must differ");
}

#[test]
fn dedup_keeps_highest_rank_score_survivor() {
    let pep = seq_peptide(b"PEPTK");
    let cands = vec![cand_with_peptide(pep)];
    let psms = vec![psm(0, 59.6, 50.0), psm(0, 60.4, 50.0)];
    let out = dedup_pepseq_score(psms, &cands);
    assert_eq!(out.len(), 1);
    assert!((out[0].rank_score - 60.4).abs() < f32::EPSILON);
}

fn decoy_or_target(seq: &[u8], protein_index: usize, is_decoy: bool) -> Candidate {
    Candidate {
        peptide: seq_peptide(seq),
        protein_index,
        start_offset_in_protein: 0,
        is_decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    }
}

#[test]
fn i_l_twins_are_one_psm_with_the_union_of_their_candidates_and_the_lower_sequence() {
    for is_decoy in [false, true] {
        let cands = vec![
            decoy_or_target(b"PEPTLDELK", 0, is_decoy),
            decoy_or_target(b"PEPTIDELK", 1, is_decoy),
            decoy_or_target(b"PEPTLDEIK", 2, is_decoy),
            decoy_or_target(b"PEPTIDELK", 3, is_decoy),
        ];
        for order in [[0u32, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]] {
            let psms = order.iter().map(|&i| psm(i, 40.0, 40.0)).collect();
            let out = dedup_pepseq_score(psms, &cands);
            assert_eq!(out.len(), 1, "twins merge (decoy {is_decoy})");
            let primary = out[0].primary_candidate_idx() as usize;
            assert_eq!(
                cands[primary].peptide.residues[4].residue, b'I',
                "the lowest database sequence reports, whatever the input order"
            );
            assert_eq!(cands[primary].peptide.residues[7].residue, b'L');
            let mut idxs: Vec<u32> = out[0].candidate_idxs.to_vec();
            idxs.sort_unstable();
            assert_eq!(idxs, vec![0, 1, 2, 3], "every twin's protein is kept");
        }
    }
}

#[test]
fn a_higher_scoring_twin_reports_and_a_target_never_merges_with_a_decoy() {
    let cands = vec![
        decoy_or_target(b"PEPTIDEK", 0, false),
        decoy_or_target(b"PEPTLDEK", 1, false),
        decoy_or_target(b"PEPTLDEK", 2, true),
    ];
    let out = dedup_pepseq_score(vec![psm(0, 40.0, 40.0), psm(1, 40.2, 40.0)], &cands);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].primary_candidate_idx(), 1);
    assert_eq!(out[0].candidate_idxs.len(), 2);
    let out = dedup_pepseq_score(vec![psm(0, 40.0, 40.0), psm(2, 40.0, 40.0)], &cands);
    assert_eq!(out.len(), 2, "target and decoy stay separate rows");
}

#[test]
fn i_l_twins_share_the_competitor_key_but_not_the_tie_key() {
    let a = seq_peptide(b"PEPTIDEK");
    let b = seq_peptide(b"PEPTLDEK");
    assert_eq!(competitor_key(&a), competitor_key(&b));
    assert_ne!(peptidoform_key(&a), peptidoform_key(&b));
    assert_ne!(
        competitor_key(&a),
        competitor_key(&seq_peptide(b"PEPTVDEK"))
    );
}
