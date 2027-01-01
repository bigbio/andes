use super::*;

use crate::strategy::arms::ArmRow;
use crate::strategy::combine::RowPsm;

fn row(scan: usize, q: f64, is_target: bool, peptide: &str) -> ArmRow {
    ArmRow {
        scan,
        q,
        is_target,
        peptide: peptide.to_string(),
        error_ppm: 0.0,
        accept_q: 0.0,
    }
}

fn psm(id: &str, proteins: &str, score: f64) -> RowPsm {
    RowPsm {
        id: id.to_string(),
        proteins: proteins.to_string(),
        score: Some(score),
        pep: 0.01,
    }
}

/// A stage of one row per entry, each row paired with the identity at the same index.
fn stage(name: &str, entries: Vec<(ArmRow, RowPsm)>) -> StageRows {
    let (rows, ids): (Vec<ArmRow>, Vec<RowPsm>) = entries.into_iter().unzip();
    StageRows {
        name: name.to_string(),
        spectra: rows.iter().map(|r| format!("r\t{}", r.scan)).collect(),
        rows,
        ids,
    }
}

/// The q-value a combined PSM carries is the combined one, not the q its own stage gave it: the
/// run accepts on the combined estimate, so a table written from a stage's own q would accept a
/// different set from the combined table beside it.
#[test]
fn a_combined_psm_carries_the_combined_q_value_not_its_stages() {
    let stages = vec![stage(
        "main",
        vec![(
            row(0, 0.004, true, "K.PEPTIDEK.R"),
            psm("psm0", "sp|P1|A", 2.0),
        )],
    )];
    let kept = Combined {
        kept: vec![(
            crate::strategy::arms::Winner {
                scan: 0,
                arm: 0,
                row: 0,
                q: 0.004,
                is_target: true,
                conflict: false,
                error_ppm: 0.0,
                accept_q: 0.0,
            },
            0.02,
        )],
        accepted: 0,
    };
    let built = combined_psms(&stages, &kept);
    let psm = &built.targets["psm0"];
    assert_eq!(psm.q_value, 0.02, "the combined q, not the stage's 0.004");
    assert_eq!(psm.peptide, "K.PEPTIDEK.R");
    assert_eq!(psm.proteins, "sp|P1|A");
    assert_eq!(built.stage_of["psm0"], "main");
    assert!(
        built.decoys.is_empty(),
        "a target winner is not also a decoy"
    );
}

/// Targets and decoys are kept apart, as protein inference competes the two: a decoy winner
/// counted among the targets would be inferred as protein evidence for the entry it names.
#[test]
fn a_decoy_winner_is_not_protein_evidence() {
    let stages = vec![stage(
        "main",
        vec![
            (
                row(0, 0.001, true, "K.PEPTIDEK.R"),
                psm("t0", "sp|P1|A", 3.0),
            ),
            (
                row(1, 0.001, false, "K.KEDITPEP.R"),
                psm("d0", "DECOY_sp|P1|A", 1.0),
            ),
        ],
    )];
    let winner = |row: usize, is_target: bool| crate::strategy::arms::Winner {
        scan: row,
        arm: 0,
        row,
        q: 0.001,
        is_target,
        conflict: false,
        error_ppm: 0.0,
        accept_q: 0.0,
    };
    let kept = Combined {
        kept: vec![(winner(0, true), 0.001), (winner(1, false), 0.001)],
        accepted: 1,
    };
    let built = combined_psms(&stages, &kept);
    assert!(built.targets.contains_key("t0"));
    assert!(built.decoys.contains_key("d0"));
    assert!(!built.targets.contains_key("d0"));
    assert!(
        !built.stage_of.contains_key("d0"),
        "the per-stage counts the run reports are of the targets it accepted"
    );
}

/// Every stage a PSM was won in is named in the per-stage counts, most first, so that the line
/// saying how many accepted PSMs hold no protein evidence says which stages they came from.
#[test]
fn the_per_stage_counts_name_each_stage_largest_first() {
    let stage_of: HashMap<String, String> = [
        ("a", "novo"),
        ("b", "novo"),
        ("c", "novo"),
        ("d", "open"),
        ("e", "main"),
    ]
    .into_iter()
    .map(|(id, stage)| (id.to_string(), stage.to_string()))
    .collect();
    let ids = ["a", "b", "c", "d", "e"].into_iter().map(String::from);
    assert_eq!(by_stage(ids, &stage_of), "novo 3, main 1, open 1");
}

/// An id no stage claims is left out of the counts rather than counted under an invented stage.
#[test]
fn an_unclaimed_id_is_not_counted_under_a_stage() {
    let stage_of: HashMap<String, String> =
        [("a".to_string(), "main".to_string())].into_iter().collect();
    let ids = ["a", "absent"].into_iter().map(String::from);
    assert_eq!(by_stage(ids, &stage_of), "main 1");
}

/// The combined block counts peptidoforms and reduced sequences apart: two PSMs of one sequence
/// carrying different modifications are two peptidoforms and one sequence, and a count that
/// conflated them would overstate how many distinct peptides the run found.
#[test]
fn the_block_counts_peptidoforms_and_sequences_apart() {
    let stages = vec![stage(
        "main",
        vec![
            (
                row(0, 0.001, true, "K.PEPTIDEK.R"),
                psm("a", "sp|P1|A", 3.0),
            ),
            (
                row(1, 0.001, true, "K.PEPT+79.966IDEK.R"),
                psm("b", "sp|P1|A", 3.0),
            ),
            (
                row(2, 0.001, true, "K.OTHERSEQK.R"),
                psm("c", "sp|P1|A", 3.0),
            ),
            (
                row(3, 0.02, true, "K.NOTACCEPT.R"),
                psm("d", "sp|P1|A", 3.0),
            ),
            (
                row(4, 0.001, false, "K.YOCEDEDK.R"),
                psm("e", "DECOY_sp|P1|A", 1.0),
            ),
        ],
    )];
    let winner = |r: usize, is_target: bool| crate::strategy::arms::Winner {
        scan: r,
        arm: 0,
        row: r,
        q: 0.001,
        is_target,
        conflict: false,
        error_ppm: 0.0,
        accept_q: 0.0,
    };
    let kept = Combined {
        kept: vec![
            (winner(0, true), 0.001),
            (winner(1, true), 0.001),
            (winner(2, true), 0.001),
            (winner(3, true), 0.02),
            (winner(4, false), 0.001),
        ],
        accepted: 3,
    };
    let counts = combined_counts(&stages, &kept, 0.01, (Some((0.01, 7)), 2));
    assert_eq!(counts.psms, 3, "the PSM at q 0.02 is past the cut");
    assert_eq!(counts.peptidoforms, 3, "the phospho form is its own");
    assert_eq!(
        counts.sequences, 2,
        "PEPTIDEK and its phospho form reduce to the one sequence PEPTLDEK"
    );
    assert_eq!(counts.decoys_at_cut, 1);
    assert_eq!(counts.without_protein, 2);
    let text = render_combined(&counts, 0.01, None);
    assert!(text.contains("Identified PSMs"), "{text}");
    assert!(text.contains("3 / 2"), "{text}");
    assert!(text.contains("Protein groups (q ≤ 0.01)"), "{text}");
    assert!(text.contains("PSMs naming no protein"), "{text}");
    assert!(
        text.lines().all(|l| l.chars().count() <= 100),
        "the summary stays within 100 columns: {text}"
    );
}

/// A run that lost no PSM to a missing protein does not print a line saying so.
#[test]
fn the_block_is_silent_when_every_psm_names_a_protein() {
    let counts = CombinedCounts {
        stages: vec![("main".to_string(), 10)],
        psms: 10,
        peptidoforms: 9,
        sequences: 8,
        decoys_at_cut: 1,
        protein_groups: None,
        without_protein: 0,
    };
    let text = render_combined(&counts, 0.01, None);
    assert!(!text.contains("naming no protein"), "{text}");
    assert!(!text.contains("Protein groups"), "{text}");
}

/// The counts a coverage line is built from: a strategy of three stages whose winners are split
/// across them.
fn staged_counts() -> CombinedCounts {
    CombinedCounts {
        stages: vec![
            ("main".to_string(), 100),
            ("open".to_string(), 140),
            ("novo".to_string(), 150),
        ],
        psms: 150,
        peptidoforms: 150,
        sequences: 150,
        decoys_at_cut: 2,
        protein_groups: None,
        without_protein: 20,
    }
}

/// The coverage states what the run's feature bundle holds against what it accepted, and names
/// no stage: every stage quantifies, so a row without an intensity is one whose scan held no
/// quantifiable signal.
#[test]
fn the_coverage_states_the_bundle_against_the_accepted_rows() {
    let counts = staged_counts();
    let coverage = quant_coverage(Some(120), &counts).expect("a run that wrote a bundle");
    assert_eq!(coverage.quantified, 120);
    assert_eq!(coverage.accepted, 150);
    let text = render_combined(&counts, 0.01, Some(&coverage));
    assert!(text.contains("120 of 150 (80.0 %)"), "{text}");
    assert!(text.contains("30 (their scan held no quantifiable signal)"), "{text}");
    assert!(
        !text.contains("only the main stage"),
        "every stage quantifies now: {text}"
    );
    assert!(
        text.lines().all(|l| l.chars().count() <= 100),
        "the coverage lines stay within 100 columns: {text}"
    );
}

/// A bundle holding every accepted row prints no line about rows without an intensity.
#[test]
fn a_fully_quantified_selection_reports_nothing_missing() {
    let counts = staged_counts();
    let coverage = quant_coverage(Some(counts.psms), &counts).expect("a run that wrote a bundle");
    let text = render_combined(&counts, 0.01, Some(&coverage));
    assert!(text.contains("150 of 150 (100.0 %)"), "{text}");
    assert!(!text.contains("no intensity"), "{text}");
}

/// A run that wrote no bundle has no coverage to report.
#[test]
fn a_run_without_a_bundle_reports_no_coverage() {
    let counts = staged_counts();
    assert!(quant_coverage(None, &counts).is_none());
    let text = render_combined(&counts, 0.01, None);
    assert!(!text.contains("Quantified PSMs"), "{text}");
}

/// A measured record of one stage: the peptidoform is what tells the records of a contested scan
/// apart.
fn measured(
    stage: &str,
    spec_id: &str,
    peptidoform: &str,
) -> (String, String, output::FeatureRecord) {
    (
        stage.to_string(),
        spec_id.to_string(),
        output::FeatureRecord {
            peptidoform: peptidoform.to_string(),
            ..output::FeatureRecord::default()
        },
    )
}

fn won_by(pairs: &[(&str, &str)]) -> HashMap<String, String> {
    pairs
        .iter()
        .map(|(spec_id, stage)| (spec_id.to_string(), stage.to_string()))
        .collect()
}

/// A scan several stages explain is measured by each of them; the bundle holds the one record of
/// the stage the combined selection accepted the PSM from, so the same feature is not written
/// twice and the intensity is attributed to the peptide the run reports.
#[test]
fn a_contested_scan_is_held_once_under_the_stage_that_won_it() {
    let records = vec![
        measured("main", "f.1194", "PEPTIDEK"),
        measured("semi", "f.1194", "EPTIDEK"),
        measured("tolerance", "f.1194", "PEPTIDEM"),
    ];
    let kept = bundle_records(records, &|_| true, &won_by(&[("f.1194", "tolerance")]));
    assert_eq!(kept.len(), 1, "one record per accepted scan");
    assert_eq!(kept[0].peptidoform, "PEPTIDEM");
}

/// A record of a scan the combined selection does not accept is left out, whichever stage
/// measured it.
#[test]
fn a_record_of_an_unaccepted_scan_is_left_out() {
    let records = vec![
        measured("main", "f.1", "PEPTIDEK"),
        measured("semi", "f.2", "PEPTIDER"),
    ];
    let accepted = |id: &str| id == "f.2";
    let kept = bundle_records(records, &accepted, &won_by(&[("f.1", "main"), ("f.2", "semi")]));
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].peptidoform, "PEPTIDER");
}

/// A stage whose measurements no accepted PSM names contributes nothing, so a run whose stage
/// names stop matching the combined selection writes an empty bundle rather than a wrong one.
#[test]
fn records_of_a_stage_that_won_nothing_are_left_out() {
    let records = vec![measured("novo", "f.7", "PEPTIDEK")];
    let kept = bundle_records(records, &|_| true, &won_by(&[("f.7", "main")]));
    assert!(kept.is_empty());
}

/// A PSM holds protein evidence when any one of its accessions is an entry of the run's database,
/// so a peptide shared with an entry the run does not hold is still placed by the entry it does.
#[test]
fn one_known_accession_is_protein_evidence() {
    let known: HashSet<&str> = ["sp|P1|A", "sp|P2|B"].into_iter().collect();
    assert!(names_a_known_protein("sp|P1|A", &known));
    assert!(names_a_known_protein("tr|X9|Z;sp|P2|B", &known));
    assert!(!names_a_known_protein("novo_000123", &known));
    assert!(!names_a_known_protein("", &known));
    assert!(
        !names_a_known_protein(";;", &known),
        "empty accessions are not evidence"
    );
}

/// The de novo candidates are held out of inference, as an accession the database does not hold
/// is its own protein family: inferring them would make each candidate a protein with one peptide.
#[test]
fn a_candidate_that_names_no_protein_is_held_out_of_inference() {
    let stages = vec![stage(
        "novo",
        vec![
            (
                row(0, 0.001, true, "K.PEPTIDEK.R"),
                psm("db0", "sp|P1|A", 3.0),
            ),
            (
                row(1, 0.001, true, "K.SEQUENCE.R"),
                psm("nv0", "novo_000001", 3.0),
            ),
            (
                row(2, 0.001, true, "K.BOTHWAYS.R"),
                psm("mx0", "novo_000002;sp|P2|B", 3.0),
            ),
        ],
    )];
    let winner = |row: usize| crate::strategy::arms::Winner {
        scan: row,
        arm: 0,
        row,
        q: 0.001,
        is_target: true,
        conflict: false,
        error_ppm: 0.0,
        accept_q: 0.0,
    };
    let kept = Combined {
        kept: (0..3).map(|r| (winner(r), 0.001)).collect(),
        accepted: 3,
    };
    let mut psms = combined_psms(&stages, &kept);
    let known: HashSet<&str> = ["sp|P1|A", "sp|P2|B"].into_iter().collect();
    let unassigned = split_unassigned(&mut psms, &known);
    assert_eq!(unassigned.len(), 1, "only the candidate with no protein");
    assert!(unassigned.contains_key("nv0"));
    assert!(psms.targets.contains_key("db0"));
    assert!(
        psms.targets.contains_key("mx0"),
        "a candidate that also names a database entry is placed by that entry"
    );
    assert!(
        psms.stage_of.contains_key("nv0"),
        "the stage of a held-out PSM is still known, so the run can say where they came from"
    );
}
