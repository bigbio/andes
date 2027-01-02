use super::*;

use clap::Parser;

use crate::strategy::arms::{combine, ArmRow};
use crate::strategy::combine::{add_stage, row_sets, write_combined, RowPsm};
use crate::strategy::novo::candidate_accession;

#[derive(Parser)]
struct Args {
    #[command(flatten)]
    search: Cli,
}

/// A run's settings, parsed as the binary parses them.
fn cli_of(args: &[&str]) -> Cli {
    Args::try_parse_from(args).expect("parse").search
}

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
        charge: Some(2),
    }
}

/// A stage of one row per entry, each row paired with the identity at the same index.
fn stage(name: &str, entries: Vec<(ArmRow, RowPsm)>) -> StageRows {
    let (rows, ids): (Vec<ArmRow>, Vec<RowPsm>) = entries.into_iter().unzip();
    StageRows {
        name: name.to_string(),
        reached: Default::default(),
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
    let psm = &built.targets["main\tpsm0"];
    assert_eq!(psm.q_value, 0.02, "the combined q, not the stage's 0.004");
    assert_eq!(psm.peptide, "K.PEPTIDEK.R");
    assert_eq!(psm.proteins, "sp|P1|A");
    assert_eq!(built.stage_of["main\tpsm0"], "main");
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
    assert!(built.targets.contains_key("main\tt0"));
    assert!(built.decoys.contains_key("main\td0"));
    assert!(!built.targets.contains_key("main\td0"));
    assert!(
        !built.stage_of.contains_key("main\td0"),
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
    let counts = combined_counts(&stages, &kept, (0.01, f64::INFINITY), (Some((0.01, 7)), 2));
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

/// The counts a coverage line is built from: a strategy of three stages whose later stages win
/// PSMs the main stage did not accept.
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

/// The coverage states what the run's feature bundle holds against what it accepted, naming
/// neither a stage nor a cause for the rows without an intensity.
#[test]
fn the_coverage_states_the_bundle_against_the_accepted_rows() {
    let counts = staged_counts();
    let coverage = quant_coverage(Some(120), &counts).expect("a run that wrote a bundle");
    assert_eq!(coverage.quantified, 120);
    assert_eq!(coverage.accepted, 150);
    let text = render_combined(&counts, 0.01, Some(&coverage));
    assert!(text.contains("120 of 150 (80.0 %)"), "{text}");
    assert!(text.contains("30"), "the rows without an intensity are counted: {text}");
    assert!(
        !text.contains("no quantifiable signal"),
        "the run states the count and claims no cause for it: {text}"
    );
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
    psm_id: &str,
    peptidoform: &str,
) -> (String, Option<String>, output::FeatureRecord) {
    (
        stage.to_string(),
        Some(psm_id.to_string()),
        output::FeatureRecord {
            peptidoform: peptidoform.to_string(),
            ..output::FeatureRecord::default()
        },
    )
}

/// The combined selection as `bundle_records` reads it: the keys of the PSMs it accepted, each
/// under the stage it accepted that PSM from.
fn accepts(keys: &[(&str, &str)]) -> impl Fn(&str) -> bool {
    let keys: HashSet<String> = keys
        .iter()
        .map(|(stage, id)| psm_key(stage, id))
        .collect();
    move |key: &str| keys.contains(key)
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
    let kept = bundle_records(records, &accepts(&[("tolerance", "f.1194")]));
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
    let kept = bundle_records(records, &accepts(&[("semi", "f.2")]));
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].peptidoform, "PEPTIDER");
}

/// A stage whose measurements no accepted PSM names contributes nothing: the same spectrum id
/// under another stage is another key, so a run whose stage names stop matching the combined
/// selection writes an empty bundle rather than a wrong one.
#[test]
fn records_of_a_stage_that_won_nothing_are_left_out() {
    let records = vec![measured("novo", "f.7", "PEPTIDEK")];
    let kept = bundle_records(records, &accepts(&[("main", "f.7")]));
    assert!(kept.is_empty());
}

/// A match-between-runs transfer has no identification in its run, so it carries no PSM id and no
/// stage of the selection can stand for it. The bundle keeps it as the quantification step made it,
/// next to the stage winners.
#[test]
fn an_accepted_transfer_is_kept_beside_the_stage_winners() {
    let records = vec![
        ("main".to_string(), None, output::FeatureRecord {
            peptidoform: "TRANSFERK".to_string(),
            ..output::FeatureRecord::default()
        }),
        measured("semi", "f.9", "WINNERK"),
        measured("main", "f.9", "LOSERK"),
    ];
    let kept = bundle_records(records, &accepts(&[("semi", "f.9")]));
    let forms: HashSet<&str> = kept.iter().map(|r| r.peptidoform.as_str()).collect();
    assert_eq!(kept.len(), 2, "the transfer and the winner, not the loser");
    assert!(forms.contains("TRANSFERK"), "the transfer is kept: {forms:?}");
    assert!(forms.contains("WINNERK"), "the winner is kept: {forms:?}");
}

/// Two stages can give two precursors of one co-isolated spectrum the same PSM id, so the bundle
/// keys a record by its own stage as well: the record of the stage that won it is kept, and the
/// other stage's record of the same id is not.
#[test]
fn one_psm_id_under_two_stages_is_kept_under_the_winning_stage() {
    let records = vec![
        measured("main", "f.42", "PEPTIDEK"),
        measured("semi", "f.42", "EPTIDEK"),
    ];
    let kept = bundle_records(records, &accepts(&[("semi", "f.42")]));
    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].peptidoform, "EPTIDEK");
}

/// `psm_ids` index the PSM view of the search that wrote the record, and the run's PSM view is the
/// main search's. A later stage numbers its rows over a PIN the run does not keep, so its link is
/// cleared rather than left pointing at a row of another stage.
#[test]
fn a_later_stage_keeps_no_link_into_the_runs_psm_view() {
    let linked = |stage: &str, psm_id: &str| {
        let (stage, psm_id, mut record) = measured(stage, psm_id, "PEPTIDEK");
        record.psm_ids = vec![3];
        (stage, psm_id, record)
    };
    let kept = bundle_records(
        vec![linked("main", "f.1")],
        &accepts(&[("main", "f.1")]),
    );
    assert_eq!(kept[0].psm_ids, vec![3], "main's own link stands");
    let kept = bundle_records(
        vec![linked("tolerance", "f.2")],
        &accepts(&[("tolerance", "f.2")]),
    );
    assert!(
        kept[0].psm_ids.is_empty(),
        "a later stage's link is cleared: {:?}",
        kept[0].psm_ids
    );
}

/// A run whose stages measured rows the combined selection then rejects has a bundle of no rows,
/// and reports it: a selection whose keys stop matching the records shows up as a run that
/// quantified nothing, where reporting no coverage at all would hide it. A run whose stages handed
/// back nothing is the other case: the main search's own bundle is the run's, so none is reported
/// and nothing is written over it.
#[test]
fn a_bundle_of_no_rows_is_reported_and_a_run_that_collected_nothing_is_not() {
    let dir = tempfile::tempdir().expect("a directory");
    let cli = cli_of(&[
        "andes",
        "--database",
        "db.fasta",
        "--tmt",
        "tmt11",
        "--output-parquet",
        dir.path().to_str().expect("a path"),
    ]);
    let inference = output::Inference::default();
    let rejected = write_feature_bundle(
        &cli,
        &inference,
        &accepts(&[]),
        vec![measured("main", "f.1", "PEPTIDEK")],
    )
    .expect("a bundle");
    assert_eq!(rejected, Some(0), "the rows measured and none accepted");
    let collected_nothing = write_feature_bundle(&cli, &inference, &accepts(&[]), Vec::new())
        .expect("no bundle");
    assert_eq!(collected_nothing, None, "main's own bundle stands");
}

/// A PSM holds protein evidence when any one of its accessions is an entry of the run's database,
/// so a peptide shared with an entry the run does not hold is still placed by the entry it does.
#[test]
fn one_known_accession_is_protein_evidence() {
    let known: HashSet<&str> = ["sp|P1|A", "sp|P2|B"].into_iter().collect();
    assert!(names_a_known_protein("sp|P1|A", &known));
    assert!(names_a_known_protein("tr|X9|Z;sp|P2|B", &known));
    assert!(!names_a_known_protein(&candidate_accession(123), &known));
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
                psm("nv0", &candidate_accession(1), 3.0),
            ),
            (
                row(2, 0.001, true, "K.BOTHWAYS.R"),
                psm("mx0", &format!("{};sp|P2|B", candidate_accession(2)), 3.0),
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
    let unassigned = split_unassigned(&mut psms, &known, ("XXX", None));
    assert_eq!(unassigned.len(), 1, "only the candidate with no protein");
    assert!(unassigned.contains_key("novo\tnv0"));
    assert!(psms.targets.contains_key("novo\tdb0"));
    assert!(
        psms.targets.contains_key("novo\tmx0"),
        "a candidate that also names a database entry is placed by that entry"
    );
    assert!(
        psms.stage_of.contains_key("novo\tnv0"),
        "the stage of a held-out PSM is still known, so the run can say where they came from"
    );
}

/// A de novo candidate without a protein is held out of inference with its decoys: a decoy without
/// its target would win its family unopposed and count as a false protein of the database.
#[test]
fn a_decoy_of_a_candidate_that_names_no_protein_is_held_out_of_inference() {
    let stages = vec![stage(
        "novo",
        vec![
            (row(0, 0.1, false, "K.A.R"), psm("db", "XXX_sp|P1|A", 3.0)),
            (
                row(1, 0.1, false, "K.C.R"),
                psm("nv", &format!("XXX_{}", candidate_accession(1)), 3.0),
            ),
            (
                row(2, 0.1, false, "K.D.R"),
                psm(
                    "mx",
                    &format!("XXX_{};XXX_sp|P2|B", candidate_accession(2)),
                    3.0,
                ),
            ),
            (row(3, 0.1, false, "K.E.R"), psm("un", "other_P3", 3.0)),
        ],
    )];
    let (kept, _) = combine(&row_sets(&stages), 1.0);
    let mut psms = combined_psms(&stages, &Combined { kept, accepted: 0 });
    let known: HashSet<&str> = ["sp|P1|A", "sp|P2|B"].into_iter().collect();
    let unassigned = split_unassigned(&mut psms, &known, ("XXX", None));
    assert!(unassigned.is_empty(), "decoys are not reported as PSMs");
    let mut left: Vec<&str> = psms.decoys.keys().map(String::as_str).collect();
    left.sort_unstable();
    assert_eq!(
        left,
        ["novo\tdb", "novo\tmx", "novo\tun"],
        "a decoy the run cannot pair still counts"
    );
}

/// Each stage numbers the co-isolated PSMs of a spectrum on its own, so two stages can name two of
/// its precursors with one PSM id; both are in the combined table, and both belong in the outputs
/// written from it.
#[test]
fn two_stages_that_give_two_precursors_one_psm_id_keep_both() {
    let stages = vec![
        stage(
            "main",
            vec![(
                row(0, 0.001, true, "K.PEPTIDEK.R"),
                psm("s_5_1_1", "sp|P1|A", 3.0),
            )],
        ),
        stage(
            "semi",
            vec![(
                row(1, 0.002, true, "K.OTHERSEQK.R"),
                psm("s_5_1_1", "sp|P2|B", 2.0),
            )],
        ),
    ];
    let (kept, _) = combine(&row_sets(&stages), 1.0);
    let built = combined_psms(&stages, &Combined { kept, accepted: 2 });
    let mut found: Vec<(&str, &str)> = built
        .targets
        .values()
        .map(|p| (p.psm_id.as_str(), p.peptide.as_str()))
        .collect();
    found.sort_unstable();
    assert_eq!(
        found,
        [("s_5_1_1", "K.OTHERSEQK.R"), ("s_5_1_1", "K.PEPTIDEK.R")]
    );
}

/// The rescorer's scores of two stages are not on one scale, so the estimates rank the combined
/// PSMs by their q-value and read the score only between equal q-values.
#[test]
fn the_entrapment_estimates_rank_by_q_value_before_the_score() {
    let stages = vec![
        stage(
            "main",
            vec![
                (row(0, 0.001, true, "K.AAAAK.R"), psm("a", "P1", 1.0)),
                (row(1, 0.003, true, "K.CCCCK.R"), psm("b", "P1", 0.9)),
                (row(2, 0.003, true, "K.DDDDK.R"), psm("c", "P1", 0.9)),
            ],
        ),
        stage(
            "semi",
            vec![
                (row(3, 0.002, true, "K.EEEEK.R"), psm("a", "P1", 7.0)),
                (row(4, 0.002, true, "K.FFFFK.R"), psm("b", "P1", 9.0)),
            ],
        ),
    ];
    let (kept, _) = combine(&row_sets(&stages), 1.0);
    let kept = Combined { kept, accepted: 5 };
    let targets = combined_psms(&stages, &kept).targets;
    let (rows, charges) = ranked_targets(&stages, &kept, &targets);
    let score = |key: &str| rows[key].score;
    assert_eq!(score("main\ta"), Some(0.0));
    assert_eq!(score("semi\tb"), Some(-1.0));
    assert_eq!(score("semi\ta"), Some(-2.0));
    assert_eq!(score("main\tb"), Some(-3.0));
    assert_eq!(score("main\tc"), Some(-3.0), "equal PSMs share a rank");
    assert_eq!(charges.len(), 5);
}

/// The entrapment estimates of a run with stages are of its combined table: an entrapment hit
/// and a target that only a later stage adds are counted, and the table the main stage wrote
/// beside its PIN is replaced.
#[test]
fn the_entrapment_report_covers_the_rows_of_every_stage() {
    let dir = tempfile::tempdir().expect("a directory");
    let fasta = dir.path().join("targets.fasta");
    std::fs::write(
        &fasta,
        ">P1\nMAGLEVTDPLSKWQHNYFGACVDEK\n>P2\nMSTNPEGHVLAYQKDDFWGLLAER\n",
    )
    .expect("a database");
    let cli = cli_of(&[
        "andes",
        "--add-entrapment",
        "--database",
        fasta.to_str().expect("a path"),
    ]);
    let index = crate::search::resolve::database::target_index(&cli, &fasta).expect("an index");
    let first_peptide = |accession: &str| {
        let protein = index
            .db
            .proteins
            .iter()
            .find(|p| p.accession == accession)
            .expect("the protein is searched");
        let text = String::from_utf8_lossy(&protein.sequence).into_owned();
        let end = text.find('K').expect("a tryptic site");
        format!("-.{}.A", &text[..=end])
    };
    let (target, other, trap) = (
        first_peptide("P1"),
        first_peptide("P2"),
        first_peptide("ENTRAP_P1"),
    );
    assert_ne!(target, trap);

    let main = stage(
        "main",
        (0..200)
            .map(|s| {
                (
                    row(s, 0.001, true, &target),
                    psm(&format!("p{s}"), "P1", 5.0),
                )
            })
            .collect(),
    );
    let semi = stage(
        "semi",
        vec![
            (row(200, 0.002, true, &other), psm("p0", "P2", 2.0)),
            (row(201, 0.002, true, &trap), psm("p1", "ENTRAP_P1", 1.0)),
        ],
    );
    let mut stages = Vec::new();
    for s in [main, semi] {
        add_stage(&mut stages, s, (0.01, 0.01));
    }
    let main_pin = dir.path().join("run.pin");
    let (stats_path, _, _) = crate::search::finish::report_files(&main_pin);
    std::fs::write(&stats_path, "the main stage's statistics\n").expect("a statistics log");
    let table = dir.path().join("run.entrapment.parquet");
    std::fs::write(&table, "the main stage's table").expect("a table");
    let combined = dir.path().join("run.strategy.tsv");
    let kept = write_combined(&combined, &stages, 0.01).expect("a combined table");
    write_run_outputs(&cli, &main_pin, &stages, &kept, Vec::new()).expect("the outputs");

    let text = std::fs::read_to_string(&stats_path).expect("the statistics log");
    for level in [
        "psm: targets 201  entrapment 1 ",
        "precursor_at_psm_q: targets 2  entrapment 1 ",
        "peptide_at_psm_q: targets 2  entrapment 1 ",
    ] {
        assert!(text.contains(level), "{level} is not in {text}");
    }
    assert!(text.contains("protein_group: targets"), "{text}");
    let written = std::fs::read(&table).expect("the entrapment table");
    assert!(written.starts_with(b"PAR1"), "the table is replaced");

    let filtered = std::fs::read_to_string(dir.path().join("run.q0p01.tsv")).expect("a table");
    let mut lines = filtered.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().expect("a header");
    assert_eq!((header[0], header.last()), ("PSMId", Some(&"Stage")));
    let mut named: Vec<(&str, &str, &str)> =
        lines.map(|l| (l[0], l[header.len() - 1], l[4])).collect();
    named.sort_unstable();
    assert_eq!(named.len(), 202);
    assert_eq!(
        named[..2],
        [("p0", "main", "P1"), ("p0", "semi", "P2")],
        "one PSM id of two stages is told apart by its stage"
    );
    named.dedup_by_key(|n| (n.0, n.1));
    assert_eq!(named.len(), 202, "PSM id and stage name one PSM");
}
