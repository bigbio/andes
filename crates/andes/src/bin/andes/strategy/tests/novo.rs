use super::*;
use crate::strategy::arms::ArmRow;
use crate::strategy::combine::spectrum_of;

fn row(scan: usize, q: f64, is_target: bool) -> ArmRow {
    ArmRow {
        scan,
        q,
        is_target,
        peptide: format!("K.PEP{scan}.R"),
        error_ppm: 0.0,
        accept_q: 0.0,
    }
}

/// The precursors of `count` spectra, one each, the spectrum of precursor `n` being `r<n>`.
fn scans(count: usize) -> Scans {
    let mut scans = Scans::default();
    for n in 0..count {
        assert_eq!(scans.number(&format!("r\t{n}"), 1000.0, "main"), n);
    }
    scans
}

fn stage(name: &str, rows: Vec<ArmRow>) -> StageRows {
    StageRows {
        name: name.to_string(),
        ids: (0..rows.len())
            .map(|i| crate::strategy::combine::RowPsm {
                id: format!("psm{i}"),
                proteins: String::new(),
                score: None,
                pep: 0.0,
                charge: None,
            })
            .collect(),
        reached: Default::default(),
        rows,
    }
}

/// Which spectra are sequenced is decided by the estimate the combiner makes over every stage,
/// not by the q a stage's own rescoring gave a row, so these cases are built large enough for
/// that estimate to mean something: 100 confident targets, then 50 decoys, then 100 targets the
/// decoys push past the cutoff.
#[test]
fn a_scan_confidently_identified_by_a_database_stage_is_not_sequenced() {
    let mut rows: Vec<ArmRow> = (0..100).map(|s| row(s, 0.001, true)).collect();
    rows.extend((100..150).map(|s| row(s, 0.002, false)));
    rows.extend((150..250).map(|s| row(s, 0.003, true)));
    let explained = explained(&[stage("main", rows)], &scans(250), 0.01);
    assert!(
        explained.contains("r\t0") && explained.contains("r\t99"),
        "a target the combined estimate accepts is explained"
    );
    assert!(
        !explained.contains("r\t100"),
        "a decoy winner leaves its spectrum to the decoder"
    );
    assert!(
        !explained.contains("r\t150"),
        "a target the decoys push past the cutoff leaves its spectrum to the decoder"
    );
    assert_eq!(explained.len(), 100);
}

#[test]
fn a_spectrum_one_stage_explains_is_not_sequenced_for_another() {
    let mut main: Vec<ArmRow> = (0..100).map(|s| row(s, 0.001, true)).collect();
    main.push(row(100, 0.5, true));
    let widen = vec![row(100, 0.001, true)];
    let explained = explained(
        &[stage("main", main), stage("widen1", widen)],
        &scans(101),
        0.01,
    );
    assert!(
        explained.contains("r\t100"),
        "the precursor is accepted in the widen stage, so the spectrum is not sequenced"
    );
}

#[test]
fn a_spectrum_is_matched_to_its_pin_rows_by_the_same_text_the_combiner_builds() {
    for (title, scan) in [
        ("run/controllerType=0 scan=71975", 71975),
        ("r/scan=1", 1),
        ("title", 12),
        ("", 7),
    ] {
        let spectrum = Spectrum {
            title: title.to_string(),
            scan: Some(scan),
            ..Spectrum::default()
        };
        let stem = if title.is_empty() {
            format!("scan={scan}")
        } else {
            title.to_string()
        };
        let spec_id = output::pin::format_spec_id(&stem, scan, 1, 0, false);
        let from_pin = spectrum_of(&spec_id, output::pin::spec_id_run(&stem), &scan.to_string());
        assert_eq!(
            output::pin::spectrum_key(&spectrum),
            from_pin,
            "the key of {title:?} must be the one the combiner builds from its PIN row"
        );
    }
}

#[test]
fn a_candidates_modifications_do_not_reach_the_database() {
    assert_eq!(residues("[UNIMOD:1]-AC[UNIMOD:4]DM[UNIMOD:35]K"), "ACDMK");
    assert_eq!(residues("PEPTLDE"), "PEPTLDE");
    assert_eq!(residues(""), "");
}

#[test]
fn the_candidate_database_holds_one_entry_per_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("novo.fasta");
    let sequences = vec!["PEPTLDEK".to_string(), "ACDMK".to_string()];
    assert_eq!(write_database(&path, &sequences).unwrap(), 2);
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(
        text,
        ">sp|novo_0|novo_0 de novo candidate\nPEPTLDEK\n\
         >sp|novo_1|novo_1 de novo candidate\nACDMK\n"
    );
    let named = |line: &str| line[1..].split(' ').next().is_some_and(is_candidate);
    assert!(text.lines().filter(|l| l.starts_with('>')).all(named));
    assert!(!is_candidate("sp|P1|NOVO_HUMAN"));
}

#[test]
fn the_same_sequence_proposed_twice_is_one_entry() {
    let mut sequenced = Sequenced::default();
    let mut seen = std::collections::HashSet::new();
    sequenced.add("PEPTLDEK".to_string(), &mut seen);
    sequenced.add("ACDMK".to_string(), &mut seen);
    sequenced.add("PEPTLDEK".to_string(), &mut seen);
    assert_eq!(sequenced.sequences, ["PEPTLDEK", "ACDMK"]);
}

#[test]
fn a_row_is_traced_to_the_spectrum_whose_beam_proposed_its_sequence() {
    let mut sequenced = Sequenced {
        proposed: Some(HashMap::new()),
        ..Sequenced::default()
    };
    sequenced.proposed.as_mut().unwrap().insert(
        "run.1".to_string(),
        vec![
            Proposal {
                sequence: "PEPTLDEK".to_string(),
                mean: -0.2,
                rank: 0,
            },
            Proposal {
                sequence: "ACDMK".to_string(),
                mean: -0.9,
                rank: 1,
            },
        ],
    );

    assert_eq!(sequenced.rank_of("run.1", "K.PEPTLDEK.R"), Some(0));
    assert_eq!(sequenced.rank_of("run.1", "K.ACDMK.R"), Some(1));
    assert_eq!(
        sequenced.rank_of("run.1", "K.PEPT[UNIMOD:21]LDEK.R"),
        Some(0),
        "a modification the run searched does not change the candidate's residues"
    );
    assert_eq!(
        sequenced.rank_of("run.2", "K.PEPTLDEK.R"),
        None,
        "another spectrum matched a sequence its own beam never proposed"
    );
    assert_eq!(sequenced.rank_of("run.1", "K.MISSING.R"), None);
    assert_eq!(
        sequenced.rank_of("run.1", "-.PEPTLDEK.-"),
        Some(0),
        "the flanks of a terminal peptide are not part of the candidate either"
    );
    assert_eq!(
        residues("K.PEPTLDEK.R"),
        "KPEPTLDEKR",
        "residues keeps the flanks, which is why rank_of cannot use it on a row's peptide"
    );
}

#[test]
fn a_run_that_kept_no_proposals_is_not_a_run_that_proposed_none() {
    let untracked = Sequenced::default();
    assert!(
        untracked.proposed.is_none(),
        "the proposals are not kept unless Sequencing::track_proposals asks for them"
    );
    assert_eq!(
        untracked.rank_of("run.1", "K.PEPTLDEK.R"),
        None,
        "rank_of has nothing to answer from"
    );

    let tracked = Sequenced {
        proposed: Some(HashMap::new()),
        ..Sequenced::default()
    };
    assert_eq!(tracked.rank_of("run.1", "K.PEPTLDEK.R"), None);
    assert!(
        tracked.proposed.is_some(),
        "an empty map says the beam proposed nothing, which a reader must not read as the \
         diagnostic being off"
    );
}

#[test]
fn the_beam_settings_are_the_built_in_ones_without_a_config() {
    assert_eq!(settings(None).unwrap(), Settings::default());
    assert_eq!(Settings::default().beam_width, BEAM_WIDTH);
}

#[test]
fn a_novo_settings_file_sets_the_beam_width() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("novo.yaml");
    std::fs::write(&path, "beam_width: 12\n").unwrap();
    assert_eq!(settings(Some(&path)).unwrap().beam_width, 12);
}

#[test]
fn a_beam_that_searches_nothing_and_an_unknown_setting_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let zero = dir.path().join("zero.yaml");
    std::fs::write(&zero, "beam_width: 0\n").unwrap();
    assert!(settings(Some(&zero))
        .unwrap_err()
        .contains("sequences nothing"));

    let unknown = dir.path().join("unknown.yaml");
    std::fs::write(&unknown, "beam_width: 5\nbeam_depth: 3\n").unwrap();
    assert!(settings(Some(&unknown)).is_err());

    let missing = dir.path().join("absent.yaml");
    assert!(settings(Some(&missing))
        .unwrap_err()
        .contains("cannot read"));
}

#[test]
fn the_stage_reports_progress_within_a_long_file_and_after_each_file_but_the_last() {
    let start = Instant::now();
    let after = |secs: u64| start + Duration::from_secs(secs);
    let mut progress = Progress::new(2, start);
    assert_eq!(progress.within(1, 512, after(299)), None, "too early");
    assert_eq!(
        progress.within(1, 12_288, after(300)).as_deref(),
        Some("stage novo: file 1 of 2, 12,288 spectra sequenced in 300 s (41 per s)")
    );
    assert_eq!(
        progress.within(1, 12_800, after(301)),
        None,
        "just reported"
    );
    assert!(progress.file_read(1, 13_000, after(310)).is_some());
    assert_eq!(
        progress.within(2, 13_100, after(600)),
        None,
        "the line of a finished file counts as a report"
    );
    assert_eq!(
        progress.file_read(2, 20_000, after(700)),
        None,
        "the stage's result follows the last file"
    );
}
