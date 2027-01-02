use super::*;

fn ppm(v: f64) -> PrecursorTolerance {
    PrecursorTolerance::symmetric(Tolerance::Ppm(v))
}

#[test]
fn a_stage_override_sets_only_its_settings() {
    let mut params = SearchParams::default_tryptic(
        model::amino_acid::set::AminoAcidSetBuilder::new_standard()
            .build()
            .unwrap(),
    );
    let before = params.clone();
    StageOverride::default().apply(&mut params);
    assert_eq!(params.min_length, before.min_length);
    let over = StageOverride {
        num_tolerable_termini: Some(1),
        min_length: Some(6),
        precursor_tolerance: Some(ppm(50.0)),
        ..StageOverride::default()
    };
    over.apply(&mut params);
    assert_eq!(params.num_tolerable_termini, 1);
    assert_eq!(params.min_length, 6);
    assert_eq!(params.precursor_tolerance, ppm(50.0));
    assert_eq!(
        params.top_n_psms_per_spectrum,
        before.top_n_psms_per_spectrum
    );
}

#[test]
fn widen_stages_add_up() {
    let semi = Widen {
        termini: Some(1),
        min_length: Some(6),
        ..Widen::default()
    };
    let wide = Widen {
        precursor_tol: Some("50ppm".to_string()),
        ..Widen::default()
    };
    let first = widen(&StageOverride::default(), &semi, Some(10.0), &[]).unwrap();
    let second = widen(&first, &wide, Some(10.0), &[]).unwrap();
    assert_eq!(second.num_tolerable_termini, Some(1));
    assert_eq!(second.min_length, Some(6));
    assert_eq!(second.precursor_tolerance, Some(ppm(50.0)));
}

#[test]
fn an_auto_tolerance_needs_accepted_psms() {
    let auto = Widen {
        precursor_tol: Some("auto".to_string()),
        ..Widen::default()
    };
    let err = widen(&StageOverride::default(), &auto, Some(10.0), &[]).unwrap_err();
    assert!(err.contains("fewer than"), "{err}");
    let err = widen(&StageOverride::default(), &auto, None, &[]).unwrap_err();
    assert!(err.contains("in ppm"), "{err}");
}

#[test]
fn an_auto_tolerance_follows_the_accepted_error() {
    let rows: Vec<arms::ArmRow> = (0..200)
        .map(|i| arms::ArmRow {
            scan: i,
            q: 0.0001,
            is_target: true,
            peptide: format!("K.PEP{i}.R"),
            error_ppm: if i < 190 { 3.0 } else { 18.0 },
            accept_q: 0.0,
        })
        .collect();
    let stages = vec![StageRows {
        name: "main".to_string(),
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
    }];
    let auto = Widen {
        precursor_tol: Some("auto".to_string()),
        ..Widen::default()
    };
    let over = widen(&StageOverride::default(), &auto, Some(10.0), &stages).unwrap();
    assert_eq!(over.precursor_tolerance, Some(ppm(20.0)));
    let narrow = widen(
        &StageOverride {
            precursor_tolerance: Some(ppm(20.0)),
            ..StageOverride::default()
        },
        &auto,
        Some(10.0),
        &stages,
    )
    .unwrap_err();
    assert!(narrow.contains("not wider"), "{narrow}");
}

#[test]
fn the_stage_files_sit_next_to_the_main_pin() {
    let main = Path::new("/out/run.pin");
    assert_eq!(stage_pin(main, "semi"), PathBuf::from("/out/run.semi.pin"));
    assert_eq!(combined_path(main), PathBuf::from("/out/run.strategy.tsv"));
}

#[test]
fn a_run_without_widen_stages_retires_the_table_of_an_earlier_run() {
    let dir = tempfile::tempdir().unwrap();
    let table = combined_path(&dir.path().join("run.pin"));
    assert!(!retire_combined(&table).unwrap());
    std::fs::write(&table, "old").unwrap();
    assert!(retire_combined(&table).unwrap());
    assert!(!table.exists());
}

#[derive(clap::Parser)]
struct Args {
    #[command(flatten)]
    search: Cli,
}

/// The tune sample scores an arm with the main stage's mass shift, and the arm's full search has
/// to use it too: it learns no calibration of its own once it is given a tolerance.
#[test]
fn a_stage_with_its_own_tolerance_is_searched_with_the_main_stage_calibration() {
    use clap::Parser;
    let base = Args::try_parse_from(["andes", "--precursor-cal", "on"])
        .expect("parse")
        .search;
    let main = vec![(4.5, ppm(6.0)), (-2.0, ppm(8.0))];
    let wide = StageOverride {
        precursor_tolerance: Some(ppm(50.0)),
        ..StageOverride::default()
    }
    .calibrated(&main);
    let cli = stage_cli(&base, wide, Path::new("/out/run.tolerance.pin"));
    assert_eq!(cli.precursor_cal, search::PrecursorCalMode::Off);
    let stage = cli.stage.expect("a stage");
    assert_eq!(stage.calibration, main);
    let mut params = SearchParams::default_tryptic(
        model::amino_acid::set::AminoAcidSetBuilder::new_standard()
            .build()
            .unwrap(),
    );
    stage.apply(&mut params);
    assert_eq!(params.precursor_mass_shift_ppm, 4.5);
    assert_eq!(params.precursor_tolerance, ppm(50.0));
}

/// A file that learned a narrower tolerance than the first one does not narrow a stage whose
/// tolerance was configured, even when that is the tolerance the first file kept.
#[test]
fn a_configured_tolerance_holds_in_every_file() {
    let main = [(0.0, ppm(20.0)), (-2.0, ppm(8.0))];
    let stage = StageOverride {
        precursor_tolerance: Some(ppm(20.0)),
        ..StageOverride::default()
    }
    .shifted(&main);
    assert_eq!(stage.calibration, vec![(0.0, ppm(20.0)), (-2.0, ppm(20.0))]);
    let inherits = StageOverride::default().shifted(&main);
    assert!(inherits.calibration.is_empty());
}

#[test]
fn a_stage_at_the_configured_tolerance_learns_its_own_calibration() {
    use clap::Parser;
    let base = Args::try_parse_from(["andes", "--precursor-cal", "on"])
        .expect("parse")
        .search;
    let semi = StageOverride {
        num_tolerable_termini: Some(1),
        ..StageOverride::default()
    }
    .calibrated(&[(4.5, ppm(6.0))]);
    let cli = stage_cli(&base, semi, Path::new("/out/run.semi.pin"));
    assert_eq!(cli.precursor_cal, search::PrecursorCalMode::On);
    assert!(cli.stage.expect("a stage").calibration.is_empty());
}
