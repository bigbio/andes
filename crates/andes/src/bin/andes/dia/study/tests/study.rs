use super::*;

fn table(rows: &[(&str, u8, bool, f32, f32)]) -> Pass2Table {
    Pass2Table {
        spec_id: rows.iter().enumerate().map(|(i, _)| format!("s{i}")).collect(),
        run: vec![0; rows.len()],
        decoy: rows.iter().map(|r| r.2).collect(),
        charge: rows.iter().map(|r| r.1).collect(),
        peptide: rows.iter().map(|r| r.0.to_string()).collect(),
        proteins: vec!["P".to_string(); rows.len()],
        seq: rows.iter().map(|r| r.0.to_string()).collect(),
        prec_mz: vec![500.0; rows.len()],
        features: vec![
            (LLR.to_string(), rows.iter().map(|r| r.3).collect()),
            (RTSTAR.to_string(), rows.iter().map(|r| r.4).collect()),
        ],
        ..Default::default()
    }
}

fn psm(id: &str, q: f64) -> (String, output::PercolatorPsm) {
    (
        id.to_string(),
        output::PercolatorPsm {
            psm_id: id.to_string(),
            q_value: q,
            pooled_q_value: None,
            pep: 0.0,
            score: Some(1.0),
            peptide: String::new(),
            proteins: String::new(),
        },
    )
}

fn cand(id: &str, pep: &str, transfer: bool, frag: Option<f64>) -> QuantCandidate {
    QuantCandidate {
        spec_id: id.into(),
        peptide: pep.into(),
        charge: 2,
        proteins: "P1".into(),
        transfer,
        frag,
        ms1: frag.map(|v| 10.0 * v),
        ions: Vec::new(),
        ion_mz: Vec::new(),
        ion_pred: Vec::new(),
        ion_own: Vec::new(),
        place: None,
        rt_min: f32::NAN,
    }
}

#[test]
fn only_rows_at_reported_q_are_quantified() {
    let mut t = table(&[
        ("AAK", 2, false, 1.0, 1.0),
        ("CCK", 2, true, 1.0, 1.0),
        ("DDK", 2, false, 1.0, 1.0),
    ]);
    t.quant_frag = vec![Some(5.0), Some(6.0), None];
    t.quant_ms1 = vec![Some(50.0), Some(60.0), Some(70.0)];
    t.quant_n_frag = vec![6, 6, 0];
    let c = quant_candidates(&t);
    assert_eq!(c.len(), 2, "decoys are never quantified");
    let cands = vec![
        cand("a", "AAK", false, Some(5.0)),
        cand("b", "BBK", false, Some(6.0)),
        cand("c", "CCK", true, Some(7.0)),
        cand("d", "DDK", false, None),
        cand("e", "EEK", false, Some(9.0)),
        cand("f", "AAK", true, Some(1.0)),
    ];
    let q: std::collections::HashMap<_, _> = [
        psm("a", 0.002),
        psm("b", 0.02),
        psm("c", 0.01),
        psm("d", 0.004),
        psm("f", 0.002),
    ]
    .into_iter()
    .collect();
    let rows: Vec<DiaQuantRow> = reported_rows("run1", &cands, &q, 0.01)
        .into_iter()
        .map(|r| r.row)
        .collect();
    let got: Vec<(&str, bool, Option<f64>)> = rows
        .iter()
        .map(|r| (r.peptide.as_str(), r.transfer, r.quantity))
        .collect();
    assert_eq!(
        got,
        [("AAK", false, Some(5.0)), ("CCK", true, Some(7.0)), ("DDK", false, None)],
        "above q (b) and without a q (e) are out; at equal q the own row wins"
    );
    assert!(rows.iter().all(|r| r.filename == "run1" && r.q_value <= 0.01));
    assert_eq!(rows[1].quantity_ms1, Some(70.0));
}

pub(super) fn qrow(run: &str, pep: &str, v: f64) -> DiaQuantRow {
    DiaQuantRow {
        filename: run.into(),
        peptide: pep.into(),
        charge: 2,
        proteins: "P".into(),
        transfer: false,
        q_value: 0.001,
        quantity: Some(v),
        quantity_frag: Some(v),
        quantity_ms1: None,
        quantity_normalized: None,
    }
}

fn reported(run: &str, pep: &str, ions: &[(f32, f32)]) -> Reported {
    Reported {
        row: qrow(run, pep, -1.0),
        ions: ions.to_vec(),
        own: Vec::new(),
        mix: Vec::new(),
        mz: Vec::new(),
        rt_min: f32::NAN,
    }
}

#[test]
fn runs_ranking_the_fragments_differently_are_rejected() {
    let row = |run: &str, mz: [f64; 2]| {
        let mut r = reported(run, "P", &[(1.0, 0.9), (2.0, 0.9)]);
        r.mz = mz.to_vec();
        r
    };
    let same = [row("A", [300.1, 400.2]), row("B", [300.1, 400.2]), row("C", [f64::NAN; 2])];
    assert!(check_ion_identity(&same).is_ok());
    let swapped = [row("A", [300.1, 400.2]), row("B", [400.2, 300.1])];
    let e = check_ion_identity(&swapped).unwrap_err();
    assert!(e.contains("runs A and B"), "{e}");
}

#[test]
fn study_quantity_sums_the_best_co_eluting_ions_in_every_run() {
    let good = |a: f32| (a, 0.9);
    let mut ions_a: Vec<(f32, f32)> = (0..STUDY_QUANT_IONS).map(|_| good(10.0)).collect();
    ions_a.push((1000.0, 0.1));
    let mut ions_b: Vec<(f32, f32)> = (0..STUDY_QUANT_IONS).map(|_| good(20.0)).collect();
    ions_b.push((5000.0, 0.2));
    ions_b[1] = (0.0, 0.9);
    let mut rows = vec![
        reported("A", "P", &ions_a),
        reported("B", "P", &ions_b),
        reported("B", "Q", &[]),
        reported("A", "Q", &[(0.0, 0.5)]),
    ];
    rows[2].row.quantity_frag = None;
    rows[2].row.quantity = None;
    assert_eq!(study_fragment_quantities(&mut rows), (3, 0));
    let n = STUDY_QUANT_IONS as f64;
    assert_eq!(rows[0].row.quantity_frag, Some(10.0 * n), "the poorly co-eluting ion is left out");
    assert_eq!(rows[1].row.quantity_frag, Some(20.0 * (n - 1.0)), "an ion without area adds 0");
    assert_eq!(rows[0].row.quantity, rows[0].row.quantity_frag);
    assert_eq!(rows[2].row.quantity_frag, None, "a row without ions has no quantity");
    assert_eq!(rows[3].row.quantity_frag, None, "no area in the selected ions");
}

#[test]
fn study_quantity_never_keeps_a_legacy_quantity_beside_the_study_ions() {
    let ions: Vec<(f32, f32)> = (0..12).map(|_| (100.0, 0.9)).collect();
    let mut rows = vec![reported("A", "P", &[]), reported("B", "P", &ions)];
    rows[0].row.quantity_frag = Some(600.0);
    rows[0].row.quantity = Some(600.0);
    study_fragment_quantities(&mut rows);
    assert_eq!(rows[1].row.quantity_frag, Some(100.0 * STUDY_QUANT_IONS as f64));
    assert_eq!(rows[0].row.quantity_frag, None, "a six-ion legacy sum is not comparable");
    assert_eq!(rows[0].row.quantity, None);

    let mut legacy = vec![reported("A", "P", &[]), reported("B", "P", &[])];
    legacy[0].row.quantity_frag = Some(600.0);
    legacy[1].row.quantity_frag = Some(300.0);
    assert_eq!(study_fragment_quantities(&mut legacy), (0, 0));
    assert_eq!(legacy[0].row.quantity_frag, Some(600.0), "a study without ions keeps them");
    assert_eq!(legacy[1].row.quantity_frag, Some(300.0));
}

#[test]
fn a_study_must_not_mix_pass2_schema_versions() {
    let dir = Path::new("qd");
    let v = |list: &[(&'static str, &str)]| -> Vec<(&'static str, String)> {
        list.iter().map(|(s, v)| (*s, v.to_string())).collect()
    };
    assert_eq!(mixed_schema_error(&v(&[("a", "1.3"), ("b", "1.3")]), dir, true), None);
    assert_eq!(mixed_schema_error(&v(&[("a", "1.1"), ("b", "1.1")]), dir, false), None);
    let e = mixed_schema_error(&v(&[("a", "1.3"), ("b", "1.1"), ("c", "1.2")]), dir, true)
        .expect("mixed versions are refused");
    assert!(e.contains("2 of 3 runs below 1.3: b 1.1, c 1.2"), "{e}");
    assert!(e.contains("andes quant extract --quant-dir qd --run <stem>"), "{e}");
    assert!(e.ends_with("b, c"), "{e}");
    let e = mixed_schema_error(&v(&[("a", "1.10"), ("b", "1.9")]), dir, false).unwrap();
    assert!(e.contains("below 1.10: b 1.9") && e.contains("search again"), "{e}");
}

#[test]
fn study_quantity_ranks_ions_mostly_another_precursors_last() {
    let mut ions: Vec<(f32, f32)> = (0..=STUDY_QUANT_IONS).map(|_| (1.0, 0.9)).collect();
    ions[0] = (1000.0, 0.95);
    let mut rows = vec![reported("A", "P", &ions), reported("B", "P", &ions), reported("C", "P", &ions)];
    let mut own = vec![1.0; ions.len()];
    own[0] = 0.2;
    rows[0].own = own.clone();
    own[0] = f32::NAN;
    rows[1].own = own.clone();
    own[0] = 0.9;
    rows[2].own = own;
    assert_eq!(study_fragment_quantities(&mut rows), (3, 1));
    let want = Some(STUDY_QUANT_IONS as f64);
    assert!(rows.iter().all(|r| r.row.quantity_frag == want), "median own share 0.2 < 1/2");

    rows[1].own[0] = 0.6;
    assert_eq!(study_fragment_quantities(&mut rows), (3, 0));
    assert_eq!(rows[0].row.quantity_frag, Some(1000.0 + (STUDY_QUANT_IONS - 1) as f64));
}

#[test]
fn study_quantity_scales_each_ion_by_its_median_mixture_share() {
    let mut ions: Vec<(f32, f32)> = (0..STUDY_QUANT_IONS).map(|_| (1.0, 0.9)).collect();
    ions[0] = (100.0, 0.95);
    let mut rows = vec![reported("A", "P", &ions), reported("B", "P", &ions), reported("C", "P", &ions)];
    let mut mix = vec![f32::NAN; ions.len()];
    mix[0] = 0.5;
    rows[0].mix = mix.clone();
    mix[0] = 0.25;
    rows[1].mix = mix;
    study_fragment_quantities(&mut rows);
    let want = Some(100.0 * 0.5 + (STUDY_QUANT_IONS - 1) as f64);
    assert!(
        rows.iter().all(|r| r.row.quantity_frag == want),
        "median of 0.5, 0.25 and 1 (no fit), the same in every run"
    );
}

#[test]
fn study_quantity_prefers_predicted_order_on_equal_correlation() {
    let ions: Vec<(f32, f32)> = (0..STUDY_QUANT_IONS + 2).map(|j| ((j + 1) as f32, 0.5)).collect();
    let mut rows = vec![reported("A", "P", &ions)];
    study_fragment_quantities(&mut rows);
    let want: f32 = (1..=STUDY_QUANT_IONS).map(|j| j as f32).sum();
    assert_eq!(rows[0].row.quantity_frag, Some(f64::from(want)));
}

fn keys(rows: &[(&str, u8, bool, f32, f32)]) -> RunKeys {
    let t = table(rows);
    RunKeys::new(&Pass2Keys {
        decoy: t.decoy.clone(),
        charge: t.charge.clone(),
        peptide: t.peptide.clone(),
        features: [
            t.feature(LLR).unwrap().to_vec(),
            t.feature(RTSTAR).unwrap().to_vec(),
        ],
    })
}

fn col<'a>(xr: &'a [(String, Vec<f32>)], name: &str) -> &'a [f32] {
    &xr.iter().find(|c| c.0 == name).unwrap().1
}

#[test]
fn cross_run_columns_symmetric_for_decoys() {
    let this = table(&[("PEPTIDEK", 2, false, 10.0, 20.0), ("EPTIPEDK", 2, true, 10.0, 20.0)]);
    let o1 = keys(&[
        ("PEPTIDEK", 2, false, 12.0, 20.5),
        ("EPTIPEDK", 2, true, 3.0, 24.0),
    ]);
    let o2 = keys(&[("PEPTIDEK", 2, true, 50.0, 20.0), ("EPTIPEDK", 2, false, 50.0, 20.0)]);
    let xr = cross_run_columns(&this, &[&o1, &o2]).unwrap();
    assert_eq!(col(&xr, "xr_max"), &[12.0, 3.0]);
    assert_eq!(col(&xr, "xr_n"), &[1.0, 0.0]);
    assert_eq!(col(&xr, "xr_rtd"), &[0.5, 4.0]);
}

#[test]
fn cross_run_fills_absent_runs() {
    let this = table(&[("PEPTIDEK", 2, false, 10.0, 20.0), ("PEPTIDEK", 3, false, 10.0, 20.0)]);
    let o = keys(&[("PEPTIDEK", 3, false, 9.0, 40.0), ("PEPTIDER", 2, false, 9.0, 20.0)]);
    let xr = cross_run_columns(&this, &[&o]).unwrap();
    assert_eq!(col(&xr, "xr_max"), &[ABSENT_LLR, 9.0]);
    assert_eq!(col(&xr, "xr_n"), &[0.0, 1.0]);
    assert_eq!(col(&xr, "xr_rtd"), &[MAX_RTD_MIN, MAX_RTD_MIN]);
    let none = cross_run_columns(&this, &[]).unwrap();
    assert_eq!(col(&none, "xr_max"), &[ABSENT_LLR, ABSENT_LLR]);
    assert_eq!(col(&none, "xr_n"), &[0.0, 0.0]);
    assert_eq!(col(&none, "xr_rtd"), &[MAX_RTD_MIN, MAX_RTD_MIN]);
}

#[test]
fn cross_run_uses_the_first_row_of_a_key_in_another_run() {
    let this = table(&[("PEPTIDEK", 2, false, 10.0, 20.0)]);
    let o = keys(&[
        ("PEPTIDEK", 2, false, 2.0, 21.0),
        ("PEPTIDEK", 2, false, 30.0, 20.0),
    ]);
    let xr = cross_run_columns(&this, &[&o]).unwrap();
    assert_eq!(col(&xr, "xr_max"), &[2.0]);
    assert_eq!(col(&xr, "xr_n"), &[0.0]);
    assert_eq!(col(&xr, "xr_rtd"), &[1.0]);
}

#[test]
fn cross_run_takes_the_best_and_nearest_over_runs() {
    let this = table(&[("PEPTIDEK", 2, false, 10.0, 20.0)]);
    let a = keys(&[("PEPTIDEK", 2, false, 9.0, 23.0)]);
    let b = keys(&[("PEPTIDEK", 2, false, 20.0, 20.25)]);
    let c = keys(&[("PEPTIDEK", 2, false, f32::NAN, 20.0)]);
    let xr = cross_run_columns(&this, &[&a, &b, &c]).unwrap();
    assert_eq!(col(&xr, "xr_max"), &[20.0]);
    assert_eq!(col(&xr, "xr_n"), &[2.0]);
    assert_eq!(col(&xr, "xr_rtd"), &[0.25]);
}

#[test]
fn the_study_seed_replaces_the_searched_one() {
    let mut args = vec!["--seed".to_string(), "7".into(), "--trainFDR".into(), "0.05".into()];
    set_seed(&mut args, 3);
    assert_eq!(args, ["--trainFDR", "0.05", "--seed", "3"]);
    let mut args = vec![
        "--seed=7".to_string(),
        "-F".into(),
        "0.05".into(),
        "-S".into(),
        "9".into(),
    ];
    set_seed(&mut args, 3);
    assert_eq!(args, ["-F", "0.05", "--seed", "3"]);
    let mut args = Vec::new();
    set_seed(&mut args, 42);
    assert_eq!(args, ["--seed", "42"]);
}

#[test]
fn runs_differing_only_in_the_spill_dir_and_budget_share_their_settings() {
    let native = |gb: u64, dir: &str, args: &[&str]| {
        let args: Vec<String> = args.iter().map(|a| a.to_string()).collect();
        encode_rescore(
            &PercolatorBackend::Native {
                memory: output::MemLimit {
                    bytes: gb << 30,
                    spill_dir: PathBuf::from(dir),
                    sizing: output::Sizing::Cap,
                },
            },
            &args,
        )
    };
    let stored = vec![
        ("run01", native(8, "/scratch/job1/run01", &["--trainFDR", "0.05"])),
        ("run02", native(16, "/scratch/job2/run02", &["--trainFDR", "0.05"])),
    ];
    let (b, args) = study_rescore(&stored, Path::new("/finalize/tmp")).unwrap();
    assert_eq!(args, ["--trainFDR", "0.05"]);
    match b {
        PercolatorBackend::Native { memory } => {
            assert_eq!(memory.spill_dir, PathBuf::from("/finalize/tmp"));
            assert_eq!(memory.bytes, 8 << 30);
        }
        other => panic!("expected the native engine, got {}", other.describe()),
    }
    let differ = vec![
        ("run01", native(8, "/a", &["--trainFDR", "0.05"])),
        ("run02", native(8, "/a", &["--trainFDR", "0.01"])),
    ];
    let e = study_rescore(&differ, Path::new(".")).unwrap_err();
    assert!(e.contains("run01") && e.contains("run02"), "{e}");
}

#[test]
fn rescore_settings_round_trip() {
    let args = vec!["--seed".to_string(), "7".into(), "--trainFDR".into(), "0.05".into()];
    let b = PercolatorBackend::Binary(PathBuf::from("/opt/perc/percolator"));
    let (b2, a2) = decode_rescore(&encode_rescore(&b, &args)).unwrap();
    assert_eq!(a2, args);
    assert_eq!(b2.describe(), b.describe());
    let n = PercolatorBackend::Native {
        memory: output::MemLimit {
            bytes: 1 << 33,
            spill_dir: PathBuf::from("/tmp/x"),
            sizing: output::Sizing::Cap,
        },
    };
    let (n2, _) = decode_rescore(&encode_rescore(&n, &[])).unwrap();
    assert_eq!(n2.describe(), n.describe());
    let auto = PercolatorBackend::Native {
        memory: crate::memory::rescore_memory(None, PathBuf::from("/tmp/x")),
    };
    let stored = encode_rescore(&auto, &args);
    assert!(stored.starts_with("native\nauto\n/tmp/x\n"), "{stored:?}");
    match decode_rescore(&stored).unwrap() {
        (PercolatorBackend::Native { memory }, a) => {
            assert!(matches!(memory.sizing, output::Sizing::FitInput { .. }));
            assert_eq!(memory.spill_dir, PathBuf::from("/tmp/x"));
            assert_eq!(a, args);
        }
        (other, _) => panic!("expected the native engine, got {}", other.describe()),
    }
    let (study, _) = study_rescore(&[("run01", stored)], Path::new("/fin")).unwrap();
    match study {
        PercolatorBackend::Native { memory } => {
            assert!(matches!(memory.sizing, output::Sizing::FitInput { .. }));
            assert_eq!(memory.spill_dir, PathBuf::from("/fin"));
        }
        other => panic!("expected the native engine, got {}", other.describe()),
    }
    assert!(decode_rescore("binary").is_err());
}

#[test]
fn interference_removed_precursors_reach_finalize() {
    let dir = tempfile::tempdir().unwrap();
    let path = removed_path(dir.path(), "run01");
    let removed = HashSet::from([
        ("run01.mzML".to_string(), "K.PEPT[+80]K.A".to_string(), 2u8),
        ("run01.mzML".to_string(), "K.PEPTK.A".to_string(), 3u8),
        ("run01.mzML".to_string(), "K.TPEPK.A".to_string(), 3u8),
    ]);
    write_removed(&path, &removed).unwrap();
    assert_eq!(read_removed(&path).unwrap(), removed);
    write_removed(&path, &HashSet::new()).unwrap();
    assert!(!path.exists(), "a run without removals keeps no file");
    assert!(read_removed(&path).unwrap().is_empty());
}
