use super::*;

fn psm(id: &str, q: f64, pep: f64) -> PercolatorPsm {
    PercolatorPsm {
        pooled_q_value: None,
        psm_id: id.to_string(),
        q_value: q,
        pep,
        score: None,
        peptide: "K.AAK.R".to_string(),
        proteins: "P".to_string(),
    }
}

#[test]
fn report_order_is_q_then_pep_then_id_whatever_the_map_order() {
    let rows: Vec<PercolatorPsm> = (0..300)
        .map(|i| {
            psm(
                &format!("run/scan={i}"),
                (i % 3) as f64 * 0.001,
                (i % 5) as f64 * 0.01,
            )
        })
        .collect();
    let sorted_ids = |map: &HashMap<String, PercolatorPsm>| -> Vec<String> {
        let mut v: Vec<&PercolatorPsm> = map.values().collect();
        v.sort_by(|a, b| a.report_cmp(b));
        v.iter().map(|p| p.psm_id.clone()).collect()
    };
    let first: HashMap<String, PercolatorPsm> =
        rows.iter().map(|p| (p.psm_id.clone(), p.clone())).collect();
    let want = sorted_ids(&first);
    for _ in 0..8 {
        let m: HashMap<String, PercolatorPsm> = rows
            .iter()
            .rev()
            .map(|p| (p.psm_id.clone(), p.clone()))
            .collect();
        assert_eq!(sorted_ids(&m), want);
    }
    let by_key: Vec<_> = want.iter().map(|id| &first[id]).collect();
    assert!(by_key.windows(2).all(|w| {
        (w[0].q_value, w[0].pep, w[0].psm_id.as_str())
            < (w[1].q_value, w[1].pep, w[1].psm_id.as_str())
    }));
}

#[test]
fn percolator_gets_the_thread_count_unless_the_user_set_it() {
    let user = vec!["--testFDR".to_string(), "0.05".to_string()];
    assert_eq!(
        percolator_args_with_threads(&user, 16),
        ["--num-threads", "16", "--testFDR", "0.05"]
    );
    let set = vec!["--num-threads".to_string(), "4".to_string()];
    assert_eq!(percolator_args_with_threads(&set, 16), set);
    let set_eq = vec!["--num-threads=4".to_string()];
    assert_eq!(percolator_args_with_threads(&set_eq, 16), set_eq);
    assert_eq!(percolator_args_with_threads(&[], 0), ["--num-threads", "1"]);
}

#[test]
fn percolator_threads_clamped_to_percolator_range() {
    assert_eq!(
        percolator_args_with_threads(&[], 192),
        ["--num-threads", "128"]
    );
    assert_eq!(
        percolator_args_with_threads(&[], 128),
        ["--num-threads", "128"]
    );
    let dir = tempfile::tempdir().unwrap();
    let native = rescore::MemLimit {
        bytes: 1 << 30,
        spill_dir: dir.path().to_path_buf(),
        sizing: rescore::Sizing::Fixed,
    };
    let pin = native_fixture_pin(dir.path());
    let targets =
        run_percolator_pooled(&native, &pin, &percolator_args_with_threads(&[], 500)).unwrap();
    assert!(!targets.is_empty());
}

#[test]
fn parse_pin_header() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                title_100_1\t2.5\t0.001\t0.0005\tR.PEPTIDEK.A\tsp|P1\tsp|P2\n\
                title_101_1\t1.0\t0.02\t0.03\tK.ANOTHERK.R\tsp|P3\n";
    let m = parse_psm_results(text).unwrap();
    assert_eq!(m.len(), 2);
    let a = &m["title_100_1"];
    assert_eq!(a.q_value, 0.001);
    assert_eq!(a.pep, 0.0005);
    assert_eq!(a.peptide, "R.PEPTIDEK.A");
    assert_eq!(a.proteins, "sp|P1;sp|P2");
    assert_eq!(m["title_101_1"].proteins, "sp|P3");
    assert_eq!(a.score, Some(2.5));
    assert_eq!(m["title_101_1"].score, Some(1.0));
}

#[test]
fn reader_splits_lines_as_str_lines() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\r\n\
                a_1_1\t2.5\t0.001\t0.0005\tR.PEPTIDEK.A\tsp|P1\tsp|P2\r\n\
                \r\n\
                b_1_1\t1.0\t0.02\t0.03\tK.ANOTHERK.R";
    let mut r = PsmResultReader::new(text.as_bytes()).unwrap();
    let a = r.next_row().unwrap().unwrap();
    assert_eq!(
        (a.psm_id, a.score, a.peptide),
        ("a_1_1", Some(2.5), "R.PEPTIDEK.A")
    );
    assert_eq!(a.proteins(), "sp|P1;sp|P2");
    assert_eq!(a.run, None);
    let b = r.next_row().unwrap().unwrap();
    assert_eq!((b.psm_id, b.q_value, b.pep), ("b_1_1", 0.02, 0.03));
    assert_eq!(b.proteins(), "");
    assert!(r.next_row().unwrap().is_none());
    let m = parse_psm_results(text).unwrap();
    assert_eq!(m.len(), 2);
    assert_eq!(m["a_1_1"].proteins, "sp|P1;sp|P2");
    assert!(matches!(
        PsmResultReader::new(&b""[..]),
        Err(PercolatorError::MissingColumn { .. })
    ));
}

#[test]
fn score_column_is_optional_and_lenient() {
    let text = "PSMId\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                a_1_1\t0.001\t0.0005\tR.PEPTIDEK.A\tsp|P1\n";
    assert_eq!(parse_psm_results(text).unwrap()["a_1_1"].score, None);
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                a_1_1\tnan\t0.001\t0.0005\tR.PEPTIDEK.A\tsp|P1\n\
                b_1_1\tinf\t0.002\t0.0005\tR.PEPTIDEK.A\tsp|P1\n\
                c_1_1\tx\t0.003\t0.0005\tR.PEPTIDEK.A\tsp|P1\n";
    let m = parse_psm_results(text).unwrap();
    assert_eq!(m.len(), 3);
    assert!(m.values().all(|p| p.score.is_none()));
    assert_eq!(m["a_1_1"].q_value, 0.001);
    let text = "PSMId\tq-value\tposterior_error_prob\tpeptide\tproteinIds\tscore\n\
                a_1_1\t0.001\t0.0005\tR.PEPTIDEK.A\n";
    assert_eq!(parse_psm_results(text).unwrap()["a_1_1"].score, None);
}

#[test]
fn pep_of_one_for_every_accepted_psm_is_degenerate() {
    let map = |rows: &[(f64, f64)]| -> HashMap<String, PercolatorPsm> {
        rows.iter()
            .enumerate()
            .map(|(i, (q, pep))| (format!("r/{i}"), psm(&format!("r/{i}"), *q, *pep)))
            .collect()
    };
    assert!(pep_is_degenerate(&map(&[
        (0.0002, 1.0),
        (0.004, 1.0),
        (0.2, 0.3)
    ])));
    assert!(!pep_is_degenerate(&map(&[(0.0002, 1e-20), (0.004, 1.0)])));
    assert!(!pep_is_degenerate(&map(&[(0.001, 0.0003), (0.3, 1.0)])));
    assert!(!pep_is_degenerate(&map(&[(0.3, 1.0)])));
    assert!(!pep_is_degenerate(&HashMap::new()));
}

#[test]
fn pep_pass_is_static_mix_max_without_tdc() {
    let args = static_pass_args(
        "/p/x.pin".into(),
        "/p/t".into(),
        "/p/d".into(),
        "/p/w".into(),
        &[
            "--num-threads".into(),
            "4".into(),
            "-Y".into(),
            "--post-processing-tdc".into(),
        ],
    );
    assert!(args.windows(2).any(|w| w == ["--init-weights", "/p/w"]));
    assert!(args.contains(&"--static".to_string()));
    assert!(!args
        .iter()
        .any(|a| a == "-Y" || a == "--post-processing-tdc"));
    assert!(args.windows(2).any(|w| w == ["--num-threads", "4"]));
    assert_eq!(args.last().unwrap(), "/p/x.pin");
}

#[test]
fn decoy_results_sit_next_to_the_pin() {
    assert_eq!(
        decoy_results_path(Path::new("/x/run.pin")),
        Path::new("/x/run.percolator.decoy.psms.txt")
    );
}

#[test]
fn parse_leading_filename_column() {
    let text =
        "PSMId\tFileName\tscore\tq-value\tposterior_error_probability\tpeptide\tproteinIds\n\
                sc_5_1\trun.mzML\t9.1\t0.004\t0.002\tK.SAGTPEPK.L\tDECOY_x\n";
    let m = parse_psm_results(text).unwrap();
    let r = &m["sc_5_1"];
    let mut rows = PsmResultReader::new(text.as_bytes()).unwrap();
    assert_eq!(rows.next_row().unwrap().unwrap().run, Some("run.mzML"));
    let lower = text.replacen("FileName", "filename", 1);
    let mut rows = PsmResultReader::new(lower.as_bytes()).unwrap();
    assert_eq!(rows.next_row().unwrap().unwrap().run, Some("run.mzML"));
    assert_eq!(r.q_value, 0.004);
    assert_eq!(r.pep, 0.002);
    assert_eq!(r.peptide, "K.SAGTPEPK.L");
    assert_eq!(r.proteins, "DECOY_x");
}

#[test]
fn clear_stale_removes_prior_outputs() {
    let dir = std::env::temp_dir().join(format!("andes_perc_stale_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = ResultPaths::new(&dir, "x");
    std::fs::write(&out.target, b"stale").unwrap();
    std::fs::write(&out.weights, b"stale").unwrap();
    assert!(out.target.exists());
    out.clear_stale().unwrap();
    assert!(!out.target.exists(), "stale target must be removed");
    assert!(!out.weights.exists(), "stale weights must be removed");
    out.clear_stale().unwrap();
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn parse_errors_on_non_finite_qvalue() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                x_1_1\t2.0\tnan\t0.01\tK.PK.A\tsp|P1\n";
    let err = parse_psm_results(text).unwrap_err();
    assert!(
        matches!(err, PercolatorError::NonFiniteScore { column, .. } if column == "q-value"),
        "got {err:?}"
    );
}

#[test]
fn parse_errors_on_unparseable_pep() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                x_1_1\t2.0\t0.01\tnotanumber\tK.PK.A\tsp|P1\n";
    let err = parse_psm_results(text).unwrap_err();
    assert!(
        matches!(err, PercolatorError::NonFiniteScore { .. }),
        "got {err:?}"
    );
}

#[test]
fn parse_errors_on_short_row() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                x_1_1\t2.0\t0.01\n";
    let err = parse_psm_results(text).unwrap_err();
    assert!(
        matches!(err, PercolatorError::MalformedRow { .. }),
        "got {err:?}"
    );
}

#[test]
fn parse_errors_on_duplicate_psmid() {
    let text = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                dup_1_1\t2.0\t0.01\t0.005\tK.PK.A\tsp|P1\n\
                dup_1_1\t1.0\t0.02\t0.006\tK.QK.A\tsp|P2\n";
    let err = parse_psm_results(text).unwrap_err();
    assert!(
        matches!(err, PercolatorError::DuplicatePsmId { ref psm_id } if psm_id == "dup_1_1"),
        "got {err:?}"
    );
}

#[test]
fn parse_missing_qvalue_column_errors() {
    let text = "PSMId\tscore\tpeptide\tproteinIds\nx_1_1\t2.0\tK.PK.A\tsp|P1\n";
    let err = parse_psm_results(text).unwrap_err();
    match err {
        PercolatorError::MissingColumn { column, .. } => assert_eq!(column, "q-value"),
        other => panic!("expected MissingColumn, got {other:?}"),
    }
}

#[test]
fn native_args_shape() {
    let out = ResultPaths::new(Path::new("/tmp/d"), "x");
    let args = native_args(
        Path::new("/tmp/d/x.pin"),
        &out,
        &["--testFDR".into(), "0.05".into()],
    );
    assert_eq!(args[0], "--seed");
    assert_eq!(args[1], "42");
    assert!(args.contains(&"--only-psms".to_string()));
    assert_eq!(args.iter().filter(|a| *a == "-Y").count(), 1);
    for user in ["-Y", "--post-processing-tdc"] {
        let args = native_args(Path::new("/tmp/d/x.pin"), &out, &[user.into()]);
        assert!(!args.iter().any(|a| a == "-Y" && user != "-Y"));
        assert_eq!(args.iter().filter(|a| *a == user).count(), 1);
    }
    assert_eq!(args.last().unwrap(), "/tmp/d/x.pin");
    let fdr_pos = args.iter().position(|a| a == "--testFDR").unwrap();
    assert!(fdr_pos < args.len() - 1);
    let seeded = native_args(Path::new("/tmp/d/x.pin"), &out, &["--seed".into(), "7".into()]);
    assert_eq!(seeded.iter().filter(|a| *a == "--seed").count(), 1);
    assert!(seeded.windows(2).any(|w| w == ["--seed", "7"]));
    let seeded = static_pass_args(
        "/p/x.pin".into(),
        "/p/t".into(),
        "/p/d".into(),
        "/p/w".into(),
        &["--seed".into(), "7".into()],
    );
    assert_eq!(seeded.iter().filter(|a| *a == "--seed").count(), 1);
    assert!(seeded.windows(2).any(|w| w == ["--seed", "7"]));
}

#[test]
fn unreadable_decoy_file_leaves_the_target_file_pooled() {
    let dir = tempfile::tempdir().unwrap();
    let paths = ResultPaths::new(dir.path(), "s");
    let target = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
                  a\t1.0\t0.01\t0.001\tK.AAK.R\tP\n";
    std::fs::write(&paths.target, target).unwrap();
    std::fs::write(
        &paths.decoy,
        "PSMId\tscore\tpeptide\tproteinIds\nd\t0.1\tK.KAA.R\tXXX_P\n",
    )
    .unwrap();
    let target_q = HashMap::from([("a".to_string(), 0.5)]);
    let decoy_q = HashMap::from([("d".to_string(), 0.5)]);
    assert!(rewrite_result_q_values(&paths, &target_q, &decoy_q, true).is_err());
    assert_eq!(std::fs::read_to_string(&paths.target).unwrap(), target);

    std::fs::write(
        &paths.decoy,
        "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\nd\t0.1\t0.2\t0.9\tK.KAA.R\tXXX_P\n",
    )
    .unwrap();
    rewrite_result_q_values(&paths, &target_q, &decoy_q, true).unwrap();
    for (path, pooled) in [(&paths.target, "0.01"), (&paths.decoy, "0.2")] {
        let text = std::fs::read_to_string(path).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let row: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let col = |name: &str| row[header.iter().position(|c| *c == name).unwrap()];
        assert_eq!(col("q-value").parse::<f64>().unwrap(), 0.5);
        assert_eq!(col(POOLED_Q_COLUMN), pooled);
    }
}

#[test]
fn the_result_files_take_the_q_values_of_the_final_maps() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("s.pin");
    let paths = result_paths(&pin);
    let head = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n";
    std::fs::write(
        &paths.target,
        format!("{head}a\t2\t0.01\t0.001\tK.AAK.R\tP\tQ\n"),
    )
    .unwrap();
    std::fs::write(
        &paths.decoy,
        format!("{head}d\t1\t0.02\t0.9\tK.KAA.R\tXXX_P\n"),
    )
    .unwrap();
    let read = |p: &Path| parse_psm_results(&std::fs::read_to_string(p).unwrap()).unwrap();
    let (mut targets, mut decoys) = (read(&paths.target), read(&paths.decoy));
    targets.get_mut("a").unwrap().q_value = 0.25;
    decoys.get_mut("d").unwrap().q_value = 0.5;
    write_result_q_values(&pin, &targets, &decoys).unwrap();
    assert_eq!(read(&paths.target), targets);
    assert_eq!(read(&paths.decoy), decoys);
}

fn native_fixture_pin(dir: &Path) -> PathBuf {
    let src =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../rescore/tests/data/svm_ref.pin");
    let text = std::fs::read_to_string(src).unwrap();
    let mut lines = text.lines();
    let (id, rest) = lines.next().unwrap().split_once('\t').unwrap();
    let mut out = format!("{id}\t{RUN_COLUMN}\t{rest}\n");
    let rows: Vec<&str> = lines.collect();
    for run in 0..2u64 {
        for line in &rows {
            let c: Vec<&str> = line.split('\t').collect();
            let scan: u64 = c[2].parse().unwrap();
            out.push_str(&format!(
                "r{run}_{}\trun{run}.mzML\t{}\t{}\t{}\n",
                c[0],
                c[1],
                scan + 1000 * run,
                c[3..].join("\t")
            ));
        }
    }
    let pin = dir.join("fixture.pin");
    std::fs::write(&pin, out).unwrap();
    pin
}

#[test]
fn native_backend_runs_main_and_static_passes() {
    let dir = tempfile::tempdir().unwrap();
    let pin = native_fixture_pin(dir.path());
    let backend = rescore::MemLimit {
        bytes: 1 << 30,
        spill_dir: dir.path().to_path_buf(),
        sizing: rescore::Sizing::Fixed,
    };
    assert!(describe_engine(&backend).contains("native"));
    let extra = percolator_args_with_threads(&[], 2);
    let mut targets = run_percolator_pooled(&backend, &pin, &extra).unwrap();
    assert!(targets.values().any(|p| p.q_value < 0.01));
    let summary = apply_group_q(&pin, &mut targets, QGroups::Run)
        .unwrap()
        .unwrap();
    assert!(summary.contains("2 runs)"), "{summary}");
    assert!(!summary.contains("kept the pooled"), "{summary}");
    assert!(targets.values().any(|p| p.pooled_q_value.is_some()));
    let out = result_paths(&pin);
    parse_psm_results(&std::fs::read_to_string(&out.target).unwrap()).unwrap();
    parse_psm_results(&std::fs::read_to_string(&out.decoy).unwrap()).unwrap();
    let (t, d) = score_all_rows(&backend, &pin, &extra).unwrap();
    assert_eq!(t.len() + d.len(), 402);
    let (map, decoys) = run_percolator_with_decoys(&backend, &pin, &extra, QGroups::Run).unwrap();
    assert!(!map.is_empty() && !decoys.is_empty());
}

#[test]
fn missing_pooled_results_leave_the_q_values_pooled() {
    let dir = tempfile::tempdir().unwrap();
    let mut targets = HashMap::new();
    let r = apply_group_q(&dir.path().join("x.pin"), &mut targets, QGroups::Run).unwrap();
    assert!(r.is_none());
    assert!(targets.is_empty());
}

#[test]
fn per_run_q_values_are_target_decoy_competition_within_each_run_on_the_pooled_scores() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let paths = result_paths(&pin);
    let header =
        "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n";
    let row = |id: &str, run: &str, score: f64| {
        format!("{id}\t{run}\t{score}\t0.001\t0.001\tK.AAK.R\tP\n")
    };
    let mut target = header.to_string();
    for (id, run, score) in [
        ("a1", "A", 5.0),
        ("a2", "A", 4.0),
        ("a3", "A", 3.0),
        ("b1", "B", 6.0),
        ("c1", "C", 7.0),
        ("d1", "D", 2.0),
        ("d2", "D", 1.0),
    ] {
        target.push_str(&row(id, run, score));
    }
    let mut decoy = header.to_string();
    decoy.push_str(&row("ad", "A", 2.5));
    decoy.push_str(&row("bd", "B", 1.0));
    std::fs::write(&paths.target, target).unwrap();
    std::fs::write(&paths.decoy, decoy).unwrap();
    let mut targets: HashMap<String, PercolatorPsm> = ["a1", "a2", "a3", "b1", "c1", "d1", "d2"]
        .iter()
        .map(|id| (id.to_string(), psm(id, 0.001, 0.001)))
        .collect();
    let summary = apply_group_q(&pin, &mut targets, QGroups::Run).unwrap().unwrap();
    assert!(summary.contains("4 runs"), "{summary}");
    let q = |id: &str| targets[id].q_value;
    for id in ["a1", "a2", "a3"] {
        assert!((q(id) - 1.0 / 3.0).abs() < 1e-12, "{id}: {}", q(id));
    }
    assert_eq!(q("b1"), 1.0);
    assert_eq!(q("c1"), 1.0);
    assert_eq!(q("d1"), 0.5);
    assert_eq!(q("d2"), 0.5);
    assert!(targets.values().all(|p| p.pooled_q_value == Some(0.001)));
    let decoys = parse_psm_results(&std::fs::read_to_string(&paths.decoy).unwrap()).unwrap();
    assert!((decoys["ad"].q_value - 2.0 / 3.0).abs() < 1e-12);
    assert_eq!(decoys["bd"].q_value, 1.0);
    let written = parse_psm_results(&std::fs::read_to_string(&paths.target).unwrap()).unwrap();
    assert_eq!(written["a1"].score, Some(5.0));
}

/// Results of one run in which Percolator kept `first` PSMs the search ranked first and `lower`
/// ones it ranked second, as (score, is decoy), beside the PIN that holds both ranks.
fn ranked_results(dir: &Path, first: &[(f64, bool)], lower: &[(f64, bool)]) -> PathBuf {
    let pin = dir.join("x.pin");
    let paths = result_paths(&pin);
    let header =
        "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n";
    let mut pin_text = "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tPeptide\tProteins\n".to_string();
    let (mut target, mut decoy) = (header.to_string(), header.to_string());
    let all = first.iter().map(|x| (1, x)).chain(lower.iter().map(|x| (2, x)));
    for (scan, (rank, (score, is_decoy))) in all.enumerate() {
        for r in [1, 2] {
            pin_text.push_str(&format!("A/s_{scan}_{r}_{}\t1\t{scan}\t500.0\t500.0\tA\tK.AAK.R\tP\n", r - 1));
        }
        let out = if *is_decoy { &mut decoy } else { &mut target };
        out.push_str(&format!("A/s_{scan}_{rank}_{}\tA\t{score}\t0.001\t0.001\tK.AAK.R\tP\n", rank - 1));
    }
    std::fs::write(&pin, pin_text).unwrap();
    std::fs::write(&paths.target, target).unwrap();
    std::fs::write(&paths.decoy, decoy).unwrap();
    pin
}

#[test]
fn psms_the_search_ranked_lower_have_their_own_q_values_in_one_run_too() {
    let dir = tempfile::tempdir().unwrap();
    let first: Vec<(f64, bool)> = (0..200).map(|i| (10.0 + i as f64, false)).collect();
    let lower = [(9.0, false), (8.0, false), (7.0, true), (6.0, false)];
    let pin = ranked_results(dir.path(), &first, &lower);
    let read = |p: &Path| parse_psm_results(&std::fs::read_to_string(p).unwrap()).unwrap();
    let mut targets = read(&result_paths(&pin).target);
    let summary = apply_group_q(&pin, &mut targets, QGroups::RunAndRank).unwrap().unwrap();
    assert!(summary.contains("3 target PSMs not ranked first"), "{summary}");
    assert_eq!(targets["A/s_0_1_0"].q_value, 1.0 / 200.0);
    assert_eq!(targets["A/s_200_2_1"].q_value, 0.5);
    assert_eq!(targets["A/s_203_2_1"].q_value, 2.0 / 3.0);
    assert_eq!(read(&result_paths(&pin).target)["A/s_200_2_1"].q_value, 0.5);
    assert_eq!(read(&result_paths(&pin).decoy)["A/s_202_2_1"].q_value, 2.0 / 3.0);
}

#[test]
fn one_run_whose_psms_were_all_ranked_first_keeps_its_result_files() {
    let dir = tempfile::tempdir().unwrap();
    let pin = ranked_results(dir.path(), &[(3.0, false), (2.0, true)], &[]);
    let before = std::fs::read(&result_paths(&pin).target).unwrap();
    let mut targets = HashMap::new();
    assert!(apply_group_q(&pin, &mut targets, QGroups::RunAndRank).unwrap().is_none());
    assert_eq!(std::fs::read(&result_paths(&pin).target).unwrap(), before);
}

#[test]
fn a_psm_is_ranked_among_the_rows_of_its_own_precursor() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let row = |id: &str, scan: u32, mass: &str| format!("{id}\t1\t{scan}\t{mass}\t1.0\tA\tK.AAK.R\tP\n");
    let text = "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tPeptide\tProteins\n".to_string()
        + &row("A/s_1_1_0", 1, "500.0")
        + &row("A/s_1_1_1", 1, "500.0")
        + &row("A/s_1_2_2", 1, "500.0")
        + &row("A/s_1_3_3", 1, "700.0")
        + &row("A/s_7_1", 7, "500.0");
    std::fs::write(&pin, text).unwrap();
    let kept = ["A/s_1_1_1", "A/s_1_2_2", "A/s_1_3_3", "A/s_7_1"].into_iter().collect();
    let lower = rank::lower_ranked(&pin, &kept).unwrap();
    assert_eq!(lower, HashSet::from(["A/s_1_2_2".to_string()]));
    let only_first = ["A/s_1_1_0"].into_iter().collect();
    assert!(rank::lower_ranked(&pin, &only_first).unwrap().is_empty());
}

#[test]
fn the_rank_is_read_after_the_scan_number_when_spectra_share_run_scan_and_mass() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let row = |id: &str| format!("{id}\t1\t100\t500.0\t1.0\tA\tK.AAK.R\tP\n");
    let text = "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tPeptide\tProteins\n".to_string()
        + &row("A/s_100_1")
        + &row("A/t_100_1_0")
        + &row("A/t_100_2_1");
    std::fs::write(&pin, text).unwrap();
    let kept = ["A/s_100_1", "A/t_100_2_1"].into_iter().collect();
    let lower = rank::lower_ranked(&pin, &kept).unwrap();
    assert_eq!(lower, HashSet::from(["A/t_100_2_1".to_string()]));
}

/// Writes results of runs A and B beside a PIN: 200 first-ranked targets in each, one lower-ranked
/// target in each, and a lower-ranked decoy above it in B only.
fn two_ranked_runs(dir: &Path) -> PathBuf {
    let pin = dir.join("x.pin");
    let paths = result_paths(&pin);
    let header = "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n";
    let mut pin_text =
        "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tPeptide\tProteins\n".to_string();
    let (mut target, mut decoy) = (header.to_string(), header.to_string());
    for run in ["A", "B"] {
        let first = (0..200).map(|i| (1, 10.0 + i as f64, false));
        let lower = [(2, 8.0, false), (2, 9.0, true)];
        for (scan, (rank, score, is_decoy)) in first.chain(lower).enumerate() {
            if is_decoy && run == "A" {
                continue;
            }
            for r in [1, 2] {
                pin_text.push_str(&format!(
                    "{run}/s_{scan}_{r}_{}\t1\t{scan}\t500.0\t500.0\t{run}\tK.AAK.R\tP\n",
                    r - 1
                ));
            }
            let out = if is_decoy { &mut decoy } else { &mut target };
            out.push_str(&format!(
                "{run}/s_{scan}_{rank}_{}\t{run}\t{score}\t0.001\t0.001\tK.AAK.R\tP\n",
                rank - 1
            ));
        }
    }
    std::fs::write(&pin, pin_text).unwrap();
    std::fs::write(&paths.target, target).unwrap();
    std::fs::write(&paths.decoy, decoy).unwrap();
    pin
}

#[test]
fn lower_ranked_psms_are_estimated_within_their_own_run() {
    let dir = tempfile::tempdir().unwrap();
    let pin = two_ranked_runs(dir.path());
    let text = std::fs::read_to_string(result_paths(&pin).target).unwrap();
    let mut targets = parse_psm_results(&text).unwrap();
    let summary = apply_group_q(&pin, &mut targets, QGroups::RunAndRank).unwrap().unwrap();
    assert!(summary.contains("2 runs"), "{summary}");
    assert_eq!(targets["A/s_0_1_0"].q_value, 1.0 / 200.0);
    assert_eq!(targets["B/s_0_1_0"].q_value, 1.0 / 200.0);
    assert_eq!(targets["A/s_200_2_1"].q_value, 1.0);
    let decoys = std::fs::read_to_string(result_paths(&pin).decoy).unwrap();
    assert_eq!(parse_psm_results(&decoys).unwrap()["B/s_201_2_1"].q_value, 1.0);
}

#[test]
fn a_pin_without_the_rank_columns_leaves_the_per_run_q_values() {
    let dir = tempfile::tempdir().unwrap();
    let pin = two_ranked_runs(dir.path());
    std::fs::write(&pin, "SpecId\tLabel\nx\t1\n").unwrap();
    let text = std::fs::read_to_string(result_paths(&pin).target).unwrap();
    let mut targets = parse_psm_results(&text).unwrap();
    let summary = apply_group_q(&pin, &mut targets, QGroups::RunAndRank).unwrap().unwrap();
    assert!(!summary.contains("own estimate"), "{summary}");
    assert_eq!(targets["A/s_200_2_1"].q_value, 1.0 / 201.0);
}
