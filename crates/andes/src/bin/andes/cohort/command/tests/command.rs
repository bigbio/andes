use super::*;

#[test]
fn csm_rows_are_read_by_header_and_unscored_rows_skipped() {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("A.r1.xl.tsv");
    std::fs::write(
        &p,
        "spectrum\tscan\tspec_id\tscore_source\tclass\tlink\tq_value\tscore\tresidue_pair\tprotein_pair\n\
         A.r1/s1\t1\txl0\tpair\tTT\tinter\t0.01\t12.5\tP1:5 -- P2:9\tP1 -- P2\n\
         A.r1/s2\t2\txl1\tpair\tTD\tintra\tNA\tNA\tP1:5 -- P1:30\tP1 -- P1\n\
         A.r1/s3\t1\txl2\tpair\tDD\thomotypic\t0.5\t3.0\tP3:7 -- P3:7\tP3 -- P3\n",
    )
    .unwrap();
    let mut rows = Vec::new();
    assert_eq!(read_csms(&p, 4, &mut rows).unwrap(), (2, 1));
    assert_eq!(rows[0].run, "A.r1");
    assert_eq!((rows[0].table, rows[0].spec_id.as_str()), (4, "xl0"));
    assert_eq!(
        rows[1].spec_id, "xl2",
        "a second file's spectrum with the same scan number keeps its own key"
    );
    assert_eq!(rows[0].class, xl::decoy::PairClass::TT);
    assert_eq!(rows[1].link, xl::rollup::LinkClass::Homotypic);
    assert!(
        rows.iter().all(|r| r.linker.is_none()),
        "a table without a crosslinker column names no linker"
    );
    let old = t.path().join("B.xl.tsv");
    std::fs::write(&old, "spectrum\tclass\tlink\tscore\n").unwrap();
    assert!(read_csms(&old, 0, &mut rows)
        .unwrap_err()
        .contains("residue_pair"));
}

#[test]
fn a_malformed_score_or_missing_pair_is_an_error() {
    let t = tempfile::tempdir().unwrap();
    let head =
        "spectrum\tscan\tspec_id\tscore_source\tclass\tlink\tscore\tresidue_pair\tprotein_pair\n";
    for (name, row, what) in [
        (
            "a.xl.tsv",
            "s1\t1\txl0\tpair\tTT\tinter\t12x\tP1:5 -- P2:9\tP1 -- P2",
            "row 2: bad score",
        ),
        (
            "b.xl.tsv",
            "s1\t1\txl0\tpair\tTT\tinter\tnan\tP1:5 -- P2:9\tP1 -- P2",
            "bad score",
        ),
        (
            "c.xl.tsv",
            "s1\t1\txl0\tpair\tTT\tinter\t12.5\t\tP1 -- P2",
            "bad residue_pair",
        ),
        (
            "e.xl.tsv",
            "s1\t1\txl0\tpercolator\tTT\tinter\t2.1\tP1:5 -- P2:9\tP1 -- P2",
            "rescored on its own",
        ),
        (
            "d.xl.tsv",
            "s1\t1\txl0\tpair\tTT\tinter\t12.5\tP1:5 -- P2:9",
            "bad protein_pair",
        ),
    ] {
        let p = t.path().join(name);
        std::fs::write(&p, format!("{head}{row}\n")).unwrap();
        let e = read_csms(&p, 0, &mut Vec::new()).unwrap_err();
        assert!(e.contains(what), "{name}: {e}");
    }
}

#[test]
fn a_table_pin_is_its_sibling() {
    let t = tempfile::tempdir().unwrap();
    let table = t.path().join("A.r1.xl.tsv");
    assert_eq!(pin_of(&table), t.path().join("A.r1.xl.pin"));
}

#[test]
fn a_rescored_run_pools_by_its_search_score() {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("A.r1.xl.tsv");
    std::fs::write(
        &p,
        "spectrum\tscan\tspec_id\tscore_source\tsearch_score\tclass\tlink\tscore\tresidue_pair\tprotein_pair\n\
         A.r1/s1\t1\txl0\tpercolator\t12.5\tTT\tinter\t2.1\tP1:5 -- P2:9\tP1 -- P2\n\
         A.r1/s2\t2\txl1\tpair\t3.25\tTT\thomotypic\t3.25\tP3:7 -- P3:7\tP3 -- P3\n",
    )
    .unwrap();
    let mut rows = Vec::new();
    assert_eq!(read_csms(&p, 0, &mut rows).unwrap(), (2, 0));
    assert_eq!((rows[0].score, rows[0].score_source), (12.5, "pair"));
    assert_eq!(rows[1].score, 3.25);
}

/// A `--rescore` search's table in which it wrote `xl0` as `inter_ambiguous` (P4 -- P3) and
/// `xl1` as `inter` (P1 -- P3), and the cohort's output: (spectrum, link, q_value) per row.
fn pooled_near_copy_rows(database: Option<&str>) -> Vec<(String, String, String)> {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("A.r1.xl.tsv");
    std::fs::write(
        &p,
        "spectrum\tscan\tspec_id\tscore_source\tsearch_score\tclass\tlink\tscore\t\
         residue_pair\tprotein_pair\talpha_peptide\talpha_proteins\tbeta_peptide\tbeta_proteins\n\
         A.r1/s1\t1\txl0\tpercolator\t12.5\tTT\tinter_ambiguous\t2.1\tP4:3 -- P3:3\tP4 -- P3\t\
         K.GGGGYYYK.R\tP4\tK.AAAAWWWK.R\tP3\n\
         A.r1/s2\t2\txl1\tpercolator\t11.0\tTT\tinter\t1.9\tP1:3 -- P3:3\tP1 -- P3\t\
         K.TLDEAGHSK.R\tP1\tK.AAAAWWWK.R\tP3\n",
    )
    .unwrap();
    let db = database.map(|fasta| {
        let db = t.path().join("db.fasta");
        std::fs::write(&db, fasta).unwrap();
        db
    });
    let decoys = DecoyRule::new(None, None);
    let out = t.path().join("pooled");
    xl_fdr_tables(
        &[p],
        &out,
        &Projects::new(),
        db.as_deref().map(|d| (d, &decoys)),
        42,
    )
    .unwrap();
    let text = std::fs::read_to_string(t.path().join("pooled.xl.tsv")).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |c: &str| header.iter().position(|h| *h == c).unwrap();
    let (sp, li, q) = (col("spectrum"), col("link"), col("q_value"));
    lines
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[sp].to_string(), f[li].to_string(), f[q].to_string())
        })
        .collect()
}

#[test]
fn without_a_database_a_searchs_inter_ambiguous_row_keeps_its_class_and_no_q_value() {
    let rows = pooled_near_copy_rows(None);
    let row = |s: &str| rows.iter().find(|r| r.0 == s).unwrap();
    assert_eq!(
        (row("A.r1/s1").1.as_str(), row("A.r1/s1").2.as_str()),
        ("inter_ambiguous", "NA"),
        "the search found a near-copy and no decoy estimate controls the row's error, so the \
         cohort must not accept it either"
    );
    assert_eq!(row("A.r1/s2").1, "inter");
    assert_ne!(row("A.r1/s2").2, "NA");
}

#[test]
fn with_a_database_a_searchs_near_copy_split_is_read_back_as_inter_and_redone() {
    let rows = pooled_near_copy_rows(Some(
        ">P1\nMKTLDEAGHSKR\n>P2\nAKTIDEAGNSKR\n>P3\nMKAAAAWWWKR\n>P4\nMKGGGGYYYKR\n",
    ));
    let row = |s: &str| rows.iter().find(|r| r.0 == s).unwrap();
    assert_eq!(
        row("A.r1/s1").1,
        "inter",
        "the database holds no near-copy of its peptides; the cohort's split, not the search's"
    );
    assert_ne!(row("A.r1/s1").2, "NA");
    assert_eq!(
        (row("A.r1/s2").1.as_str(), row("A.r1/s2").2.as_str()),
        ("inter_ambiguous", "NA"),
        "P2 holds a one-substitution copy of TLDEAGHSK"
    );
}

#[test]
fn an_inter_link_with_a_near_copy_in_an_unlisted_protein_is_ambiguous() {
    let t = tempfile::tempdir().unwrap();
    let db = t.path().join("db.fasta");
    std::fs::write(
        &db,
        ">P1\nMKTLDEAGHSKR\n>P2\nAKTIDEAGNSKR\n>P3\nMKAAAAWWWKR\n>P4\nMKGGGGYYYKR\n",
    )
    .unwrap();
    let row = |a: &str, pa: &str, b: &str, pb: &str| CsmRow {
        run: "A.r1".into(),
        table: 0,
        spec_id: "xl1".into(),
        spectrum: "s".into(),
        class: xl::decoy::PairClass::TT,
        link: xl::rollup::LinkClass::Inter,
        score: 1.0,
        score_source: "pair",
        residue_pair: String::new(),
        protein_pair: String::new(),
        peptides: [
            crate::xl::ambiguity::folded(a),
            crate::xl::ambiguity::folded(b),
        ],
        proteins: [vec![pa.to_string()], vec![pb.to_string()]],
        linker: None,
    };
    let mut rows = vec![
        row("K.TLDEAGHSK.R", "P1", "K.AAAAWWWK.R", "P3"),
        row("K.GGGGYYYK.R", "P4", "K.AAAAWWWK.R", "P3"),
    ];
    let n = flag_ambiguous(
        &mut rows,
        |p, cap| crate::xl::ambiguity::near_copies(&db, p, cap, |_| false),
        "db.fasta",
        "cohort",
    )
    .unwrap();
    assert_eq!(n, 1);
    assert_eq!(
        rows[0].link,
        xl::rollup::LinkClass::InterAmbiguous,
        "P2 holds a one-substitution copy"
    );
    assert_eq!(rows[1].link, xl::rollup::LinkClass::Inter);
}

#[test]
fn a_near_copy_in_a_decoy_protein_leaves_an_inter_link_unambiguous() {
    let t = tempfile::tempdir().unwrap();
    let db = t.path().join("db.fasta");
    std::fs::write(
        &db,
        ">P1\nMKTLDEAGHSKR\n>XXX_P2\nAKTIDEAGNSKR\n>P3\nMKAAAAWWWKR\n>P4\nMKGGGGYYYKR\n\
         >P5\nAKGGGGYYWKR\n",
    )
    .unwrap();
    let row = |a: &str, pa: &str| CsmRow {
        run: "A.r1".into(),
        table: 0,
        spec_id: "xl1".into(),
        spectrum: "s".into(),
        class: xl::decoy::PairClass::TT,
        link: xl::rollup::LinkClass::Inter,
        score: 1.0,
        score_source: "pair",
        residue_pair: String::new(),
        protein_pair: String::new(),
        peptides: [
            crate::xl::ambiguity::folded(a),
            crate::xl::ambiguity::folded("K.AAAAWWWK.R"),
        ],
        proteins: [vec![pa.to_string()], vec!["P3".to_string()]],
        linker: None,
    };
    let mut rows = vec![row("K.TLDEAGHSK.R", "P1"), row("K.GGGGYYYK.R", "P4")];
    let n = flag_ambiguous(
        &mut rows,
        |p, cap| {
            crate::xl::ambiguity::near_copies(&db, p, cap, |a| {
                DecoyRule::new(None, None).is_decoy(a)
            })
        },
        "db.fasta",
        "cohort",
    )
    .unwrap();
    assert_eq!(
        (n, rows[0].link, rows[1].link),
        (
            1,
            xl::rollup::LinkClass::Inter,
            xl::rollup::LinkClass::InterAmbiguous
        ),
        "the copy in the decoy XXX_P2 is not counted; the one in the target P5 is"
    );
}

#[test]
fn a_run_takes_its_decoys_from_its_flags_else_the_config_else_the_search_default() {
    let run = |args: &[&str]| cohort::PlannedRun {
        run: "A.r1".into(),
        project: "A".into(),
        sdrf: PathBuf::from("a.sdrf.tsv"),
        file: PathBuf::from("r1.raw"),
        dir: PathBuf::from("runs/A.r1"),
        stage_as: "A.r1.raw".into(),
        kind: cohort::Kind::Xl,
        group: "xl".into(),
        args: args.iter().map(|s| s.to_string()).collect(),
        mods: Default::default(),
        class: Default::default(),
    };
    let mut cfg = RunConfig::default();
    let default = decoys_of(&run(&[]), &cfg);
    assert!(default.is_decoy("XXX_P1") && !default.is_decoy("P1_rev"));
    cfg.decoys.suffix = Some("_rev".into());
    assert!(decoys_of(&run(&[]), &cfg).is_decoy("P1_rev"));
    let flagged = decoys_of(
        &run(&["--decoy-prefix", "DECOY_", "--decoy-suffix", "_r"]),
        &cfg,
    );
    assert!(flagged.is_decoy("DECOY_P1") && flagged.is_decoy("P1_r"));
    assert!(!flagged.is_decoy("XXX_P1") && !flagged.is_decoy("P1_rev"));
}

#[test]
fn staging_replaces_a_link_to_another_file() {
    let t = tempfile::tempdir().unwrap();
    let (a, b, at) = (
        t.path().join("a.raw"),
        t.path().join("b.raw"),
        t.path().join("r.raw"),
    );
    std::fs::write(&a, "a").unwrap();
    std::fs::write(&b, "b").unwrap();
    link(&a, &at).unwrap();
    link(&a, &at).unwrap();
    link(&b, &at).unwrap();
    assert_eq!(std::fs::read_to_string(&at).unwrap(), "b");
}

#[test]
fn the_fingerprint_follows_the_search_settings_but_not_the_cohort_section() {
    let t = tempfile::tempdir().unwrap();
    let file = t.path().join("r1.raw");
    std::fs::write(&file, "spectra").unwrap();
    let config = t.path().join("c.yaml");
    let run = |args: &[&str]| cohort::PlannedRun {
        run: "A.r1".into(),
        project: "A".into(),
        sdrf: t.path().join("a.sdrf.tsv"),
        file: file.clone(),
        dir: t.path().join("runs/A.r1"),
        stage_as: "A.r1.raw".into(),
        kind: cohort::Kind::Xl,
        group: "xl".into(),
        args: args.iter().map(|s| s.to_string()).collect(),
        mods: Default::default(),
        class: Default::default(),
    };
    std::fs::write(&config, "search: {threads: 4}\ncohort: {name: one}\n").unwrap();
    let base = fingerprint(
        &run(&["--xl", "DSSO"]),
        &["--xl".into(), "DSSO".into()],
        &config,
    )
    .unwrap();
    std::fs::write(&config, "search: {threads: 4}\ncohort: {name: two}\n").unwrap();
    assert_eq!(
        fingerprint(
            &run(&["--xl", "DSSO"]),
            &["--xl".into(), "DSSO".into()],
            &config
        )
        .unwrap(),
        base
    );
    assert_ne!(
        fingerprint(
            &run(&["--xl", "DSBU"]),
            &["--xl".into(), "DSBU".into()],
            &config
        )
        .unwrap(),
        base
    );
    std::fs::write(&config, "search: {threads: 8}\ncohort: {name: two}\n").unwrap();
    assert_ne!(
        fingerprint(
            &run(&["--xl", "DSSO"]),
            &["--xl".into(), "DSSO".into()],
            &config
        )
        .unwrap(),
        base
    );
    std::fs::write(&config, "search: {threads: 4}\ncohort: {name: two}\n").unwrap();
    std::fs::write(&file, "other spectra").unwrap();
    assert_ne!(
        fingerprint(
            &run(&["--xl", "DSSO"]),
            &["--xl".into(), "DSSO".into()],
            &config
        )
        .unwrap(),
        base
    );

    std::fs::write(t.path().join("db.fasta"), ">P1\nPEPTIDEK\n").unwrap();
    std::fs::write(&config, "io: {database: db.fasta}\ncohort: {name: two}\n").unwrap();
    let with_db = fingerprint(
        &run(&["--xl", "DSSO"]),
        &["--xl".into(), "DSSO".into()],
        &config,
    )
    .unwrap();
    assert!(with_db.contains("db.fasta"), "{with_db}");
    std::fs::write(t.path().join("db.fasta"), ">P1\nPEPTIDEKR\n").unwrap();
    assert_ne!(
        fingerprint(
            &run(&["--xl", "DSSO"]),
            &["--xl".into(), "DSSO".into()],
            &config
        )
        .unwrap(),
        with_db,
        "a database replaced at the same path"
    );
}

#[test]
fn projects_come_from_the_plan_when_one_is_given() {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("plan.json");
    std::fs::write(
        &p,
        r#"{"runs": [{"run": "A.v1.r1", "project": "A.v1"}, {"run": "r2", "project": "B"}]}"#,
    )
    .unwrap();
    let projects = projects_of_plan(&p).unwrap();
    assert_eq!(project_of("A.v1.r1", &projects), "A.v1");
    assert_eq!(project_of("r2", &projects), "B");
    assert_eq!(project_of("C.r3", &projects), "C");
    std::fs::write(&p, r#"{"runs": [{"run": "x"}]}"#).unwrap();
    assert!(projects_of_plan(&p).is_err());
}

#[test]
fn each_project_share_is_counted_at_the_pooled_cuts() {
    use xl::decoy::PairClass::{DD, TD, TT};
    use xl::rollup::LinkClass::{Homotypic, Intra};
    let row = |run: &str, class, link| CsmRow {
        run: run.to_string(),
        table: 0,
        spec_id: String::new(),
        spectrum: String::new(),
        class,
        link,
        score: 0.0,
        score_source: "pair",
        residue_pair: String::new(),
        protein_pair: String::new(),
        peptides: [Vec::new(), Vec::new()],
        proteins: [Vec::new(), Vec::new()],
        linker: None,
    };
    let csms = vec![
        row("A.r1", TT, Intra),
        row("A.r1", TT, Intra),
        row("A.r2", TD, Intra),
        row("A.r2", TT, Intra),
        row("B.r1", TT, Intra),
        row("B.r1", DD, Intra),
        row("B.r1", TD, Homotypic),
        row("B.r1", TT, Homotypic),
    ];
    let q = vec![
        Some(0.001),
        Some(0.02),
        Some(0.03),
        None,
        Some(0.004),
        Some(0.04),
        Some(0.01),
        Some(0.01),
    ];
    let rows = project_error(&csms, &q, &Projects::new());
    let at = |p: &str, link: &str, cut: f64| {
        rows.iter()
            .find(|r| r.project == p && r.link == link && r.q_cut == cut)
            .map(|r| (r.tt, r.td, r.dd, r.decoy_fdr))
            .unwrap()
    };
    assert_eq!(at("A", "intra", 0.01), (1, 0, 0, 0.0));
    assert_eq!(at("A", "intra", 0.05), (2, 1, 0, 0.5));
    assert_eq!(at("B", "intra", 0.05), (1, 0, 1, 1.0));
    assert_eq!(at("B", "homotypic", 0.01), (1, 1, 0, 1.0));
    assert_eq!(rows.len(), 6);
    assert_eq!(project_of("PXD1.run.with.dots", &Projects::new()), "PXD1");
}

#[test]
fn the_cohort_passes_no_seed_to_the_engine_and_starts_the_members_at_rescore_seed() {
    let t = tempfile::tempdir().unwrap();
    let memory = crate::memory::rescore_memory(Some(1), t.path().to_path_buf());
    let run = cohort_rescore_run(&memory, t.path(), 5);
    assert!(run.extra.iter().all(|a| a != "--seed" && a != "-S"));
    assert_eq!(run.seed, 5);
}

#[test]
fn the_crosslinker_column_names_each_csms_linker() {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("A.r1.xl.tsv");
    std::fs::write(
        &p,
        "spectrum\tspec_id\tscore_source\tclass\tlink\tscore\tcrosslinker\tresidue_pair\tprotein_pair\n\
         A.r1/s1\txl0\tpair\tTT\tinter\t12.5\tBS3\tP1:5 -- P2:9\tP1 -- P2\n\
         A.r1/s2\txl1\tpair\tTD\tintra\t8.0\tBS3-d4\tP1:5 -- P1:30\tP1 -- P1\n",
    )
    .unwrap();
    let mut rows = Vec::new();
    assert_eq!(read_csms(&p, 0, &mut rows).unwrap(), (2, 0));
    assert_eq!(rows[0].linker.as_deref(), Some("BS3"));
    assert_eq!(rows[1].linker.as_deref(), Some("BS3-d4"));
}

#[test]
fn the_cohort_reports_each_named_linker_only_when_two_are_named() {
    use xl::decoy::PairClass::{TD, TT};
    use xl::rollup::LinkClass::Intra;
    let row = |linker: Option<&str>, class, score: f64| CsmRow {
        run: "A.r1".to_string(),
        table: 0,
        spec_id: String::new(),
        spectrum: String::new(),
        class,
        link: Intra,
        score,
        score_source: "pair",
        residue_pair: format!("P1:{score} -- P1:1"),
        protein_pair: "P1 -- P1".to_string(),
        peptides: [Vec::new(), Vec::new()],
        proteins: [Vec::new(), Vec::new()],
        linker: linker.map(str::to_string),
    };
    let levels_of = |csms: &[CsmRow]| {
        let items = csms
            .iter()
            .map(|c| xl::rollup::Item {
                key: c.residue_pair.clone(),
                score: c.score,
                class: c.class,
                link: c.link,
                n_csms: 1,
            })
            .collect();
        let ppi = csms.iter().map(|c| c.protein_pair.clone()).collect();
        crate::xl::fdr::levels_of(items, ppi, (0..csms.len()).collect())
    };
    let one = vec![row(Some("BS3"), TT, 10.0), row(None, TT, 9.0)];
    assert!(cohort_linker_lines(&one, &levels_of(&one)).is_empty());
    let mut two: Vec<CsmRow> = (0..50)
        .map(|k| {
            let linker = if k % 2 == 0 { "BS3" } else { "BS3-d4" };
            row(Some(linker), TT, 100.0 - k as f64)
        })
        .collect();
    two.push(row(None, TT, 1.0));
    two.push(row(Some("BS3"), TD, 0.5));
    let lines = cohort_linker_lines(&two, &levels_of(&two));
    assert_eq!(
        lines,
        vec![
            "CSM BS3: intra q<=5%: TT 25 TD 1 DD 0 (est. FDR 8.0%, 2 of 25); \
             intra q<=1%: TT 0 TD 0 DD 0"
                .to_string(),
            "CSM BS3-d4: intra q<=5%: TT 25 TD 0 DD 0 (est. FDR 8.0%, 2 of 25); \
             intra q<=1%: TT 0 TD 0 DD 0"
                .to_string(),
        ],
        "the unnamed CSM counts towards the pooled q-values but towards no linker"
    );
}

#[test]
fn the_runner_joins_plan_paths_to_the_cohort_root() {
    let run = cohort::PlannedRun {
        run: "A.r1".into(),
        project: "A".into(),
        sdrf: PathBuf::from("a.sdrf.tsv"),
        file: PathBuf::from("r1.raw"),
        dir: PathBuf::from("runs/A.r1"),
        stage_as: "A.r1.raw".into(),
        kind: cohort::Kind::Lfq,
        group: "lfq".into(),
        args: [
            "--lfq",
            "--quant-dir",
            "groups/lfq/quant",
            "--index-cache-dir",
            "/shared/index",
            "--predict",
            "rt,ms2",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect(),
        mods: Default::default(),
        class: Default::default(),
    };
    let r = rooted_run(&run, Path::new("/root"));
    assert_eq!(r.dir, Path::new("/root/runs/A.r1"));
    assert_eq!(
        r.args,
        [
            "--lfq",
            "--quant-dir",
            "/root/groups/lfq/quant",
            "--index-cache-dir",
            "/shared/index",
            "--predict",
            "rt,ms2"
        ]
    );
}

/// A cohort root with one planned run `A.r1`, a config, and a stub for the search program
/// that writes the PIN it is asked for, notes each call in `calls` and exits with `code`.
struct Stub {
    root: tempfile::TempDir,
    config: PathBuf,
    plan: Plan,
}

impl Stub {
    fn new() -> Stub {
        let root = tempfile::tempdir().unwrap();
        let d = root.path();
        std::fs::write(d.join("r1.raw"), "spectra").unwrap();
        let config = d.join("c.yaml");
        std::fs::write(&config, "search: {threads: 4}\ncohort: {name: one}\n").unwrap();
        let run = cohort::PlannedRun {
            run: "A.r1".into(),
            project: "A".into(),
            sdrf: d.join("a.sdrf.tsv"),
            file: d.join("r1.raw"),
            dir: PathBuf::from("runs/A.r1"),
            stage_as: "A.r1.raw".into(),
            kind: cohort::Kind::Tmt,
            group: "tmt".into(),
            args: vec!["--predict".into(), "rt,ms2".into()],
            mods: Default::default(),
            class: Default::default(),
        };
        let plan = Plan {
            cohort: "c".into(),
            output_dir: d.to_path_buf(),
            config: config.clone(),
            runs: vec![run],
            groups: vec![cohort::PlannedGroup {
                name: "tmt".into(),
                kind: cohort::Kind::Tmt,
                stages: cohort::Kind::Tmt.stage_names(cohort::FdrMode::Pooled),
                projects: vec!["A".into()],
                runs: vec!["A.r1".into()],
                dir: PathBuf::from("groups/tmt"),
                inputs: vec![PathBuf::from("runs/A.r1/A.r1.pin")],
            }],
            units: Vec::new(),
            warnings: Vec::new(),
            fdr: Default::default(),
            candidate_fdr: cohort::DEFAULT_CANDIDATE_FDR,
        };
        Stub { root, config, plan }
    }

    fn dir(&self) -> &Path {
        self.root.path()
    }

    fn marker(&self) -> PathBuf {
        self.dir().join(".done/search/A.r1")
    }

    /// A program that writes the PIN and exits with `code`.
    fn program(&self, name: &str, code: i32) -> PathBuf {
        use std::os::unix::fs::PermissionsExt;
        let p = self.dir().join(name);
        let script = format!(
            "#!/bin/sh\necho x >> '{calls}'\npwd > '{cwd}'\nwhile [ $# -gt 0 ]; do\n  \
             if [ \"$1\" = --output-pin ]; then printf 'pin\\n' > \"$2\"; fi\n  shift\ndone\nexit {code}\n",
            calls = self.dir().join("calls").display(),
            cwd = self.dir().join("cwd").display()
        );
        std::fs::write(&p, script).unwrap();
        std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
        p
    }

    fn calls(&self) -> usize {
        std::fs::read_to_string(self.dir().join("calls")).map_or(0, |t| t.lines().count())
    }

    fn search(&self, exe: &Path) -> Result<SearchOutcome, Box<dyn Error>> {
        search_with(
            exe,
            &self.plan,
            &self.plan.runs[0],
            self.dir(),
            &self.config,
            None,
        )
    }
}

#[test]
fn search_writes_marker_last() {
    let s = Stub::new();
    let ok = s.program("ok", 0);
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    assert!(s.dir().join("runs/A.r1/A.r1.pin").exists());
    assert!(s.marker().exists());
    assert!(!s.dir().join(".done/search/A.r1.tmp").exists());

    let s = Stub::new();
    let bad = s.program("bad", 1);
    let e = s.search(&bad).unwrap_err().to_string();
    assert!(e.contains("A.r1"), "{e}");
    assert!(e.contains("runs/A.r1/andes.log"), "{e}");
    assert!(
        s.dir().join("runs/A.r1/A.r1.pin").exists(),
        "the failed search left its partial PIN"
    );
    assert!(!s.marker().exists(), "no marker after a failed search");
    assert!(!s.dir().join(".done/search/A.r1.tmp").exists());
}

#[test]
fn killed_search_is_redone() {
    let s = Stub::new();
    let dir = s.dir().join("runs/A.r1");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("A.r1.pin"), "partial").unwrap();
    let ok = s.program("ok", 0);
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    assert_eq!(s.calls(), 1);
    assert_eq!(
        std::fs::read_to_string(dir.join("A.r1.pin")).unwrap(),
        "pin\n"
    );
    assert!(s.marker().exists());
}

#[test]
fn kept_when_unchanged() {
    let s = Stub::new();
    let ok = s.program("ok", 0);
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Kept);
    assert_eq!(s.calls(), 1, "a kept search does not run the program");
    assert!(s.marker().exists());

    std::fs::write(&s.config, "search: {threads: 8}\ncohort: {name: one}\n").unwrap();
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    assert_eq!(s.calls(), 2, "a changed config searches again");
    assert!(s.marker().exists());
}

#[test]
fn a_plan_without_a_config_needs_the_flag() {
    let s = Stub::new();
    let mut json = serde_json::to_value(&s.plan).unwrap();
    json.as_object_mut().unwrap().remove("config");
    let file = s.dir().join("plan.json");
    std::fs::write(&file, json.to_string()).unwrap();
    let args = |config: Option<PathBuf>, run: &str| CohortSearchArgs {
        plan: file.clone(),
        run: run.into(),
        root: None,
        threads: None,
        config,
        spectrum: None,
        database: None,
    };
    let e = search(args(None, "A.r1")).unwrap_err().to_string();
    assert!(e.contains("--config"), "{e}");
    let e = search(args(Some(s.config.clone()), "B.r9"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("B.r9"), "{e}");
}

#[test]
fn stage_takes_memory_and_threads_from_its_flags() {
    use crate::cohort::units::{Size, Unit, UnitKind};
    use clap::Parser;
    let mut u = Unit {
        id: "rescore:g".into(),
        kind: UnitKind::Rescore,
        group: "g".into(),
        run: None,
        project: None,
        needs: Vec::new(),
        outputs: Vec::new(),
        size: Size {
            threads: 8,
            memory_gb: 32,
        },
        args: Vec::new(),
    };
    with_size(&mut u, None, None);
    assert_eq!((u.size.threads, u.size.memory_gb), (8, 32));
    with_size(&mut u, Some(16), Some(64));
    assert_eq!((u.size.threads, u.size.memory_gb), (16, 64));

    let top = crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "stage",
        "--plan",
        "p.json",
        "--unit",
        "rescore:g",
        "--memory-gb",
        "96",
    ])
    .unwrap();
    let Some(crate::Command::Cohort(crate::cli::CohortCommand::Stage(a))) = top.command else {
        panic!("not a cohort stage");
    };
    assert_eq!(a.memory_gb, Some(96));
    assert!(crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "stage",
        "--plan",
        "p",
        "--unit",
        "u",
        "--memory-gb",
        "0",
    ])
    .is_err());
}

#[test]
fn a_given_spectrum_replaces_the_plan_file_and_the_search_runs_in_the_given_configs_folder() {
    let s = Stub::new();
    let task = s.dir().join("task");
    std::fs::create_dir_all(&task).unwrap();
    std::fs::write(task.join("A.r1.raw"), "staged spectra").unwrap();
    std::os::unix::fs::symlink(&s.config, task.join("cohort.yaml")).unwrap();
    let config = plan_config(
        &s.plan,
        &s.dir().join("plan.json"),
        Some(task.join("cohort.yaml")),
    )
    .unwrap();
    assert_eq!(
        config,
        task.join("cohort.yaml"),
        "a given config keeps its link"
    );
    let run = with_spectrum(&s.plan.runs[0], Some(&task.join("A.r1.raw"))).unwrap();
    assert_eq!(run.file, task.join("A.r1.raw"));
    let ok = s.program("ok", 0);
    let outcome = search_with(&ok, &s.plan, &run, s.dir(), &config, None).unwrap();
    assert_eq!(outcome, SearchOutcome::Searched);
    let staged = s.dir().join("runs/A.r1/A.r1.raw");
    assert_eq!(std::fs::read_link(&staged).unwrap(), task.join("A.r1.raw"));
    let cwd = std::fs::read_to_string(s.dir().join("cwd")).unwrap();
    assert_eq!(
        std::fs::canonicalize(cwd.trim()).unwrap(),
        std::fs::canonicalize(&task).unwrap(),
        "the search runs in the folder of the config it was given"
    );

    let e = with_spectrum(&s.plan.runs[0], Some(&task.join("missing.raw")))
        .unwrap_err()
        .to_string();
    assert!(e.contains("--spectrum") && e.contains("missing.raw"), "{e}");
    assert_eq!(
        with_spectrum(&s.plan.runs[0], None).unwrap().file,
        s.plan.runs[0].file,
        "without --spectrum the plan's file is searched"
    );
}

#[test]
fn stage_and_search_take_a_config_and_search_a_spectrum() {
    use clap::Parser;
    let top = crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "stage",
        "--plan",
        "p.json",
        "--unit",
        "rescore:g",
        "--config",
        "c.yaml",
    ])
    .unwrap();
    let Some(crate::Command::Cohort(crate::cli::CohortCommand::Stage(a))) = top.command else {
        panic!("not a cohort stage");
    };
    assert_eq!(a.config, Some(PathBuf::from("c.yaml")));
    let top = crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "search",
        "--plan",
        "p.json",
        "--run",
        "A.r1",
        "--config",
        "c.yaml",
        "--spectrum",
        "A.r1.raw",
    ])
    .unwrap();
    let Some(crate::Command::Cohort(crate::cli::CohortCommand::Search(a))) = top.command else {
        panic!("not a cohort search");
    };
    assert_eq!(a.spectrum, Some(PathBuf::from("A.r1.raw")));
    assert_eq!(a.config, Some(PathBuf::from("c.yaml")));
}

#[test]
fn a_search_that_runs_again_removes_the_markers_of_what_needs_it() {
    let mut s = Stub::new();
    s.plan.units = cohort::units::units(&s.plan).unwrap();
    let ok = s.program("ok", 0);
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    let stages: Vec<PathBuf> = s
        .plan
        .units
        .iter()
        .filter(|u| u.kind != UnitKind::Search)
        .map(|u| s.dir().join(cohort::units::marker(&u.id)))
        .collect();
    assert_eq!(stages.len(), 2, "rescore and tmt-finalize");
    for m in &stages {
        write_marker(m, "").unwrap();
    }
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Kept);
    assert!(
        stages.iter().all(|m| m.exists()),
        "a kept search removes none"
    );
    std::fs::write(&s.config, "search: {threads: 8}\ncohort: {name: one}\n").unwrap();
    assert_eq!(s.search(&ok).unwrap(), SearchOutcome::Searched);
    for m in &stages {
        assert!(
            !m.exists(),
            "{} is left after the search ran again",
            m.display()
        );
    }
    assert!(s.marker().exists());
}

#[test]
fn stage_and_search_take_a_database_and_stage_takes_an_sdrf_per_project() {
    use clap::Parser;
    let top = crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "stage",
        "--plan",
        "p.json",
        "--unit",
        "tmt-finalize:tmt",
        "--database",
        "db.fasta",
        "--sdrf",
        "A=sdrf/A.sdrf.tsv",
        "--sdrf",
        "B.v2=b=c.tsv",
    ])
    .unwrap();
    let Some(crate::Command::Cohort(crate::cli::CohortCommand::Stage(a))) = top.command else {
        panic!("not a cohort stage");
    };
    assert_eq!(a.database, Some(PathBuf::from("db.fasta")));
    assert_eq!(
        a.sdrf,
        [
            ("A".to_string(), PathBuf::from("sdrf/A.sdrf.tsv")),
            ("B.v2".to_string(), PathBuf::from("b=c.tsv"))
        ]
    );
    for bad in ["A", "=a.tsv", "A=", "a/b=x.tsv", "it's=x.tsv"] {
        assert!(
            crate::TopCli::try_parse_from([
                "andes", "cohort", "stage", "--plan", "p", "--unit", "u", "--sdrf", bad,
            ])
            .is_err(),
            "{bad}"
        );
    }
    let top = crate::TopCli::try_parse_from([
        "andes",
        "cohort",
        "search",
        "--plan",
        "p.json",
        "--run",
        "A.r1",
        "--database",
        "db.fasta",
    ])
    .unwrap();
    let Some(crate::Command::Cohort(crate::cli::CohortCommand::Search(a))) = top.command else {
        panic!("not a cohort search");
    };
    assert_eq!(a.database, Some(PathBuf::from("db.fasta")));
}

#[test]
fn a_given_database_replaces_the_runs_flag() {
    let mut r = Stub::new().plan.runs[0].clone();
    r.args = ["--database", "old.fasta", "--predict", "rt,ms2"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    with_database(&mut r, Path::new("/task/db.fasta"));
    assert_eq!(
        r.args,
        ["--predict", "rt,ms2", "--database", "/task/db.fasta"]
    );
    let e = given_file("--database", Path::new("/no/such/db.fasta")).unwrap_err();
    assert!(e.contains("--database") && e.contains("db.fasta"), "{e}");
    let t = tempfile::tempdir().unwrap();
    let e = given_file("--sdrf", t.path()).unwrap_err();
    assert!(e.contains("--sdrf") && e.contains("not a file"), "{e}");
}

#[test]
fn two_databases_of_equal_size_and_time_are_two_searches() {
    let t = tempfile::tempdir().unwrap();
    let file = t.path().join("r1.raw");
    std::fs::write(&file, "spectra").unwrap();
    let config = t.path().join("c.yaml");
    std::fs::write(&config, "search: {threads: 4}\n").unwrap();
    let (a, b) = (t.path().join("a.fasta"), t.path().join("b.fasta"));
    std::fs::write(&a, ">P1\nPEPTIDEK\n").unwrap();
    std::fs::write(&b, ">P2\nKEDITPEP\n").unwrap();
    let when = std::time::UNIX_EPOCH + std::time::Duration::from_secs(1_700_000_000);
    for p in [&a, &b] {
        std::fs::File::options()
            .write(true)
            .open(p)
            .unwrap()
            .set_modified(when)
            .unwrap();
    }
    let run = |db: &Path| {
        let mut r = cohort::PlannedRun {
            run: "A.r1".into(),
            project: "A".into(),
            sdrf: t.path().join("a.sdrf.tsv"),
            file: file.clone(),
            dir: t.path().join("runs/A.r1"),
            stage_as: "A.r1.raw".into(),
            kind: cohort::Kind::Lfq,
            group: "lfq".into(),
            args: Vec::new(),
            mods: Default::default(),
            class: Default::default(),
        };
        with_database(&mut r, db);
        r
    };
    let print = |db: &Path| {
        let r = run(db);
        fingerprint(&r, &r.args, &config).unwrap()
    };
    assert_ne!(
        print(&a),
        print(&b),
        "another file of the same size and time"
    );
    let link = t.path().join("link.fasta");
    std::os::unix::fs::symlink(&a, &link).unwrap();
    assert_eq!(print(&a), print(&link), "a link to the same file");
}

/// A program that writes the PIN it is asked for and notes its arguments, one line per call,
/// in `<dir>/args`.
fn noting_program(dir: &Path) -> PathBuf {
    use std::os::unix::fs::PermissionsExt;
    let p = dir.join("noting");
    let script = format!(
        "#!/bin/sh\necho \"$@\" >> '{args}'\nwhile [ $# -gt 0 ]; do\n  \
         if [ \"$1\" = --output-pin ]; then printf 'pin\\n' > \"$2\"; fi\n  shift\ndone\nexit 0\n",
        args = dir.join("args").display()
    );
    std::fs::write(&p, script).unwrap();
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    p
}

#[test]
fn a_search_reads_the_given_database_and_a_staged_link_to_the_same_one_is_kept() {
    let s = Stub::new();
    std::fs::write(s.dir().join("db.fasta"), ">P1\nPEPTIDEK\n").unwrap();
    std::fs::write(
        &s.config,
        "io: {database: db.fasta}\nsearch: {threads: 4}\ncohort: {name: one}\n",
    )
    .unwrap();
    let exe = noting_program(s.dir());
    let calls = || {
        std::fs::read_to_string(s.dir().join("args"))
            .unwrap_or_default()
            .lines()
            .map(str::to_string)
            .collect::<Vec<_>>()
    };
    assert_eq!(s.search(&exe).unwrap(), SearchOutcome::Searched);

    let task = s.dir().join("task");
    std::fs::create_dir_all(&task).unwrap();
    std::os::unix::fs::symlink(s.dir().join("db.fasta"), task.join("db.fasta")).unwrap();
    let mut run = s.plan.runs[0].clone();
    with_database(
        &mut run,
        &given_file("--database", &task.join("db.fasta")).unwrap(),
    );
    assert_eq!(
        search_with(&exe, &s.plan, &run, s.dir(), &s.config, None).unwrap(),
        SearchOutcome::Kept,
        "a link to the same database at another path is the same search"
    );
    assert_eq!(calls().len(), 1);

    std::fs::write(task.join("other.fasta"), ">P2\nPEPTIDEKR\n").unwrap();
    let mut run = s.plan.runs[0].clone();
    with_database(
        &mut run,
        &given_file("--database", &task.join("other.fasta")).unwrap(),
    );
    assert_eq!(
        search_with(&exe, &s.plan, &run, s.dir(), &s.config, None).unwrap(),
        SearchOutcome::Searched,
        "another database searches again"
    );
    let last = calls().pop().unwrap();
    let other = task.join("other.fasta").display().to_string();
    assert!(
        last.contains(&format!("--database {other}")),
        "the search reads the given database: {last}"
    );
}

#[test]
fn the_sdrfs_given_replace_the_plans_for_the_group_and_each_project_needs_one() {
    let mut s = Stub::new();
    let task = s.dir().join("task");
    std::fs::create_dir_all(task.join("sdrf")).unwrap();
    let staged = task.join("sdrf/A.sdrf.tsv");
    std::fs::write(&staged, "source name\n").unwrap();
    let before = s.plan.runs[0].sdrf.clone();
    with_sdrfs(&mut s.plan, "tmt", &[]).unwrap();
    assert_eq!(s.plan.runs[0].sdrf, before, "no --sdrf leaves the plan's");

    let e = with_sdrfs(&mut s.plan, "tmt", &[("B".into(), staged.clone())]).unwrap_err();
    assert!(e.contains("project A") && e.contains("--sdrf"), "{e}");
    assert_eq!(s.plan.runs[0].sdrf, before, "an error changes nothing");
    let e = with_sdrfs(
        &mut s.plan,
        "tmt",
        &[("A".into(), staged.clone()), ("A".into(), staged.clone())],
    )
    .unwrap_err();
    assert!(e.contains("twice"), "{e}");
    let e = with_sdrfs(
        &mut s.plan,
        "tmt",
        &[("A".into(), task.join("missing.tsv"))],
    )
    .unwrap_err();
    assert!(e.contains("missing.tsv"), "{e}");

    with_sdrfs(
        &mut s.plan,
        "tmt",
        &[("A".into(), staged.clone()), ("B".into(), staged.clone())],
    )
    .unwrap();
    assert_eq!(s.plan.runs[0].sdrf, staged);
}
