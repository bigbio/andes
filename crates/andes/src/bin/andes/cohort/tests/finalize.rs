use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use arrow::util::display::{ArrayFormatter, FormatOptions};
use clap::{Args, FromArgMatches};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

use super::*;
use crate::cohort::tests::tmt_projects;

const DATABASE: &str = ">sp|P1|A\nMAKDEPTIDEKSAMPLEKR\n>sp|P3|C\nGLNWLYKAR\n";
const HEADER: &str = "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n";

/// One run-table row of `run` (a search without rescoring: no per-run q).
fn row(run: &str, scan: i32, peptidoform: &str, sequence: &str, protein: &str) -> output::TmtRow {
    output::TmtRow {
        id: output::QuantId {
            file_idx: 0,
            run: run.into(),
            spec_id: format!("{run}/s_{scan}_{scan}"),
            scan,
            rt_seconds: None,
            sequence: sequence.into(),
            peptidoform: peptidoform.into(),
            modifications: Vec::new(),
            charge: 2,
            proteins: vec![protein.into()],
            is_decoy: false,
            calculated_mz: 500.0,
            observed_mz: 500.0,
            q_value: None,
            pep: None,
            missed_cleavages: None,
            psm_index: 0,
        },
        quant_scan_id: format!("s{scan}"),
        quant_ms_level: 2,
        purity: Some(1.0),
        raw: vec![100.0; 6],
        corrected: vec![100.0; 6],
        sn: None,
        quant_weight: 1.0,
        quant_gate_passed: true,
        interference: None,
        unmixed: None,
        transfer: None,
    }
}

/// A cohort result line of `run`'s scan.
fn psm(run: &str, scan: i32, peptide: &str, protein: &str) -> String {
    format!("{run}/s_{scan}_{scan}\t5\t0.001\t0.001\t{peptide}\t{protein}\n")
}

/// Writes project `p`'s run table, merged SDRF and cohort files, as `prepare` and
/// `cohort fdr` leave them.
fn project(root: &Path, plan: &Plan, p: &str, rows: &[output::TmtRow], targets: &str) {
    let g = &plan.groups[0];
    let tables = root.join(&g.dir).join(p).join("tmt_tables");
    std::fs::create_dir_all(&tables).unwrap();
    let run = &plan.runs.iter().find(|r| r.project == p).unwrap().run;
    output::write_tmt_parquet(
        &tables.join(format!("{run}.tmt.parquet")),
        quant::isobaric::Plex::Tmt6,
        rows,
        false,
        None,
    )
    .unwrap();
    let prefix = root.join(project_prefix(g, p));
    std::fs::copy(root.join(format!("{p}.sdrf.tsv")), tmt::with_suffix(&prefix, ".sdrf.tsv")).unwrap();
    let [t, d] = cohort_files(root, g, p);
    std::fs::write(t, format!("{HEADER}{targets}")).unwrap();
    std::fs::write(d, HEADER).unwrap();
}

fn args(root: &Path, plan: &Plan) -> CohortFinalizeArgs {
    let db = root.join("db.fasta");
    std::fs::write(&db, DATABASE).unwrap();
    let cmd = CohortFinalizeArgs::augment_args(clap::Command::new("finalize").no_binary_name(true));
    let argv: Vec<std::ffi::OsString> = vec![
        "--plan".into(),
        "plan.json".into(),
        "--group".into(),
        plan.groups[0].name.clone().into(),
        "--database".into(),
        db.into_os_string(),
        "--protein-fdr".into(),
        "1".into(),
    ];
    CohortFinalizeArgs::from_arg_matches(&cmd.try_get_matches_from(argv).unwrap()).unwrap()
}

/// The rows of a parquet file as column name to displayed value.
fn rows_of(path: &Path) -> Vec<BTreeMap<String, String>> {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let reader = ParquetRecordBatchReaderBuilder::try_new(file).unwrap().build().unwrap();
    let opts = FormatOptions::default().with_null("");
    let mut out = Vec::new();
    for b in reader {
        let b = b.unwrap();
        let names: Vec<String> = b.schema().fields().iter().map(|f| f.name().clone()).collect();
        let fmts: Vec<ArrayFormatter> =
            b.columns().iter().map(|c| ArrayFormatter::try_new(c.as_ref(), &opts).unwrap()).collect();
        for i in 0..b.num_rows() {
            out.push(names.iter().zip(&fmts).map(|(n, f)| (n.clone(), f.value(i).to_string())).collect());
        }
    }
    out
}

fn qpx(root: &Path, plan: &Plan, p: &str, view: &str) -> PathBuf {
    root.join(&plan.groups[0].dir).join(p).join("qpx").join(view)
}

/// A dataset plan with a global project G (run g1) and a phospho project P (run p1).
fn two_projects() -> (tempfile::TempDir, Plan) {
    let (t, p) = tmt_projects(
        &[
            ("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"]),
            ("P", r#"variable_mods: "Phospho (STY)""#, &["p1.raw"]),
        ],
        "  fdr: dataset\n",
    );
    (t, p.unwrap())
}

fn root_of(t: &tempfile::TempDir) -> PathBuf {
    std::fs::canonicalize(t.path()).unwrap()
}

#[test]
fn one_inference_for_every_project() {
    let (t, plan) = two_projects();
    let root = root_of(&t);
    project(&root, &plan, "G", &[row("g1", 1, "DEPTIDEK", "DEPTIDEK", "sp|P1|A")], &psm("g1", 1, "K.DEPTIDEK.S", "sp|P1|A"));
    project(
        &root,
        &plan,
        "P",
        &[row("p1", 1, "S[UNIMOD:21]AMPLEK", "SAMPLEK", "sp|P1|A")],
        &psm("p1", 1, "K.S+79.96633AMPLEK.R", "sp|P1|A"),
    );
    finalize(&plan, &root, &args(&root, &plan)).unwrap();
    let groups = |p: &str| -> BTreeMap<String, String> {
        rows_of(&qpx(&root, &plan, p, "quantms.pg.parquet"))
            .into_iter()
            .filter(|r| r["is_decoy"] == "false")
            .map(|r| (r["anchor_protein"].clone(), r["global_qvalue"].clone()))
            .collect()
    };
    let (g, p) = (groups("G"), groups("P"));
    assert!(g.contains_key("sp|P1|A"), "{g:?}");
    assert_eq!(g, p);
}

#[test]
fn enriched_project_rows_are_kept() {
    let (t, plan) = two_projects();
    let root = root_of(&t);
    project(&root, &plan, "G", &[row("g1", 1, "DEPTIDEK", "DEPTIDEK", "sp|P1|A")], &psm("g1", 1, "K.DEPTIDEK.S", "sp|P1|A"));
    let targets = psm("p1", 1, "K.S+79.96633AMPLEK.R", "sp|P1|A") + &psm("p1", 2, "-.GLNWLYK.A", "sp|P3|C");
    project(
        &root,
        &plan,
        "P",
        &[row("p1", 1, "S[UNIMOD:21]AMPLEK", "SAMPLEK", "sp|P1|A"), row("p1", 2, "GLNWLYK", "GLNWLYK", "sp|P3|C")],
        &targets,
    );
    finalize(&plan, &root, &args(&root, &plan)).unwrap();
    let features = rows_of(&qpx(&root, &plan, "P", "quantms.feature.parquet"));
    let by_seq: BTreeMap<&str, &BTreeMap<String, String>> =
        features.iter().map(|r| (r["sequence"].as_str(), r)).collect();
    let s = by_seq.get("SAMPLEK").expect("the phospho row is a feature");
    assert_eq!((s["anchor_protein"].as_str(), s["unique"].as_str()), ("sp|P1|A", "false"));
    assert!(!s["pg_global_qvalue"].is_empty(), "grouped through its protein");
    let l = by_seq.get("GLNWLYK").expect("a row of a protein G never saw is kept");
    assert!(l["pg_global_qvalue"].is_empty(), "kept without a group: {l:?}");
}

#[test]
fn empty_project_writes_empty_views() {
    let (t, plan) = two_projects();
    let root = root_of(&t);
    project(&root, &plan, "G", &[row("g1", 1, "DEPTIDEK", "DEPTIDEK", "sp|P1|A")], &psm("g1", 1, "K.DEPTIDEK.S", "sp|P1|A"));
    project(&root, &plan, "P", &[row("p1", 1, "S[UNIMOD:21]AMPLEK", "SAMPLEK", "sp|P1|A")], "");
    finalize(&plan, &root, &args(&root, &plan)).unwrap();
    assert!(rows_of(&qpx(&root, &plan, "P", "quantms.feature.parquet")).is_empty());
    let pg = rows_of(&qpx(&root, &plan, "P", "quantms.pg.parquet"));
    assert!(!pg.is_empty(), "the pg view lists the group's protein groups");
    let featureless = |r: &BTreeMap<String, String>| {
        r["feature_counts"].is_empty() || r["feature_counts"].contains("total_features: 0")
    };
    assert!(pg.iter().all(featureless), "{pg:?}");
}

#[test]
fn the_finalize_config_sets_the_decoy_prefix_below_the_flags() {
    use clap::CommandFactory;
    #[derive(clap::Parser)]
    struct Wrap {
        #[command(subcommand)]
        cmd: crate::cli::CohortCommand,
    }
    let t = tempfile::tempdir().unwrap();
    let config = t.path().join("run.yaml");
    std::fs::write(&config, "decoys:\n  prefix: REV_\n").unwrap();
    let prefix = |extra: &[&str]| {
        let mut argv: Vec<String> = [
            "andes", "finalize", "--plan", "plan.json", "--group", "tmt", "--database",
            "db.fasta", "--config",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        argv.push(config.display().to_string());
        argv.extend(extra.iter().map(|s| s.to_string()));
        let m = Wrap::command().try_get_matches_from(argv).unwrap();
        let cmd = Wrap::from_arg_matches(&m).unwrap().cmd;
        match crate::cohort::command::with_config(cmd, &m).unwrap() {
            crate::cli::CohortCommand::Finalize(a) => a.proteins.db.decoy_prefix,
            _ => unreachable!("finalize was parsed"),
        }
    };
    assert_eq!(prefix(&[]), "REV_");
    assert_eq!(prefix(&["--decoy-prefix", "DEC_"]), "DEC_");
}
