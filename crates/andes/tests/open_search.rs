use std::path::PathBuf;
use std::process::Command;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

fn run(out_dir: &std::path::Path, extra: &[&str]) -> (String, String, String) {
    let tsv = out_dir.join("out.tsv");
    let pin = out_dir.join("out.pin");
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_andes"));
    cmd.args([
        "--spectrum",
        fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")
            .to_str()
            .unwrap(),
        "--database",
        fixture("test-fixtures/glyco_fixture.fasta")
            .to_str()
            .unwrap(),
        "--threads",
        "2",
        "--output-pin",
        pin.to_str().unwrap(),
        "--output-tsv",
        tsv.to_str().unwrap(),
    ]);
    cmd.args(extra);
    let out = cmd.output().expect("run andes");
    assert!(
        out.status.success(),
        "andes failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let tsv_text = std::fs::read_to_string(&tsv).expect("read tsv");
    let pin_text = std::fs::read_to_string(&pin).expect("read pin");
    (
        String::from_utf8_lossy(&out.stderr).to_string(),
        tsv_text,
        pin_text,
    )
}

#[test]
fn open_search_reports_the_offset_inside_the_window() {
    let tmp = tempfile::tempdir().unwrap();
    let (log, tsv, pin) = run(
        tmp.path(),
        &["--strategy", "open", "--open-search-delta=-1..1"],
    );

    assert!(
        log.contains("open-search: mass-offset window -1..+1 Da"),
        "the run line names the window: {log}"
    );
    assert!(
        log.contains("open-search-index:"),
        "the database-wide index is built: {log}"
    );

    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().expect("header").split('\t').collect();
    let delta_col = header
        .iter()
        .position(|c| *c == "DeltaMass")
        .expect("open search appends a DeltaMass column");
    let site_col = header
        .iter()
        .position(|c| *c == "OpenSite")
        .expect("open search appends an OpenSite column");
    let margin_col = header
        .iter()
        .position(|c| *c == "OpenLocMargin")
        .expect("open search appends an OpenLocMargin column");

    let mut rows = 0usize;
    let mut localized = 0usize;
    for line in lines.filter(|l| !l.is_empty()) {
        let fields: Vec<&str> = line.split('\t').collect();
        let delta: f64 = fields[delta_col].parse().expect("numeric DeltaMass");
        assert!(
            delta.abs() <= 1.12,
            "offset {delta} outside the requested -1..1 window (+ refinement)"
        );
        let site: u16 = fields[site_col].parse().expect("integer OpenSite");
        let margin: f64 = fields[margin_col].parse().expect("numeric OpenLocMargin");
        if site != 0 {
            assert!((1..=60).contains(&site), "site {site} out of range");
            assert!(margin >= 0.02, "called site with margin {margin}");
            localized += 1;
        }
        rows += 1;
    }
    assert!(rows > 0, "the open search found no PSM at all");
    assert!(localized > 0, "no PSM localised its offset");

    let pin_header: Vec<&str> = pin
        .lines()
        .next()
        .expect("pin header")
        .split('\t')
        .collect();
    for name in [
        "DeltaMass",
        "AbsDeltaMass",
        "OpenSite",
        "OpenLocScore",
        "OpenLocMargin",
    ] {
        assert!(
            pin_header.contains(&name),
            "open search appends the {name} PIN feature"
        );
    }
}

#[test]
fn open_search_ignores_variable_mods_with_warnings() {
    let tmp = tempfile::tempdir().unwrap();
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &[
            "--strategy",
            "open",
            "--open-search-delta=-1..1",
            "--variable-mods",
            "Oxidation (M)",
            "--max-mods",
            "1",
        ],
    );
    assert!(
        log.contains("--variable-mods is ignored under --strategy open"),
        "the ignored variable mods are named: {log}"
    );
    assert!(
        log.contains("--max-mods is ignored under --strategy open"),
        "the ignored max mods are named: {log}"
    );
    assert!(
        log.contains("run: variable mods  : none"),
        "the open search resolves no variable mods: {log}"
    );
}

#[test]
fn narrow_search_keeps_its_tsv_schema() {
    let tmp = tempfile::tempdir().unwrap();
    let (_log, tsv, pin) = run(tmp.path(), &[]);
    let header = tsv.lines().next().expect("header");
    assert!(
        !header.split('\t').any(|c| c == "DeltaMass"),
        "the narrow search must not add the open-search column"
    );
    let pin_header = pin.lines().next().expect("pin header");
    assert!(
        !pin_header.split('\t').any(|c| c == "DeltaMass"),
        "the narrow PIN must not add the open-search features"
    );
}

/// A strategy file with `stages`, written in `dir`.
fn strategy_file(dir: &std::path::Path, stages: &str) -> String {
    let path = dir.join("strategy.yaml");
    std::fs::write(&path, format!("strategy:\n  stages: {stages}\n")).unwrap();
    path.to_str().unwrap().to_string()
}

#[test]
fn tune_runs_and_keeps_the_open_search_window() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(tmp.path(), "[tune, open]");
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &["--strategy", &strategy, "--strategy-sample", "60"],
    );
    assert!(log.contains("strategy: chosen"), "the grid runs: {log}");
    assert!(
        log.contains("chosen --precursor-tol resolved"),
        "the offset window is not searched: {log}"
    );
    assert!(
        log.contains("mass-offset window -100..+300"),
        "the window survives: {log}"
    );
    assert!(
        !log.contains("arm setup"),
        "no arms without widen stages: {log}"
    );
}

#[test]
fn open_with_chemistry_runs_with_one_warning() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(tmp.path(), "[open, chemistry]");
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &["--strategy", &strategy, "--open-search-delta=-1..1"],
    );
    assert_eq!(
        log.matches("a combination that is not validated").count(),
        1,
        "one warning: {log}"
    );
    assert!(
        log.contains("open and chemistry"),
        "the risk is named: {log}"
    );
}

/// Rows of `pin` whose `IsRefinement` feature is 1.
fn chemistry_rows(pin: &std::path::Path) -> usize {
    let text = std::fs::read_to_string(pin).expect("read pin");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("pin header").split('\t').collect();
    let col = header
        .iter()
        .position(|c| *c == "IsRefinement")
        .expect("a chemistry stage writes the IsRefinement feature");
    lines
        .filter(|l| l.split('\t').nth(col) == Some("1"))
        .count()
}

#[test]
fn open_with_chemistry_searches_the_chemistry_stage_closed() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(tmp.path(), "[open, chemistry]");
    let pin = tmp.path().join("out.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/astral_pxd070049_slice.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/ecoli.fasta").to_str().unwrap(),
            "--threads",
            "2",
            "--predict",
            "none",
            "--psm-fdr",
            "1.0",
            "--strategy",
            &strategy,
            "--output-pin",
            pin.to_str().unwrap(),
        ])
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "andes failed: {log}");
    assert!(
        log.contains("chemistry: Starting PTM-refinement search"),
        "the chemistry stage runs: {log}"
    );
    assert!(
        log.matches("open-search-index:").count() == 1,
        "only the open stage builds an open-search index: {log}"
    );
    assert!(
        chemistry_rows(&pin) > 0,
        "the chemistry stage after an open stage writes no row: {log}"
    );
}

#[test]
fn widen_stages_are_searched_and_combined() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(
        tmp.path(),
        "[main, {kind: widen, name: semi, digestion: {termini: 1, min_length: 6}}]",
    );
    let pin = tmp.path().join("run.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/test.mgf.gz").to_str().unwrap(),
            "--database",
            fixture("test-fixtures/ecoli.fasta").to_str().unwrap(),
            "--fragmentation",
            "HCD",
            "--fragment-tol-ppm",
            "20",
            "--predict",
            "none",
            "--max-missed-cleavages",
            "1",
            "--threads",
            "2",
            "--strategy",
            &strategy,
        ])
        .arg("--output-pin")
        .arg(&pin)
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed: {log}");
    assert!(
        tmp.path().join("run.semi.pin").exists(),
        "the stage PIN: {log}"
    );
    let combined = std::fs::read_to_string(tmp.path().join("run.strategy.tsv")).unwrap();
    let mut lines = combined.lines();
    assert!(
        lines.next().unwrap().starts_with("#psm-fdr\t"),
        "{combined}"
    );
    assert!(
        lines
            .next()
            .unwrap()
            .starts_with("PSMId\tStage\tLabel\tConflict\tstage-q-value\tq-value"),
        "{combined}"
    );
    assert!(
        combined
            .lines()
            .skip(2)
            .any(|l| l.split('\t').nth(1) == Some("semi")),
        "a scan the semi stage wins: {combined}"
    );
    assert!(
        log.contains("wrote the combined PSMs of 2 stages"),
        "the stages are combined: {log}"
    );
    assert!(log.contains("vs main"), "the stage table is printed: {log}");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args(["strategy", "explain"])
        .arg(tmp.path().join("run.strategy.tsv"))
        .output()
        .expect("run andes strategy explain");
    let explained = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{explained}");
    assert!(
        explained.contains("main")
            && explained.contains("semi")
            && explained.contains("no tune stage"),
        "{explained}"
    );
}

#[test]
fn strategy_suggest_writes_a_replayable_file_without_the_search() {
    let tmp = tempfile::tempdir().unwrap();
    let file = tmp.path().join("suggested.yaml");
    let pin = tmp.path().join("never.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args(["strategy", "suggest", "-o"])
        .arg(&file)
        .args([
            "--",
            "--spectrum",
            fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/glyco_fixture.fasta")
                .to_str()
                .unwrap(),
            "--threads",
            "2",
            "--strategy-sample",
            "60",
            "--output-pin",
            pin.to_str().unwrap(),
        ])
        .output()
        .expect("run andes strategy suggest");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "{log}");
    assert!(
        log.contains("strategy: chosen"),
        "the tune stage runs: {log}"
    );
    assert!(!pin.exists(), "no search: {log}");
    let text = std::fs::read_to_string(&file).unwrap();
    assert!(
        text.contains("search:") && text.contains("strategy:") && text.contains("    - main"),
        "{text}"
    );
    let (_log, _tsv, replayed) = run(tmp.path(), &["--config", file.to_str().unwrap()]);
    assert!(
        replayed.starts_with("SpecId\t"),
        "the file is a config the search reads"
    );
}

#[test]
fn a_widen_stage_that_cannot_be_rescored_is_left_out() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(
        tmp.path(),
        "[main, {kind: widen, name: empty, precursor_tol: 0.000001ppm}, \
         {kind: widen, name: semi, digestion: {termini: 1, min_length: 6}}]",
    );
    let pin = tmp.path().join("run.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/test.mgf.gz").to_str().unwrap(),
            "--database",
            fixture("test-fixtures/ecoli.fasta").to_str().unwrap(),
            "--fragmentation",
            "HCD",
            "--fragment-tol-ppm",
            "20",
            "--predict",
            "none",
            "--max-missed-cleavages",
            "1",
            "--threads",
            "2",
            "--strategy",
            &strategy,
        ])
        .arg("--output-pin")
        .arg(&pin)
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "the run goes on: {log}");
    assert!(log.contains("stage empty is left out"), "{log}");
    assert!(
        log.contains("wrote the combined PSMs of 2 stages"),
        "main and semi are combined: {log}"
    );
}

#[test]
fn an_open_stage_after_main_is_combined_per_precursor() {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = strategy_file(tmp.path(), "[main, open]");
    let pin = tmp.path().join("run.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/test.mgf.gz").to_str().unwrap(),
            "--database",
            fixture("test-fixtures/ecoli.fasta").to_str().unwrap(),
            "--fragmentation",
            "HCD",
            "--fragment-tol-ppm",
            "20",
            "--predict",
            "none",
            "--max-missed-cleavages",
            "1",
            "--threads",
            "2",
            "--open-search-delta=-1..100",
            "--strategy",
            &strategy,
        ])
        .arg("--output-pin")
        .arg(&pin)
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed: {log}");
    assert!(log.contains("open after main"), "the risk is named: {log}");
    assert!(
        tmp.path().join("run.open.pin").exists(),
        "the open stage PIN: {log}"
    );
    assert!(log.contains("mass-offset groups"), "{log}");
    assert!(
        log.contains("wrote the combined PSMs of 2 stages"),
        "main and open are combined: {log}"
    );
}

#[test]
fn advanced_grids_the_narrow_search() {
    let tmp = tempfile::tempdir().unwrap();
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &["--strategy", "advanced", "--strategy-sample", "60"],
    );
    assert!(
        log.contains("strategy: chosen --precursor-tol"),
        "the grid picks a tolerance: {log}"
    );
    assert!(log.contains("stage"), "the grid table is printed: {log}");
}

#[test]
fn advanced_leaves_other_files_in_the_output_dir() {
    let tmp = tempfile::tempdir().unwrap();
    let own = tmp.path().join("strategy");
    std::fs::create_dir_all(&own).unwrap();
    std::fs::write(own.join("keep.txt"), "unrelated").unwrap();
    std::fs::write(tmp.path().join("keep.txt"), "unrelated").unwrap();
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &["--strategy", "advanced", "--strategy-sample", "60"],
    );
    assert!(log.contains("strategy: chosen"), "the grid runs: {log}");
    assert_eq!(
        std::fs::read_to_string(own.join("keep.txt")).unwrap(),
        "unrelated"
    );
    assert_eq!(
        std::fs::read_to_string(tmp.path().join("keep.txt")).unwrap(),
        "unrelated"
    );
    let left: Vec<_> = std::fs::read_dir(tmp.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with("andes-strategy-"))
        .collect();
    assert!(
        left.is_empty(),
        "the run removes its own directory: {left:?}"
    );
}

#[test]
fn open_search_rejects_incompatible_flags() {
    let tmp = tempfile::tempdir().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/glyco_fixture.fasta")
                .to_str()
                .unwrap(),
            "--strategy",
            "open",
            "--isotope-error",
            "-1..2",
            "--output-pin",
            tmp.path().join("x.pin").to_str().unwrap(),
        ])
        .output()
        .expect("run andes");
    assert!(
        !out.status.success(),
        "an explicit isotope range is refused"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("chooses the isotope offset"),
        "the message explains why: {err}"
    );
}

#[test]
fn open_search_fdr_offset_needs_open_search() {
    let tmp = tempfile::tempdir().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/glyco_fixture.fasta")
                .to_str()
                .unwrap(),
            "--open-search-fdr",
            "offset",
            "--output-pin",
            tmp.path().join("x.pin").to_str().unwrap(),
        ])
        .output()
        .expect("run andes");
    assert!(!out.status.success(), "the flag needs --strategy open");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("--open-search-fdr offset needs --strategy open"),
        "the message names both flags: {err}"
    );
}

#[test]
fn open_search_fdr_offset_needs_rescore() {
    let tmp = tempfile::tempdir().unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/glyco_fixture.fasta")
                .to_str()
                .unwrap(),
            "--strategy",
            "open",
            "--open-search-fdr",
            "offset",
            "--output-pin",
            tmp.path().join("x.pin").to_str().unwrap(),
        ])
        .output()
        .expect("run andes");
    assert!(!out.status.success(), "the flag needs --rescore");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("--open-search-fdr offset needs --rescore"),
        "the message names both flags: {err}"
    );
}

#[test]
fn open_search_fdr_offset_runs_and_reports_its_groups() {
    let tmp = tempfile::tempdir().unwrap();
    let (log, _tsv, _pin) = run(
        tmp.path(),
        &[
            "--strategy",
            "open",
            "--open-search-delta=-1..1",
            "--rescore",
            "--open-search-fdr",
            "offset",
        ],
    );
    assert!(
        log.contains("FDR within each offset group"),
        "the run reports the grouped FDR: {log}"
    );
}
