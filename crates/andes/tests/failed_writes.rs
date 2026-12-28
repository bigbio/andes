//! A search whose report cannot be written must fail, not end with success and a warning.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

fn search(dir: &Path, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_andes"))
        .arg("--spectrum")
        .arg(fixture("test-fixtures/mbr_run1.mzML.gz"))
        .arg("--database")
        .arg(fixture("test-fixtures/BSA.fasta"))
        .args(["--threads", "2"])
        .arg("--output-pin")
        .arg(dir.join("run.pin"))
        .args(extra)
        .output()
        .expect("run andes")
}

/// Runs the search with a folder in the place of the output `name`, which no file can replace.
fn fails_without(name: &str, extra: &[&str]) {
    let dir = tempfile::tempdir().expect("tempdir");
    let blocked = dir.path().join(name);
    std::fs::create_dir(&blocked).expect("block the output");
    std::fs::write(blocked.join("keep"), "").expect("fill the folder");
    let out = search(dir.path(), extra);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{name}: the run succeeded:\n{err}");
    assert!(
        err.contains(&format!("cannot write {}", blocked.display())),
        "{name}: the error does not name the file:\n{err}"
    );
}

#[test]
fn the_search_writes_its_reports() {
    let dir = tempfile::tempdir().expect("tempdir");
    let out = search(dir.path(), &["--rescore"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    for name in [
        "run.q0p01.tsv",
        "run.protein_groups.tsv",
        "run.statistics.log",
        "run.statistics.parquet",
    ] {
        assert!(dir.path().join(name).is_file(), "{name} is missing");
    }
}

#[test]
fn a_filtered_table_that_cannot_be_written_fails_the_run() {
    fails_without("run.q0p01.tsv", &["--rescore"]);
}

#[test]
fn a_protein_table_that_cannot_be_written_fails_the_run() {
    fails_without("run.protein_groups.tsv", &["--rescore"]);
}

#[test]
fn a_statistics_file_that_cannot_be_written_fails_the_run() {
    fails_without("run.statistics.log", &["--rescore"]);
    fails_without("run.statistics.parquet", &[]);
}

#[test]
fn an_open_search_table_that_cannot_be_written_fails_the_run() {
    let open = &["--rescore", "--strategy", "open"];
    fails_without("run.open_offsets.parquet", open);
    fails_without("run.open_psms.parquet", open);
}

#[test]
fn a_failed_open_search_report_leaves_no_half() {
    let dir = tempfile::tempdir().expect("tempdir");
    std::fs::create_dir(dir.path().join("run.open_psms.parquet")).expect("block the output");
    let out = search(dir.path(), &["--rescore", "--strategy", "open"]);
    assert!(!out.status.success());
    assert!(!dir.path().join("run.open_offsets.parquet").exists());
    let err = String::from_utf8_lossy(&out.stderr);
    let left = dir.path().join("run.open_psms.parquet");
    assert!(
        err.contains(&format!("cannot remove {}", left.display())),
        "the error does not name what is left:\n{err}"
    );
}

#[test]
fn a_crosslink_statistics_file_that_cannot_be_written_fails_the_run() {
    fails_without("run.statistics.log", &["--xl", "DSSO"]);
}
