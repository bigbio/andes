//! CID read in the Orbitrap is scored with the HCD model of the Orbitrap, and CID read in the
//! ion trap keeps the CID model: end to end on copies of the Lumos fixture whose activation
//! (and analyser) terms are rewritten, and on the high-resolution MGF fixture, which records
//! no activation, under `--fragmentation cid`.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

const BEAM_TYPE_CID: &str =
    r#"accession="MS:1000422" value="" name="beam-type collision-induced dissociation""#;
const CID: &str = r#"accession="MS:1000133" value="" name="collision-induced dissociation""#;
const ORBITRAP: &str = r#"accession="MS:1000484" value="" name="orbitrap""#;
const LINEAR_ION_TRAP: &str = r#"accession="MS:1000291" value="" name="linear ion trap""#;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

/// Writes the Lumos fixture to `dir/name` with every `(from, to)` term replaced.
fn rewritten_lumos(dir: &Path, name: &str, swaps: &[(&str, &str)]) -> PathBuf {
    let gz = std::fs::File::open(fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")).expect("gz");
    let mut xml = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut xml)
        .expect("inflate");
    for (from, to) in swaps {
        assert!(xml.contains(from), "the fixture has no {from}");
        xml = xml.replace(from, to);
    }
    let path = dir.join(name);
    std::fs::write(&path, xml).expect("write mzML");
    path
}

/// Searches `spectra` with the flags `extra` against the glyco fixture database, the proteins
/// the Lumos sample was paired with in the other tests, and returns the log and the TSV.
fn search(dir: &Path, spectra: &Path, extra: &[&str]) -> (String, String) {
    let tsv = dir.join("out.tsv");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .arg("--spectrum")
        .arg(spectra)
        .arg("--database")
        .arg(fixture("test-fixtures/glyco_fixture.fasta"))
        .arg("--output-pin")
        .arg(dir.join("out.pin"))
        .arg("--output-tsv")
        .arg(&tsv)
        .args(extra)
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(out.status.success(), "andes failed:\n{log}");
    (log, std::fs::read_to_string(&tsv).expect("read TSV"))
}

fn banner_line<'a>(log: &'a str, field: &str) -> &'a str {
    log.lines()
        .find(|l| l.contains(&format!(" run: {field} ")))
        .unwrap_or_else(|| panic!("no {field} line:\n{log}"))
}

fn routing_warnings(log: &str) -> Vec<&str> {
    log.lines()
        .filter(|l| l.contains("WARN") && l.contains("model-routing:"))
        .collect()
}

#[test]
fn cid_read_in_the_orbitrap_takes_the_hcd_orbitrap_model() {
    let dir = tempfile::tempdir().expect("tempdir");
    let mzml = rewritten_lumos(dir.path(), "cid_orbitrap.mzML", &[(BEAM_TYPE_CID, CID)]);
    let (log, tsv) = search(dir.path(), &mzml, &[]);
    let model = banner_line(&log, "model");
    assert!(model.contains("hcd_qexactive_tryp"), "{model}");
    assert!(!log.contains("cid_lowres_tryp"), "{log}");
    let activation = banner_line(&log, "activation");
    assert!(activation.contains("CID [detected]"), "{activation}");
    let instrument = banner_line(&log, "instrument");
    assert!(
        instrument.contains("Orbitrap MS2 [detected] (model trained on Orbitrap)"),
        "{instrument}"
    );
    let warnings = routing_warnings(&log);
    assert_eq!(warnings.len(), 1, "{log}");
    assert!(warnings[0].contains("CID / Orbitrap"), "{}", warnings[0]);

    assert_every_frag_method_is_cid(&tsv);
}

fn assert_every_frag_method_is_cid(tsv: &str) {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().expect("TSV header").split('\t').collect();
    let column = header
        .iter()
        .position(|c| *c == "FragMethod")
        .unwrap_or_else(|| panic!("no FragMethod column: {header:?}"));
    let methods: Vec<&str> = lines.filter_map(|l| l.split('\t').nth(column)).collect();
    assert!(!methods.is_empty(), "no PSM rows:\n{tsv}");
    assert!(methods.iter().all(|m| *m == "CID"), "{methods:?}");
}

#[test]
fn cid_without_a_recorded_activation_reports_the_run_activation() {
    let dir = tempfile::tempdir().expect("tempdir");
    let mgf = fixture("test-fixtures/glyco_fixture.mgf.gz");
    let (log, tsv) = search(dir.path(), &mgf, &["--fragmentation", "cid"]);
    let model = banner_line(&log, "model");
    assert!(model.contains("hcd_qexactive_tryp"), "{model}");
    let activation = banner_line(&log, "activation");
    assert!(activation.contains("CID [--fragmentation]"), "{activation}");
    let instrument = banner_line(&log, "instrument");
    assert!(
        instrument.contains("instrument     : not recorded [inferred from peaks]"),
        "{instrument}"
    );
    assert_every_frag_method_is_cid(&tsv);
}

#[test]
fn cid_read_in_the_ion_trap_keeps_the_cid_model() {
    let dir = tempfile::tempdir().expect("tempdir");
    let mzml = rewritten_lumos(
        dir.path(),
        "cid_ion_trap.mzML",
        &[(BEAM_TYPE_CID, CID), (ORBITRAP, LINEAR_ION_TRAP)],
    );
    let (log, _) = search(dir.path(), &mzml, &[]);
    let model = banner_line(&log, "model");
    assert!(model.contains("cid_lowres_tryp"), "{model}");
    let instrument = banner_line(&log, "instrument");
    assert!(
        instrument.contains("ion trap MS2 [detected] (model trained on ion trap)"),
        "{instrument}"
    );
    assert!(routing_warnings(&log).is_empty(), "{log}");
}
