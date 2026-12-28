use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

fn search(dir: &Path, spectra: &[&Path], database: &Path, extra: &[&str]) -> Output {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_andes"));
    for s in spectra {
        cmd.arg("--spectrum").arg(s);
    }
    cmd.arg("--database")
        .arg(database)
        .arg("--output-pin")
        .arg(dir.join("out.pin"))
        .args(extra)
        .output()
        .expect("run andes")
}

fn stderr_of(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

fn bsa_with_reversed_copy(dir: &Path, decoy_accession: &str) -> PathBuf {
    let text = std::fs::read_to_string(fixture("test-fixtures/BSA.fasta")).expect("read BSA");
    let sequence: String = text.lines().skip(1).map(str::trim).collect();
    let reversed: String = sequence.chars().rev().collect();
    let path = dir.join("with_decoys.fasta");
    std::fs::write(&path, format!("{text}\n>{decoy_accession}\n{reversed}\n")).expect("write");
    path
}

fn edited_orbitrap_mzml(
    dir: &Path,
    name: &str,
    drop: Option<&str>,
    swap: Option<(&str, &str)>,
) -> PathBuf {
    use std::io::Read;
    let gz = std::fs::File::open(fixture("test-fixtures/orbitrap_lumos_120.mzML.gz")).expect("gz");
    let mut xml = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut xml)
        .expect("inflate");
    let mut edited = String::with_capacity(xml.len());
    let mut changed = false;
    for line in xml.lines() {
        if drop.is_some_and(|d| line.contains(d)) {
            changed = true;
            continue;
        }
        match swap {
            Some((from, to)) if line.contains(from) => {
                changed = true;
                edited.push_str(&line.replace(from, to));
            }
            _ => edited.push_str(line),
        }
        edited.push('\n');
    }
    assert!(changed, "the edit changed nothing");
    let path = dir.join(name);
    std::fs::write(&path, edited).expect("write mzML");
    path
}

#[test]
fn database_with_named_decoys_stops_the_search() {
    let dir = tempfile::tempdir().expect("tempdir");
    let fasta = bsa_with_reversed_copy(dir.path(), "rev_sp|P02769|ALBU_BOVIN");
    let spectra = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let out = search(dir.path(), &[&spectra], &fasta, &[]);
    let err = stderr_of(&out);
    assert!(!out.status.success(), "the search ran:\n{err}");
    assert!(
        err.contains("the database already contains decoys"),
        "{err}"
    );
    assert!(err.contains("rev_sp|P02769|ALBU_BOVIN"), "{err}");
}

#[test]
fn database_with_reversed_records_stops_the_search() {
    let dir = tempfile::tempdir().expect("tempdir");
    let fasta = bsa_with_reversed_copy(dir.path(), "zz9|P02769|ALBU_BOVIN");
    let spectra = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let out = search(dir.path(), &[&spectra], &fasta, &[]);
    let err = stderr_of(&out);
    assert!(!out.status.success(), "the search ran:\n{err}");
    assert!(err.contains("exact reverse of another record"), "{err}");
}

#[test]
fn declared_decoys_without_generation_are_accepted() {
    let dir = tempfile::tempdir().expect("tempdir");
    let fasta = bsa_with_reversed_copy(dir.path(), "rev_sp|P02769|ALBU_BOVIN");
    let spectra = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let out = search(
        dir.path(),
        &[&spectra],
        &fasta,
        &["--decoy-prefix", "rev", "--decoy-strategy", "none"],
    );
    let err = stderr_of(&out);
    assert!(out.status.success(), "andes failed:\n{err}");
    assert!(!err.contains("contain decoys"), "{err}");
}

#[test]
fn target_only_database_raises_no_decoy_message() {
    let dir = tempfile::tempdir().expect("tempdir");
    let spectra = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let out = search(
        dir.path(),
        &[&spectra],
        &fixture("test-fixtures/ecoli.fasta"),
        &["--max-spectra", "20"],
    );
    let err = stderr_of(&out);
    assert!(out.status.success(), "andes failed:\n{err}");
    assert!(!err.contains("contain decoys"), "{err}");
}

#[test]
fn inputs_of_different_resolution_classes_stop_the_search() {
    let dir = tempfile::tempdir().expect("tempdir");
    let high = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let low = edited_orbitrap_mzml(
        dir.path(),
        "ion_trap.mzML",
        None,
        Some((
            r#"accession="MS:1000484" value="" name="orbitrap""#,
            r#"accession="MS:1000264" value="" name="ion trap""#,
        )),
    );
    let out = search(
        dir.path(),
        &[&high, &low],
        &fixture("test-fixtures/BSA.fasta"),
        &[],
    );
    let err = stderr_of(&out);
    assert!(!out.status.success(), "the search ran:\n{err}");
    assert!(err.contains("differ in fragment resolution"), "{err}");
    assert!(err.contains("ion_trap.mzML"), "{err}");
}

#[test]
fn inputs_of_the_same_class_are_searched_together() {
    let dir = tempfile::tempdir().expect("tempdir");
    let high = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    let other = dir.path().join("second_run.mzML.gz");
    std::fs::copy(&high, &other).expect("copy the run under another name");
    let out = search(
        dir.path(),
        &[&high, &other],
        &fixture("test-fixtures/BSA.fasta"),
        &[],
    );
    let err = stderr_of(&out);
    assert!(out.status.success(), "andes failed:\n{err}");
    assert!(!err.contains("differs from the first input"), "{err}");
}

#[test]
fn analyzer_is_read_from_an_mzml_without_activation() {
    let dir = tempfile::tempdir().expect("tempdir");
    let mzml = edited_orbitrap_mzml(
        dir.path(),
        "no_activation.mzML",
        Some(r#"accession="MS:1000422""#),
        None,
    );
    let out = search(
        dir.path(),
        &[&mzml],
        &fixture("test-fixtures/BSA.fasta"),
        &[],
    );
    let err = stderr_of(&out);
    assert!(out.status.success(), "andes failed:\n{err}");
    assert!(err.contains("no activation recorded"), "{err}");
    let acquisition = err
        .lines()
        .find(|l| l.contains(" run: acquisition"))
        .unwrap_or_else(|| panic!("no acquisition line:\n{err}"));
    assert!(
        acquisition.contains("high-resolution MS2") && !acquisition.contains("inferred from peaks"),
        "{acquisition}"
    );
    let model = err
        .lines()
        .find(|l| l.contains(" run: model "))
        .unwrap_or_else(|| panic!("no model line:\n{err}"));
    assert!(model.contains("hcd_"), "{model}");
}

#[test]
fn mutate_decoys_need_fully_specific_digestion() {
    let dir = tempfile::tempdir().expect("tempdir");
    let spectra = fixture("test-fixtures/orbitrap_lumos_120.mzML.gz");
    for specificity in ["semi", "non-specific"] {
        let out = search(
            dir.path(),
            &[&spectra],
            &fixture("test-fixtures/BSA.fasta"),
            &[
                "--decoy-strategy",
                "mutate",
                "--enzyme-specificity",
                specificity,
            ],
        );
        let err = stderr_of(&out);
        assert!(!out.status.success(), "{specificity}: andes ran:\n{err}");
        assert!(err.contains("--decoy-strategy mutate"), "{err}");
    }
}

#[test]
fn a_variable_modification_on_the_site_of_the_added_tag_stops_the_search_and_names_the_tag() {
    let dir = tempfile::tempdir().expect("tempdir");
    let spectra = fixture("test-fixtures/tmt10_synthetic.mzML.gz");
    let out = search(
        dir.path(),
        &[&spectra],
        &fixture("test-fixtures/BSA.fasta"),
        &["--tmt", "tmt10", "--variable-mods", "Acetyl (K)"],
    );
    let err = stderr_of(&out);
    assert!(!out.status.success(), "the search ran:\n{err}");
    for part in [
        "TMT6plex (K)",
        "Acetyl (K)",
        "--fixed-mods \"Carbamidomethyl (C), TMT6plex (N-term)\"",
    ] {
        assert!(err.contains(part), "no `{part}`:\n{err}");
    }
}

#[test]
fn two_inputs_of_one_name_stop_before_the_search_and_are_both_named() {
    let dir = tempfile::tempdir().expect("tempdir");
    let inputs = ["first", "second"].map(|folder| {
        let folder = dir.path().join(folder);
        std::fs::create_dir(&folder).expect("folder");
        let path = folder.join("run.mzML.gz");
        std::fs::copy(fixture("test-fixtures/orbitrap_lumos_120.mzML.gz"), &path).expect("copy");
        path
    });
    let database = fixture("test-fixtures/BSA.fasta");
    let out = search(dir.path(), &[&inputs[0], &inputs[1]], &database, &[]);
    let err = stderr_of(&out);
    assert!(!out.status.success(), "the search ran:\n{err}");
    for path in &inputs {
        assert!(err.contains(&path.display().to_string()), "{err}");
    }
    assert!(!err.contains("duplicate PIN SpecId"), "{err}");
}
