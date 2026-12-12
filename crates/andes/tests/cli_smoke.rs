use std::path::PathBuf;
use std::process::Command;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

fn base_cmd(spectrum: &str, database: &str, pin: &std::path::Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_andes"));
    cmd.arg("--spectrum")
        .arg(fixture(spectrum))
        .arg("--database")
        .arg(fixture(database))
        .arg("--output-pin")
        .arg(pin);
    cmd
}

#[test]
fn cli_runs_end_to_end_on_bsa_test_mgf() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("rust.pin");
    let tsv_path = dir.path().join("rust.tsv");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--output-tsv")
    .arg(&tsv_path)
    .arg("--decoy-prefix")
    .arg("XXX_")
    .status()
    .expect("run andes");

    assert!(status.success(), "andes exit code: {status}");
    assert!(pin_path.exists(), "PIN output not written");
    assert!(tsv_path.exists(), "TSV output not written");

    let pin_content = std::fs::read_to_string(&pin_path).unwrap();
    assert!(
        pin_content.lines().count() > 1,
        "PIN should have header + at least 1 row"
    );
    let pin_header = pin_content.lines().next().unwrap();
    assert!(
        pin_header.starts_with("SpecId\tLabel\tScanNr"),
        "unexpected PIN header: {pin_header}"
    );

    let pin_has_bsa_accession = pin_content
        .lines()
        .skip(1)
        .any(|line| line.contains("P02769"));
    assert!(
        pin_has_bsa_accession,
        "PIN should contain at least one row with BSA accession 'P02769' \
         in the Proteins column (got PROT_N placeholder instead?)"
    );

    let tsv_content = std::fs::read_to_string(&tsv_path).unwrap();
    assert!(
        tsv_content.lines().count() > 1,
        "TSV should have header + at least 1 row"
    );
    let tsv_header = tsv_content.lines().next().unwrap();
    assert!(
        tsv_header.starts_with("#SpecFile\tSpecID\tScanNum"),
        "unexpected TSV header: {tsv_header}"
    );

    let tsv_has_bsa_accession = tsv_content
        .lines()
        .skip(1)
        .any(|line| line.contains("P02769"));
    assert!(
        tsv_has_bsa_accession,
        "TSV should contain at least one row with BSA accession 'P02769' \
         in the Protein column (got PROT_N placeholder instead?)"
    );
}

#[test]
fn fdr_without_a_rescorer_warns_and_writes_no_filtered_tsv() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let out = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--psm-fdr")
    .arg("0.01")
    .output()
    .expect("run andes");

    assert!(out.status.success(), "--psm-fdr alone should still exit 0");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("--psm-fdr") && stderr.contains("--rescore"),
        "expected a warning naming --psm-fdr and --rescore; stderr was:\n{stderr}"
    );
    let stray: Vec<_> = std::fs::read_dir(dir.path())
        .expect("read tempdir")
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains(".q0") || n.contains(".q1"))
        .collect();
    assert!(
        stray.is_empty(),
        "no filtered q-value TSV should be written without a rescorer, found: {stray:?}"
    );
}

#[test]
fn cli_accepts_max_missed_cleavages_flag() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--max-missed-cleavages")
    .arg("2")
    .status()
    .expect("run andes");

    assert!(
        status.success(),
        "--max-missed-cleavages 2 should exit 0, got: {status}"
    );
}

#[test]
fn cli_accepts_min_peaks_flag() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--min-peaks")
    .arg("5")
    .status()
    .expect("run andes");

    assert!(
        status.success(),
        "--min-peaks 5 should exit 0, got: {status}"
    );
}

#[test]
fn cli_accepts_min_length_max_length_flags() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--min-length")
    .arg("7")
    .arg("--max-length")
    .arg("35")
    .status()
    .expect("run andes");

    assert!(
        status.success(),
        "--min-length 7 --max-length 35 should exit 0, got: {status}"
    );
}

#[test]
fn cli_accepts_mod_fragmentation_protocol_flags() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--fixed-mods")
    .arg("TMT6plex (K), TMT6plex (N-term), Carbamidomethyl (C)")
    .arg("--variable-mods")
    .arg("Oxidation (M)")
    .arg("--max-mods")
    .arg("2")
    .arg("--fragmentation")
    .arg("HCD")
    .arg("--protocol")
    .arg("TMT")
    .arg("--precursor-tol")
    .arg("100ppm")
    .status()
    .expect("run andes with TMT flags");

    assert!(
        status.success(),
        "andes should exit 0 with the TMT modification lists and flags, got: {status}"
    );
    assert!(pin_path.exists(), "PIN output should still be written");
}

#[test]
fn cli_rejects_invalid_protocol_index() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--protocol")
    .arg("42")
    .status()
    .expect("run andes with bad protocol");

    assert!(!status.success(), "out-of-range --protocol must fail");
}

#[test]
fn cli_runs_end_to_end_on_tiny_mzml() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("mzml_out.pin");

    let status = base_cmd(
        "test-fixtures/tiny.pwiz.mzML",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--min-peaks")
    .arg("1")
    .status()
    .expect("run andes on mzML");

    assert!(
        status.success(),
        "andes should exit 0 on mzML input, got: {status}"
    );
    assert!(
        pin_path.exists(),
        "PIN output should be written for mzML input"
    );

    let pin_content = std::fs::read_to_string(&pin_path).unwrap();
    let first_line = pin_content.lines().next().unwrap_or("");
    assert!(
        first_line.starts_with("SpecId\tLabel\tScanNr"),
        "PIN header should be present for mzML output; got: {first_line}"
    );
}

#[test]
fn bench_mode_max_spectra_produces_nonempty_pin() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("bench.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--max-spectra")
    .arg("100")
    .status()
    .expect("run andes bench mode");

    assert!(status.success(), "bench mode should exit 0, got: {status}");
    assert!(pin_path.exists(), "PIN should be written in bench mode");

    let content = std::fs::read_to_string(&pin_path).unwrap();
    assert!(
        content.lines().count() > 1,
        "bench mode with --max-spectra 100 should produce header + data rows"
    );
}

#[test]
fn cli_rejects_inverted_charge_range() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--charge")
    .arg("4..2")
    .status()
    .expect("run andes with inverted charge range");

    assert!(!status.success(), "inverted charge range must fail");
}

#[test]
fn cli_rejects_inverted_isotope_error_range() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--isotope-error")
    .arg("3..-1")
    .status()
    .expect("run andes with inverted isotope range");

    assert!(!status.success(), "inverted isotope error range must fail");
}

#[test]
fn cli_accepts_isotope_error_min_negative_one() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--isotope-error")
    .arg("-1..2")
    .arg("--max-spectra")
    .arg("10")
    .status()
    .expect("run andes with isotope-error -1..2");

    assert!(status.success(), "negative isotope-error MIN must parse");
    assert!(pin_path.exists());
}

#[test]
fn cli_accepts_precursor_cal_off() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let status = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--precursor-cal")
    .arg("off")
    .arg("--max-spectra")
    .arg("10")
    .status()
    .expect("run andes with precursor-cal off");

    assert!(status.success());
    assert!(pin_path.exists());
}

#[test]
fn cli_accepts_canonical_named_param_values() {
    let bsa_fasta = fixture("test-fixtures/BSA.fasta");
    let test_mgf = fixture("test-fixtures/test.mgf.gz");

    let tmp = tempfile::tempdir().expect("tmpdir");
    let pin = tmp.path().join("named.pin");

    let status = base_cmd(
        test_mgf.to_str().unwrap(),
        bsa_fasta.to_str().unwrap(),
        &pin,
    )
    .arg("--fixed-mods")
    .arg("TMT6plex (K), TMT6plex (N-term), Carbamidomethyl (C)")
    .arg("--variable-mods")
    .arg("Oxidation (M)")
    .arg("--max-mods")
    .arg("2")
    .arg("--fragmentation")
    .arg("HCD")
    .arg("--protocol")
    .arg("TMT")
    .arg("--enzyme-specificity")
    .arg("fully")
    .arg("--charge")
    .arg("2..5")
    .arg("--isotope-error")
    .arg("-1..2")
    .arg("--precursor-tol")
    .arg("100ppm")
    .status()
    .expect("named form exit");
    assert!(status.success(), "canonical named CLI form failed");

    let pin_content = std::fs::read_to_string(&pin).expect("read pin");
    assert!(
        !pin_content.lines().next().unwrap_or("").is_empty(),
        "PIN must have a header"
    );
}

#[test]
fn mgf_no_flags_defaults_to_cid_lowres_with_warning() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let output = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .output()
    .unwrap();

    let err = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "andes exited non-zero; stderr: {err}"
    );
    assert!(err.to_lowercase().contains("cid_lowres"), "stderr: {err}");
    assert!(
        err.to_lowercase().contains("assuming") || err.to_lowercase().contains("warn"),
        "expected metadata-less default warning; stderr: {err}"
    );
}

#[test]
fn mgf_fragment_tol_ppm_selects_high_res_model() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let output = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--fragment-tol-ppm")
    .arg("20")
    .output()
    .unwrap();

    let err = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "andes exited non-zero; stderr: {err}"
    );
    assert!(err.to_lowercase().contains("qexactive"), "stderr: {err}");
}

#[test]
fn fragment_tol_flags_are_mutually_exclusive() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("out.pin");

    let output = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .arg("--fragment-tol-ppm")
    .arg("20")
    .arg("--fragment-tol-da")
    .arg("0.5")
    .output()
    .expect("run andes");

    assert!(!output.status.success(), "both flags together must fail");
    let err = String::from_utf8_lossy(&output.stderr);
    assert!(
        err.contains("cannot be used with") || err.contains("conflicts"),
        "expected conflict error in stderr, got: {err}"
    );
}

const ETD_PEPTIDE: &str = "FPEVQGELISLLEK";

fn residue_mass(aa: u8) -> f64 {
    match aa {
        b'G' => 57.021464,
        b'S' => 87.032028,
        b'P' => 97.052764,
        b'V' => 99.068414,
        b'L' | b'I' => 113.084064,
        b'K' => 128.094963,
        b'Q' => 128.058578,
        b'E' => 129.042593,
        b'F' => 147.068414,
        _ => panic!("residue {} not in the table", aa as char),
    }
}

fn etd_cz_only_mgf() -> String {
    const PROTON: f64 = 1.007276;
    const H2O: f64 = 18.010565;
    const NH3: f64 = 17.026549;
    const H: f64 = 1.007825;
    let res: Vec<f64> = ETD_PEPTIDE.bytes().map(residue_mass).collect();
    let neutral: f64 = res.iter().sum::<f64>() + H2O;
    let mut peaks: Vec<f64> = Vec::new();
    for i in 1..res.len() {
        let prefix: f64 = res[..i].iter().sum();
        let suffix: f64 = res[i..].iter().sum();
        peaks.push(prefix + NH3 + PROTON);
        peaks.push(suffix + H2O - NH3 + H + PROTON);
    }
    peaks.sort_by(f64::total_cmp);
    let mut mgf = format!(
        "BEGIN IONS\nTITLE=etd_cz_only\nSCANS=1\nPEPMASS={:.6}\nCHARGE=3+\n",
        (neutral + 3.0 * PROTON) / 3.0
    );
    for mz in peaks {
        mgf.push_str(&format!("{mz:.5} 1000.0\n"));
    }
    mgf.push_str("END IONS\n");
    mgf
}

fn pin_peptides(pin: &std::path::Path) -> Vec<String> {
    let text = std::fs::read_to_string(pin).expect("read PIN");
    let mut lines = text.lines();
    let Some(header) = lines.next() else {
        return Vec::new();
    };
    let header: Vec<&str> = header.split('\t').collect();
    let col = header
        .iter()
        .position(|c| *c == "Peptide")
        .expect("Peptide");
    let label = header.iter().position(|c| *c == "Label").expect("Label");
    lines
        .map(|row| row.split('\t').collect::<Vec<_>>())
        .map(|f| format!("{}:{}", f[label], f[col]))
        .collect()
}

#[test]
fn lowres_etd_cz_only_spectrum_is_identified_under_the_default_index() {
    let dir = tempfile::tempdir().expect("tempdir");
    let mgf = dir.path().join("etd.mgf");
    let fasta = dir.path().join("etd.fasta");
    std::fs::write(&mgf, etd_cz_only_mgf()).unwrap();
    std::fs::write(&fasta, format!(">sp|ETD1|ETD1_TEST\n{ETD_PEPTIDE}\n")).unwrap();
    for extra in [&[][..], &["--fragment-index", "off"][..]] {
        let pin = dir.path().join(format!("etd{}.pin", extra.len()));
        let out = Command::new(env!("CARGO_BIN_EXE_andes"))
            .arg("--spectrum")
            .arg(&mgf)
            .arg("--database")
            .arg(&fasta)
            .arg("--output-pin")
            .arg(&pin)
            .args(["--fragmentation", "ETD", "--protocol", "phospho"])
            .args(extra)
            .output()
            .expect("run andes");
        assert!(
            out.status.success(),
            "andes {extra:?} failed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let rows = pin_peptides(&pin);
        assert!(
            rows.iter()
                .any(|p| p.starts_with("1:") && p.contains(ETD_PEPTIDE)),
            "{extra:?}: expected a target row of {ETD_PEPTIDE}, got {rows:?}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn top_n_zero_is_rejected() {
    let dir = tempfile::tempdir().expect("tempdir");
    let out = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &dir.path().join("rust.pin"),
    )
    .arg("--top-n")
    .arg("0")
    .output()
    .expect("run andes");
    assert!(!out.status.success(), "--top-n 0 must be rejected");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("--top-n must be at least 1"),
        "stderr: {stderr}"
    );
}

#[test]
fn a_third_party_predictor_without_a_model_directory_fails_before_the_search() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin = dir.path().join("out.pin");
    let out = base_cmd("test-fixtures/test.mgf.gz", "test-fixtures/BSA.fasta", &pin)
        .args(["--predict", "rt,ms2", "--predictor", "ms2=peptdeep"])
        .output()
        .expect("run andes");
    assert!(
        !out.status.success(),
        "--predictor ms2=peptdeep without models must fail"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--predictor-models"), "{err}");
    assert!(err.contains("peptdeep_ms2_dynamic.json"), "{err}");
    assert!(!pin.exists(), "no PIN is written when a model is missing");

    let out = base_cmd("test-fixtures/test.mgf.gz", "test-fixtures/BSA.fasta", &pin)
        .args(["--predictor", "rt=deeplc", "--predictor-models"])
        .arg(dir.path())
        .output()
        .expect("run andes");
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("deeplc_rt.json"), "{err}");
}

#[test]
fn predict_im_needs_dia_and_peptdeep_needs_a_model_directory() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin = dir.path().join("out.pin");
    let out = base_cmd("test-fixtures/test.mgf.gz", "test-fixtures/BSA.fasta", &pin)
        .args(["--predict", "rt,im"])
        .output()
        .expect("run andes");
    assert!(!out.status.success(), "--predict im without --dia must fail");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--predict im scores DIA runs: add --dia"), "{err}");
    assert!(!pin.exists());

    let out = base_cmd("test-fixtures/test.mgf.gz", "test-fixtures/BSA.fasta", &pin)
        .args(["--predict", "rt,im", "--predictor", "im=peptdeep"])
        .output()
        .expect("run andes");
    assert!(!out.status.success(), "--predict im without --dia must fail");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--predict im scores DIA runs: add --dia"), "{err}");
    assert!(!pin.exists());

    let out = base_cmd(
        "test-fixtures/astral_pxd070049_slice.mzML.gz",
        "test-fixtures/BSA.fasta",
        &pin,
    )
    .args(["--dia", "--predict", "rt,ms2,im", "--predictor", "im=peptdeep"])
    .output()
    .expect("run andes --dia");
    assert!(!out.status.success(), "--predict im without models must fail");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--predictor-models"), "{err}");
    assert!(err.contains("peptdeep_ccs_dynamic.json"), "{err}");
    assert!(!pin.exists(), "no PIN is written when a model is missing");
}

#[test]
fn predict_rt_keeps_the_pin_well_formed() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin = dir.path().join("out.pin");
    let status = base_cmd("test-fixtures/test.mgf.gz", "test-fixtures/BSA.fasta", &pin)
        .args(["--predict", "rt"])
        .status()
        .expect("run andes");
    assert!(status.success());
    let text = std::fs::read_to_string(&pin).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let pep = header.iter().position(|h| *h == "Peptide").unwrap();
    if let Some(i) = header.iter().position(|h| *h == "andesrt_rt_diff") {
        assert!(i < pep, "predicted columns go before Peptide");
        assert!(header.contains(&"andesrt_missing"));
    }
    for l in lines {
        assert!(l.split('\t').count() >= pep + 2, "short row: {l}");
    }
}

#[test]
fn rescore_native_is_an_unknown_flag() {
    let dir = tempfile::tempdir().expect("tempdir");
    let out = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &dir.path().join("out.pin"),
    )
    .arg("--rescore-native")
    .output()
    .expect("run andes");
    assert!(!out.status.success(), "--rescore-native is refused");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("unexpected argument '--rescore-native'"),
        "stderr: {stderr}"
    );
    assert!(!dir.path().join("out.pin").exists());
}

#[test]
fn dia_refuses_the_searches_without_its_window_and_ms1_gate() {
    let gdb = fixture("test-fixtures/glyco_fixture.gdb");
    let gdb = gdb.to_str().expect("utf-8 fixture path");
    let chemistry = fixture("test-fixtures/strategies/chemistry.yaml");
    let chemistry = chemistry.to_str().expect("utf-8 fixture path");
    for (extra, message) in [
        (
            vec!["--strategy", chemistry],
            "--dia and a chemistry stage cannot be combined",
        ),
        (
            vec!["--glyco", "--glyco-glycan-gdb", gdb],
            "--dia and --glyco cannot be combined",
        ),
        (vec!["--xl", "DSSO"], "--dia and --xl cannot be combined"),
    ] {
        let dir = tempfile::tempdir().expect("tempdir");
        let pin_path = dir.path().join("out.pin");
        let out = base_cmd(
            "test-fixtures/astral_pxd070049_slice.mzML.gz",
            "test-fixtures/BSA.fasta",
            &pin_path,
        )
        .arg("--dia")
        .args(&extra)
        .output()
        .expect("run andes --dia");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{extra:?} with --dia must fail");
        assert!(stderr.contains(message), "{extra:?}: {stderr}");
    }
}

#[test]
fn crosslink_rescoring_writes_the_search_score_and_no_class_pins() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("s.pin");
    let out = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .args(["--xl", "DSSO", "--rescore"])
    .output()
    .expect("run andes --xl --rescore");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "stderr: {stderr}");
    let table = std::fs::read_to_string(dir.path().join("s.xl.tsv")).expect("CSM table");
    let header: Vec<&str> = table.lines().next().unwrap_or("").split('\t').collect();
    let at = |c: &str| header.iter().position(|h| *h == c);
    let (Some(source), Some(search)) = (at("score_source"), at("search_score")) else {
        panic!("no score_source or search_score column: {header:?}");
    };
    assert_eq!(
        search,
        source + 1,
        "search_score follows score_source: {header:?}"
    );
    for gone in ["s.xl.intra.pin", "s.xl.inter.pin"] {
        assert!(!dir.path().join(gone).exists(), "{gone}");
    }
    let n_csms = table.lines().count() - 1;
    let csms = output::crosslinks::csms::read_xl_csms(&dir.path().join("s.xl.csms.parquet"))
        .expect("CSM parquet table");
    let rows: usize = csms.batches.iter().map(|b| b.num_rows()).sum();
    assert_eq!(rows, n_csms, "one parquet row per CSM of s.xl.tsv");
    let stats = std::fs::read_to_string(dir.path().join("s.statistics.log"))
        .expect("an XL search writes s.statistics.log");
    let lines: Vec<&str> = stats.lines().collect();
    assert_eq!(lines.first(), Some(&"──────── Cross-link FDR ────────"));
    for (line, level) in lines[1..].iter().zip([
        "CSM: ",
        "residue pair: ",
        "residue pair (>=2 CSMs with a q-value): ",
        "protein pair (inter only): ",
    ]) {
        assert!(line.starts_with(&format!("  {level}")), "{stats}");
        assert!(
            stderr.contains(line.trim_start()),
            "the file repeats the logged level line {line:?}"
        );
    }
    assert_eq!(lines.len(), 5, "one linker, no per-linker lines: {stats}");
    let partial: Vec<_> = std::fs::read_dir(dir.path())
        .expect("output dir")
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".partial"))
        .collect();
    assert!(partial.is_empty(), "left behind: {partial:?}");
}

#[test]
fn a_two_linker_crosslink_search_reports_each_linkers_share_of_the_fdr() {
    let dir = tempfile::tempdir().expect("tempdir");
    let pin_path = dir.path().join("s.pin");
    let out = base_cmd(
        "test-fixtures/test.mgf.gz",
        "test-fixtures/BSA.fasta",
        &pin_path,
    )
    .args(["--xl", "DSS; DSS-d4"])
    .output()
    .expect("run andes --xl with two linkers");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "stderr: {stderr}");
    let stats = std::fs::read_to_string(dir.path().join("s.statistics.log"))
        .expect("an XL search writes s.statistics.log");
    let lines: Vec<&str> = stats.lines().collect();
    assert_eq!(
        lines.len(),
        8,
        "header, four levels, two linkers, the estimator: {stats}"
    );
    for (line, linker) in lines[5..7].iter().zip(["DSS", "DSS-d4"]) {
        assert!(line.starts_with(&format!("  CSM {linker}: ")), "{stats}");
        assert!(
            stderr.contains(line.trim_start()),
            "the linker line {line:?} is logged: {stderr}"
        );
    }
    assert!(lines[7].starts_with("  per-linker estimate: "), "{stats}");
}
