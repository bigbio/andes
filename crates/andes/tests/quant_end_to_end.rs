use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

use arrow::array::{Array, Float64Array, ListArray};
use arrow::datatypes::DataType;
use arrow::util::display::{ArrayFormatter, FormatOptions};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

#[path = "support/pg_quant.rs"]
mod pg_quant;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

fn read_table(t: &output::ReadTable) -> (Vec<String>, Vec<Vec<String>>) {
    let header: Vec<String> = t.batches[0]
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    let opts = FormatOptions::default().with_null("");
    let mut rows = Vec::new();
    for b in &t.batches {
        let mut cols: Vec<Vec<String>> = Vec::new();
        for c in b.columns() {
            let cells = if let DataType::List(_) = c.data_type() {
                let l = c.as_any().downcast_ref::<ListArray>().unwrap();
                (0..l.len())
                    .map(|i| {
                        let v = l.value(i);
                        let v = v.as_any().downcast_ref::<Float64Array>().unwrap();
                        v.values()
                            .iter()
                            .map(|x| x.to_string())
                            .collect::<Vec<_>>()
                            .join(";")
                    })
                    .collect()
            } else {
                let f = ArrayFormatter::try_new(c.as_ref(), &opts).unwrap();
                (0..c.len()).map(|i| f.value(i).to_string()).collect()
            };
            cols.push(cells);
        }
        for i in 0..b.num_rows() {
            rows.push(cols.iter().map(|c| c[i].clone()).collect());
        }
    }
    (header, rows)
}

fn read_tmt(path: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    read_table(&output::read_tmt_parquet(path).unwrap_or_else(|e| panic!("{e}")))
}

fn bare(peptidoform: &str) -> String {
    let mut out = String::new();
    let mut depth = 0usize;
    for c in peptidoform.chars() {
        match c {
            '[' => depth += 1,
            ']' => depth = depth.saturating_sub(1),
            '-' if depth == 0 => {}
            _ if depth == 0 => out.push(c),
            _ => {}
        }
    }
    out
}

fn col(header: &[String], name: &str) -> usize {
    header
        .iter()
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("column {name} missing in {header:?}"))
}

fn run_andes(args: &[&str]) {
    let status = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args(args)
        .status()
        .expect("run andes");
    assert!(status.success(), "andes failed: {status}");
}

fn parquet_rows(path: &PathBuf) -> (usize, Vec<String>) {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("open {path:?}: {e}"));
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).expect("parquet");
    let names: Vec<String> = builder
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    assert_eq!(
        builder
            .schema()
            .metadata()
            .get("file_type")
            .map(String::as_str),
        Some("feature_file")
    );
    let mut n = 0;
    for b in builder.build().unwrap() {
        n += b.unwrap().num_rows();
    }
    (n, names)
}

#[test]
fn tmt10_ms2_reporters_purity_and_correction() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("tmt.pin");
    let qpx = dir.path().join("tmt.idparquet");
    run_andes(&[
        "--spectrum",
        fixture("test-fixtures/tmt10_synthetic.mzML.gz")
            .to_str()
            .unwrap(),
        "--database",
        fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
        "--fixed-mods",
        "Carbamidomethyl (C), TMT10plex (K), TMT10plex (N-term)",
        "--variable-mods",
        "",
        "--max-mods",
        "1",
        "--output-pin",
        pin.to_str().unwrap(),
        "--output-parquet",
        qpx.to_str().unwrap(),
        "--tmt",
        "tmt10",
        "--tmt-correction",
        fixture("test-fixtures/tmt10_correction.txt")
            .to_str()
            .unwrap(),
        "--threads",
        "2",
    ]);
    let (header, rows) = read_tmt(&dir.path().join("tmt.tmt.parquet"));
    assert!(
        rows.len() >= 4,
        "expected most of the 6 peptides quantified, got {}",
        rows.len()
    );
    let c126 = col(&header, "tmt_126");
    let c129c = col(&header, "tmt_129C");
    let raw126 = col(&header, "raw_tmt_126");
    let raw129c = col(&header, "raw_tmt_129C");
    let purity = col(&header, "purity");
    let peptide = col(&header, "peptide");
    let level = col(&header, "quant_ms_level");
    let sn_sum = col(&header, "reporter_sn_sum");
    let intensity_sum = col(&header, "reporter_intensity_sum");
    let mut saw_interfered = false;
    for r in &rows {
        assert_eq!(r[level], "2");
        let raw_a: f64 = r[raw126].parse().unwrap();
        let raw_b: f64 = r[raw129c].parse().unwrap();
        assert!(
            (raw_b / raw_a - 2.0).abs() < 0.02,
            "{}: {raw_a} vs {raw_b}",
            r[peptide]
        );
        let cor_a: f64 = r[c126].parse().unwrap();
        let cor_b: f64 = r[c129c].parse().unwrap();
        assert!(
            (cor_a / raw_a - 1.0 / 0.95).abs() < 0.01,
            "{}: corrected 126 {cor_a} raw {raw_a}",
            r[peptide]
        );
        assert!(
            cor_b > raw_b && cor_b / raw_b < 1.0 / 0.95 - 0.005,
            "{}: corrected 129C {cor_b} raw {raw_b}",
            r[peptide]
        );
        let p: f64 = r[purity].parse().unwrap();
        assert!(r[sn_sum].is_empty());
        let total: f64 = r[intensity_sum].parse().unwrap();
        assert!(
            total >= raw_a + raw_b,
            "{}: summed intensity {total}",
            r[peptide]
        );
        if bare(&r[peptide]) == "YLYEIAR" {
            assert!((0.70..0.80).contains(&p), "interfered purity {p}");
            saw_interfered = true;
        } else {
            assert!(p > 0.97, "{}: purity {p}", r[peptide]);
        }
    }
    assert!(
        saw_interfered,
        "YLYEIAR (the interfered peptide) should be quantified"
    );
    for decision in ["quant_weight", "quant_gate_passed"] {
        assert!(!header.iter().any(|h| h == decision), "{decision}");
    }
    let (n, names) = parquet_rows(&qpx.join("quantms.feature.parquet"));
    assert_eq!(n, rows.len());
    assert!(names.contains(&"intensities".to_string()));
    let purities = pg_quant::scores(&qpx, "precursor_purity");
    assert!(purities.iter().all(Option::is_some), "{purities:?}");
    let explained = pg_quant::scores(&qpx, "explained_ion_current");
    let share = |e: &Option<f64>| e.is_some_and(|e| e > 0.0 && e <= 1.0);
    assert!(explained.iter().all(share), "{explained:?}");
    let weights = pg_quant::scores(&qpx, "quant_weight");
    assert!(weights.iter().all(Option::is_none), "{weights:?}");
}

#[test]
fn tmt10_unmix_block_follows_the_existing_columns() {
    let dir = tempfile::tempdir().unwrap();
    let run = |stem: &str, extra: &[&str]| {
        let pin = dir.path().join(format!("{stem}.pin"));
        let mut args = vec![
            "--spectrum".to_string(),
            fixture("test-fixtures/tmt10_synthetic.mzML.gz")
                .to_string_lossy()
                .into_owned(),
            "--database".to_string(),
            fixture("test-fixtures/BSA.fasta")
                .to_string_lossy()
                .into_owned(),
            "--fixed-mods".to_string(),
            "Carbamidomethyl (C), TMT10plex (K), TMT10plex (N-term)".to_string(),
            "--variable-mods".to_string(),
            String::new(),
            "--max-mods".to_string(),
            "1".to_string(),
            "--output-pin".to_string(),
            pin.to_string_lossy().into_owned(),
            "--tmt".to_string(),
            "tmt10".to_string(),
            "--threads".to_string(),
            "2".to_string(),
        ];
        args.extend(extra.iter().map(|s| s.to_string()));
        let refs: Vec<&str> = args.iter().map(String::as_str).collect();
        run_andes(&refs);
        let t = output::read_tmt_parquet(&dir.path().join(format!("{stem}.tmt.parquet")))
            .unwrap_or_else(|e| panic!("{e}"));
        let unmix_key = t.meta.get("andes.tmt.unmix").cloned();
        let (header, rows) = read_table(&t);
        (header, rows, unmix_key)
    };
    let (plain_h, plain_rows, plain_key) = run("plain", &["--tmt-unmix", "off"]);
    assert_eq!(plain_key.as_deref(), Some("off"));
    for (stem, extra, mode) in [
        ("unmix", &["--tmt-unmix", "on"][..], "on"),
        ("auto", &[][..], "auto"),
    ] {
        let (h, rows, key) = run(stem, extra);
        assert_eq!(key.as_deref(), Some(mode));
        assert!(!rows.is_empty());
        assert_eq!(h[..plain_h.len()], plain_h[..]);
        assert_eq!(h.len(), plain_h.len() + 10);
        assert_eq!(h[plain_h.len() - 1], "interference");
        assert_eq!(h[plain_h.len()], "unmix_tmt_126");
        for (r, p) in rows.iter().zip(&plain_rows) {
            assert_eq!(r[..p.len()], p[..]);
            assert!(r[p.len()..].iter().all(String::is_empty), "{r:?}");
        }
    }
}

/// The synthetic run with the widths of its MS3 isolation windows, which the fixture leaves out;
/// `edit` changes each MS3 scan further.
fn with_ms3_window_widths(to: &Path, edit: impl Fn(String) -> String) {
    let gz = std::fs::File::open(fixture("test-fixtures/tmt10_synthetic.mzML.gz")).unwrap();
    let mut xml = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut xml)
        .unwrap();
    let mut out = String::new();
    for scan in xml.split_inclusive("</spectrum>") {
        let widths = r#"<cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="1"/></isolationWindow>"#;
        if scan.contains(r#"name="ms level" value="3""#) {
            out.push_str(&edit(scan.replace("</isolationWindow>", widths)));
        } else {
            out.push_str(scan);
        }
    }
    std::fs::write(to, out).unwrap();
}

fn tmt10_ms3_table(edit: impl Fn(String) -> String) -> (Vec<String>, Vec<Vec<String>>) {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("tmt3.pin");
    let spectra = dir.path().join("run.mzML");
    with_ms3_window_widths(&spectra, edit);
    run_andes(&[
        "--spectrum",
        spectra.to_str().unwrap(),
        "--database",
        fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
        "--fixed-mods",
        "Carbamidomethyl (C), TMT10plex (K), TMT10plex (N-term)",
        "--variable-mods",
        "",
        "--max-mods",
        "1",
        "--output-pin",
        pin.to_str().unwrap(),
        "--tmt",
        "tmt10",
        "--tmt-level",
        "3",
        "--threads",
        "2",
    ]);
    read_tmt(&dir.path().join("tmt3.tmt.parquet"))
}

#[test]
fn an_incomplete_ms3_window_leaves_the_reporters_and_no_interference() {
    let (header, rows) = tmt10_ms3_table(|scan| {
        let precursor = scan.find("<precursor ").unwrap();
        let start = precursor + scan[precursor..].find('>').unwrap() + 1;
        let without_upper_offset = format!(
            r#"</precursor>{}<isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="1"/></isolationWindow></precursor>"#,
            &scan[precursor..start]
        );
        scan.replacen("</precursor>", &without_upper_offset, 1)
    });
    let (_, complete) = tmt10_ms3_table(|scan| scan);
    let interference = col(&header, "interference");
    assert_eq!(rows.len(), complete.len());
    assert!(complete.iter().any(|r| !r[interference].is_empty()));
    for (row, complete) in rows.iter().zip(&complete) {
        assert_eq!(row[interference], "", "{row:?}");
        for (i, (value, expected)) in row.iter().zip(complete).enumerate() {
            assert!(i == interference || value == expected, "{}", header[i]);
        }
    }
}

#[test]
fn tmt10_ms3_reporters_follow_the_sps_scan() {
    let (header, rows) = tmt10_ms3_table(|scan| scan);
    assert!(rows.len() >= 4, "got {} rows", rows.len());
    let c126 = col(&header, "tmt_126");
    let c131 = col(&header, "tmt_131");
    let level = col(&header, "quant_ms_level");
    let quant_scan = col(&header, "quant_scan");
    let spec_id = col(&header, "spec_id");
    let interference = col(&header, "interference");
    let peptide = col(&header, "peptide");
    let measured = rows.iter().filter(|r| !r[interference].is_empty()).count();
    assert!(measured > 0 && measured < rows.len(), "{measured} rows");
    assert!(
        !header.iter().any(|h| h.starts_with("raw_")),
        "no correction → no raw block"
    );
    for r in &rows {
        assert_eq!(r[level], "3");
        assert_ne!(
            r[quant_scan], r[spec_id],
            "reporters come from the MS3, not the MS2"
        );
        let isolates_untagged_y12 = ["LGEYGFQNALIVR", "DAFLGSFLYEYSR"]
            .iter()
            .any(|p| r[peptide].ends_with(p));
        assert_eq!(
            r[interference].parse::<f64>().ok(),
            (!isolates_untagged_y12).then_some(0.0),
            "the window holds one fragment of {}",
            r[peptide]
        );
        let a: f64 = r[c126].parse().unwrap();
        let b: f64 = r[c131].parse().unwrap();
        assert!((b / a - 10.0).abs() < 0.05, "{a} vs {b}");
    }
}

#[test]
fn tmt35_reads_the_deuterated_kit_in_reference_order() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("tmt35.pin");
    let qpx = dir.path().join("tmt35.idparquet");
    run_andes(&[
        "--spectrum",
        fixture("test-fixtures/tmt10_synthetic.mzML.gz")
            .to_str()
            .unwrap(),
        "--database",
        fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
        "--fixed-mods",
        "Carbamidomethyl (C), TMT10plex (K), TMT10plex (N-term)",
        "--variable-mods",
        "",
        "--max-mods",
        "1",
        "--output-pin",
        pin.to_str().unwrap(),
        "--output-parquet",
        qpx.to_str().unwrap(),
        "--tmt",
        "tmt35",
        "--threads",
        "2",
    ]);
    let (header, rows) = read_tmt(&dir.path().join("tmt35.tmt.parquet"));
    assert!(rows.len() >= 4, "got {} rows", rows.len());
    let first = col(&header, "tmt_126");
    let channels: Vec<&str> = header[first..]
        .iter()
        .map(String::as_str)
        .filter(|h| h.starts_with("tmt_"))
        .collect();
    assert_eq!(channels.len(), 35, "{channels:?}");
    assert_eq!(
        &channels[..8],
        &[
            "tmt_126",
            "tmt_127N",
            "tmt_127C",
            "tmt_127D",
            "tmt_128N",
            "tmt_128C",
            "tmt_128ND",
            "tmt_128CD"
        ]
    );
    assert_eq!(channels[34], "tmt_135CD");
    let c126 = col(&header, "tmt_126");
    let c129c = col(&header, "tmt_129C");
    let c131n = col(&header, "tmt_131N");
    let deuterated: Vec<usize> = header
        .iter()
        .enumerate()
        .filter(|(_, h)| h.starts_with("tmt_") && h.ends_with('D'))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(deuterated.len(), 17);
    for r in &rows {
        let a: f64 = r[c126].parse().unwrap();
        let b: f64 = r[c129c].parse().unwrap();
        assert!(a > 0.0 && (b / a - 2.0).abs() < 0.02, "{a} vs {b}");
        assert!(r[c131n].parse::<f64>().unwrap() > 0.0);
        for &d in &deuterated {
            assert_eq!(r[d].parse::<f64>().unwrap(), 0.0, "{}", header[d]);
        }
    }
    let (n, _) = parquet_rows(&qpx.join("quantms.feature.parquet"));
    assert_eq!(n, rows.len());
}

#[test]
fn tmt35_refuses_a_correction_sheet_and_a_20ppm_window() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("tmt35.pin");
    let refused = |extra: &[&str]| {
        let spectrum = fixture("test-fixtures/tmt10_synthetic.mzML.gz");
        let database = fixture("test-fixtures/BSA.fasta");
        let mut args = vec![
            "--spectrum",
            spectrum.to_str().unwrap(),
            "--database",
            database.to_str().unwrap(),
            "--fixed-mods",
            "Carbamidomethyl (C), TMT10plex (K), TMT10plex (N-term)",
            "--variable-mods",
            "",
            "--max-mods",
            "1",
            "--output-pin",
            pin.to_str().unwrap(),
            "--tmt",
            "tmt35",
            "--threads",
            "2",
        ];
        args.extend_from_slice(extra);
        let out = Command::new(env!("CARGO_BIN_EXE_andes"))
            .args(&args)
            .output()
            .expect("run andes");
        assert!(!out.status.success(), "andes accepted {extra:?}");
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(!stderr.contains("target proteins"), "{stderr}");
        stderr
    };
    let sheet = dir.path().join("lot.txt");
    std::fs::write(&sheet, "NA/NA/NA/NA/NA/NA/NA/NA\n".repeat(35)).unwrap();
    let stderr = refused(&["--tmt-correction", sheet.to_str().unwrap()]);
    assert!(stderr.contains("not supported for tmt35plex"), "{stderr}");
    let stderr = refused(&["--tmt-tol", "20ppm"]);
    assert!(stderr.contains("e.g. 10ppm"), "{stderr}");
}

#[test]
fn lfq_areas_track_the_designed_intensities() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("lfq.pin");
    let qpx = dir.path().join("lfq.idparquet");
    run_andes(&[
        "--spectrum",
        fixture("test-fixtures/lfq_synthetic.mzML.gz")
            .to_str()
            .unwrap(),
        "--database",
        fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
        "--output-pin",
        pin.to_str().unwrap(),
        "--output-parquet",
        qpx.to_str().unwrap(),
        "--lfq",
        "--quant-fdr",
        "0.2",
        "--threads",
        "2",
    ]);
    let lfq = output::read_lfq_parquet(&dir.path().join("lfq.lfq.parquet"))
        .unwrap_or_else(|e| panic!("{e}"));
    let (header, rows) = read_table(&lfq);
    assert!(
        rows.len() >= 4,
        "expected most of the 6 peptides, got {}",
        rows.len()
    );
    let peptide = col(&header, "peptide");
    let area = col(&header, "area");
    let cosine = col(&header, "cosine");
    let apex = col(&header, "rt_apex");
    let q = col(&header, "feature_q_value");
    let n_iso = col(&header, "n_isotopes");
    let design: HashMap<&str, (f64, f64)> = HashMap::from([
        ("LVNELTEFAK", (1.0e6, 40.0)),
        ("YLYEIAR", (5.0e5, 70.0)),
        ("AEFVEVTK", (2.0e6, 100.0)),
        ("HLVDEPQNLIK", (8.0e5, 130.0)),
        ("LGEYGFQNALIVR", (3.0e5, 160.0)),
        ("DAFLGSFLYEYSR", (1.5e6, 190.0)),
    ]);
    let iso_areas = col(&header, "isotope_areas");
    let gaussian_area_per_height = 4.0 * (2.0 * std::f64::consts::PI).sqrt();
    for r in &rows {
        let seq_owned = bare(&r[peptide]);
        let seq = seq_owned.as_str();
        let (apex_int, apex_rt) = design[seq];
        let a: f64 = r[area].parse().unwrap();
        let mono_area: f64 = r[iso_areas].split(';').next().unwrap().parse().unwrap();
        let rt: f64 = r[apex].parse().unwrap();
        let cos: f64 = r[cosine].parse().unwrap();
        assert!((rt - apex_rt).abs() <= 1.5, "{seq}: apex {rt} vs {apex_rt}");
        assert!(cos > 0.95, "{seq}: cosine {cos}");
        assert!(
            r[n_iso].parse::<u32>().unwrap() >= 3,
            "{seq}: isotopes {}",
            r[n_iso]
        );
        let qv: f64 = r[q].parse().unwrap_or(1.0);
        assert!(qv <= 0.2, "{seq}: feature q {qv}");
        assert!(
            (mono_area / apex_int / gaussian_area_per_height - 1.0).abs() < 0.05,
            "{seq}: mono area {mono_area} for height {apex_int}"
        );
        assert!(
            a > mono_area,
            "{seq}: summed area {a} must exceed the mono area {mono_area}"
        );
        let traced: f64 = r[iso_areas]
            .split(';')
            .map(|v| v.parse::<f64>().unwrap())
            .sum();
        assert!(
            a > traced * 1.003 && a < traced * 1.025,
            "{seq}: area {a} vs traced isotopes {traced}"
        );
    }
    assert_eq!(
        lfq.meta.get("andes.lfq.runs").map(String::as_str),
        Some("lfq_synthetic")
    );
    assert_eq!(
        lfq.meta.get("andes.lfq.feature_fdr").map(String::as_str),
        Some("0.2")
    );
    let accepted = col(&header, "accepted");
    assert!(rows.iter().all(|r| r[accepted] == "true"));
    assert!(rows
        .iter()
        .all(|r| r[col(&header, "filename")] == "lfq_synthetic"));
    let (n, _) = parquet_rows(&qpx.join("quantms.feature.parquet"));
    assert_eq!(n, rows.len());
}

#[test]
fn lfq_features_that_fail_their_filters_add_nothing_to_protein_quantities() {
    for (extra, all_rejected) in [(&[][..], false), (&["--lfq-min-cosine", "1.0"][..], true)] {
        let dir = tempfile::tempdir().unwrap();
        let pin = dir.path().join("lfq.pin");
        let qpx = dir.path().join("lfq.idparquet");
        run_lfq_fixture(&pin, &qpx, extra);
        let lfq = output::read_lfq_parquet(&dir.path().join("lfq.lfq.parquet"))
            .unwrap_or_else(|e| panic!("{e}"));
        let (header, rows) = read_table(&lfq);
        let accepted = col(&header, "accepted");
        assert!(!rows.is_empty(), "the fixture gives LFQ features");
        let n_accepted = rows.iter().filter(|r| r[accepted] == "true").count();
        if all_rejected {
            assert_eq!(n_accepted, 0, "no envelope reaches a cosine of 1");
        } else {
            assert!(n_accepted > 0, "the fixture accepts features by default");
        }
        let weights = pg_quant::scores(&qpx, "quant_weight");
        assert_eq!(weights.len(), rows.len(), "rejected features are still written");
        assert!(
            weights.iter().all(|w| *w == Some(0.0) || *w == Some(1.0)),
            "{weights:?}"
        );
        let weighted = weights.iter().filter(|w| **w == Some(1.0)).count();
        assert_eq!(weighted, n_accepted, "only accepted features reach the roll-up");
    }
}

fn run_lfq_fixture(pin: &std::path::Path, qpx: &std::path::Path, extra: &[&str]) {
    let spectrum = fixture("test-fixtures/lfq_synthetic.mzML.gz");
    let database = fixture("test-fixtures/BSA.fasta");
    let mut args = vec![
        "--spectrum",
        spectrum.to_str().unwrap(),
        "--database",
        database.to_str().unwrap(),
        "--output-pin",
        pin.to_str().unwrap(),
        "--output-parquet",
        qpx.to_str().unwrap(),
        "--lfq",
        "--quant-fdr",
        "0.2",
        "--threads",
        "2",
    ];
    args.extend_from_slice(extra);
    run_andes(&args);
}

fn pin_spec_ids(pin: &std::path::Path) -> std::collections::HashSet<String> {
    std::fs::read_to_string(pin)
        .unwrap()
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').next().map(String::from))
        .collect()
}

#[test]
fn quant_dir_writes_ms1_and_psm_tables() {
    let out = tempfile::tempdir().unwrap();
    let qdir = out.path().join("q");
    let pin = out.path().join("lfq.pin");
    let qpx = out.path().join("lfq.idparquet");
    run_lfq_fixture(&pin, &qpx, &["--quant-dir", qdir.to_str().unwrap()]);
    let stem = "lfq_synthetic";
    let ms1 = output::ms1::read_ms1_table(&qdir.join(format!("{stem}.ms1.parquet"))).unwrap();
    assert!(!ms1.is_empty());
    assert!(!qdir.join(format!("{stem}.ms1.parquet.partial")).exists());
    let (run, rows) =
        output::quantities::runs::read_run_quant_table(&qdir.join(format!("{stem}.quant.parquet")))
            .unwrap();
    assert_eq!(run, stem);
    assert!(
        rows.iter().filter(|r| !r.is_decoy).count() >= 6,
        "the six designed BSA peptides"
    );
    let pin_ids = pin_spec_ids(&pin);
    for r in &rows {
        assert!(pin_ids.contains(&r.spec_id), "{} not in PIN", r.spec_id);
        assert!((r.envelope.iter().sum::<f32>() - 1.0).abs() < 1e-3);
        assert!(
            r.isotope_share > 0.0 && r.isotope_share < 1.0,
            "{}: isotope share {}",
            r.precursor_key,
            r.isotope_share
        );
        assert_eq!(r.precursor_key, format!("{}/{}", r.peptidoform, r.charge));
        assert!(r.rt_s > 0.0);
    }
    let p4 = rows.iter().find(|r| r.peptidoform == "HLVDEPQNLIK");
    let share = p4.expect("peptide 4").isotope_share;
    assert!((share - 0.988_732).abs() < 1e-5, "{share}");
}

#[test]
fn quant_dir_table_contains_decoys() {
    let out = tempfile::tempdir().unwrap();
    let qdir = out.path().join("q");
    let pin = out.path().join("slice.pin");
    run_andes(&[
        "--spectrum",
        fixture("test-fixtures/astral_pxd070049_slice.mzML.gz")
            .to_str()
            .unwrap(),
        "--database",
        fixture("test-fixtures/ecoli.fasta").to_str().unwrap(),
        "--output-pin",
        pin.to_str().unwrap(),
        "--quant-dir",
        qdir.to_str().unwrap(),
        "--output-parquet",
        out.path().join("slice.idparquet").to_str().unwrap(),
        "--threads",
        "2",
    ]);
    assert!(out.path().join("slice.idparquet").is_dir());
    assert!(!out
        .path()
        .join("slice.idparquet/quantms.feature.parquet")
        .exists());
    let stem = "astral_pxd070049_slice";
    assert!(qdir.join(format!("{stem}.ms1.parquet")).exists());
    let (run, rows) =
        output::quantities::runs::read_run_quant_table(&qdir.join(format!("{stem}.quant.parquet")))
            .unwrap();
    assert_eq!(run, stem);
    assert!(
        rows.iter().any(|r| r.is_decoy),
        "decoy PSMs must be written"
    );
    assert!(rows.iter().any(|r| !r.is_decoy));
    let pin_ids = pin_spec_ids(&pin);
    for r in &rows {
        assert!(pin_ids.contains(&r.spec_id), "{} not in PIN", r.spec_id);
        assert!((r.envelope.iter().sum::<f32>() - 1.0).abs() < 1e-3);
    }

    let ms2 = output::ms2::read_ms2_table(&qdir.join(format!("{stem}.ms2.parquet"))).unwrap();
    assert!(!qdir.join(format!("{stem}.ms2.parquet.partial")).exists());
    assert_eq!(ms2.run, stem);
    assert!(ms2.scans.windows(2).all(|w| w[0].rt <= w[1].rt));
    assert!(ms2
        .scans
        .iter()
        .all(|s| s.peaks.len() <= ms2.top_peaks && s.peaks.windows(2).all(|w| w[0].0 <= w[1].0)));
    assert!(
        ms2.scans.iter().all(|s| s.isolation.is_some()),
        "isolation windows recorded"
    );
    let by_key: std::collections::HashMap<&str, &quant::ms2::Ms2Scan> =
        ms2.scans.iter().map(|s| (s.spec_key.as_str(), s)).collect();
    let mods =
        output::quantities::runs::read_run_quant_mods(&qdir.join(format!("{stem}.quant.parquet")))
            .unwrap();
    let mut targets: Vec<&output::quantities::runs::RunPsmRow> =
        rows.iter().filter(|r| !r.is_decoy).collect();
    targets.sort_by(|a, b| b.search_score.total_cmp(&a.search_score));
    let best = &targets[..targets.len().min(20)];
    let mut with_spectrum = 0;
    for r in best {
        let one = r.spec_id.rsplit_once('_').unwrap().0;
        let scan = by_key
            .get(one)
            .or_else(|| by_key.get(one.rsplit_once('_')?.0))
            .unwrap_or_else(|| panic!("{} has no scan", r.spec_id));
        assert!((scan.rt - r.rt_s).abs() < 1e-9);
        let (lo, hi) = scan.window();
        let near = |mz: f64| (lo - 1.5..hi + 1.5).contains(&mz);
        let defaults = search::SearchParams::default_tryptic(
            model::AminoAcidSetBuilder::new_standard().build().unwrap(),
        );
        assert!(
            defaults
                .isotope_error_range
                .clone()
                .any(|k| near(r.mz + f64::from(k) * model::mass::ISOTOPE / f64::from(r.charge))),
            "{} (or an accepted isotope of it) outside {lo}-{hi}",
            r.mz
        );
        let masses = quant::ms2::residue_masses(&r.peptidoform, &mods).unwrap();
        let ladder = quant::ms2::fragment_ladder(&masses, r.charge);
        with_spectrum += usize::from(
            quant::ms2::library_spectrum(&ladder, &scan.peaks, ms2.fragment_tol).is_some(),
        );
    }
    assert!(with_spectrum >= 1, "{with_spectrum} of {}", best.len());
    let first = best[0];
    let one = first.spec_id.rsplit_once('_').unwrap().0;
    let scan = by_key
        .get(one)
        .or_else(|| by_key.get(one.rsplit_once('_')?.0))
        .unwrap();
    let masses = quant::ms2::residue_masses(&first.peptidoform, &mods).unwrap();
    let ladder = quant::ms2::fragment_ladder(&masses, first.charge);
    let lib = quant::ms2::library_spectrum(&ladder, &scan.peaks, ms2.fragment_tol)
        .expect("the best target PSM's scan gives a library spectrum");
    assert!(quant::ms2::score_scan(&lib, &scan.peaks, ms2.fragment_tol).angle > 0.99);
}

#[test]
fn outputs_unchanged_without_quant_dir() {
    let plain = tempfile::tempdir().unwrap();
    let with = tempfile::tempdir().unwrap();
    for (dir, quant_dir) in [(&plain, false), (&with, true)] {
        let pin = dir.path().join("lfq.pin");
        let qpx = dir.path().join("lfq.idparquet");
        let qd = dir.path().join("q");
        if quant_dir {
            run_lfq_fixture(&pin, &qpx, &["--quant-dir", qd.to_str().unwrap()]);
        } else {
            run_lfq_fixture(&pin, &qpx, &[]);
        }
    }
    for name in ["lfq.lfq.parquet", "lfq.pin"] {
        let a = std::fs::read(plain.path().join(name)).unwrap();
        let b = std::fs::read(with.path().join(name)).unwrap();
        assert!(!a.is_empty(), "{name} is empty");
        assert_eq!(a, b, "{name} differs with --quant-dir");
    }
}

#[test]
fn lfq_rejects_mgf_input() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let status = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/test.mgf.gz").to_str().unwrap(),
            "--database",
            fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
            "--output-pin",
            pin.to_str().unwrap(),
            "--lfq",
        ])
        .status()
        .expect("run andes");
    assert!(!status.success(), "--lfq on MGF must fail");
}
