use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::Command;

use arrow::array::{Array, BooleanArray, Float64Array, StringArray, UInt8Array};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

/// FNV-1a digest of a label table: its field names and types, then every cell of every row in
/// file order, with a null tag per cell, floats by their bits and strings by length and bytes.
/// Schema metadata is left out, so the writer's version string does not enter the digest.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn label_table_digest(path: &Path) -> u64 {
    use model::hash::{fnv1a64_extend, FNV1A64_OFFSET};
    let file = File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
    let mut h = FNV1A64_OFFSET;
    for f in builder.schema().fields() {
        h = fnv1a64_extend(h, format!("{}:{}\t", f.name(), f.data_type()).as_bytes());
    }
    h = fnv1a64_extend(h, b"\n");
    for batch in builder.build().unwrap() {
        let b = batch.unwrap();
        for r in 0..b.num_rows() {
            for col in b.columns() {
                h = digest_cell(h, col.as_ref(), r);
            }
        }
    }
    h
}

/// Feeds one cell into a label-table digest.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn digest_cell(h: u64, col: &dyn Array, r: usize) -> u64 {
    use arrow::array::Float32Array;
    use arrow::datatypes::DataType;
    use model::hash::fnv1a64_extend;
    if col.is_null(r) {
        return fnv1a64_extend(h, [0u8]);
    }
    let h = fnv1a64_extend(h, [1u8]);
    let text = |h: u64, s: &str| {
        fnv1a64_extend(
            fnv1a64_extend(h, (s.len() as u64).to_le_bytes()),
            s.as_bytes(),
        )
    };
    let any = col.as_any();
    match col.data_type() {
        DataType::Float64 => {
            let v = any.downcast_ref::<Float64Array>().unwrap().value(r);
            fnv1a64_extend(h, v.to_bits().to_le_bytes())
        }
        DataType::Float32 => {
            let v = any.downcast_ref::<Float32Array>().unwrap().value(r);
            fnv1a64_extend(h, v.to_bits().to_le_bytes())
        }
        DataType::Utf8 => text(h, any.downcast_ref::<StringArray>().unwrap().value(r)),
        DataType::Boolean => {
            let v = any.downcast_ref::<BooleanArray>().unwrap().value(r);
            fnv1a64_extend(h, [u8::from(v)])
        }
        DataType::UInt8 => {
            let v = any.downcast_ref::<UInt8Array>().unwrap().value(r);
            fnv1a64_extend(h, v.to_le_bytes())
        }
        _ => text(
            h,
            &arrow::util::display::array_value_to_string(col, r).unwrap(),
        ),
    }
}

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

struct Row {
    run: String,
    peptide: String,
    charge: u8,
    channel: u8,
    status: String,
    transfer: bool,
    log2_ratio: Option<f64>,
}

fn read_rows(path: &Path) -> Vec<Row> {
    let file = File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .unwrap()
        .build()
        .unwrap();
    let mut out = Vec::new();
    for batch in reader {
        let b = batch.unwrap();
        let col = |n: &str| b.column(b.schema().index_of(n).unwrap()).clone();
        let s = |n: &str| {
            col(n)
                .as_any()
                .downcast_ref::<StringArray>()
                .unwrap()
                .clone()
        };
        let run = s("filename");
        let peptide = s("peptide");
        let status = s("status");
        let charge = col("charge");
        let charge = charge.as_any().downcast_ref::<UInt8Array>().unwrap();
        let channel = col("channel");
        let channel = channel.as_any().downcast_ref::<UInt8Array>().unwrap();
        let transfer = col("transfer");
        let transfer = transfer.as_any().downcast_ref::<BooleanArray>().unwrap();
        let ratio = col("log2_ratio");
        let ratio = ratio.as_any().downcast_ref::<Float64Array>().unwrap();
        for i in 0..b.num_rows() {
            out.push(Row {
                run: run.value(i).to_string(),
                peptide: peptide.value(i).to_string(),
                charge: charge.value(i),
                channel: channel.value(i),
                status: status.value(i).to_string(),
                transfer: transfer.value(i),
                log2_ratio: (!ratio.is_null(i)).then(|| ratio.value(i)),
            });
        }
    }
    out
}

/// The silac2 label table (two runs, `--mbr`), digested when its values last changed. A
/// change to this value is a change to `--label` results.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
const SILAC2_LABEL_DIGEST: u64 = 0x5fd9_fac2_bfe1_a10d;

/// The dimethyl3 label table, digested at the commit that introduced it.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
const DIMETHYL3_LABEL_DIGEST: u64 = 0x773a_e044_cd58_e935;

#[test]
fn silac_duplex_quantifies_matches_and_transfers() {
    let tmp = tempfile::tempdir().unwrap();
    let base = tmp.path().join("s");
    let pin = tmp.path().join("s.pin");
    let qpx = tmp.path().join("qpx");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/silac_run1.mzML.gz")
                .to_str()
                .unwrap(),
            "--spectrum",
            fixture("test-fixtures/silac_run2.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
            "--threads",
            "2",
            "--output-pin",
            pin.to_str().unwrap(),
            "--output-parquet",
            qpx.to_str().unwrap(),
            "--label",
            "silac2",
            "--label-heavy-enrichment",
            "1",
            "--mbr",
            "--rescore",
        ])
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed:\n{log}");
    let _ = base;
    let table = tmp.path().join("s.label.parquet");
    let rows = read_rows(&table);
    assert!(!rows.is_empty(), "{log}");
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    {
        let digest = label_table_digest(&table);
        assert_eq!(
            digest, SILAC2_LABEL_DIGEST,
            "silac2 label.parquet digest {digest:#018x}"
        );
    }

    let count = |ch: u8, st: &str| {
        rows.iter()
            .filter(|r| r.channel == ch && r.status == st)
            .count()
    };
    for ch in [1, 2] {
        assert!(count(ch, "identified") >= 150, "channel {ch}:\n{log}");
        assert!(count(ch, "match_channel") >= 50, "channel {ch}:\n{log}");
        assert!(count(ch, "transfer") >= 20, "channel {ch}:\n{log}");
    }
    assert!(count(2, "below_detection") >= 15, "{log}");
    assert_eq!(count(1, "below_detection"), 0, "{log}");
    let status_of: HashMap<(String, String, u8, u8), &str> = rows
        .iter()
        .map(|r| {
            (
                (r.run.clone(), r.peptide.clone(), r.charge, r.channel),
                r.status.as_str(),
            )
        })
        .collect();
    for r in rows
        .iter()
        .filter(|r| r.channel == 2 && r.status == "below_detection")
    {
        let light = status_of[&(r.run.clone(), r.peptide.clone(), r.charge, 1)];
        assert!(
            ["identified", "match_channel", "transfer"].contains(&light),
            "{} light {light}",
            r.peptide
        );
    }
    let ratios: Vec<&Row> = rows
        .iter()
        .filter(|r| r.channel == 2 && r.log2_ratio.is_some())
        .collect();
    assert!(ratios.len() >= 200, "{}", ratios.len());
    let off: Vec<f64> = ratios
        .iter()
        .map(|r| {
            let v = r.log2_ratio.unwrap();
            [0.0, -1.0, 1.0, -2.0]
                .iter()
                .map(|l| v - l)
                .min_by(|a, b| a.abs().total_cmp(&b.abs()))
                .unwrap()
        })
        .collect();
    let within = off.iter().filter(|d| (-0.36..=-0.07).contains(*d)).count();
    assert!(
        within as f64 >= 0.97 * off.len() as f64,
        "{within} of {} ratios near a design level",
        off.len()
    );
    let mut by_group: HashMap<(String, u8), Vec<(f64, bool)>> = HashMap::new();
    for r in &ratios {
        by_group
            .entry((r.peptide.clone(), r.charge))
            .or_default()
            .push((r.log2_ratio.unwrap(), r.transfer));
    }
    let mut pairs = 0;
    let mut with_transfer = 0;
    for v in by_group.values().filter(|v| v.len() == 2) {
        pairs += 1;
        with_transfer += usize::from(v.iter().any(|x| x.1));
        assert!((v[0].0 - v[1].0).abs() < 0.05, "{v:?}");
    }
    assert!(
        pairs >= 80 && with_transfer >= 15,
        "{pairs} {with_transfer}"
    );

    let feature = qpx.join("quantms.feature.parquet");
    let file = File::open(&feature).unwrap();
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .unwrap()
        .build()
        .unwrap();
    let mut n = 0;
    let mut transfers = 0;
    for b in reader {
        let b = b.unwrap();
        n += b.num_rows();
        let i = b.schema().index_of("evidence_type").expect("MBR columns");
        let ev = b.column(i).as_any().downcast_ref::<StringArray>().unwrap();
        transfers += (0..b.num_rows())
            .filter(|&k| ev.value(k) == "transfer_ms1")
            .count();
    }
    assert!(n >= 280, "{n} feature rows");
    assert!(transfers >= 20, "{transfers} transferred feature rows");

    let tsv = std::fs::read_to_string(tmp.path().join("s.label_proteins.tsv")).unwrap();
    let lines: Vec<&str> = tsv.lines().collect();
    assert_eq!(lines.len(), 3, "{tsv}");
    for l in &lines[1..] {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f[3], "2");
        let count: usize = f[7].parse().unwrap();
        assert!(count >= 50, "{l}");
    }
    assert!(log.contains("INFO  label: match between runs:"), "{log}");
}

#[test]
fn dimethyl_triplex_learns_shifts_and_unmixes_channels() {
    let tmp = tempfile::tempdir().unwrap();
    let pin = tmp.path().join("d.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/dimethyl_run1.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
            "--threads",
            "2",
            "--output-pin",
            pin.to_str().unwrap(),
            "--label",
            "dimethyl3",
            "--label-heavy-enrichment",
            "1",
            "--rescore",
        ])
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed:\n{log}");

    let line = log
        .lines()
        .find(|l| l.contains("channel RT offsets"))
        .unwrap_or_else(|| panic!("{log}"));
    let offsets: Vec<f64> = line
        .split("channel RT offsets")
        .nth(1)
        .unwrap()
        .split_whitespace()
        .filter_map(|t| t.parse().ok())
        .collect();
    assert_eq!(offsets.len(), 3, "{line}");
    assert!((offsets[1] + 1.5).abs() < 0.2, "{line}");
    assert!((offsets[2] + 3.0).abs() < 0.2, "{line}");

    let table = tmp.path().join("d.label.parquet");
    let rows = read_rows(&table);
    #[cfg(all(target_os = "linux", target_arch = "x86_64"))]
    {
        let digest = label_table_digest(&table);
        assert_eq!(
            digest, DIMETHYL3_LABEL_DIGEST,
            "dimethyl3 label.parquet digest {digest:#018x}"
        );
    }
    let count = |ch: u8, st: &str| {
        rows.iter()
            .filter(|r| r.channel == ch && r.status == st)
            .count()
    };
    for ch in [1, 2, 3] {
        assert!(count(ch, "match_channel") >= 40, "channel {ch}:\n{log}");
        assert_eq!(count(ch, "below_detection"), 0, "channel {ch}");
    }

    let mut spec = quant::label::LabelSpec::parse("dimethyl3").unwrap();
    spec.enrichment_heavy = 1.0;
    spec.enrichment_2h_chemical = 1.0;
    let sites = spec.sites();
    let mono_share = |seq: &str, c: usize| {
        let f = quant::formula::Formula::peptide(
            seq.bytes()
                .map(|r| (r, if r == b'C' { 57.02146 } else { 0.0 })),
        );
        let counts: Vec<u32> = sites
            .iter()
            .map(|s| match s {
                quant::label::Site::NTerm => 1,
                quant::label::Site::Residue(r) => seq.bytes().filter(|b| b == r).count() as u32,
            })
            .collect();
        let d = spec.channel_atoms(c, &sites, &counts).deuterium;
        spec.channel_envelope(c, &sites, &counts, &f).at(0) * 0.99f64.powi(d as i32)
    };
    let mut groups: HashMap<(String, u8), [Option<f64>; 3]> = HashMap::new();
    let seq_of: HashMap<(String, u8), String> = rows
        .iter()
        .map(|r| ((r.peptide.clone(), r.charge), r.peptide.clone()))
        .collect();
    for r in rows.iter().filter(|r| r.channel > 1) {
        if let Some(v) = r.log2_ratio {
            groups.entry((r.peptide.clone(), r.charge)).or_default()[r.channel as usize - 1] =
                Some(v);
        }
    }
    let designs: [[f64; 2]; 3] = [[0.0, 0.0], [-1.0, -2.0], [2.0, 3.0]];
    let (mut good, mut total) = (0usize, 0usize);
    for (key, v) in &groups {
        let (Some(m), Some(h)) = (v[1], v[2]) else {
            continue;
        };
        let seq: String = seq_of[key]
            .split('[')
            .enumerate()
            .map(|(i, p)| {
                if i == 0 {
                    p
                } else {
                    p.split_once(']').map_or(p, |x| x.1)
                }
            })
            .collect();
        let l0 = mono_share(&seq, 0);
        let mono = [
            m - (l0 / mono_share(&seq, 1)).log2(),
            h - (l0 / mono_share(&seq, 2)).log2(),
        ];
        let dev = designs
            .iter()
            .map(|d| (mono[0] - d[0]).abs().max((mono[1] - d[1]).abs()))
            .fold(f64::INFINITY, f64::min);
        total += 1;
        good += usize::from(dev < 0.03);
    }
    assert!(total >= 120, "{total} groups with both ratios");
    assert!(
        good as f64 >= 0.9 * total as f64,
        "{good} of {total} groups at a design ratio"
    );
}

/// A `main` and a semi-specific `widen` stage over the two silac2 runs with `--rescore`, written to
/// `s.*` in the returned directory; also returns the log.
fn staged_silac_search() -> (tempfile::TempDir, String) {
    let tmp = tempfile::tempdir().unwrap();
    let strategy = tmp.path().join("strategy.yaml");
    std::fs::write(
        &strategy,
        "strategy:\n  stages: [main, {kind: widen, name: semi, digestion: {termini: 1, \
         min_length: 6}}]\n",
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .arg("--spectrum")
        .arg(fixture("test-fixtures/silac_run1.mzML.gz"))
        .arg("--spectrum")
        .arg(fixture("test-fixtures/silac_run2.mzML.gz"))
        .arg("--database")
        .arg(fixture("test-fixtures/BSA.fasta"))
        .arg("--strategy")
        .arg(&strategy)
        .arg("--output-pin")
        .arg(tmp.path().join("s.pin"))
        .args(["--threads", "2", "--label", "silac2", "--rescore"])
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed:\n{log}");
    (tmp, log)
}

/// The rows of a tab-separated table as maps from column name to cell, `#` lines left out.
fn table_rows(path: &Path) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .map(|c| c.to_string())
                .zip(l.split('\t').map(str::to_string))
                .collect()
        })
        .collect()
}

#[test]
fn a_widen_stage_searches_the_label_and_writes_no_quantities() {
    let (tmp, log) = staged_silac_search();
    assert!(
        tmp.path().join("s.label.parquet").exists(),
        "the main stage quantifies: {log}"
    );
    let pin = std::fs::read_to_string(tmp.path().join("s.semi.pin")).unwrap();
    assert!(
        pin.contains("+8.01420") || pin.contains("[UNIMOD:259]"),
        "the stage searches the heavy lysine: {log}"
    );
    let stray: Vec<String> = std::fs::read_dir(tmp.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with("s.semi.label"))
        .collect();
    assert!(
        stray.is_empty(),
        "quantity tables of the widen stage: {stray:?}"
    );
}

#[test]
fn widen_stages_leave_the_per_run_q_values_of_the_main_run() {
    let (tmp, log) = staged_silac_search();
    let mut pooled: HashMap<String, f64> = HashMap::new();
    let mut moved = 0usize;
    for side in ["target", "decoy"] {
        let path = tmp.path().join(format!("s.percolator.{side}.psms.txt"));
        for row in table_rows(&path) {
            let q = row
                .get("pooled-q-value")
                .unwrap_or_else(|| panic!("{} holds pooled q-values only:\n{log}", path.display()));
            let q: f64 = q.parse().unwrap();
            moved += usize::from(row["q-value"].parse::<f64>().unwrap() != q);
            pooled.insert(row["PSMId"].clone(), q);
        }
    }
    assert!(moved > 0, "the q-value column is the per-run one");
    let combined = table_rows(&tmp.path().join("s.strategy.tsv"));
    let main: Vec<_> = combined.iter().filter(|r| r["Stage"] == "main").collect();
    assert!(!main.is_empty(), "{log}");
    for row in main {
        let q: f64 = row["stage-q-value"].parse().unwrap();
        assert!(
            (q - pooled[&row["PSMId"]]).abs() <= 1e-9,
            "the stages are combined on pooled q-values: {row:?}"
        );
    }
}
