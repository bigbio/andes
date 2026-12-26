//! Goldens for the default DDA `--rescore` path: the rescored target and decoy PSMs, the protein
//! groups and the QPX PSM Parquet of one E. coli search. Each identity golden is (rows, digest
//! of every non-float column), so scores may move in the last digits while identities stay
//! pinned. Each full-byte golden digests every byte of the text outputs and every cell of the
//! Parquet, float columns included, so a change meant to be result-neutral must keep them.

use std::path::{Path, PathBuf};
use std::process::Command;

use arrow::array::{Array, RecordBatch};
use arrow::datatypes::DataType;
use arrow::util::display::array_value_to_string;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

type PathGolden = (usize, u64);

const RESCORE_TARGETS: PathGolden = (1683, 0xac8c14f7cf273f42);
const RESCORE_DECOYS: PathGolden = (1665, 0xf3f398d9a3f7426e);
const PROTEIN_GROUPS: PathGolden = (1282, 0xb4732d76ac732015);
const QPX_PSMS: PathGolden = (3348, 0x5d1619b16b662b8e);

const RESCORE_TARGETS_BYTES: u64 = 0xe5080fe6d5fd745a;
const RESCORE_DECOYS_BYTES: u64 = 0x30af39f2406220e1;
const PROTEIN_GROUPS_BYTES: u64 = 0x9c6be2192364bb25;
const QPX_PSMS_BYTES: u64 = 0x83b435b3fcdc1d74;

const BYTE_GOLDEN_NAMES: [&str; 4] = [
    "RESCORE_TARGETS_BYTES",
    "RESCORE_DECOYS_BYTES",
    "PROTEIN_GROUPS_BYTES",
    "QPX_PSMS_BYTES",
];

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("canonicalize workspace root")
}

fn is_float_field(v: &str) -> bool {
    v.parse::<f64>().is_ok() && v.parse::<i64>().is_err()
}

fn float_columns(rows: &[String]) -> Vec<bool> {
    let mut float = Vec::new();
    for row in rows {
        for (i, v) in row.split('\t').enumerate() {
            if i >= float.len() {
                float.resize(i + 1, false);
            }
            float[i] |= is_float_field(v);
        }
    }
    float
}

fn identity_digest(header: &str, rows: &[String]) -> (usize, u64) {
    let float = float_columns(rows);
    let mut projected: Vec<String> = rows
        .iter()
        .map(|row| {
            row.split('\t')
                .enumerate()
                .filter(|(i, _)| !float[*i])
                .map(|(_, v)| v)
                .collect::<Vec<&str>>()
                .join("\t")
        })
        .collect();
    projected.sort();
    let mut h = model::hash::FNV1A64_OFFSET;
    let mut feed = |bytes: &[u8]| h = model::hash::fnv1a64_extend(h, bytes);
    feed(header.as_bytes());
    feed(b"\n");
    for row in &projected {
        feed(row.as_bytes());
        feed(b"\n");
    }
    (rows.len(), h)
}

fn text_digest(path: &Path) -> PathGolden {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    let mut lines = text.lines();
    let header = lines.next().expect("header line");
    let rows: Vec<String> = lines.map(str::to_string).collect();
    identity_digest(header, &rows)
}

fn batch_rows(batch: &RecordBatch, keep: &[usize]) -> Vec<(String, String)> {
    (0..batch.num_rows())
        .map(|r| {
            let mut key = String::new();
            let mut row = String::new();
            for (n, &c) in keep.iter().enumerate() {
                let col = batch.column(c);
                let v = if col.is_null(r) {
                    String::new()
                } else {
                    array_value_to_string(col, r).expect("format cell")
                };
                if n == 0 {
                    key = v.clone();
                }
                if n > 0 {
                    row.push('\t');
                }
                row.push_str(&v);
            }
            (key, row)
        })
        .collect()
}

fn parquet_digest(path: &Path) -> PathGolden {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).expect("parquet reader");
    let schema = builder.schema().clone();
    let keep: Vec<usize> = schema
        .fields()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            matches!(
                f.data_type(),
                DataType::Utf8
                    | DataType::LargeUtf8
                    | DataType::Boolean
                    | DataType::Int8
                    | DataType::Int16
                    | DataType::Int32
                    | DataType::Int64
                    | DataType::UInt8
                    | DataType::UInt16
                    | DataType::UInt32
                    | DataType::UInt64
            )
        })
        .map(|(i, _)| i)
        .collect();
    assert!(
        matches!(
            schema.field(keep[0]).data_type(),
            DataType::Utf8 | DataType::LargeUtf8
        ),
        "the first digested column must be the first string column"
    );
    let header: Vec<&str> = keep.iter().map(|&i| schema.field(i).name().as_str()).collect();
    let mut rows: Vec<(String, String)> = Vec::new();
    for batch in builder.build().expect("parquet batches") {
        rows.extend(batch_rows(&batch.expect("read batch"), &keep));
    }
    rows.sort();
    let rows: Vec<String> = rows.into_iter().map(|(_, row)| row).collect();
    identity_digest(&header.join("\t"), &rows)
}

/// FNV-1a digest of every byte of a file.
fn file_bytes_digest(path: &Path) -> u64 {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    model::hash::fnv1a64_extend(model::hash::FNV1A64_OFFSET, &bytes)
}

/// FNV-1a digest of a Parquet file's schema and every cell of every column in file order,
/// floats included (formatted as the shortest text that reads back to the same value). The
/// cells are digested rather than the file bytes, so the writer's version string does not
/// enter the golden.
fn parquet_cells_digest(path: &Path) -> u64 {
    let file = std::fs::File::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).expect("parquet reader");
    let schema = builder.schema().clone();
    let mut h = model::hash::FNV1A64_OFFSET;
    for f in schema.fields() {
        h = model::hash::fnv1a64_extend(h, format!("{}:{}\t", f.name(), f.data_type()).as_bytes());
    }
    h = model::hash::fnv1a64_extend(h, b"\n");
    for batch in builder.build().expect("parquet batches") {
        let batch = batch.expect("read batch");
        let all: Vec<usize> = (0..batch.num_columns()).collect();
        for (_, row) in batch_rows(&batch, &all) {
            h = model::hash::fnv1a64_extend(h, row.as_bytes());
            h = model::hash::fnv1a64_extend(h, b"\n");
        }
    }
    h
}

struct RescoreGoldens {
    identity: [PathGolden; 4],
    bytes: [u64; 4],
}

fn run_rescore(threads: usize, dir: &Path) -> RescoreGoldens {
    let qpx = dir.join("qpx");
    let output = Command::new(env!("CARGO_BIN_EXE_andes"))
        .current_dir(workspace_root())
        .args([
            "--spectrum",
            "test-fixtures/test.mgf.gz",
            "--database",
            "test-fixtures/ecoli.fasta",
            "--fragmentation",
            "HCD",
            "--fragment-tol-ppm",
            "20",
            "--predict",
            "none",
            "--max-missed-cleavages",
            "1",
            "--top-n",
            "10",
            "--rescore",
        ])
        .arg("--output-pin")
        .arg(dir.join("run.pin"))
        .arg("--output-parquet")
        .arg(&qpx)
        .args(["--threads", &threads.to_string()])
        .output()
        .expect("spawn andes");
    assert!(
        output.status.success(),
        "andes --rescore --threads {threads} failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let targets = dir.join("run.percolator.target.psms.txt");
    let decoys = dir.join("run.percolator.decoy.psms.txt");
    let groups = dir.join("run.protein_groups.tsv");
    let psms = qpx.join("psms.parquet");
    RescoreGoldens {
        identity: [
            text_digest(&targets),
            text_digest(&decoys),
            text_digest(&groups),
            parquet_digest(&psms),
        ],
        bytes: [
            file_bytes_digest(&targets),
            file_bytes_digest(&decoys),
            file_bytes_digest(&groups),
            parquet_cells_digest(&psms),
        ],
    }
}

fn show_bytes(found: &[u64; 4]) -> String {
    BYTE_GOLDEN_NAMES
        .iter()
        .zip(found)
        .map(|(n, digest)| format!("const {n}: u64 = {digest:#018x};"))
        .collect::<Vec<_>>()
        .join("\n")
}

fn show(found: &[PathGolden; 4]) -> String {
    let names = ["RESCORE_TARGETS", "RESCORE_DECOYS", "PROTEIN_GROUPS", "QPX_PSMS"];
    names
        .iter()
        .zip(found)
        .map(|(n, (rows, digest))| format!("const {n}: PathGolden = ({rows}, {digest:#x});"))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
#[ignore = "runs a full E. coli search with rescoring"]
fn ecoli_rescore_path_matches_golden() {
    let dir = tempfile::tempdir().expect("tempdir");
    let found = run_rescore(1, dir.path()).identity;
    let golden = [RESCORE_TARGETS, RESCORE_DECOYS, PROTEIN_GROUPS, QPX_PSMS];
    assert_eq!(
        found,
        golden,
        "(rows, digest) differ from the goldens; found:\n{}",
        show(&found)
    );
}

#[test]
#[ignore = "runs a full E. coli search with rescoring"]
fn ecoli_rescore_path_matches_full_byte_golden() {
    let dir = tempfile::tempdir().expect("tempdir");
    let found = run_rescore(1, dir.path()).bytes;
    let golden = [
        RESCORE_TARGETS_BYTES,
        RESCORE_DECOYS_BYTES,
        PROTEIN_GROUPS_BYTES,
        QPX_PSMS_BYTES,
    ];
    assert_eq!(
        found,
        golden,
        "full-byte digests differ from the goldens; pin:\n{}",
        show_bytes(&found)
    );
}

#[test]
#[ignore = "runs a full E. coli search with rescoring"]
fn ecoli_rescore_path_is_thread_stable() {
    let one = tempfile::tempdir().expect("tempdir");
    let four = tempfile::tempdir().expect("tempdir");
    let single = run_rescore(1, one.path());
    let multi = run_rescore(4, four.path());
    assert_eq!(
        single.identity,
        multi.identity,
        "--threads 4 differs from --threads 1; 1 thread:\n{}\n4 threads:\n{}",
        show(&single.identity),
        show(&multi.identity)
    );
    assert_eq!(
        single.bytes,
        multi.bytes,
        "--threads 4 differs from --threads 1 in full bytes; 1 thread:\n{}\n4 threads:\n{}",
        show_bytes(&single.bytes),
        show_bytes(&multi.bytes)
    );
}

#[test]
#[ignore = "runs a full E. coli search with rescoring"]
fn ecoli_rescore_path_reports_fdr_levels() {
    let dir = tempfile::tempdir().expect("tempdir");
    run_rescore(1, dir.path());
    let log = dir.path().join("run.statistics.log");
    let text = std::fs::read_to_string(&log).expect("statistics log exists");
    assert!(!text.is_empty(), "run.statistics.log is empty");
    for title in ["Inputs", "Parameters", "Stages", "Counts", "Software", "Methods", "References"]
    {
        let header = format!("──────── {title} ────────");
        assert!(text.contains(&header), "no {header} in run.statistics.log:\n{text}");
    }
    let fasta = workspace_root().join("test-fixtures/ecoli.fasta");
    let sha = search::decoy::file_sha256(&fasta).expect("hash the fixture FASTA");
    let database = text
        .lines()
        .skip_while(|l| !l.trim_start().starts_with("database"))
        .nth(1)
        .unwrap_or_default();
    assert!(database.contains(&format!("sha256 {sha}")), "database checksum line: {database}");
    assert!(text.contains("Percolator ["), "no Percolator citation in:\n{text}");
    let parquet = std::fs::File::open(dir.path().join("run.statistics.parquet"))
        .expect("run.statistics.parquet exists");
    let rows: usize = ParquetRecordBatchReaderBuilder::try_new(parquet)
        .expect("read run.statistics.parquet")
        .build()
        .expect("parquet batches")
        .map(|b| b.expect("read batch").num_rows())
        .sum();
    assert!(rows > 100, "run.statistics.parquet has {rows} rows; every parameter is a row");
}
