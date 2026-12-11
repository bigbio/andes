//! `--xl "BS3; BS3-d4" --lfq` on the synthetic labelled cross-link run of
//! `scripts/make_quant_fixtures.py --xl-label`: 30 BSA K-K cross-links at H:L 1:2, the heavy
//! channel 3 s earlier, each channel of each charge identified with probability 0.7.

use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::Command;

use arrow::array::{Array, Float64Array, StringArray, UInt32Array};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

/// One row of `<base>.xl.features.parquet`, with the columns this test reads.
struct Row {
    precursor: String,
    run: String,
    channel: Option<u32>,
    label: Option<String>,
    status: Option<String>,
    quantity: Option<f64>,
    log2_ratio: Option<f64>,
    shift_level: Option<String>,
}

/// The rows of the feature table and its key-value metadata.
fn read_features(path: &Path) -> (Vec<Row>, BTreeMap<String, String>) {
    let file = File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
    let metadata = builder
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .map(|kv| {
            kv.iter()
                .filter_map(|e| Some((e.key.clone(), e.value.clone()?)))
                .collect()
        })
        .unwrap_or_default();
    let mut rows = Vec::new();
    for batch in builder.build().unwrap() {
        let b = batch.unwrap();
        let col = |n: &str| b.column(b.schema().index_of(n).unwrap()).clone();
        let text = |n: &str| {
            col(n)
                .as_any()
                .downcast_ref::<StringArray>()
                .unwrap()
                .clone()
        };
        let float = |n: &str| {
            col(n)
                .as_any()
                .downcast_ref::<Float64Array>()
                .unwrap()
                .clone()
        };
        let (precursor, run, label, status, shift_level) = (
            text("precursor"),
            text("run"),
            text("label"),
            text("channel_status"),
            text("rt_shift_level"),
        );
        let (quantity, ratio) = (float("quantity"), float("log2_ratio"));
        let channel = col("channel");
        let channel = channel.as_any().downcast_ref::<UInt32Array>().unwrap();
        let opt_text = |a: &StringArray, i: usize| (!a.is_null(i)).then(|| a.value(i).to_string());
        let opt_float = |a: &Float64Array, i: usize| (!a.is_null(i)).then(|| a.value(i));
        for i in 0..b.num_rows() {
            rows.push(Row {
                precursor: precursor.value(i).to_string(),
                run: run.value(i).to_string(),
                channel: (!channel.is_null(i)).then(|| channel.value(i)),
                label: opt_text(&label, i),
                status: opt_text(&status, i),
                quantity: opt_float(&quantity, i),
                log2_ratio: opt_float(&ratio, i),
                shift_level: opt_text(&shift_level, i),
            });
        }
    }
    (rows, metadata)
}

#[test]
fn a_labelled_reagent_pair_is_quantified_as_two_channels() {
    let tmp = tempfile::tempdir().unwrap();
    let pin = tmp.path().join("s.pin");
    let out = Command::new(env!("CARGO_BIN_EXE_andes"))
        .args([
            "--spectrum",
            fixture("test-fixtures/xl_label_run1.mzML.gz")
                .to_str()
                .unwrap(),
            "--database",
            fixture("test-fixtures/BSA.fasta").to_str().unwrap(),
            "--threads",
            "2",
            "--output-pin",
            pin.to_str().unwrap(),
            "--xl",
            "BS3; BS3-d4",
            "--lfq",
            "--xl-fdr",
            "0.1",
        ])
        .output()
        .expect("run andes");
    let log = String::from_utf8_lossy(&out.stderr).to_string();
    assert!(out.status.success(), "andes failed:\n{log}");

    assert!(
        log.contains(
            "quantification: labelled reagent family DSS: channel 1 DSS (+138.068 Da), \
             channel 2 DSS-d4 (+142.093 Da); 2H enrichment 0.99"
        ),
        "the banner names the family and its channels:\n{log}"
    );

    let (rows, metadata) = read_features(&tmp.path().join("s.xl.features.parquet"));
    assert_eq!(
        metadata.get("andes.xl_features.schema").map(String::as_str),
        Some("1.3")
    );
    assert_eq!(
        metadata
            .get("andes.xl_features.channels")
            .map(String::as_str),
        Some("1: DSS\n2: DSS-d4")
    );
    let shifts = metadata
        .get("andes.xl_features.channel_shifts")
        .unwrap_or_else(|| panic!("no channel shifts: {metadata:?}"));
    let fields: Vec<&str> = shifts.split('\t').collect();
    assert_eq!(fields.len(), 5, "one run, one heavy channel: {shifts:?}");
    assert_eq!(
        (fields[0], fields[1], fields[4]),
        ("xl_label_run1", "DSS-d4", "run")
    );
    let shift: f64 = fields[2].parse().unwrap();
    assert!(
        (shift + 3.0).abs() < 1.0,
        "the heavy channel elutes 3 s earlier, learnt {shift} s"
    );

    let mut channels: BTreeMap<(&str, &str), Vec<u32>> = BTreeMap::new();
    for r in &rows {
        channels
            .entry((r.precursor.as_str(), r.run.as_str()))
            .or_default()
            .push(r.channel.unwrap_or(0));
    }
    assert!(
        channels.len() >= 40,
        "{} precursors:\n{log}",
        channels.len()
    );
    for (key, c) in &channels {
        assert_eq!(c, &[1, 2], "{key:?} has one row per channel, in order");
    }
    for r in &rows {
        let expected = if r.channel == Some(1) {
            "DSS"
        } else {
            "DSS-d4"
        };
        assert_eq!(r.label.as_deref(), Some(expected));
        if r.channel == Some(1) {
            assert!(r.log2_ratio.is_none(), "channel 1 is the ratio reference");
            assert!(r.shift_level.is_none(), "channel 1 has no shift");
        } else if r.log2_ratio.is_some() {
            assert!(
                matches!(r.shift_level.as_deref(), Some("ion" | "run")),
                "a ratio is fitted at the ion's own shift or the run's: {:?}",
                r.shift_level
            );
        }
        if r.status.is_none() {
            assert!(r.quantity.is_none() && r.log2_ratio.is_none());
        }
    }
    let unidentified = rows.iter().filter(|r| r.status.is_none()).count();
    assert!(
        unidentified > 0,
        "the fixture leaves some channels unidentified"
    );

    let mut ratios: Vec<f64> = rows.iter().filter_map(|r| r.log2_ratio).collect();
    assert!(ratios.len() >= 20, "{} ratios:\n{log}", ratios.len());
    ratios.sort_by(f64::total_cmp);
    let median = ratios[ratios.len() / 2];
    assert!(
        (median + 1.0).abs() < 0.1,
        "H:L 1:2 gives a median log2 ratio of {median}"
    );

    let stats = std::fs::read_to_string(tmp.path().join("s.statistics.log"))
        .expect("an XL search writes s.statistics.log");
    for linker in ["DSS", "DSS-d4"] {
        assert!(
            stats
                .lines()
                .any(|l| l.starts_with(&format!("  CSM {linker}: "))),
            "statistics.log has the line of {linker}:\n{stats}"
        );
    }
}
