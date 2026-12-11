//! The cross-link residue-pair quantity table (`<base>.xl.residue_pairs.quant.parquet`): one
//! row per residue pair, run and label, with the quantity of the residue pair in the run and
//! what it rests on. A label-free run has one row per residue pair and run, with a null label.

use std::path::Path;
use std::sync::Arc;

use arrow::array::{ArrayRef, Float64Array, StringArray, UInt32Array};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::versioned::{read_table, write_table, ReadTable, TableVersion, BATCH_ROWS};

const TABLE: TableVersion = TableVersion {
    key: "andes.xl_residue_pair_quant.schema",
    version: "1.1",
    major: 1,
    what: "cross-link residue-pair quantity table",
};

/// One residue pair in one run.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct XlResiduePairQuantRow {
    pub residue_pair: String,
    pub protein_pair: String,
    pub link: String,
    pub run: String,
    /// The reagent form of a labelled reagent family (for example `BS3-d4`) whose channel the
    /// row quantifies; null label-free.
    pub label: Option<String>,
    /// The sum of the accepted MS1 quantities of the charges of the residue pair's
    /// site-resolved elution group in the run; null when the run has none.
    pub quantity: Option<f64>,
    /// The accepted values behind `quantity`: all, those from an identification in the run
    /// and those transferred into it.
    pub n_values: u32,
    pub n_identified: u32,
    pub n_transferred: u32,
    /// The q-value of the residue pair's identification.
    pub residue_pair_q: f64,
}

fn schema() -> Schema {
    let text = |name: &str| Field::new(name, DataType::Utf8, false);
    let count = |name: &str| Field::new(name, DataType::UInt32, false);
    Schema::new(vec![
        text("residue_pair"),
        text("protein_pair"),
        text("link"),
        text("run"),
        Field::new("label", DataType::Utf8, true),
        Field::new("quantity", DataType::Float64, true),
        count("n_values"),
        count("n_identified"),
        count("n_transferred"),
        Field::new("residue_pair_q", DataType::Float64, false),
    ])
}

fn batch(schema: &Arc<Schema>, rows: &[XlResiduePairQuantRow]) -> Result<RecordBatch, String> {
    let text = |f: &dyn Fn(&XlResiduePairQuantRow) -> &str| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(rows.iter().map(f)))
    };
    let count = |f: &dyn Fn(&XlResiduePairQuantRow) -> u32| -> ArrayRef {
        Arc::new(UInt32Array::from_iter_values(rows.iter().map(f)))
    };
    let cols: Vec<ArrayRef> = vec![
        text(&|r| &r.residue_pair),
        text(&|r| &r.protein_pair),
        text(&|r| &r.link),
        text(&|r| &r.run),
        Arc::new(
            rows.iter()
                .map(|r| r.label.as_deref())
                .collect::<StringArray>(),
        ),
        Arc::new(rows.iter().map(|r| r.quantity).collect::<Float64Array>()),
        count(&|r| r.n_values),
        count(&|r| r.n_identified),
        count(&|r| r.n_transferred),
        Arc::new(Float64Array::from_iter_values(
            rows.iter().map(|r| r.residue_pair_q),
        )),
    ];
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

pub fn write_xl_residue_pair_quant(
    path: &Path,
    rows: &[XlResiduePairQuantRow],
) -> Result<(), String> {
    let schema = Arc::new(schema());
    let batches = rows.chunks(BATCH_ROWS).map(|c| batch(&schema, c));
    write_table(path, &TABLE, TABLE.version, schema.clone(), batches, &[])
}

pub fn read_xl_residue_pair_quant(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &TABLE)
}

#[cfg(test)]
mod tests {
    use arrow::array::Array;

    use super::*;
    use crate::versioned::column;

    #[test]
    fn rows_round_trip_with_a_run_without_a_value() {
        let t = tempfile::tempdir().unwrap();
        let p = t.path().join("c.xl.residue_pairs.quant.parquet");
        let found = XlResiduePairQuantRow {
            residue_pair: "P1:10 -- P1:40".into(),
            protein_pair: "P1 -- P1".into(),
            link: "intra".into(),
            run: "run1".into(),
            label: Some("BS3-d4".into()),
            quantity: Some(2.5e7),
            n_values: 3,
            n_identified: 1,
            n_transferred: 2,
            residue_pair_q: 0.004,
        };
        let missing = XlResiduePairQuantRow {
            run: "run2".into(),
            label: None,
            quantity: None,
            n_values: 0,
            n_identified: 0,
            n_transferred: 0,
            ..found.clone()
        };
        write_xl_residue_pair_quant(&p, &[found, missing]).unwrap();
        let back = read_xl_residue_pair_quant(&p).unwrap();
        assert_eq!(back.meta.get(TABLE.key).map(String::as_str), Some("1.1"));
        let b = &back.batches[0];
        assert_eq!(b.num_rows(), 2);
        let run = column::<StringArray>(b, "run", &p).unwrap();
        let quantity = column::<Float64Array>(b, "quantity", &p).unwrap();
        let transferred = column::<UInt32Array>(b, "n_transferred", &p).unwrap();
        assert_eq!((run.value(0), run.value(1)), ("run1", "run2"));
        let label = column::<StringArray>(b, "label", &p).unwrap();
        assert_eq!(label.value(0), "BS3-d4");
        assert!(label.is_null(1));
        assert_eq!(quantity.value(0), 2.5e7);
        assert!(quantity.is_null(1));
        assert_eq!((transferred.value(0), transferred.value(1)), (2, 0));
    }
}
