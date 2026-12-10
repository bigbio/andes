//! The cross-link spectrum match table (`<base>.xl.csms.parquet`): one row per spectrum with a
//! cross-link spectrum match, target or decoy, with its run and retention time, both peptides
//! with their link sites, its scores and the q-values of the match, its residue pair and its
//! protein pair. It holds what `<base>.xl.tsv` holds that a later step needs, keyed by run and
//! spectrum, so that cross-link quantification can read the matches of a search from disk.
//! The retention-time alignment of the runs needs the linear peptides of each run as well,
//! which this table does not hold.

use std::path::Path;
use std::sync::Arc;

use arrow::array::{ArrayRef, BooleanArray, Float64Array, Int32Array, StringArray, UInt32Array};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::versioned::{read_table, write_table, ReadTable, TableVersion, BATCH_ROWS};

const TABLE: TableVersion = TableVersion {
    key: "andes.xl_csms.schema",
    version: "1.0",
    major: 1,
    what: "cross-link spectrum match table",
};

/// One peptide of a cross-link spectrum match.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct XlCsmSide {
    /// The bare sequence.
    pub peptide: String,
    /// The peptide with its modifications, without the link.
    pub peptidoform: String,
    /// The linked residue, 1-based within the peptide.
    pub site: u32,
    /// `nterm` or `cterm` for a link on a terminus, else the linked residue.
    pub site_kind: String,
    /// The score of the link site minus the best score of another link site of the peptide;
    /// null when the peptide has no other link site or the margin is not finite.
    pub site_margin: Option<f64>,
    /// The accessions of the peptide's proteins, joined by `;`.
    pub proteins: String,
    pub decoy: bool,
    /// The peptide's score in the spectrum; null when it is not finite.
    pub score: Option<f64>,
}

/// One cross-link spectrum match.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct XlCsmRow {
    /// The name of the spectrum file without its extensions (`a.mzML.gz` is `a`), as the `run`
    /// column of the cross-link quantification tables.
    pub run: String,
    /// The spectrum title, as the `spectrum` column of `<base>.xl.tsv`.
    pub spectrum: String,
    /// The `SpecId` of the match in `<base>.xl.pin` and the `spec_id` column of
    /// `<base>.xl.tsv`.
    pub spec_id: String,
    pub scan: Option<i32>,
    pub rt_s: Option<f64>,
    pub charge: u32,
    /// The neutral precursor mass the search matched: from the precursor m/z (moved to its MS1
    /// peak where the search did) and `charge`, with the run's mass calibration applied.
    pub precursor_mass: f64,
    /// The m/z of the monoisotopic ion of the matched pair at `charge`.
    pub mono_mz: f64,
    /// The isotope peak the precursor was picked on, relative to the monoisotopic one.
    pub isotope: i32,
    pub precursor_err_ppm: f64,
    pub crosslinker: String,
    /// `TT`, `TD` or `DD`.
    pub class: String,
    pub link: String,
    /// `full` or `half`: whether both peptides or one were found by their doublets.
    pub pair_kind: String,
    pub pair_score: f64,
    /// The score the q-values rank by, as `score_source` says; null when a rescoring model
    /// left the match unscored (it then has no q-value; `<base>.xl.tsv` writes `-inf`).
    pub score: Option<f64>,
    pub score_source: String,
    /// The search's own score, whatever `score` holds.
    pub search_score: Option<f64>,
    pub q_value: Option<f64>,
    /// The elemental formula of the cross-linked pair, both peptides and the intact link, as
    /// carbon, hydrogen, nitrogen, oxygen and sulfur counts (`formula_c` to `formula_s`). A
    /// linker defined by a mass alone counts as averagine atoms of that mass, and the heavy
    /// isotopes of an isotope-labelled linker count as their element; the isotope envelope
    /// that quantification traces leaves those heavy isotopes out, as fully enriched.
    pub formula: [u32; 5],
    pub alpha: XlCsmSide,
    pub beta: XlCsmSide,
    pub residue_pair: String,
    pub protein_pair: String,
    /// The q-values of the residue pair and of the protein pair of the match, as
    /// `<base>.xl.residue_pairs.tsv` and `<base>.xl.ppi.tsv` give them: decoy pairs have
    /// their own, so a reader that accepts cross-links also requires `class` `TT`. Null for a
    /// match without a `q_value` (unscored or `inter_ambiguous`), even when an eligible match
    /// shares its pair, and for the protein pair on links that are not inter-protein.
    pub residue_pair_q: Option<f64>,
    pub protein_pair_q: Option<f64>,
}

const FORMULA_COLUMNS: [&str; 5] = [
    "formula_c",
    "formula_h",
    "formula_n",
    "formula_o",
    "formula_s",
];

const SIDE_COLUMNS: [(&str, DataType, bool); 8] = [
    ("peptide", DataType::Utf8, false),
    ("peptidoform", DataType::Utf8, false),
    ("site", DataType::UInt32, false),
    ("site_kind", DataType::Utf8, false),
    ("site_margin", DataType::Float64, true),
    ("proteins", DataType::Utf8, false),
    ("decoy", DataType::Boolean, false),
    ("score", DataType::Float64, true),
];

fn schema() -> Schema {
    let text = |name: &str| Field::new(name, DataType::Utf8, false);
    let number = |name: &str| Field::new(name, DataType::Float64, false);
    let maybe = |name: &str| Field::new(name, DataType::Float64, true);
    let mut fields = vec![
        text("run"),
        text("spectrum"),
        text("spec_id"),
        Field::new("scan", DataType::Int32, true),
        maybe("rt_s"),
        Field::new("charge", DataType::UInt32, false),
        number("precursor_mass"),
        number("mono_mz"),
        Field::new("isotope", DataType::Int32, false),
        number("precursor_err_ppm"),
        text("crosslinker"),
        text("class"),
        text("link"),
        text("pair_kind"),
        number("pair_score"),
        maybe("score"),
        text("score_source"),
        maybe("search_score"),
        maybe("q_value"),
    ];
    fields.extend(FORMULA_COLUMNS.map(|c| Field::new(c, DataType::UInt32, false)));
    for side in ["alpha", "beta"] {
        fields.extend(
            SIDE_COLUMNS
                .iter()
                .map(|(c, t, null)| Field::new(format!("{side}_{c}"), t.clone(), *null)),
        );
    }
    fields.extend([
        text("residue_pair"),
        text("protein_pair"),
        maybe("residue_pair_q"),
        maybe("protein_pair_q"),
    ]);
    Schema::new(fields)
}

fn side_columns(rows: &[XlCsmRow], side: fn(&XlCsmRow) -> &XlCsmSide) -> Vec<ArrayRef> {
    let text = |f: fn(&XlCsmSide) -> &str| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(
            rows.iter().map(|r| f(side(r))),
        ))
    };
    let maybe = |f: fn(&XlCsmSide) -> Option<f64>| -> ArrayRef {
        Arc::new(rows.iter().map(|r| f(side(r))).collect::<Float64Array>())
    };
    vec![
        text(|s| &s.peptide),
        text(|s| &s.peptidoform),
        Arc::new(UInt32Array::from_iter_values(
            rows.iter().map(|r| side(r).site),
        )),
        text(|s| &s.site_kind),
        maybe(|s| s.site_margin),
        text(|s| &s.proteins),
        Arc::new(
            rows.iter()
                .map(|r| Some(side(r).decoy))
                .collect::<BooleanArray>(),
        ),
        maybe(|s| s.score),
    ]
}

fn batch(schema: &Arc<Schema>, rows: &[XlCsmRow]) -> Result<RecordBatch, String> {
    let text = |f: fn(&XlCsmRow) -> &str| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(rows.iter().map(f)))
    };
    let number = |f: fn(&XlCsmRow) -> f64| -> ArrayRef {
        Arc::new(Float64Array::from_iter_values(rows.iter().map(f)))
    };
    let maybe = |f: fn(&XlCsmRow) -> Option<f64>| -> ArrayRef {
        Arc::new(rows.iter().map(f).collect::<Float64Array>())
    };
    let mut cols: Vec<ArrayRef> = vec![
        text(|r| &r.run),
        text(|r| &r.spectrum),
        text(|r| &r.spec_id),
        Arc::new(rows.iter().map(|r| r.scan).collect::<Int32Array>()),
        maybe(|r| r.rt_s),
        Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.charge))),
        number(|r| r.precursor_mass),
        number(|r| r.mono_mz),
        Arc::new(Int32Array::from_iter_values(rows.iter().map(|r| r.isotope))),
        number(|r| r.precursor_err_ppm),
        text(|r| &r.crosslinker),
        text(|r| &r.class),
        text(|r| &r.link),
        text(|r| &r.pair_kind),
        number(|r| r.pair_score),
        maybe(|r| r.score),
        text(|r| &r.score_source),
        maybe(|r| r.search_score),
        maybe(|r| r.q_value),
    ];
    cols.extend((0..FORMULA_COLUMNS.len()).map(|k| -> ArrayRef {
        Arc::new(UInt32Array::from_iter_values(
            rows.iter().map(|r| r.formula[k]),
        ))
    }));
    cols.extend(side_columns(rows, |r| &r.alpha));
    cols.extend(side_columns(rows, |r| &r.beta));
    cols.extend([
        text(|r| &r.residue_pair),
        text(|r| &r.protein_pair),
        maybe(|r| r.residue_pair_q),
        maybe(|r| r.protein_pair_q),
    ]);
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

/// Write `rows` to `path`, beside it first and renamed into place.
pub fn write_xl_csms(path: &Path, rows: &[XlCsmRow]) -> Result<(), String> {
    let schema = Arc::new(schema());
    let batches = rows.chunks(BATCH_ROWS).map(|c| batch(&schema, c));
    write_table(path, &TABLE, TABLE.version, schema.clone(), batches, &[])
}

pub fn read_xl_csms(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &TABLE)
}

#[cfg(test)]
#[path = "tests/csms.rs"]
mod tests;
