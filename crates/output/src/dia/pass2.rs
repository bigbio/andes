//! Per-run DIA pass-2 table: one row per nominated precursor (targets and decoys) with its
//! pass-2 evidence columns and its quantities. Written by `andes --dia` and read by the
//! study-level steps.
//!
//! Schema 1.1 adds the quantity columns [`QUANT_COLUMNS`] (nullable; a 1.0 table reads as
//! having no quantities). They are kept apart from the evidence features, so they never enter
//! the precursor PIN or the learned score. Schema 1.2 adds the per-ion quantity columns
//! [`ION_QUANT_COLUMNS`] (one list per row, empty for a row without per-ion quantities; an
//! older table reads as having none). Schema 1.3 has the columns of 1.2, but its quantities are
//! taken over the window moved onto the best co-eluting ions, so a 1.2 and a 1.3 table measure
//! different quantities. Schema 1.4 adds each ion's m/z and predicted intensity
//! ([`ION_IDENTITY_COLUMNS`]) and each row's quantity-window place ([`PLACE_COLUMNS`]), so the
//! study can find ions shared between precursors; a 1.3 table reads as having none of them and
//! its study quantities treat every ion as unshared. Schema 1.5 adds each ion's own share in
//! its window's mixture ([`ION_OWN_COLUMN`]); a 1.4 table reads it as NaN (no share). Schema 1.6
//! has the columns of 1.5, but `andes quant extract` moves a target row's quantity window onto
//! the row's anchor (its RT expected from the study's other runs) where its ions co-elute better
//! there, so a 1.5 and a 1.6 transfer table measure different quantities. Schema 2.0 adds the
//! pass-2 evidence features `p2_ref_cor`, `p2_pair_med`, `p2_cos_sum`, `p2_cos_clip`,
//! `p2_ppm_rms`, `p2_ppm_mean`, `p2_ppm_cyc`, `p2_ms1_cos`, `p2_ms1_ppm` and `p2_llr_max`, and a
//! study run's table carries the precursors that passed its search and its fragment tolerance in
//! the metadata, which `andes quant finalize` needs. A 1.x table is rejected when opened; search
//! the run again with this andes to regenerate it. A study's runs must share one version
//! ([`DIA_PASS2_SCHEMA_KEY`]).

use std::fs::File;
use std::path::Path;
use std::sync::Arc;

use arrow::array::{
    Array, ArrayRef, BooleanArray, Float32Array, Float64Array, ListArray, StringArray, UInt32Array,
    UInt8Array,
};
use arrow::buffer::OffsetBuffer;
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ProjectionMask;

use crate::versioned::{write_table, TableVersion, BATCH_ROWS};

pub const DIA_PASS2_SCHEMA_MAJOR: u32 = 2;
/// Metadata key of the table's schema version.
pub const DIA_PASS2_SCHEMA_KEY: &str = "andes.dia_pass2.schema";
const SCHEMA_VERSION: &str = "2.0";
const TABLE: TableVersion = TableVersion {
    key: DIA_PASS2_SCHEMA_KEY,
    version: SCHEMA_VERSION,
    major: DIA_PASS2_SCHEMA_MAJOR,
    what: "DIA pass-2 table",
};
const META: [&str; 8] = [
    "spec_id", "run", "decoy", "charge", "peptide", "proteins", "seq", "prec_mz",
];
/// Quantity columns of the table: the fragment quantity, the MS1 quantity and the number of
/// fragments the fragment quantity sums.
pub const QUANT_COLUMNS: [&str; 3] = ["quant_frag", "quant_ms1", "quant_n_frag"];
/// Per-ion quantity columns: each ion's area above background, its background per cycle and
/// its correlation with the other ions' summed trace.
pub const ION_QUANT_COLUMNS: [&str; 3] = ["quant_ion_area", "quant_ion_background", "quant_ion_corr"];
/// Per-ion identity columns (schema 1.4): each ion's m/z (Th) and its predicted intensity.
pub const ION_IDENTITY_COLUMNS: [&str; 2] = ["quant_ion_mz", "quant_ion_pred"];
/// Per-ion own share in the window's mixture (schema 1.5): the ion's deconvolved area over its
/// area above background, at most 1; NaN without a mixture fit.
pub const ION_OWN_COLUMN: &str = "quant_ion_own";
/// Per-row place of the quantity window (schema 1.4): the run's isolation window index and the
/// first and last retention time (minutes) of the window; null without a quantity window.
pub const PLACE_COLUMNS: [&str; 3] = ["quant_window", "quant_rt_lo", "quant_rt_hi"];

/// Where a row's quantities were taken: the run's isolation window (index) and the retention
/// time range (minutes) of its quantity window.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuantPlace {
    pub window: u32,
    pub rt_min: [f32; 2],
}

/// One ion of a row: area above background, background per cycle, co-elution correlation,
/// m/z (Th), predicted intensity (NaN m/z and intensity in a table below schema 1.4) and own
/// share in the window's mixture (NaN without one, and in a table below schema 1.5).
pub type IonRow = (f32, f32, f32, f64, f32, f32);

/// Per-ion quantities of every row, flattened: the ions of row `i` are
/// `offsets[i]..offsets[i + 1]` of `area`, `background`, `corr`, `mz`, `pred` and `own`, in the row's
/// predicted intensity order. Empty `offsets` means the table has none.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IonQuantities {
    pub offsets: Vec<usize>,
    pub area: Vec<f32>,
    pub background: Vec<f32>,
    pub corr: Vec<f32>,
    pub mz: Vec<f64>,
    pub pred: Vec<f32>,
    pub own: Vec<f32>,
}

impl IonQuantities {
    /// Appends one row's ions.
    pub fn push_row(&mut self, ions: impl IntoIterator<Item = IonRow>) {
        if self.offsets.is_empty() {
            self.offsets.push(0);
        }
        for (a, b, c, m, p, o) in ions {
            self.area.push(a);
            self.background.push(b);
            self.corr.push(c);
            self.mz.push(m);
            self.pred.push(p);
            self.own.push(o);
        }
        self.offsets.push(self.area.len());
    }

    /// The ion range of row `i`; empty when the table has no per-ion quantities.
    pub fn row(&self, i: usize) -> std::ops::Range<usize> {
        match (self.offsets.get(i), self.offsets.get(i + 1)) {
            (Some(&a), Some(&b)) => a..b,
            _ => 0..0,
        }
    }

    /// Rows the offsets describe.
    pub fn rows(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }
}

/// Column-wise pass-2 rows; `features` hold the evidence columns in a fixed order. The
/// quantity vectors are either empty (no quantities: written as nulls) or one value per row.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Pass2Table {
    pub spec_id: Vec<String>,
    pub run: Vec<u32>,
    pub decoy: Vec<bool>,
    pub charge: Vec<u8>,
    pub peptide: Vec<String>,
    pub proteins: Vec<String>,
    pub seq: Vec<String>,
    pub prec_mz: Vec<f64>,
    pub features: Vec<(String, Vec<f32>)>,
    /// Fragment quantity of the row in its run; `None` without a contained elution peak.
    pub quant_frag: Vec<Option<f64>>,
    /// MS1 quantity (monoisotopic and M+1 traces over the same window); `None` without signal.
    pub quant_ms1: Vec<Option<f64>>,
    /// Fragments summed into `quant_frag` (0 when it is `None`).
    pub quant_n_frag: Vec<u8>,
    /// Per-ion quantities; empty (no rows) or one entry per row.
    pub quant_ions: IonQuantities,
    /// Quantity-window place of each row; empty (none) or one entry per row.
    pub quant_place: Vec<Option<QuantPlace>>,
    /// Fragment m/z tolerance (ppm) the quantities of a one-run table were traced with; `None`
    /// for a table of several runs or one read back from parquet (not stored in the columns).
    pub frag_ppm: Option<f64>,
}

impl Pass2Table {
    pub fn len(&self) -> usize {
        self.run.len()
    }

    pub fn is_empty(&self) -> bool {
        self.run.is_empty()
    }

    pub fn feature(&self, name: &str) -> Option<&[f32]> {
        self.features
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, v)| v.as_slice())
    }
}

fn schema(features: &[(String, Vec<f32>)]) -> Arc<Schema> {
    let mut fields = vec![
        Field::new("spec_id", DataType::Utf8, false),
        Field::new("run", DataType::UInt32, false),
        Field::new("decoy", DataType::Boolean, false),
        Field::new("charge", DataType::UInt8, false),
        Field::new("peptide", DataType::Utf8, false),
        Field::new("proteins", DataType::Utf8, false),
        Field::new("seq", DataType::Utf8, false),
        Field::new("prec_mz", DataType::Float64, false),
    ];
    fields.extend(
        features
            .iter()
            .map(|(n, _)| Field::new(n.as_str(), DataType::Float32, false)),
    );
    fields.extend([
        Field::new(QUANT_COLUMNS[0], DataType::Float64, true),
        Field::new(QUANT_COLUMNS[1], DataType::Float64, true),
        Field::new(QUANT_COLUMNS[2], DataType::UInt8, false),
    ]);
    fields.extend(ION_QUANT_COLUMNS.map(|n| Field::new(n, ion_list_type(DataType::Float32), false)));
    fields.push(Field::new(ION_IDENTITY_COLUMNS[0], ion_list_type(DataType::Float64), false));
    fields.push(Field::new(ION_IDENTITY_COLUMNS[1], ion_list_type(DataType::Float32), false));
    fields.push(Field::new(ION_OWN_COLUMN, ion_list_type(DataType::Float32), false));
    fields.push(Field::new(PLACE_COLUMNS[0], DataType::UInt32, true));
    fields.extend(PLACE_COLUMNS[1..].iter().map(|n| Field::new(*n, DataType::Float32, true)));
    Arc::new(Schema::new(fields))
}

fn ion_list_type(item: DataType) -> DataType {
    DataType::List(Arc::new(Field::new_list_field(item, false)))
}

/// One per-ion column of rows `r` as a list array (empty lists without per-ion quantities).
fn ion_list<T: Copy>(
    q: &IonQuantities,
    values: &[T],
    r: std::ops::Range<usize>,
    item: DataType,
    array: impl Fn(Vec<T>) -> ArrayRef,
) -> Result<ArrayRef, String> {
    let (offsets, vals): (Vec<i32>, Vec<T>) = if q.offsets.is_empty() {
        (vec![0; r.len() + 1], Vec::new())
    } else {
        let base = q.offsets[r.start];
        let end = q.offsets[r.end];
        let offsets = q.offsets[r.start..=r.end]
            .iter()
            .map(|&o| i32::try_from(o - base).map_err(|e| e.to_string()))
            .collect::<Result<_, _>>()?;
        (offsets, values[base..end].to_vec())
    };
    let field = Arc::new(Field::new_list_field(item, false));
    let list = ListArray::try_new(field, OffsetBuffer::new(offsets.into()), array(vals), None)
        .map_err(|e| e.to_string())?;
    Ok(Arc::new(list))
}

pub fn write_pass2(path: &Path, t: &Pass2Table) -> Result<(), String> {
    write_pass2_with(path, t, &[])
}

/// Writes a pass-2 table with extra key-value metadata (e.g. the rescoring settings of a run).
pub fn write_pass2_with(path: &Path, t: &Pass2Table, meta: &[(&str, String)]) -> Result<(), String> {
    let sch = schema(&t.features);
    let n = t.len();
    for (name, len) in [
        (QUANT_COLUMNS[0], t.quant_frag.len()),
        (QUANT_COLUMNS[1], t.quant_ms1.len()),
        (QUANT_COLUMNS[2], t.quant_n_frag.len()),
    ] {
        if len != 0 && len != n {
            return Err(format!(
                "{}: {name} has {len} values for {n} rows",
                path.display()
            ));
        }
    }
    let q = &t.quant_ions;
    if !q.offsets.is_empty()
        && (q.rows() != n
            || q.area.len() != q.background.len()
            || q.area.len() != q.corr.len()
            || q.area.len() != q.mz.len()
            || q.area.len() != q.pred.len()
            || q.area.len() != q.own.len()
            || q.offsets.first() != Some(&0)
            || q.offsets.windows(2).any(|w| w[1] < w[0])
            || q.offsets.last() != Some(&q.area.len()))
    {
        return Err(format!(
            "{}: per-ion quantities describe {} rows for {n} rows",
            path.display(),
            q.rows()
        ));
    }
    if !t.quant_place.is_empty() && t.quant_place.len() != n {
        return Err(format!(
            "{}: {} quantity-window places for {n} rows",
            path.display(),
            t.quant_place.len()
        ));
    }
    let opt = |v: &[Option<f64>], r: std::ops::Range<usize>| -> ArrayRef {
        if v.is_empty() {
            Arc::new(Float64Array::from(vec![None; r.len()]))
        } else {
            Arc::new(Float64Array::from(v[r].to_vec()))
        }
    };
    let batches = (0..n.div_ceil(BATCH_ROWS).max(1)).map(|b| {
        let r = b * BATCH_ROWS..((b + 1) * BATCH_ROWS).min(n);
        let mut cols: Vec<ArrayRef> = vec![
            Arc::new(StringArray::from_iter_values(t.spec_id[r.clone()].iter())),
            Arc::new(UInt32Array::from(t.run[r.clone()].to_vec())),
            Arc::new(BooleanArray::from(t.decoy[r.clone()].to_vec())),
            Arc::new(UInt8Array::from(t.charge[r.clone()].to_vec())),
            Arc::new(StringArray::from_iter_values(t.peptide[r.clone()].iter())),
            Arc::new(StringArray::from_iter_values(t.proteins[r.clone()].iter())),
            Arc::new(StringArray::from_iter_values(t.seq[r.clone()].iter())),
            Arc::new(Float64Array::from(t.prec_mz[r.clone()].to_vec())),
        ];
        cols.extend(
            t.features
                .iter()
                .map(|(_, v)| Arc::new(Float32Array::from(v[r.clone()].to_vec())) as ArrayRef),
        );
        cols.push(opt(&t.quant_frag, r.clone()));
        cols.push(opt(&t.quant_ms1, r.clone()));
        cols.push(Arc::new(UInt8Array::from(if t.quant_n_frag.is_empty() {
            vec![0; r.len()]
        } else {
            t.quant_n_frag[r.clone()].to_vec()
        })));
        let f32_list = |v: Vec<f32>| Arc::new(Float32Array::from(v)) as ArrayRef;
        for values in [&q.area, &q.background, &q.corr] {
            cols.push(ion_list(q, values, r.clone(), DataType::Float32, f32_list)?);
        }
        cols.push(ion_list(q, &q.mz, r.clone(), DataType::Float64, |v| {
            Arc::new(Float64Array::from(v)) as ArrayRef
        })?);
        cols.push(ion_list(q, &q.pred, r.clone(), DataType::Float32, f32_list)?);
        cols.push(ion_list(q, &q.own, r.clone(), DataType::Float32, f32_list)?);
        let place = |i: usize| t.quant_place.get(i).copied().flatten();
        cols.push(Arc::new(UInt32Array::from(r.clone().map(|i| place(i).map(|p| p.window)).collect::<Vec<_>>())));
        for k in 0..2 {
            cols.push(Arc::new(Float32Array::from(
                r.clone().map(|i| place(i).map(|p| p.rt_min[k])).collect::<Vec<_>>(),
            )));
        }
        RecordBatch::try_new(sch.clone(), cols).map_err(|e| e.to_string())
    });
    write_table(path, &TABLE, SCHEMA_VERSION, sch.clone(), batches, meta)
}

/// Opens a pass-2 table and checks its schema version.
fn open(path: &Path) -> Result<ParquetRecordBatchReaderBuilder<File>, String> {
    let err = |e: &dyn std::fmt::Display| format!("{}: {e}", path.display());
    let f = File::open(path).map_err(|e| err(&e))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(f).map_err(|e| err(&e))?;
    let version = builder
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .and_then(|kv| kv.iter().find(|k| k.key == TABLE.key))
        .and_then(|k| k.value.clone())
        .ok_or_else(|| format!("{}: not a {}", path.display(), TABLE.what))?;
    let major: u32 = version
        .split('.')
        .next()
        .and_then(|m| m.parse().ok())
        .unwrap_or(0);
    if major != DIA_PASS2_SCHEMA_MAJOR {
        return Err(format!(
            "{}: {} schema {version}, this andes reads {DIA_PASS2_SCHEMA_MAJOR}.x; search \
             the run again with this andes to regenerate it",
            path.display(),
            TABLE.what
        ));
    }
    Ok(builder)
}

/// The key-value metadata of a pass-2 table.
pub fn read_pass2_meta(path: &Path) -> Result<Vec<(String, String)>, String> {
    let builder = open(path)?;
    Ok(builder
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .map(|kv| {
            kv.iter()
                .map(|k| (k.key.clone(), k.value.clone().unwrap_or_default()))
                .collect()
        })
        .unwrap_or_default())
}

/// The precursor keys of a pass-2 table with two of its features, for study-level joins.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Pass2Keys {
    pub decoy: Vec<bool>,
    pub charge: Vec<u8>,
    pub peptide: Vec<String>,
    pub features: [Vec<f32>; 2],
}

/// Reads only `decoy`, `charge`, `peptide` and the two named features of a pass-2 table.
pub fn read_pass2_keys(path: &Path, features: [&str; 2]) -> Result<Pass2Keys, String> {
    let err = |e: &dyn std::fmt::Display| format!("{}: {e}", path.display());
    let builder = open(path)?;
    let want = ["decoy", "charge", "peptide", features[0], features[1]];
    let fields = builder.schema().fields();
    let mut keep = Vec::with_capacity(want.len());
    for w in want {
        keep.push(
            fields
                .iter()
                .position(|f| f.name() == w)
                .ok_or_else(|| format!("{}: no column {w}", path.display()))?,
        );
    }
    let mask = ProjectionMask::roots(builder.parquet_schema(), keep.iter().copied());
    let reader = builder
        .with_projection(mask)
        .with_batch_size(BATCH_ROWS)
        .build()
        .map_err(|e| err(&e))?;
    let mut t = Pass2Keys::default();
    for b in reader {
        let b = b.map_err(|e| err(&e))?;
        let bad = |n: &str| format!("{}: column {n} is missing or has the wrong type", path.display());
        let get = |n: &str| b.column_by_name(n).map(|c| c.as_any());
        let decoy = get("decoy").and_then(|c| c.downcast_ref::<BooleanArray>()).ok_or_else(|| bad("decoy"))?;
        let charge = get("charge").and_then(|c| c.downcast_ref::<UInt8Array>()).ok_or_else(|| bad("charge"))?;
        let pep = get("peptide").and_then(|c| c.downcast_ref::<StringArray>()).ok_or_else(|| bad("peptide"))?;
        for i in 0..b.num_rows() {
            t.decoy.push(decoy.value(i));
            t.charge.push(charge.value(i));
            t.peptide.push(pep.value(i).to_string());
        }
        for (k, n) in features.iter().enumerate() {
            let a = get(n).and_then(|c| c.downcast_ref::<Float32Array>()).ok_or_else(|| bad(n))?;
            t.features[k].extend(a.values().iter().copied());
        }
    }
    Ok(t)
}

/// Reads a pass-2 table; with `only`, the metadata columns and just the named features.
pub fn read_pass2(path: &Path, only: Option<&[&str]>) -> Result<Pass2Table, String> {
    let err = |e: &dyn std::fmt::Display| format!("{}: {e}", path.display());
    let builder = open(path)?;
    let names: Vec<String> = builder
        .schema()
        .fields()
        .iter()
        .map(|f| f.name().clone())
        .collect();
    let keep: Vec<usize> = names
        .iter()
        .enumerate()
        .filter(|(_, n)| {
            META.contains(&n.as_str())
                || is_quantity_column(n)
                || only.is_none_or(|o| o.contains(&n.as_str()))
        })
        .map(|(i, _)| i)
        .collect();
    let mask = ProjectionMask::roots(builder.parquet_schema(), keep.iter().copied());
    let reader = builder
        .with_projection(mask)
        .with_batch_size(BATCH_ROWS)
        .build()
        .map_err(|e| err(&e))?;
    let mut t = Pass2Table::default();
    let feat_names: Vec<String> = keep
        .iter()
        .map(|&i| names[i].clone())
        .filter(|n| !META.contains(&n.as_str()) && !is_quantity_column(n))
        .collect();
    t.features = feat_names.iter().map(|n| (n.clone(), Vec::new())).collect();
    for b in reader {
        let b = b.map_err(|e| err(&e))?;
        let col = |n: &str| -> Result<&ArrayRef, String> {
            b.column_by_name(n)
                .ok_or_else(|| format!("{}: no column {n}", path.display()))
        };
        let down = |n: &str| col(n).map(|c| c.as_any());
        let bad = |n: &str| format!("{}: column {n} has the wrong type", path.display());
        let sid = down("spec_id")?.downcast_ref::<StringArray>().ok_or_else(|| bad("spec_id"))?;
        let run = down("run")?.downcast_ref::<UInt32Array>().ok_or_else(|| bad("run"))?;
        let decoy = down("decoy")?.downcast_ref::<BooleanArray>().ok_or_else(|| bad("decoy"))?;
        let charge = down("charge")?.downcast_ref::<UInt8Array>().ok_or_else(|| bad("charge"))?;
        let pep = down("peptide")?.downcast_ref::<StringArray>().ok_or_else(|| bad("peptide"))?;
        let prot = down("proteins")?.downcast_ref::<StringArray>().ok_or_else(|| bad("proteins"))?;
        let seq = down("seq")?.downcast_ref::<StringArray>().ok_or_else(|| bad("seq"))?;
        let mz = down("prec_mz")?.downcast_ref::<Float64Array>().ok_or_else(|| bad("prec_mz"))?;
        for i in 0..b.num_rows() {
            t.spec_id.push(sid.value(i).to_string());
            t.run.push(run.value(i));
            t.decoy.push(decoy.value(i));
            t.charge.push(charge.value(i));
            t.peptide.push(pep.value(i).to_string());
            t.proteins.push(prot.value(i).to_string());
            t.seq.push(seq.value(i).to_string());
            t.prec_mz.push(mz.value(i));
        }
        for (n, v) in t.features.iter_mut() {
            let a = down(n)?.downcast_ref::<Float32Array>().ok_or_else(|| bad(n))?;
            v.extend(a.values().iter().copied());
            debug_assert_eq!(a.null_count(), 0);
        }
        for (n, v) in [
            (QUANT_COLUMNS[0], &mut t.quant_frag),
            (QUANT_COLUMNS[1], &mut t.quant_ms1),
        ] {
            match b.column_by_name(n) {
                Some(c) => {
                    let a = c.as_any().downcast_ref::<Float64Array>().ok_or_else(|| bad(n))?;
                    v.extend((0..a.len()).map(|i| a.is_valid(i).then(|| a.value(i))));
                }
                None => v.extend(std::iter::repeat_n(None, b.num_rows())),
            }
        }
        match b.column_by_name(QUANT_COLUMNS[2]) {
            Some(c) => {
                let a = c
                    .as_any()
                    .downcast_ref::<UInt8Array>()
                    .ok_or_else(|| bad(QUANT_COLUMNS[2]))?;
                t.quant_n_frag.extend(a.values().iter().copied());
            }
            None => t.quant_n_frag.extend(std::iter::repeat_n(0, b.num_rows())),
        }
        let lists: Vec<Option<&ListArray>> = ION_QUANT_COLUMNS
            .iter()
            .map(|n| b.column_by_name(n).map(|c| c.as_any().downcast_ref::<ListArray>().ok_or_else(|| bad(n))))
            .map(Option::transpose)
            .collect::<Result<_, _>>()?;
        let q = &mut t.quant_ions;
        if q.offsets.is_empty() {
            q.offsets.push(0);
        }
        match lists.as_slice() {
            [Some(area), Some(bg), Some(corr)] => {
                let values = |l: &ListArray, n: &str| -> Result<Vec<f32>, String> {
                    let a = l.values().as_any().downcast_ref::<Float32Array>().ok_or_else(|| bad(n))?;
                    Ok(a.values().to_vec())
                };
                let (a, g, c) = (
                    values(area, ION_QUANT_COLUMNS[0])?,
                    values(bg, ION_QUANT_COLUMNS[1])?,
                    values(corr, ION_QUANT_COLUMNS[2])?,
                );
                let offs = area.offsets();
                if offs != bg.offsets() || offs != corr.offsets() {
                    return Err(format!("{}: per-ion columns differ in length", path.display()));
                }
                let identity = |n: &str| -> Result<Option<&ListArray>, String> {
                    let Some(c) = b.column_by_name(n) else { return Ok(None) };
                    let l = c.as_any().downcast_ref::<ListArray>().ok_or_else(|| bad(n))?;
                    if l.offsets() != offs {
                        return Err(format!("{}: per-ion columns differ in length", path.display()));
                    }
                    Ok(Some(l))
                };
                let mz: Option<Vec<f64>> = identity(ION_IDENTITY_COLUMNS[0])?
                    .map(|l| {
                        l.values()
                            .as_any()
                            .downcast_ref::<Float64Array>()
                            .map(|a| a.values().to_vec())
                            .ok_or_else(|| bad(ION_IDENTITY_COLUMNS[0]))
                    })
                    .transpose()?;
                let pred = identity(ION_IDENTITY_COLUMNS[1])?
                    .map(|l| values(l, ION_IDENTITY_COLUMNS[1]))
                    .transpose()?;
                let own = identity(ION_OWN_COLUMN)?.map(|l| values(l, ION_OWN_COLUMN)).transpose()?;
                for i in 0..b.num_rows() {
                    let r = offs[i] as usize..offs[i + 1] as usize;
                    q.push_row(r.map(|k| {
                        let m = mz.as_ref().map_or(f64::NAN, |v| v[k]);
                        let p = pred.as_ref().map_or(f32::NAN, |v| v[k]);
                        let o = own.as_ref().map_or(f32::NAN, |v| v[k]);
                        (a[k], g[k], c[k], m, p, o)
                    }));
                }
            }
            [None, None, None] => {
                for _ in 0..b.num_rows() {
                    q.push_row(std::iter::empty());
                }
            }
            _ => {
                return Err(format!(
                    "{}: per-ion columns incomplete: {} needs all of {}",
                    path.display(),
                    ION_QUANT_COLUMNS.iter().zip(&lists).filter(|(_, l)| l.is_some()).map(|(n, _)| *n).collect::<Vec<_>>().join(", "),
                    ION_QUANT_COLUMNS.join(", ")
                ));
            }
        }
        let place = PLACE_COLUMNS.map(|n| b.column_by_name(n));
        match place {
            [Some(w), Some(lo), Some(hi)] => {
                let w = w.as_any().downcast_ref::<UInt32Array>().ok_or_else(|| bad(PLACE_COLUMNS[0]))?;
                let f = |c: &ArrayRef, n: &str| c.as_any().downcast_ref::<Float32Array>().cloned().ok_or_else(|| bad(n));
                let (lo, hi) = (f(lo, PLACE_COLUMNS[1])?, f(hi, PLACE_COLUMNS[2])?);
                t.quant_place.extend((0..b.num_rows()).map(|i| {
                    (w.is_valid(i) && lo.is_valid(i) && hi.is_valid(i)).then(|| QuantPlace {
                        window: w.value(i),
                        rt_min: [lo.value(i), hi.value(i)],
                    })
                }));
            }
            _ => t.quant_place.extend(std::iter::repeat_n(None, b.num_rows())),
        }
    }
    if t.quant_ions.area.is_empty() {
        t.quant_ions = IonQuantities::default();
    }
    if t.quant_place.iter().all(Option::is_none) {
        t.quant_place.clear();
    }
    Ok(t)
}

fn is_quantity_column(n: &str) -> bool {
    QUANT_COLUMNS.contains(&n)
        || ION_QUANT_COLUMNS.contains(&n)
        || ION_IDENTITY_COLUMNS.contains(&n)
        || n == ION_OWN_COLUMN
        || PLACE_COLUMNS.contains(&n)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table() -> Pass2Table {
        Pass2Table {
            spec_id: vec!["a_1_1".into(), "a_1_2".into(), "b_7_1".into()],
            run: vec![0, 0, 1],
            decoy: vec![false, true, false],
            charge: vec![2, 3, 2],
            peptide: vec!["-.PEPTIDEK.-".into(), "-.EPTPIDEK.-".into(), "-.PEPTIDEK.-".into()],
            proteins: vec!["P1".into(), "XXX_P1".into(), "P1".into()],
            seq: vec!["PEPTIDEK".into(), "EPTPIDEK".into(), "PEPTIDEK".into()],
            prec_mz: vec![464.7, 310.1, 464.7],
            features: vec![
                ("p2_llr".into(), vec![12.5, -3.0, 9.0]),
                ("p2_rtstar".into(), vec![10.1, 11.0, 10.2]),
            ],
            quant_frag: vec![Some(1.5e6), None, Some(2.0e5)],
            quant_ms1: vec![Some(3.0e7), Some(1.0e4), None],
            quant_n_frag: vec![6, 0, 3],
            quant_ions: {
                let mut q = IonQuantities::default();
                q.push_row([(1.0e6, 5.0, 0.9, 300.15, 1.0, 0.8), (5.0e5, 0.0, 0.7, 512.27, 0.4, 1.0)]);
                q.push_row(std::iter::empty());
                q.push_row([(2.0e5, 1.0, 0.4, f64::NAN, f32::NAN, f32::NAN)]);
                q
            },
            quant_place: vec![
                Some(QuantPlace { window: 3, rt_min: [10.0, 10.2] }),
                None,
                Some(QuantPlace { window: 0, rt_min: [10.1, 10.3] }),
            ],
            frag_ppm: None,
        }
    }

    #[test]
    fn pass2_table_round_trips() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("run.dia_pass2.parquet");
        let t = table();
        write_pass2(&p, &t).unwrap();
        let r = read_pass2(&p, None).unwrap();
        assert!(r.quant_ions.mz[2].is_nan() && r.quant_ions.pred[2].is_nan() && r.quant_ions.own[2].is_nan());
        assert_eq!(r.quant_ions.own[..2], [0.8, 1.0]);
        let nan_free = |mut t: Pass2Table| {
            t.quant_ions.mz[2] = 0.0;
            t.quant_ions.pred[2] = 0.0;
            t.quant_ions.own[2] = 0.0;
            t
        };
        assert_eq!(nan_free(r), nan_free(t));
    }

    #[test]
    fn pass2_keys_and_metadata_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("run.parquet");
        write_pass2_with(&p, &table(), &[("andes.test", "a b".to_string())]).unwrap();
        let k = read_pass2_keys(&p, ["p2_llr", "p2_rtstar"]).unwrap();
        assert_eq!(k.peptide, table().peptide);
        assert_eq!(k.decoy, vec![false, true, false]);
        assert_eq!(k.charge, vec![2, 3, 2]);
        assert_eq!(k.features[0], vec![12.5, -3.0, 9.0]);
        assert_eq!(k.features[1], vec![10.1, 11.0, 10.2]);
        let meta = read_pass2_meta(&p).unwrap();
        assert!(meta.iter().any(|(k, v)| k == "andes.test" && v == "a b"));
        assert!(read_pass2_keys(&p, ["p2_llr", "p2_none"]).is_err());
    }

    #[test]
    fn pass2_projection_keeps_named_features() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("run.dia_pass2.parquet");
        write_pass2(&p, &table()).unwrap();
        let r = read_pass2(&p, Some(&["p2_rtstar"])).unwrap();
        assert_eq!(r.features.len(), 1);
        assert_eq!(r.feature("p2_rtstar").unwrap(), &[10.1, 11.0, 10.2]);
        assert_eq!(r.len(), 3);
        assert_eq!(r.quant_frag, table().quant_frag, "quantities are read with any projection");
    }

    #[test]
    fn quantities_stay_out_of_the_features_and_default_to_missing() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("run.dia_pass2.parquet");
        let mut t = table();
        t.quant_frag.clear();
        t.quant_ms1.clear();
        t.quant_n_frag.clear();
        t.quant_ions = IonQuantities::default();
        t.quant_place.clear();
        write_pass2(&p, &t).unwrap();
        let r = read_pass2(&p, None).unwrap();
        assert_eq!(r.features, t.features);
        assert_eq!(r.quant_frag, vec![None; 3]);
        assert_eq!(r.quant_ms1, vec![None; 3]);
        assert_eq!(r.quant_n_frag, vec![0; 3]);
        assert_eq!(r.quant_ions, IonQuantities::default());
        assert!(r.quant_place.is_empty());
        t.quant_place = vec![None];
        assert!(write_pass2(&p, &t).is_err(), "places of the wrong length");
        t.quant_place.clear();
        t.quant_frag = vec![Some(1.0)];
        assert!(write_pass2(&p, &t).is_err(), "a quantity column of the wrong length");
    }

    #[test]
    fn per_ion_quantities_round_trip_across_batches_and_check_their_length() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("run.dia_pass2.parquet");
        let n = BATCH_ROWS + 3;
        let mut t = Pass2Table::default();
        for i in 0..n {
            t.spec_id.push(format!("r_{i}"));
            t.run.push(0);
            t.decoy.push(i % 2 == 1);
            t.charge.push(2);
            t.peptide.push("-.PEPTIDEK.-".into());
            t.proteins.push("P1".into());
            t.seq.push("PEPTIDEK".into());
            t.prec_mz.push(464.7);
            t.quant_ions.push_row((0..i % 4).map(|j| (i as f32, j as f32, 0.5, 100.0 + j as f64, 1.0, 0.5)));
        }
        write_pass2(&p, &t).unwrap();
        let r = read_pass2(&p, None).unwrap();
        assert_eq!(r.quant_ions, t.quant_ions);
        assert_eq!(r.quant_ions.row(n - 1).len(), (n - 1) % 4);
        t.quant_ions.push_row([(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)]);
        assert!(write_pass2(&p, &t).is_err(), "per-ion rows of the wrong count");
    }

    #[test]
    fn decreasing_per_ion_offsets_are_an_error_not_a_panic() {
        let dir = tempfile::tempdir().unwrap();
        let mut t = table();
        t.quant_ions.offsets = vec![0, 3, 2, 3];
        assert!(write_pass2(&dir.path().join("run.parquet"), &t).is_err());
    }

    #[test]
    fn a_file_with_some_per_ion_columns_is_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let (full, part) = (dir.path().join("full.parquet"), dir.path().join("part.parquet"));
        write_pass2(&full, &table()).unwrap();
        let builder = ParquetRecordBatchReaderBuilder::try_new(File::open(&full).unwrap()).unwrap();
        let kv = builder.metadata().file_metadata().key_value_metadata().cloned();
        let props = parquet::file::properties::WriterProperties::builder().set_key_value_metadata(kv).build();
        let reader = builder.build().unwrap();
        let mut writer = None;
        for b in reader {
            let mut b = b.unwrap();
            b.remove_column(b.schema().index_of(ION_QUANT_COLUMNS[1]).unwrap());
            writer
                .get_or_insert_with(|| {
                    let f = File::create(&part).unwrap();
                    parquet::arrow::ArrowWriter::try_new(f, b.schema(), Some(props.clone())).unwrap()
                })
                .write(&b)
                .unwrap();
        }
        writer.unwrap().close().unwrap();
        let e = read_pass2(&part, None).unwrap_err();
        assert!(e.contains("per-ion columns incomplete"), "{e}");
    }

    #[test]
    fn a_table_of_an_older_major_is_rejected_with_a_regeneration_hint() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("old.parquet");
        let none = std::iter::empty::<Result<RecordBatch, String>>();
        write_table(&p, &TABLE, "1.6", schema(&[]), none, &[]).unwrap();
        for e in [read_pass2(&p, None).unwrap_err(), read_pass2_meta(&p).unwrap_err()] {
            assert!(e.contains("schema 1.6") && e.contains("search the run again"), "{e}");
        }
    }
}
