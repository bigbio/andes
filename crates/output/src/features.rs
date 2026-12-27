use std::collections::HashSet;
use std::path::Path;
use std::sync::Arc;

use arrow::array::{
    ArrayBuilder, ArrayRef, BooleanBuilder, Float32Builder, Float64Builder, Int16Builder,
    Int32Builder, Int64Builder, ListBuilder, StringBuilder, StructBuilder,
};
use arrow::datatypes::{DataType, Field, Fields, Schema};
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;

use crate::identity::Composite;
use crate::quantities::ModRecord;

const FEATURE_IDENTITY_COMPOSITE: &str = "run_file_name,peptidoform,charge,rt,scan,observed_mz";

/// The `feature_id` the file stores for a record: the id derived from
/// `FEATURE_IDENTITY_COMPOSITE` over the values as persisted (`charge` an int16, `rt` and
/// `observed_mz` float32 widened to 64 bits, `scan` an int32 list in its order).
pub fn derived_feature_id(r: &FeatureRecord) -> i64 {
    let mut c = Composite::new();
    c.string(&r.run_file_name)
        .string(&r.peptidoform)
        .int(i64::from(r.charge))
        .opt_float(r.rt.map(f64::from))
        .int_list(&r.scan)
        .float(f64::from(r.observed_mz));
    c.id()
}

pub type ProteinPosition = (
    String,
    Option<i32>,
    Option<i32>,
    Option<String>,
    Option<String>,
);

#[derive(Debug, Clone, Default)]
pub struct FeatureRecord {
    /// A running number the producer gives the record. The file does not store it: the
    /// file's `feature_id` is `derived_feature_id` of the record.
    pub feature_id: i64,
    pub sequence: String,
    pub peptidoform: String,
    pub modifications: Vec<ModRecord>,
    pub charge: i16,
    pub pep: Option<f64>,
    pub is_decoy: bool,
    pub calculated_mz: f32,
    pub observed_mz: f32,
    pub mass_error_ppm: Option<f32>,
    pub additional_scores: Vec<(String, f64, bool)>,
    pub run_file_name: String,
    pub cv_params: Vec<(String, String)>,
    pub scan: Vec<i32>,
    pub rt: Option<f32>,
    pub missed_cleavages: Option<i16>,
    pub intensities: Vec<(String, f32)>,
    pub additional_intensities: Vec<(String, Vec<(String, f32)>)>,
    pub proteins: Vec<ProteinPosition>,
    pub id_run_file_name: Option<String>,
    pub rt_start: Option<f32>,
    pub rt_stop: Option<f32>,
    pub psm_ids: Vec<i64>,
    pub mbr: Option<MbrColumns>,
    pub group: Option<FeatureGroup>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct FeatureGroup {
    pub anchor: String,
    pub unique: bool,
    pub global_q: f64,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct MbrColumns {
    pub evidence_type: String,
    pub transfer_q: Option<f64>,
    pub quant_q: Option<f64>,
    pub quantity_se: Option<f64>,
    pub claimed_by: Option<String>,
    pub claim_co_apex: Option<bool>,
}

const MBR_FIELDS: [(&str, DataType); 6] = [
    ("evidence_type", DataType::Utf8),
    ("transfer_q", DataType::Float64),
    ("quant_q", DataType::Float64),
    ("quantity_se", DataType::Float64),
    ("claimed_by", DataType::Utf8),
    ("claim_co_apex", DataType::Boolean),
];

fn has_mbr(records: &[FeatureRecord]) -> bool {
    records.iter().any(|r| r.mbr.is_some())
}

pub(crate) fn score_fields() -> Fields {
    Fields::from(vec![
        Field::new("score_name", DataType::Utf8, false),
        Field::new("score_value", DataType::Float64, false),
        Field::new("higher_better", DataType::Boolean, true),
    ])
}

pub(crate) fn list_type(item: DataType) -> DataType {
    DataType::List(Arc::new(Field::new("element", item, true)))
}

pub(crate) fn position_fields() -> Fields {
    Fields::from(vec![
        Field::new("position", DataType::Int32, false),
        Field::new("amino_acid", DataType::Utf8, true),
        Field::new("scores", list_type(DataType::Struct(score_fields())), true),
    ])
}

fn modification_fields() -> Fields {
    Fields::from(vec![
        Field::new("name", DataType::Utf8, false),
        Field::new("accession", DataType::Utf8, true),
        Field::new(
            "positions",
            list_type(DataType::Struct(position_fields())),
            false,
        ),
    ])
}

pub(crate) fn cv_fields() -> Fields {
    Fields::from(vec![
        Field::new("cv_name", DataType::Utf8, false),
        Field::new("cv_value", DataType::Utf8, false),
    ])
}

fn intensity_fields() -> Fields {
    Fields::from(vec![
        Field::new("label", DataType::Utf8, false),
        Field::new("intensity", DataType::Float32, false),
    ])
}

fn ai_entry_fields() -> Fields {
    Fields::from(vec![
        Field::new("intensity_name", DataType::Utf8, false),
        Field::new("intensity_value", DataType::Float32, false),
    ])
}

fn ai_fields() -> Fields {
    Fields::from(vec![
        Field::new("label", DataType::Utf8, false),
        Field::new(
            "intensities",
            list_type(DataType::Struct(ai_entry_fields())),
            false,
        ),
    ])
}

fn pg_accession_fields() -> Fields {
    Fields::from(vec![
        Field::new("accession", DataType::Utf8, false),
        Field::new("start", DataType::Int32, true),
        Field::new("end", DataType::Int32, true),
        Field::new("pre", DataType::Utf8, true),
        Field::new("post", DataType::Utf8, true),
    ])
}

fn pg_position_fields() -> Fields {
    Fields::from(vec![
        Field::new("protein_accession", DataType::Utf8, false),
        Field::new("start", DataType::Int32, false),
        Field::new("end", DataType::Int32, false),
    ])
}

pub fn feature_schema() -> Schema {
    Schema::new(qpx_fields())
}

pub fn feature_schema_mbr() -> Schema {
    let mut fields = qpx_fields();
    fields.extend(
        MBR_FIELDS
            .iter()
            .map(|(name, ty)| Field::new(*name, ty.clone(), true)),
    );
    Schema::new(fields)
}

fn qpx_fields() -> Vec<Field> {
    vec![
        Field::new("feature_id", DataType::Int64, false),
        Field::new("sequence", DataType::Utf8, false),
        Field::new("peptidoform", DataType::Utf8, false),
        Field::new(
            "modifications",
            list_type(DataType::Struct(modification_fields())),
            true,
        ),
        Field::new("charge", DataType::Int16, false),
        Field::new("posterior_error_probability", DataType::Float64, true),
        Field::new("is_decoy", DataType::Boolean, false),
        Field::new("calculated_mz", DataType::Float32, false),
        Field::new("observed_mz", DataType::Float32, false),
        Field::new("mass_error_ppm", DataType::Float32, true),
        Field::new(
            "additional_scores",
            list_type(DataType::Struct(score_fields())),
            true,
        ),
        Field::new("predicted_rt", DataType::Float32, true),
        Field::new("run_file_name", DataType::Utf8, false),
        Field::new("cv_params", list_type(DataType::Struct(cv_fields())), true),
        Field::new("scan", list_type(DataType::Int32), false),
        Field::new("rt", DataType::Float32, true),
        Field::new("ion_mobility", DataType::Float32, true),
        Field::new("missed_cleavages", DataType::Int16, true),
        Field::new(
            "intensities",
            list_type(DataType::Struct(intensity_fields())),
            true,
        ),
        Field::new(
            "additional_intensities",
            list_type(DataType::Struct(ai_fields())),
            true,
        ),
        Field::new(
            "pg_accessions",
            list_type(DataType::Struct(pg_accession_fields())),
            true,
        ),
        Field::new("anchor_protein", DataType::Utf8, true),
        Field::new("unique", DataType::Boolean, true),
        Field::new("pg_global_qvalue", DataType::Float64, true),
        Field::new(
            "pg_positions",
            list_type(DataType::Struct(pg_position_fields())),
            true,
        ),
        Field::new("ion_mobility_start", DataType::Float32, true),
        Field::new("ion_mobility_stop", DataType::Float32, true),
        Field::new("gg_accessions", list_type(DataType::Utf8), true),
        Field::new("gg_names", list_type(DataType::Utf8), true),
        Field::new("id_run_file_name", DataType::Utf8, true),
        Field::new("rt_start", DataType::Float32, true),
        Field::new("rt_stop", DataType::Float32, true),
        Field::new("psm_ids", list_type(DataType::Int64), true),
    ]
}

pub(crate) fn struct_list(
    fields: Fields,
    children: Vec<Box<dyn ArrayBuilder>>,
) -> ListBuilder<StructBuilder> {
    let element = Arc::new(Field::new(
        "element",
        DataType::Struct(fields.clone()),
        true,
    ));
    ListBuilder::new(StructBuilder::new(fields, children)).with_field(element)
}

pub(crate) fn score_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        score_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(Float64Builder::new()),
            Box::new(BooleanBuilder::new()),
        ],
    )
}

fn position_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        position_fields(),
        vec![
            Box::new(Int32Builder::new()),
            Box::new(StringBuilder::new()),
            Box::new(score_list_builder()),
        ],
    )
}

fn modification_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        modification_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(StringBuilder::new()),
            Box::new(position_list_builder()),
        ],
    )
}

pub(crate) fn cv_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        cv_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(StringBuilder::new()),
        ],
    )
}

fn intensity_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        intensity_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(Float32Builder::new()),
        ],
    )
}

fn ai_entry_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        ai_entry_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(Float32Builder::new()),
        ],
    )
}

fn ai_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        ai_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(ai_entry_list_builder()),
        ],
    )
}

fn pg_accession_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        pg_accession_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(Int32Builder::new()),
            Box::new(Int32Builder::new()),
            Box::new(StringBuilder::new()),
            Box::new(StringBuilder::new()),
        ],
    )
}

fn pg_position_list_builder() -> ListBuilder<StructBuilder> {
    struct_list(
        pg_position_fields(),
        vec![
            Box::new(StringBuilder::new()),
            Box::new(Int32Builder::new()),
            Box::new(Int32Builder::new()),
        ],
    )
}

pub(crate) fn prim_list<T: ArrayBuilder>(values: T, inner: DataType) -> ListBuilder<T> {
    ListBuilder::new(values).with_field(Arc::new(Field::new("element", inner, true)))
}

pub fn build_feature_batch(records: &[FeatureRecord]) -> std::io::Result<RecordBatch> {
    build_batch(records, has_mbr(records))
}

fn build_batch(records: &[FeatureRecord], mbr: bool) -> std::io::Result<RecordBatch> {
    let schema = Arc::new(if mbr {
        feature_schema_mbr()
    } else {
        feature_schema()
    });
    let mut evidence_type = StringBuilder::new();
    let mut transfer_q = Float64Builder::new();
    let mut quant_q = Float64Builder::new();
    let mut quantity_se = Float64Builder::new();
    let mut claimed_by = StringBuilder::new();
    let mut claim_co_apex = BooleanBuilder::new();

    let mut feature_id = Int64Builder::new();
    let mut sequence = StringBuilder::new();
    let mut peptidoform = StringBuilder::new();
    let mut modifications = modification_list_builder();
    let mut charge = Int16Builder::new();
    let mut pep = Float64Builder::new();
    let mut is_decoy = BooleanBuilder::new();
    let mut calculated_mz = Float32Builder::new();
    let mut observed_mz = Float32Builder::new();
    let mut mass_error_ppm = Float32Builder::new();
    let mut additional_scores = score_list_builder();
    let mut predicted_rt = Float32Builder::new();
    let mut run_file_name = StringBuilder::new();
    let mut cv_params = cv_list_builder();
    let mut scan = prim_list(Int32Builder::new(), DataType::Int32);
    let mut rt = Float32Builder::new();
    let mut ion_mobility = Float32Builder::new();
    let mut missed_cleavages = Int16Builder::new();
    let mut intensities = intensity_list_builder();
    let mut additional_intensities = ai_list_builder();
    let mut pg_accessions = pg_accession_list_builder();
    let mut anchor_protein = StringBuilder::new();
    let mut unique = BooleanBuilder::new();
    let mut pg_global_qvalue = Float64Builder::new();
    let mut pg_positions = pg_position_list_builder();
    let mut im_start = Float32Builder::new();
    let mut im_stop = Float32Builder::new();
    let mut gg_accessions = prim_list(StringBuilder::new(), DataType::Utf8);
    let mut gg_names = prim_list(StringBuilder::new(), DataType::Utf8);
    let mut id_run_file_name = StringBuilder::new();
    let mut rt_start = Float32Builder::new();
    let mut rt_stop = Float32Builder::new();
    let mut psm_ids = prim_list(Int64Builder::new(), DataType::Int64);

    for r in records {
        feature_id.append_value(derived_feature_id(r));
        sequence.append_value(&r.sequence);
        peptidoform.append_value(&r.peptidoform);
        append_modifications(&mut modifications, &r.modifications);
        charge.append_value(r.charge);
        match r.pep {
            Some(v) => pep.append_value(v),
            None => pep.append_null(),
        }
        is_decoy.append_value(r.is_decoy);
        calculated_mz.append_value(r.calculated_mz);
        observed_mz.append_value(r.observed_mz);
        match r.mass_error_ppm {
            Some(v) => mass_error_ppm.append_value(v),
            None => mass_error_ppm.append_null(),
        }
        append_scores(&mut additional_scores, &r.additional_scores);
        predicted_rt.append_null();
        run_file_name.append_value(&r.run_file_name);
        append_cv_params(&mut cv_params, &r.cv_params);
        for s in &r.scan {
            scan.values().append_value(*s);
        }
        scan.append(true);
        match r.rt {
            Some(v) => rt.append_value(v),
            None => rt.append_null(),
        }
        ion_mobility.append_null();
        match r.missed_cleavages {
            Some(v) => missed_cleavages.append_value(v),
            None => missed_cleavages.append_null(),
        }
        append_intensities(&mut intensities, &r.intensities);
        append_additional_intensities(&mut additional_intensities, &r.additional_intensities);
        append_pg_accessions(&mut pg_accessions, &r.proteins);
        match (&r.group, r.proteins.first()) {
            (Some(g), _) => {
                anchor_protein.append_value(&g.anchor);
                unique.append_value(g.unique);
                pg_global_qvalue.append_value(g.global_q);
            }
            (None, Some((acc, ..))) => {
                anchor_protein.append_value(acc);
                unique.append_value(r.proteins.len() == 1);
                pg_global_qvalue.append_null();
            }
            (None, None) => {
                anchor_protein.append_null();
                unique.append_null();
                pg_global_qvalue.append_null();
            }
        }
        append_pg_positions(&mut pg_positions, &r.proteins);
        im_start.append_null();
        im_stop.append_null();
        gg_accessions.append_null();
        gg_names.append_null();
        match &r.id_run_file_name {
            Some(v) => id_run_file_name.append_value(v),
            None => id_run_file_name.append_null(),
        }
        match r.rt_start {
            Some(v) => rt_start.append_value(v),
            None => rt_start.append_null(),
        }
        match r.rt_stop {
            Some(v) => rt_stop.append_value(v),
            None => rt_stop.append_null(),
        }
        if r.psm_ids.is_empty() {
            psm_ids.append_null();
        } else {
            for p in &r.psm_ids {
                psm_ids.values().append_value(*p);
            }
            psm_ids.append(true);
        }
        let m = r.mbr.as_ref();
        evidence_type.append_option(m.map(|m| m.evidence_type.as_str()));
        transfer_q.append_option(m.and_then(|m| m.transfer_q));
        quant_q.append_option(m.and_then(|m| m.quant_q));
        quantity_se.append_option(m.and_then(|m| m.quantity_se));
        claimed_by.append_option(m.and_then(|m| m.claimed_by.as_deref()));
        claim_co_apex.append_option(m.and_then(|m| m.claim_co_apex));
    }

    let mut columns: Vec<ArrayRef> = vec![
        Arc::new(feature_id.finish()),
        Arc::new(sequence.finish()),
        Arc::new(peptidoform.finish()),
        Arc::new(modifications.finish()),
        Arc::new(charge.finish()),
        Arc::new(pep.finish()),
        Arc::new(is_decoy.finish()),
        Arc::new(calculated_mz.finish()),
        Arc::new(observed_mz.finish()),
        Arc::new(mass_error_ppm.finish()),
        Arc::new(additional_scores.finish()),
        Arc::new(predicted_rt.finish()),
        Arc::new(run_file_name.finish()),
        Arc::new(cv_params.finish()),
        Arc::new(scan.finish()),
        Arc::new(rt.finish()),
        Arc::new(ion_mobility.finish()),
        Arc::new(missed_cleavages.finish()),
        Arc::new(intensities.finish()),
        Arc::new(additional_intensities.finish()),
        Arc::new(pg_accessions.finish()),
        Arc::new(anchor_protein.finish()),
        Arc::new(unique.finish()),
        Arc::new(pg_global_qvalue.finish()),
        Arc::new(pg_positions.finish()),
        Arc::new(im_start.finish()),
        Arc::new(im_stop.finish()),
        Arc::new(gg_accessions.finish()),
        Arc::new(gg_names.finish()),
        Arc::new(id_run_file_name.finish()),
        Arc::new(rt_start.finish()),
        Arc::new(rt_stop.finish()),
        Arc::new(psm_ids.finish()),
    ];
    if mbr {
        columns.push(Arc::new(evidence_type.finish()));
        columns.push(Arc::new(transfer_q.finish()));
        columns.push(Arc::new(quant_q.finish()));
        columns.push(Arc::new(quantity_se.finish()));
        columns.push(Arc::new(claimed_by.finish()));
        columns.push(Arc::new(claim_co_apex.finish()));
    }
    RecordBatch::try_new(schema, columns).map_err(|e| std::io::Error::other(e.to_string()))
}

/// Appends one record's additional scores (name, value, higher-is-better) to their list column.
fn append_scores(
    additional_scores: &mut ListBuilder<StructBuilder>,
    scores: &[(String, f64, bool)],
) {
    let sb = additional_scores.values();
    for (name, value, higher) in scores {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(name);
        sb.field_builder::<Float64Builder>(1)
            .unwrap()
            .append_value(*value);
        sb.field_builder::<BooleanBuilder>(2)
            .unwrap()
            .append_value(*higher);
        sb.append(true);
    }
    additional_scores.append(true);
}

/// Appends one record's CV parameters (name, value) to their list column.
fn append_cv_params(cv_params: &mut ListBuilder<StructBuilder>, cv: &[(String, String)]) {
    let sb = cv_params.values();
    for (name, value) in cv {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(name);
        sb.field_builder::<StringBuilder>(1)
            .unwrap()
            .append_value(value);
        sb.append(true);
    }
    cv_params.append(true);
}

/// Appends one record's channel intensities (label, value) to their list column.
fn append_intensities(intensities: &mut ListBuilder<StructBuilder>, values: &[(String, f32)]) {
    let sb = intensities.values();
    for (label, value) in values {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(label);
        sb.field_builder::<Float32Builder>(1)
            .unwrap()
            .append_value(*value);
        sb.append(true);
    }
    intensities.append(true);
}

/// Appends one record's additional intensities (per label, a list of name and value).
fn append_additional_intensities(
    additional_intensities: &mut ListBuilder<StructBuilder>,
    values: &[(String, Vec<(String, f32)>)],
) {
    let sb = additional_intensities.values();
    for (label, entries) in values {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(label);
        let inner = sb.field_builder::<ListBuilder<StructBuilder>>(1).unwrap();
        let ib = inner.values();
        for (name, value) in entries {
            ib.field_builder::<StringBuilder>(0)
                .unwrap()
                .append_value(name);
            ib.field_builder::<Float32Builder>(1)
                .unwrap()
                .append_value(*value);
            ib.append(true);
        }
        inner.append(true);
        sb.append(true);
    }
    additional_intensities.append(true);
}

/// Appends one record's proteins (accession, start, end, residue before and after).
fn append_pg_accessions(
    pg_accessions: &mut ListBuilder<StructBuilder>,
    proteins: &[ProteinPosition],
) {
    let sb = pg_accessions.values();
    for (acc, start, end, pre, post) in proteins {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(acc);
        sb.field_builder::<Int32Builder>(1)
            .unwrap()
            .append_option(*start);
        sb.field_builder::<Int32Builder>(2)
            .unwrap()
            .append_option(*end);
        sb.field_builder::<StringBuilder>(3)
            .unwrap()
            .append_option(pre.as_deref());
        sb.field_builder::<StringBuilder>(4)
            .unwrap()
            .append_option(post.as_deref());
        sb.append(true);
    }
    pg_accessions.append(true);
}

/// Appends one record's protein positions, for the proteins whose start and end are known.
fn append_pg_positions(
    pg_positions: &mut ListBuilder<StructBuilder>,
    proteins: &[ProteinPosition],
) {
    let sb = pg_positions.values();
    for (acc, start, end, _, _) in proteins {
        if let (Some(s), Some(e)) = (start, end) {
            sb.field_builder::<StringBuilder>(0)
                .unwrap()
                .append_value(acc);
            sb.field_builder::<Int32Builder>(1)
                .unwrap()
                .append_value(*s);
            sb.field_builder::<Int32Builder>(2)
                .unwrap()
                .append_value(*e);
            sb.append(true);
        }
    }
    pg_positions.append(true);
}

/// Appends one record's modifications to the modifications list column: name, accession and a
/// single position (residue index and amino acid) per modification.
fn append_modifications(modifications: &mut ListBuilder<StructBuilder>, mods: &[ModRecord]) {
    let sb = modifications.values();
    for m in mods {
        sb.field_builder::<StringBuilder>(0)
            .unwrap()
            .append_value(&m.name);
        match &m.accession {
            Some(a) => sb
                .field_builder::<StringBuilder>(1)
                .unwrap()
                .append_value(a),
            None => sb.field_builder::<StringBuilder>(1).unwrap().append_null(),
        }
        let positions = sb.field_builder::<ListBuilder<StructBuilder>>(2).unwrap();
        let pb = positions.values();
        pb.field_builder::<Int32Builder>(0)
            .unwrap()
            .append_value(m.position);
        match m.amino_acid {
            Some(aa) => pb
                .field_builder::<StringBuilder>(1)
                .unwrap()
                .append_value(aa.to_string()),
            None => pb.field_builder::<StringBuilder>(1).unwrap().append_null(),
        }
        pb.field_builder::<ListBuilder<StructBuilder>>(2)
            .unwrap()
            .append_null();
        pb.append(true);
        positions.append(true);
        sb.append(true);
    }
    modifications.append(true);
}

const FEATURE_CHUNK: usize = 4096;

fn open_feature_writer(
    path: &Path,
    mbr: bool,
) -> std::io::Result<(ArrowWriter<std::fs::File>, Arc<Schema>)> {
    let meta = crate::qpx::view_metadata("feature_file", "feature_id", FEATURE_IDENTITY_COMPOSITE);
    let fields = if mbr {
        feature_schema_mbr()
    } else {
        feature_schema()
    };
    let props = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .set_key_value_metadata(Some(crate::qpx::footer_key_values(&meta)))
        .build();
    let schema = Arc::new(Schema::new_with_metadata(fields.fields().clone(), meta));
    let file = std::fs::File::create(path)?;
    let writer = ArrowWriter::try_new(file, schema.clone(), Some(props))
        .map_err(|e| std::io::Error::other(e.to_string()))?;
    Ok((writer, schema))
}

fn write_feature_chunk(
    writer: &mut ArrowWriter<std::fs::File>,
    schema: &Arc<Schema>,
    chunk: &[FeatureRecord],
    mbr: bool,
) -> std::io::Result<()> {
    let batch = build_batch(chunk, mbr)?;
    let batch = RecordBatch::try_new(schema.clone(), batch.columns().to_vec())
        .map_err(|e| std::io::Error::other(e.to_string()))?;
    writer
        .write(&batch)
        .map_err(|e| std::io::Error::other(e.to_string()))?;
    writer
        .flush()
        .map_err(|e| std::io::Error::other(e.to_string()))
}

/// Adds the `feature_id` of each record to `ids`, the ids of the file so far. The id is the
/// file's primary key, so a repeated one is an error that names the feature.
fn check_new_ids(ids: &mut HashSet<i64>, records: &[FeatureRecord]) -> std::io::Result<()> {
    match records.iter().find(|r| !ids.insert(derived_feature_id(r))) {
        None => Ok(()),
        Some(r) => Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "two features have the same identity, so the same feature_id: run {}, {} charge \
                 {}, retention time {}, scans {:?}, observed m/z {}",
                r.run_file_name,
                r.peptidoform,
                r.charge,
                r.rt.map_or_else(|| "none".to_string(), |t| format!("{t} s")),
                r.scan,
                r.observed_mz
            ),
        )),
    }
}

pub fn write_feature_parquet(path: &Path, records: &[FeatureRecord]) -> std::io::Result<()> {
    let mbr = has_mbr(records);
    check_new_ids(&mut HashSet::with_capacity(records.len()), records)?;
    write_records(path, records, mbr)
}

fn write_records(path: &Path, records: &[FeatureRecord], mbr: bool) -> std::io::Result<()> {
    crate::atomic::write_atomic(path, |path| {
        let (mut writer, schema) = open_feature_writer(path, mbr)?;
        for chunk in records.chunks(FEATURE_CHUNK) {
            write_feature_chunk(&mut writer, &schema, chunk, mbr)?;
        }
        writer
            .close()
            .map_err(|e| std::io::Error::other(e.to_string()))?;
        Ok(())
    })
}

pub struct FeatureParquetWriter {
    path: std::path::PathBuf,
    buf: Vec<FeatureRecord>,
    open: Option<(ArrowWriter<std::fs::File>, Arc<Schema>, bool)>,
    mbr: bool,
    ids: HashSet<i64>,
}

impl FeatureParquetWriter {
    pub fn new(path: &Path) -> Self {
        Self {
            path: path.to_path_buf(),
            buf: Vec::new(),
            open: None,
            mbr: false,
            ids: HashSet::new(),
        }
    }

    pub fn new_mbr(path: &Path) -> Self {
        Self {
            mbr: true,
            ..Self::new(path)
        }
    }

    pub fn push(&mut self, records: Vec<FeatureRecord>) -> std::io::Result<()> {
        self.buf.extend(records);
        while self.buf.len() >= FEATURE_CHUNK {
            let rest = self.buf.split_off(FEATURE_CHUNK);
            let chunk = std::mem::replace(&mut self.buf, rest);
            self.write(&chunk)?;
        }
        Ok(())
    }

    fn write(&mut self, chunk: &[FeatureRecord]) -> std::io::Result<()> {
        check_new_ids(&mut self.ids, chunk)?;
        if self.open.is_none() {
            let mbr = self.mbr || has_mbr(chunk);
            let (w, s) = open_feature_writer(&crate::atomic::partial(&self.path), mbr)?;
            self.open = Some((w, s, mbr));
        }
        let (w, s, mbr) = self.open.as_mut().expect("opened above");
        write_feature_chunk(w, s, chunk, *mbr)
    }

    pub fn finish(mut self) -> std::io::Result<()> {
        let rest = std::mem::take(&mut self.buf);
        if self.open.is_none() && rest.is_empty() {
            return crate::atomic::write_atomic(&self.path, |path| {
                let (w, _) = open_feature_writer(path, self.mbr)?;
                w.close()
                    .map_err(|e| std::io::Error::other(e.to_string()))?;
                Ok(())
            });
        }
        if !rest.is_empty() {
            self.write(&rest)?;
        }
        let (w, _, _) = self.open.take().expect("written above");
        w.close()
            .map_err(|e| std::io::Error::other(e.to_string()))?;
        std::fs::rename(crate::atomic::partial(&self.path), &self.path)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    fn record(label: &str) -> FeatureRecord {
        FeatureRecord {
            feature_id: 7,
            sequence: "PEPTIDEK".into(),
            peptidoform: "PEPTIDEK[UNIMOD:737]".into(),
            modifications: vec![ModRecord {
                name: "TMT10plex".into(),
                accession: Some("UNIMOD:737".into()),
                position: 8,
                amino_acid: Some('K'),
            }],
            charge: 2,
            pep: Some(0.01),
            is_decoy: false,
            calculated_mz: 500.25,
            observed_mz: 500.2512,
            mass_error_ppm: Some(2.4),
            additional_scores: vec![("precursor_purity".into(), 0.9, true)],
            run_file_name: "run1".into(),
            cv_params: vec![],
            scan: vec![1234],
            rt: Some(600.0),
            missed_cleavages: Some(0),
            intensities: vec![(label.to_string(), 1e5), ("TMT127N".into(), 2e5)],
            additional_intensities: vec![("TMT126".into(), vec![("raw".into(), 1.1e5)])],
            proteins: vec![(
                "P12345".into(),
                Some(10),
                Some(17),
                Some("K".into()),
                Some("A".into()),
            )],
            id_run_file_name: Some("run1".into()),
            rt_start: None,
            rt_stop: None,
            psm_ids: vec![42],
            mbr: None,
            group: None,
        }
    }

    #[test]
    fn writes_the_qpx_feature_schema_and_metadata() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("quantms.feature.parquet");
        let mut second = record("TMT126");
        second.scan = vec![1235];
        write_feature_parquet(&p, &[record("TMT126"), second]).unwrap();
        let file = std::fs::File::open(&p).unwrap();
        let builder = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let schema = builder.schema().clone();
        let names: Vec<&str> = schema.fields().iter().map(|f| f.name().as_str()).collect();
        assert_eq!(names[0], "feature_id");
        assert_eq!(names[18], "intensities");
        assert_eq!(names[names.len() - 1], "psm_ids");
        assert_eq!(names.len(), 33);
        let md = schema.metadata();
        assert_eq!(
            md.get("file_type").map(String::as_str),
            Some("feature_file")
        );
        assert_eq!(
            md.get("primary_key").map(String::as_str),
            Some("feature_id")
        );
        assert_eq!(md.get("qpx_version").map(String::as_str), Some("1.4"));
        let mut rows = 0;
        for b in builder.build().unwrap() {
            rows += b.unwrap().num_rows();
        }
        assert_eq!(rows, 2);
    }

    /// The Parquet key-value footer of a file, the one QPX readers read.
    fn footer(path: &Path) -> std::collections::HashMap<String, String> {
        let builder =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(path).unwrap()).unwrap();
        builder
            .metadata()
            .file_metadata()
            .key_value_metadata()
            .unwrap()
            .iter()
            .map(|kv| (kv.key.clone(), kv.value.clone().unwrap_or_default()))
            .collect()
    }

    #[test]
    fn the_parquet_footer_declares_the_qpx_1_4_feature_identity() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        write_feature_parquet(&p, &[record("LFQ")]).unwrap();
        let kv = footer(&p);
        assert_eq!(kv["qpx_version"], "1.4");
        assert_eq!(kv["file_type"], "feature_file");
        assert_eq!(kv["primary_key"], "feature_id");
        assert_eq!(kv["identity_composite"], FEATURE_IDENTITY_COMPOSITE);
        assert_eq!(kv["identity_hash_version"], "1");
        assert_eq!(kv["identity_source"], "derived");
        assert!(kv.contains_key("uuid") && kv.contains_key("creation_date"));
        let builder =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap()).unwrap();
        assert_eq!(builder.schema().metadata()["identity_source"], "derived");
    }

    #[test]
    fn feature_ids_derive_from_the_persisted_composite() {
        use arrow::array::{Float32Array, Int16Array, Int32Array, Int64Array, ListArray};
        use arrow::array::{Array, StringArray};
        let mut transferred = record("LFQ");
        transferred.rt = None;
        transferred.scan = Vec::new();
        let records = [record("LFQ"), transferred];
        assert_eq!(derived_feature_id(&records[0]), 2309576318768317102);
        assert_eq!(derived_feature_id(&records[1]), -1323498003646373698);
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        write_feature_parquet(&p, &records).unwrap();
        let kv = footer(&p);
        let composite: Vec<&str> = kv["identity_composite"].split(',').collect();
        assert_eq!(
            composite,
            ["run_file_name", "peptidoform", "charge", "rt", "scan", "observed_mz"]
        );
        let batch = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap())
            .unwrap()
            .build()
            .unwrap()
            .next()
            .unwrap()
            .unwrap();
        let col = |n: &str| batch.column_by_name(n).unwrap().clone();
        let ids = col("feature_id");
        let ids = ids.as_any().downcast_ref::<Int64Array>().unwrap();
        let run = col("run_file_name");
        let run = run.as_any().downcast_ref::<StringArray>().unwrap();
        let pf = col("peptidoform");
        let pf = pf.as_any().downcast_ref::<StringArray>().unwrap();
        let charge = col("charge");
        let charge = charge.as_any().downcast_ref::<Int16Array>().unwrap();
        let rt = col("rt");
        let rt = rt.as_any().downcast_ref::<Float32Array>().unwrap();
        let scan = col("scan");
        let scan = scan.as_any().downcast_ref::<ListArray>().unwrap();
        let mz = col("observed_mz");
        let mz = mz.as_any().downcast_ref::<Float32Array>().unwrap();
        for i in 0..batch.num_rows() {
            let scans = scan.value(i);
            let scans = scans.as_any().downcast_ref::<Int32Array>().unwrap();
            let mut c = Composite::new();
            c.string(run.value(i))
                .string(pf.value(i))
                .int(i64::from(charge.value(i)))
                .opt_float((!rt.is_null(i)).then(|| f64::from(rt.value(i))))
                .int_list(scans.values())
                .float(f64::from(mz.value(i)));
            assert_eq!(ids.value(i), c.id(), "row {i}");
        }
        assert_ne!(ids.value(0), ids.value(1));
    }

    #[test]
    fn two_features_with_one_identity_are_an_error_that_names_them() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        let named = |e: std::io::Error| {
            let e = e.to_string();
            assert!(e.contains("run run1"), "{e}");
            assert!(e.contains("PEPTIDEK[UNIMOD:737] charge 2"), "{e}");
            assert!(e.contains("[1234]"), "{e}");
        };
        let mut again = record("LFQ");
        again.feature_id = 8;
        named(write_feature_parquet(&p, &[record("LFQ"), again.clone()]).unwrap_err());
        assert!(!p.exists());

        let mut w = FeatureParquetWriter::new(&p);
        w.push(vec![record("LFQ")]).unwrap();
        w.push(vec![again]).unwrap();
        named(w.finish().unwrap_err());
        assert!(!p.exists());
    }

    #[test]
    fn records_without_mbr_columns_write_the_qpx_bytes() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        let records: Vec<_> = (0..5)
            .map(|i| {
                let mut r = record("LFQ");
                r.feature_id = i;
                r
            })
            .collect();
        write_records(&p, &records, false).unwrap();
        let b = std::fs::read(&p).unwrap();
        let n = b.len();
        let footer = u32::from_le_bytes(b[n - 8..n - 4].try_into().unwrap()) as usize;
        let data = &b[4..n - 8 - footer];
        let h = model::hash::fnv1a64(data);
        assert_eq!(
            (data.len(), h),
            (4719, 0xc692_892e_6002_9131),
            "data bytes {} hash {h:#018x}",
            data.len()
        );

        let builder =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap()).unwrap();
        assert_eq!(builder.schema().fields(), feature_schema().fields());
        let mut keys: Vec<&str> = builder
            .schema()
            .metadata()
            .keys()
            .map(String::as_str)
            .collect();
        keys.sort_unstable();
        assert_eq!(
            keys,
            [
                "compression_format",
                "creation_date",
                "creator",
                "file_type",
                "identity_composite",
                "identity_hash_version",
                "identity_source",
                "primary_key",
                "qpx_version",
                "software_provider",
                "uuid"
            ]
        );
    }

    #[test]
    fn mbr_columns_follow_the_qpx_columns_when_used() {
        use arrow::array::{Array, Float64Array, StringArray};
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        let mut transferred = record("LFQ");
        transferred.mbr = Some(MbrColumns {
            evidence_type: "transfer_ms1".into(),
            transfer_q: Some(0.004),
            quant_q: Some(0.004),
            quantity_se: Some(1.5e3),
            claimed_by: Some("OTHERK/2".into()),
            claim_co_apex: Some(true),
        });
        let mut plain = record("LFQ");
        plain.scan = vec![1235];
        write_feature_parquet(&p, &[transferred, plain]).unwrap();
        let builder =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&p).unwrap()).unwrap();
        let names: Vec<String> = builder
            .schema()
            .fields()
            .iter()
            .map(|f| f.name().clone())
            .collect();
        assert_eq!(names.len(), 39);
        assert_eq!(names[32], "psm_ids");
        assert_eq!(
            &names[33..],
            [
                "evidence_type",
                "transfer_q",
                "quant_q",
                "quantity_se",
                "claimed_by",
                "claim_co_apex"
            ]
        );
        let batch = builder.build().unwrap().next().unwrap().unwrap();
        let et = batch
            .column_by_name("evidence_type")
            .unwrap()
            .as_any()
            .downcast_ref::<StringArray>()
            .unwrap();
        assert_eq!(et.value(0), "transfer_ms1");
        assert!(et.is_null(1));
        let cb = batch
            .column_by_name("claimed_by")
            .unwrap()
            .as_any()
            .downcast_ref::<StringArray>()
            .unwrap();
        assert_eq!(cb.value(0), "OTHERK/2");
        assert!(cb.is_null(1));
        let q = batch
            .column_by_name("transfer_q")
            .unwrap()
            .as_any()
            .downcast_ref::<Float64Array>()
            .unwrap();
        assert_eq!(q.value(0), 0.004);
        assert!(q.is_null(1));
    }

    #[test]
    fn empty_table_is_valid() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("f.parquet");
        write_feature_parquet(&p, &[]).unwrap();
        let file = std::fs::File::open(&p).unwrap();
        let builder = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        assert_eq!(builder.schema().fields().len(), 33);
        FeatureParquetWriter::new_mbr(&p).finish().unwrap();
        let file = std::fs::File::open(&p).unwrap();
        let builder = ParquetRecordBatchReaderBuilder::try_new(file).unwrap();
        let names: Vec<&str> = builder
            .schema()
            .fields()
            .iter()
            .map(|f| f.name().as_str())
            .collect();
        assert!(names.contains(&"evidence_type") && names.contains(&"quantity_se"));
    }

    #[test]
    fn multiple_batches_preserve_feature_ids_and_psm_links() {
        use arrow::array::{Int64Array, ListArray};
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("features.parquet");
        let records: Vec<_> = (0..4097)
            .map(|i| {
                let mut r = record("LFQ");
                r.feature_id = i;
                r.scan = vec![i as i32];
                r.psm_ids = vec![i + 10];
                r
            })
            .collect();
        write_feature_parquet(&path, &records).unwrap();
        let builder =
            ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(path).unwrap()).unwrap();
        assert_eq!(builder.metadata().num_row_groups(), 2);
        let mut row = 0i64;
        for batch in builder.build().unwrap() {
            let batch = batch.unwrap();
            let ids = batch
                .column_by_name("feature_id")
                .unwrap()
                .as_any()
                .downcast_ref::<Int64Array>()
                .unwrap();
            let links = batch
                .column_by_name("psm_ids")
                .unwrap()
                .as_any()
                .downcast_ref::<ListArray>()
                .unwrap();
            for i in 0..batch.num_rows() {
                assert_eq!(ids.value(i), derived_feature_id(&records[row as usize]));
                let link = links.value(i);
                assert_eq!(
                    link.as_any().downcast_ref::<Int64Array>().unwrap().value(0),
                    row + 10
                );
                row += 1;
            }
        }
        assert_eq!(row, 4097);
    }
}
