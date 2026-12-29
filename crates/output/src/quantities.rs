pub mod runs;

use std::path::Path;
use std::sync::Arc;

use arrow::array::{
    ArrayRef, BooleanBuilder, Float32Builder, Float64Builder, Int32Builder, ListBuilder,
    StringBuilder, UInt16Builder, UInt32Builder, UInt8Builder,
};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::versioned::{read_table, write_table, ReadTable, TableVersion, BATCH_ROWS};

use quant::isobaric::Plex;
use quant::lfq::FeatureQuant;

#[derive(Debug, Clone, PartialEq)]
pub struct ModRecord {
    pub name: String,
    pub accession: Option<String>,
    pub position: i32,
    pub amino_acid: Option<char>,
}

impl ModRecord {
    /// One record per modification on the residue at `index` of a peptide of `len` residues.
    /// A residue that carries several modifications (a side-chain mod together with a terminal
    /// one, as a fixed TMT label on a peptide that starts with K) holds them as one stacked
    /// entry; each component is written as its own record, with its own accession and position.
    pub fn of_residue(index: usize, len: usize, aa: &model::amino_acid::AminoAcid) -> Vec<Self> {
        use model::modification::ModLocation::{CTerm, NTerm, ProtCTerm, ProtNTerm};
        let Some(stacked) = aa.mod_ else {
            return Vec::new();
        };
        stacked
            .components()
            .into_iter()
            .map(|m| {
                let (position, amino_acid) = match m.location {
                    NTerm | ProtNTerm if index == 0 => (0, None),
                    CTerm | ProtCTerm if index + 1 == len => (len as i32 + 1, None),
                    _ => (index as i32 + 1, Some(aa.residue as char)),
                };
                ModRecord {
                    name: m.name.clone(),
                    accession: m.accession.clone().filter(|a| !a.is_empty()),
                    position,
                    amino_acid,
                }
            })
            .collect()
    }
}

#[derive(Debug, Clone)]
pub struct QuantId {
    pub file_idx: usize,
    pub run: String,
    pub spec_id: String,
    pub scan: i32,
    pub rt_seconds: Option<f64>,
    pub sequence: String,
    pub peptidoform: String,
    pub modifications: Vec<ModRecord>,
    pub charge: u8,
    pub proteins: Vec<String>,
    pub is_decoy: bool,
    pub calculated_mz: f64,
    pub observed_mz: f64,
    pub q_value: Option<f64>,
    pub pep: Option<f64>,
    pub missed_cleavages: Option<i16>,
    pub psm_index: i64,
}

#[derive(Debug, Clone)]
pub struct TmtRow {
    pub id: QuantId,
    pub quant_scan_id: String,
    pub quant_ms_level: u8,
    pub purity: Option<f32>,
    pub explained: Option<f32>,
    pub raw: Vec<f32>,
    pub corrected: Vec<f32>,
    pub sn: Option<Vec<f32>>,
    pub interference: Option<f32>,
    pub unmixed: Option<Vec<f32>>,
    pub transfer: Option<TransferInfo>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct TransferInfo {
    pub quant_q: f64,
    pub accepted: bool,
    pub p_wrong: f32,
    pub noise_floor: f32,
    pub p_identity: f32,
    pub p_clean: f32,
    pub angle: f32,
    pub n_matched: u8,
    pub explained: f32,
    pub rt_z: f32,
    pub ppm: f32,
    pub donor_q: f64,
    pub n_donors: u16,
    pub donor_run: String,
    pub batch_cos: f32,
}

impl TmtRow {
    pub fn intensity_sum(&self) -> f32 {
        self.raw.iter().map(|v| v.max(0.0)).sum()
    }

    pub fn sn_sum(&self) -> Option<f32> {
        self.sn.as_ref().map(|sn| sn.iter().sum())
    }

    pub fn is_quantified(&self) -> bool {
        self.transfer.as_ref().is_none_or(|t| t.accepted)
    }
}

#[derive(Debug, Clone)]
pub struct LfqRow {
    pub id: QuantId,
    pub feature: FeatureQuant,
    pub score: f32,
    pub feature_q_value: Option<f64>,
    pub decoy_score: Option<f32>,
}

const TMT_TABLE: TableVersion = TableVersion {
    key: "andes.tmt.schema",
    version: "2.2",
    major: 2,
    what: "isobaric quantification table",
};
const LFQ_TABLE: TableVersion = TableVersion {
    key: "andes.lfq.schema",
    version: "1.0",
    major: 1,
    what: "label-free quantification table",
};
pub const TMT_PLEX_KEY: &str = "andes.tmt.plex";
pub const TMT_CORRECTED_KEY: &str = "andes.tmt.corrected";
pub const TMT_UNMIX_KEY: &str = "andes.tmt.unmix";
pub const TMT_UNMIX_STRENGTH_KEY: &str = "andes.tmt.unmix_strength";

#[derive(Debug, Clone, PartialEq)]
pub struct UnmixMeta {
    pub mode: &'static str,
    pub strengths: Vec<(String, f64)>,
}
pub const TMT_MBR_KEY: &str = "andes.tmt.mbr";
pub const LFQ_RUNS_KEY: &str = "andes.lfq.runs";
pub const LFQ_FEATURE_FDR_KEY: &str = "andes.lfq.feature_fdr";
pub const LFQ_MIN_COSINE_KEY: &str = "andes.lfq.min_cosine";

fn channel_prefix(plex: Plex) -> &'static str {
    if matches!(plex, Plex::Itraq4 | Plex::Itraq8) {
        "itraq"
    } else {
        "tmt"
    }
}

fn mbr_fields() -> Vec<Field> {
    vec![
        Field::new("evidence_type", DataType::Utf8, false),
        Field::new("quant_q", DataType::Float64, true),
        Field::new("accepted", DataType::Boolean, true),
        Field::new("p_wrong", DataType::Float32, true),
        Field::new("noise_floor", DataType::Float32, true),
        Field::new("p_identity", DataType::Float32, true),
        Field::new("p_clean", DataType::Float32, true),
        Field::new("transfer_angle", DataType::Float32, true),
        Field::new("transfer_matched", DataType::UInt8, true),
        Field::new("transfer_explained", DataType::Float32, true),
        Field::new("transfer_rt_z", DataType::Float32, true),
        Field::new("transfer_ppm", DataType::Float32, true),
        Field::new("donor_q", DataType::Float64, true),
        Field::new("donor_runs", DataType::UInt16, true),
        Field::new("donor_run", DataType::Utf8, true),
        Field::new("donor_batch_cos", DataType::Float32, true),
    ]
}

fn tmt_schema(plex: Plex, corrected: bool, unmixed: bool, mbr: bool) -> Schema {
    let prefix = channel_prefix(plex);
    let mut fields = vec![
        Field::new("filename", DataType::Utf8, false),
        Field::new("scannr", DataType::Int32, false),
        Field::new("spec_id", DataType::Utf8, false),
        Field::new("quant_scan", DataType::Utf8, false),
        Field::new("quant_ms_level", DataType::UInt8, false),
        Field::new("rt", DataType::Float64, true),
        Field::new("peptide", DataType::Utf8, false),
        Field::new("charge", DataType::UInt8, false),
        Field::new("proteins", DataType::Utf8, false),
        Field::new("is_decoy", DataType::Boolean, false),
        Field::new("psm_q_value", DataType::Float64, true),
        Field::new("psm_pep", DataType::Float64, true),
        Field::new("purity", DataType::Float32, true),
        Field::new("explained_ion_current", DataType::Float32, true),
    ];
    for c in plex.channels() {
        fields.push(Field::new(
            format!("{prefix}_{}", c.name),
            DataType::Float32,
            false,
        ));
    }
    if corrected {
        for c in plex.channels() {
            fields.push(Field::new(
                format!("raw_{prefix}_{}", c.name),
                DataType::Float32,
                false,
            ));
        }
    }
    fields.extend([
        Field::new("reporter_intensity_sum", DataType::Float32, false),
        Field::new("reporter_sn_sum", DataType::Float32, true),
    ]);
    for c in plex.channels() {
        fields.push(Field::new(
            format!("sn_{prefix}_{}", c.name),
            DataType::Float32,
            true,
        ));
    }
    if unmixed {
        fields.push(Field::new("interference", DataType::Float32, true));
        for c in plex.channels() {
            fields.push(Field::new(
                format!("unmix_{prefix}_{}", c.name),
                DataType::Float32,
                true,
            ));
        }
    }
    if mbr {
        fields.extend(mbr_fields());
    }
    Schema::new(fields)
}

fn tmt_batch(
    schema: &Arc<Schema>,
    n_channels: usize,
    corrected: bool,
    unmixed: bool,
    mbr: bool,
    rows: &[TmtRow],
) -> Result<RecordBatch, String> {
    let mut filename = StringBuilder::new();
    let mut scannr = Int32Builder::new();
    let mut spec_id = StringBuilder::new();
    let mut quant_scan = StringBuilder::new();
    let mut level = UInt8Builder::new();
    let mut rt = Float64Builder::new();
    let mut peptide = StringBuilder::new();
    let mut charge = UInt8Builder::new();
    let mut proteins = StringBuilder::new();
    let mut decoy = BooleanBuilder::new();
    let mut q = Float64Builder::new();
    let mut pep = Float64Builder::new();
    let mut purity = Float32Builder::new();
    let mut explained_current = Float32Builder::new();
    let mut shown: Vec<Float32Builder> = (0..n_channels).map(|_| Float32Builder::new()).collect();
    let mut raw: Vec<Float32Builder> = (0..n_channels).map(|_| Float32Builder::new()).collect();
    let mut sum = Float32Builder::new();
    let mut sn_sum = Float32Builder::new();
    let mut sn: Vec<Float32Builder> = (0..n_channels).map(|_| Float32Builder::new()).collect();
    let mut interference = Float32Builder::new();
    let mut unmix: Vec<Float32Builder> = (0..n_channels).map(|_| Float32Builder::new()).collect();
    let mut evidence = StringBuilder::new();
    let mut quant_q = Float64Builder::new();
    let mut accepted = BooleanBuilder::new();
    let mut p_wrong = Float32Builder::new();
    let mut floor = Float32Builder::new();
    let mut p_identity = Float32Builder::new();
    let mut p_clean = Float32Builder::new();
    let mut angle = Float32Builder::new();
    let mut matched = UInt8Builder::new();
    let mut explained = Float32Builder::new();
    let mut rt_z = Float32Builder::new();
    let mut ppm = Float32Builder::new();
    let mut donor_q = Float64Builder::new();
    let mut donor_runs = UInt16Builder::new();
    let mut donor_run = StringBuilder::new();
    let mut batch_cos = Float32Builder::new();
    for r in rows {
        let id = &r.id;
        if r.raw.len() != n_channels
            || r.corrected.len() != n_channels
            || r.sn.as_ref().is_some_and(|v| v.len() != n_channels)
            || r.unmixed.as_ref().is_some_and(|v| v.len() != n_channels)
        {
            return Err(format!(
                "{}: reporter values do not match the {n_channels} channels",
                id.spec_id
            ));
        }
        filename.append_value(&id.run);
        scannr.append_value(id.scan);
        spec_id.append_value(&id.spec_id);
        quant_scan.append_value(&r.quant_scan_id);
        level.append_value(r.quant_ms_level);
        rt.append_option(id.rt_seconds);
        peptide.append_value(&id.peptidoform);
        charge.append_value(id.charge);
        proteins.append_value(id.proteins.join(";"));
        decoy.append_value(id.is_decoy);
        q.append_option(id.q_value);
        pep.append_option(id.pep);
        purity.append_option(r.purity);
        explained_current.append_option(r.explained);
        let values = if corrected { &r.corrected } else { &r.raw };
        for (b, &v) in shown.iter_mut().zip(values) {
            b.append_value(v);
        }
        for (b, &v) in raw.iter_mut().zip(&r.raw) {
            b.append_value(v);
        }
        sum.append_value(r.intensity_sum());
        sn_sum.append_option(r.sn_sum());
        for (i, b) in sn.iter_mut().enumerate() {
            b.append_option(r.sn.as_ref().map(|v| v[i]));
        }
        interference.append_option(r.interference);
        for (i, b) in unmix.iter_mut().enumerate() {
            b.append_option(r.unmixed.as_ref().map(|v| v[i]));
        }
        let t = r.transfer.as_ref();
        evidence.append_value(if t.is_some() {
            "transferred"
        } else {
            "identified"
        });
        quant_q.append_option(t.map(|t| t.quant_q));
        accepted.append_option(t.map(|t| t.accepted));
        p_wrong.append_option(t.map(|t| t.p_wrong));
        floor.append_option(t.map(|t| t.noise_floor));
        p_identity.append_option(t.map(|t| t.p_identity));
        p_clean.append_option(t.map(|t| t.p_clean));
        angle.append_option(t.map(|t| t.angle));
        matched.append_option(t.map(|t| t.n_matched));
        explained.append_option(t.map(|t| t.explained));
        rt_z.append_option(t.map(|t| t.rt_z));
        ppm.append_option(t.map(|t| t.ppm));
        donor_q.append_option(t.map(|t| t.donor_q));
        donor_runs.append_option(t.map(|t| t.n_donors));
        donor_run.append_option(t.map(|t| t.donor_run.as_str()));
        batch_cos.append_option(t.map(|t| t.batch_cos));
    }
    let mut cols: Vec<ArrayRef> = vec![
        Arc::new(filename.finish()),
        Arc::new(scannr.finish()),
        Arc::new(spec_id.finish()),
        Arc::new(quant_scan.finish()),
        Arc::new(level.finish()),
        Arc::new(rt.finish()),
        Arc::new(peptide.finish()),
        Arc::new(charge.finish()),
        Arc::new(proteins.finish()),
        Arc::new(decoy.finish()),
        Arc::new(q.finish()),
        Arc::new(pep.finish()),
        Arc::new(purity.finish()),
        Arc::new(explained_current.finish()),
    ];
    cols.extend(shown.iter_mut().map(|b| Arc::new(b.finish()) as ArrayRef));
    if corrected {
        cols.extend(raw.iter_mut().map(|b| Arc::new(b.finish()) as ArrayRef));
    }
    cols.push(Arc::new(sum.finish()));
    cols.push(Arc::new(sn_sum.finish()));
    cols.extend(sn.iter_mut().map(|b| Arc::new(b.finish()) as ArrayRef));
    if unmixed {
        cols.push(Arc::new(interference.finish()));
        cols.extend(unmix.iter_mut().map(|b| Arc::new(b.finish()) as ArrayRef));
    }
    if mbr {
        cols.push(Arc::new(evidence.finish()));
        cols.push(Arc::new(quant_q.finish()));
        cols.push(Arc::new(accepted.finish()));
        cols.push(Arc::new(p_wrong.finish()));
        cols.push(Arc::new(floor.finish()));
        cols.push(Arc::new(p_identity.finish()));
        cols.push(Arc::new(p_clean.finish()));
        cols.push(Arc::new(angle.finish()));
        cols.push(Arc::new(matched.finish()));
        cols.push(Arc::new(explained.finish()));
        cols.push(Arc::new(rt_z.finish()));
        cols.push(Arc::new(ppm.finish()));
        cols.push(Arc::new(donor_q.finish()));
        cols.push(Arc::new(donor_runs.finish()));
        cols.push(Arc::new(donor_run.finish()));
        cols.push(Arc::new(batch_cos.finish()));
    }
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

pub fn write_tmt_parquet(
    path: &Path,
    plex: Plex,
    rows: &[TmtRow],
    corrected: bool,
    unmixed: Option<&UnmixMeta>,
) -> Result<(), String> {
    write_tmt(path, plex, rows, corrected, unmixed, false)
}

pub fn write_tmt_parquet_mbr(
    path: &Path,
    plex: Plex,
    rows: &[TmtRow],
    corrected: bool,
    unmixed: Option<&UnmixMeta>,
) -> Result<(), String> {
    write_tmt(path, plex, rows, corrected, unmixed, true)
}

fn write_tmt(
    path: &Path,
    plex: Plex,
    rows: &[TmtRow],
    corrected: bool,
    unmix: Option<&UnmixMeta>,
    mbr: bool,
) -> Result<(), String> {
    let unmixed = unmix.is_some();
    let schema = Arc::new(tmt_schema(plex, corrected, unmixed, mbr));
    let n = plex.n_channels();
    let batches = rows
        .chunks(BATCH_ROWS)
        .map(|c| tmt_batch(&schema, n, corrected, unmixed, mbr, c));
    let mut meta = vec![
        (TMT_PLEX_KEY, plex.name().to_string()),
        (TMT_CORRECTED_KEY, corrected.to_string()),
        (TMT_UNMIX_KEY, unmix.map_or("off", |u| u.mode).to_string()),
    ];
    if let Some(u) = unmix {
        let strengths: Vec<String> = u
            .strengths
            .iter()
            .map(|(run, l)| format!("{run}={l:.2}"))
            .collect();
        meta.push((TMT_UNMIX_STRENGTH_KEY, strengths.join(",")));
    }
    if mbr {
        meta.push((TMT_MBR_KEY, "true".to_string()));
    }
    write_table(
        path,
        &TMT_TABLE,
        if mbr { "2.3" } else { TMT_TABLE.version },
        schema.clone(),
        batches,
        &meta,
    )
}

pub fn read_tmt_parquet(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &TMT_TABLE)
}

fn lfq_schema() -> Schema {
    Schema::new(vec![
        Field::new("filename", DataType::Utf8, false),
        Field::new("peptide", DataType::Utf8, false),
        Field::new("charge", DataType::UInt8, false),
        Field::new("proteins", DataType::Utf8, false),
        Field::new("scannr", DataType::Int32, false),
        Field::new("spec_id", DataType::Utf8, false),
        Field::new("psm_q_value", DataType::Float64, true),
        Field::new("calc_mz", DataType::Float64, false),
        Field::new("rt_anchor", DataType::Float64, true),
        Field::new("rt_apex", DataType::Float64, false),
        Field::new("rt_start", DataType::Float64, false),
        Field::new("rt_stop", DataType::Float64, false),
        Field::new("n_scans", DataType::UInt32, false),
        Field::new("area", DataType::Float64, false),
        Field::new("apex_intensity", DataType::Float32, false),
        Field::new(
            "isotope_areas",
            DataType::List(Arc::new(Field::new("item", DataType::Float64, true))),
            false,
        ),
        Field::new("cosine", DataType::Float32, false),
        Field::new("n_isotopes", DataType::UInt32, false),
        Field::new("score", DataType::Float32, false),
        Field::new("decoy_score", DataType::Float32, true),
        Field::new("feature_q_value", DataType::Float64, true),
        Field::new("accepted", DataType::Boolean, false),
    ])
}

fn lfq_batch(
    schema: &Arc<Schema>,
    rows: &[LfqRow],
    accepted: &[bool],
) -> Result<RecordBatch, String> {
    let mut filename = StringBuilder::new();
    let mut peptide = StringBuilder::new();
    let mut charge = UInt8Builder::new();
    let mut proteins = StringBuilder::new();
    let mut scannr = Int32Builder::new();
    let mut spec_id = StringBuilder::new();
    let mut psm_q = Float64Builder::new();
    let mut calc_mz = Float64Builder::new();
    let mut rt_anchor = Float64Builder::new();
    let mut rt_apex = Float64Builder::new();
    let mut rt_start = Float64Builder::new();
    let mut rt_stop = Float64Builder::new();
    let mut n_scans = UInt32Builder::new();
    let mut area = Float64Builder::new();
    let mut apex_intensity = Float32Builder::new();
    let mut iso = ListBuilder::new(Float64Builder::new());
    let mut cosine = Float32Builder::new();
    let mut n_iso = UInt32Builder::new();
    let mut score = Float32Builder::new();
    let mut decoy_score = Float32Builder::new();
    let mut feature_q = Float64Builder::new();
    let mut acc = BooleanBuilder::new();
    for (r, &ok) in rows.iter().zip(accepted) {
        let f = &r.feature;
        filename.append_value(&r.id.run);
        peptide.append_value(&r.id.peptidoform);
        charge.append_value(r.id.charge);
        proteins.append_value(r.id.proteins.join(";"));
        scannr.append_value(r.id.scan);
        spec_id.append_value(&r.id.spec_id);
        psm_q.append_option(r.id.q_value);
        calc_mz.append_value(r.id.calculated_mz);
        rt_anchor.append_option(r.id.rt_seconds);
        rt_apex.append_value(f.apex_rt);
        rt_start.append_value(f.rt_start);
        rt_stop.append_value(f.rt_stop);
        n_scans.append_value(f.n_scans);
        area.append_value(f.area);
        apex_intensity.append_value(f.apex_intensity);
        iso.values().append_slice(&f.isotope_areas);
        iso.append(true);
        cosine.append_value(f.cosine);
        n_iso.append_value(f.n_isotopes_found);
        score.append_value(r.score);
        decoy_score.append_option(r.decoy_score);
        feature_q.append_option(r.feature_q_value);
        acc.append_value(ok);
    }
    let cols: Vec<ArrayRef> = vec![
        Arc::new(filename.finish()),
        Arc::new(peptide.finish()),
        Arc::new(charge.finish()),
        Arc::new(proteins.finish()),
        Arc::new(scannr.finish()),
        Arc::new(spec_id.finish()),
        Arc::new(psm_q.finish()),
        Arc::new(calc_mz.finish()),
        Arc::new(rt_anchor.finish()),
        Arc::new(rt_apex.finish()),
        Arc::new(rt_start.finish()),
        Arc::new(rt_stop.finish()),
        Arc::new(n_scans.finish()),
        Arc::new(area.finish()),
        Arc::new(apex_intensity.finish()),
        Arc::new(iso.finish()),
        Arc::new(cosine.finish()),
        Arc::new(n_iso.finish()),
        Arc::new(score.finish()),
        Arc::new(decoy_score.finish()),
        Arc::new(feature_q.finish()),
        Arc::new(acc.finish()),
    ];
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

#[derive(Debug, Clone)]
pub struct LfqTableMeta<'a> {
    pub runs: &'a [String],
    pub feature_fdr: f64,
    pub min_cosine: f32,
}

pub fn write_lfq_parquet(
    path: &Path,
    rows: &[LfqRow],
    accepted: &[bool],
    meta: &LfqTableMeta<'_>,
) -> Result<(), String> {
    if accepted.len() != rows.len() {
        return Err(format!(
            "{}: {} accepted flags for {} rows",
            path.display(),
            accepted.len(),
            rows.len()
        ));
    }
    let schema = Arc::new(lfq_schema());
    let batches = rows
        .chunks(BATCH_ROWS)
        .zip(accepted.chunks(BATCH_ROWS))
        .map(|(r, a)| lfq_batch(&schema, r, a));
    write_table(
        path,
        &LFQ_TABLE,
        LFQ_TABLE.version,
        schema.clone(),
        batches,
        &[
            (LFQ_RUNS_KEY, meta.runs.join("\n")),
            (LFQ_FEATURE_FDR_KEY, meta.feature_fdr.to_string()),
            (LFQ_MIN_COSINE_KEY, meta.min_cosine.to_string()),
        ],
    )
}

pub fn read_lfq_parquet(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &LFQ_TABLE)
}

#[derive(Debug, Clone, PartialEq)]
pub struct LabelRow {
    pub run: String,
    pub peptide: String,
    pub sequence: String,
    pub charge: u8,
    pub proteins: Vec<String>,
    pub channel: u8,
    pub channel_name: String,
    pub label: Option<String>,
    pub status: String,
    pub spec_id: Option<String>,
    pub psm_q_value: Option<f64>,
    pub rt_psm: Option<f64>,
    pub labelled_peptidoform: Option<String>,
    pub mz: f64,
    pub rt_apex: f64,
    pub rt_shift: f64,
    pub width: f64,
    pub quantity: f64,
    pub quantity_se: f64,
    pub quantity_upper: f64,
    pub llr: f64,
    pub envelope_cos: f64,
    pub coherence: f64,
    pub m1_ratio: f64,
    pub mass_err_ppm: Option<f64>,
    pub channel_q_value: Option<f64>,
    pub group_llr: f64,
    pub transfer: bool,
    pub transfer_q_value: Option<f64>,
    pub log2_ratio: Option<f64>,
    pub log2_ratio_se: Option<f64>,
    pub log2_ratio_normalized: Option<f64>,
    pub converted_fraction: Option<f64>,
    pub trace_quantity: f64,
}

const LABEL_TABLE: TableVersion = TableVersion {
    key: "andes.label.schema",
    version: "1.0",
    major: 1,
    what: "labelled-pair quantification table",
};
pub const LABEL_SPEC_KEY: &str = "andes.label.channels";
pub const LABEL_REFERENCE_KEY: &str = "andes.label.reference";
pub const LABEL_RUNS_KEY: &str = "andes.label.runs";

#[derive(Debug, Clone)]
pub struct LabelTableMeta<'a> {
    pub channels: &'a [String],
    pub reference: usize,
    pub runs: &'a [String],
    pub extra: &'a [(String, String)],
}

fn label_schema() -> Schema {
    let f = |n: &str, t: DataType, null: bool| Field::new(n, t, null);
    Schema::new(vec![
        f("filename", DataType::Utf8, false),
        f("peptide", DataType::Utf8, false),
        f("sequence", DataType::Utf8, false),
        f("charge", DataType::UInt8, false),
        f("proteins", DataType::Utf8, false),
        f("channel", DataType::UInt8, false),
        f("channel_name", DataType::Utf8, false),
        f("label", DataType::Utf8, true),
        f("status", DataType::Utf8, false),
        f("spec_id", DataType::Utf8, true),
        f("psm_q_value", DataType::Float64, true),
        f("rt_psm", DataType::Float64, true),
        f("labelled_peptidoform", DataType::Utf8, true),
        f("mz", DataType::Float64, false),
        f("rt_apex", DataType::Float64, false),
        f("rt_shift", DataType::Float64, false),
        f("width", DataType::Float64, false),
        f("quantity", DataType::Float64, false),
        f("quantity_se", DataType::Float64, false),
        f("quantity_upper", DataType::Float64, false),
        f("llr", DataType::Float64, false),
        f("envelope_cos", DataType::Float64, false),
        f("coherence", DataType::Float64, false),
        f("m1_ratio", DataType::Float64, false),
        f("mass_err_ppm", DataType::Float64, true),
        f("channel_q_value", DataType::Float64, true),
        f("group_llr", DataType::Float64, false),
        f("transfer", DataType::Boolean, false),
        f("transfer_q_value", DataType::Float64, true),
        f("log2_ratio", DataType::Float64, true),
        f("log2_ratio_se", DataType::Float64, true),
        f("log2_ratio_normalized", DataType::Float64, true),
        f("converted_fraction", DataType::Float64, true),
        f("trace_quantity", DataType::Float64, false),
    ])
}

fn label_batch(schema: &Arc<Schema>, rows: &[LabelRow]) -> Result<RecordBatch, String> {
    let mut filename = StringBuilder::new();
    let mut peptide = StringBuilder::new();
    let mut sequence = StringBuilder::new();
    let mut charge = UInt8Builder::new();
    let mut proteins = StringBuilder::new();
    let mut channel = UInt8Builder::new();
    let mut channel_name = StringBuilder::new();
    let mut label = StringBuilder::new();
    let mut status = StringBuilder::new();
    let mut spec_id = StringBuilder::new();
    let mut psm_q = Float64Builder::new();
    let mut rt_psm = Float64Builder::new();
    let mut labelled = StringBuilder::new();
    let mut f64s: Vec<Float64Builder> = (0..12).map(|_| Float64Builder::new()).collect();
    let mut channel_q = Float64Builder::new();
    let mut group_llr = Float64Builder::new();
    let mut transfer = BooleanBuilder::new();
    let mut transfer_q = Float64Builder::new();
    let mut ratio = Float64Builder::new();
    let mut ratio_se = Float64Builder::new();
    let mut ratio_norm = Float64Builder::new();
    let mut converted = Float64Builder::new();
    let mut trace_q = Float64Builder::new();
    for r in rows {
        filename.append_value(&r.run);
        peptide.append_value(&r.peptide);
        sequence.append_value(&r.sequence);
        charge.append_value(r.charge);
        proteins.append_value(r.proteins.join(";"));
        channel.append_value(r.channel);
        channel_name.append_value(&r.channel_name);
        label.append_option(r.label.as_deref());
        status.append_value(&r.status);
        spec_id.append_option(r.spec_id.as_deref());
        psm_q.append_option(r.psm_q_value);
        rt_psm.append_option(r.rt_psm);
        labelled.append_option(r.labelled_peptidoform.as_deref());
        for (b, v) in f64s.iter_mut().zip([
            Some(r.mz),
            Some(r.rt_apex),
            Some(r.rt_shift),
            Some(r.width),
            Some(r.quantity),
            Some(r.quantity_se),
            Some(r.quantity_upper),
            Some(r.llr),
            Some(r.envelope_cos),
            Some(r.coherence),
            Some(r.m1_ratio),
            r.mass_err_ppm,
        ]) {
            b.append_option(v);
        }
        channel_q.append_option(r.channel_q_value);
        group_llr.append_value(r.group_llr);
        transfer.append_value(r.transfer);
        transfer_q.append_option(r.transfer_q_value);
        ratio.append_option(r.log2_ratio);
        ratio_se.append_option(r.log2_ratio_se);
        ratio_norm.append_option(r.log2_ratio_normalized);
        converted.append_option(r.converted_fraction);
        trace_q.append_value(r.trace_quantity);
    }
    let mut cols: Vec<ArrayRef> = vec![
        Arc::new(filename.finish()),
        Arc::new(peptide.finish()),
        Arc::new(sequence.finish()),
        Arc::new(charge.finish()),
        Arc::new(proteins.finish()),
        Arc::new(channel.finish()),
        Arc::new(channel_name.finish()),
        Arc::new(label.finish()),
        Arc::new(status.finish()),
        Arc::new(spec_id.finish()),
        Arc::new(psm_q.finish()),
        Arc::new(rt_psm.finish()),
        Arc::new(labelled.finish()),
    ];
    for mut b in f64s {
        cols.push(Arc::new(b.finish()));
    }
    cols.extend([
        Arc::new(channel_q.finish()) as ArrayRef,
        Arc::new(group_llr.finish()),
        Arc::new(transfer.finish()),
        Arc::new(transfer_q.finish()),
        Arc::new(ratio.finish()),
        Arc::new(ratio_se.finish()),
        Arc::new(ratio_norm.finish()),
        Arc::new(converted.finish()),
        Arc::new(trace_q.finish()),
    ]);
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

pub fn write_label_parquet(
    path: &Path,
    rows: &[LabelRow],
    meta: &LabelTableMeta<'_>,
) -> Result<(), String> {
    let schema = Arc::new(label_schema());
    let batches = rows.chunks(BATCH_ROWS).map(|r| label_batch(&schema, r));
    write_table(
        path,
        &LABEL_TABLE,
        LABEL_TABLE.version,
        schema.clone(),
        batches,
        &[
            (
                LABEL_SPEC_KEY,
                meta.channels
                    .iter()
                    .enumerate()
                    .map(|(i, c)| format!("{}: {c}", i + 1))
                    .collect::<Vec<_>>()
                    .join("\n"),
            ),
            (LABEL_REFERENCE_KEY, (meta.reference + 1).to_string()),
            (LABEL_RUNS_KEY, meta.runs.join("\n")),
        ]
        .into_iter()
        .chain(meta.extra.iter().map(|(k, v)| (k.as_str(), v.clone())))
        .collect::<Vec<_>>()[..],
    )
}

pub fn read_label_parquet(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &LABEL_TABLE)
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::amino_acid::AminoAcid;
    use model::modification::{leak_mod, ModLocation, Modification, ResidueSpec};

    fn modified(residue: u8, location: ModLocation, accession: Option<&str>) -> AminoAcid {
        let m = leak_mod(Modification {
            name: "Mod".into(),
            mass_delta: 42.01,
            residue: ResidueSpec::Wildcard,
            location,
            fixed: false,
            accession: accession.map(String::from),
            neutral_losses: Vec::new(),
            loss_class: 0,
            annotated_site_mass: None,
            blocks_cleavage: false,
            parts: Vec::new(),
            diagnostic_ions: Vec::new(),
        });
        AminoAcid::standard(residue).unwrap().with_mod(m)
    }

    #[test]
    fn terminal_modifications_use_the_terminal_positions() {
        let at = |i, len, loc, acc| {
            let mut v = ModRecord::of_residue(i, len, &modified(b'K', loc, acc));
            assert!(v.len() <= 1);
            v.pop()
        };
        let nterm = at(0, 8, ModLocation::NTerm, Some("UNIMOD:1")).unwrap();
        assert_eq!((nterm.position, nterm.amino_acid), (0, None));
        let prot = at(0, 8, ModLocation::ProtNTerm, None).unwrap();
        assert_eq!((prot.position, prot.amino_acid), (0, None));
        let cterm = at(7, 8, ModLocation::CTerm, None).unwrap();
        assert_eq!((cterm.position, cterm.amino_acid), (9, None));
        let side = at(0, 8, ModLocation::Anywhere, Some("UNIMOD:21")).unwrap();
        assert_eq!((side.position, side.amino_acid), (1, Some('K')));
        let inner = at(3, 8, ModLocation::Anywhere, Some("")).unwrap();
        assert_eq!((inner.position, inner.accession), (4, None));
        assert!(ModRecord::of_residue(0, 8, &AminoAcid::standard(b'K').unwrap()).is_empty());
    }

    #[test]
    fn stacked_modifications_are_written_one_record_each() {
        let part = |name: &str, location, accession: &str| -> &'static Modification {
            leak_mod(Modification {
                name: name.into(),
                mass_delta: 229.162932,
                residue: ResidueSpec::Wildcard,
                location,
                fixed: true,
                accession: Some(accession.into()),
                neutral_losses: Vec::new(),
                loss_class: 0,
                annotated_site_mass: None,
                blocks_cleavage: false,
                parts: Vec::new(),
                diagnostic_ions: Vec::new(),
            })
        };
        let nterm = part("TMT6plex", ModLocation::NTerm, "UNIMOD:737");
        let side = part("TMT6plex", ModLocation::Anywhere, "UNIMOD:737");
        let stacked = leak_mod(Modification {
            name: "TMT6plex+TMT6plex".into(),
            mass_delta: 2.0 * 229.162932,
            residue: ResidueSpec::Specific(b'K'),
            location: ModLocation::NTerm,
            fixed: true,
            accession: None,
            neutral_losses: Vec::new(),
            loss_class: 0,
            annotated_site_mass: None,
            blocks_cleavage: false,
            parts: vec![side, nterm],
            diagnostic_ions: Vec::new(),
        });
        let aa = AminoAcid::standard(b'K').unwrap().with_mod(stacked);
        let mut got = ModRecord::of_residue(0, 9, &aa);
        got.sort_by_key(|r| r.position);
        let want: Vec<(i32, Option<char>, Option<&str>)> = vec![
            (0, None, Some("UNIMOD:737")),
            (1, Some('K'), Some("UNIMOD:737")),
        ];
        let seen: Vec<(i32, Option<char>, Option<&str>)> = got
            .iter()
            .map(|r| (r.position, r.amino_acid, r.accession.as_deref()))
            .collect();
        assert_eq!(seen, want);
        assert!(got.iter().all(|r| r.name == "TMT6plex"));
    }
    use crate::versioned::{column, opt};
    use arrow::array::{
        Array, BooleanArray, Float32Array, Float64Array, Int32Array, ListArray, StringArray,
        UInt32Array,
    };

    #[test]
    fn label_table_round_trips() {
        let dir = std::env::temp_dir().join(format!("andes_label_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("x.label.parquet");
        let row = LabelRow {
            run: "r1".into(),
            peptide: "PEPTIDEK".into(),
            sequence: "PEPTIDEK".into(),
            charge: 2,
            proteins: vec!["P1".into()],
            channel: 2,
            channel_name: "Lys8+Arg10".into(),
            label: Some("SILAC heavy".into()),
            status: "match_channel".into(),
            spec_id: None,
            psm_q_value: None,
            rt_psm: None,
            labelled_peptidoform: None,
            mz: 500.1,
            rt_apex: 100.0,
            rt_shift: 0.0,
            width: 4.0,
            quantity: 1e6,
            quantity_se: 1e3,
            quantity_upper: 1.002e6,
            llr: 300.0,
            envelope_cos: 0.99,
            coherence: 0.95,
            m1_ratio: 0.01,
            mass_err_ppm: Some(0.5),
            channel_q_value: Some(0.001),
            group_llr: 900.0,
            transfer: false,
            transfer_q_value: None,
            log2_ratio: Some(-1.0),
            log2_ratio_se: Some(0.02),
            log2_ratio_normalized: Some(-0.9),
            converted_fraction: None,
            trace_quantity: 0.0,
        };
        let channels = vec!["light".to_string(), "Lys8+Arg10".to_string()];
        let runs = vec!["r1".to_string()];
        write_label_parquet(
            &path,
            &[row],
            &LabelTableMeta {
                channels: &channels,
                reference: 0,
                runs: &runs,
                extra: &[],
            },
        )
        .unwrap();
        let t = read_label_parquet(&path).unwrap();
        let n: usize = t.batches.iter().map(|b| b.num_rows()).sum();
        assert_eq!(n, 1);
        assert_eq!(t.batches[0].num_columns(), 34);
        std::fs::remove_dir_all(&dir).ok();
    }

    fn id(run: &str, file_idx: usize, pep: &str, z: u8) -> QuantId {
        QuantId {
            file_idx,
            run: run.to_string(),
            spec_id: format!("{run}.scan=5"),
            scan: 5,
            rt_seconds: Some(100.0),
            sequence: pep.to_string(),
            peptidoform: pep.to_string(),
            modifications: vec![],
            charge: z,
            proteins: vec!["P1".into()],
            is_decoy: false,
            calculated_mz: 500.0,
            observed_mz: 500.001,
            q_value: Some(0.001),
            pep: None,
            missed_cleavages: Some(0),
            psm_index: 0,
        }
    }

    fn feature(area: f64) -> FeatureQuant {
        FeatureQuant {
            apex_rt: 101.0,
            rt_start: 95.0,
            rt_stop: 107.0,
            area,
            apex_intensity: 1000.0,
            isotope_areas: vec![area * 0.6, area * 0.4],
            cosine: 0.98,
            n_isotopes_found: 2,
            rt_delta_s: 1.0,
            n_scans: 13,
        }
    }

    fn tmt_row() -> TmtRow {
        TmtRow {
            id: id("run1", 0, "PEPTIDEK", 2),
            quant_scan_id: "scan=5".into(),
            quant_ms_level: 2,
            purity: Some(0.9),
            explained: Some(0.4),
            raw: vec![1.0, 2.0, 3.0, 4.0],
            corrected: vec![1.1, 2.1, 3.1, 4.1],
            sn: Some(vec![11.0, 21.0, 31.0, 41.0]),
            interference: None,
            unmixed: None,
            transfer: None,
        }
    }

    fn names(t: &ReadTable) -> Vec<String> {
        t.batches[0]
            .schema()
            .fields()
            .iter()
            .map(|f| f.name().clone())
            .collect()
    }

    fn f32_at(b: &RecordBatch, name: &str, path: &Path) -> Vec<Option<f32>> {
        let a = column::<Float32Array>(b, name, path).unwrap();
        (0..a.len()).map(|i| opt(a, i)).collect()
    }

    #[test]
    fn tmt_parquet_has_one_column_per_channel_and_the_measures_of_a_scan() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.tmt.parquet");
        let mut unmeasured = tmt_row();
        unmeasured.sn = None;
        unmeasured.purity = None;
        unmeasured.explained = None;
        unmeasured.id.q_value = None;
        write_tmt_parquet(&p, Plex::Itraq4, &[tmt_row(), unmeasured], true, None).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert_eq!(
            t.meta.get(TMT_PLEX_KEY).map(String::as_str),
            Some("itraq4plex")
        );
        assert_eq!(
            t.meta.get(TMT_CORRECTED_KEY).map(String::as_str),
            Some("true")
        );
        let header = names(&t);
        assert_eq!(header.len(), 14 + 8 + 2 + 4 + 1);
        assert_eq!(header[12..14], ["purity", "explained_ion_current"]);
        assert_eq!(header[14], "itraq_114");
        assert_eq!(header[18], "raw_itraq_114");
        assert_eq!(
            header[22..24],
            ["reporter_intensity_sum", "reporter_sn_sum"]
        );
        assert_eq!(header[24], "sn_itraq_114");
        assert_eq!(header[28], "interference");
        let b = &t.batches[0];
        assert_eq!(b.num_rows(), 2);
        let pep = column::<StringArray>(b, "peptide", &p).unwrap();
        assert_eq!(pep.value(0), "PEPTIDEK");
        assert_eq!(f32_at(b, "purity", &p), [Some(0.9), None]);
        assert_eq!(f32_at(b, "explained_ion_current", &p), [Some(0.4), None]);
        assert_eq!(f32_at(b, "itraq_114", &p), [Some(1.1), Some(1.1)]);
        assert_eq!(f32_at(b, "raw_itraq_114", &p), [Some(1.0), Some(1.0)]);
        assert_eq!(f32_at(b, "reporter_intensity_sum", &p), [Some(10.0); 2]);
        assert_eq!(f32_at(b, "reporter_sn_sum", &p), [Some(104.0), None]);
        assert_eq!(f32_at(b, "sn_itraq_117", &p), [Some(41.0), None]);
        let q = column::<Float64Array>(b, "psm_q_value", &p).unwrap();
        assert_eq!((opt(q, 0), opt(q, 1)), (Some(0.001), None));
        let scan = column::<Int32Array>(b, "scannr", &p).unwrap();
        assert_eq!(scan.value(0), 5);
        write_tmt_parquet(&p, Plex::Itraq4, &[tmt_row()], false, None).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert_eq!(names(&t).len(), 14 + 4 + 2 + 4 + 1);
        assert_eq!(f32_at(&t.batches[0], "itraq_114", &p), [Some(1.0)]);
        let mut short = tmt_row();
        short.raw.pop();
        assert!(write_tmt_parquet(&p, Plex::Itraq4, &[short], false, None).is_err());
        assert!(!dir.path().join("x.tmt.parquet.partial").exists());
    }

    #[test]
    fn tmt_parquet_mbr_appends_evidence_columns_and_leaves_the_default_alone() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("m.tmt.parquet");
        let mut transferred = tmt_row();
        transferred.id.q_value = None;
        transferred.transfer = Some(TransferInfo {
            quant_q: 0.004,
            accepted: true,
            p_wrong: 0.03,
            noise_floor: 0.02,
            p_identity: 0.01,
            p_clean: 0.99,
            angle: 0.7,
            n_matched: 5,
            explained: 0.6,
            rt_z: 0.5,
            ppm: -1.5,
            donor_q: 1e-4,
            n_donors: 3,
            donor_run: "r1".into(),
            batch_cos: 0.99,
        });
        write_tmt_parquet_mbr(&p, Plex::Itraq4, &[tmt_row(), transferred], true, None).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert_eq!(t.meta.get(TMT_MBR_KEY).map(String::as_str), Some("true"));
        let header = names(&t);
        assert_eq!(header.len(), 14 + 8 + 2 + 4 + 1 + 16);
        assert_eq!(header[29], "evidence_type");
        let b = &t.batches[0];
        let et = column::<StringArray>(b, "evidence_type", &p).unwrap();
        assert_eq!((et.value(0), et.value(1)), ("identified", "transferred"));
        let q = column::<Float64Array>(b, "quant_q", &p).unwrap();
        assert_eq!((opt(q, 0), opt(q, 1)), (None, Some(0.004)));
        let accepted = column::<BooleanArray>(b, "accepted", &p).unwrap();
        assert!(accepted.is_null(0) && accepted.value(1));
        assert_eq!(f32_at(b, "donor_batch_cos", &p), [None, Some(0.99)]);
        write_tmt_parquet(&p, Plex::Itraq4, &[tmt_row()], true, None).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert!(!t.meta.contains_key(TMT_MBR_KEY));
        assert_eq!(names(&t).len(), 14 + 8 + 2 + 4 + 1);
    }

    #[test]
    fn tmt_parquet_appends_the_unmix_block_after_the_existing_columns() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("u.tmt.parquet");
        let mut modelled = tmt_row();
        modelled.interference = Some(0.25);
        modelled.unmixed = Some(vec![0.5, 1.5, 2.5, 3.5]);
        let meta = UnmixMeta {
            mode: "auto",
            strengths: vec![("a".into(), 0.4), ("b".into(), 1.0)],
        };
        write_tmt_parquet(&p, Plex::Itraq4, &[modelled, tmt_row()], true, Some(&meta)).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert_eq!(t.meta.get(TMT_UNMIX_KEY).map(String::as_str), Some("auto"));
        assert_eq!(
            t.meta.get(TMT_UNMIX_STRENGTH_KEY).map(String::as_str),
            Some("a=0.40,b=1.00")
        );
        let header = names(&t);
        assert_eq!(header.len(), 14 + 8 + 2 + 4 + 1 + 4);
        assert_eq!(header[24], "sn_itraq_114");
        assert_eq!(header[28], "interference");
        assert_eq!(header[29], "unmix_itraq_114");
        let b = &t.batches[0];
        assert_eq!(f32_at(b, "interference", &p), [Some(0.25), None]);
        assert_eq!(f32_at(b, "unmix_itraq_117", &p), [Some(3.5), None]);
        assert_eq!(f32_at(b, "itraq_117", &p), [Some(4.1), Some(4.1)]);
        let mut bad = tmt_row();
        bad.unmixed = Some(vec![1.0]);
        assert!(write_tmt_parquet(&p, Plex::Itraq4, &[bad], true, Some(&meta)).is_err());
        let mut measured = tmt_row();
        measured.interference = Some(0.125);
        write_tmt_parquet(&p, Plex::Itraq4, &[measured], true, None).unwrap();
        let t = read_tmt_parquet(&p).unwrap();
        assert_eq!(f32_at(&t.batches[0], "interference", &p), [Some(0.125)]);
        assert_eq!(t.meta.get(TMT_UNMIX_KEY).map(String::as_str), Some("off"));
        assert!(!t.meta.contains_key(TMT_UNMIX_STRENGTH_KEY));
        assert_eq!(names(&t).len(), 14 + 8 + 2 + 4 + 1);
    }

    fn lfq_rows() -> Vec<LfqRow> {
        vec![
            LfqRow {
                id: id("a", 0, "PEPTIDEK", 2),
                feature: feature(1e6),
                score: 0.9,
                feature_q_value: Some(0.001),
                decoy_score: None,
            },
            LfqRow {
                id: id("b", 1, "PEPTIDEK", 2),
                feature: feature(2e6),
                score: 0.8,
                feature_q_value: Some(0.002),
                decoy_score: Some(0.1),
            },
            LfqRow {
                id: id("b", 1, "OTHERK", 3),
                feature: feature(5e5),
                score: 0.5,
                feature_q_value: None,
                decoy_score: Some(0.6),
            },
        ]
    }

    #[test]
    fn lfq_parquet_is_long_with_the_accepted_flag_and_runs() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.lfq.parquet");
        let runs = ["a".to_string(), "b".to_string(), "empty".to_string()];
        let meta = LfqTableMeta {
            runs: &runs,
            feature_fdr: 0.01,
            min_cosine: 0.7,
        };
        let rows = lfq_rows();
        write_lfq_parquet(&p, &rows, &[true, true, false], &meta).unwrap();
        let t = read_lfq_parquet(&p).unwrap();
        assert_eq!(
            t.meta.get(LFQ_RUNS_KEY).map(String::as_str),
            Some("a\nb\nempty")
        );
        assert_eq!(
            t.meta.get(LFQ_FEATURE_FDR_KEY).map(String::as_str),
            Some("0.01")
        );
        assert_eq!(
            t.meta.get(LFQ_MIN_COSINE_KEY).map(String::as_str),
            Some("0.7")
        );
        assert_eq!(
            names(&t),
            [
                "filename",
                "peptide",
                "charge",
                "proteins",
                "scannr",
                "spec_id",
                "psm_q_value",
                "calc_mz",
                "rt_anchor",
                "rt_apex",
                "rt_start",
                "rt_stop",
                "n_scans",
                "area",
                "apex_intensity",
                "isotope_areas",
                "cosine",
                "n_isotopes",
                "score",
                "decoy_score",
                "feature_q_value",
                "accepted"
            ]
        );
        let b = &t.batches[0];
        assert_eq!(b.num_rows(), 3);
        let area = column::<Float64Array>(b, "area", &p).unwrap();
        assert_eq!(area.value(1), 2e6);
        let fq = column::<Float64Array>(b, "feature_q_value", &p).unwrap();
        assert_eq!((opt(fq, 0), opt(fq, 2)), (Some(0.001), None));
        assert_eq!(f32_at(b, "decoy_score", &p), [None, Some(0.1), Some(0.6)]);
        let iso = column::<ListArray>(b, "isotope_areas", &p).unwrap();
        let first = iso.value(0);
        let first = first.as_any().downcast_ref::<Float64Array>().unwrap();
        assert_eq!(first.values().to_vec(), rows[0].feature.isotope_areas);
        let acc = column::<BooleanArray>(b, "accepted", &p).unwrap();
        assert_eq!(
            (0..3).map(|i| acc.value(i)).collect::<Vec<_>>(),
            [true, true, false]
        );
        let n = column::<UInt32Array>(b, "n_scans", &p).unwrap();
        assert_eq!(n.value(0), 13);
        assert!(write_lfq_parquet(&p, &rows, &[true], &meta).is_err());
    }

    #[test]
    fn quant_readers_reject_other_majors_and_each_others_files() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.parquet");
        let schema = Arc::new(tmt_schema(Plex::Itraq4, false, false, false));
        let b = tmt_batch(&schema, 4, false, false, false, &[tmt_row()]);
        write_table(&p, &TMT_TABLE, "3.1", schema, [b], &[]).unwrap();
        let e = read_tmt_parquet(&p).err().unwrap();
        assert!(e.contains("x.parquet") && e.contains("schema 3.1"), "{e}");
        let e = read_lfq_parquet(&p).err().unwrap();
        assert!(e.contains(LFQ_TABLE.key), "{e}");
    }

    #[test]
    fn a_tmt_table_and_a_reader_of_the_layout_with_the_quality_gate_refuse_each_other() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.tmt.parquet");
        let schema = Arc::new(Schema::new(vec![
            Field::new("quant_gate_passed", DataType::Boolean, false),
            Field::new("quant_weight", DataType::Float32, false),
        ]));
        let gated = RecordBatch::try_new(
            schema.clone(),
            vec![
                Arc::new(BooleanArray::from(vec![true])),
                Arc::new(Float32Array::from(vec![0.81])),
            ],
        )
        .map_err(|e| e.to_string());
        write_table(&p, &TMT_TABLE, "1.3", schema, [gated], &[]).unwrap();
        let e = read_tmt_parquet(&p).err().unwrap();
        assert!(
            e.contains("x.tmt.parquet") && e.contains("schema 1.3"),
            "{e}"
        );

        let gated_reader = TableVersion {
            major: 1,
            ..TMT_TABLE
        };
        write_tmt_parquet(&p, Plex::Itraq4, &[tmt_row()], false, None).unwrap();
        assert!(read_tmt_parquet(&p).is_ok());
        let e = read_table(&p, &gated_reader).err().unwrap();
        assert!(e.contains("schema 2."), "{e}");
        write_tmt_parquet_mbr(&p, Plex::Itraq4, &[tmt_row()], false, None).unwrap();
        assert!(read_tmt_parquet(&p).is_ok());
        let e = read_table(&p, &gated_reader).err().unwrap();
        assert!(e.contains("schema 2."), "{e}");
    }
}
