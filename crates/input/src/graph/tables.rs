//! Arrow/Parquet table readers for the pgatk protein variation graph schema v1.

use std::collections::HashMap;
use std::fs::File;
use std::path::Path;

use arrow::array::Array;
use arrow::array::AsArray;
use arrow::compute::cast;
use arrow::datatypes::DataType;
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

use super::GraphError;

#[derive(Debug, Clone, serde::Deserialize)]
pub(super) struct GraphMetadata {
    pub schema_version: u32,
}

#[derive(Debug, Clone)]
pub(super) struct GraphProtein {
    pub protein_id: String,
    pub accession: String,
    pub gene: Option<String>,
    pub transcript: Option<String>,
    pub sequence: String,
}

#[derive(Debug, Clone)]
pub(super) struct GraphAlteration {
    pub alteration_id: String,
    pub protein_id: String,
    pub start: u32,
    pub end: u32,
    pub ref_aa: String,
    pub alt_aa: String,
    pub kind: String,
    pub consequence: Option<String>,
}

#[derive(Debug, Clone)]
pub(crate) struct GraphOrigin {
    pub alteration_id: String,
    pub source_database: Option<String>,
    pub population_af: Option<f64>,
    pub evidence: Option<String>,
    pub clinical_significance: Option<String>,
}

#[derive(Debug, Clone)]
pub(crate) struct GraphCarrier {
    pub alteration_id: String,
    pub sample_id: String,
    pub genotype: Option<String>,
    pub phase_set: Option<String>,
    pub haplotype: Option<u8>,
}

#[derive(Debug, Clone)]
pub(super) struct GraphTables {
    pub metadata: GraphMetadata,
    pub proteins: Vec<GraphProtein>,
    pub alterations: Vec<GraphAlteration>,
    pub origins: Vec<GraphOrigin>,
    pub carriers: Vec<GraphCarrier>,
    pub samples: usize,
    pub sites: usize,
}

pub(super) fn read_graph(dir: &Path) -> Result<GraphTables, GraphError> {
    let metadata: GraphMetadata = {
        let path = dir.join("metadata.json");
        let text = std::fs::read_to_string(&path).map_err(|source| GraphError::Io {
            path: path.display().to_string(),
            source,
        })?;
        serde_json::from_str(&text).map_err(|source| GraphError::Metadata {
            path: path.display().to_string(),
            source,
        })?
    };
    let proteins = read_proteins(&dir.join("proteins.parquet"))?;
    let alterations = read_alterations(&dir.join("alterations.parquet"))?;
    let origins = read_origins(&dir.join("origins.parquet"))?;
    let carriers = read_carriers(&dir.join("carriers.parquet"))?;
    let samples = row_count(&dir.join("samples.parquet"))?;
    let sites = row_count(&dir.join("sites.parquet"))?;
    Ok(GraphTables {
        metadata,
        proteins,
        alterations,
        origins,
        carriers,
        samples,
        sites,
    })
}

pub(super) fn origins_by_alteration(origins: &[GraphOrigin]) -> HashMap<String, Vec<GraphOrigin>> {
    let mut out: HashMap<String, Vec<GraphOrigin>> = HashMap::new();
    for origin in origins {
        out.entry(origin.alteration_id.clone())
            .or_default()
            .push(origin.clone());
    }
    out
}

pub(super) fn carriers_by_alteration(
    carriers: &[GraphCarrier],
) -> HashMap<String, Vec<GraphCarrier>> {
    let mut out: HashMap<String, Vec<GraphCarrier>> = HashMap::new();
    for carrier in carriers {
        out.entry(carrier.alteration_id.clone())
            .or_default()
            .push(carrier.clone());
    }
    out
}

fn read_proteins(path: &Path) -> Result<Vec<GraphProtein>, GraphError> {
    let mut out = Vec::new();
    for batch in batches(path)? {
        let id = required_strings(&batch, "protein_id", path)?;
        let accession = required_strings(&batch, "accession", path)?;
        let sequence = required_strings(&batch, "sequence", path)?;
        let gene = optional_strings(&batch, "gene", path)?;
        let transcript = optional_strings(&batch, "transcript", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphProtein {
                protein_id: id[i].clone(),
                accession: accession[i].clone(),
                gene: gene[i].clone(),
                transcript: transcript[i].clone(),
                sequence: sequence[i].clone(),
            });
        }
    }
    Ok(out)
}

fn read_alterations(path: &Path) -> Result<Vec<GraphAlteration>, GraphError> {
    let mut out = Vec::new();
    for batch in batches(path)? {
        let id = required_strings(&batch, "alteration_id", path)?;
        let protein = required_strings(&batch, "protein_id", path)?;
        let start = required_u32s(&batch, "start", path)?;
        let end = required_u32s(&batch, "end", path)?;
        let reference = required_strings(&batch, "ref_aa", path)?;
        let alternate = required_strings(&batch, "alt_aa", path)?;
        let kind = required_strings(&batch, "kind", path)?;
        let consequence = optional_strings(&batch, "consequence", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphAlteration {
                alteration_id: id[i].clone(),
                protein_id: protein[i].clone(),
                start: start[i],
                end: end[i],
                ref_aa: reference[i].clone(),
                alt_aa: alternate[i].clone(),
                kind: kind[i].clone(),
                consequence: consequence[i].clone(),
            });
        }
    }
    Ok(out)
}

fn read_origins(path: &Path) -> Result<Vec<GraphOrigin>, GraphError> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for batch in batches(path)? {
        let id = required_strings(&batch, "alteration_id", path)?;
        let source = optional_strings(&batch, "source_database", path)?;
        let population_af = optional_f64s(&batch, "population_af", path)?;
        let evidence = optional_strings(&batch, "evidence", path)?;
        let clinical = optional_strings(&batch, "clinical_significance", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphOrigin {
                alteration_id: id[i].clone(),
                source_database: source[i].clone(),
                population_af: population_af[i],
                evidence: evidence[i].clone(),
                clinical_significance: clinical[i].clone(),
            });
        }
    }
    Ok(out)
}

fn read_carriers(path: &Path) -> Result<Vec<GraphCarrier>, GraphError> {
    if !path.is_file() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for batch in batches(path)? {
        let id = required_strings(&batch, "alteration_id", path)?;
        let sample = required_strings(&batch, "sample_id", path)?;
        let genotype = optional_strings(&batch, "genotype", path)?;
        let phase_set = optional_strings(&batch, "phase_set", path)?;
        let haplotype = optional_u8s(&batch, "haplotype", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphCarrier {
                alteration_id: id[i].clone(),
                sample_id: sample[i].clone(),
                genotype: genotype[i].clone(),
                phase_set: phase_set[i].clone(),
                haplotype: haplotype[i],
            });
        }
    }
    Ok(out)
}

fn row_count(path: &Path) -> Result<usize, GraphError> {
    if !path.is_file() {
        return Ok(0);
    }
    Ok(batches(path)?
        .iter()
        .map(RecordBatch::num_rows)
        .sum::<usize>())
}

fn batches(path: &Path) -> Result<Vec<RecordBatch>, GraphError> {
    let file = File::open(path).map_err(|source| GraphError::Io {
        path: path.display().to_string(),
        source,
    })?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|source| GraphError::Parquet {
            path: path.display().to_string(),
            source,
        })?;
    builder
        .build()
        .map_err(|source| GraphError::Parquet {
            path: path.display().to_string(),
            source,
        })?
        .collect::<Result<Vec<_>, _>>()
        .map_err(|source| GraphError::Arrow {
            path: path.display().to_string(),
            source,
        })
}

fn column<'a>(
    batch: &'a RecordBatch,
    name: &str,
    path: &Path,
) -> Result<&'a arrow::array::ArrayRef, GraphError> {
    batch
        .column_by_name(name)
        .ok_or_else(|| GraphError::schema(path, format!("missing column {name}")))
}

fn required_strings(
    batch: &RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Vec<String>, GraphError> {
    let values = optional_strings(batch, name, path)?;
    if let Some(i) = values.iter().position(Option::is_none) {
        return Err(GraphError::schema(path, format!("{name}[{i}] is null")));
    }
    Ok(values.into_iter().map(|v| v.unwrap_or_default()).collect())
}

fn optional_strings(
    batch: &RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Vec<Option<String>>, GraphError> {
    let c =
        cast(column(batch, name, path)?, &DataType::Utf8).map_err(|source| GraphError::Arrow {
            path: path.display().to_string(),
            source,
        })?;
    let a = c.as_string::<i32>();
    Ok((0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i).to_string()))
        .collect())
}

fn required_u32s(batch: &RecordBatch, name: &str, path: &Path) -> Result<Vec<u32>, GraphError> {
    let values = optional_u32s(batch, name, path)?;
    if let Some(i) = values.iter().position(Option::is_none) {
        return Err(GraphError::schema(path, format!("{name}[{i}] is null")));
    }
    Ok(values.into_iter().map(|v| v.unwrap_or_default()).collect())
}

fn optional_u32s(
    batch: &RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Vec<Option<u32>>, GraphError> {
    let c = cast(column(batch, name, path)?, &DataType::UInt32).map_err(|source| {
        GraphError::Arrow {
            path: path.display().to_string(),
            source,
        }
    })?;
    let a = c.as_primitive::<arrow::datatypes::UInt32Type>();
    Ok((0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i)))
        .collect())
}

fn optional_u8s(
    batch: &RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Vec<Option<u8>>, GraphError> {
    let c =
        cast(column(batch, name, path)?, &DataType::UInt8).map_err(|source| GraphError::Arrow {
            path: path.display().to_string(),
            source,
        })?;
    let a = c.as_primitive::<arrow::datatypes::UInt8Type>();
    Ok((0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i)))
        .collect())
}

fn optional_f64s(
    batch: &RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Vec<Option<f64>>, GraphError> {
    let c = cast(column(batch, name, path)?, &DataType::Float64).map_err(|source| {
        GraphError::Arrow {
            path: path.display().to_string(),
            source,
        }
    })?;
    let a = c.as_primitive::<arrow::datatypes::Float64Type>();
    Ok((0..a.len())
        .map(|i| (!a.is_null(i)).then(|| a.value(i)))
        .collect())
}
