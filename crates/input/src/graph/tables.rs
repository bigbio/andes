//! Arrow/Parquet table readers for the pgatk protein variation graph schema v1.

use std::collections::HashMap;
use std::fs::File;
use std::path::Path;

use arrow::array::{Array, ArrayRef, AsArray, StringArray};
use arrow::compute::cast;
use arrow::datatypes::DataType;
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::arrow::ProjectionMask;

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
    pub sequence_md5: String,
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

pub(super) fn origins_by_alteration(origins: &[GraphOrigin]) -> HashMap<&str, Vec<&GraphOrigin>> {
    let mut out: HashMap<&str, Vec<&GraphOrigin>> = HashMap::new();
    for origin in origins {
        out.entry(origin.alteration_id.as_str())
            .or_default()
            .push(origin);
    }
    out
}

pub(super) fn carriers_by_alteration(
    carriers: &[GraphCarrier],
) -> HashMap<&str, Vec<&GraphCarrier>> {
    let mut out: HashMap<&str, Vec<&GraphCarrier>> = HashMap::new();
    for carrier in carriers {
        out.entry(carrier.alteration_id.as_str())
            .or_default()
            .push(carrier);
    }
    out
}

/// Whether a `carriers.parquet` row denotes an alternate carrier. Explicit non-carrier
/// genotypes are filtered out; a present row with a missing (nullable) genotype has no
/// contradictory call and is treated as a carrier with unknown genotype (`PriorTier::Sample`).
pub(super) fn is_carrier(genotype: Option<&str>) -> bool {
    match genotype.map(str::trim) {
        None => true,
        Some("") => false,
        Some(g) => !matches!(g, "0/0" | "0|0" | "./." | ".|." | "."),
    }
}

fn read_proteins(path: &Path) -> Result<Vec<GraphProtein>, GraphError> {
    let mut out = Vec::new();
    for batch in batches_projected(
        path,
        &[
            "protein_id",
            "accession",
            "gene",
            "transcript",
            "sequence",
            "sequence_md5",
        ],
    )? {
        let id = utf8_array(&batch, "protein_id", path)?;
        let accession = utf8_array(&batch, "accession", path)?;
        let gene = optional_utf8_array(&batch, "gene", path)?;
        let transcript = optional_utf8_array(&batch, "transcript", path)?;
        let sequence = utf8_array(&batch, "sequence", path)?;
        let md5 = optional_utf8_array(&batch, "sequence_md5", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphProtein {
                protein_id: required_str(id, i, "protein_id", path)?.to_string(),
                accession: required_str(accession, i, "accession", path)?.to_string(),
                gene: optional_str(gene, i).map(str::to_string),
                transcript: optional_str(transcript, i).map(str::to_string),
                sequence: required_str(sequence, i, "sequence", path)?.to_string(),
                sequence_md5: optional_str(md5, i).unwrap_or_default().to_string(),
            });
        }
    }
    Ok(out)
}

fn read_alterations(path: &Path) -> Result<Vec<GraphAlteration>, GraphError> {
    let mut out = Vec::new();
    for batch in batches_projected(
        path,
        &[
            "alteration_id",
            "protein_id",
            "start",
            "end",
            "ref_aa",
            "alt_aa",
            "kind",
            "consequence",
        ],
    )? {
        let id = utf8_array(&batch, "alteration_id", path)?;
        let protein = utf8_array(&batch, "protein_id", path)?;
        let start = required_u32s(&batch, "start", path)?;
        let end = required_u32s(&batch, "end", path)?;
        let reference = utf8_array(&batch, "ref_aa", path)?;
        let alternate = utf8_array(&batch, "alt_aa", path)?;
        let kind = utf8_array(&batch, "kind", path)?;
        let consequence = optional_utf8_array(&batch, "consequence", path)?;
        for i in 0..batch.num_rows() {
            out.push(GraphAlteration {
                alteration_id: required_str(id, i, "alteration_id", path)?.to_string(),
                protein_id: required_str(protein, i, "protein_id", path)?.to_string(),
                start: start[i],
                end: end[i],
                ref_aa: required_str(reference, i, "ref_aa", path)?.to_string(),
                alt_aa: required_str(alternate, i, "alt_aa", path)?.to_string(),
                kind: required_str(kind, i, "kind", path)?.to_string(),
                consequence: optional_str(consequence, i).map(str::to_string),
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
    for batch in batches_projected(
        path,
        &[
            "alteration_id",
            "source_database",
            "population_af",
            "evidence",
            "clinical_significance",
        ],
    )? {
        let id = utf8_array(&batch, "alteration_id", path)?;
        let source = optional_utf8_array(&batch, "source_database", path)?;
        let population_af = optional_f64s(&batch, "population_af", path)?;
        let evidence = optional_utf8_array(&batch, "evidence", path)?;
        let clinical = optional_utf8_array(&batch, "clinical_significance", path)?;
        for (i, &af) in population_af.iter().enumerate() {
            out.push(GraphOrigin {
                alteration_id: required_str(id, i, "alteration_id", path)?.to_string(),
                source_database: optional_str(source, i).map(str::to_string),
                population_af: af,
                evidence: optional_str(evidence, i).map(str::to_string),
                clinical_significance: optional_str(clinical, i).map(str::to_string),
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
    for batch in batches_projected(
        path,
        &[
            "alteration_id",
            "sample_id",
            "genotype",
            "phase_set",
            "haplotype",
        ],
    )? {
        let id = utf8_array(&batch, "alteration_id", path)?;
        let sample = utf8_array(&batch, "sample_id", path)?;
        let genotype = optional_utf8_array(&batch, "genotype", path)?;
        let phase_set = optional_utf8_array(&batch, "phase_set", path)?;
        let haplotype = optional_u8s(&batch, "haplotype", path)?;
        for (i, &hap) in haplotype.iter().enumerate() {
            out.push(GraphCarrier {
                alteration_id: required_str(id, i, "alteration_id", path)?.to_string(),
                sample_id: required_str(sample, i, "sample_id", path)?.to_string(),
                genotype: optional_str(genotype, i).map(str::to_string),
                phase_set: optional_str(phase_set, i).map(str::to_string),
                haplotype: hap,
            });
        }
    }
    Ok(out)
}

/// Count the rows from the Parquet footer without decoding any page.
fn row_count(path: &Path) -> Result<usize, GraphError> {
    if !path.is_file() {
        return Ok(0);
    }
    let file = File::open(path).map_err(|source| GraphError::Io {
        path: path.display().to_string(),
        source,
    })?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|source| GraphError::Parquet {
            path: path.display().to_string(),
            source,
        })?;
    Ok(builder.metadata().file_metadata().num_rows() as usize)
}

fn batches_projected(path: &Path, columns: &[&str]) -> Result<Vec<RecordBatch>, GraphError> {
    let file = File::open(path).map_err(|source| GraphError::Io {
        path: path.display().to_string(),
        source,
    })?;
    let builder =
        ParquetRecordBatchReaderBuilder::try_new(file).map_err(|source| GraphError::Parquet {
            path: path.display().to_string(),
            source,
        })?;
    let schema = builder.schema();
    let mut roots = Vec::with_capacity(columns.len());
    for name in columns {
        let index = schema
            .fields()
            .iter()
            .position(|field| field.name() == name)
            .ok_or_else(|| GraphError::schema(path, format!("missing column {name}")))?;
        roots.push(index);
    }
    let mask = ProjectionMask::roots(builder.parquet_schema(), roots);
    builder
        .with_projection(mask)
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

fn column<'a>(batch: &'a RecordBatch, name: &str, path: &Path) -> Result<&'a ArrayRef, GraphError> {
    batch
        .column_by_name(name)
        .ok_or_else(|| GraphError::schema(path, format!("missing column {name}")))
}

fn utf8_array<'a>(
    batch: &'a RecordBatch,
    name: &str,
    path: &Path,
) -> Result<&'a StringArray, GraphError> {
    let c = column(batch, name, path)?;
    if c.data_type() != &DataType::Utf8 {
        return Err(GraphError::schema(
            path,
            format!("column {name} is {}, expected Utf8", c.data_type()),
        ));
    }
    Ok(c.as_string::<i32>())
}

fn optional_utf8_array<'a>(
    batch: &'a RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Option<&'a StringArray>, GraphError> {
    match batch.column_by_name(name) {
        None => Ok(None),
        Some(c) => {
            if c.data_type() != &DataType::Utf8 {
                return Err(GraphError::schema(
                    path,
                    format!("column {name} is {}, expected Utf8", c.data_type()),
                ));
            }
            Ok(Some(c.as_string::<i32>()))
        }
    }
}

fn required_str<'a>(
    array: &'a StringArray,
    i: usize,
    name: &str,
    path: &Path,
) -> Result<&'a str, GraphError> {
    if array.is_null(i) {
        Err(GraphError::schema(path, format!("{name}[{i}] is null")))
    } else {
        Ok(array.value(i))
    }
}

fn optional_str(array: Option<&StringArray>, i: usize) -> Option<&str> {
    array.and_then(|a| (!a.is_null(i)).then(|| a.value(i)))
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
