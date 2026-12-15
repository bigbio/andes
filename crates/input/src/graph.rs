//! Reader for pgatk protein variation graph directories.
//!
//! The graph is a directory of Arrow/Parquet tables written by `pgatk --graph-out`.
//! Andes materialises the graph into its existing flat `ProteinDb` representation:
//! one canonical entry per `protein_id` and one `EntryKind::Variant` entry per
//! alteration (and optionally per phased haplotype combination). This reuses the
//! existing candidate index, peptide enumeration, decoys and protein inference.

mod combinations;
mod tables;

use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use model::{PriorTier, Protein, ProteinDb};

use crate::annotations::entries::KnockoffOptions;
use crate::annotations::{add_claims, sequence_md5, tier_of, AnnotationLoadStats, Row};
use crate::database::{DatabaseError, DatabaseFormat, LoadedDatabase};
use crate::uniprot::UniProtOptions;

pub(crate) use tables::{GraphCarrier, GraphOrigin};

/// Options used when materialising a pgatk graph into an andes database.
#[derive(Debug, Clone, Copy)]
pub struct GraphLoadOptions {
    /// Number of cis alterations combined per sample haplotype; 1 disables combinations.
    pub max_alterations: usize,
    /// Optional knockoff generation for single-residue variants.
    pub knockoffs: Option<KnockoffOptions>,
}

impl Default for GraphLoadOptions {
    fn default() -> Self {
        Self {
            max_alterations: 1,
            knockoffs: None,
        }
    }
}

/// Counts and skipped-row diagnostics from one graph load.
#[derive(Debug, Clone, Default)]
pub struct GraphLoadStats {
    pub schema_version: u32,
    pub proteins: usize,
    pub alterations: usize,
    pub origins: usize,
    pub samples: usize,
    pub carriers: usize,
    pub combinations: usize,
    pub identity_alterations: usize,
    pub sites: usize,
    pub annotations: AnnotationLoadStats,
}

#[derive(thiserror::Error, Debug)]
pub enum GraphError {
    #[error("reading {path}: {source}")]
    Io {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("reading graph metadata {path}: {source}")]
    Metadata {
        path: String,
        #[source]
        source: serde_json::Error,
    },
    #[error("reading graph table {path}: {source}")]
    Parquet {
        path: String,
        #[source]
        source: parquet::errors::ParquetError,
    },
    #[error("reading graph table {path}: {source}")]
    Arrow {
        path: String,
        #[source]
        source: arrow::error::ArrowError,
    },
    #[error("graph table {path}: {message}")]
    Schema { path: String, message: String },
    #[error("graph schema {found} is not supported (expected 1)")]
    UnsupportedSchema { found: u32 },
    #[error("duplicate graph protein_id {0}")]
    DuplicateProtein(String),
    #[error(transparent)]
    Annotations(#[from] crate::annotations::AnnotationsError),
}

impl GraphError {
    fn schema(path: &Path, message: impl Into<String>) -> Self {
        Self::Schema {
            path: path.display().to_string(),
            message: message.into(),
        }
    }
}

/// Whether `path` looks like a pgatk schema-v1 graph directory.
pub fn is_graph_dir(path: &Path) -> bool {
    path.is_dir()
        && path.join("metadata.json").is_file()
        && path.join("proteins.parquet").is_file()
        && path.join("alterations.parquet").is_file()
}

/// Load a graph directory into an andes database.
pub fn load_graph_database(
    path: &Path,
    uniprot: &UniProtOptions,
    max_alterations: usize,
) -> Result<LoadedDatabase, DatabaseError> {
    let (db, graph) = load_graph(
        path,
        GraphLoadOptions {
            max_alterations,
            knockoffs: uniprot.knockoffs,
        },
    )?;
    Ok(LoadedDatabase {
        db,
        format: DatabaseFormat::ProteinGraph,
        uniprot: None,
        peff: None,
        graph: Some(graph),
    })
}

/// Read a graph directory and return the flat protein database plus load statistics.
pub fn load_graph(
    path: &Path,
    options: GraphLoadOptions,
) -> Result<(ProteinDb, GraphLoadStats), GraphError> {
    let tables = tables::read_graph(path)?;
    if tables.metadata.schema_version != 1 {
        return Err(GraphError::UnsupportedSchema {
            found: tables.metadata.schema_version,
        });
    }

    let mut db = ProteinDb::new();
    let mut md5s: HashMap<String, String> = HashMap::new();
    let mut by_id: HashMap<String, usize> = HashMap::new();
    for protein in &tables.proteins {
        if by_id.contains_key(&protein.protein_id) {
            return Err(GraphError::DuplicateProtein(protein.protein_id.clone()));
        }
        let sequence = protein.sequence.as_bytes().to_vec();
        let md5 = sequence_md5(&sequence);
        md5s.insert(protein.protein_id.clone(), md5);
        by_id.insert(protein.protein_id.clone(), db.proteins.len());
        db.proteins.push(Protein {
            accession: protein.protein_id.clone(),
            description: protein_description(protein),
            sequence,
            annotation: None,
        });
    }

    let origins = tables::origins_by_alteration(&tables.origins);
    let carriers = tables::carriers_by_alteration(&tables.carriers);
    let mut rows = Vec::new();
    for alteration in &tables.alterations {
        if alteration.kind == "identity" {
            continue;
        }
        let Some(md5) = md5s.get(&alteration.protein_id) else {
            continue;
        };
        let (source, tier) = provenance(
            origins.get(&alteration.alteration_id),
            carriers.get(&alteration.alteration_id),
        );
        rows.push(Row {
            id: alteration.alteration_id.clone(),
            reference: alteration.protein_id.clone(),
            md5: md5.clone(),
            edits: vec![(
                alteration.start,
                alteration.end,
                alteration.ref_aa.clone(),
                alteration.alt_aa.clone(),
            )],
            mods: Vec::new(),
            processing: None,
            source,
            tier,
        });
    }

    let combinations = if options.max_alterations >= 2 {
        combinations::phased_rows(&tables, &md5s, options.max_alterations)?
    } else {
        Vec::new()
    };
    let combination_count = combinations.len();
    rows.extend(combinations);

    let mut annotations = AnnotationLoadStats::default();
    let identity_alterations = tables
        .alterations
        .iter()
        .filter(|alteration| alteration.kind == "identity")
        .count();
    let mutations = rows.len();
    add_claims(rows, &mut db, options.knockoffs, &mut annotations)?;

    let graph = GraphLoadStats {
        schema_version: tables.metadata.schema_version,
        proteins: tables.proteins.len(),
        alterations: tables.alterations.len(),
        origins: tables.origins.len(),
        samples: tables.samples,
        carriers: tables.carriers.len(),
        combinations: combination_count,
        identity_alterations,
        sites: tables.sites,
        annotations,
    };
    log::info!(
        target: "database",
        "Loaded protein graph: {} proteins, {} alterations, {} origins, {} carriers, \
         {} phased combinations ({} single claims, {} dropped); {} sites not mapped",
        graph.proteins,
        graph.alterations,
        graph.origins,
        graph.carriers,
        graph.combinations,
        mutations,
        graph.identity_alterations,
        graph.sites
    );
    Ok((db, graph))
}

fn protein_description(protein: &tables::GraphProtein) -> String {
    let mut parts = Vec::new();
    if !protein.accession.is_empty() && protein.accession != protein.protein_id {
        parts.push(format!("accession={}", protein.accession));
    }
    if let Some(gene) = protein.gene.as_deref().filter(|g| !g.is_empty()) {
        parts.push(format!("gene={gene}"));
    }
    if let Some(transcript) = protein.transcript.as_deref().filter(|t| !t.is_empty()) {
        parts.push(format!("transcript={transcript}"));
    }
    if parts.is_empty() {
        "pgatk protein variation graph".to_string()
    } else {
        format!("pgatk graph {}", parts.join(" "))
    }
}

fn provenance(
    origins: Option<&Vec<GraphOrigin>>,
    carriers: Option<&Vec<GraphCarrier>>,
) -> (String, PriorTier) {
    let mut sources = BTreeSet::new();
    let mut samples = BTreeSet::new();
    let mut tier = PriorTier::Catalogue;
    if let Some(origins) = origins {
        for origin in origins {
            if let Some(source) = origin.source_database.as_deref().filter(|s| !s.is_empty()) {
                sources.insert(source.to_string());
            }
            tier = tier.min(tier_of(
                "",
                origin.population_af,
                origin.evidence.as_deref().unwrap_or_default(),
                origin.clinical_significance.as_deref().unwrap_or_default(),
            ));
        }
    }
    if let Some(carriers) = carriers {
        for carrier in carriers {
            samples.insert(carrier.sample_id.clone());
            tier = tier.min(tier_of(
                carrier.genotype.as_deref().unwrap_or_default(),
                None,
                "",
                "",
            ));
        }
    }
    let mut source = if sources.is_empty() {
        "pgatk-graph".to_string()
    } else {
        format!(
            "pgatk-graph:{}",
            sources.into_iter().collect::<Vec<_>>().join(",")
        )
    };
    if !samples.is_empty() {
        source.push_str(":samples=");
        source.push_str(&samples.into_iter().collect::<Vec<_>>().join(","));
    }
    (source, tier)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn graph_directory_needs_metadata_and_proteins() {
        let dir = tempfile::tempdir().expect("tempdir");
        assert!(!is_graph_dir(dir.path()));
        std::fs::write(dir.path().join("metadata.json"), "{}").expect("metadata");
        assert!(!is_graph_dir(dir.path()));
        std::fs::write(dir.path().join("proteins.parquet"), "").expect("proteins");
        assert!(!is_graph_dir(dir.path()));
        std::fs::write(dir.path().join("alterations.parquet"), "").expect("alterations");
        assert!(is_graph_dir(dir.path()));
    }

    #[test]
    fn provenance_keeps_sources_and_samples() {
        let origins = vec![GraphOrigin {
            alteration_id: "a".into(),
            source_database: Some("VCF".into()),
            population_af: Some(0.02),
            evidence: None,
            clinical_significance: None,
        }];
        let carriers = vec![GraphCarrier {
            alteration_id: "a".into(),
            sample_id: "S1".into(),
            genotype: Some("0/1".into()),
            phase_set: None,
            haplotype: None,
        }];
        let (source, tier) = provenance(Some(&origins), Some(&carriers));
        assert!(source.contains("VCF"));
        assert!(source.contains("S1"));
        assert_eq!(tier, PriorTier::Sample);
    }
}
