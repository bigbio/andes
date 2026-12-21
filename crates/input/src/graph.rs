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

use tables::is_carrier;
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
    pub missing_protein_skips: usize,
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
    #[error(
        "graph protein {protein_id}: sequence_md5 {recorded} does not match the sequence ({computed})"
    )]
    SequenceMd5 {
        protein_id: String,
        recorded: String,
        computed: String,
    },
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
        if !protein.sequence_md5.trim().is_empty() {
            let computed = sequence_md5(protein.sequence.as_bytes());
            if !protein.sequence_md5.trim().eq_ignore_ascii_case(&computed) {
                return Err(GraphError::SequenceMd5 {
                    protein_id: protein.protein_id.clone(),
                    recorded: protein.sequence_md5.clone(),
                    computed,
                });
            }
        }
        let mut sequence: Vec<u8> = protein
            .sequence
            .bytes()
            .map(|b| b.to_ascii_uppercase())
            .collect();
        while sequence.last() == Some(&b'*') {
            sequence.pop();
        }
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
    let mut missing_protein_skips = 0usize;
    for alteration in &tables.alterations {
        let Some(&protein_idx) = by_id.get(&alteration.protein_id) else {
            if alteration.kind != "identity" {
                missing_protein_skips += 1;
            }
            continue;
        };
        if alteration.kind == "identity" {
            continue;
        }
        let Some(md5) = md5s.get(&alteration.protein_id) else {
            continue;
        };
        let raw = tables.proteins[protein_idx].sequence.as_str();
        let canonical = &db.proteins[protein_idx].sequence;
        let (start, end, ref_aa, alt_aa) = normalize_graph_edit(
            raw,
            canonical,
            alteration.start,
            alteration.end,
            &alteration.ref_aa,
            &alteration.alt_aa,
        );
        let (source, tier) = provenance(
            origins.get(alteration.alteration_id.as_str()),
            carriers.get(alteration.alteration_id.as_str()),
        );
        rows.push(Row {
            id: alteration.alteration_id.clone(),
            reference: alteration.protein_id.clone(),
            md5: md5.clone(),
            edits: vec![(start, end, ref_aa, alt_aa)],
            mods: Vec::new(),
            processing: None,
            source,
            tier,
        });
    }

    let combinations = if options.max_alterations >= 2 {
        let canonical: HashMap<&str, &[u8]> = tables
            .proteins
            .iter()
            .zip(&db.proteins)
            .map(|(protein, entry)| (protein.protein_id.as_str(), entry.sequence.as_slice()))
            .collect();
        combinations::phased_rows(&tables, &md5s, &canonical, options.max_alterations)?
    } else {
        Vec::new()
    };
    let combination_count = combinations.len();
    let single_claims = rows.len();
    rows.extend(combinations);

    let mut annotations = AnnotationLoadStats::default();
    let identity_alterations = tables
        .alterations
        .iter()
        .filter(|alteration| alteration.kind == "identity")
        .count();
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
        missing_protein_skips,
        sites: tables.sites,
        annotations,
    };
    log::info!(
        target: "database",
        "Loaded protein graph: {} proteins, {} alterations, {} origins, {} carriers, \
         {} phased combinations ({} single claims, {} alterations skipped for missing protein); \
         {} sites not mapped",
        graph.proteins,
        graph.alterations,
        graph.origins,
        graph.carriers,
        graph.combinations,
        single_claims,
        graph.missing_protein_skips,
        graph.sites
    );
    Ok((db, graph))
}

/// Map a pgatk graph edit (coordinates on the raw `proteins.parquet` sequence, which can carry
/// trailing `*` stop markers) onto the normalized andes reference sequence (uppercase, trailing
/// `*` removed, as `FastaReader` loads a FASTA protein).
pub(super) fn normalize_graph_edit(
    raw_sequence: &str,
    canonical: &[u8],
    start: u32,
    end: u32,
    ref_aa: &str,
    alt_aa: &str,
) -> (u32, u32, String, String) {
    let raw_len = raw_sequence.len();
    let canonical_len = canonical.len();
    let s = start as usize;
    let e = end as usize;
    let ref_upper = ref_aa.to_ascii_uppercase();
    let mut alt_upper = alt_aa.to_ascii_uppercase();
    let raw = raw_sequence.as_bytes();
    let ref_matches = s <= e
        && e <= raw_len
        && raw[s..e].len() == ref_upper.len()
        && raw[s..e]
            .iter()
            .zip(ref_upper.as_bytes())
            .all(|(a, b)| a.to_ascii_uppercase() == *b);
    if !ref_matches {
        // Leave the edit for claim_of to reject with its standard diagnostic.
        return (start, end, ref_upper, alt_upper);
    }
    if let Some(star) = alt_upper.find('*') {
        // A stop codon truncates the variant protein at its first `*`.
        alt_upper.truncate(star);
        let s = s.min(canonical_len);
        let new_ref = String::from_utf8_lossy(&canonical[s..]).into_owned();
        return (s as u32, canonical_len as u32, new_ref, alt_upper);
    }
    let s = s.min(canonical_len);
    let e = e.min(canonical_len);
    let new_ref = String::from_utf8_lossy(&canonical[s..e]).into_owned();
    (s as u32, e as u32, new_ref, alt_upper)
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
    origins: Option<&Vec<&GraphOrigin>>,
    carriers: Option<&Vec<&GraphCarrier>>,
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
            if !is_carrier(carrier.genotype.as_deref()) {
                continue;
            }
            samples.insert(carrier.sample_id.clone());
            tier = tier.min(match carrier.genotype.as_deref().map(str::trim) {
                Some(g) if !g.is_empty() => tier_of(g, None, "", ""),
                _ => PriorTier::Sample,
            });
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
    fn normalize_handles_terminal_stop_loss_with_and_without_a_stop() {
        let raw = b"MPEPTIDEA";
        for alt in ["Q", "Q*"] {
            let (start, end, ref_aa, alt_aa) =
                normalize_graph_edit("MPEPTIDEA*", raw, 9, 10, "*", alt);
            assert_eq!(
                (start, end, ref_aa.as_str(), alt_aa.as_str()),
                (9, 9, "", "Q")
            );
        }
    }

    #[test]
    fn normalize_truncates_at_the_first_stop_codon() {
        let raw = b"MPEPTIDEA";
        let (start, end, ref_aa, alt_aa) = normalize_graph_edit("MPEPTIDEA*", raw, 8, 9, "A", "*");
        assert_eq!(
            (start, end, ref_aa.as_str(), alt_aa.as_str()),
            (8, 9, "A", "")
        );
        let (start, end, ref_aa, alt_aa) = normalize_graph_edit("MPEPTIDEA*", raw, 4, 5, "T", "Q*");
        assert_eq!(
            (start, end, ref_aa.as_str(), alt_aa.as_str()),
            (4, 9, "TIDEA", "Q")
        );
    }

    #[test]
    fn provenance_keeps_sources_and_samples() {
        let origins = [GraphOrigin {
            alteration_id: "a".into(),
            source_database: Some("VCF".into()),
            population_af: Some(0.02),
            evidence: None,
            clinical_significance: None,
        }];
        let carrier = GraphCarrier {
            alteration_id: "a".into(),
            sample_id: "S1".into(),
            genotype: Some("0/1".into()),
            phase_set: None,
            haplotype: None,
        };
        let carriers = vec![&carrier];
        let origins = vec![&origins[0]];
        let (source, tier) = provenance(Some(&origins), Some(&carriers));
        assert!(source.contains("VCF"));
        assert!(source.contains("S1"));
        assert_eq!(tier, PriorTier::Sample);
    }
}
