use std::path::Path;

use model::ProteinDb;

use crate::fasta::{FastaParseError, FastaReader};
use crate::graph::{self, GraphError, GraphLoadStats};
use crate::peff::{load_peff, PeffError, PeffLoadStats};
use crate::uniprot::{load_uniprot_xml, UniProtLoadStats, UniProtOptions, UniProtParseError};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DatabaseFormat {
    Fasta,
    UniProtXml,
    Peff,
    ProteinGraph,
}

impl DatabaseFormat {
    pub fn of_path(path: &Path) -> Self {
        if graph::is_graph_dir(path) {
            return Self::ProteinGraph;
        }
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default()
            .to_ascii_lowercase();
        let name = name.strip_suffix(".gz").unwrap_or(&name);
        if name.ends_with(".xml") {
            Self::UniProtXml
        } else if name.ends_with(".peff") {
            Self::Peff
        } else {
            Self::Fasta
        }
    }
}

#[derive(Debug, Clone)]
pub struct LoadedDatabase {
    pub db: ProteinDb,
    pub format: DatabaseFormat,
    pub uniprot: Option<UniProtLoadStats>,
    pub peff: Option<PeffLoadStats>,
    pub graph: Option<GraphLoadStats>,
}

#[derive(thiserror::Error, Debug)]
pub enum DatabaseError {
    #[error("opening {path}: {source}")]
    Open {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error(transparent)]
    Fasta(#[from] FastaParseError),
    #[error(transparent)]
    UniProt(#[from] UniProtParseError),
    #[error(transparent)]
    Peff(#[from] PeffError),
    #[error(transparent)]
    Graph(#[from] GraphError),
}

pub fn load_protein_database(
    path: &Path,
    uniprot: &UniProtOptions,
) -> Result<LoadedDatabase, DatabaseError> {
    load_protein_database_with_graph(path, uniprot, 1)
}

pub fn load_protein_database_with_graph(
    path: &Path,
    uniprot: &UniProtOptions,
    graph_max_alterations: usize,
) -> Result<LoadedDatabase, DatabaseError> {
    let format = DatabaseFormat::of_path(path);
    if format == DatabaseFormat::ProteinGraph {
        return graph::load_graph_database(path, uniprot, graph_max_alterations);
    }
    let reader = crate::open_buf_maybe_gz(path).map_err(|source| DatabaseError::Open {
        path: path.display().to_string(),
        source,
    })?;
    Ok(match format {
        DatabaseFormat::Fasta => LoadedDatabase {
            db: FastaReader::load_all(reader)?,
            format,
            uniprot: None,
            peff: None,
            graph: None,
        },
        DatabaseFormat::Peff => {
            let (db, stats) = load_peff(reader, uniprot.knockoffs)?;
            LoadedDatabase {
                db,
                format,
                uniprot: None,
                peff: Some(stats),
                graph: None,
            }
        }
        DatabaseFormat::UniProtXml => {
            let (db, stats) = load_uniprot_xml(reader, uniprot)?;
            LoadedDatabase {
                db,
                format,
                uniprot: Some(stats),
                peff: None,
                graph: None,
            }
        }
        DatabaseFormat::ProteinGraph => unreachable!("graph databases are loaded above"),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_follows_the_extension_through_gz() {
        let f = |p: &str| DatabaseFormat::of_path(Path::new(p));
        assert_eq!(f("human.fasta"), DatabaseFormat::Fasta);
        assert_eq!(f("human.fasta.gz"), DatabaseFormat::Fasta);
        assert_eq!(f("uniprot_sprot.xml.gz"), DatabaseFormat::UniProtXml);
        assert_eq!(f("dir.xml/UP000005640.XML"), DatabaseFormat::UniProtXml);
        assert_eq!(f("proteome.fa"), DatabaseFormat::Fasta);
    }
}
