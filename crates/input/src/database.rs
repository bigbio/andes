use std::collections::{BTreeSet, HashMap};
use std::path::Path;

use model::{Protein, ProteinDb};

use crate::fasta::{FastaParseError, FastaReader};
use crate::peff::{load_peff, PeffError, PeffLoadStats};
use crate::uniprot::{load_uniprot_xml, UniProtLoadStats, UniProtOptions, UniProtParseError};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DatabaseFormat {
    Fasta,
    UniProtXml,
    Peff,
}

impl DatabaseFormat {
    pub fn of_path(path: &Path) -> Self {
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
}

pub fn load_protein_database(
    path: &Path,
    uniprot: &UniProtOptions,
) -> Result<LoadedDatabase, DatabaseError> {
    let reader = crate::open_buf_maybe_gz(path).map_err(|source| DatabaseError::Open {
        path: path.display().to_string(),
        source,
    })?;
    let format = DatabaseFormat::of_path(path);
    Ok(match format {
        DatabaseFormat::Fasta => {
            let db = FastaReader::load_all(reader)?;
            warn_ambiguous_accessions(path, &db.proteins);
            LoadedDatabase {
                db,
                format,
                uniprot: None,
                peff: None,
            }
        }
        DatabaseFormat::Peff => {
            let (db, stats) = load_peff(reader, uniprot.knockoffs)?;
            LoadedDatabase {
                db,
                format,
                uniprot: None,
                peff: Some(stats),
            }
        }
        DatabaseFormat::UniProtXml => {
            let (db, stats) = load_uniprot_xml(reader, uniprot)?;
            LoadedDatabase {
                db,
                format,
                uniprot: Some(stats),
                peff: None,
            }
        }
    })
}

/// The accessions that name entries with different sequences, in alphabetical order.
fn ambiguous_accessions(proteins: &[Protein]) -> BTreeSet<&str> {
    let mut first: HashMap<&str, &[u8]> = HashMap::with_capacity(proteins.len());
    proteins
        .iter()
        .filter(|p| *first.entry(&p.accession).or_insert(&p.sequence) != p.sequence.as_slice())
        .map(|p| p.accession.as_str())
        .collect()
}

fn warn_ambiguous_accessions(path: &Path, proteins: &[Protein]) {
    let ambiguous = ambiguous_accessions(proteins);
    if let Some(example) = ambiguous.first() {
        log::warn!(
            target: "database",
            "{}: {} accessions name entries with different sequences, for example {example}; the \
             results report these entries as one protein",
            path.display(),
            ambiguous.len()
        );
    }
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

    #[test]
    fn an_accession_with_two_sequences_is_ambiguous_and_a_repeated_entry_is_not() {
        let fasta = b">P2 a\nMKR\n>P1\nMKT\n>P2 b\nMKA\n>P1\nMKT\n>P2 c\nMKG\n>P3\nMKT\n";
        let db = FastaReader::load_all(fasta.as_slice()).unwrap();
        let ambiguous: Vec<&str> = ambiguous_accessions(&db.proteins).into_iter().collect();
        assert_eq!(ambiguous, ["P2"]);
    }
}
