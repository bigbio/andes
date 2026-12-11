//! Which cross-link spectrum matches are quantified: the target matches whose own q-value and
//! whose residue pair's q-value are both at or below `--xl-fdr`. The q-values are those of
//! this search, or those of the pooled tables of `andes cohort xl-fdr` (`--xl-cohort-fdr`),
//! which rescores the matches of all runs together. The q-values of the protein pairs come
//! from the same source; they decide which quantities count toward a protein pair.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use xl::decoy::PairClass;

use super::Search;
use crate::xl::fdr::Levels;

/// The q-values `andes cohort xl-fdr` wrote: of each residue pair, of each protein pair, and
/// of each match by the title of its spectrum.
pub(crate) struct CohortFdr {
    residue_pairs: HashMap<String, f64>,
    protein_pairs: HashMap<String, f64>,
    matches: HashMap<String, f64>,
}

fn with_suffix(base: &Path, suffix: &str) -> PathBuf {
    let mut s = base.to_path_buf().into_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

/// The `key` and `q_value` columns of the target rows of a table of `andes cohort xl-fdr`.
/// A key that two rows of the table share is an error: the q-value of one would be taken for
/// the other. It happens when two runs of the cohort list have one name, so that their
/// spectra have the same titles.
fn target_qvalues(path: &Path, key: &str) -> Result<HashMap<String, f64>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("--xl-cohort-fdr: cannot read {}: {e}", path.display()))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let column = |name: &str| {
        header.iter().position(|h| *h == name).ok_or_else(|| {
            format!(
                "--xl-cohort-fdr: {} has no `{name}` column; it is not a table of \
                 `andes cohort xl-fdr`",
                path.display()
            )
        })
    };
    let (key_at, class, q) = (column(key)?, column("class")?, column("q_value")?);
    let mut seen: HashSet<&str> = HashSet::new();
    let mut out = HashMap::new();
    for line in lines {
        let cells: Vec<&str> = line.split('\t').collect();
        let (Some(k), Some(c), Some(v)) = (cells.get(key_at), cells.get(class), cells.get(q))
        else {
            continue;
        };
        if !seen.insert(*k) {
            return Err(format!(
                "--xl-cohort-fdr: {} lists the {key} `{k}` more than once, so its q-value is \
                 ambiguous; two runs of the cohort list have the same name. Rename one of the \
                 files and run the search and `andes cohort xl-fdr` again",
                path.display()
            ));
        }
        if *c != PairClass::TT.name() {
            continue;
        }
        if let Ok(v) = v.parse::<f64>() {
            out.insert((*k).to_string(), v);
        }
    }
    Ok(out)
}

impl CohortFdr {
    /// Reads `<base>.xl.residue_pairs.tsv`, `<base>.xl.ppi.tsv` and `<base>.xl.tsv`.
    pub(crate) fn read(base: &Path) -> Result<Self, String> {
        Ok(Self {
            residue_pairs: target_qvalues(
                &with_suffix(base, ".xl.residue_pairs.tsv"),
                "residue_pair",
            )?,
            protein_pairs: target_qvalues(&with_suffix(base, ".xl.ppi.tsv"), "protein_pair")?,
            matches: target_qvalues(&with_suffix(base, ".xl.tsv"), "spectrum")?,
        })
    }
}

/// For each match of `search.levels` (in the order of its `csm_items`), the q-value of the
/// match and of its residue pair when it is a target with both; `None` otherwise.
pub(super) fn qvalues(search: &Search<'_>, cohort: Option<&CohortFdr>) -> Vec<Option<(f64, f64)>> {
    let levels = search.levels;
    let own_pairs: HashMap<&str, f64> = levels
        .rp
        .iter()
        .zip(&levels.rp_q)
        .filter_map(|(g, q)| q.map(|q| (g.key.as_str(), q)))
        .collect();
    levels
        .csm_items
        .iter()
        .zip(&levels.csm_rows)
        .zip(&levels.csm_q)
        .map(|((item, &row), own_q)| {
            if item.class != PairClass::TT {
                return None;
            }
            match cohort {
                None => Some(((*own_q)?, *own_pairs.get(item.key.as_str())?)),
                Some(c) => {
                    let spec = search.spectra.get(search.results[row].spec_idx)?;
                    Some((
                        *c.matches.get(spec.title.as_str())?,
                        *c.residue_pairs.get(item.key.as_str())?,
                    ))
                }
            }
        })
        .collect()
}

/// The q-value of each target protein pair that has one: of this search, or of the cohort's
/// table. Only inter-protein links get a protein-pair q-value.
pub(super) fn protein_pair_qvalues(
    search: &Search<'_>,
    cohort: Option<&CohortFdr>,
) -> HashMap<String, f64> {
    match cohort {
        Some(c) => c.protein_pairs.clone(),
        None => own_protein_pair_qvalues(search.levels),
    }
}

/// The q-value of each target protein pair of a search's own levels that has one.
fn own_protein_pair_qvalues(levels: &Levels) -> HashMap<String, f64> {
    levels
        .ppi
        .iter()
        .zip(&levels.ppi_q)
        .filter(|(g, _)| g.class == PairClass::TT)
        .filter_map(|(g, q)| q.map(|q| (g.key.clone(), q)))
        .collect()
}

#[cfg(test)]
#[path = "tests/accept.rs"]
mod tests;
