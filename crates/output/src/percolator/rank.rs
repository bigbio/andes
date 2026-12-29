//! The search rank of rescored PSMs, read from the PIN they came from.

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::path::Path;

use super::{PercolatorError, RUN_COLUMN};

/// The rows of one spectrum: the `ExpMass` cell and the `SpecId` of each.
type SpectrumRows = Vec<(String, String)>;

/// The SpecIds in `kept` whose PIN row the search ranked below another row of the same spectrum
/// and `ExpMass`, the rows that Percolator lets compete.
pub(super) fn lower_ranked(
    pin: &Path,
    kept: &HashSet<&str>,
) -> Result<HashSet<String>, PercolatorError> {
    let mut reader = BufReader::with_capacity(1 << 20, std::fs::File::open(pin)?);
    let mut line = String::new();
    reader.read_line(&mut line)?;
    let header = line.trim_end().to_string();
    let col = |name: &'static str| {
        header
            .split('\t')
            .position(|c| c == name)
            .ok_or_else(|| PercolatorError::MissingColumn {
                column: name,
                header: header.clone(),
            })
    };
    let cols = [
        col("SpecId")?,
        col("ScanNr")?,
        col("ExpMass")?,
        col(RUN_COLUMN)?,
    ];
    let width = cols.iter().max().map_or(0, |m| m + 1);
    let mut lower = HashSet::new();
    let mut spectrum = (String::new(), String::new());
    let mut rows = SpectrumRows::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let cells: Vec<&str> = line.trim_end().split('\t').take(width).collect();
        if cells.len() < width {
            continue;
        }
        let [id, scan, mass, run] = cols.map(|c| cells[c]);
        if spectrum.0 != run || spectrum.1 != scan {
            collect_lower(&mut rows, &spectrum.1, kept, &mut lower);
            spectrum = (run.to_string(), scan.to_string());
        }
        rows.push((mass.to_string(), id.to_string()));
    }
    collect_lower(&mut rows, &spectrum.1, kept, &mut lower);
    Ok(lower)
}

/// Moves the SpecIds of `rows` that are in `kept` and not of their precursor's best rank to
/// `lower`, and empties `rows`.
fn collect_lower(
    rows: &mut SpectrumRows,
    scan: &str,
    kept: &HashSet<&str>,
    lower: &mut HashSet<String>,
) {
    let mut best: HashMap<&str, u32> = HashMap::new();
    for (mass, id) in rows.iter() {
        if let Some(rank) = rank_of(id, scan) {
            let b = best.entry(mass).or_insert(rank);
            *b = (*b).min(rank);
        }
    }
    for (mass, id) in rows.iter() {
        let below = rank_of(id, scan).is_some_and(|r| best.get(mass.as_str()).is_some_and(|b| r > *b));
        if below && kept.contains(id.as_str()) {
            lower.insert(id.clone());
        }
    }
    rows.clear();
}

/// The rank in the SpecId of a row of `scan`: `<stem>_<scan>_<rank>_<row>` for a spectrum with
/// several rows, `<stem>_<scan>_<rank>` for one with a single row.
fn rank_of(id: &str, scan: &str) -> Option<u32> {
    let mut fields = id.rsplit('_');
    let (last, before) = (fields.next()?, fields.next()?);
    let single_row = before == scan && fields.next() != Some(scan);
    let rank = if single_row { last } else { before };
    rank.parse().ok()
}
