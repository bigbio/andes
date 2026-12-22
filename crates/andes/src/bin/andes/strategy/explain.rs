//! `andes strategy explain`: what each stage of a past run did, from its combined PSM table
//! (`<run>.strategy.tsv`) and, when the run had a `tune` stage, the strategy file it chose
//! (`<run>.strategy.yaml`, whose comments say why each stage was kept or left out).

use std::collections::BTreeMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use output::statistics::thousands;

use super::combine::CUTOFF_LINE;

/// The PSMs of one stage in the combined table.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct StageCount {
    /// Target PSMs the stage won at a combined q-value <= the threshold.
    pub(crate) targets: usize,
    /// Decoy PSMs the stage won at a combined q-value <= the threshold.
    pub(crate) decoys: usize,
    /// Rows the stage won at any q-value.
    pub(crate) rows: usize,
}

/// The stages of the combined table `path` in their order of first appearance, with what each
/// won at a combined q-value <= `fdr`.
pub(crate) fn stage_counts(path: &Path, fdr: f64) -> Result<Vec<(String, StageCount)>, String> {
    let cannot = |e: std::io::Error| format!("cannot read {}: {e}", path.display());
    let file = std::fs::File::open(path).map_err(cannot)?;
    let mut lines = std::io::BufReader::new(file).lines();
    let mut header = lines
        .next()
        .ok_or_else(|| format!("{} is empty", path.display()))?
        .map_err(cannot)?;
    if header.starts_with(CUTOFF_LINE) {
        header = lines
            .next()
            .ok_or_else(|| format!("{} has no header line", path.display()))?
            .map_err(cannot)?;
    }
    let column = |name: &str| {
        header.split('\t').position(|c| c == name).ok_or_else(|| {
            format!(
                "{} has no {name} column; is it a .strategy.tsv?",
                path.display()
            )
        })
    };
    let (stage_col, label_col, q_col) = (column("Stage")?, column("Label")?, column("q-value")?);
    let mut order: Vec<String> = Vec::new();
    let mut counts: BTreeMap<String, StageCount> = BTreeMap::new();
    for (n, line) in lines.enumerate() {
        let line = line.map_err(cannot)?;
        let fields: Vec<&str> = line.split('\t').collect();
        let (Some(stage), Some(label), Some(q)) = (
            fields.get(stage_col),
            fields.get(label_col),
            fields.get(q_col).and_then(|v| v.parse::<f64>().ok()),
        ) else {
            return Err(format!("{}: line {} is malformed", path.display(), n + 2));
        };
        if !counts.contains_key(*stage) {
            order.push(stage.to_string());
        }
        let c = counts.entry(stage.to_string()).or_default();
        c.rows += 1;
        if q <= fdr {
            if *label == "1" {
                c.targets += 1;
            } else {
                c.decoys += 1;
            }
        }
    }
    Ok(order
        .into_iter()
        .map(|s| {
            let c = counts.remove(&s).unwrap_or_default();
            (s, c)
        })
        .collect())
}

/// The strategy file a run with a `tune` stage wrote next to its combined table `tsv`.
fn chosen_file(tsv: &Path) -> PathBuf {
    tsv.with_extension("yaml")
}

/// The `--psm-fdr` the run wrote the combined table `path` at.
pub(crate) fn run_cutoff(path: &Path) -> Result<f64, String> {
    let cannot = |e: std::io::Error| format!("cannot read {}: {e}", path.display());
    let file = std::fs::File::open(path).map_err(cannot)?;
    let first = std::io::BufReader::new(file)
        .lines()
        .next()
        .transpose()
        .map_err(cannot)?
        .unwrap_or_default();
    first
        .strip_prefix(CUTOFF_LINE)
        .and_then(|v| v.trim().parse::<f64>().ok())
        .ok_or_else(|| {
            format!(
                "{} has no {} line: it was not written by this version; rerun the search",
                path.display(),
                CUTOFF_LINE.trim_end()
            )
        })
}

/// The lines `andes strategy explain` prints for the combined table `tsv`: at `fdr` when given,
/// else at the cutoff of the run. A cutoff looser than the run's is refused, because the
/// combined q-values of the open stage hold only up to it.
pub(crate) fn explain(tsv: &Path, fdr: Option<f64>) -> Result<Vec<String>, String> {
    let cutoff = run_cutoff(tsv)?;
    let fdr = fdr.unwrap_or(cutoff);
    if fdr > cutoff {
        return Err(format!(
            "--psm-fdr {fdr} is looser than the {cutoff} the run wrote {} at; the combined \
             q-values hold only up to the run's cutoff",
            tsv.display()
        ));
    }
    let counts = stage_counts(tsv, fdr)?;
    let total: usize = counts.iter().map(|(_, c)| c.targets).sum();
    let mut out = vec![
        format!(
            "{}: {} target PSMs at a combined q-value <= {fdr}, won by",
            tsv.display(),
            thousands(total)
        ),
        "  stage          targets  share   decoys".to_string(),
    ];
    for (stage, c) in &counts {
        out.push(format!(
            "  {stage:<12} {:>9} {:>5.1} % {:>8}",
            thousands(c.targets),
            if total > 0 {
                c.targets as f64 / total as f64 * 100.0
            } else {
                0.0
            },
            thousands(c.decoys)
        ));
    }
    let chosen = chosen_file(tsv);
    match std::fs::read_to_string(&chosen) {
        Ok(text) => {
            out.push(format!(
                "the tune stage chose ({}; a commented stage was left out):",
                chosen.display()
            ));
            out.extend(text.lines().map(|l| format!("  {l}")));
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => out.push(format!(
            "no {} next to it: the run had no tune stage, which writes it, or the \
             file was not copied with the table",
            chosen.display()
        )),
        Err(e) => out.push(format!("cannot read {}: {e}", chosen.display())),
    }
    Ok(out)
}

#[cfg(test)]
#[path = "tests/explain.rs"]
mod tests;
