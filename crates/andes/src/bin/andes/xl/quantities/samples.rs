//! The sample of each run, from the `source name` of the SDRF: the runs of one sample hold the
//! same cross-links, so their transfers compete for q-values together.

use std::collections::BTreeMap;
use std::path::Path;

use output::statistics::thousands;

/// The samples of the runs of a study.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Samples {
    /// The sample of each run, by run index.
    pub(super) of_run: Vec<usize>,
    /// The name of each sample, by sample index: its `source name`, or the run of a sample
    /// that the SDRF does not list.
    pub(super) names: Vec<String>,
}

/// The sample of each of `runs` (run names, in run order) as an index that the runs of one
/// SDRF `source name` share; a run the SDRF does not list is a sample of its own. Empty
/// without an SDRF.
pub(super) fn of_runs(sdrf: Option<&Path>, runs: &[&str]) -> Result<Samples, String> {
    let Some(path) = sdrf else {
        return Ok(Samples::default());
    };
    let sources = crate::sdrf::sources_by_run(path)?;
    let found = index_runs(&sources, runs);
    let unlisted = runs.iter().filter(|r| !sources.contains_key(**r)).count();
    let samples = found.names.len();
    log::info!(
        target: "xl-mbr",
        "transfer q-values are held within each of {} samples of the SDRF's source names \
         ({} runs)",
        thousands(samples),
        thousands(runs.len())
    );
    if unlisted > 0 {
        log::warn!(
            target: "xl-mbr",
            "{} runs are not in the SDRF and compete for their transfer q-values alone",
            thousands(unlisted)
        );
    }
    Ok(found)
}

/// The index of each run's sample and the name of each sample: the source names of `sources`
/// in order of their first run, then one sample for each run that `sources` does not list.
fn index_runs(sources: &BTreeMap<String, String>, runs: &[&str]) -> Samples {
    let mut index: BTreeMap<&str, usize> = BTreeMap::new();
    let mut names: Vec<String> = Vec::new();
    for run in runs {
        if let Some(source) = sources.get(*run) {
            index.entry(source.as_str()).or_insert_with(|| {
                names.push(source.clone());
                names.len() - 1
            });
        }
    }
    let of_run = runs
        .iter()
        .map(|run| match sources.get(*run) {
            Some(source) => index[source.as_str()],
            None => {
                names.push((*run).to_string());
                names.len() - 1
            }
        })
        .collect();
    Samples { of_run, names }
}

#[cfg(test)]
#[path = "tests/samples.rs"]
mod tests;
