//! The sample of each run, from the `source name` of the SDRF: the runs of one sample hold the
//! same cross-links, so their transfers compete for q-values together.

use std::collections::BTreeMap;
use std::path::Path;

use output::statistics::thousands;

/// The sample of each of `runs` (run names, in run order) as an index that the runs of one
/// SDRF `source name` share; a run the SDRF does not list is a sample of its own. Empty
/// without an SDRF.
pub(super) fn of_runs(sdrf: Option<&Path>, runs: &[&str]) -> Result<Vec<usize>, String> {
    let Some(path) = sdrf else {
        return Ok(Vec::new());
    };
    let sources = crate::sdrf::sources_by_run(path)?;
    let sample_of = index_runs(&sources, runs);
    let unlisted = runs.iter().filter(|r| !sources.contains_key(**r)).count();
    let samples = sample_of.iter().collect::<std::collections::BTreeSet<_>>().len();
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
    Ok(sample_of)
}

/// The index of each run's sample: the source names of `sources` in order of their first run,
/// then one index for each run that `sources` does not list.
fn index_runs(sources: &BTreeMap<String, String>, runs: &[&str]) -> Vec<usize> {
    let mut index: BTreeMap<&str, usize> = BTreeMap::new();
    for run in runs {
        if let Some(source) = sources.get(*run) {
            let next = index.len();
            index.entry(source.as_str()).or_insert(next);
        }
    }
    let mut alone = index.len();
    runs.iter()
        .map(|run| match sources.get(*run) {
            Some(source) => index[source.as_str()],
            None => {
                alone += 1;
                alone - 1
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "tests/samples.rs"]
mod tests;
