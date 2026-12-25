//! `andes cohort finalize`: the TMT study step of every project of a `dataset` FDR group
//! against one protein inference.
//!
//! The protein groups are inferred once, from the cohort files (`andes cohort fdr`) of the
//! group's proteome (global) projects. Each project, in plan order, is then joined to its own
//! cohort target rows and written under `groups/<group>/<project>/` by the study step of
//! `andes quant finalize`, against those groups: a row whose sequence is in no group takes
//! the passing group of one of its proteins (not unique, so it adds nothing to protein
//! quantities), a row in no group stays in the feature view without one, and the pg view is
//! not run-level. One inference and one project's rows are held at a time.

use std::ffi::OsString;
use std::path::{Path, PathBuf};

use clap::{Args, FromArgMatches};

use super::class::FractionClass;
use super::units::{project_prefix, COHORT_PSM_SUFFIXES};
use super::{Plan, PlannedGroup};
use crate::cli::{CohortFinalizeArgs, QuantFinalizeArgs};
use crate::quant::tmt::{self, StudyGroups};

/// How the rows of a project are linked to the group's protein groups.
const PROJECT_GROUPS: StudyGroups = StudyGroups {
    accession_fallback: true,
    keep_ungrouped: true,
    run_level: Some(false),
};

/// The cohort target and decoy files of `project`, below `root`.
pub(crate) fn cohort_files(root: &Path, g: &PlannedGroup, project: &str) -> [PathBuf; 2] {
    let prefix = root.join(project_prefix(g, project));
    COHORT_PSM_SUFFIXES.map(|s| tmt::with_suffix(&prefix, s))
}

/// The projects of `g` whose runs are of the global (proteome) class, in plan order.
pub(crate) fn global_projects<'p>(plan: &Plan, g: &'p PlannedGroup) -> Vec<&'p String> {
    g.projects
        .iter()
        .filter(|p| {
            plan.runs
                .iter()
                .any(|r| r.group == g.name && r.project == **p && r.class == FractionClass::Global)
        })
        .collect()
}

/// The `quant finalize` arguments of one project: its tables, output base, QPX directory,
/// SDRF and cohort files, with the protein options of `a` and every other setting at its
/// default.
fn project_args(
    a: &CohortFinalizeArgs,
    root: &Path,
    g: &PlannedGroup,
    project: &str,
) -> Result<QuantFinalizeArgs, String> {
    let dir = root.join(&g.dir).join(project);
    let prefix = root.join(project_prefix(g, project));
    let argv: [OsString; 4] = [
        "--quant-dir".into(),
        dir.join("tmt_tables").into_os_string(),
        "--output".into(),
        prefix.clone().into_os_string(),
    ];
    let cmd = QuantFinalizeArgs::augment_args(clap::Command::new("finalize").no_binary_name(true));
    let m = cmd
        .try_get_matches_from(argv)
        .map_err(|e| format!("project {project}: {e}"))?;
    let mut q = QuantFinalizeArgs::from_arg_matches(&m).map_err(|e| format!("project {project}: {e}"))?;
    let [target, decoy] = cohort_files(root, g, project);
    q.database = Some(a.database.clone());
    q.proteins = a.proteins.clone();
    q.pep = a.pep;
    q.threads = a.threads;
    q.psms = vec![target];
    q.decoy_psms = vec![decoy];
    q.output_parquet = Some(dir.join("qpx"));
    q.sdrf = Some(tmt::with_suffix(&prefix, ".sdrf.tsv"));
    Ok(q)
}

/// Runs `andes cohort finalize` (module doc) on the group `a.group` of `plan`, with the files
/// below `root`.
pub(crate) fn finalize(plan: &Plan, root: &Path, a: &CohortFinalizeArgs) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    let g = plan
        .groups
        .iter()
        .find(|g| g.name == a.group)
        .ok_or_else(|| format!("the plan has no group {}", a.group))?;
    let global = global_projects(plan, g);
    if global.is_empty() {
        return Err(format!(
            "group {}: no proteome (global) project to infer the protein groups from",
            g.name
        ));
    }
    let (psms, decoys): (Vec<PathBuf>, Vec<PathBuf>) = global
        .iter()
        .map(|p| {
            let [t, d] = cohort_files(root, g, p);
            (t, d)
        })
        .unzip();
    log::info!(
        target: "cohort",
        "group {}: protein groups from {}",
        g.name,
        psms.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ")
    );
    let (inf, _) = crate::inference::infer_from_files_with(
        &a.database,
        &a.proteins,
        &psms,
        &decoys,
        |_| (),
        |_, ()| {},
    )
    .map_err(|e| e.to_string())?;
    let at_fdr = inf
        .groups
        .iter()
        .filter(|x| !x.is_decoy && x.q_value <= a.proteins.protein_fdr)
        .count();
    log::info!(
        target: "cohort",
        "group {}: {at_fdr} target protein groups at q <= {} [{:.1}s]",
        g.name,
        a.proteins.protein_fdr,
        t0.elapsed().as_secs_f64()
    );
    for p in &g.projects {
        let q = project_args(a, root, g, p)?;
        let tables = tmt::study_tables(&q.quant_dir, &q.output)?;
        let (pooled, read) = tmt::pooled_targets(&q.psms, q.proteins.psm_fdr, q.pep)?;
        log::info!(target: "cohort", "project {p}: {} run tables", tables.len());
        tmt::study(&q, &tables, &inf, pooled, read, &PROJECT_GROUPS, t0)
            .map_err(|e| format!("project {p}: {e}"))?;
    }
    Ok(())
}

#[cfg(test)]
#[path = "tests/finalize.rs"]
mod tests;
