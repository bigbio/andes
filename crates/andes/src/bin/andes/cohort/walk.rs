//! The units of a plan in an order that runs each after the units it needs.

use std::collections::BTreeSet;
use std::error::Error;
use std::path::Path;

use super::stage::fingerprint;
use super::units::{marker, Unit, UnitKind};
use super::Plan;
use crate::config::RunConfig;

/// What happened to a unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Outcome {
    Ran,
    Kept,
}

/// How many units ran and how many were kept.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Summary {
    pub(crate) ran: usize,
    pub(crate) kept: usize,
}

/// Call `exec` for each unit of the plan, each after the units it needs. A unit of a group
/// stage is kept, and `exec` not called, when its marker holds its [`fingerprint`] in this
/// plan, its outputs are there and no unit it needs ran in this walk; every search is passed
/// to `exec`, which decides whether its run is current. When a unit ran, the markers of the
/// units that need it, directly or through others, are removed, so that a walk stopped before
/// they ran again does not keep them. The first error stops the walk.
pub(crate) fn walk(
    plan: &Plan,
    root: &Path,
    mut exec: impl FnMut(&Unit) -> Result<Outcome, Box<dyn Error>>,
) -> Result<Summary, Box<dyn Error>> {
    let cfg = RunConfig::load(&plan.config)?;
    let mut summary = Summary::default();
    let mut ran: BTreeSet<&str> = BTreeSet::new();
    for unit in order(&plan.units)? {
        let current = unit.kind != UnitKind::Search
            && !unit.needs.iter().any(|n| ran.contains(n.as_str()))
            && finished(unit, root)
            && unchanged(plan, unit, root, &cfg)?;
        let outcome = if current { Outcome::Kept } else { exec(unit)? };
        match outcome {
            Outcome::Kept => {
                log::debug!(target: "cohort", "kept {}", unit.id);
                summary.kept += 1;
            }
            Outcome::Ran => {
                summary.ran += 1;
                ran.insert(&unit.id);
                remove_dependents(plan, root, &unit.id)?;
            }
        }
    }
    Ok(summary)
}

/// Remove the markers of every unit that needs the unit `id`, directly or through other
/// units, so that none of them is kept on outputs made from an earlier run of `id`.
pub(crate) fn remove_dependents<'a>(
    plan: &'a Plan,
    root: &Path,
    id: &'a str,
) -> Result<(), Box<dyn Error>> {
    let mut todo: Vec<&str> = vec![id];
    let mut seen: BTreeSet<&str> = BTreeSet::new();
    while let Some(current) = todo.pop() {
        for later in plan
            .units
            .iter()
            .filter(|u| u.needs.iter().any(|n| n == current))
        {
            if !seen.insert(later.id.as_str()) {
                continue;
            }
            let done = root.join(marker(&later.id));
            match std::fs::remove_file(&done) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                    return Err(format!("cannot remove {}: {e}", done.display()).into())
                }
                _ => {}
            }
            todo.push(&later.id);
        }
    }
    Ok(())
}

/// Whether a unit's marker is there and every other output is a non-empty file or a folder.
fn finished(unit: &Unit, root: &Path) -> bool {
    let mark = marker(&unit.id);
    root.join(&mark).is_file()
        && unit
            .outputs
            .iter()
            .filter(|o| **o != mark)
            .all(|o| std::fs::metadata(root.join(o)).is_ok_and(|m| m.is_dir() || m.len() > 0))
}

fn unchanged(
    plan: &Plan,
    unit: &Unit,
    root: &Path,
    cfg: &RunConfig,
) -> Result<bool, Box<dyn Error>> {
    let done = root.join(marker(&unit.id));
    let made_from = std::fs::read_to_string(&done)
        .map_err(|e| format!("cannot read {}: {e}", done.display()))?;
    let same = made_from == fingerprint(plan, unit, root, cfg)?;
    if !same {
        log::info!(
            target: "cohort",
            "{}: its marker does not match the plan's inputs and settings; running it again",
            unit.id
        );
    }
    Ok(same)
}

/// The units, each after the units it needs, otherwise in plan order.
fn order(units: &[Unit]) -> Result<Vec<&Unit>, String> {
    let ids: BTreeSet<&str> = units.iter().map(|u| u.id.as_str()).collect();
    for u in units {
        if let Some(n) = u.needs.iter().find(|n| !ids.contains(n.as_str())) {
            return Err(format!("{}: needs {n}, which the plan lacks", u.id));
        }
    }
    let mut done: BTreeSet<&str> = BTreeSet::new();
    let mut out: Vec<&Unit> = Vec::with_capacity(units.len());
    while out.len() < units.len() {
        let before = out.len();
        for u in units {
            if !done.contains(u.id.as_str()) && u.needs.iter().all(|n| done.contains(n.as_str())) {
                done.insert(&u.id);
                out.push(u);
            }
        }
        if out.len() == before {
            let stuck: Vec<&str> = units
                .iter()
                .filter(|u| !done.contains(u.id.as_str()))
                .map(|u| u.id.as_str())
                .collect();
            return Err(format!(
                "the plan's units need each other in a cycle: {}",
                stuck.join(", ")
            ));
        }
    }
    Ok(out)
}

#[cfg(test)]
#[path = "tests/walk.rs"]
mod tests;
