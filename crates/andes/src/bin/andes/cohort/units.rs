//! The work units of a cohort plan: one search per run and the stages of each group, with
//! the units each one needs, the files it writes (its `.done/<id>` marker among them) and the
//! threads and memory of its first attempt, so a pipeline can schedule the plan unit by unit.

use std::path::PathBuf;

use serde::Serialize;

use super::Plan;

/// What a unit does.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum UnitKind {
    Search,
    Rescore,
    TmtFinalize,
    Library,
    Extract,
    LfqFinalize,
    Inference,
    XlFdr,
}

/// The threads and memory a unit asks for on its first attempt.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct Size {
    pub threads: u32,
    pub memory_gb: u32,
}

/// One step of the plan.
#[derive(Debug, Clone, Serialize)]
pub struct Unit {
    pub id: String,
    pub kind: UnitKind,
    pub group: String,
    pub run: Option<String>,
    pub needs: Vec<String>,
    pub outputs: Vec<PathBuf>,
    pub size: Size,
}

/// The units of a plan.
pub fn units(_plan: &Plan) -> Result<Vec<Unit>, String> {
    Ok(Vec::new())
}

#[cfg(test)]
#[path = "tests/units.rs"]
mod tests;
