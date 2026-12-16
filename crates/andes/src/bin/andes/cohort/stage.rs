//! `andes cohort stage`: run one group unit of a plan.

use std::error::Error;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

use super::units::{marker, Unit, UnitKind};
use super::{Plan, PlannedRun};
use crate::config::RunConfig;

/// The andes command lines of a group unit, in order.
pub(crate) fn stage_args(
    _plan: &Plan,
    _plan_file: &Path,
    _unit: &Unit,
    _root: &Path,
    _cfg: &RunConfig,
) -> Result<Vec<Vec<OsString>>, String> {
    Err("not implemented".into())
}

/// Run a group unit and write its marker.
pub(crate) fn run_stage(
    plan: &Plan,
    plan_file: &Path,
    unit: &Unit,
    root: &Path,
) -> Result<(), Box<dyn Error>> {
    run_with(&std::env::current_exe()?, plan, plan_file, unit, root)
}

fn run_with(
    _exe: &Path,
    _plan: &Plan,
    _plan_file: &Path,
    _unit: &Unit,
    _root: &Path,
) -> Result<(), Box<dyn Error>> {
    Err("not implemented".into())
}

fn check_ready(_plan: &Plan, _unit: &Unit, _root: &Path) -> Result<(), String> {
    Err("not implemented".into())
}

fn merge_sdrfs(_inputs: &[(PathBuf, String)], _runs: &[&PlannedRun]) -> Result<String, String> {
    Err("not implemented".into())
}

fn concat_pins(_pins: &[PathBuf], _out: &Path) -> Result<(), String> {
    Err("not implemented".into())
}

#[cfg(test)]
#[path = "tests/stage.rs"]
mod tests;
