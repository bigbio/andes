//! The units of a plan in an order that runs each after the units it needs.

use std::error::Error;
use std::path::Path;

use super::units::Unit;
use super::Plan;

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

pub(crate) fn walk(
    _plan: &Plan,
    _root: &Path,
    _exec: impl FnMut(&Unit) -> Result<Outcome, Box<dyn Error>>,
) -> Result<Summary, Box<dyn Error>> {
    todo!()
}

#[cfg(test)]
#[path = "tests/walk.rs"]
mod tests;
