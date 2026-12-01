//! Shared modelling core of the target-decoy learners: memory budgets, feature stores, the
//! normalised training matrix, target-decoy q-values, PEPs and cross-validation folds. The
//! rescorer uses it today; other learners that score target and decoy rows can build on it.

pub mod antitone;
pub mod budget;
pub mod codec;
pub mod cv;
pub mod folds;
pub mod format;
pub mod kdecoy;
pub mod matrix;
pub mod norm;
pub mod pep;
pub mod pread;
pub mod sample;
pub mod seed;
pub mod store;
pub mod strata;
pub mod tdc;
pub mod walk;

/// A PSM's row number in the PIN. A PIN holds fewer than 2^32 PSMs, so index lists that scale
/// with the PSM count store 4 bytes a row.
pub type RowId = u32;
