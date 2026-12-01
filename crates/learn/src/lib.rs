//! Shared modelling core of the target-decoy learners: memory budgets, feature stores, the
//! normalised training matrix, target-decoy q-values, PEPs and cross-validation folds. The
//! rescorer uses it today; other learners that score target and decoy rows can build on it.

pub mod budget;
