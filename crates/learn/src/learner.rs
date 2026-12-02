//! The interface of a cross-fitted target-decoy learner: fit a model on a fold's training
//! rows, optionally continued from the same fold's model of the previous round, and score
//! rows with it. The training loop in [`crate::train`] runs every learner through it.

use std::fmt;

/// A learner the training loop can fit per fold, member and round.
pub trait Learner: Sync {
    type Model: Send + Sync + Clone;
    fn name(&self) -> &'static str;
    /// Fits on `view`; `warm` is the same fold's model from the previous round.
    fn fit(
        &self,
        view: &TrainView<'_>,
        warm: Option<&Self::Model>,
        seed: u64,
    ) -> Result<Self::Model, FitError>;
    /// Writes one score per row of `rows` into `out`, in the same order.
    fn score(&self, model: &Self::Model, rows: &RowsView<'_>, out: &mut [f32]);
    /// Bytes of the training arrays `fit` builds for `view` (for the fit records); 0 if not
    /// counted.
    fn data_bytes(&self, view: &TrainView<'_>) -> u64 {
        let _ = view;
        0
    }
}

/// Borrowed rows of features.
pub enum RowsView<'a> {
    /// Rows `at` of the row-major matrix `x` of `nf` features a row.
    Dense {
        x: &'a [f32],
        nf: usize,
        at: &'a [usize],
    },
    /// Rows held as slices of features.
    Refs { rows: &'a [&'a [f32]] },
}

impl RowsView<'_> {
    /// The number of rows.
    pub fn len(&self) -> usize {
        match self {
            RowsView::Dense { at, .. } => at.len(),
            RowsView::Refs { rows } => rows.len(),
        }
    }

    /// True when there is no row.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The number of features a row: the first row's length for `Refs`, 0 without rows.
    pub fn nf(&self) -> usize {
        match self {
            RowsView::Dense { nf, .. } => *nf,
            RowsView::Refs { rows } => rows.first().map_or(0, |r| r.len()),
        }
    }

    /// The features of row `k` of the view.
    pub fn row(&self, k: usize) -> &[f32] {
        match self {
            RowsView::Dense { x, nf, at } => {
                let i = at[k];
                &x[i * nf..(i + 1) * nf]
            }
            RowsView::Refs { rows } => rows[k],
        }
    }
}

/// The training rows of one fit, with one label and one group per row.
pub struct TrainView<'a> {
    pub rows: RowsView<'a>,
    /// True for a positive (a target selected this round), false for a negative.
    pub label: &'a [bool],
    /// The unit of group-aware sampling (precursor, protein).
    pub group: &'a [u32],
    pub feature_names: &'a [String],
}

/// Why a fit gave no model.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FitError {
    SingleClass { pos: usize, n: usize },
    TooFewPositives { pos: usize, min: usize },
    ConstantScore,
    Learner(String),
}

impl fmt::Display for FitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FitError::SingleClass { pos, n } => {
                write!(f, "training rows are single-class ({pos} targets of {n})")
            }
            FitError::TooFewPositives { pos, min } => write!(f, "{pos} positives < {min}"),
            FitError::ConstantScore => write!(f, "constant score"),
            FitError::Learner(s) => write!(f, "{s}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_error_texts_are_exact() {
        assert_eq!(
            FitError::SingleClass { pos: 0, n: 5 }.to_string(),
            "training rows are single-class (0 targets of 5)"
        );
        assert_eq!(
            FitError::TooFewPositives { pos: 3, min: 10 }.to_string(),
            "3 positives < 10"
        );
        assert_eq!(FitError::ConstantScore.to_string(), "constant score");
        assert_eq!(FitError::Learner("x".into()).to_string(), "x");
    }

    #[test]
    fn dense_view_returns_rows_by_index() {
        let x = [0.0f32, 0.5, 1.0, 1.5, 2.0, 2.5];
        let at = [2usize, 0];
        let v = RowsView::Dense {
            x: &x,
            nf: 2,
            at: &at,
        };
        assert_eq!(v.len(), 2);
        assert_eq!(v.nf(), 2);
        assert_eq!(v.row(0), &[2.0, 2.5]);
        assert_eq!(v.row(1), &[0.0, 0.5]);
    }

    #[test]
    fn refs_view_returns_its_slices() {
        let (a, c) = ([0.0f32, 0.5], [2.0f32, 2.5]);
        let rows: Vec<&[f32]> = vec![&c[..], &a[..]];
        let v = RowsView::Refs { rows: &rows };
        assert_eq!(v.len(), 2);
        assert_eq!(v.nf(), 2);
        assert_eq!(v.row(0), &[2.0, 2.5]);
        assert_eq!(v.row(1), &[0.0, 0.5]);
    }
}
