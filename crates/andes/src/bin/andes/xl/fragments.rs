//! The fragment-evidence columns of the cross-link PIN, from the search's
//! `search::crosslinks::CsmFragFeatures`: per peptide, how much of its b/y ladder, of its
//! fragments that carry the link and of the spectrum's ion current its fragments explain, the
//! uniqueness and ppm error of those matches, and the share of the pair's peaks both explain.
//!
//! Every CSM of every linker writes every column; `row` is the one place that maps a CSM to
//! them, so a choice per linker of what to write goes there.

use search::crosslinks::CsmFragFeatures;

/// The fragment-evidence PIN columns, after the pair-score features and before `--predict ms2`'s.
/// No andes model trains on them yet (`rescoring::class_models` leaves them out).
pub(crate) const FEATURES: [&str; 20] = [
    "alpha_frag_matched",
    "beta_frag_matched",
    "min_frag_matched",
    "alpha_frag_linked",
    "beta_frag_linked",
    "min_frag_linked",
    "alpha_frag_ion_current",
    "beta_frag_ion_current",
    "min_frag_ion_current",
    "alpha_frag_ladder",
    "beta_frag_ladder",
    "alpha_frag_unique",
    "beta_frag_unique",
    "alpha_frag_rank",
    "beta_frag_rank",
    "alpha_frag_ppm",
    "beta_frag_ppm",
    "frag_ppm_diff",
    "pair_frag_ion_current",
    "shared_frag_ion_current",
];

pub(crate) type FragRow = [f64; FEATURES.len()];

/// The values of `FEATURES` for a CSM with the fragment evidence `f`. `beta` is the peptide
/// with the lower score; the `min_` columns cover the coverage features, where the shorter,
/// higher-scoring peptide can still have the lower value. `frag_ppm_diff` of a CSM with a
/// peptide that matches nothing is the largest the difference can be, the sum of the two
/// peptides' largest ppm errors, as `abs_ppm` without a match is the largest error.
pub(crate) fn row(f: &CsmFragFeatures) -> FragRow {
    let (a, b) = (&f.alpha, &f.beta);
    let v = |x: f32| f64::from(x);
    let ppm_diff = match (a.rel_ppm, b.rel_ppm) {
        (Some(x), Some(y)) => (v(x) - v(y)).abs(),
        _ => v(a.max_ppm) + v(b.max_ppm),
    };
    [
        v(a.matched),
        v(b.matched),
        v(a.matched.min(b.matched)),
        v(a.linked),
        v(b.linked),
        v(a.linked.min(b.linked)),
        v(a.ion_current),
        v(b.ion_current),
        v(a.ion_current.min(b.ion_current)),
        v(a.ladder),
        v(b.ladder),
        v(a.unique),
        v(b.unique),
        v(a.mean_rank),
        v(b.mean_rank),
        v(a.abs_ppm),
        v(b.abs_ppm),
        ppm_diff,
        v(f.pair_ion_current),
        v(f.shared_ion_current),
    ]
}

#[cfg(test)]
#[path = "fragments/tests/fragments.rs"]
mod tests;
