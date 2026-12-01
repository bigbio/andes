//! Tests of the fragment-evidence PIN columns.

use super::*;
use search::crosslinks::PeptideFragFeatures;

#[test]
fn the_columns_follow_the_features_of_each_peptide_and_the_pair() {
    let side = |k: f32| PeptideFragFeatures {
        matched: k,
        linked: k + 0.1,
        ion_current: k + 0.2,
        ladder: k + 0.3,
        unique: k + 0.4,
        mean_rank: k + 10.0,
        abs_ppm: k + 1.0,
        rel_ppm: -k,
    };
    let f = CsmFragFeatures {
        alpha: side(0.5),
        beta: side(0.25),
        pair_ion_current: 0.75,
        shared_ion_current: 0.125,
    };
    let r = row(&f);
    let at = |name: &str| r[FEATURES.iter().position(|c| *c == name).unwrap()];
    assert_eq!(at("alpha_frag_matched"), 0.5);
    assert_eq!(at("beta_frag_matched"), 0.25);
    assert_eq!(at("min_frag_matched"), 0.25);
    assert_eq!(at("min_frag_linked"), f64::from(0.35_f32));
    assert_eq!(at("min_frag_ion_current"), f64::from(0.45_f32));
    assert_eq!(at("beta_frag_rank"), 10.25);
    assert_eq!(at("alpha_frag_ppm"), 1.5);
    assert_eq!(at("frag_ppm_diff"), 0.25);
    assert_eq!(at("pair_frag_ion_current"), 0.75);
    assert_eq!(at("shared_frag_ion_current"), 0.125);
    assert!(row(&CsmFragFeatures::default()).iter().all(|v| *v == 0.0));
}
