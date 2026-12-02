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
        rel_ppm: Some(-k),
        max_ppm: 20.0,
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

#[test]
fn a_peptide_without_a_match_gets_the_largest_ppm_difference() {
    let matched = PeptideFragFeatures {
        matched: 0.5,
        abs_ppm: 3.0,
        rel_ppm: Some(-2.5),
        max_ppm: 20.0,
        ..Default::default()
    };
    let none = PeptideFragFeatures {
        abs_ppm: 20.0,
        max_ppm: 20.0,
        ..Default::default()
    };
    let diff = |alpha, beta| {
        let r = row(&CsmFragFeatures {
            alpha,
            beta,
            ..Default::default()
        });
        r[FEATURES.iter().position(|c| *c == "frag_ppm_diff").unwrap()]
    };
    let worst_matched = diff(
        PeptideFragFeatures {
            rel_ppm: Some(20.0),
            ..matched
        },
        PeptideFragFeatures {
            rel_ppm: Some(-20.0),
            ..matched
        },
    );
    assert_eq!(worst_matched, 40.0);
    for (alpha, beta) in [(matched, none), (none, matched), (none, none)] {
        let d = diff(alpha, beta);
        assert_eq!(d, 40.0, "{alpha:?} {beta:?}");
        assert!(d >= 2.5 && d >= f64::from(alpha.abs_ppm.max(beta.abs_ppm)));
        assert!(d >= worst_matched);
    }
    assert_eq!(diff(matched, matched), 0.0);
}
