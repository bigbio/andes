//! Unit tests of the candidate pool: merging the charges of a spectrum gives the values of one
//! pool over all their candidates, and a PSM's leads are its own.

use super::super::RefTracker;
use super::{BestTwo, PoolTerms, ScorePool};
use crate::psm::{PsmFeatures, TAILOR_MIN_CANDIDATES};
use rustc_hash::FxHashMap;

/// Candidates `(raw score, peptidoform key)`; key 1 occurs in both halves.
const CANDIDATES: [(i32, u64); 8] = [
    (30, 1),
    (28, 2),
    (30, 1),
    (12, 3),
    (31, 4),
    (29, 1),
    (31, 5),
    (-4, 6),
];

fn best_two(candidates: &[(i32, u64)]) -> BestTwo {
    let mut b = BestTwo::default();
    for &(s, key) in candidates {
        b.fold(s, || key);
    }
    b
}

#[test]
fn merging_two_parts_gives_the_two_best_peptidoforms_of_all_candidates() {
    for rotation in 0..CANDIDATES.len() {
        let mut all = CANDIDATES;
        all.rotate_left(rotation);
        for cut in 0..=all.len() {
            let mut merged = best_two(&all[..cut]);
            merged.merge(&best_two(&all[cut..]));
            let whole = best_two(&all);
            assert_eq!(
                (merged.best_raw, merged.second_raw),
                (whole.best_raw, whole.second_raw),
                "rotation {rotation}, cut {cut}"
            );

            let track = |part: &[(i32, u64)]| {
                let mut t = RefTracker::default();
                part.iter().for_each(|&(s, key)| t.fold(s, key));
                t
            };
            let mut refs = track(&all[..cut]);
            refs.merge(&track(&all[cut..]));
            for key in 1..=7 {
                let want = all.iter().filter(|c| c.1 != key).map(|c| c.0).max();
                assert_eq!(refs.best_excluding(key), want, "key {key}, cut {cut}");
            }
        }
    }
}

#[test]
fn a_peptide_matched_at_two_charges_is_not_its_own_runner_up() {
    let mut merged = best_two(&[(30, 1), (20, 2)]);
    merged.merge(&best_two(&[(28, 1), (25, 3)]));
    assert_eq!((merged.best_raw, merged.second_raw), (30, 25));
}

#[test]
fn only_the_best_scored_match_has_a_lead() {
    let terms = PoolTerms::new(
        &best_two(&[(40, 1), (33, 2)]),
        &FxHashMap::<i32, u32>::default(),
        2,
        vec![33.2, 40.4],
    );
    let leads = |score: f32| {
        let mut f = PsmFeatures::default();
        terms.apply(&mut f, score);
        (f.delta_raw_score, f.listwise_score_gap)
    };
    assert_eq!(leads(40.4), (7.0, 40.4 - 33.2));
    assert_eq!(leads(33.2), (0.0, 0.0));
}

#[test]
fn the_tailor_quantile_is_taken_over_the_candidates_of_all_charges() {
    let part = |score: i32| {
        let mut pool = ScorePool {
            tailor_total: TAILOR_MIN_CANDIDATES - 10,
            ..ScorePool::default()
        };
        pool.tailor_hist.insert(score, pool.tailor_total);
        pool
    };
    let denominator = |p: &ScorePool| {
        PoolTerms::new(&p.best_two, &p.tailor_hist, p.tailor_total, Vec::new()).tailor_denom
    };
    let mut pool = part(8);
    assert_eq!(denominator(&pool), 1.0, "too few candidates at one charge");
    pool.merge(part(20));
    assert_eq!(denominator(&pool), 20.0);
}
