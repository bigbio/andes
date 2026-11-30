use model::fdr::{ranked_q, Counts, Eval};

#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub target: Option<f32>,
    pub decoy: Option<f32>,
}

pub fn picked_qvalues(pairs: &[Pair]) -> Vec<Option<f64>> {
    let mut winners: Vec<(f32, bool, usize)> = Vec::with_capacity(pairs.len());
    for (i, p) in pairs.iter().enumerate() {
        match (
            p.target.filter(|s| s.is_finite()),
            p.decoy.filter(|s| s.is_finite()),
        ) {
            (Some(t), Some(d)) => {
                if d >= t {
                    winners.push((d, true, i));
                } else {
                    winners.push((t, false, i));
                }
            }
            (Some(t), None) => winners.push((t, false, i)),
            (None, Some(d)) => winners.push((d, true, i)),
            (None, None) => {}
        }
    }
    winners.sort_by(|a, b| b.0.total_cmp(&a.0));
    let q = ranked_q::<Counts>(
        winners.len(),
        |c, rank| c.add(winners[rank].1),
        |start, rank| winners[rank].0 == winners[start].0,
        Eval::GroupEnd,
        Counts::ratio_plus_one,
        1.0,
    );
    let mut out = vec![None; pairs.len()];
    for (k, &(_, is_decoy, i)) in winners.iter().enumerate() {
        if !is_decoy {
            out[i] = Some(q[k]);
        }
    }
    out
}

/// The q-values of separate picked competitions, one per stratum: `strata[i]` is the stratum of
/// `pairs[i]`, and a pair without a stratum gets none. The q-values of a stratum depend only on
/// its own targets and decoys, so a stratum of absent candidates does not raise the q-values of
/// another.
pub fn picked_qvalues_by<K: Ord + Copy>(pairs: &[Pair], strata: &[K]) -> Vec<Option<f64>> {
    let mut members: std::collections::BTreeMap<K, Vec<usize>> = std::collections::BTreeMap::new();
    for (i, key) in strata.iter().enumerate().take(pairs.len()) {
        members.entry(*key).or_default().push(i);
    }
    let mut out = vec![None; pairs.len()];
    for idx in members.values() {
        let stratum: Vec<Pair> = idx.iter().map(|&i| pairs[i]).collect();
        for (&i, q) in idx.iter().zip(picked_qvalues(&stratum)) {
            out[i] = q;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(t: Option<f32>, d: Option<f32>) -> Pair {
        Pair {
            target: t,
            decoy: d,
        }
    }

    #[test]
    fn clean_targets_get_small_q_and_losers_none() {
        let pairs = vec![
            p(Some(0.9), Some(0.1)),
            p(Some(0.8), None),
            p(Some(0.2), Some(0.5)),
            p(None, None),
        ];
        let q = picked_qvalues(&pairs);
        assert!(q[0].unwrap() <= 0.5 && q[1].unwrap() <= 0.5);
        assert_eq!(q[2], None);
        assert_eq!(q[3], None);
        assert!(q[0].unwrap() <= q[1].unwrap());
    }

    #[test]
    fn decoy_heavy_tail_raises_q() {
        let mut pairs: Vec<Pair> = (0..50)
            .map(|i| p(Some(1.0 - i as f32 * 0.01), None))
            .collect();
        pairs.extend((0..50).map(|i| p(Some(0.2 - i as f32 * 0.001), Some(0.3))));
        let q = picked_qvalues(&pairs);
        let strong = q[0].unwrap();
        assert!(strong < 0.05, "{strong}");
        assert!(q[50..].iter().all(|v| v.is_none()));
    }

    #[test]
    fn equal_target_and_decoy_scores_do_not_create_confident_targets() {
        let pairs = vec![p(Some(0.5), Some(0.5)); 100];
        assert!(picked_qvalues(&pairs).iter().all(Option::is_none));
    }

    #[test]
    fn equal_score_threshold_includes_all_decoy_winners() {
        let mut pairs = vec![p(Some(0.5), None); 100];
        pairs.extend(vec![p(None, Some(0.5)); 100]);
        let q = picked_qvalues(&pairs);
        assert!(q[..100].iter().all(|&q| q == Some(1.0)), "{q:?}");
        pairs.reverse();
        let mut reversed = picked_qvalues(&pairs);
        reversed.reverse();
        assert_eq!(q, reversed);
    }

    /// Stratum 0 holds 40 clean targets; stratum 1 holds 120 absent candidates whose decoys win
    /// two in three and score as high as the targets of stratum 0. Pooled, the decoys of
    /// stratum 1 raise every q-value of stratum 0 above 5 %; apart, stratum 0 keeps its own.
    #[test]
    fn a_stratum_of_absent_candidates_does_not_raise_the_q_values_of_another() {
        let mut pairs: Vec<Pair> = (0..40)
            .map(|i| p(Some(0.9 - i as f32 * 0.001), Some(0.1)))
            .collect();
        pairs.extend((0..120).map(|i| {
            let s = 0.95 - i as f32 * 0.005;
            if i % 3 == 0 {
                p(Some(s), Some(s - 0.001))
            } else {
                p(Some(s - 0.001), Some(s))
            }
        }));
        let strata: Vec<u8> = (0..pairs.len()).map(|i| u8::from(i >= 40)).collect();
        let pooled = picked_qvalues(&pairs);
        let apart = picked_qvalues_by(&pairs, &strata);
        assert!(
            pooled[..40].iter().all(|q| q.is_some_and(|q| q > 0.05)),
            "{pooled:?}"
        );
        assert!(
            apart[..40].iter().all(|q| q.is_some_and(|q| q <= 0.05)),
            "{apart:?}"
        );
        assert!(apart[40..].iter().flatten().all(|&q| q > 0.5), "{apart:?}");
        assert_eq!(apart[..40], picked_qvalues(&pairs[..40]));
        assert_eq!(apart[40..], picked_qvalues(&pairs[40..]));
    }

    #[test]
    fn a_pair_without_a_stratum_gets_no_q_value() {
        let pairs = vec![p(Some(0.9), Some(0.1)); 3];
        assert_eq!(picked_qvalues_by(&pairs, &[0u8, 0])[2], None);
    }

    #[test]
    fn nonfinite_scores_are_missing_observations() {
        let q = picked_qvalues(&[
            p(Some(f32::NAN), Some(0.5)),
            p(Some(f32::INFINITY), None),
            p(Some(0.8), Some(f32::NAN)),
        ]);
        assert_eq!(q, vec![None, None, Some(1.0)]);
    }
}
