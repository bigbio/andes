use std::collections::BTreeMap;

use model::fdr::{ranked_q, Counts, Eval};

/// The largest q-value: a false share cannot exceed all of the winners.
const Q_CAP: f64 = 1.0;

#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub target: Option<f32>,
    pub decoy: Option<f32>,
}

/// The winner of each pair with a finite score, highest score first, as (score, whether the
/// decoy won, pair index): the higher-scoring of its target and decoy, the decoy on a tie, and
/// the decoy when only the decoy has a score. Every q-value and every [`Competition`] summary
/// is computed from this one list.
fn ranked_winners(pairs: &[Pair]) -> Vec<(f32, bool, usize)> {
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
    winners
}

/// Whether the winner at `rank` ties with the first winner of its group at `start`.
fn tied(winners: &[(f32, bool, usize)], start: usize, rank: usize) -> bool {
    winners[rank].0 == winners[start].0
}

/// The q-value of each of `winners`, in rank order: `(D + 1) / T` at the end of each tied
/// group, then the suffix minimum, capped at [`Q_CAP`].
fn winner_qvalues(winners: &[(f32, bool, usize)]) -> Vec<f64> {
    ranked_q::<Counts>(
        winners.len(),
        |c, rank| c.add(winners[rank].1),
        |start, rank| tied(winners, start, rank),
        Eval::GroupEnd,
        Counts::ratio_plus_one,
        Q_CAP,
    )
}

/// The q-value of each pair's target where it wins, from the winners and their q-values.
fn target_qvalues(n: usize, winners: &[(f32, bool, usize)], q: &[f64]) -> Vec<Option<f64>> {
    let mut out = vec![None; n];
    for (k, &(_, is_decoy, i)) in winners.iter().enumerate() {
        if !is_decoy {
            out[i] = Some(q[k]);
        }
    }
    out
}

pub fn picked_qvalues(pairs: &[Pair]) -> Vec<Option<f64>> {
    let winners = ranked_winners(pairs);
    let q = winner_qvalues(&winners);
    target_qvalues(pairs.len(), &winners, &q)
}

/// The smallest q-value of a picked competition and the counts behind it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Best {
    /// The q-value of the highest-ranked winning target, the smallest any target gets.
    pub q: f64,
    /// The winning targets and decoys down to the last rank whose `(D + 1) / T` is `q`, so
    /// `targets` is how many targets get `q`; the totals when `q` is the cap of 1, which
    /// every target then gets, even where a `(D + 1) / T` of 1 comes before a larger one.
    pub targets: u64,
    pub decoys: u64,
}

/// What a picked competition holds, from the same ranked winners as its q-values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Competition {
    /// The pairs whose target wins and the pairs whose decoy wins.
    pub targets: u64,
    pub decoys: u64,
    /// The smallest q-value of a target; `None` when no target wins.
    pub best: Option<Best>,
    /// The winning targets that score above every winning decoy: all of them without a decoy
    /// win, 0 when a decoy has the highest score.
    pub above_first_decoy: u64,
}

impl Competition {
    fn of(winners: &[(f32, bool, usize)], q: &[f64]) -> Self {
        let mut total = Counts::default();
        for w in winners {
            total.add(w.1);
        }
        let first_decoy = winners.iter().find(|w| w.1).map(|w| w.0);
        let above_first_decoy = winners
            .iter()
            .filter(|w| !w.1 && first_decoy.is_none_or(|d| w.0 > d))
            .count() as u64;
        let best = winners.iter().position(|w| !w.1).map(|first| {
            let q = q[first];
            let mut at = None;
            let mut running = Counts::default();
            let mut start = 0usize;
            while start < winners.len() {
                running.add(winners[start].1);
                let mut end = start + 1;
                while end < winners.len() && tied(winners, start, end) {
                    running.add(winners[end].1);
                    end += 1;
                }
                if running.targets > 0 && running.ratio_plus_one() <= q {
                    at = Some(running);
                }
                start = end;
            }
            let at = if q >= Q_CAP {
                total
            } else {
                at.unwrap_or(total)
            };
            Best {
                q,
                targets: at.targets,
                decoys: at.decoys,
            }
        });
        Self {
            targets: total.targets,
            decoys: total.decoys,
            best,
            above_first_decoy,
        }
    }

    /// Whether no target can reach `alpha` even with no decoy win: fewer targets won than
    /// [`fewest_targets_for`] needs.
    pub fn unreachable(&self, alpha: f64) -> bool {
        fewest_targets_for(alpha).is_none_or(|n| self.targets < n)
    }
}

/// The fewest winning targets whose q-value can be at most `alpha`, with no decoy win:
/// the smallest `T` with `1 / T <= alpha`. `None` when `alpha` is below every such ratio.
pub fn fewest_targets_for(alpha: f64) -> Option<u64> {
    if alpha.is_nan() || alpha <= 0.0 {
        return None;
    }
    let reach = |t: u64| {
        Counts {
            targets: t,
            decoys: 0,
        }
        .ratio_plus_one()
            <= alpha
    };
    let mut t = (1.0 / alpha).ceil().max(1.0) as u64;
    while t > 1 && reach(t - 1) {
        t -= 1;
    }
    while !reach(t) {
        t = t.checked_add(1)?;
    }
    Some(t)
}

/// The q-values of one picked competition, as [`picked_qvalues`], and its summary.
pub fn picked_competition(pairs: &[Pair]) -> (Vec<Option<f64>>, Competition) {
    let winners = ranked_winners(pairs);
    let q = winner_qvalues(&winners);
    (
        target_qvalues(pairs.len(), &winners, &q),
        Competition::of(&winners, &q),
    )
}

/// The q-values of separate picked competitions, one per stratum: `strata[i]` is the stratum of
/// `pairs[i]`, and a pair without a stratum gets none. The q-values of a stratum depend only on
/// its own targets and decoys, so a stratum of absent candidates does not raise the q-values of
/// another.
pub fn picked_qvalues_by<K: Ord + Copy>(pairs: &[Pair], strata: &[K]) -> Vec<Option<f64>> {
    picked_competitions_by(pairs, strata).0
}

/// The q-values of [`picked_qvalues_by`] and the summary of each stratum's competition, from
/// the same ranked winners.
pub fn picked_competitions_by<K: Ord + Copy>(
    pairs: &[Pair],
    strata: &[K],
) -> (Vec<Option<f64>>, BTreeMap<K, Competition>) {
    let mut members: BTreeMap<K, Vec<usize>> = BTreeMap::new();
    for (i, key) in strata.iter().enumerate().take(pairs.len()) {
        members.entry(*key).or_default().push(i);
    }
    let mut out = vec![None; pairs.len()];
    let mut summaries = BTreeMap::new();
    for (key, idx) in &members {
        let stratum: Vec<Pair> = idx.iter().map(|&i| pairs[i]).collect();
        let (q, summary) = picked_competition(&stratum);
        for (&i, q) in idx.iter().zip(q) {
            out[i] = q;
        }
        summaries.insert(*key, summary);
    }
    (out, summaries)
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

    /// The summary that the q-values of `picked_qvalues` imply: the winning targets are the
    /// pairs with a q-value, the smallest q-value is the best, and as many targets have it as
    /// the summary counts down to its rank.
    fn implied(pairs: &[Pair], summary: &Competition) {
        let q: Vec<f64> = picked_qvalues(pairs).into_iter().flatten().collect();
        assert_eq!(summary.targets, q.len() as u64);
        let smallest = q.iter().copied().reduce(f64::min);
        assert_eq!(summary.best.map(|b| b.q), smallest);
        if let (Some(best), Some(smallest)) = (summary.best, smallest) {
            assert_eq!(
                best.targets,
                q.iter().filter(|&&v| v == smallest).count() as u64
            );
        }
    }

    #[test]
    fn a_tie_goes_to_the_decoy_in_the_summary_as_in_the_q_values() {
        let mut pairs: Vec<Pair> = (0..30)
            .map(|i| p(Some(0.9 - i as f32 * 0.01), None))
            .collect();
        pairs.push(p(Some(0.95), Some(0.95)));
        pairs.push(p(None, Some(0.3)));
        let (q, summary) = picked_competition(&pairs);
        assert_eq!(q, picked_qvalues(&pairs));
        assert_eq!(q[30], None);
        assert_eq!((summary.targets, summary.decoys), (30, 2));
        assert_eq!(summary.above_first_decoy, 0);
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (2.0 / 30.0, 30, 1));
        implied(&pairs, &summary);
    }

    #[test]
    fn a_decoy_on_top_leaves_no_target_above_it() {
        let mut pairs = vec![p(Some(0.2), Some(0.99))];
        pairs.extend((0..18).map(|i| p(Some(0.9 - i as f32 * 0.01), Some(0.05))));
        pairs.push(p(None, Some(0.65)));
        pairs.extend((0..10).map(|i| p(Some(0.6 - i as f32 * 0.01), None)));
        pairs.extend((0..6).map(|i| p(Some(0.1), Some(0.4 - i as f32 * 0.01))));
        let (_, summary) = picked_competition(&pairs);
        assert_eq!((summary.targets, summary.decoys), (28, 8));
        assert_eq!(summary.above_first_decoy, 0);
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (3.0 / 28.0, 28, 2));
        implied(&pairs, &summary);
        assert!(!summary.unreachable(0.05));
    }

    #[test]
    fn targets_above_the_first_decoy_are_counted_strictly_above_it() {
        let mut pairs: Vec<Pair> = (0..25)
            .map(|i| p(Some(0.9 - i as f32 * 0.01), None))
            .collect();
        pairs.push(p(Some(0.655), None));
        pairs.push(p(None, Some(0.655)));
        let (_, summary) = picked_competition(&pairs);
        assert_eq!(summary.above_first_decoy, 25);
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (1.0 / 25.0, 25, 0));
        implied(&pairs, &summary);
    }

    #[test]
    fn too_few_targets_cannot_reach_the_threshold_even_without_a_decoy() {
        assert_eq!(fewest_targets_for(0.05), Some(20));
        assert_eq!(fewest_targets_for(0.1), Some(10));
        assert_eq!(fewest_targets_for(1.0), Some(1));
        assert_eq!(fewest_targets_for(0.0), None);
        let pairs: Vec<Pair> = (0..19)
            .map(|i| p(Some(0.9 - i as f32 * 0.01), None))
            .collect();
        let (_, summary) = picked_competition(&pairs);
        assert!(summary.unreachable(0.05));
        assert_eq!(summary.above_first_decoy, 19);
        let best = summary.best.expect("a target wins");
        assert!(best.q > 0.05);
        implied(&pairs, &summary);
        let mut twenty = pairs.clone();
        twenty.push(p(Some(0.5), None));
        let (_, summary) = picked_competition(&twenty);
        assert!(!summary.unreachable(0.05));
        assert_eq!(summary.best.map(|b| b.q), Some(1.0 / 20.0));
    }

    #[test]
    fn a_competition_capped_at_one_counts_every_winner() {
        let pairs = vec![
            p(None, Some(0.9)),
            p(None, Some(0.8)),
            p(Some(0.7), None),
            p(Some(0.1), Some(0.6)),
        ];
        let (_, summary) = picked_competition(&pairs);
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (1.0, 1, 3));
        implied(&pairs, &summary);
        let (_, none) = picked_competition(&[p(Some(0.1), Some(0.2))]);
        assert_eq!(none.best, None);
        assert!(none.unreachable(0.05));
    }

    /// Winners D 0.9, T 0.8, T 0.7, D 0.6, D 0.55, T 0.5: `(D + 1) / T` is 2, 2, 1, 1.5, 2 and
    /// 4 / 3 at the ranks with a target, so every target gets the cap of 1, the third as well,
    /// although a ratio of exactly 1 comes before it.
    #[test]
    fn a_ratio_of_one_before_a_larger_one_still_counts_every_winner_at_the_cap() {
        let pairs = vec![
            p(None, Some(0.9)),
            p(Some(0.8), None),
            p(Some(0.7), None),
            p(None, Some(0.6)),
            p(None, Some(0.55)),
            p(Some(0.5), None),
        ];
        let (q, summary) = picked_competition(&pairs);
        assert_eq!(q.iter().flatten().count(), 3);
        assert!(q.iter().flatten().all(|&q| q == 1.0), "{q:?}");
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (1.0, 3, 3));
        implied(&pairs, &summary);
    }

    /// A decoy has the highest score and 40 transfers rank below it: no transfer ranks above
    /// the first decoy win, and still `(1 + 1) / 40` puts all 40 at 0.05.
    #[test]
    fn a_competition_reaches_the_threshold_with_no_target_above_its_first_decoy_win() {
        let mut pairs = vec![p(None, Some(0.99))];
        pairs.extend((0..40).map(|i| p(Some(0.9 - i as f32 * 0.01), None)));
        let (q, summary) = picked_competition(&pairs);
        assert_eq!(summary.above_first_decoy, 0);
        let best = summary.best.expect("a target wins");
        assert_eq!((best.q, best.targets, best.decoys), (0.05, 40, 1));
        assert!(q.iter().flatten().all(|&q| q <= 0.05), "{q:?}");
        implied(&pairs, &summary);
    }

    #[test]
    fn the_summaries_by_stratum_come_from_the_same_competitions_as_the_q_values() {
        let pairs: Vec<Pair> = (0..60)
            .map(|i| {
                let s = 0.9 - i as f32 * 0.01;
                if i % 7 == 3 {
                    p(Some(s - 0.005), Some(s))
                } else {
                    p(Some(s), Some(0.01))
                }
            })
            .collect();
        let strata: Vec<u8> = (0..pairs.len()).map(|i| (i % 3) as u8).collect();
        let (q, summaries) = picked_competitions_by(&pairs, &strata);
        assert_eq!(q, picked_qvalues_by(&pairs, &strata));
        assert_eq!(summaries.len(), 3);
        for (key, summary) in &summaries {
            let own: Vec<Pair> = pairs
                .iter()
                .zip(&strata)
                .filter(|(_, k)| *k == key)
                .map(|(p, _)| *p)
                .collect();
            assert_eq!(*summary, picked_competition(&own).1);
            implied(&own, summary);
        }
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
