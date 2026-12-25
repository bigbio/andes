//! What the candidates of one spectrum say together: the best and second-best scores, the Tailor
//! histogram, the retained scores and their entropy. Each PSM's features that depend on the other
//! candidates are set from it, so they can be set again once a spectrum's charges are merged.

use rustc_hash::FxHashMap;
use scoring_crate::psm::{
    candidate_rank_entropy, fuse_strong_score, listwise_score_gap, strong_score_calibrated_loo,
    StrongScoreInputs,
};

use super::RefTracker;
use crate::params::{ScoreMode, SearchParams};
use crate::psm::{tailor_denominator, PsmFeatures, TopNQueue};

/// The best and second-best raw scores among a spectrum's candidates; the second comes from a
/// peptidoform other than the best's, and an I/L twin of the best is the same peptidoform
/// ([`super::competitor_key`]).
pub(super) struct BestTwo {
    best_raw: i32,
    best_pep_key: u64,
    have_best: bool,
    second_raw: i32,
    second_pep_key: u64,
}

impl Default for BestTwo {
    fn default() -> Self {
        BestTwo {
            best_raw: i32::MIN,
            best_pep_key: 0,
            have_best: false,
            second_raw: i32::MIN,
            second_pep_key: 0,
        }
    }
}

impl BestTwo {
    /// Folds in raw score `s`; `key` (the candidate's competitor key) is computed only when `s`
    /// beats the second-best score.
    #[inline]
    pub(super) fn fold(&mut self, s: i32, key: impl FnOnce() -> u64) {
        if s > self.second_raw {
            let mkey = key();
            if self.have_best && mkey == self.best_pep_key {
                if s > self.best_raw {
                    self.best_raw = s;
                }
            } else if s > self.best_raw {
                self.second_raw = self.best_raw;
                self.second_pep_key = self.best_pep_key;
                self.best_raw = s;
                self.best_pep_key = mkey;
                self.have_best = true;
            } else {
                self.second_raw = s;
                self.second_pep_key = mkey;
            }
        }
    }

    /// Folds in the two best scores of another part of the spectrum's candidates.
    fn merge(&mut self, other: &BestTwo) {
        if other.have_best {
            self.fold(other.best_raw, || other.best_pep_key);
        }
        if other.second_raw > i32::MIN {
            self.fold(other.second_raw, || other.second_pep_key);
        }
    }

    /// The lead of the best score over the second; 0 without a second peptidoform.
    fn lead(&self) -> f32 {
        if self.second_raw > i32::MIN {
            (self.best_raw - self.second_raw) as f32
        } else {
            0.0
        }
    }
}

/// The values of a spectrum's candidate pool that a PSM's features are set from.
pub(super) struct PoolTerms {
    best_raw: i32,
    lead_raw: f32,
    best_retained: f32,
    lead_retained: f32,
    rank_entropy: f32,
    tailor_denom: f32,
}

impl PoolTerms {
    /// The terms of a pool: its two best raw scores, the histogram of its `tailor_total` raw
    /// scores, and the scores of the PSMs it retained, in any order.
    pub(super) fn new<S: std::hash::BuildHasher>(
        best_two: &BestTwo,
        tailor_hist: &std::collections::HashMap<i32, u32, S>,
        tailor_total: u32,
        mut retained: Vec<f32>,
    ) -> Self {
        retained.sort_by(|a, b| b.total_cmp(a));
        PoolTerms {
            best_raw: best_two.best_raw,
            lead_raw: best_two.lead(),
            best_retained: retained.first().copied().unwrap_or(f32::NEG_INFINITY),
            lead_retained: listwise_score_gap(&retained),
            rank_entropy: candidate_rank_entropy(&retained),
            tailor_denom: tailor_denominator(tailor_hist, tailor_total) as f32,
        }
    }

    /// Sets the features of a PSM of score `score` that depend on the other candidates, then the
    /// strong score fused from them. The two leads are the PSM's own: 0 for a PSM that another
    /// candidate outscores, whatever rank the strong score gives it.
    pub(super) fn apply(&self, features: &mut PsmFeatures, score: f32) {
        features.delta_raw_score = if score.round() as i32 >= self.best_raw {
            self.lead_raw
        } else {
            0.0
        };
        features.listwise_score_gap = self.retained_lead(score);
        features.candidate_rank_entropy = self.rank_entropy;
        features.tailor_score = score / self.tailor_denom;
        features.strong_score = self.strong_score(&RetainedPsm::new(features, score));
    }

    fn retained_lead(&self, score: f32) -> f32 {
        if score >= self.best_retained {
            self.lead_retained
        } else {
            0.0
        }
    }

    fn strong_score(&self, psm: &RetainedPsm) -> f32 {
        fuse_strong_score(&StrongScoreInputs {
            intensity_signal: psm.intensity_signal,
            chance_match_surprise: psm.chance_match_surprise,
            mass_competition_evidence: psm.mass_competition_evidence,
            candidate_rank_entropy: self.rank_entropy,
            listwise_score_gap: self.retained_lead(psm.score),
        })
    }
}

/// The raw score of a PSM a spectrum retained and the parts of its strong score that do not
/// depend on the other candidates.
struct RetainedPsm {
    score: f32,
    intensity_signal: f32,
    chance_match_surprise: f32,
    mass_competition_evidence: f32,
}

impl RetainedPsm {
    fn new(features: &PsmFeatures, score: f32) -> Self {
        RetainedPsm {
            score,
            intensity_signal: features.intensity_signal,
            chance_match_surprise: features.chance_match_surprise,
            mass_competition_evidence: features.mass_competition_evidence,
        }
    }
}

/// The candidate pool of one charge search of a spectrum without a recorded charge, kept until
/// the pools of all its charges are merged.
#[derive(Default)]
pub(super) struct ScorePool {
    best_two: BestTwo,
    ref_tracker: RefTracker,
    tailor_hist: FxHashMap<i32, u32>,
    tailor_total: u32,
    retained: Vec<RetainedPsm>,
}

impl ScorePool {
    /// The pool of a scored spectrum whose `queue` holds the retained PSMs with their features.
    pub(super) fn new(
        best_two: BestTwo,
        ref_tracker: RefTracker,
        tailor_hist: FxHashMap<i32, u32>,
        tailor_total: u32,
        queue: &TopNQueue,
    ) -> Self {
        ScorePool {
            best_two,
            ref_tracker,
            tailor_hist,
            tailor_total,
            retained: queue
                .iter_psms()
                .map(|p| RetainedPsm::new(&p.features, p.score))
                .collect(),
        }
    }

    /// Adds the candidates of another charge of the same spectrum.
    pub(super) fn merge(&mut self, other: ScorePool) {
        self.best_two.merge(&other.best_two);
        self.ref_tracker.merge(&other.ref_tracker);
        for (score, n) in other.tailor_hist {
            *self.tailor_hist.entry(score).or_insert(0) += n;
        }
        self.tailor_total += other.tailor_total;
        self.retained.extend(other.retained);
    }

    /// The best score of a Reference entry among the candidates, other than the peptidoform `key`.
    pub(super) fn best_reference_excluding(&self, key: u64) -> Option<i32> {
        self.ref_tracker.best_excluding(key)
    }

    /// Sets the features of a spectrum's PSMs that depend on its other candidates from this pool,
    /// ranks the PSMs again under the strong score and keeps the best `--top-n` of them. With
    /// fewer than two pooled PSMs the calibrated strong score of the charge search is kept.
    pub(super) fn settle(&self, queue: &mut TopNQueue, params: &SearchParams) {
        let terms = PoolTerms::new(
            &self.best_two,
            &self.tailor_hist,
            self.tailor_total,
            self.retained.iter().map(|p| p.score).collect(),
        );
        let strong: Vec<f32> = self
            .retained
            .iter()
            .map(|p| terms.strong_score(p))
            .collect();
        queue.update_in_place(|psm| {
            terms.apply(&mut psm.features, psm.score);
            if strong.len() > 1 {
                psm.features.strong_score_cal =
                    strong_score_calibrated_loo(&strong, psm.features.strong_score);
            }
        });
        if params.score_mode == ScoreMode::Strong {
            queue.reorder_by_strong_score();
        }
        queue.trim_to_capacity(params.top_n_psms_per_spectrum);
    }
}

#[cfg(test)]
#[path = "tests/pool.rs"]
mod tests;
