//! The post-feature competition pass: one per-spectrum softmax over every retained
//! explanation, followed by strong-score recalibration. The caller trims to top-N after
//! this, so the softmax still sees the widened pool.

use scoring_crate::psm::{strong_score_calibrated, OnlineStats};

use crate::candidates::Candidate;
use crate::competition;
use crate::index::SearchIndex;
use crate::psm::TopNQueue;

pub(crate) fn apply(
    queue: &mut TopNQueue,
    candidates: &[Candidate],
    index: &SearchIndex,
    strong_null_stats: &OnlineStats,
) {
    competition::apply(queue, candidates, index);
    let retained: Vec<f32> = queue
        .iter_psms()
        .map(|psm| psm.features.strong_score)
        .collect();
    queue.fill_post_topn(|psm| {
        psm.features.strong_score_cal =
            strong_score_calibrated(psm.features.strong_score, &retained, strong_null_stats);
    });
}
