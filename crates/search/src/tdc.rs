use model::fdr::{ranked_q, Counts, Eval};
use model::stats::nan_low_f32;

#[derive(Debug, Clone, Copy)]
pub struct ScoredLabel {
    pub score: f32,
    pub is_decoy: bool,
}

fn ranked(items: &[ScoredLabel]) -> (Vec<usize>, Vec<f64>) {
    let n = items.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        let (sa, sb) = (nan_low_f32(items[a].score), nan_low_f32(items[b].score));
        sb.partial_cmp(&sa).unwrap_or(std::cmp::Ordering::Equal)
    });
    let tie = |x: f32, y: f32| (x.is_nan() && y.is_nan()) || x.to_bits() == y.to_bits();
    let q = ranked_q::<Counts>(
        n,
        |c, rank| c.add(items[order[rank]].is_decoy),
        |start, rank| tie(items[order[rank]].score, items[order[start]].score),
        Eval::PerRowGroupMax,
        Counts::ratio,
        1.0,
    );
    (order, q)
}

pub fn confident_target_indices(items: &[ScoredLabel], q_threshold: f64) -> Vec<usize> {
    let (order, q) = ranked(items);
    order
        .iter()
        .zip(q.iter())
        .filter(|(&i, &qi)| !items[i].is_decoy && qi <= q_threshold)
        .map(|(&i, _)| i)
        .collect()
}

pub fn qvalues(items: &[ScoredLabel]) -> Vec<f64> {
    let (order, q) = ranked(items);
    let mut out = vec![1.0_f64; items.len()];
    for (rank, &i) in order.iter().enumerate() {
        out[i] = q[rank];
    }
    out
}

/// The score that ranked the PSMs of a calibration step in target-decoy competition.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CalibrationScore {
    /// The search score the PSMs were ranked by.
    Search,
    /// The rich-ion LLR (`RichIonLLR`) of the same PSMs.
    RichIonLlr,
}

impl CalibrationScore {
    pub fn name(self) -> &'static str {
        match self {
            CalibrationScore::Search => "search score",
            CalibrationScore::RichIonLlr => "RichIonLLR",
        }
    }

    /// The note a calibration log line carries for this score: empty for the search score.
    pub fn log_note(self) -> &'static str {
        match self {
            CalibrationScore::Search => "",
            CalibrationScore::RichIonLlr => {
                ", ranked by RichIonLLR (the search score gave too few)"
            }
        }
    }
}

/// The confident targets (at q <= `q_threshold`) of the PSMs a calibration step learns from,
/// in the order of [`confident_target_indices`], and the score that ranked them.
///
/// `labels` ranks by the search score. When that gives fewer than `need` confident targets the
/// step cannot calibrate, so the same PSMs are ranked again by their rich-ion LLR,
/// `rich_ion_llr()` (one value per label, computed only then), and that ranking is kept if it
/// gives more. A search score that favours long peptides over fragment evidence (a scorer
/// trained on another instrument) can leave a run without a confident target where the
/// rich-ion LLR still separates targets from decoys.
pub fn calibration_targets(
    labels: &[ScoredLabel],
    rich_ion_llr: impl FnOnce() -> Vec<f32>,
    q_threshold: f64,
    need: usize,
) -> (Vec<usize>, CalibrationScore) {
    let by_search = confident_target_indices(labels, q_threshold);
    if by_search.len() >= need {
        return (by_search, CalibrationScore::Search);
    }
    let llr = rich_ion_llr();
    debug_assert_eq!(llr.len(), labels.len());
    let by_llr: Vec<ScoredLabel> = labels
        .iter()
        .zip(&llr)
        .map(|(l, &score)| ScoredLabel {
            score,
            is_decoy: l.is_decoy,
        })
        .collect();
    let by_llr = confident_target_indices(&by_llr, q_threshold);
    if by_llr.len() > by_search.len() {
        (by_llr, CalibrationScore::RichIonLlr)
    } else {
        (by_search, CalibrationScore::Search)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sl(score: f32, is_decoy: bool) -> ScoredLabel {
        ScoredLabel { score, is_decoy }
    }

    #[test]
    fn decoy_only_yields_nothing() {
        let items: Vec<_> = (0..50).map(|i| sl(20.0 - i as f32 * 0.1, true)).collect();
        assert!(confident_target_indices(&items, 0.01).is_empty());
    }

    #[test]
    fn confident_targets_pass_and_indices_are_targets() {
        let mut items: Vec<_> = (0..200)
            .map(|i| sl(30.0 - i as f32 * 0.05, false))
            .collect();
        items.push(sl(1.0, true));
        let conf = confident_target_indices(&items, 0.01);
        assert!(!conf.is_empty());
        assert!(conf.iter().all(|&i| !items[i].is_decoy));
    }

    #[test]
    fn calibration_keeps_the_search_score_while_it_gives_enough_targets() {
        let mut items: Vec<_> = (0..200)
            .map(|i| sl(30.0 - i as f32 * 0.05, false))
            .collect();
        items.push(sl(1.0, true));
        let (conf, used) = calibration_targets(
            &items,
            || panic!("the rich-ion LLR is not computed"),
            0.01,
            100,
        );
        assert_eq!(used, CalibrationScore::Search);
        assert_eq!(conf, confident_target_indices(&items, 0.01));
    }

    #[test]
    fn calibration_ranks_by_the_rich_ion_llr_when_the_search_score_finds_too_few_targets() {
        let items: Vec<_> = (0..300).map(|i| sl(5.0, i % 3 == 0)).collect();
        let llr = || {
            items
                .iter()
                .enumerate()
                .map(|(i, l)| if l.is_decoy { 0.0 } else { 10.0 + i as f32 })
                .collect()
        };
        let (conf, used) = calibration_targets(&items, llr, 0.01, 100);
        assert_eq!(used, CalibrationScore::RichIonLlr);
        assert_eq!(conf.len(), 200);
        assert!(conf.iter().all(|&i| !items[i].is_decoy));
    }

    #[test]
    fn calibration_keeps_the_search_score_when_the_rich_ion_llr_finds_no_more() {
        let items: Vec<_> = (0..100).map(|i| sl(5.0, i % 2 == 0)).collect();
        let (conf, used) = calibration_targets(&items, || vec![0.0; 100], 0.01, 10);
        assert_eq!(used, CalibrationScore::Search);
        assert!(conf.is_empty());
    }

    #[test]
    fn interleaved_low_confidence_yields_nothing() {
        let items: Vec<_> = (0..100).map(|i| sl(5.0, i % 2 == 0)).collect();
        assert!(confident_target_indices(&items, 0.01).is_empty());
    }
}
