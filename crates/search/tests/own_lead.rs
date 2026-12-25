//! `DeltaRankScore`, `ListwiseScoreGap` and the strong score of a PSM hold that PSM's own lead
//! over the spectrum's other candidates: a PSM another candidate outscores has no lead, whatever
//! its rank, and a spectrum without a recorded charge is measured over every searched charge.
mod common;
use common::*;

use model::{Spectrum, Tolerance};
use scoring_crate::psm::{fuse_strong_score, StrongScoreInputs};
use search::params::{ScoreMode, FRAGMENT_INDEX_TOP_K};
use search::psm::PsmMatch;
use search::{PreparedSearch, SearchIndex, SearchParams};

const ALL: u32 = 1000;

fn search(
    spectra: &[Spectrum],
    idx: &SearchIndex,
    mode: ScoreMode,
    top_n: u32,
) -> Vec<Vec<PsmMatch>> {
    let scorer = ion_trap_scorer();
    let mut params = SearchParams::default_tryptic(aa_set());
    params.precursor_tolerance =
        model::tolerance::PrecursorTolerance::symmetric(Tolerance::Ppm(20.0));
    params.charge_range = 1..=4;
    params.fragment_index_top_k = FRAGMENT_INDEX_TOP_K;
    params.top_n_psms_per_spectrum = top_n;
    params.score_mode = mode;
    let prepared =
        PreparedSearch::prepare_in_memory(idx, &params, &scorer, FRAGMENT_TOLERANCE_DA, "XXX")
            .expect("build the in-memory candidate index");
    prepared
        .run_chunk(spectra, 0)
        .into_iter()
        .map(|q| q.into_rank_sorted_vec())
        .collect()
}

fn without_charge(mut spectra: Vec<Spectrum>) -> Vec<Spectrum> {
    for s in &mut spectra {
        s.precursor_charge = None;
    }
    spectra
}

fn strong_of(p: &PsmMatch) -> f32 {
    fuse_strong_score(&StrongScoreInputs {
        intensity_signal: p.features.intensity_signal,
        chance_match_surprise: p.features.chance_match_surprise,
        mass_competition_evidence: p.features.mass_competition_evidence,
        candidate_rank_entropy: p.features.candidate_rank_entropy,
        listwise_score_gap: p.features.listwise_score_gap,
    })
}

/// Checks every PSM of the spectra (each with all its candidates kept) against the lead computed
/// from the listed scores; returns how many PSMs trail another one and how many first-ranked PSMs
/// do.
fn check_leads(spectra: &[Vec<PsmMatch>]) -> (usize, usize) {
    let (mut trailing, mut trailing_first) = (0, 0);
    for psms in spectra.iter().filter(|p| p.len() > 1) {
        for (i, p) in psms.iter().enumerate() {
            let rival = psms
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, o)| o.score)
                .fold(f32::MIN, f32::max);
            assert_eq!(
                p.features.listwise_score_gap,
                (p.score - rival).max(0.0),
                "ListwiseScoreGap of rank {} (score {}, best other {rival})",
                i + 1,
                p.score
            );
            if p.score.round() <= rival.round() {
                trailing += 1;
                trailing_first += usize::from(i == 0);
                assert_eq!(
                    p.features.delta_raw_score,
                    0.0,
                    "DeltaRankScore of rank {} (score {}, best other {rival})",
                    i + 1,
                    p.score
                );
            }
            assert_eq!(
                p.features.strong_score,
                strong_of(p),
                "RawScore is fused from the PSM's own features"
            );
        }
    }
    (trailing, trailing_first)
}

#[test]
fn a_runner_up_does_not_inherit_the_lead_of_the_best_match() {
    let (spectra, idx) = bsa_inputs();
    let (trailing, _) = check_leads(&search(&spectra, &idx, ScoreMode::Rank, ALL));
    assert!(trailing > 100, "only {trailing} runner-ups checked");
}

#[test]
fn a_match_ranked_first_by_the_strong_score_keeps_only_its_own_lead() {
    let (spectra, idx) = bsa_inputs();
    let (_, trailing_first) = check_leads(&search(&spectra, &idx, ScoreMode::Strong, ALL));
    assert!(
        trailing_first > 0,
        "no spectrum whose strong score ranks a lower rank score first"
    );
}

#[test]
fn a_charge_less_spectrum_measures_the_lead_over_every_searched_charge() {
    let (spectra, idx) = bsa_inputs();
    let spectra = without_charge(spectra);
    for mode in [ScoreMode::Rank, ScoreMode::Strong] {
        let found = search(&spectra, &idx, mode, ALL);
        let mixed = found
            .iter()
            .filter(|p| p.iter().any(|q| q.charge_used != p[0].charge_used))
            .count();
        assert!(mixed >= 10, "only {mixed} spectra matched at two charges");
        check_leads(&found);
    }
}

#[test]
fn keeping_fewer_psms_of_a_charge_less_spectrum_keeps_the_best_of_all_charges() {
    let (spectra, idx) = bsa_inputs();
    let spectra = without_charge(spectra);
    let all = search(&spectra, &idx, ScoreMode::Strong, 24);
    let one = search(&spectra, &idx, ScoreMode::Strong, 1);
    let key = |p: &PsmMatch| {
        (
            p.tie_key,
            p.charge_used,
            p.rank_score.to_bits(),
            p.features.delta_raw_score.to_bits(),
            p.features.listwise_score_gap.to_bits(),
            p.features.strong_score_cal.to_bits(),
        )
    };
    let mut compared = 0;
    for (a, o) in all.iter().zip(&one) {
        assert_eq!(a.first().map(key), o.first().map(key));
        compared += usize::from(a.len() > 1);
    }
    assert!(compared >= 10, "only {compared} spectra with a choice");
}
