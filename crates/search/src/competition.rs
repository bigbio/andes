//! Per-spectrum competition between reference, variant, PTM and open-mass explanations.
//!
//! The search keeps several candidate explanations per spectrum. This module turns their
//! raw scores into one softmax posterior each and records how far the best explanation of a
//! class is ahead of the best explanation outside that class. The result is folded into the
//! strong score, so a variant or open-shift claim has to survive the reference/PTM
//! alternatives inside the model rather than in a post-hoc filter.

use std::collections::HashMap;
use std::hash::{Hash, Hasher};

use model::EntryKind;
use scoring_crate::psm::{fuse_strong_score, StrongScoreInputs};

use crate::candidates::Candidate;
use crate::index::SearchIndex;
use crate::psm::{PsmMatch, TopNQueue};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EvidenceClass {
    Reference,
    Variant,
    Isoform,
    Chain,
    Ptm,
    OpenShift,
    Decoy,
}

impl EvidenceClass {
    pub fn index(self) -> u8 {
        match self {
            Self::Reference => 0,
            Self::Variant => 1,
            Self::Isoform => 2,
            Self::Chain => 3,
            Self::Ptm => 4,
            Self::OpenShift => 5,
            Self::Decoy => 6,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Reference => "reference",
            Self::Variant => "variant",
            Self::Isoform => "isoform",
            Self::Chain => "chain",
            Self::Ptm => "ptm",
            Self::OpenShift => "open_shift",
            Self::Decoy => "decoy",
        }
    }
}

/// One explanation of a spectrum, after candidate retrieval and scoring.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Competitor {
    pub key: u64,
    pub class: EvidenceClass,
    pub score: f32,
}

/// The competition outcome for one explanation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PsmCompetition {
    pub class: EvidenceClass,
    pub posterior: f32,
    /// Posterior minus the best posterior of a different class.
    pub class_margin: f32,
    /// Log-odds of this explanation against all other explanations.
    pub evidence: f32,
}

/// Softmax over all explanations of one spectrum, then a class-specific margin.
pub fn compete(competitors: &[Competitor]) -> HashMap<u64, PsmCompetition> {
    let mut out = HashMap::new();
    let Some(max) = competitors
        .iter()
        .map(|c| c.score)
        .filter(|s| s.is_finite())
        .max_by(f32::total_cmp)
    else {
        return out;
    };
    let weights: Vec<f64> = competitors
        .iter()
        .map(|c| {
            if c.score.is_finite() {
                f64::from(c.score - max).exp()
            } else {
                0.0
            }
        })
        .collect();
    let total: f64 = weights.iter().sum();
    if total <= 0.0 {
        return out;
    }
    let posteriors: Vec<f32> = weights.iter().map(|w| (w / total) as f32).collect();
    for (i, competitor) in competitors.iter().enumerate() {
        let mut other = 0.0_f32;
        let mut has_other = false;
        for (j, candidate) in competitors.iter().enumerate() {
            if j == i || candidate.class == competitor.class {
                continue;
            }
            has_other = true;
            other = other.max(posteriors[j]);
        }
        let posterior = posteriors[i];
        let odds = f64::from(posterior) / (1.0 - f64::from(posterior)).max(f64::MIN_POSITIVE);
        out.insert(
            competitor.key,
            PsmCompetition {
                class: competitor.class,
                posterior,
                class_margin: if has_other { posterior - other } else { 0.0 },
                evidence: odds.ln() as f32,
            },
        );
    }
    out
}

/// Apply one spectrum's competition to every retained PSM and fold the class margin into
/// the strong score. Call this after the final feature/open-shift pass and before the
/// strong-score calibration.
pub fn apply(queue: &mut TopNQueue, candidates: &[Candidate], index: &SearchIndex) {
    let competitors: Vec<Competitor> = queue
        .iter_psms()
        .map(|psm| {
            let candidate = &candidates[psm.primary_candidate_idx() as usize];
            let protein = &index.db.proteins[candidate.protein_index];
            let has_modification = psm.features.num_mods > 0
                || candidate
                    .peptide
                    .residues
                    .iter()
                    .any(|residue| residue.mod_.is_some());
            let open_shift = psm.features.open_used_shift || psm.features.open_delta != 0.0;
            Competitor {
                key: psm_key(psm),
                class: evidence_class(
                    candidate.is_decoy,
                    open_shift,
                    protein.entry_kind(),
                    has_modification,
                ),
                score: psm.score,
            }
        })
        .collect();
    let outcomes = compete(&competitors);
    queue.update_in_place(|psm| {
        let Some(outcome) = outcomes.get(&psm_key(psm)) else {
            return;
        };
        psm.features.competition_class = outcome.class.index();
        psm.features.competition_posterior = outcome.posterior;
        psm.features.competition_class_margin = outcome.class_margin;
        psm.features.competition_evidence = outcome.evidence;
        psm.features.strong_score = fuse_strong_score(&StrongScoreInputs {
            intensity_signal: psm.features.intensity_signal,
            chance_match_surprise: psm.features.chance_match_surprise,
            mass_competition_evidence: psm.features.mass_competition_evidence,
            candidate_rank_entropy: psm.features.candidate_rank_entropy,
            listwise_score_gap: psm.features.listwise_score_gap,
            competition_margin: psm.features.competition_class_margin,
        });
    });
}

fn psm_key(psm: &PsmMatch) -> u64 {
    let mut hasher = rustc_hash::FxHasher::default();
    psm.tie_key.hash(&mut hasher);
    psm.charge_used.hash(&mut hasher);
    psm.isotope_offset.hash(&mut hasher);
    psm.score.to_bits().hash(&mut hasher);
    psm.features.open_site.hash(&mut hasher);
    psm.features.open_delta.to_bits().hash(&mut hasher);
    hasher.finish()
}

/// Classify a candidate explanation. Decoy and open-shift take precedence because they
/// are properties of the match rather than of the underlying protein entry.
pub fn evidence_class(
    is_decoy: bool,
    open_shift: bool,
    kind: EntryKind,
    has_modification: bool,
) -> EvidenceClass {
    if is_decoy {
        EvidenceClass::Decoy
    } else if open_shift {
        EvidenceClass::OpenShift
    } else {
        match kind {
            EntryKind::Variant => EvidenceClass::Variant,
            EntryKind::Isoform => EvidenceClass::Isoform,
            EntryKind::Chain => EvidenceClass::Chain,
            EntryKind::Reference if has_modification => EvidenceClass::Ptm,
            EntryKind::Reference => EvidenceClass::Reference,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(key: u64, class: EvidenceClass, score: f32) -> Competitor {
        Competitor { key, class, score }
    }

    #[test]
    fn variant_must_beat_reference_inside_the_same_softmax() {
        let out = compete(&[
            c(1, EvidenceClass::Reference, 10.0),
            c(2, EvidenceClass::Variant, 15.0),
        ]);
        let reference = out.get(&1).expect("reference");
        let variant = out.get(&2).expect("variant");
        assert!(variant.posterior > reference.posterior);
        assert!(variant.class_margin > 0.0);
        assert!(reference.class_margin < 0.0);
        assert!(variant.evidence > 0.0);
    }

    #[test]
    fn ptm_and_open_shift_compete_as_their_own_classes() {
        let out = compete(&[
            c(1, EvidenceClass::Reference, 12.0),
            c(2, EvidenceClass::Ptm, 11.0),
            c(3, EvidenceClass::OpenShift, 20.0),
        ]);
        assert_eq!(out.get(&3).expect("open").class, EvidenceClass::OpenShift);
        assert!(out.get(&3).expect("open").class_margin > 0.0);
        assert!(out.get(&1).expect("reference").class_margin < 0.0);
    }

    #[test]
    fn decoy_competition_can_win() {
        let out = compete(&[
            c(1, EvidenceClass::Variant, 5.0),
            c(2, EvidenceClass::Decoy, 25.0),
        ]);
        assert!(out.get(&2).expect("decoy").posterior > 0.99);
        assert!(out.get(&1).expect("variant").class_margin < 0.0);
    }

    #[test]
    fn a_single_class_has_no_cross_class_margin() {
        let out = compete(&[
            c(1, EvidenceClass::Reference, 10.0),
            c(2, EvidenceClass::Reference, 5.0),
        ]);
        assert_eq!(out.get(&1).expect("first").class_margin, 0.0);
        assert_eq!(out.get(&2).expect("second").class_margin, 0.0);
    }

    #[test]
    fn class_precedence_is_decoy_open_variant_ptm_reference() {
        assert_eq!(
            evidence_class(true, true, EntryKind::Variant, true),
            EvidenceClass::Decoy
        );
        assert_eq!(
            evidence_class(false, true, EntryKind::Variant, true),
            EvidenceClass::OpenShift
        );
        assert_eq!(
            evidence_class(false, false, EntryKind::Variant, true),
            EvidenceClass::Variant
        );
        assert_eq!(
            evidence_class(false, false, EntryKind::Reference, true),
            EvidenceClass::Ptm
        );
        assert_eq!(
            evidence_class(false, false, EntryKind::Reference, false),
            EvidenceClass::Reference
        );
    }
}
