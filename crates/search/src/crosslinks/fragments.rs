//! The fragment evidence of the two peptides of a cross-link spectrum match, for the cross-link
//! PIN: how much of each linked peptide's b/y ladder, of its fragments that carry the link and
//! of the spectrum's ion current its fragments explain, and how much of that the two share.
//! Rescoring reads it; the CSM score does not.

use model::peptide::Peptide;
use model::tolerance::Tolerance;
use scoring_crate::features::sites::ion_is_shifted;
use scoring_crate::psm::ions::{predict_by_ions_with_losses, IonKind};
use scoring_crate::psm::{
    fragment_ambiguity, theoretical_fragment_ions, FragmentIon, PredictedIon, RankScorer,
    ScoredSpectrum,
};
use xl::crosslinker::LinkForm;

use super::PeptideHit;
use crate::engine::{longest_run, main_ion_matches, top7_ppm_error_stats, TOP_PPM_IONS};

/// Parts per million in one.
const PPM: f64 = 1e6;

/// The fragment evidence of one peptide of a CSM, with the link on it.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PeptideFragFeatures {
    /// Backbone positions matched by a b or a y ion (any charge, any loss), per residue.
    pub matched: f32,
    /// The share of the positions whose fragment carries the link that are matched.
    pub linked: f32,
    /// The intensity of the peaks its fragments match, each peak once, over the spectrum's.
    pub ion_current: f32,
    /// The longest run of matched b or of matched y positions, per residue.
    pub ladder: f32,
    /// The mean over matched ions of `1 / (1 + n)`, `n` the other theoretical fragments of
    /// this peptide and all of its partner's within tolerance of the matched peak.
    pub unique: f32,
    /// The mean intensity rank of the matched peaks; without a match, one past the spectrum's
    /// lowest rank (the number of ranked peaks, those kept after filtering, + 1).
    pub mean_rank: f32,
    /// The mean absolute ppm error of the most intense matched ions; without a match,
    /// `max_ppm`.
    pub abs_ppm: f32,
    /// The mean signed ppm error of the most intense matched ions; `None` without a match.
    pub rel_ppm: Option<f32>,
    /// The largest ppm error a matched ion of this peptide can have: the match tolerance in
    /// ppm, or a Da tolerance at the lowest m/z of its predicted ions.
    pub max_ppm: f32,
}

/// The fragment evidence of a CSM: each peptide's, and that of the peaks of the pair.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct CsmFragFeatures {
    pub alpha: PeptideFragFeatures,
    pub beta: PeptideFragFeatures,
    /// The intensity of the peaks either peptide matches, each once, over the spectrum's.
    pub pair_ion_current: f32,
    /// The intensity of the peaks both peptides match over that of the peaks either matches;
    /// 0 when neither matches one.
    pub shared_ion_current: f32,
}

/// The tolerance a fragment matches within: `value` ppm or Da.
#[derive(Debug, Clone, Copy)]
struct MatchTol {
    value: f64,
    is_ppm: bool,
}

impl MatchTol {
    fn of(t: Tolerance) -> Self {
        MatchTol {
            value: t.raw_value(),
            is_ppm: matches!(t, Tolerance::Ppm(_)),
        }
    }

    fn da_at(self, mz: f64) -> f64 {
        if self.is_ppm {
            mz * self.value / PPM
        } else {
            self.value
        }
    }

    /// The largest ppm error an ion of `ions` can match with: a ppm tolerance itself, a Da
    /// tolerance at the lowest m/z of `ions`; 0 without ions.
    fn max_ppm_over(self, ions: &[PredictedIon]) -> f32 {
        if self.is_ppm {
            return self.value as f32;
        }
        let lowest = ions.iter().map(|p| p.mz).fold(f64::INFINITY, f64::min);
        if lowest.is_finite() && lowest > 0.0 {
            (self.value / lowest * PPM) as f32
        } else {
            0.0
        }
    }
}

/// The b/y ions of `p`, a peptide with the link on residue `site` in `form`, from a precursor
/// of charge `z`, with the modification losses when `losses`. A fragment without the link is
/// predicted at 1+, as the linear features predict every fragment. A fragment with the intact
/// link carries the partner peptide and the linker, mostly above 1 kDa, so it is predicted at
/// every charge from 1 to `z - 1`, the charges the cleavage stubs are looked for at. A fragment
/// with a cleaved stub carries only the stub and stays at 1+.
fn xl_ions(p: &Peptide, site: usize, form: LinkForm, z: u8, losses: bool) -> Vec<PredictedIon> {
    let max_z = match form {
        LinkForm::Intact => z.saturating_sub(1).max(1),
        LinkForm::Stub(_) => 1,
    };
    let n = p.length() as u32;
    let link = site as u32 + 1;
    let mut ions = predict_by_ions_with_losses(p, 1..=max_z, losses);
    ions.retain(|i| i.charge == 1 || ion_is_shifted(i.kind, i.position, link, n));
    ions
}

/// The fragment evidence of one peptide of `n` residues, linked at residue `site`, from its
/// predicted `ions` and their theoretical fragments with losses `own`; `partner` holds the
/// other peptide's. Also returns the peaks its ions match, as (m/z bits, intensity), sorted and
/// each once: the two peptides are matched against the same spectrum, so a peak both match has
/// the same bits in both.
fn peptide_features(
    ss: &ScoredSpectrum<'_>,
    ions: &[PredictedIon],
    n: usize,
    site: usize,
    tol: MatchTol,
    own: &[(f64, FragmentIon)],
    partner: &[(f64, FragmentIon)],
) -> (PeptideFragFeatures, Vec<(u64, f32)>) {
    let max_ppm = tol.max_ppm_over(ions);
    let no_match = PeptideFragFeatures {
        mean_rank: ss.peak_count_after_filtering() as f32 + 1.0,
        abs_ppm: max_ppm,
        max_ppm,
        ..Default::default()
    };
    if n < 2 {
        return (no_match, Vec::new());
    }
    let mut m = main_ion_matches(ss, ions, n, tol.value, tol.is_ppm);
    if m.matched_ions.is_empty() {
        return (no_match, Vec::new());
    }
    let (nu, link) = (n as u32, site as u32 + 1);
    let (mut matched, mut linked_matched, mut linked) = (0usize, 0usize, 0usize);
    for (kind, hits) in [(IonKind::B, &m.b_matched), (IonKind::Y, &m.y_matched)] {
        for (k, &hit) in hits.iter().enumerate() {
            let carries_link = ion_is_shifted(kind, k as u32 + 1, link, nu);
            matched += usize::from(hit);
            linked_matched += usize::from(hit && carries_link);
            linked += usize::from(carries_link);
        }
    }
    let ambiguity = |obs: f64, ion: FragmentIon| {
        let tol_da = tol.da_at(obs);
        fragment_ambiguity(own, obs, tol.value, tol.is_ppm, ion)
            + partner
                .iter()
                .filter(|(t, _)| (t - obs).abs() <= tol_da)
                .count()
    };
    let n_ions = m.matched_ions.len() as f64;
    let unique: f64 = m
        .matched_ions
        .iter()
        .map(|&(_, obs, _, _, ion)| 1.0 / (1.0 + ambiguity(obs, ion) as f64))
        .sum::<f64>()
        / n_ions;
    let mean_rank = m.matched_ion_ranks.iter().map(|&r| r as f32).sum::<f32>()
        / m.matched_ion_ranks.len() as f32;
    let mut peaks: Vec<(u64, f32)> = m
        .matched_ions
        .iter()
        .map(|&(intensity, obs, _, _, _)| (obs.to_bits(), intensity))
        .collect();
    peaks.sort_unstable_by_key(|p| p.0);
    peaks.dedup_by_key(|p| p.0);
    m.matched_ions.sort_by(|a, b| b.0.total_cmp(&a.0));
    let top = &m.matched_ions[..m.matched_ions.len().min(TOP_PPM_IONS)];
    let ((abs_ppm, _), (rel_ppm, _)) = top7_ppm_error_stats(top);
    let ladder = longest_run(&m.b_matched).max(longest_run(&m.y_matched));
    let features = PeptideFragFeatures {
        matched: matched as f32 / n as f32,
        linked: ratio(linked_matched as f64, linked as f64),
        ion_current: ratio(intensity(&peaks), ss.total_intensity()),
        ladder: ladder as f32 / n as f32,
        unique: unique as f32,
        mean_rank,
        abs_ppm,
        rel_ppm: Some(rel_ppm),
        max_ppm,
    };
    (features, peaks)
}

/// `num / den`, 0 when `den` is not positive.
fn ratio(num: f64, den: f64) -> f32 {
    if den > 0.0 {
        (num / den) as f32
    } else {
        0.0
    }
}

fn intensity(peaks: &[(u64, f32)]) -> f64 {
    peaks.iter().map(|p| f64::from(p.1)).sum()
}

/// The intensity of the peaks in `a` or `b`, each once, and of those in both; both sorted by
/// m/z bits and each peak once.
fn union_and_shared(a: &[(u64, f32)], b: &[(u64, f32)]) -> (f64, f64) {
    let (mut i, mut j) = (0, 0);
    let (mut union, mut shared) = (0.0, 0.0);
    while i < a.len() && j < b.len() {
        match a[i].0.cmp(&b[j].0) {
            std::cmp::Ordering::Less => {
                union += f64::from(a[i].1);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                union += f64::from(b[j].1);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                union += f64::from(a[i].1);
                shared += f64::from(a[i].1);
                i += 1;
                j += 1;
            }
        }
    }
    union += intensity(&a[i..]) + intensity(&b[j..]);
    (union, shared)
}

/// The fragment evidence of the CSM of `alpha` and `beta` on `ss`, a spectrum scored at the
/// precursor charge `z`; `pa` and `pb` are the two peptides with the link on them. The match
/// tolerance and the modification losses are the linear PIN features'.
pub(super) fn csm_frag_features(
    ss: &ScoredSpectrum<'_>,
    scorer: &RankScorer,
    z: u8,
    (pa, alpha): (&Peptide, &PeptideHit),
    (pb, beta): (&Peptide, &PeptideHit),
) -> CsmFragFeatures {
    let losses = scorer
        .param()
        .data_type
        .activation
        .predicts_neutral_losses();
    let tol = MatchTol::of(scorer.pin_match_tolerance());
    let ions_a = xl_ions(pa, alpha.site.pos, alpha.form, z, losses);
    let ions_b = xl_ions(pb, beta.site.pos, beta.form, z, losses);
    let theo_a = theoretical_fragment_ions(&ions_a);
    let theo_b = theoretical_fragment_ions(&ions_b);
    let (fa, peaks_a) = peptide_features(
        ss,
        &ions_a,
        pa.length(),
        alpha.site.pos,
        tol,
        &theo_a,
        &theo_b,
    );
    let (fb, peaks_b) = peptide_features(
        ss,
        &ions_b,
        pb.length(),
        beta.site.pos,
        tol,
        &theo_b,
        &theo_a,
    );
    let (union, shared) = union_and_shared(&peaks_a, &peaks_b);
    CsmFragFeatures {
        alpha: fa,
        beta: fb,
        pair_ion_current: ratio(union, ss.total_intensity()),
        shared_ion_current: ratio(shared, union),
    }
}

#[cfg(test)]
#[path = "tests/fragments.rs"]
mod tests;
