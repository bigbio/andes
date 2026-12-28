//! The evidence a cross-link spectrum match is assembled from once its peptide pair is chosen:
//! the CSM of the best candidate pair of a spectrum, the rescores of each peptide on the
//! spectrum without the peaks the linker's stubs or the partner explain, and the fragment
//! evidence of the two peptides (`fragments`).

use model::peptide::Peptide;
use model::spectrum::Spectrum;
use model::tolerance::Tolerance;
use scoring_crate::psm::{psm_edge_score, score_psm, ScoredSpectrum};
use xl::crosslinker::{Crosslinker, ISOTOPE_SPACING, PROTON};
use xl::decoy::PairClass;
use xl::doublet::DoubletMass;

use super::fragments::{csm_frag_features, CsmFragFeatures};
use super::stub_mods::StubMods;
use super::{
    doublet_at, is_intra, link_sites_adjacent, orientation, pair_order, with_link_mass, Csm,
    PairCand, PairKey, PeptideHit, Rescores, ScoredPair, SpecCtx, XlCandidates, XlConfig,
};
use crate::engine::PreparedSearch;

/// The peptide pair of a candidate as its two bare sequences, sorted.
fn seq_pair(table: &XlCandidates, c: &PairCand) -> PairKey {
    let mut v = [
        table.peptides[c.a.pep as usize].bare(),
        table.peptides[c.b.pep as usize].bare(),
    ];
    v.sort();
    v
}

/// The CSM of the best of a spectrum's candidate pairs `combos` in `pair_order`, with the
/// peptide pairs of the best and the next-best candidate of other peptides and their pair
/// scores; `None` without candidates.
#[allow(clippy::too_many_arguments)]
pub(super) fn best_csm(
    ctx: &SpecCtx<'_>,
    combos: &[PairCand],
    spec: &Spectrum,
    prepared: &PreparedSearch<'_>,
    table: &XlCandidates,
    cfg: &XlConfig,
    mods: &StubMods,
    precursor_mass: f64,
    n_mass_pairs: usize,
    doublets: &[DoubletMass],
) -> Option<(Csm, Vec<ScoredPair>)> {
    let linker = &cfg.linker;
    let z = ctx.z;
    let (bi, c) = combos
        .iter()
        .enumerate()
        .max_by(|(_, x), (_, y)| pair_order(table, x, y))?;
    let best_seqs = seq_pair(table, c);
    let second = combos
        .iter()
        .enumerate()
        .filter(|(i, o)| *i != bi && seq_pair(table, o) != best_seqs)
        .map(|(_, o)| o)
        .max_by(|x, y| pair_order(table, x, y));
    let scored = |o: &PairCand| ScoredPair {
        key: seq_pair(table, o),
        score: o.score,
        class: PairClass::of(
            table.peptides[o.a.pep as usize].is_decoy_at(&o.a.site),
            table.peptides[o.b.pep as usize].is_decoy_at(&o.b.site),
        ),
    };
    let second_pair = second.map(|o| {
        let p = scored(o);
        (p.key, p.class)
    });
    let mut pairs = vec![scored(c)];
    pairs.extend(second.map(scored));
    let second = second.map(|o| o.score);
    let (alpha, beta) = if c.a.score >= c.b.score {
        (c.a, c.b)
    } else {
        (c.b, c.a)
    };
    let (alpha, beta) =
        orientation::capped_by_alternatives(alpha, beta, combos.iter().map(|o| (&o.a, &o.b)));
    let pa = &table.peptides[alpha.pep as usize];
    let pb = &table.peptides[beta.pep as usize];
    let theo =
        pa.peptide.mass() + pb.peptide.mass() + linker.intact + c.pair.iso as f64 * ISOTOPE_SPACING;
    let (rescores, frag) = csm_evidence(ctx, spec, prepared, table, &alpha, &beta, linker, mods);
    let csm = Csm {
        alpha,
        beta,
        pair_key: best_seqs,
        pair_score: c.score,
        second_pair_score: second,
        second_pair,
        kind: c.pair.kind,
        iso: c.pair.iso,
        class: PairClass::of(pa.is_decoy_at(&alpha.site), pb.is_decoy_at(&beta.site)),
        intra: is_intra(prepared, pa, &alpha.site, pb, &beta.site),
        homotypic: pa.bare() == pb.bare()
            || link_sites_adjacent(prepared, pa, &alpha.site, pb, &beta.site),
        precursor_err_ppm: (precursor_mass - theo) / theo * 1e6,
        b_stub_ions: c.pair.b_stub_ions,
        n_mass_pairs,
        alpha_doublet: doublet_at(doublets, pa.peptide.mass(), cfg),
        beta_doublet: doublet_at(doublets, pb.peptide.mass(), cfg),
        rescores,
        frag,
        charge: z,
    };
    Some((csm, pairs))
}

pub(super) fn hit_peptide(
    table: &XlCandidates,
    h: &PeptideHit,
    partner_mass: f64,
    linker: &Crosslinker,
    mods: &StubMods,
) -> Option<Peptide> {
    let p = &table.peptides[h.pep as usize];
    let delta = h.form.delta(linker, partner_mass)?;
    Some(with_link_mass(&p.peptide, h.site.pos, h.form, delta, mods))
}

pub(super) fn by_ions(p: &Peptide, max_z: u8) -> Vec<f64> {
    let total: f64 = p
        .residues
        .iter()
        .map(|aa| aa.mass + aa.mod_.map_or(0.0, |m| m.mass_delta))
        .sum();
    let mut out = Vec::new();
    let mut prefix = 0.0;
    for aa in &p.residues[..p.residues.len().saturating_sub(1)] {
        prefix += aa.mass + aa.mod_.map_or(0.0, |m| m.mass_delta);
        let b = prefix;
        let y = total - prefix + model::mass::H2O;
        for z in 1..=max_z.max(1) {
            let zf = z as f64;
            out.push(b / zf + PROTON);
            out.push(y / zf + PROTON);
        }
    }
    out
}

/// `spec` without the peaks within `tolerance` of one of `mzs`.
pub(super) fn without_peaks(spec: &Spectrum, mzs: &[f64], tolerance: Tolerance) -> Spectrum {
    let mut sorted = mzs.to_vec();
    sorted.sort_by(f64::total_cmp);
    let mut out = spec.clone();
    out.peaks.retain(|&(mz, _)| {
        let tol = tolerance.as_da(mz);
        let i = sorted.partition_point(|&m| m < mz - tol);
        !sorted.get(i).is_some_and(|&m| m <= mz + tol)
    });
    out
}

fn rescore(
    spec: &Spectrum,
    prepared: &PreparedSearch<'_>,
    z: u8,
    peptides: &[&Peptide],
) -> Vec<f32> {
    let ss = ScoredSpectrum::new(spec, prepared.scorer, z);
    peptides
        .iter()
        .map(|p| {
            score_psm(&ss, p, prepared.scorer, z, prepared.fragment_tolerance_da)
                + psm_edge_score(&ss, p, prepared.scorer, z) as f32
        })
        .collect()
}

/// The rescores and the fragment evidence of the CSM of `alpha` and `beta`, from the two
/// peptides with the link on them, built once; both default when a hit's link form has no mass
/// with its partner.
#[allow(clippy::too_many_arguments)]
fn csm_evidence(
    ctx: &SpecCtx<'_>,
    spec: &Spectrum,
    prepared: &PreparedSearch<'_>,
    table: &XlCandidates,
    alpha: &PeptideHit,
    beta: &PeptideHit,
    linker: &Crosslinker,
    mods: &StubMods,
) -> (Rescores, CsmFragFeatures) {
    let ma = table.index.mass(alpha.pep);
    let mb = table.index.mass(beta.pep);
    let (Some(pa), Some(pb)) = (
        hit_peptide(table, alpha, mb, linker, mods),
        hit_peptide(table, beta, ma, linker, mods),
    ) else {
        return Default::default();
    };
    let rescores = rescores(spec, prepared, ctx.z, linker, [ma, mb], [&pa, &pb]);
    let frag = csm_frag_features(&ctx.ss, ctx.scorer, ctx.z, (&pa, alpha), (&pb, beta));
    (rescores, frag)
}

/// The scores of the two linked peptides `pa` and `pb` (of bare masses `ma` and `mb`) on the
/// spectrum without the stub peaks of either, and each on the spectrum without the other's
/// b/y peaks, each peak matched within the fragment tolerance of the PIN features.
fn rescores(
    spec: &Spectrum,
    prepared: &PreparedSearch<'_>,
    z: u8,
    linker: &Crosslinker,
    [ma, mb]: [f64; 2],
    [pa, pb]: [&Peptide; 2],
) -> Rescores {
    let max_z = z.saturating_sub(1).max(1);
    let tol = prepared.scorer.feature_match_tolerance();
    let mut stubs = Vec::new();
    if let Some(c) = linker.cleavage.as_ref() {
        for m in [ma, mb] {
            for stub in c.stub_masses() {
                for q in 1..=max_z {
                    stubs.push((m + stub) / q as f64 + PROTON);
                }
            }
        }
    }
    let ns = rescore(&without_peaks(spec, &stubs, tol), prepared, z, &[pa, pb]);
    let frag_z = max_z.min(2);
    let da = rescore(
        &without_peaks(spec, &by_ions(pb, frag_z), tol),
        prepared,
        z,
        &[pa],
    );
    let db = rescore(
        &without_peaks(spec, &by_ions(pa, frag_z), tol),
        prepared,
        z,
        &[pb],
    );
    Rescores {
        alpha_no_stubs: ns[0],
        beta_no_stubs: ns[1],
        alpha_decoupled: da[0],
        beta_decoupled: db[0],
    }
}
