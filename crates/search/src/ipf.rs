//! Inference of peptidoforms for `--localize ipf`. The algorithm lives in onsite
//! (`onsite_core::ipf`); this module hands it andes peptides and modifications with the
//! masses the search used and maps its placements back to andes modifications.

use model::amino_acid::AminoAcid;
use model::mass::{H2O, PROTON};
use model::modification::{ModLocation, Modification};
use model::peptide::Peptide;
use onsite_core::ipf::{IpfMasses, IpfMod, IpfPeptide, IpfResidue, Placements};

pub use onsite_core::ipf::{
    evidence_posterior, localize, model_fdr, peak_tiers, placement_prior, pool_peak_groups,
    posterior, Evidence, FormSet, GroupCall, GroupMember, IonMatch, IonPepModel, Localization,
    Posterior, Tier, MAX_PLACEMENTS, MIN_PEAK_GROUP_SCANS, SEARCH_SCORE_WEIGHT, TIERS,
};

/// The IPF evidence of one PSM, its modifications named by andes [`Modification`]s.
pub type IpfEvidence = onsite_core::ipf::IpfEvidence<&'static Modification>;

fn is_movable(m: &Modification) -> bool {
    !m.fixed && m.location == ModLocation::Anywhere && m.annotated_site_mass.is_none()
}

/// The mass residue `a` has in every placement and the modification of its side chain. A fixed
/// terminal modification (a label on the peptide N-terminus) never moves and leaves the side
/// chain free, so it counts to the mass.
fn side_chain(a: &AminoAcid) -> (f64, Option<&'static Modification>) {
    let Some(m) = a.mod_ else {
        return (a.mass, None);
    };
    let single = [m];
    let parts: &[&'static Modification] = if m.parts.is_empty() {
        &single
    } else {
        &m.parts
    };
    let terminal = |p: &Modification| p.fixed && p.location != ModLocation::Anywhere;
    let fixed_da: f64 = parts
        .iter()
        .filter(|p| terminal(p))
        .map(|p| p.mass_delta)
        .sum();
    let mut side = parts.iter().copied().filter(|p| !terminal(p));
    match (side.next(), side.next()) {
        (Some(_), Some(_)) => (a.mass, Some(m)),
        (one, _) => (a.mass + fixed_da, one),
    }
}

/// A peptide's placements in onsite's terms, with the andes modification of each index.
struct Hypotheses {
    table: Vec<&'static Modification>,
    specs: Vec<IpfMod>,
    placements: Placements,
}

impl Hypotheses {
    /// The placements of `peptide`'s movable modifications. A modification moves to every free
    /// residue it applies to, and to every free residue a `declared` modification of the same
    /// name and mass applies to (that modification then sits there).
    fn new(peptide: &Peptide, declared: &[&'static Modification]) -> Self {
        let mut table: Vec<&'static Modification> = Vec::new();
        let mut index = |m: &'static Modification| -> u32 {
            match table.iter().position(|&t| std::ptr::eq(t, m)) {
                Some(k) => k as u32,
                None => {
                    table.push(m);
                    (table.len() - 1) as u32
                }
            }
        };
        let input = IpfPeptide {
            residues: peptide
                .residues
                .iter()
                .map(|a| {
                    let (mass, modification) = side_chain(a);
                    IpfResidue {
                        residue: a.residue,
                        mass,
                        modification: modification.map(&mut index),
                    }
                })
                .collect(),
        };
        let siblings: Vec<u32> = declared.iter().map(|&d| index(d)).collect();
        let specs: Vec<IpfMod> = table
            .iter()
            .map(|m| IpfMod {
                mass_delta: m.mass_delta,
                neutral_losses: m.neutral_losses.clone(),
                fixed: m.fixed,
                movable: is_movable(m),
            })
            .collect();
        let site_mod = |k: u32, i: usize| -> Option<u32> {
            let m = table[k as usize];
            let r = peptide.residues[i].residue;
            if m.applies_to(r, ModLocation::Anywhere) {
                return Some(k);
            }
            siblings.iter().copied().find(|&s| {
                let d = table[s as usize];
                is_movable(d)
                    && d.name == m.name
                    && (d.mass_delta - m.mass_delta).abs() < 1e-6
                    && d.applies_to(r, ModLocation::Anywhere)
            })
        };
        let placements = Placements::new(&input, &masses(&specs), site_mod);
        Hypotheses {
            table,
            specs,
            placements,
        }
    }

    /// Placement `form` as an andes peptide like `peptide`. A residue whose modification differs
    /// from `peptide`'s has its fixed terminal modification in its mass.
    fn peptide(&self, form: &IpfPeptide, peptide: &Peptide) -> Peptide {
        let residues = peptide
            .residues
            .iter()
            .zip(&form.residues)
            .map(|(a, r)| {
                let mut a = a.clone();
                let modification = r.modification.map(|k| self.table[k as usize]);
                let (mass, own) = side_chain(&a);
                if modification.map(std::ptr::from_ref) != own.map(std::ptr::from_ref) {
                    a.mass = mass;
                    a.mod_ = modification;
                }
                a
            })
            .collect();
        let mut p = Peptide::new(residues, peptide.pre, peptide.post);
        p.charge = peptide.charge;
        p
    }

    /// `e` with the search `score` of each placement and andes modifications.
    fn finish(
        &self,
        e: onsite_core::ipf::IpfEvidence<u32>,
        peptide: &Peptide,
        score: Option<&dyn Fn(&Peptide) -> f32>,
    ) -> IpfEvidence {
        let form_scores = score.map_or_else(Vec::new, |s| {
            self.placements
                .forms
                .iter()
                .map(|f| s(&self.peptide(f, peptide)))
                .collect()
        });
        onsite_core::ipf::IpfEvidence { form_scores, ..e }.map_mods(|k| self.table[k as usize])
    }
}

fn masses(specs: &[IpfMod]) -> IpfMasses<'_> {
    IpfMasses {
        modifications: specs,
        proton_da: PROTON,
        water_da: H2O,
    }
}

/// The IPF evidence of `peptide` at `precursor_charge` in one spectrum (`peaks` with their
/// intensity `tiers`, [`peak_tiers`]), with `score` giving each placement's search score
/// ([`onsite_core::ipf::psm_evidence`]). `None` when the peptide has one placement only.
pub fn psm_evidence(
    peaks: &[(f64, f32)],
    tiers: &[Tier],
    peptide: &Peptide,
    precursor_charge: u8,
    tol_da: impl Fn(f64) -> f64 + Copy,
    declared: &[&'static Modification],
    score: Option<&dyn Fn(&Peptide) -> f32>,
) -> Option<IpfEvidence> {
    let h = Hypotheses::new(peptide, declared);
    let e = onsite_core::ipf::psm_evidence(
        peaks,
        tiers,
        &h.placements,
        &masses(&h.specs),
        precursor_charge,
        tol_da,
    )?;
    Some(h.finish(e, peptide, score))
}

/// [`psm_evidence`] over a DIA peak group: `scans` are the MS2 scans of the PSM's isolation
/// window around its own scan, in retention-time order, with the PSM's scan at `centre`
/// ([`onsite_core::ipf::peak_group_evidence`]).
pub fn peak_group_evidence(
    scans: &[&[(f64, f32)]],
    centre: usize,
    peptide: &Peptide,
    precursor_charge: u8,
    tol_da: impl Fn(f64) -> f64 + Copy,
    declared: &[&'static Modification],
    score: Option<&dyn Fn(&Peptide) -> f32>,
) -> Option<IpfEvidence> {
    if scans.len() < MIN_PEAK_GROUP_SCANS || centre >= scans.len() {
        return None;
    }
    let h = Hypotheses::new(peptide, declared);
    let e = onsite_core::ipf::peak_group_evidence(
        scans,
        centre,
        &h.placements,
        &masses(&h.specs),
        precursor_charge,
        tol_da,
    )?;
    Some(h.finish(e, peptide, score))
}

#[cfg(test)]
#[path = "ipf/tests/adapter.rs"]
mod adapter_tests;
