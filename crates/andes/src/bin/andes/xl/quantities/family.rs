//! The labelled reagent family of a cross-link quantification: the forms of one reagent that
//! label the channels of a cross-link (`DSS` and `DSS-d4`), the channel each searched linker
//! is, the monolinks of every form, and the ions of a peptide pair in each channel.
//!
//! A match is quantified in its linker's channel only when it is the plain cross-link of that
//! channel (`species`): a pair that also carries a monolink of its own reagent is a
//! multi-unit species, and one that carries a monolink of another form is a mixed-channel
//! species; neither is one of the channels' ions, so both are dropped and counted.

use model::mass::PROTON;
use model::modification::Modification;
use model::peptide::Peptide;
use model::Tolerance;
use quant::label::{ChannelEnvelope, SPAN_ISOTOPES};
use search::crosslinks::{Csm, XlCandidates};
use xl::crosslinker::{label_families, Crosslinker};

use super::library::{pair_formula, traced_envelope, ChannelIon};
use super::{DEFAULT_TOL_PPM, ENVELOPE_ISOTOPES};
use crate::cli::Cli;
use crate::xl::fdr::XlRun;
use crate::xl::label_atoms;

/// The labelled reagent family whose forms are the channels of every quantified cross-link.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Family {
    pub(crate) name: String,
    /// Channel of each searched linker, by index in `Search::linkers`.
    pub(crate) channel_of_linker: Vec<usize>,
    /// Reagent name per channel, lightest first.
    pub(crate) labels: Vec<String>,
    pub(crate) members: Vec<Crosslinker>,
    /// Monolinks of every member: (name, accession, channel).
    pub(crate) monolinks: Vec<(String, Option<String>, usize)>,
    /// Monolinks of the bundled forms of the reagent that were not searched, which are no
    /// channel: (name, accession).
    pub(crate) unsearched: Vec<(String, Option<String>)>,
    /// `--label-2h-enrichment-chemical`: the 2H enrichment of a deuterated reagent, per atom.
    pub(crate) p_2h: f64,
    /// `--label-heavy-enrichment`: the 13C and 15N enrichment of a heavy reagent, per atom.
    pub(crate) p_heavy: f64,
    /// `--lfq-tol` in ppm.
    pub(crate) tol_ppm: f64,
}

/// What a match is as an ion of its channel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Species {
    /// The cross-link of the channel, without a monolink of the family.
    Plain,
    /// The cross-link with a monolink of its own reagent: more than one reagent unit.
    MultiUnit,
    /// The cross-link with a monolink of another form of the family: of no one channel.
    MixedChannel,
}

impl Family {
    /// The family of the searched `linkers`, or `None` without one (label-free). An error
    /// where the linkers or the flags cannot be quantified as the channels of one family: a
    /// second family, a linker that is no form of it, `--mbr`, or an `--lfq-tol` in Da.
    pub(crate) fn of(linkers: &[XlRun], cli: &Cli) -> Result<Option<Family>, String> {
        let declared: Vec<Crosslinker> = linkers.iter().map(|r| r.linker.clone()).collect();
        let families = label_families(&declared);
        let Some(family) = families.first() else {
            return Ok(None);
        };
        if families.len() > 1 {
            return Err(format!(
                "--xl --lfq: {} labelled reagent families among the linkers; labelled \
                 quantification takes the forms of one reagent alone",
                families.len()
            ));
        }
        let mut channel_of_linker = Vec::with_capacity(declared.len());
        for (i, linker) in declared.iter().enumerate() {
            let Some(c) = family.members.iter().position(|&m| m == i) else {
                return Err(format!(
                    "--xl --lfq: {} is not a form of {}, whose forms are quantified as \
                     labelled channels",
                    linker.name, family.name
                ));
            };
            channel_of_linker.push(c);
        }
        if cli.mbr {
            return Err(format!(
                "--xl --lfq --mbr: match between runs is not supported for the labelled \
                 reagent family {}",
                family.name
            ));
        }
        let tol_ppm = match cli.lfq_tol {
            None => DEFAULT_TOL_PPM,
            Some(Tolerance::Ppm(v)) => v,
            Some(Tolerance::Da(_)) => {
                return Err(
                    "--xl --lfq: labelled cross-link quantification needs --lfq-tol in ppm".into(),
                )
            }
        };
        let members: Vec<Crosslinker> = family
            .members
            .iter()
            .map(|&i| declared[i].clone())
            .collect();
        let monolinks = members
            .iter()
            .enumerate()
            .flat_map(|(c, m)| {
                m.monolinks
                    .iter()
                    .map(move |x| (x.name.clone(), x.accession.clone(), c))
            })
            .collect();
        let unsearched = unsearched_monolinks(&family.name, &members);
        Ok(Some(Family {
            name: family.name.clone(),
            channel_of_linker,
            labels: members.iter().map(|m| m.name.clone()).collect(),
            members,
            monolinks,
            unsearched,
            p_2h: cli.label_2h_enrichment_chemical,
            p_heavy: cli.label_heavy_enrichment,
            tol_ppm,
        }))
    }

    /// Whether a form of the family carries deuterium, whose channel then elutes at a
    /// retention time of its own.
    pub(crate) fn has_deuterium(&self) -> bool {
        self.members.iter().any(|m| label_atoms(m).0 > 0)
    }

    /// The channels whose monolink `m` is: by its name, or by its accession where both have
    /// one.
    fn monolink_channels<'a>(&'a self, m: &'a Modification) -> impl Iterator<Item = usize> + 'a {
        self.monolinks
            .iter()
            .filter(move |(name, accession, _)| {
                *name == m.name || (accession.is_some() && *accession == m.accession)
            })
            .map(|&(_, _, c)| c)
    }

    /// Whether `m` is a monolink of a form of the reagent that was not searched
    /// (`Family::unsearched`), by its name, or by its accession where both have one.
    fn is_unsearched(&self, m: &Modification) -> bool {
        self.unsearched.iter().any(|(name, accession)| {
            *name == m.name || (accession.is_some() && *accession == m.accession)
        })
    }
}

/// The monolinks of the bundled reagents of the family `name` (the reagent itself and its
/// isotope-labelled forms) that are not among the searched `members`, named as the search
/// names them (`xl::spec::from_reagent`): (name, accession). A reagent that does not resolve
/// gives none.
fn unsearched_monolinks(name: &str, members: &[Crosslinker]) -> Vec<(String, Option<String>)> {
    let db = model::unimod::bundled();
    model::crosslinkers::bundled()
        .reagents
        .iter()
        .filter(|r| {
            r.label_of
                .as_deref()
                .unwrap_or(&r.name)
                .eq_ignore_ascii_case(name)
        })
        .filter(|r| !members.iter().any(|m| r.is_named(&m.name)))
        .filter_map(|r| xl::spec::from_reagent(r, db, &r.name, None).ok())
        .flat_map(|x| x.monolinks)
        .map(|m| (m.name, m.accession))
        .collect()
}

/// What a match of a linker of `channel` is: the plain cross-link of the channel, or one that
/// carries a monolink of the family on either peptide, as a modification or as a component
/// of a combined one. A monolink of a form that was not searched (`Family::unsearched`) is of
/// no channel, so its match is a mixed-channel species too.
pub(crate) fn species(csm: &Csm, table: &XlCandidates, channel: usize, family: &Family) -> Species {
    let peptides = table.peptides();
    let mut own = false;
    for hit in [&csm.alpha, &csm.beta] {
        let Some(p) = peptides.get(hit.pep as usize) else {
            continue;
        };
        let mods = p.peptide.residues.iter().filter_map(|aa| aa.mod_);
        for m in mods.flat_map(Modification::components) {
            if family.is_unsearched(m) {
                return Species::MixedChannel;
            }
            for c in family.monolink_channels(m) {
                if c != channel {
                    return Species::MixedChannel;
                }
                own = true;
            }
        }
    }
    if own {
        Species::MultiUnit
    } else {
        Species::Plain
    }
}

/// The ion of the pair of `pa` and `pb` at `charge` in each channel of `family`, lightest
/// first: its monoisotopic m/z, the traced isotopes of its natural envelope as label-free
/// quantification traces them, and the model of its envelope across the channel spacing,
/// in which the label atoms that are not heavy shift signal below the monoisotope.
pub(crate) fn channel_ions(
    pa: &Peptide,
    pb: &Peptide,
    charge: u8,
    family: &Family,
) -> Vec<ChannelIon> {
    family
        .members
        .iter()
        .map(|linker| {
            let natural = pair_formula(pa, pb, linker);
            let (envelope, isotope_share) = traced_envelope(&natural.envelope(ENVELOPE_ISOTOPES));
            let e = linker.composition.unwrap_or_default();
            let positive = |v: i32| v.max(0).unsigned_abs();
            let mut light = natural;
            light.c = light.c.saturating_sub(positive(e.c13));
            light.n = light.n.saturating_sub(positive(e.n15));
            light.h = light.h.saturating_sub(positive(e.h2));
            let (deuterium, heavy) = label_atoms(linker);
            let neutral = pa.mass() + pb.mass() + linker.intact;
            ChannelIon {
                mono_mz: neutral / f64::from(charge.max(1)) + PROTON,
                envelope,
                isotope_share,
                model: ChannelEnvelope::spanning(
                    &light.envelope(SPAN_ISOTOPES),
                    deuterium,
                    family.p_2h,
                    heavy,
                    family.p_heavy,
                ),
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "tests/family.rs"]
pub(super) mod tests;
