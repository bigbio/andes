//! What is quantified of a cross-link search: the cross-linked peptide pairs of the accepted
//! target matches, their ions (one per charge), the link sites the matches assign and the
//! matches themselves with the run and retention time of each.
//!
//! A peptide pair is kept apart from its link sites: two matches of one pair that differ in
//! the linked residues have one mass, and whether they are one elution peak or two is
//! decided on the chromatogram (`groups`), not here.
//!
//! With a labelled reagent family (`family`), the forms of one reagent are the channels of
//! one cross-link: the matches of every form share the pair, sites and ion keyed by the
//! family's name, each ion holds its values in every channel, and each match names its
//! channel. A match that carries a monolink of the family is not one of the channels' ions
//! and is dropped and counted.

use std::collections::{BTreeMap, HashMap};

use model::mass::PROTON;
use output::statistics::thousands;
use quant::label::ChannelEnvelope;
use search::crosslinks::{Csm, XlCandidates};
use xl::decoy::PairClass;
use xl::rollup::LinkClass;

use super::accept::{self, CohortFdr};
use super::family::{self, Family, Species};
use super::{Search, Settings, ENVELOPE_ISOTOPES, ISOTOPE_COVERAGE, MAX_ISOTOPES, MIN_ISOTOPES};
use crate::quant::run::RunMs1;
pub(crate) use crate::xl::csms::{envelope_formula, peptide_formula, side_of, Side};
use crate::xl::fdr::XlRun;

/// A cross-linked peptide pair: the linker and both peptides with their modifications.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Pair {
    /// `linker|peptide|peptide`, the peptides in sorted order.
    pub(crate) key: String,
    pub(crate) linker: String,
}

/// The link sites that a match assigns to a peptide pair.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Sites {
    pub(crate) pair: usize,
    /// `linker|peptide@site|peptide@site`, the sides in sorted order.
    pub(crate) key: String,
    pub(crate) sides: [Side; 2],
    pub(crate) residue_pair: String,
    pub(crate) protein_pair: String,
    pub(crate) link: &'static str,
    /// The q-value of the residue pair.
    pub(crate) q: f64,
    /// The q-value of the protein pair: of an inter-protein link whose protein pair has one,
    /// `None` for any other.
    pub(crate) protein_pair_q: Option<f64>,
}

/// A peptide pair at one charge in one channel of a labelled reagent family.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChannelIon {
    /// The theoretical monoisotopic m/z with the channel's reagent.
    pub(crate) mono_mz: f64,
    /// The traced isotopes of the natural envelope, summing to one.
    pub(crate) envelope: Vec<f64>,
    /// The share of the whole isotope envelope that the traced isotopes hold.
    pub(crate) isotope_share: f64,
    /// The channel's envelope across the channel spacing, with the signal that label atoms
    /// which are not heavy shift below the monoisotope.
    pub(crate) model: ChannelEnvelope,
}

/// A peptide pair at one charge.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Ion {
    pub(crate) pair: usize,
    pub(crate) charge: u8,
    /// The theoretical monoisotopic m/z.
    pub(crate) mono_mz: f64,
    /// The traced isotopes, summing to one.
    pub(crate) envelope: Vec<f64>,
    /// The share of the whole isotope envelope that the traced isotopes hold.
    pub(crate) isotope_share: f64,
    /// The ion in each channel of a labelled reagent family, lightest first; empty without a
    /// family. With one, the fields above are those of the first channel.
    pub(crate) channels: Vec<ChannelIon>,
}

/// An accepted target cross-link spectrum match.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Match {
    pub(crate) ion: usize,
    pub(crate) sites: usize,
    pub(crate) run: usize,
    /// The retention time of the spectrum, in seconds.
    pub(crate) rt: f64,
    /// The FAIMS voltage the spectrum was acquired at; `None` without FAIMS.
    pub(crate) voltage: Option<f32>,
    pub(crate) scan: i32,
    pub(crate) score: f64,
    /// How decisively the spectrum places the link: the smaller of the site margins of the
    /// two peptides (`PeptideHit::site_margin`), infinite for peptides with one link site.
    pub(crate) site_margin: f64,
    /// The channel of the match's linker in the labelled reagent family; 0 without one.
    pub(crate) channel: usize,
}

#[derive(Debug, Default)]
pub(crate) struct Library {
    pub(crate) pairs: Vec<Pair>,
    pub(crate) sites: Vec<Sites>,
    pub(crate) ions: Vec<Ion>,
    /// Ordered by ion, run, retention time and scan.
    pub(crate) matches: Vec<Match>,
}

/// What an ion is traced as in one channel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Traced<'a> {
    pub(crate) mono_mz: f64,
    pub(crate) charge: u8,
    /// The traced isotopes, summing to one.
    pub(crate) envelope: &'a [f64],
    /// The share of the whole isotope envelope that the traced isotopes hold.
    pub(crate) isotope_share: f64,
}

impl Library {
    /// Ion `ion` as it is traced in `channel`: the ion's own values without a labelled
    /// reagent family, whatever the channel.
    pub(crate) fn traced(&self, ion: usize, channel: usize) -> Traced<'_> {
        let ion = &self.ions[ion];
        if ion.channels.is_empty() {
            return Traced {
                mono_mz: ion.mono_mz,
                charge: ion.charge,
                envelope: &ion.envelope,
                isotope_share: ion.isotope_share,
            };
        }
        let c = &ion.channels[channel];
        Traced {
            mono_mz: c.mono_mz,
            charge: ion.charge,
            envelope: &c.envelope,
            isotope_share: c.isotope_share,
        }
    }
}

fn side_key(s: &Side) -> String {
    let terminus = match s.site_kind.as_str() {
        "nterm" => "n",
        "cterm" => "c",
        _ => "",
    };
    format!("{}@{}{terminus}", s.peptide, s.site)
}

/// The leading isotopes of `full` that hold `ISOTOPE_COVERAGE` of it (between `MIN_ISOTOPES`
/// and `MAX_ISOTOPES`), scaled to sum to one, and the share of `full` they hold.
pub(super) fn traced_envelope(full: &[f64]) -> (Vec<f64>, f64) {
    let total: f64 = full.iter().sum();
    if full.is_empty() || total.is_nan() || total <= 0.0 {
        return (vec![1.0], 1.0);
    }
    let mut k = full.len();
    let mut cum = 0.0;
    for (i, &v) in full.iter().enumerate() {
        cum += v;
        if i + 1 >= MIN_ISOTOPES && cum >= ISOTOPE_COVERAGE * total {
            k = i + 1;
            break;
        }
    }
    let k = k.clamp(MIN_ISOTOPES, MAX_ISOTOPES).min(full.len());
    let kept: f64 = full[..k].iter().sum();
    if kept <= 0.0 {
        return (vec![1.0], 1.0);
    }
    (full[..k].iter().map(|v| v / kept).collect(), kept / total)
}

/// The sides of a match in sorted order and the keys of its peptide pair and of its sites.
fn keys_of(sides: &mut [Side; 2], linker: &str) -> (String, String) {
    if side_key(&sides[1]) < side_key(&sides[0]) {
        sides.swap(0, 1);
    }
    (
        format!("{linker}|{}|{}", sides[0].peptide, sides[1].peptide),
        format!("{linker}|{}|{}", side_key(&sides[0]), side_key(&sides[1])),
    )
}

/// The smaller of the site margins of the two peptides of `csm`; infinite where neither
/// peptide has another link site.
pub(super) fn site_margin_of(csm: &Csm) -> f64 {
    [csm.alpha.site_margin, csm.beta.site_margin]
        .into_iter()
        .map(|m| m.map_or(f64::INFINITY, f64::from))
        .fold(f64::INFINITY, f64::min)
}

/// Interns the pairs, sites and ions of the accepted matches by their keys.
#[derive(Default)]
struct Builder {
    pairs: BTreeMap<String, usize>,
    sites: BTreeMap<String, usize>,
    ions: BTreeMap<(usize, u8), usize>,
    lib: Library,
}

impl Builder {
    fn pair(&mut self, key: String, linker: &str) -> usize {
        let next = self.lib.pairs.len();
        let id = *self.pairs.entry(key.clone()).or_insert(next);
        if id == next {
            self.lib.pairs.push(Pair {
                key,
                linker: linker.to_string(),
            });
        }
        id
    }

    /// Interns the pair, sites and ion of `csm`, a match of `run`'s linker, and returns the
    /// ion and the sites. With a labelled reagent `family`, the pair and sites are keyed by
    /// the family's name, so the matches of every form share them, and a new ion holds its
    /// values in every channel of the family. `protein_pair` gives the protein pair of a new
    /// sites entry.
    fn add(
        &mut self,
        csm: &Csm,
        run: &XlRun,
        family: Option<&Family>,
        link: SitesOf<'_>,
        protein_pair: impl FnOnce() -> String,
    ) -> (usize, usize) {
        let table = &run.table;
        let pa = &table.peptides()[csm.alpha.pep as usize];
        let pb = &table.peptides()[csm.beta.pep as usize];
        let name = family.map_or(run.linker.name.as_str(), |f| f.name.as_str());
        let mut sides = [side_of(&csm.alpha, pa), side_of(&csm.beta, pb)];
        let (pair_key, sites_key) = keys_of(&mut sides, name);
        let pair = self.pair(pair_key, name);
        let next = self.lib.sites.len();
        let sites = *self.sites.entry(sites_key.clone()).or_insert(next);
        if sites == next {
            self.lib.sites.push(Sites {
                pair,
                key: sites_key,
                sides,
                residue_pair: link.residue_pair.to_string(),
                protein_pair: protein_pair(),
                link: link.class,
                q: link.q,
                protein_pair_q: None,
            });
        }
        let charge = csm.charge.max(1);
        let next = self.lib.ions.len();
        let ion = *self.ions.entry((pair, charge)).or_insert(next);
        if ion == next {
            let channels = family.map_or_else(Vec::new, |f| {
                family::channel_ions(&pa.peptide, &pb.peptide, charge, f)
            });
            let (mono_mz, envelope, isotope_share) = match channels.first() {
                Some(c) => (c.mono_mz, c.envelope.clone(), c.isotope_share),
                None => {
                    let neutral = pa.peptide.mass() + pb.peptide.mass() + run.linker.intact;
                    let (envelope, isotope_share) = traced_envelope(
                        &envelope_formula(&pa.peptide, &pb.peptide, &run.linker)
                            .envelope(ENVELOPE_ISOTOPES),
                    );
                    (
                        neutral / f64::from(charge) + PROTON,
                        envelope,
                        isotope_share,
                    )
                }
            };
            self.lib.ions.push(Ion {
                pair,
                charge,
                mono_mz,
                envelope,
                isotope_share,
                channels,
            });
        }
        (ion, sites)
    }
}

/// What a match says of its link sites: their residue pair, link class and the residue
/// pair's q-value.
#[derive(Debug, Clone, Copy)]
struct SitesOf<'a> {
    residue_pair: &'a str,
    class: &'static str,
    q: f64,
}

/// The accepted matches of a labelled run that are not quantified, by species (`species`).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Dropped {
    multi_unit: usize,
    mixed_channel: usize,
}

impl Dropped {
    /// The channel of `csm`, a match of linker `linker` whose candidates are `table`: 0
    /// without a labelled reagent family; `None`, counted, for a match that is not the plain
    /// cross-link of its channel.
    fn channel(
        &mut self,
        csm: &Csm,
        linker: usize,
        table: &XlCandidates,
        family: Option<&Family>,
    ) -> Option<usize> {
        let Some(f) = family else {
            return Some(0);
        };
        let channel = f.channel_of_linker[linker];
        match family::species(csm, table, channel, f) {
            Species::Plain => Some(channel),
            Species::MultiUnit => {
                self.multi_unit += 1;
                None
            }
            Species::MixedChannel => {
                self.mixed_channel += 1;
                None
            }
        }
    }

    /// Logs the dropped matches once, when there are any.
    fn report(&self, family: Option<&Family>) {
        let (Some(f), n @ 1..) = (family, self.multi_unit + self.mixed_channel) else {
            return;
        };
        log::info!(
            target: "xl-quant",
            "{} accepted cross-link spectrum matches carry a monolink of {} and are not \
             quantified (with a monolink of their own reagent: {}; of another form: {})",
            thousands(n),
            f.name,
            thousands(self.multi_unit),
            thousands(self.mixed_channel)
        );
    }
}

/// Gives the sites of each inter-protein link the q-value of its protein pair in
/// `protein_pairs`; the sites of any other link, or of a protein pair without one, have none.
fn set_protein_pair_q(sites: &mut [Sites], protein_pairs: &HashMap<String, f64>) {
    for s in sites {
        s.protein_pair_q = (s.link == LinkClass::Inter.name())
            .then(|| protein_pairs.get(&s.protein_pair).copied())
            .flatten();
    }
}

pub(super) fn build(
    search: &Search<'_>,
    cohort: Option<&CohortFdr>,
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Library {
    let levels = search.levels;
    let qvalues = accept::qvalues(search, cohort);
    let mut builder = Builder::default();
    let family = settings.family.as_ref();
    let mut dropped = Dropped::default();
    let (mut no_rt, mut no_run, mut not_in_cohort) = (0usize, 0usize, 0usize);
    for ((item, &row), q) in levels.csm_items.iter().zip(&levels.csm_rows).zip(qvalues) {
        let Some((match_q, q)) = q else {
            if cohort.is_some() && item.class == PairClass::TT {
                not_in_cohort += 1;
            }
            continue;
        };
        if match_q > settings.xl_fdr || q > settings.xl_fdr {
            continue;
        }
        let result = &search.results[row];
        let (Some(csm), Some(spec)) = (&result.csm, search.spectra.get(result.spec_idx)) else {
            continue;
        };
        let Some(rt) = spec.rt_seconds.filter(|t| t.is_finite()) else {
            no_rt += 1;
            continue;
        };
        let Some(run) = runs.iter().position(|r| r.span.contains(&result.spec_idx)) else {
            no_run += 1;
            continue;
        };
        let linker = &search.linkers[result.linker];
        let Some(channel) = dropped.channel(csm, result.linker, &linker.table, family) else {
            continue;
        };
        let link = SitesOf {
            residue_pair: &item.key,
            class: item.link.name(),
            q,
        };
        let (ion, sites) = builder.add(csm, linker, family, link, || {
            crate::xl::fdr::pair_keys(csm, &linker.table, search.prepared).1
        });
        builder.lib.matches.push(Match {
            ion,
            sites,
            run,
            rt,
            voltage: runs[run].faims_cv(&spec.title),
            scan: spec.scan.unwrap_or(0),
            score: search.search_score[row].unwrap_or(f64::NEG_INFINITY),
            site_margin: site_margin_of(csm),
            channel,
        });
    }
    if no_rt + no_run > 0 {
        log::warn!(
            target: "xl-quant",
            "{} accepted cross-link spectrum matches are not quantified (no retention time: \
             {no_rt}; no MS1 scans of their run: {no_run})",
            no_rt + no_run
        );
    }
    if not_in_cohort > 0 {
        log::warn!(
            target: "xl-quant",
            "{not_in_cohort} target cross-link spectrum matches have no spectrum or residue pair \
             in the --xl-cohort-fdr tables and are not quantified: the cohort stage must have \
             read these runs, searched with the same database and settings"
        );
    }
    dropped.report(family);
    let mut lib = builder.lib;
    set_protein_pair_q(
        &mut lib.sites,
        &accept::protein_pair_qvalues(search, cohort),
    );
    lib.matches.sort_by(|a, b| {
        (a.ion, a.run)
            .cmp(&(b.ion, b.run))
            .then(a.rt.total_cmp(&b.rt))
            .then(a.scan.cmp(&b.scan))
    });
    lib
}

#[cfg(test)]
#[path = "tests/library.rs"]
mod tests;
