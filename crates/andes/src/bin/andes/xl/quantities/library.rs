//! What is quantified of a cross-link search: the cross-linked peptide pairs of the accepted
//! target matches, their ions (one per charge), the link sites the matches assign and the
//! matches themselves with the run and retention time of each.
//!
//! A peptide pair is kept apart from its link sites: two matches of one pair that differ in
//! the linked residues have one mass, and whether they are one elution peak or two is
//! decided on the chromatogram (`groups`), not here.

use std::collections::{BTreeMap, HashMap};

use model::mass::PROTON;
use model::peptide::Peptide;
use quant::formula::Formula;
use search::crosslinks::{Csm, PeptideHit, XlPeptide};
use xl::crosslinker::Crosslinker;
use xl::decoy::PairClass;
use xl::rollup::LinkClass;

use super::accept::{self, CohortFdr};
use super::{Search, Settings, ENVELOPE_ISOTOPES, ISOTOPE_COVERAGE, MAX_ISOTOPES, MIN_ISOTOPES};
use crate::quant::run::RunMs1;
use crate::xl::fdr::XlRun;

/// One peptide of a cross-linked pair with its link site.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Side {
    /// The peptide with its modifications, without the link.
    pub(crate) peptide: String,
    pub(crate) bare: String,
    /// The linked residue, 1-based within the peptide.
    pub(crate) site: usize,
    /// `nterm` or `cterm` for a link on a terminus, else the linked residue.
    pub(crate) site_kind: String,
}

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
}

/// An accepted target cross-link spectrum match.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Match {
    pub(crate) ion: usize,
    pub(crate) sites: usize,
    pub(crate) run: usize,
    /// The retention time of the spectrum, in seconds.
    pub(crate) rt: f64,
    pub(crate) scan: i32,
    pub(crate) score: f64,
    /// How decisively the spectrum places the link: the smaller of the site margins of the
    /// two peptides (`PeptideHit::site_margin`), infinite for peptides with one link site.
    pub(crate) site_margin: f64,
}

#[derive(Debug, Default)]
pub(crate) struct Library {
    pub(crate) pairs: Vec<Pair>,
    pub(crate) sites: Vec<Sites>,
    pub(crate) ions: Vec<Ion>,
    /// Ordered by ion, run, retention time and scan.
    pub(crate) matches: Vec<Match>,
}

/// The peptide with its modifications as `to_proforma` writes it, without the flanking residues.
fn peptidoform(p: &Peptide) -> String {
    let s = p.to_proforma();
    s.get(2..s.len().saturating_sub(2))
        .unwrap_or(&s)
        .to_string()
}

fn side_of(hit: &PeptideHit, p: &XlPeptide) -> Side {
    let site_kind = if hit.site.n_term {
        "nterm".to_string()
    } else if hit.site.c_term {
        "cterm".to_string()
    } else {
        p.peptide
            .residues
            .get(hit.site.pos)
            .map_or("NA".to_string(), |aa| (aa.residue as char).to_string())
    };
    Side {
        peptide: peptidoform(&p.peptide),
        bare: String::from_utf8_lossy(&p.bare()).into_owned(),
        site: hit.site.pos + 1,
        site_kind,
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

pub(super) fn peptide_formula(p: &Peptide) -> Formula {
    Formula::peptide(
        p.residues
            .iter()
            .map(|aa| (aa.residue, aa.mod_.map_or(0.0, |m| m.mass_delta))),
    )
}

/// The elemental formula of a cross-linked pair: both peptides and the intact link. A linker
/// that is defined by a mass alone adds averagine atoms of that mass.
fn pair_formula(a: &Peptide, b: &Peptide, linker: &Crosslinker) -> Formula {
    let mut f = peptide_formula(a);
    f.add(peptide_formula(b));
    match &linker.composition {
        Some(e) => f.add_elements(e),
        None if linker.intact >= 0.0 => f.add(Formula::averagine(linker.intact)),
        None => f.sub_saturating(Formula::averagine(-linker.intact)),
    }
    f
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

    fn add(
        &mut self,
        csm: &Csm,
        run: &XlRun,
        search: &Search<'_>,
        residue_pair: &str,
        link: &'static str,
        q: f64,
    ) -> (usize, usize) {
        let table = &run.table;
        let pa = &table.peptides()[csm.alpha.pep as usize];
        let pb = &table.peptides()[csm.beta.pep as usize];
        let mut sides = [side_of(&csm.alpha, pa), side_of(&csm.beta, pb)];
        let (pair_key, sites_key) = keys_of(&mut sides, &run.linker.name);
        let pair = self.pair(pair_key, &run.linker.name);
        let next = self.lib.sites.len();
        let sites = *self.sites.entry(sites_key.clone()).or_insert(next);
        if sites == next {
            let (_, protein_pair) = crate::xl::fdr::pair_keys(csm, table, search.prepared);
            self.lib.sites.push(Sites {
                pair,
                key: sites_key,
                sides,
                residue_pair: residue_pair.to_string(),
                protein_pair,
                link,
                q,
                protein_pair_q: None,
            });
        }
        let charge = csm.charge.max(1);
        let next = self.lib.ions.len();
        let ion = *self.ions.entry((pair, charge)).or_insert(next);
        if ion == next {
            let neutral = pa.peptide.mass() + pb.peptide.mass() + run.linker.intact;
            let (envelope, isotope_share) = traced_envelope(
                &pair_formula(&pa.peptide, &pb.peptide, &run.linker).envelope(ENVELOPE_ISOTOPES),
            );
            self.lib.ions.push(Ion {
                pair,
                charge,
                mono_mz: neutral / f64::from(charge) + PROTON,
                envelope,
                isotope_share,
            });
        }
        (ion, sites)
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
        let (ion, sites) = builder.add(
            csm,
            &search.linkers[result.linker],
            search,
            &item.key,
            item.link.name(),
            q,
        );
        builder.lib.matches.push(Match {
            ion,
            sites,
            run,
            rt,
            scan: spec.scan.unwrap_or(0),
            score: search.search_score[row].unwrap_or(f64::NEG_INFINITY),
            site_margin: site_margin_of(csm),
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
