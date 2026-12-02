//! The rows of the cross-link spectrum match table (`<base>.xl.csms.parquet`): every spectrum
//! with a match, keyed by its run and title, with what quantification and later steps need of
//! the match without the search that made it.

use std::collections::HashMap;

use model::peptide::Peptide;
use model::Spectrum;
use output::crosslinks::csms::{XlCsmRow, XlCsmSide};
use quant::formula::Formula;
use search::crosslinks::{PeptideHit, XlPeptide, XlSpectrumResult};
use search::PreparedSearch;
use xl::crosslinker::{Crosslinker, PROTON};

use crate::xl::fdr::{Levels, XlRun};
use crate::xl::rescoring::CsmScores;

/// The search a match table is built from: the spectra and their results, the scores and
/// q-values of the matches, the residue and protein pairs, and the run of each spectrum.
pub(super) struct Matches<'a> {
    pub(super) spectra: &'a [Spectrum],
    pub(super) results: &'a [XlSpectrumResult],
    pub(super) scores: &'a CsmScores,
    /// The q-value of each result row's match.
    pub(super) q: &'a [Option<f64>],
    pub(super) levels: &'a Levels,
    pub(super) runs: &'a [XlRun],
    pub(super) prepared: &'a PreparedSearch<'a>,
    /// The run of the spectrum at an index of `spectra`: the name of its spectrum file without
    /// the extensions, as cross-link quantification names runs.
    pub(super) run_of: &'a dyn Fn(usize) -> String,
}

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

/// The peptide with its modifications as `to_proforma` writes it, without the flanking residues.
pub(crate) fn peptidoform(p: &Peptide) -> String {
    let s = p.to_proforma();
    s.get(2..s.len().saturating_sub(2))
        .unwrap_or(&s)
        .to_string()
}

pub(crate) fn side_of(hit: &PeptideHit, p: &XlPeptide) -> Side {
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

/// The elemental formula of a peptide with its modifications.
pub(crate) fn peptide_formula(p: &Peptide) -> Formula {
    Formula::peptide(
        p.residues
            .iter()
            .map(|aa| (aa.residue, aa.mod_.map_or(0.0, |m| m.mass_delta))),
    )
}

/// The elemental formula of a cross-linked pair: both peptides and the intact link. A linker
/// that is defined by a mass alone adds averagine atoms of that mass.
pub(crate) fn pair_formula(a: &Peptide, b: &Peptide, linker: &Crosslinker) -> Formula {
    let mut f = peptide_formula(a);
    f.add(peptide_formula(b));
    match &linker.composition {
        Some(e) => f.add_elements(e),
        None if linker.intact >= 0.0 => f.add(Formula::averagine(linker.intact)),
        None => f.sub_saturating(Formula::averagine(-linker.intact)),
    }
    f
}

fn finite(v: f32) -> Option<f64> {
    v.is_finite().then_some(f64::from(v))
}

fn side(h: &PeptideHit, run: &XlRun, prepared: &PreparedSearch) -> XlCsmSide {
    let p = &run.table.peptides()[h.pep as usize];
    let s = side_of(h, p);
    let proteins: Vec<&str> = p
        .proteins
        .iter()
        .filter_map(|&i| prepared.idx.db.proteins.get(i as usize))
        .map(|pr| pr.accession.as_str())
        .collect();
    XlCsmSide {
        peptide: s.bare,
        peptidoform: s.peptide,
        site: u32::try_from(s.site).unwrap_or(u32::MAX),
        site_kind: s.site_kind,
        site_margin: h.site_margin.and_then(finite),
        proteins: proteins.join(";"),
        decoy: p.is_decoy,
        score: finite(h.score),
    }
}

/// One row per result with a match, in the order of the results.
pub(super) fn rows(m: &Matches<'_>) -> Vec<XlCsmRow> {
    let rp_q: HashMap<&str, Option<f64>> = m
        .levels
        .rp
        .iter()
        .zip(&m.levels.rp_q)
        .map(|(g, q)| (g.key.as_str(), *q))
        .collect();
    let ppi_q: HashMap<&str, Option<f64>> = m
        .levels
        .ppi
        .iter()
        .zip(&m.levels.ppi_q)
        .map(|(g, q)| (g.key.as_str(), *q))
        .collect();
    let mut out = Vec::new();
    for (i, r) in m.results.iter().enumerate() {
        let (Some(c), Some(spec)) = (&r.csm, m.spectra.get(r.spec_idx)) else {
            continue;
        };
        let run = &m.runs[r.linker];
        let table = &run.table;
        let (pa, pb) = (
            &table.peptides()[c.alpha.pep as usize],
            &table.peptides()[c.beta.pep as usize],
        );
        let z = r.charge.max(1);
        let neutral = pa.peptide.mass() + pb.peptide.mass() + run.linker.intact;
        let (residue_pair, protein_pair) = crate::xl::fdr::pair_keys(c, table, m.prepared);
        let formula = pair_formula(&pa.peptide, &pb.peptide, &run.linker);
        out.push(XlCsmRow {
            run: (m.run_of)(r.spec_idx),
            spectrum: spec.title.clone(),
            spec_id: crate::xl::fdr::spec_id(r),
            scan: spec.scan,
            rt_s: spec.rt_seconds.filter(|t| t.is_finite()),
            charge: u32::from(r.charge),
            precursor_mass: r.precursor_mass,
            mono_mz: neutral / f64::from(z) + PROTON,
            isotope: i32::from(c.iso),
            precursor_err_ppm: c.precursor_err_ppm,
            crosslinker: run.linker.name.clone(),
            class: c.class.name().to_string(),
            link: m.scores.link[i].name().to_string(),
            pair_kind: c.kind.name().to_string(),
            pair_score: f64::from(c.pair_score),
            score: m.scores.score[i].filter(|s| s.is_finite()),
            score_source: m.scores.source[i].to_string(),
            search_score: m.scores.search_score[i],
            q_value: m.q.get(i).copied().flatten(),
            formula: [formula.c, formula.h, formula.n, formula.o, formula.s],
            alpha: side(&c.alpha, run, m.prepared),
            beta: side(&c.beta, run, m.prepared),
            residue_pair_q: rp_q.get(residue_pair.as_str()).copied().flatten(),
            protein_pair_q: ppi_q.get(protein_pair.as_str()).copied().flatten(),
            residue_pair,
            protein_pair,
        });
    }
    out
}
