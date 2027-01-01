//! Choosing the identifications to quantify (one PSM per precursor of a spectrum, at the FDR cut)
//! and the shared fields of a quant record: peptidoform, modifications, proteins and the quant id.

use std::collections::{HashMap, HashSet};

use model::mass::{ISOTOPE, PROTON};
use model::spectrum::Spectrum;
use output::features::FeatureRecord;
use output::{LfqRow, ModRecord, PercolatorPsm, QuantId};
use search::candidates::Candidate;
use search::index::SearchIndex;
use search::psm::{PsmMatch, TopNQueue};

use super::collect::{QuantCollector, RunCapture};
use super::settings::QuantSettings;

pub(super) struct Hit<'a> {
    pub(super) spec_idx: usize,
    pub(super) co_isolated: bool,
    pub(super) run_idx: usize,
    pub(super) psm: PsmMatch,
    pub(super) cand: &'a Candidate,
    pub(super) spec_id: String,
    pub(super) q_value: Option<f64>,
    pub(super) pep: Option<f64>,
    pub(super) psm_index: i64,
}

pub(super) fn select_hits<'a>(
    collector: &QuantCollector,
    spectra: &[Spectrum],
    queues: &[TopNQueue],
    candidates: &'a [Candidate],
    rescore: Option<&HashMap<String, PercolatorPsm>>,
    omitted: &HashSet<String>,
    cutoffs: Option<&output::Cutoffs>,
) -> Vec<Hit<'a>> {
    select_ranked(
        collector,
        spectra,
        queues,
        candidates,
        rescore,
        Some(omitted),
        cutoffs,
        false,
    )
}

/// The rows of the run's quant table, targets and decoys without an FDR filter: the best-ranked
/// PSMs of each precursor of a spectrum and, with `left_out` (the rows a rescoring did not keep),
/// the PSM that the rescoring kept, whatever its rank.
pub(super) fn select_table_rows<'a>(
    collector: &QuantCollector,
    spectra: &[Spectrum],
    queues: &[TopNQueue],
    candidates: &'a [Candidate],
    left_out: Option<&HashSet<String>>,
) -> Vec<Hit<'a>> {
    number_hits(queues, |spec_idx, queue| {
        let rows = spectrum_rows(collector, (spec_idx, &spectra[spec_idx], queue), candidates);
        let best = best_ranks(&rows);
        let hits: Vec<Hit<'a>> = rows
            .into_iter()
            .filter(|(rank, h)| {
                is_best(&best, *rank, h) || left_out.is_some_and(|l| !l.contains(&h.spec_id))
            })
            .map(|(_, h)| h)
            .collect();
        (0, hits)
    })
}

/// The rows of each spectrum to quantify, in spectrum and row order: of each precursor the
/// best-ranked rows, among those that pass the FDR cut when `rescore` is given. Each row that
/// passes the rescoring filter takes the next PSM index, as the PIN rows do.
#[allow(clippy::too_many_arguments)]
pub(super) fn select_ranked<'a>(
    collector: &QuantCollector,
    spectra: &[Spectrum],
    queues: &[TopNQueue],
    candidates: &'a [Candidate],
    rescore: Option<&HashMap<String, PercolatorPsm>>,
    omitted: Option<&HashSet<String>>,
    cutoffs: Option<&output::Cutoffs>,
    include_decoys: bool,
) -> Vec<Hit<'a>> {
    number_hits(queues, |spec_idx, queue| {
        spectrum_hits(
            collector,
            (spec_idx, &spectra[spec_idx], queue),
            candidates,
            (rescore, omitted, cutoffs),
            include_decoys,
        )
    })
}

/// The hits that `of_spectrum` selects, in spectrum order. It is called in parallel and returns how
/// many PSM indices the spectrum takes and its hits, indexed from the spectrum's first.
fn number_hits<'a>(
    queues: &[TopNQueue],
    of_spectrum: impl Fn(usize, &TopNQueue) -> (i64, Vec<Hit<'a>>) + Sync,
) -> Vec<Hit<'a>> {
    use rayon::prelude::*;
    let per_spectrum: Vec<(i64, Vec<Hit<'a>>)> = queues
        .par_iter()
        .enumerate()
        .map(|(spec_idx, queue)| of_spectrum(spec_idx, queue))
        .collect();
    let mut hits = Vec::with_capacity(per_spectrum.iter().map(|(_, h)| h.len()).sum());
    let mut psm_index: i64 = 0;
    for (counted, spectrum_hits) in per_spectrum {
        hits.extend(spectrum_hits.into_iter().map(|mut h| {
            h.psm_index += psm_index;
            h
        }));
        psm_index += counted;
    }
    hits
}

/// Every PIN row of one spectrum with its rank, as a hit without a q-value or PSM index.
fn spectrum_rows<'a>(
    collector: &QuantCollector,
    (spec_idx, spec, queue): (usize, &Spectrum, &TopNQueue),
    candidates: &'a [Candidate],
) -> Vec<(u32, Hit<'a>)> {
    let Some(run_idx) = collector.run_of(spec_idx).filter(|_| !queue.is_empty()) else {
        return Vec::new();
    };
    let sorted = queue.clone().into_rank_sorted_vec();
    let rows = output::emitted_rows(spec, &sorted, candidates);
    let multi_row = rows.len() > 1;
    let scan = spec.scan.unwrap_or(0);
    let spec_id_base = if spec.title.is_empty() {
        format!("scan={scan}")
    } else {
        spec.title.clone()
    };
    rows.into_iter()
        .enumerate()
        .map(|(row, (rank, psm))| {
            let psm = psm.into_owned();
            let hit = Hit {
                spec_idx,
                co_isolated: psm.co_isolated,
                run_idx,
                cand: &candidates[psm.primary_candidate_idx() as usize],
                spec_id: output::format_spec_id(&spec_id_base, scan, rank, row, multi_row),
                psm,
                q_value: None,
                pep: None,
                psm_index: 0,
            };
            (rank, hit)
        })
        .collect()
}

/// The best rank of each precursor among `rows`, by the bits of the reported precursor m/z.
fn best_ranks(rows: &[(u32, Hit<'_>)]) -> Vec<(Option<u64>, u32)> {
    let mut best: Vec<(Option<u64>, u32)> = Vec::new();
    for (rank, hit) in rows {
        let key = precursor_bits(hit);
        match best.iter_mut().find(|(k, _)| *k == key) {
            Some((_, r)) => *r = (*r).min(*rank),
            None => best.push((key, *rank)),
        }
    }
    best
}

fn is_best(best: &[(Option<u64>, u32)], rank: u32, hit: &Hit<'_>) -> bool {
    best.contains(&(precursor_bits(hit), rank))
}

fn precursor_bits(hit: &Hit<'_>) -> Option<u64> {
    hit.psm.precursor_mz_override.map(f64::to_bits)
}

/// One spectrum's rows for `select_ranked`: how many rows pass the rescoring filter, and its
/// selected rows with their PSM index counted from the spectrum's first such row.
#[allow(clippy::type_complexity)]
fn spectrum_hits<'a>(
    collector: &QuantCollector,
    spectrum: (usize, &Spectrum, &TopNQueue),
    candidates: &'a [Candidate],
    (rescore, omitted, cutoffs): (
        Option<&HashMap<String, PercolatorPsm>>,
        Option<&HashSet<String>>,
        Option<&output::Cutoffs>,
    ),
    include_decoys: bool,
) -> (i64, Vec<Hit<'a>>) {
    let s = &collector.settings;
    let mut rows = spectrum_rows(collector, spectrum, candidates);
    let unscored_best = rescore.is_none().then(|| best_ranks(&rows));
    let mut psm_index: i64 = 0;
    rows.retain_mut(|(_, hit)| {
        let rescored = rescore.map(|m| m.get(&hit.spec_id));
        if omitted.is_some_and(|o| o.contains(&hit.spec_id))
            || (!hit.cand.is_decoy && matches!(rescored, Some(None)))
        {
            return false;
        }
        hit.psm_index = psm_index;
        psm_index += 1;
        if hit.cand.is_decoy && !include_decoys {
            return false;
        }
        match rescored {
            Some(Some(r)) => {
                let cutoff = cutoffs.map_or(s.psm_fdr, |c| c.or(&hit.spec_id, s.psm_fdr));
                (hit.q_value, hit.pep) = (Some(r.q_value), Some(r.pep));
                let rejected = r.q_value > cutoff || s.pep_cap.is_some_and(|c| r.pep > c);
                !rejected
            }
            Some(None) => false,
            None => true,
        }
    });
    let best = unscored_best.unwrap_or_else(|| best_ranks(&rows));
    let hits = rows
        .into_iter()
        .filter(|(rank, hit)| is_best(&best, *rank, hit))
        .map(|(_, hit)| hit)
        .collect();
    (psm_index, hits)
}

pub(super) fn peptidoform_of(cand: &Candidate) -> String {
    output::qpx::peptidoform_string(cand)
}

pub(super) fn modifications_of(cand: &Candidate) -> Vec<ModRecord> {
    cand.peptide
        .residues
        .iter()
        .enumerate()
        .flat_map(|(i, aa)| ModRecord::of_residue(i, cand.peptide.residues.len(), aa))
        .collect()
}

pub(super) type ProteinPos = output::ProteinPosition;

pub(super) fn proteins_of(
    psm: &PsmMatch,
    candidates: &[Candidate],
    index: &SearchIndex,
) -> Vec<ProteinPos> {
    let mut out: Vec<ProteinPos> = Vec::new();
    for &ci in &psm.candidate_idxs {
        let c = &candidates[ci as usize];
        let acc = match index.protein_at(c.protein_index) {
            Some(p) => p.accession.clone(),
            None => format!("PROT_{}", c.protein_index),
        };
        if out.iter().any(|(a, ..)| *a == acc) {
            continue;
        }
        let start = c.start_offset_in_protein as i32 + 1;
        let end = start + c.peptide.length() as i32 - 1;
        out.push((
            acc,
            Some(start),
            Some(end),
            Some((c.peptide.pre as char).to_string()),
            Some((c.peptide.post as char).to_string()),
        ));
    }
    out
}

pub(super) fn sole_protein(hit: &Hit<'_>, candidates: &[Candidate]) -> Option<u32> {
    let mut proteins = hit
        .psm
        .candidate_idxs
        .iter()
        .map(|&ci| candidates[ci as usize].protein_index);
    let first = proteins.next()?;
    proteins.all(|p| p == first).then_some(first as u32)
}

/// The hits of run `run_idx` that its quant table holds. With reporter ions the co-isolated
/// PSMs are left out: their scans' precursor and reporter ions belong to the recorded one.
pub(super) fn table_hits<'h, 'a>(
    collector: &QuantCollector,
    hits: &'h [Hit<'a>],
    run_idx: usize,
) -> Vec<&'h Hit<'a>> {
    if collector.settings.plex.is_some() {
        isobaric_hits(hits, run_idx).collect()
    } else {
        hits.iter().filter(|h| h.run_idx == run_idx).collect()
    }
}

/// The hits of run `run_idx` whose reporter ions are read: those of the recorded precursors.
pub(super) fn isobaric_hits<'h, 'a>(
    hits: &'h [Hit<'a>],
    run_idx: usize,
) -> impl Iterator<Item = &'h Hit<'a>> {
    hits.iter()
        .filter(move |h| h.run_idx == run_idx && !h.co_isolated)
}

pub(super) fn quant_id(
    hit: &Hit<'_>,
    run: &RunCapture,
    spec: &Spectrum,
    candidates: &[Candidate],
    index: &SearchIndex,
) -> QuantId {
    let z = hit.psm.charge_used.max(1) as f64;
    let precursor_mz = hit.psm.precursor_mz_override.unwrap_or(spec.precursor_mz);
    let observed_mz = precursor_mz - ISOTOPE * (hit.psm.isotope_offset as f64) / z;
    let calculated_mz = hit.cand.peptide.mass() / z + PROTON;
    QuantId {
        file_idx: hit.run_idx,
        run: run.stem.clone(),
        spec_id: hit.spec_id.clone(),
        scan: spec.scan.unwrap_or(0),
        rt_seconds: spec.rt_seconds,
        sequence: output::qpx::bare_sequence(hit.cand),
        peptidoform: peptidoform_of(hit.cand),
        modifications: modifications_of(hit.cand),
        charge: hit.psm.charge_used,
        proteins: proteins_of(&hit.psm, candidates, index)
            .into_iter()
            .map(|(a, ..)| a)
            .collect(),
        is_decoy: hit.cand.is_decoy,
        calculated_mz,
        observed_mz,
        q_value: hit.q_value,
        pep: hit.pep,
        missed_cleavages: None,
        psm_index: hit.psm_index,
    }
}

pub(super) fn base_record(
    id: &QuantId,
    proteins: Vec<ProteinPos>,
    feature_id: i64,
) -> FeatureRecord {
    let mass_error_ppm = if id.calculated_mz > 0.0 {
        Some(((id.observed_mz - id.calculated_mz) / id.calculated_mz * 1e6) as f32)
    } else {
        None
    };
    let mut additional_scores: Vec<(String, f64, bool)> = Vec::new();
    if let Some(q) = id.q_value {
        additional_scores.push(("psm_q_value".into(), q, false));
    }
    FeatureRecord {
        feature_id,
        sequence: id.sequence.clone(),
        peptidoform: id.peptidoform.clone(),
        modifications: id.modifications.clone(),
        charge: id.charge as i16,
        pep: id.pep,
        is_decoy: id.is_decoy,
        calculated_mz: id.calculated_mz as f32,
        observed_mz: id.observed_mz as f32,
        mass_error_ppm,
        additional_scores,
        run_file_name: id.run.clone(),
        cv_params: Vec::new(),
        scan: if id.scan > 0 {
            vec![id.scan]
        } else {
            Vec::new()
        },
        rt: id.rt_seconds.map(|t| t as f32),
        missed_cleavages: id.missed_cleavages,
        intensities: Vec::new(),
        additional_intensities: Vec::new(),
        proteins,
        id_run_file_name: Some(id.run.clone()),
        rt_start: None,
        rt_stop: None,
        psm_ids: vec![id.psm_index],
        mbr: None,
        group: None,
    }
}

pub(super) fn is_confident(row: &LfqRow, s: &QuantSettings) -> bool {
    row.feature_q_value.is_some_and(|q| q <= s.feature_fdr)
        && row.feature.cosine >= s.lfq_params.min_cosine
}
