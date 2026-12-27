//! Glycopeptide quantification: targets from the identified glycopeptides, their MS1
//! measurement, transfers between runs, q-values and the output tables.

mod mbr;
mod measure;
mod tables;

use std::path::{Path, PathBuf};

use glyco::glycan::first::GlycanCore;
use model::mass::{ISOTOPE, PROTON};
use model::spectrum::Spectrum;
use model::Tolerance;
use output::glycopeptides::pin::select_emitted_hits;
use quant::formula::Formula;
use quant::lfq::{competition_score, FeatureQuant, LfqParams, LfqTarget};
use quant::tdc::{picked_qvalues, Pair};
use search::candidates::Candidate;
use search::glycopeptides::GlycoSpectrumResult;
use search::index::SearchIndex;

use super::rescoring::Rescored;
use crate::cli::Cli;
use crate::quant::run::RunMs1;
use mbr::{build_transfers, dump_match_training, keep_confident_donors, Alignment, TransferCounts};
use measure::{
    build_match_references, extracted_envelope, measure, measure_transfers, Measurement,
};
use tables::{
    composition_label, output_path, proteins_of, site_label, write_feature_table,
    write_rollup_tables,
};

const ISOTOPE_COVERAGE: f64 = 0.95;

const MIN_ISOTOPES: usize = 4;
const MAX_ISOTOPES: usize = 14;

const ENVELOPE_ISOTOPES: usize = 28;

const DEFAULT_RT_WINDOW_S: f64 = 120.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Evidence {
    Identified,
    Transferred,
}

impl Evidence {
    fn as_str(self) -> &'static str {
        match self {
            Evidence::Identified => "Identified",
            Evidence::Transferred => "Transferred",
        }
    }
}

#[derive(Debug, Clone)]
struct Target {
    run_idx: usize,
    run: String,
    spec_id: String,
    scan: i32,
    evidence: Evidence,
    /// The Percolator q-value of the identifying PSM; `None` for a transfer.
    id_q: Option<f64>,
    /// The Percolator score of the identifying PSM.
    id_score: f64,
    window_s: f64,
    search_s: f64,
    donor: Option<usize>,
    /// A decoy peptide, measured and transferred like a target to stand for a wrong
    /// identity, and never reported.
    identity_decoy: bool,
    peptide: String,
    glycan: String,
    topology: String,
    site: String,
    proteins: String,
    charge: u8,
    isotope_offset: i8,
    mono_mz: f64,
    theo_mz: f64,
    ppm: f64,
    anchor_rt: f64,
    /// The FAIMS voltage of the identifying spectrum.
    faims_cv: Option<f32>,
    envelope: Vec<f64>,
}

impl Target {
    fn lfq_target(&self) -> LfqTarget {
        LfqTarget {
            mono_mz: self.mono_mz,
            charge: self.charge,
            anchor_rt: self.anchor_rt,
            envelope: self.envelope.clone(),
            isotope_share: 1.0,
        }
    }
}

struct FeatureRow {
    target: Target,
    feature: Option<FeatureQuant>,
    decoy: Option<FeatureQuant>,
    score: Option<f32>,
    q: Option<f64>,
    match_score: Option<f32>,
    decoy_match: Option<f32>,
}

/// The glycopeptide search whose identifications are quantified.
pub(crate) struct Searched<'a> {
    pub(crate) spectra: &'a [Spectrum],
    pub(crate) results: &'a [GlycoSpectrumResult],
    pub(crate) candidates: &'a [Candidate],
    pub(crate) index: &'a SearchIndex,
    pub(crate) rescored: &'a Rescored,
}

struct Settings {
    params: LfqParams,
    psm_fdr: f64,
    transfer_fdr: f64,
    core: GlycanCore,
    mbr: bool,
    match_train: Option<PathBuf>,
}

impl Settings {
    fn from_cli(cli: &Cli) -> Self {
        Self {
            params: LfqParams {
                tol: cli.lfq_tol.unwrap_or(Tolerance::Ppm(10.0)),
                rt_window_s: cli.lfq_rt_window.unwrap_or(DEFAULT_RT_WINDOW_S),
                gaussian_width_s: cli.lfq_gaussian_width,
                min_cosine: cli.lfq_min_cosine as f32,
                ..LfqParams::default()
            },
            psm_fdr: cli.psm_fdr(),
            transfer_fdr: cli.coarse_transfer_fdr(),
            core: cli.glyco_core.into(),
            mbr: cli.mbr,
            match_train: cli.glyco_mbr_match_train.clone(),
        }
    }
}

pub(crate) fn run(
    glyco_pin_path: &Path,
    searched: &Searched<'_>,
    runs: &[RunMs1<'_>],
    cli: &Cli,
) -> Result<(), String> {
    let settings = Settings::from_cli(cli);
    log::info!(
        target: "glyco-quant",
        "intact glycopeptides from MS1 (tol {}, rt window ±{} s, {MIN_ISOTOPES}-\
         {MAX_ISOTOPES} isotopes, min cosine {}, transfer FDR {}, monoisotopic intensity)",
        match settings.params.tol {
            Tolerance::Ppm(v) => format!("{v} ppm"),
            Tolerance::Da(v) => format!("{v} Da"),
        },
        settings.params.rt_window_s,
        settings.params.min_cosine,
        settings.transfer_fdr
    );
    let targets = build_targets(searched, runs, &settings);
    let matched = targets.iter().filter(|t| !t.identity_decoy).count();
    if matched == 0 {
        log::warn!(
            target: "glyco-quant",
            "nothing to quantify: the PIN has no emitted hit with a resolved \
             glycan composition and a precursor retention time"
        );
        return write_empty_tables(glyco_pin_path, runs, &settings);
    }
    let (mut targets, mut decoys): (Vec<Target>, Vec<Target>) =
        keep_identified(targets, searched.rescored, settings.psm_fdr)
            .into_iter()
            .partition(|t| !t.identity_decoy);
    log::info!(
        target: "glyco-quant",
        "{} of {matched} glycopeptide spectrum matches are identified at q <= {}",
        targets.len(),
        settings.psm_fdr
    );
    if targets.is_empty() {
        log::warn!(
            target: "glyco-quant",
            "nothing to quantify: no glycopeptide is identified at q <= {}",
            settings.psm_fdr
        );
        return write_empty_tables(glyco_pin_path, runs, &settings);
    }
    let n_targets = targets.len();
    targets.append(&mut decoys);
    let (features, mut quantified) = measure(&targets, runs, &settings, "identified")?;
    let decoys = targets.split_off(n_targets);
    let quantified_decoys = quantified.split_off(n_targets);
    let mut rows = feature_rows(targets, quantified, &settings);
    assign_qvalues(&mut rows, &settings);
    rows.extend(feature_rows(decoys, quantified_decoys, &settings));

    let run_names: Vec<&str> = runs.iter().map(|r| r.stem).collect();
    let alignment = if (settings.mbr || settings.match_train.is_some()) && runs.len() > 1 {
        Some(Alignment::build(&rows, &run_names, &settings))
    } else {
        None
    };
    if let (Some(path), Some(alignment)) = (&settings.match_train, &alignment) {
        dump_match_training(&rows, runs, &settings, alignment, path)?;
    }
    let mut transfer_counts = TransferCounts::default();
    if settings.mbr && runs.len() > 1 {
        let alignment = alignment
            .as_ref()
            .expect("alignment is built for --glyco --mbr");
        let (transfers, counts) = build_transfers(&rows, &run_names, &settings, alignment);
        transfer_counts = counts;
        if counts.candidates > 0 && transfers.len() == counts.candidates {
            log::warn!(
                target: "glyco-mbr",
                "no decoy glycopeptide passed q <= {} and could be transferred: the q-values of \
                 the transfers count wrong peaks but no wrong identifications, and may be too low",
                settings.psm_fdr
            );
        }
        let transfers = keep_confident_donors(transfers, &rows, settings.psm_fdr);
        transfer_counts.candidates = transfers.iter().filter(|t| !t.identity_decoy).count();
        log::info!(
            target: "glyco-mbr",
            "{} of {} transfers have a donor identified at q <= {} among the transfers",
            transfer_counts.candidates,
            counts.candidates,
            settings.psm_fdr
        );
        let decoy_transfers = transfers.len() - transfer_counts.candidates;
        let mut decoys_at_cut = 0;
        if !transfers.is_empty() {
            let refs = build_match_references(&rows, &transfers, runs, &settings)?;
            let (found, measured) = measure_transfers(&transfers, &refs, runs, &settings)?;
            transfer_counts.measured = found;
            let mut transfer_rows = feature_rows(transfers, measured, &settings);
            decoys_at_cut = assign_qvalues(&mut transfer_rows, &settings);
            rows.append(&mut transfer_rows);
        }
        rows.retain(|r| !r.target.identity_decoy);
        log::info!(
            target: "glyco-mbr",
            "{} run maps ({} anchors); {} transfers attempted, {} measured, \
             {} accepted; {decoys_at_cut} of {decoy_transfers} transfers of decoy \
             glycopeptides reach their scores and count as wrong identifications",
            transfer_counts.maps,
            transfer_counts.anchors,
            transfer_counts.candidates,
            transfer_counts.measured,
            rows.iter()
                .filter(|r| r.target.evidence == Evidence::Transferred && accepted(r, &settings))
                .count()
        );
    } else if settings.mbr {
        log::info!(target: "glyco-mbr", "--mbr needs two or more runs; nothing to transfer");
    } else if runs.len() > 1 {
        log::info!(
            target: "glyco-mbr",
            "match-between-runs is off; pass --mbr to transfer identified \
             glycopeptides into runs that did not identify them"
        );
    }

    write_feature_table(&output_path(glyco_pin_path, "lfq"), &rows, &settings)?;
    let kept = write_rollup_tables(glyco_pin_path, &rows, &run_names, &settings)?;
    let count_evidence = |evidence: Evidence| {
        rows.iter()
            .filter(|r| r.target.evidence == evidence && accepted(r, &settings))
            .count()
    };
    log::info!(
        target: "glyco-quant",
        "quantified {} features from {} targets; {} accepted ({} identified; \
         {} transferred at feature q <= {}); {} glycopeptides, {} \
         glycoform-site spectra across {} runs",
        features + transfer_counts.measured,
        rows.len(),
        count_evidence(Evidence::Identified) + count_evidence(Evidence::Transferred),
        count_evidence(Evidence::Identified),
        count_evidence(Evidence::Transferred),
        settings.transfer_fdr,
        kept.glycopeptides,
        kept.sites,
        runs.len()
    );
    Ok(())
}

/// Writes every quantity table without rows, in the place of those of an earlier run.
fn write_empty_tables(
    glyco_pin_path: &Path,
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<(), String> {
    let run_names: Vec<&str> = runs.iter().map(|r| r.stem).collect();
    write_feature_table(&output_path(glyco_pin_path, "lfq"), &[], settings)?;
    write_rollup_tables(glyco_pin_path, &[], &run_names, settings).map(|_| ())
}

/// The targets whose PSM Percolator accepts at `fdr`, each with its q-value, and the decoys
/// that pass the same cut. The other targets would be measured on a wrong peptide or glycan,
/// and would align runs and donate transfers.
fn keep_identified(targets: Vec<Target>, rescored: &Rescored, fdr: f64) -> Vec<Target> {
    targets
        .into_iter()
        .filter_map(|mut t| {
            let psms = if t.identity_decoy {
                &rescored.decoys
            } else {
                &rescored.targets
            };
            let psm = psms.get(&t.spec_id)?;
            t.id_q = Some(psm.q_value);
            t.id_score = psm.score.unwrap_or(f64::NEG_INFINITY);
            (psm.q_value <= fdr).then_some(t)
        })
        .collect()
}

/// The emitted glycopeptide matches as quantification targets, with the decoy ones when
/// `--mbr` transfers between runs.
fn build_targets(searched: &Searched<'_>, runs: &[RunMs1<'_>], settings: &Settings) -> Vec<Target> {
    let Searched {
        spectra,
        results,
        candidates,
        index,
        ..
    } = *searched;
    let with_decoys = settings.mbr && runs.len() > 1;
    let mut out = Vec::new();
    let (mut no_rt, mut no_glycan, mut decoy_rows) = (0usize, 0usize, 0usize);
    for result in results {
        let spec_idx = result.spectrum_idx;
        let Some(spec) = spectra.get(spec_idx) else {
            continue;
        };
        let Some(anchor_rt) = spec.rt_seconds else {
            no_rt += 1;
            continue;
        };
        let Some(run_idx) = runs.iter().position(|r| r.span.contains(&spec_idx)) else {
            continue;
        };
        let spec_id = if spec.title.is_empty() {
            format!("scan={}", spec.scan.unwrap_or(0))
        } else {
            spec.title.clone()
        };
        let scan = spec.scan.unwrap_or(0);
        for hit_idx in select_emitted_hits(&result.hits, true, true) {
            let hit = &result.hits[hit_idx];
            let cand_idx = hit.psm.primary_candidate_idx() as usize;
            let Some(cand) = candidates.get(cand_idx) else {
                continue;
            };
            if cand.is_decoy {
                decoy_rows += 1;
                if !with_decoys {
                    continue;
                }
            }
            let Some(comp) = hit.glycan_key.glycan.as_ref() else {
                no_glycan += usize::from(!cand.is_decoy);
                continue;
            };
            let charge = hit.psm.charge_used.max(1);
            let z = charge as f64;
            let intact_mass = cand.peptide.mass() + comp.mass;
            let theo_mz = intact_mass / z + PROTON;
            let offset = hit.psm.isotope_offset.max(0) as usize;
            let mut formula = peptide_formula(cand);
            formula.add(Formula::glycan(
                comp.hex,
                comp.hexnac,
                comp.fuc,
                comp.neuac,
                comp.neugc,
            ));
            let envelope = extracted_envelope(&formula.envelope(ENVELOPE_ISOTOPES));
            let observed_mono_mz = spec.precursor_mz - offset as f64 * ISOTOPE / z;
            let ppm = (theo_mz - observed_mono_mz) / theo_mz * 1e6;
            let residues: Vec<u8> = cand.peptide.residues.iter().map(|aa| aa.residue).collect();
            out.push(Target {
                run_idx,
                run: runs[run_idx].stem.to_string(),
                spec_id: format!("{}_glyco_{}_{}", spec_id, scan, hit_idx + 1),
                scan,
                evidence: Evidence::Identified,
                id_q: None,
                id_score: f64::NEG_INFINITY,
                window_s: settings.params.rt_window_s,
                search_s: 0.0,
                donor: None,
                identity_decoy: cand.is_decoy,
                peptide: cand.peptide.to_string(),
                glycan: composition_label(comp),
                topology: comp.tree.canonical(),
                site: site_label(&residues, cand.peptide.post, settings.core),
                proteins: proteins_of(&hit.psm, candidates, index),
                charge,
                isotope_offset: hit.psm.isotope_offset,
                mono_mz: theo_mz,
                theo_mz,
                ppm,
                anchor_rt,
                faims_cv: runs[run_idx].faims_cv(&spec.title),
                envelope,
            });
        }
    }
    if no_rt > 0 {
        log::warn!(
            target: "glyco-quant",
            "{no_rt} spectra have no retention time and are not quantified \
             (their XIC anchor would be undefined)"
        );
    }
    if no_glycan > 0 {
        log::warn!(
            target: "glyco-quant",
            "{no_glycan} emitted hits carry no enumerated glycan composition \
             and are not quantified (their intact precursor mass is unknown)"
        );
    }
    if decoy_rows > 0 {
        log::info!(
            target: "glyco-quant",
            "{decoy_rows} emitted rows are decoy-backbone hits and are not \
             reported (the PIN carries them for Percolator{})",
            if with_decoys {
                "; those at --psm-fdr are transferred to count wrong identifications"
            } else {
                ""
            }
        );
    }
    out
}

fn peptide_formula(cand: &Candidate) -> Formula {
    Formula::peptide(
        cand.peptide
            .residues
            .iter()
            .map(|aa| (aa.residue, aa.mod_.as_ref().map_or(0.0, |m| m.mass_delta))),
    )
}

fn params_of(row: &FeatureRow, settings: &Settings) -> LfqParams {
    LfqParams {
        rt_window_s: row.target.window_s,
        ..settings.params.clone()
    }
}

/// The score `feature` competes with: its match score where the match scorer placed it, else
/// its feature score. `None` without a feature or below `--lfq-min-cosine`, for a target and
/// its decoy alike.
fn eligible_score(
    feature: Option<&FeatureQuant>,
    match_score: Option<f32>,
    params: &LfqParams,
    max_apex: f32,
) -> Option<f32> {
    let score = competition_score(feature?, params, max_apex)?;
    Some(match_score.unwrap_or(score))
}

fn feature_rows(
    targets: Vec<Target>,
    quantified: Vec<Measurement>,
    settings: &Settings,
) -> Vec<FeatureRow> {
    debug_assert_eq!(targets.len(), quantified.len());
    let max_apex = quantified
        .iter()
        .flat_map(|m| [m.feature.as_ref(), m.decoy.as_ref()])
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    targets
        .into_iter()
        .zip(quantified)
        .map(|(target, m)| {
            let params = LfqParams {
                rt_window_s: target.window_s,
                ..settings.params.clone()
            };
            let score = eligible_score(m.feature.as_ref(), m.match_score, &params, max_apex);
            FeatureRow {
                target,
                feature: m.feature,
                decoy: m.decoy,
                score,
                q: None,
                match_score: m.match_score,
                decoy_match: m.decoy_match,
            }
        })
        .collect()
}

/// The pair `row` competes as: its score against that of its twin. A transfer of a decoy
/// peptide that beats its twin is a wrong identity that would be accepted, so it counts as a
/// decoy win; one that loses would be rejected and counts as nothing.
fn competition_pair(row: &FeatureRow, settings: &Settings, max_apex: f32) -> Pair {
    let twin = eligible_score(
        row.decoy.as_ref(),
        row.decoy_match,
        &params_of(row, settings),
        max_apex,
    );
    if row.target.identity_decoy {
        return Pair {
            target: None,
            decoy: row.score.filter(|&s| twin.is_none_or(|t| s > t)),
        };
    }
    Pair {
        target: row.score,
        decoy: twin,
    }
}

/// Gives each target of `rows` the q-value of their competition. Returns how many decoy
/// peptides score at least as high as the lowest accepted target.
fn assign_qvalues(rows: &mut [FeatureRow], settings: &Settings) -> usize {
    let max_apex = rows
        .iter()
        .flat_map(|r| [r.feature.as_ref(), r.decoy.as_ref()])
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    let pairs: Vec<Pair> = rows
        .iter()
        .map(|r| competition_pair(r, settings, max_apex))
        .collect();
    for (row, q) in rows.iter_mut().zip(picked_qvalues(&pairs)) {
        row.q = q;
    }
    let lowest = rows
        .iter()
        .filter(|r| !r.target.identity_decoy && accepted(r, settings))
        .filter_map(|r| r.score)
        .fold(f32::INFINITY, f32::min);
    rows.iter()
        .zip(&pairs)
        .filter(|(r, p)| r.target.identity_decoy && p.decoy.is_some_and(|s| s >= lowest))
        .count()
}

fn accepted(row: &FeatureRow, settings: &Settings) -> bool {
    if row.feature.is_none() {
        return false;
    }
    match row.target.evidence {
        Evidence::Identified => row.score.is_some(),
        Evidence::Transferred => row.q.is_some_and(|q| q <= settings.transfer_fdr),
    }
}

#[cfg(test)]
#[path = "quantities/tests/quantities.rs"]
mod tests;

#[cfg(test)]
#[path = "quantities/tests/study.rs"]
mod study;
