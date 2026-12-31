//! `--predict novo`: the de novo decoder's PIN columns, filled one run at a time.
//!
//! Each PSM's peptidoform is scored against its own spectrum by teacher forcing, and the
//! log-probability the decoder gives it reaches the PIN as a total and as a mean per token (see
//! `onnx_infer::novo`). A scan is encoded once and every PSM of that scan is scored against that
//! one encoding.

use std::path::PathBuf;

use model::mass::{ISOTOPE, PROTON};
use model::spectrum::Spectrum;
use onnx_infer::novo::{self, NovoModel, Peaks, Precursor};
use onnx_infer::{BackendKind, BackendOptions};
use rayon::prelude::*;
use search::candidates::Candidate;
use search::psm::TopNQueue;

use crate::cli::{Cli, PredictorBackend};

/// Directory of the exported decoder inside `--predictor-models`.
pub(crate) const MODEL_DIR: &str = "novo";

/// Loads the decoder named by `--predictor-models`, or explains what is missing.
pub(crate) fn load(cli: &Cli) -> Result<NovoModel, String> {
    let dir: PathBuf = cli
        .predictor_models
        .as_deref()
        .ok_or_else(|| {
            format!(
                "--predict novo reads an exported de novo decoder: pass --predictor-models DIR, \
                 a directory holding {MODEL_DIR}/ with {}, {} and {}",
                novo::ENCODER_FILE,
                novo::DECODER_FILE,
                novo::MANIFEST_FILE
            )
        })?
        .join(MODEL_DIR);
    let kind = match cli.predictor_backend {
        PredictorBackend::Tract => BackendKind::Tract,
        PredictorBackend::Ort => BackendKind::Ort,
    };
    NovoModel::load_with(&dir, kind, &BackendOptions::default())
        .map_err(|e| format!("--predict novo: {e}"))
}

/// Fills the decoder's features for every run of the search, in place.
pub(crate) fn populate_per_run(
    model: &NovoModel,
    spectra: &[Spectrum],
    queues: &mut [TopNQueue],
    candidates: &[Candidate],
    run_ends: &[usize],
) -> Result<(), String> {
    let began = std::time::Instant::now();
    let mut start = 0;
    let last = spectra.len();
    let mut scored = 0;
    for &end in run_ends.iter().chain(std::iter::once(&last)) {
        let end = end.min(spectra.len()).max(start);
        if end > start {
            scored += populate(
                model,
                &spectra[start..end],
                &mut queues[start..end],
                candidates,
            )?;
        }
        start = end;
    }
    if scored == 0 && queues.iter().any(|q| !q.is_empty()) {
        return Err(
            "--predict novo: not one PSM of the search could be scored, so every novo \
                    column would be written as a zero"
                .into(),
        );
    }
    let seconds = began.elapsed().as_secs_f64();
    let threads = rayon::current_num_threads();
    let per_psm = if scored > 0 {
        1000.0 * seconds * threads as f64 / scored as f64
    } else {
        0.0
    };
    log::info!(
        target: "novo",
        "scored {} PSM(s) in {seconds:.1} s on {threads} thread(s), {per_psm:.1} ms of CPU per PSM",
        output::statistics::thousands(scored)
    );
    Ok(())
}

fn populate(
    model: &NovoModel,
    spectra: &[Spectrum],
    queues: &mut [TopNQueue],
    candidates: &[Candidate],
) -> Result<usize, String> {
    if queues.iter().any(|q| !q.is_empty()) && spectra.iter().all(|s| s.is_empty()) {
        return Err(
            "--predict novo: the run's spectra carry no peaks at the point the PIN is \
                    written, so none of them can be encoded"
                .into(),
        );
    }
    let mut workers: Vec<NovoModel> = Vec::new();
    for _ in 0..rayon::current_num_threads().min(queues.len()).max(1) {
        workers.push(model.share().map_err(|e| format!("--predict novo: {e}"))?);
    }
    let per_worker = queues.len().div_ceil(workers.len()).max(1);
    let scored = std::sync::atomic::AtomicUsize::new(0);

    let failures: Vec<String> = queues
        .par_chunks_mut(per_worker)
        .zip(workers.par_iter_mut())
        .enumerate()
        .flat_map(|(chunk, (queues, model))| {
            let base = chunk * per_worker;
            let mut failed = Vec::new();
            for (offset, queue) in queues.iter_mut().enumerate() {
                let idx = base + offset;
                if let Err(e) = score_scan(model, &spectra[idx], queue, candidates, &scored) {
                    failed.push(e);
                    break;
                }
            }
            failed
        })
        .collect();
    match failures.first() {
        Some(first) => Err(first.clone()),
        None => Ok(scored.load(std::sync::atomic::Ordering::Relaxed)),
    }
}

/// The neutral precursor mass the decoder is conditioned on: the same quantity the PIN's `ExpMass`
/// and `dm` are computed from, so the decoder reads the precursor the rest of the run scored this
/// PSM against.
///
/// Two corrections the spectrum's own `precursor_mz` does not carry. A search that replaces a
/// precursor (the glyco complement offset, the crosslink snap to the dominant MS1 peak) records
/// the replacement on the PSM, and every output writer resolves it. A PSM matched at an isotope
/// offset was selected against a precursor whose monoisotope was misassigned by that many isotope
/// spacings, so without the correction the decoder would be told a mass that disagrees with the
/// peptidoform it is scoring by about one dalton per spacing, a peptidoform the decoder is being
/// shown in full. The decoder was trained on precursor masses that match their peptide to within
/// the instrument's error, so the measured mass is kept and only the misassignment removed.
fn precursor_mass(psm: &search::psm::PsmMatch, spectrum: &Spectrum) -> f64 {
    let charge = f64::from(psm.charge_used);
    let precursor_mz = psm.precursor_mz_override.unwrap_or(spectrum.precursor_mz);
    (precursor_mz - PROTON) * charge - f64::from(psm.isotope_offset) * ISOTOPE
}

fn score_scan(
    model: &mut NovoModel,
    spectrum: &Spectrum,
    queue: &mut TopNQueue,
    candidates: &[Candidate],
    scored: &std::sync::atomic::AtomicUsize,
) -> Result<(), String> {
    if queue.is_empty() {
        return Ok(());
    }
    let (mz, intensity) = novo::prepare(&spectrum.peaks);
    if mz.is_empty() {
        return Ok(());
    }
    let own = model
        .encode(Peaks {
            mz: &mz,
            intensity: &intensity,
        })
        .map_err(|e| format!("--predict novo: encoding a spectrum: {e}"))?;
    let mut failure = None;
    queue.fill_post_topn(|psm| {
        if failure.is_some() {
            return;
        }
        let cand = &candidates[psm.primary_candidate_idx() as usize];
        let Some(peptide) = peptide_of(cand) else {
            return;
        };
        let precursor = Precursor {
            mass_da: precursor_mass(psm, spectrum),
            charge: u32::from(psm.charge_used),
        };
        match novo::score(model, &own, precursor, &peptide) {
            Ok(score) => {
                psm.features.novo_log_prob = score.total;
                psm.features.novo_mean_log_prob = score.mean;
                psm.features.novo_scored = score.present;
                if score.present {
                    scored.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
            }
            Err(e) => failure = Some(format!("--predict novo: scoring a peptidoform: {e}")),
        }
    });
    match failure {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// The candidate's peptidoform in the form the tokeniser reads. `Peptide` writes itself with its
/// flanking residues and its modifications as mass deltas (`K.M+15.99491PEPK.D`), which is what
/// `from_andes` reads; `from_proforma` reads the bracketed accession form and rejects this one.
fn peptide_of(candidate: &Candidate) -> Option<onnx_infer::rt::RtPeptide> {
    onnx_infer::rt::RtPeptide::from_andes(&candidate.peptide.to_string())
}

#[cfg(test)]
#[path = "tests/novo.rs"]
mod tests;
