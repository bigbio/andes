//! `--predict novo`: the de novo decoder's PIN columns, filled one run at a time.
//!
//! Each PSM is scored twice, against its own spectrum and against a comparison spectrum of the
//! same run, and what reaches the PIN is the difference (see `onnx_infer::novo`). The comparison
//! spectra of a run are encoded once and shared by every PSM in their precursor-mass bin, so the
//! encoder is run a handful of times per run rather than once per PSM.

use std::path::PathBuf;

use model::mass::PROTON;
use model::spectrum::Spectrum;
use onnx_infer::novo::{self, Encoded, NovoModel, Peaks, Precursor};
use onnx_infer::{BackendKind, BackendOptions};
use rayon::prelude::*;
use search::candidates::Candidate;
use search::psm::TopNQueue;

use crate::cli::{Cli, PredictorBackend};

/// Directory of the exported decoder inside `--predictor-models`.
const MODEL_DIR: &str = "novo";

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

/// The neutral precursor mass the decoder was trained on, or `NaN` when the scan records no
/// usable charge: such a scan is left out of the comparison panel and gets no feature.
fn precursor_mass(spectrum: &Spectrum) -> f64 {
    match spectrum.precursor_charge {
        Some(charge) if charge > 0 && spectrum.precursor_mz > 0.0 => {
            (spectrum.precursor_mz - PROTON) * f64::from(charge)
        }
        _ => f64::NAN,
    }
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
    let masses: Vec<f64> = spectra
        .iter()
        .enumerate()
        .map(|(i, s)| {
            if queues.get(i).is_some_and(|q| !q.is_empty()) && !s.is_empty() {
                precursor_mass(s)
            } else {
                f64::NAN
            }
        })
        .collect();
    let panel = novo::panel(&masses);
    if panel.len() < 2 {
        log::info!(
            target: "novo",
            "run has {} scan(s) the decoder can compare against; its columns stay empty",
            panel.len()
        );
        return Ok(0);
    }
    let mut encoder = model.share().map_err(|e| format!("--predict novo: {e}"))?;
    let mut comparisons = Vec::with_capacity(panel.len());
    for &idx in &panel {
        let (mz, intensity) = novo::prepare(&spectra[idx].peaks);
        comparisons.push(
            encoder
                .encode(Peaks {
                    mz: &mz,
                    intensity: &intensity,
                })
                .map_err(|e| format!("--predict novo: encoding a comparison spectrum: {e}"))?,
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
                let scan = Scan {
                    spectrum: &spectra[idx],
                    masses: &masses,
                    panel: &panel,
                    comparisons: &comparisons,
                    idx,
                };
                if let Err(e) = score_scan(model, &scan, queue, candidates, &scored) {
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

/// One scan and the run-level tables it is scored against.
struct Scan<'a> {
    spectrum: &'a Spectrum,
    masses: &'a [f64],
    panel: &'a [usize],
    comparisons: &'a [Encoded],
    idx: usize,
}

fn score_scan(
    model: &mut NovoModel,
    scan: &Scan<'_>,
    queue: &mut TopNQueue,
    candidates: &[Candidate],
    scored: &std::sync::atomic::AtomicUsize,
) -> Result<(), String> {
    if queue.is_empty() {
        return Ok(());
    }
    let Some(against) = novo::reference(scan.panel, scan.masses, scan.idx) else {
        return Ok(());
    };
    let Some(against) = scan
        .panel
        .iter()
        .position(|&p| p == against)
        .map(|at| &scan.comparisons[at])
    else {
        return Ok(());
    };
    let spectrum = scan.spectrum;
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
            mass_da: (spectrum.precursor_mz - PROTON) * f64::from(psm.charge_used),
            charge: u32::from(psm.charge_used),
        };
        match novo::score(model, &own, against, precursor, &peptide) {
            Ok(score) => {
                psm.features.novo_total_gain = score.total;
                psm.features.novo_mean_gain = score.mean;
                psm.features.novo_min_gain = score.min;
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
