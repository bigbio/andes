//! The `novo` stage: the decoder sequences the spectra the database stages leave unexplained, and
//! the candidates it proposes are searched as a database of their own.
//!
//! The stage brings no scorer, no decoy generator and no FDR estimate with it. What it brings is a
//! database: the sequences the decoder proposes, one FASTA entry each. Everything after that is
//! the search every other stage runs, with the run's own decoy strategy, scorer, PIN columns and
//! rescorer, so a de novo candidate reaches the combiner as the rows of any other stage and needs
//! nothing new there.
//!
//! The candidates carry no modifications into the database. The decoder proposes them, and they
//! decide which sequence explains the precursor mass, but a FASTA holds residues alone; the run's
//! own fixed and variable modifications then decide which peptidoforms are searched. The decoder
//! also has no I token, because I and L weigh the same and no spectrum separates them: a candidate
//! writes L wherever the peptide may hold either, and its fragment masses are the same either way.
//!
//! The entries are built from the very spectra they are searched against, which the database
//! stages are not. Their decoys are drawn from them and so were never selected against a spectrum,
//! while the targets were; whether that asymmetry holds the stage's q-values up is measured on
//! entrapment, not assumed here.

use std::collections::{HashMap, HashSet};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use model::mass::PROTON;
use model::tolerance::Tolerance;
use model::Spectrum;
use onnx_infer::novo::{self, Beam, NovoModel, Peaks, Precursor};
use output::statistics::thousands;
use rayon::prelude::*;

use super::combine::{row_sets, Scans, StageRows};

/// Accession prefix of a candidate entry, which becomes `novo_<n>`. It reaches the combined
/// table's `proteinIds` column through the search and the rescorer, where it says the row was
/// sequenced rather than taken from a protein the run was given.
pub(crate) const PROTEIN: &str = "novo";

/// Candidates the decoder proposes per spectrum, and the live sequences its beam carries.
pub(crate) const BEAM_WIDTH: usize = novo::BEAM_WIDTH;

/// Fewest peaks a spectrum must hold to be sequenced. Below this the encoder has too little to
/// work from and the beam returns whatever the decoder's prior prefers.
pub(crate) const MIN_PEAKS: usize = 10;

/// The beam settings of the stage, from its `config` file or the built-in ones.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Settings {
    pub(crate) beam_width: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            beam_width: BEAM_WIDTH,
        }
    }
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct SettingsFile {
    beam_width: Option<usize>,
}

/// The settings in the stage's `config` file, or the built-in ones when it has none.
pub(crate) fn settings(config: Option<&Path>) -> Result<Settings, String> {
    let Some(path) = config else {
        return Ok(Settings::default());
    };
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read the novo settings {}: {e}", path.display()))?;
    let file: SettingsFile = serde_yaml::from_str(&text)
        .map_err(|e| format!("novo settings {}: {e}", path.display()))?;
    let beam_width = file.beam_width.unwrap_or(BEAM_WIDTH);
    if beam_width == 0 {
        return Err(format!(
            "novo settings {}: beam_width 0 sequences nothing",
            path.display()
        ));
    }
    Ok(Settings { beam_width })
}

/// The spectra the stages so far explain: those whose winning row is a target accepted at `fdr`.
pub(crate) fn explained(stages: &[StageRows], scans: &Scans, fdr: f64) -> HashSet<String> {
    let (kept, _) = super::arms::combine(&row_sets(stages), fdr);
    let accepted: HashSet<usize> = kept
        .iter()
        .filter(|(w, q)| w.is_target && *q <= fdr)
        .map(|(w, _)| w.scan)
        .collect();
    scans.spectra_of(&accepted)
}

/// The residues of a peptidoform written in ProForma: its modifications removed.
pub(crate) fn residues(proforma: &str) -> String {
    let mut depth = 0usize;
    let mut out = String::with_capacity(proforma.len());
    for c in proforma.chars() {
        match c {
            '[' | '(' => depth += 1,
            ']' | ')' => depth = depth.saturating_sub(1),
            'A'..='Z' if depth == 0 => out.push(c),
            _ => {}
        }
    }
    out
}

/// What the stage needs to sequence a run.
pub(crate) struct Sequencing<'a> {
    pub(crate) model: &'a NovoModel,
    /// The spectra a database stage already explains ([`explained`]); they are not sequenced.
    pub(crate) explained: &'a HashSet<String>,
    /// The run's precursor tolerance, which the beam accepts a candidate's mass within.
    pub(crate) precursor_tol: Tolerance,
    pub(crate) settings: Settings,
    pub(crate) ms_level: u32,
    /// Whether to keep what each spectrum proposed, for [`Sequenced::rank_of`]. Only the stage's
    /// provenance diagnostic reads it, so the caller asks for it when that diagnostic will run
    /// and the map is not built otherwise.
    pub(crate) track_proposals: bool,
}

/// The neutral precursor mass of a scan the decoder can sequence, or `None` when it records no
/// usable charge, holds too few peaks, or is already explained.
fn precursor_of(spectrum: &Spectrum, key: &str, seq: &Sequencing<'_>) -> Option<Precursor> {
    if seq.explained.contains(key) || spectrum.peaks.len() < MIN_PEAKS {
        return None;
    }
    match spectrum.precursor_charge {
        Some(charge) if charge > 0 && spectrum.precursor_mz > 0.0 => Some(Precursor {
            mass_da: (spectrum.precursor_mz - PROTON) * f64::from(charge),
            charge: charge as u32,
        }),
        _ => None,
    }
}

/// A sequence the decoder proposed for one spectrum, and where in that spectrum's beam it came.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Proposal {
    /// The candidate's residues, as [`write_database`] writes them.
    pub(crate) sequence: String,
    /// Mean per-token log-probability of the candidate, which is what the beam ranks by.
    pub(crate) mean: f32,
    /// Position in the beam's order, 0 for the candidate it ranked first.
    pub(crate) rank: u8,
}

/// How much of a run the decoder sequenced, and what it proposed.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct Sequenced {
    /// Spectra the stages leave unexplained and the decoder could read.
    pub(crate) sequenced: usize,
    /// Spectra the beam returned at least one candidate for.
    pub(crate) with_candidates: usize,
    /// The distinct candidate sequences, in the order they were first proposed.
    pub(crate) sequences: Vec<String>,
    /// What each spectrum proposed, keyed by [`output::pin::spectrum_key`]. The candidate database
    /// is deduplicated across the whole run, so a row of the stage's PIN can carry a sequence the
    /// decoder proposed for some other spectrum; this is what tells the two apart.
    ///
    /// `None` when [`Sequencing::track_proposals`] did not ask for it, which is not the same as a
    /// run that proposed nothing: a reader that needs the distinction must check for `None` rather
    /// than read an empty answer as evidence.
    pub(crate) proposed: Option<HashMap<String, Vec<Proposal>>>,
}

impl Sequenced {
    fn add(&mut self, sequence: String, seen: &mut HashSet<String>) {
        if seen.insert(sequence.clone()) {
            self.sequences.push(sequence);
        }
    }

    /// Whether `peptide`'s residues are a sequence the decoder proposed for `spectrum`, and the
    /// beam rank it had there. `None` when the spectrum proposed nothing that matches, which for a
    /// row of the stage's PIN means the sequence came from another spectrum's beam, and also when
    /// [`Sequencing::track_proposals`] did not ask for the proposals to be kept.
    ///
    /// The peptide is reduced by [`super::arms::sequence`], which drops the rescorer's flanking
    /// residues as well as the modifications. [`residues`] keeps the flanks, so it cannot be used
    /// on a row's peptide, only on the decoder's own output.
    pub(crate) fn rank_of(&self, spectrum: &str, peptide: &str) -> Option<u8> {
        let bare = super::arms::sequence(peptide);
        self.proposed
            .as_ref()?
            .get(spectrum)?
            .iter()
            .find(|p| p.sequence == bare)
            .map(|p| p.rank)
    }
}

/// Time between two progress lines of the stage within one input file.
const REPORT_EVERY: Duration = Duration::from_secs(300);

/// How far the decoder is through the run's files, as the log reports it: a line when a file is
/// read while others are left, and one every [`REPORT_EVERY`] in between.
struct Progress {
    files: usize,
    started: Instant,
    reported: Instant,
}

impl Progress {
    fn new(files: usize, now: Instant) -> Self {
        Progress {
            files,
            started: now,
            reported: now,
        }
    }

    fn line(&self, file: usize, sequenced: usize, now: Instant) -> String {
        let secs = now.duration_since(self.started).as_secs_f64();
        format!(
            "stage novo: file {file} of {}, {} spectra sequenced in {secs:.0} s ({:.0} per s)",
            self.files,
            thousands(sequenced),
            sequenced as f64 / secs.max(1.0)
        )
    }

    /// The line due at `now` within `file` (from 1), if [`REPORT_EVERY`] has passed since the last.
    fn within(&mut self, file: usize, sequenced: usize, now: Instant) -> Option<String> {
        (now.duration_since(self.reported) >= REPORT_EVERY).then(|| {
            self.reported = now;
            self.line(file, sequenced, now)
        })
    }

    /// The line due when `file` (from 1) has been read; `None` for the last one, whose count the
    /// stage's result states.
    fn file_read(&mut self, file: usize, sequenced: usize, now: Instant) -> Option<String> {
        (file < self.files).then(|| {
            self.reported = now;
            self.line(file, sequenced, now)
        })
    }
}

/// Sequences every spectrum of `files` the stages leave unexplained, and logs how far it is.
///
/// The candidates of all runs go into one set: a sequence proposed for two spectra is one entry,
/// and the search decides which spectra it explains.
pub(crate) fn sequence(files: &[PathBuf], seq: &Sequencing<'_>) -> Result<Sequenced, String> {
    let mut out = Sequenced {
        proposed: seq.track_proposals.then(HashMap::new),
        ..Sequenced::default()
    };
    let mut seen = HashSet::new();
    let mut workers = Workers::of(seq)?;
    let mut batch: Vec<(Spectrum, Precursor, String)> = Vec::with_capacity(BATCH);
    let mut progress = Progress::new(files.len(), Instant::now());
    for (file, path) in (1..).zip(files) {
        let (is_mzml, ..) = crate::spectra::input_format_flags(path);
        let prefix = crate::spectra::title_prefix_for(crate::spectra::title_run(path));
        let stream = crate::spectra::stream_spectra(path, is_mzml, seq.ms_level)
            .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        for spectrum in stream {
            let mut spectrum =
                spectrum.map_err(|e| format!("cannot read {}: {e}", path.display()))?;
            if let Some(prefix) = prefix.as_deref() {
                crate::spectra::prefix_spectrum_titles(std::slice::from_mut(&mut spectrum), prefix);
            }
            let key = output::pin::spectrum_key(&spectrum);
            let Some(precursor) = precursor_of(&spectrum, &key, seq) else {
                continue;
            };
            out.sequenced += 1;
            batch.push((spectrum, precursor, key));
            if batch.len() == BATCH {
                workers.run(&batch, seq, &mut out, &mut seen)?;
                batch.clear();
                if let Some(line) = progress.within(file, out.sequenced, Instant::now()) {
                    log::info!(target: "strategy", "{line}");
                }
            }
        }
        let done = out.sequenced - batch.len();
        if let Some(line) = progress.file_read(file, done, Instant::now()) {
            log::info!(target: "strategy", "{line}");
        }
    }
    workers.run(&batch, seq, &mut out, &mut seen)?;
    Ok(out)
}

/// Spectra sequenced between two merges into the candidate set. A batch is held in memory while
/// its beams run, so it is sized to the threads rather than to the run.
const BATCH: usize = 512;

/// One decoder per thread. The graphs are shared, so a worker costs its own session and not its
/// own weights.
struct Workers(Vec<NovoModel>);

impl Workers {
    fn of(seq: &Sequencing<'_>) -> Result<Self, String> {
        let mut workers = Vec::new();
        for _ in 0..rayon::current_num_threads().max(1) {
            workers.push(
                seq.model
                    .share()
                    .map_err(|e| format!("the novo stage cannot use the decoder: {e}"))?,
            );
        }
        Ok(Workers(workers))
    }

    /// Sequences `batch` across the workers and merges what they propose into `out`. The merge is
    /// in the batch's order, not the order the threads finish, so a rerun writes the same
    /// database.
    fn run(
        &mut self,
        batch: &[(Spectrum, Precursor, String)],
        seq: &Sequencing<'_>,
        out: &mut Sequenced,
        seen: &mut HashSet<String>,
    ) -> Result<(), String> {
        if batch.is_empty() {
            return Ok(());
        }
        let per_worker = batch.len().div_ceil(self.0.len()).max(1);
        let (width, tolerance) = (seq.settings.beam_width, seq.precursor_tol);
        let parts: Vec<Result<Vec<Vec<Proposal>>, String>> = batch
            .par_chunks(per_worker)
            .zip(self.0.par_iter_mut())
            .map(|(chunk, decoder)| {
                chunk
                    .iter()
                    .map(|(spectrum, precursor, _)| {
                        one(decoder, spectrum, *precursor, width, tolerance)
                    })
                    .collect()
            })
            .collect();
        let mut keys = batch.iter().map(|(_, _, key)| key);
        for part in parts {
            for proposals in part? {
                let key = keys.next();
                if proposals.is_empty() {
                    continue;
                }
                out.with_candidates += 1;
                for proposal in &proposals {
                    out.add(proposal.sequence.clone(), seen);
                }
                if let (Some(key), Some(kept)) = (key, out.proposed.as_mut()) {
                    kept.insert(key.clone(), proposals);
                }
            }
        }
        Ok(())
    }
}

/// The distinct residue sequences the decoder proposes for one spectrum, best first.
///
/// The beam settings are passed rather than taken from [`Sequencing`], which holds a borrowed
/// decoder and so cannot cross a thread boundary.
fn one(
    decoder: &mut NovoModel,
    spectrum: &Spectrum,
    precursor: Precursor,
    width: usize,
    tolerance: Tolerance,
) -> Result<Vec<Proposal>, String> {
    let (mz, intensity) = novo::prepare(&spectrum.peaks);
    if mz.is_empty() {
        return Ok(Vec::new());
    }
    let encoded = decoder
        .encode(Peaks {
            mz: &mz,
            intensity: &intensity,
        })
        .map_err(|e| format!("the novo stage cannot encode a spectrum: {e}"))?;
    let beam = Beam {
        width,
        mass_tolerance_da: tolerance.as_da(precursor.mass_da),
    };
    let found = novo::candidates(decoder, &encoded, precursor, beam)
        .map_err(|e| format!("the novo stage cannot sequence a spectrum: {e}"))?;
    let mut out: Vec<Proposal> = Vec::with_capacity(found.len());
    for candidate in &found {
        let Some(proforma) = novo::vocab::proforma(&candidate.tokens) else {
            continue;
        };
        let bare = residues(&proforma);
        if !bare.is_empty() && !out.iter().any(|p| p.sequence == bare) {
            let rank = u8::try_from(out.len()).unwrap_or(u8::MAX);
            out.push(Proposal {
                sequence: bare,
                mean: candidate.mean,
                rank,
            });
        }
    }
    Ok(out)
}

/// The accession of the entry that [`write_database`] gives the candidate `n`.
pub(crate) fn candidate_accession(n: usize) -> String {
    format!("sp|{PROTEIN}_{n}|{PROTEIN}_{n}")
}

/// Whether `accession` is one that [`candidate_accession`] gives.
pub(crate) fn is_candidate(accession: &str) -> bool {
    accession
        .strip_prefix("sp|")
        .and_then(|a| a.strip_prefix(PROTEIN))
        .is_some_and(|a| a.starts_with('_'))
}

/// Writes the candidate sequences as a FASTA at `path`, one entry each, and returns how many were
/// written. The entries are named in the order the decoder proposed them, so a rerun of the same
/// spectra writes the same file.
pub(crate) fn write_database(path: &Path, sequences: &[String]) -> Result<usize, String> {
    let cannot = |e: std::io::Error| format!("cannot write {}: {e}", path.display());
    let mut out = BufWriter::new(std::fs::File::create(path).map_err(cannot)?);
    for (n, sequence) in sequences.iter().enumerate() {
        writeln!(out, ">{} de novo candidate", candidate_accession(n)).map_err(cannot)?;
        writeln!(out, "{sequence}").map_err(cannot)?;
    }
    out.flush().map_err(cannot)?;
    Ok(sequences.len())
}

#[cfg(test)]
#[path = "tests/novo.rs"]
mod tests;
