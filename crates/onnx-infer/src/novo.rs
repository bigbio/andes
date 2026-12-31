//! De novo decoder: the token vocabulary, the two exported graphs, and the spectrum-conditional
//! feature built from them.
//!
//! The decoder is scored by teacher forcing, never by beam search here: a peptidoform's tokens are
//! fed to the graph and the log-probability the model gives each of them is read back. A plain
//! log-probability is not a usable feature, because a decoder trained on target PSMs holds a prior
//! over peptide sequences that carries the target/decoy label on its own. What is written instead
//! is the *gain*: the same peptide scored against its own spectrum minus the same peptide scored
//! against a mismatched spectrum from the same run. The sequence prior cancels in the difference
//! and what is left depends on this spectrum, which is the evidence the feature is meant to add.
//!
//! The comparison spectra of a run are chosen by [`panel`] and assigned by [`reference`], both
//! pure functions of the precursor masses, so a rerun gives the same feature. One comparison
//! spectrum serves many PSMs, so its encoder pass is paid once per run rather than once per PSM.

pub mod vocab;

use std::collections::HashMap;
use std::path::Path;

use serde::Deserialize;

use crate::error::{BackendKind, Error, Result};
use crate::rt::RtPeptide;
use crate::session::{BackendOptions, OnnxSession};
use crate::tensor::NamedTensor;

/// File names written by `scripts/novo/export.py`, relative to the model directory.
pub const ENCODER_FILE: &str = "encoder.onnx";
pub const DECODER_FILE: &str = "decoder.onnx";
pub const MANIFEST_FILE: &str = "manifest.json";

/// Most comparison spectra encoded for one run. The count sets how wide a precursor-mass bin each
/// comparison spectrum stands for, so it changes the gain columns and not only their cost: a wider
/// bin draws a comparison spectrum whose precursor mass is further away, while a narrower one draws
/// a spectrum so close to the PSM's own that the two scores, and so their difference, converge.
/// Swept at 8, 16 and 32 against the entrapment false-discovery proportion on two public sets,
/// three rescoring seeds each, every arm at a matched 1 % paired peptide FDP. No value wins on both
/// sets and the orders nearly reverse: PXD070049 ranks 8, 16, 32 and PXD001819 ranks 16, 32, 8.
/// One gap alone is clearly outside the spread across rescoring seeds, 32 against 16 on PXD070049
/// at -552 peptides; the rest fall within about twice that spread. 16 is kept because it is the
/// only one of the three that is never the worst.
const MAX_COMPARISON_SPECTRA: usize = 16;

#[derive(Clone, Debug, Deserialize)]
struct ModelShape {
    size: usize,
}

/// What the exported model records about itself. Written by `scripts/novo/export.py`; the fields
/// this crate does not read are ignored.
#[derive(Clone, Debug, Deserialize)]
pub struct NovoManifest {
    config: ModelShape,
    /// Fingerprint of the vocabulary tables the model was trained against
    /// ([`vocab::fingerprint`]).
    vocab_fnv1a64: u64,
    /// Longest token sequence the position table holds.
    pub max_tokens: usize,
    /// Highest precursor charge the charge embedding holds.
    pub max_charge: u32,
    /// Peaks per spectrum the training data was cut to, which [`TOP_PEAKS`] must equal: the ONNX
    /// peak axis is dynamic, so a graph trained on another count loads without complaint.
    top_peaks: usize,
    /// Decoder layers whose cross-attention keys and values the encoder returns. Zero in an
    /// export written before the encoder returned them.
    #[serde(default)]
    cross_layers: usize,
    /// Attention heads of those keys and values.
    #[serde(default)]
    heads: usize,
    /// Width of one head.
    #[serde(default)]
    head_dim: usize,
    /// Score-to-confidence table, as `[score, confidence]` pairs in increasing score order.
    pub confidence: Vec<[f64; 2]>,
}

/// The precursor of the scan being scored.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Precursor {
    /// Neutral precursor mass, in daltons.
    pub mass_da: f64,
    /// Precursor charge.
    pub charge: u32,
}

/// Peaks of one spectrum the decoder is given, the most intense first. The training side defines
/// this as `model.TOP_PEAKS`, `scripts/novo/export.py` records it in the manifest, and
/// [`NovoModel::load_with`] refuses a model whose manifest disagrees with this value.
pub const TOP_PEAKS: usize = 200;

/// The peaks of a spectrum as the decoder was trained to read them: the [`TOP_PEAKS`] most intense,
/// in m/z order, with each intensity as the square root of its fraction of the base peak. This is
/// what `scripts/novo/shards.py` does when it builds a training batch; the two must agree.
pub fn prepare(peaks: &[(f64, f32)]) -> (Vec<f32>, Vec<f32>) {
    let mut order: Vec<usize> = (0..peaks.len())
        .filter(|&i| peaks[i].0.is_finite() && peaks[i].1.is_finite() && peaks[i].1 > 0.0)
        .collect();
    if order.len() > TOP_PEAKS {
        order.sort_by(|&a, &b| {
            peaks[b]
                .1
                .partial_cmp(&peaks[a].1)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then(a.cmp(&b))
        });
        order.truncate(TOP_PEAKS);
    }
    order.sort_by(|&a, &b| {
        peaks[a]
            .0
            .partial_cmp(&peaks[b].0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.cmp(&b))
    });
    let base = order
        .iter()
        .map(|&i| peaks[i].1)
        .fold(0.0f32, f32::max)
        .max(f32::MIN_POSITIVE);
    (
        order.iter().map(|&i| peaks[i].0 as f32).collect(),
        order.iter().map(|&i| (peaks[i].1 / base).sqrt()).collect(),
    )
}

/// A centroided MS2 spectrum as the decoder reads it: equal-length, non-empty peak arrays.
#[derive(Clone, Copy, Debug)]
pub struct Peaks<'a> {
    pub mz: &'a [f32],
    pub intensity: &'a [f32],
}

/// One decoder layer's cross-attention keys and values for one spectrum, each laid out as
/// `[1, heads, peaks, head_dim]`.
#[derive(Clone, Debug)]
struct Cross {
    k: Vec<f32>,
    v: Vec<f32>,
}

/// One spectrum's encoder output, reusable by every peptide scored against that spectrum.
///
/// It holds the decoder's cross-attention keys and values rather than the memory they come from:
/// that projection reads every peak, so a decoder pass that received the memory would repeat it
/// for each peptide and each beam step, and it is the larger part of a pass over a short peptide.
#[derive(Clone, Debug)]
pub struct Encoded {
    cross: Vec<Cross>,
    peaks: usize,
}

impl Encoded {
    /// Number of peaks behind the encoding.
    pub fn peaks(&self) -> usize {
        self.peaks
    }
}

/// The two feature values of one PSM, or the absence of them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NovoScore {
    /// Gain in total log-probability over the comparison pass.
    pub total: f32,
    /// Gain in mean per-token log-probability.
    pub mean: f32,
    /// Whether the peptidoform could be scored at all.
    pub present: bool,
}

impl NovoScore {
    /// The score of a peptidoform the decoder cannot read: too many tokens, or a modification
    /// outside the vocabulary.
    pub fn missing() -> Self {
        Self {
            total: 0.0,
            mean: 0.0,
            present: false,
        }
    }
}

/// The exported encoder and decoder, loaded together with the manifest that describes them.
pub struct NovoModel {
    encoder: OnnxSession,
    decoder: OnnxSession,
    manifest: NovoManifest,
    cross_names: Vec<String>,
}

/// Graph names of the cross-attention keys and values, two per decoder layer, in the order
/// `scripts/novo/export.py` writes them.
fn cross_names(layers: usize) -> Vec<String> {
    (0..layers)
        .flat_map(|i| [format!("cross_k{i}"), format!("cross_v{i}")])
        .collect()
}

impl NovoModel {
    /// Loads `encoder.onnx`, `decoder.onnx` and `manifest.json` from one directory.
    pub fn load(dir: impl AsRef<Path>, backend: BackendKind) -> Result<Self> {
        Self::load_with(dir, backend, &BackendOptions::default())
    }

    /// Loads the model with backend options, and refuses one whose vocabulary is not this
    /// crate's: a token id would then mean a different residue in training and in inference.
    pub fn load_with(
        dir: impl AsRef<Path>,
        backend: BackendKind,
        opts: &BackendOptions,
    ) -> Result<Self> {
        let dir = dir.as_ref();
        let path = dir.join(MANIFEST_FILE);
        let text = std::fs::read_to_string(&path).map_err(|source| Error::Io {
            path: path.clone(),
            source,
        })?;
        let manifest: NovoManifest =
            serde_json::from_str(&text).map_err(|source| Error::ManifestParse { path, source })?;
        if manifest.config.size != vocab::size() {
            return Err(Error::ManifestInvalid(format!(
                "the de novo model in {} was trained on a {}-token vocabulary, this build has {}; \
                 the token ids would not line up",
                dir.display(),
                manifest.config.size,
                vocab::size()
            )));
        }
        if manifest.vocab_fnv1a64 != vocab::fingerprint() {
            return Err(Error::ManifestInvalid(format!(
                "the de novo model in {} was trained against another vocabulary (fingerprint {:#x}, \
                 this build has {:#x}); the token ids would mean something else",
                dir.display(),
                manifest.vocab_fnv1a64,
                vocab::fingerprint()
            )));
        }
        if manifest.max_tokens < vocab::MAX_TOKENS {
            return Err(Error::ManifestInvalid(format!(
                "the de novo model in {} holds {} token positions, this build scores up to {}",
                dir.display(),
                manifest.max_tokens,
                vocab::MAX_TOKENS
            )));
        }
        if manifest.top_peaks != TOP_PEAKS {
            return Err(Error::ManifestInvalid(format!(
                "the de novo model in {} was trained on spectra cut to {} peaks, this build gives \
                 it {}; the graph accepts either count and would score a spectrum unlike its \
                 training data",
                dir.display(),
                manifest.top_peaks,
                TOP_PEAKS
            )));
        }
        if manifest.cross_layers == 0 || manifest.heads == 0 || manifest.head_dim == 0 {
            return Err(Error::ManifestInvalid(format!(
                "the de novo model in {} was exported before the encoder returned the decoder's \
                 cross-attention keys and values; export it again from its checkpoint",
                dir.display()
            )));
        }
        let cross_names = cross_names(manifest.cross_layers);
        Ok(Self {
            encoder: OnnxSession::from_onnx_with(dir.join(ENCODER_FILE), backend, opts)?,
            decoder: OnnxSession::from_onnx_with(dir.join(DECODER_FILE), backend, opts)?,
            manifest,
            cross_names,
        })
    }

    /// What the model records about itself.
    pub fn manifest(&self) -> &NovoManifest {
        &self.manifest
    }

    /// A second handle on the same loaded graphs, for another thread.
    pub fn share(&self) -> Result<Self> {
        Ok(Self {
            encoder: self.encoder.share()?,
            decoder: self.decoder.share()?,
            manifest: self.manifest.clone(),
            cross_names: self.cross_names.clone(),
        })
    }

    /// Runs the encoder over one spectrum. The peaks are sent as they are: whatever selection,
    /// normalisation or sorting the training data had is the caller's to reproduce.
    pub fn encode(&mut self, peaks: Peaks<'_>) -> Result<Encoded> {
        if peaks.mz.len() != peaks.intensity.len() {
            return Err(Error::InvalidArg(format!(
                "a spectrum has {} m/z values and {} intensities",
                peaks.mz.len(),
                peaks.intensity.len()
            )));
        }
        if peaks.mz.is_empty() {
            return Err(Error::InvalidArg("a spectrum has no peaks".into()));
        }
        let n = peaks.mz.len();
        let shape = vec![1, n];
        let out = self.encoder.run(&[
            NamedTensor::new("mz", shape.clone(), peaks.mz.to_vec())?,
            NamedTensor::new("intensity", shape.clone(), peaks.intensity.to_vec())?,
            NamedTensor::new("pad", shape, vec![0.0; n])?,
        ])?;
        let mut by_name: HashMap<String, NamedTensor> =
            out.into_iter().map(|t| (t.name.clone(), t)).collect();
        let want = vec![1, self.manifest.heads, n, self.manifest.head_dim];
        let mut side = |name: &str| -> Result<Vec<f32>> {
            let tensor = by_name.remove(name).ok_or_else(|| {
                Error::Inference(format!("the encoder produced no `{name}` output"))
            })?;
            if tensor.shape != want {
                return Err(Error::Inference(format!(
                    "the encoder returned `{name}` of shape {:?} for {n} peaks, expected {want:?}",
                    tensor.shape
                )));
            }
            Ok(tensor.data)
        };
        let (pairs, rest) = self.cross_names.as_chunks::<2>();
        if !rest.is_empty() {
            return Err(Error::Inference(
                "the cross-attention names are not two per decoder layer".into(),
            ));
        }
        let mut cross = Vec::with_capacity(pairs.len());
        for [k, v] in pairs {
            cross.push(Cross {
                k: side(k)?,
                v: side(v)?,
            });
        }
        Ok(Encoded { cross, peaks: n })
    }

    /// Log-probability the decoder gives each token of `tokens` and the end token after them, in
    /// that order, so the returned length is `tokens.len() + 1`.
    pub fn token_logprobs(
        &mut self,
        spectrum: &Encoded,
        precursor: Precursor,
        tokens: &[u32],
    ) -> Result<Vec<f32>> {
        if tokens.is_empty() || tokens.len() > vocab::MAX_TOKENS {
            return Err(Error::InvalidArg(format!(
                "a peptidoform of {} tokens cannot be scored (1 to {})",
                tokens.len(),
                vocab::MAX_TOKENS
            )));
        }
        let logp = self.decode(spectrum, precursor, tokens)?;
        let size = vocab::size();
        let targets = tokens.iter().copied().chain(std::iter::once(vocab::EOS));
        Ok(targets
            .enumerate()
            .map(|(i, token)| logp[i * size + token as usize])
            .collect())
    }

    /// The decoder's log-probabilities for `tokens`, flattened from `[1, tokens.len() + 1, vocab]`:
    /// row `i` is the distribution over the token that follows the first `i` of them.
    ///
    /// The graph's `charge` input is a row of its charge embedding, not a precursor charge: a
    /// charge above the manifest's `max_charge` is capped to the table's last row here, because
    /// the graph does not cap it. The mass comes from the precursor's own charge, uncapped.
    fn decode(
        &mut self,
        spectrum: &Encoded,
        precursor: Precursor,
        tokens: &[u32],
    ) -> Result<Vec<f32>> {
        let n = tokens.len();
        let charge = precursor.charge.min(self.manifest.max_charge);
        let as_float: Vec<f32> = tokens.iter().map(|&t| t as f32).collect();
        if spectrum.cross.len() != self.manifest.cross_layers {
            return Err(Error::InvalidArg(format!(
                "a spectrum encoded for {} decoder layer(s) cannot be scored by a model with {}",
                spectrum.cross.len(),
                self.manifest.cross_layers
            )));
        }
        let shape = vec![1, self.manifest.heads, spectrum.peaks, self.manifest.head_dim];
        let mut inputs = Vec::with_capacity(4 + self.cross_names.len());
        inputs.push(NamedTensor::new(
            "pad",
            vec![1, spectrum.peaks],
            vec![0.0; spectrum.peaks],
        )?);
        inputs.push(NamedTensor::new(
            "mass",
            vec![1],
            vec![precursor.mass_da as f32],
        )?);
        inputs.push(NamedTensor::new("charge", vec![1], vec![charge as f32])?);
        inputs.push(NamedTensor::new("tokens", vec![1, n], as_float)?);
        for ([k, v], side) in self.cross_names.as_chunks::<2>().0.iter().zip(&spectrum.cross) {
            inputs.push(NamedTensor::new(k, shape.clone(), side.k.clone())?);
            inputs.push(NamedTensor::new(v, shape.clone(), side.v.clone())?);
        }
        let out = self.decoder.run(&inputs)?;
        let logp = pick(out, "logp")?;
        let size = vocab::size();
        if logp.shape != [1, n + 1, size] {
            return Err(Error::Inference(format!(
                "the decoder returned log-probabilities of shape {:?}, expected [1, {}, {size}]",
                logp.shape,
                n + 1
            )));
        }
        Ok(logp.data)
    }

    /// Distribution over the token that follows `prefix`.
    ///
    /// An empty prefix is read from the graph's first row with a one-token filler in place of the
    /// prefix: that row is the distribution after the start token, and the decoder's causal mask
    /// keeps it from seeing the filler. Running the graph with no tokens at all would need a
    /// zero-length axis, which not every ONNX runtime accepts.
    pub fn next_logprobs(
        &mut self,
        spectrum: &Encoded,
        precursor: Precursor,
        prefix: &[u32],
    ) -> Result<Vec<f32>> {
        if prefix.len() > vocab::MAX_TOKENS {
            return Err(Error::InvalidArg(format!(
                "a prefix of {} tokens is longer than the {} the decoder holds",
                prefix.len(),
                vocab::MAX_TOKENS
            )));
        }
        let size = vocab::size();
        let (tokens, row) = if prefix.is_empty() {
            (&[vocab::EOS][..], 0)
        } else {
            (prefix, prefix.len())
        };
        let logp = self.decode(spectrum, precursor, tokens)?;
        Ok(logp[row * size..(row + 1) * size].to_vec())
    }
}

/// The feature of one PSM: the peptidoform's log-probabilities against its own spectrum, less the
/// same peptidoform's against the comparison spectrum. Both spectra are encoded by the caller, so
/// a comparison spectrum is encoded once for every PSM that uses it.
pub fn score(
    model: &mut NovoModel,
    spectrum: &Encoded,
    against: &Encoded,
    precursor: Precursor,
    peptide: &RtPeptide,
) -> Result<NovoScore> {
    let Some(tokens) = vocab::tokenise(peptide) else {
        return Ok(NovoScore::missing());
    };
    let own = parts(&model.token_logprobs(spectrum, precursor, &tokens)?);
    let other = parts(&model.token_logprobs(against, precursor, &tokens)?);
    Ok(NovoScore {
        total: own.0 - other.0,
        mean: own.1 - other.1,
        present: true,
    })
}

/// How beam search is run. The width is a default, not a fixed constant: a `novo` stage's settings
/// file may name its own, so it is not a flag only because most runs have no reason to carry one.
/// No measurement stands behind the default yet. The two-pass gain feature scores by teacher
/// forcing and never enters the beam, so the width changes no number the feature gate reported;
/// only a `novo` stage, which sequences, is affected by it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Beam {
    /// Partial sequences carried from one step to the next, and candidates returned.
    pub width: usize,
    /// How far a finished candidate's neutral mass may sit from the precursor's, in daltons.
    pub mass_tolerance_da: f64,
}

/// Default beam width: published de novo decoders use small beams, and the cost is linear in the
/// width at up to [`vocab::MAX_TOKENS`] steps per scan. A `novo` stage may name another; see
/// [`Beam`] for what the width does and does not affect.
pub const BEAM_WIDTH: usize = 5;

impl Beam {
    /// The beam for a run whose precursor tolerance is `mass_tolerance_da` daltons.
    pub fn new(mass_tolerance_da: f64) -> Self {
        Beam {
            width: BEAM_WIDTH,
            mass_tolerance_da,
        }
    }
}

/// One peptidoform the decoder proposes for a spectrum.
#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    /// Token ids, in order; [`vocab::proforma`] turns them into a peptidoform.
    pub tokens: Vec<u32>,
    /// Log-probability of the tokens and the end token after them.
    pub total: f32,
    /// That total over the number of tokens scored. Candidates are ranked by this rather than by
    /// the total, which a short sequence wins for being short.
    pub mean: f32,
    /// Neutral mass of the peptidoform, water included.
    pub mass_da: f64,
}

/// A sequence beam search is still extending.
struct Partial {
    tokens: Vec<u32>,
    total: f32,
    /// Summed residue masses, without water.
    residues_da: f64,
}

/// The peptidoforms the decoder proposes for `spectrum`, best first, at most `beam.width` of them.
///
/// Every step extends each live sequence by one token from [`vocab::emittable`], so no candidate
/// holds a delta-mass bin and every candidate's mass is exact. A sequence is dropped once its mass
/// passes the precursor's by more than the tolerance, and the end token is only taken where the
/// mass falls within it, so the candidates returned are the ones that explain the precursor. The
/// search has no randomness: a rerun on the same spectrum returns the same candidates.
///
/// Dropping a sequence for being too heavy is only sound because its mass cannot fall again. The
/// modifications that take mass away (pyro-glutamate from E or Q) are N-terminal, so they can only
/// be the first token; every token after that adds mass. A vocabulary test holds that invariant.
pub fn candidates(
    model: &mut NovoModel,
    spectrum: &Encoded,
    precursor: Precursor,
    beam: Beam,
) -> Result<Vec<Candidate>> {
    let emittable = vocab::emittable().map_err(Error::ManifestInvalid)?;
    if beam.width == 0 {
        return Ok(Vec::new());
    }
    let ceiling = precursor.mass_da + beam.mass_tolerance_da;
    let mut live = vec![Partial {
        tokens: Vec::new(),
        total: 0.0,
        residues_da: 0.0,
    }];
    let mut done: Vec<Candidate> = Vec::new();
    for _ in 0..=vocab::MAX_TOKENS {
        let mut next: Vec<Partial> = Vec::new();
        for partial in &live {
            let logp = model.next_logprobs(spectrum, precursor, &partial.tokens)?;
            let mass = partial.residues_da + model::mass::H2O;
            if !partial.tokens.is_empty()
                && (mass - precursor.mass_da).abs() <= beam.mass_tolerance_da
            {
                let total = partial.total + logp[vocab::EOS as usize];
                done.push(Candidate {
                    tokens: partial.tokens.clone(),
                    total,
                    mean: total / (partial.tokens.len() + 1) as f32,
                    mass_da: mass,
                });
            }
            if partial.tokens.len() >= vocab::MAX_TOKENS {
                continue;
            }
            for token in emittable {
                if token.n_terminal_only && !partial.tokens.is_empty() {
                    continue;
                }
                let residues_da = partial.residues_da + token.mass;
                if residues_da + model::mass::H2O > ceiling {
                    continue;
                }
                let mut tokens = partial.tokens.clone();
                tokens.push(token.id);
                next.push(Partial {
                    tokens,
                    total: partial.total + logp[token.id as usize],
                    residues_da,
                });
            }
        }
        if next.is_empty() {
            break;
        }
        next.sort_by(|a, b| rank(b.total, a.total).then_with(|| a.tokens.cmp(&b.tokens)));
        next.truncate(beam.width);
        live = next;
    }
    done.sort_by(|a, b| rank(b.mean, a.mean).then_with(|| a.tokens.cmp(&b.tokens)));
    done.truncate(beam.width);
    Ok(done)
}

/// Orders two scores, highest first, with equal and non-comparable scores left to the caller's
/// tie-break so that a rerun returns the same order.
fn rank(a: f32, b: f32) -> std::cmp::Ordering {
    a.partial_cmp(&b).unwrap_or(std::cmp::Ordering::Equal)
}

/// Total and mean per-token log-probability of one pass.
fn parts(per_token: &[f32]) -> (f32, f32) {
    let total: f32 = per_token.iter().sum();
    let mean = total / per_token.len() as f32;
    (total, mean)
}

/// The comparison spectra of one run, as indices into `masses`, in increasing mass order.
///
/// The run's scans are ordered by precursor mass and cut into as many equal groups as there are
/// comparison spectra; each group contributes its middle scan. Every scan therefore has a
/// comparison spectrum of a comparable precursor mass, taken from its own run, so the comparison
/// carries that run's noise and depth. The rule has no randomness and no dependence on the thread
/// count, which the feature needs: it changes if the comparison spectrum changes.
pub fn panel(masses: &[f64]) -> Vec<usize> {
    let usable: Vec<usize> = (0..masses.len())
        .filter(|&i| masses[i].is_finite() && masses[i] > 0.0)
        .collect();
    if usable.is_empty() {
        return Vec::new();
    }
    let mut sorted = usable;
    sorted.sort_by(|&a, &b| {
        masses[a]
            .partial_cmp(&masses[b])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.cmp(&b))
    });
    let bins = MAX_COMPARISON_SPECTRA.min(sorted.len());
    (0..bins)
        .map(|bin| {
            let start = bin * sorted.len() / bins;
            let end = (bin + 1) * sorted.len() / bins;
            sorted[start + (end - start - 1) / 2]
        })
        .collect()
}

/// The comparison spectrum of scan `of`: the panel entry closest to it in precursor mass, or the
/// next one along when that entry is the scan itself. `None` when the run offers no other scan.
pub fn reference(panel: &[usize], masses: &[f64], of: usize) -> Option<usize> {
    let mass = *masses.get(of)?;
    if !mass.is_finite() {
        return None;
    }
    let closest = (0..panel.len()).min_by(|&a, &b| {
        let gap = |i: usize| (masses[panel[i]] - mass).abs();
        gap(a)
            .partial_cmp(&gap(b))
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(panel[a].cmp(&panel[b]))
    })?;
    let chosen = panel[closest];
    if chosen != of {
        return Some(chosen);
    }
    (panel.len() > 1).then(|| panel[(closest + 1) % panel.len()])
}

/// The named output of a graph, falling back to the only one a backend that reports no names
/// returns.
fn pick(outputs: Vec<NamedTensor>, name: &str) -> Result<NamedTensor> {
    let mut fallback = None;
    for tensor in outputs {
        if tensor.name == name {
            return Ok(tensor);
        }
        fallback.get_or_insert(tensor);
    }
    fallback.ok_or_else(|| Error::Inference(format!("the graph produced no `{name}` output")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_vocabulary_fingerprint_is_the_one_the_exporter_writes() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("fixtures/novo")
            .join(MANIFEST_FILE);
        let text = std::fs::read_to_string(&path).expect("the fixture manifest");
        let manifest: NovoManifest = serde_json::from_str(&text).expect("a readable manifest");
        assert_eq!(
            manifest.vocab_fnv1a64,
            vocab::fingerprint(),
            "scripts/novo/export.py and novo::vocab::fingerprint disagree; a model exported by \
             one would be refused by the other"
        );
    }

    #[test]
    fn a_change_to_either_table_changes_the_fingerprint() {
        let base = model::hash::fnv1a64(b"token\tkind\nA\tresidue\n" as &[u8]);
        let other = model::hash::fnv1a64(b"token\tkind\nG\tresidue\n" as &[u8]);
        assert_ne!(base, other);
        assert_ne!(
            model::hash::fnv1a64_extend(base, b"1\t57\n" as &[u8]),
            model::hash::fnv1a64_extend(base, b"1\t58\n" as &[u8]),
            "the delta table is part of the fingerprint"
        );
    }

    #[test]
    fn a_run_shorter_than_the_panel_gives_one_entry_per_scan() {
        let masses = [900.0, 700.0, 1100.0];
        let mut got = panel(&masses);
        got.sort_unstable();
        assert_eq!(got, vec![0, 1, 2]);
    }

    #[test]
    fn the_panel_spans_the_runs_mass_range() {
        let masses: Vec<f64> = (0..1000).map(|i| 500.0 + f64::from(i)).collect();
        let got = panel(&masses);
        assert_eq!(got.len(), MAX_COMPARISON_SPECTRA);
        assert!(got.windows(2).all(|w| masses[w[0]] < masses[w[1]]));
        assert!(masses[got[0]] < 600.0, "{:?}", masses[got[0]]);
        assert!(masses[got[MAX_COMPARISON_SPECTRA - 1]] > 1400.0);
    }

    #[test]
    fn the_panel_does_not_depend_on_the_order_scans_are_listed_in() {
        let masses: Vec<f64> = (0..200)
            .map(|i| 800.0 + f64::from((i * 37) % 200))
            .collect();
        let a = panel(&masses);
        let b = panel(&masses);
        assert_eq!(a, b);
        let by_mass: Vec<f64> = a.iter().map(|&i| masses[i]).collect();
        let mut reordered: Vec<f64> = masses.clone();
        reordered.reverse();
        let other: Vec<f64> = panel(&reordered).iter().map(|&i| reordered[i]).collect();
        assert_eq!(by_mass, other);
    }

    #[test]
    fn scans_without_a_precursor_mass_are_left_out_of_the_panel() {
        let masses = [f64::NAN, 900.0, 0.0, 950.0];
        assert_eq!(panel(&masses), vec![1, 3]);
    }

    #[test]
    fn a_run_with_one_scan_has_no_comparison_spectrum() {
        let masses = [900.0];
        let panel = panel(&masses);
        assert_eq!(panel, vec![0]);
        assert_eq!(reference(&panel, &masses, 0), None);
        assert_eq!(reference(&[], &masses, 0), None);
    }

    #[test]
    fn the_comparison_spectrum_is_the_same_every_time_it_is_asked_for() {
        let masses: Vec<f64> = (0..500)
            .map(|i| 600.0 + f64::from((i * 13) % 500))
            .collect();
        let panel = panel(&masses);
        for of in [0usize, 7, 123, 499] {
            let first = reference(&panel, &masses, of);
            assert_eq!(first, reference(&panel, &masses, of));
            assert_ne!(first, Some(of));
            assert!(first.is_some());
        }
    }

    #[test]
    fn the_comparison_spectrum_has_a_comparable_precursor_mass() {
        let masses: Vec<f64> = (0..400).map(|i| 500.0 + f64::from(i) * 3.0).collect();
        let panel = panel(&masses);
        let span = masses[399] - masses[0];
        for of in [3usize, 100, 200, 399] {
            let against = reference(&panel, &masses, of).expect("a comparison spectrum");
            let gap = (masses[against] - masses[of]).abs();
            assert!(
                gap < span / f64::from(MAX_COMPARISON_SPECTRA as u32),
                "{gap}"
            );
        }
    }

    #[test]
    fn a_scan_is_never_compared_against_itself() {
        let masses: Vec<f64> = (0..100).map(|i| 700.0 + f64::from(i)).collect();
        let panel = panel(&masses);
        for &entry in &panel {
            assert_ne!(reference(&panel, &masses, entry), Some(entry));
        }
    }

    #[test]
    fn preparing_peaks_keeps_the_most_intense_in_mass_order() {
        let peaks: Vec<(f64, f32)> = (0..TOP_PEAKS + 50)
            .map(|i| (2000.0 - i as f64, i as f32 + 1.0))
            .collect();
        let (kept_mz, kept_intensity) = prepare(&peaks);
        assert_eq!(kept_mz.len(), TOP_PEAKS);
        assert!(kept_mz.windows(2).all(|w| w[0] < w[1]));
        assert_eq!(kept_intensity.first().copied(), Some(1.0));
        let weakest = (51.0f32 / (TOP_PEAKS + 50) as f32).sqrt();
        let got = kept_intensity.last().copied().expect("a weakest peak");
        assert!((got - weakest).abs() < 1e-6, "{got} should be {weakest}");
    }

    #[test]
    fn preparing_peaks_drops_the_ones_the_decoder_cannot_read() {
        let peaks = [
            (100.0, 4.0),
            (f64::NAN, 1.0),
            (300.0, 0.0),
            (400.0, f32::NAN),
        ];
        let (kept_mz, kept_intensity) = prepare(&peaks);
        assert_eq!(kept_mz, vec![100.0]);
        assert_eq!(kept_intensity, vec![1.0]);
        assert_eq!(prepare(&[]), (Vec::new(), Vec::new()));
    }

    #[test]
    fn a_missing_score_carries_no_values() {
        let missing = NovoScore::missing();
        assert!(!missing.present);
        assert_eq!((missing.total, missing.mean), (0.0, 0.0));
    }

    #[test]
    fn the_parts_of_a_pass_are_its_total_and_mean() {
        assert_eq!(parts(&[-1.0, -3.0]), (-4.0, -2.0));
    }
}
