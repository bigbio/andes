//! The run-level acquisition of a spectrum file: its dominant MS2 activation and the MS2
//! analyser of the scans of the activation the run is scored with, decided from a tally of
//! the first MS2 scans, and the warning when CID scans were read in both the ion trap and the
//! Orbitrap or FT-ICR.

use std::collections::HashMap;
use std::hash::Hash;
use std::path::Path;

use model::{ActivationMethod, InstrumentType};

/// MS2 scans per (activation, analyser) pair among the first MS2 scans of a run; `None` where
/// a scan records no activation or no analyser.
#[derive(Debug, Default, Clone)]
pub struct Ms2Tally {
    pairs: HashMap<(Option<ActivationMethod>, Option<InstrumentType>), usize>,
    scans: usize,
}

impl Ms2Tally {
    /// Counts one MS2 scan with its activation and analyser.
    pub fn add(&mut self, activation: Option<ActivationMethod>, analyser: Option<InstrumentType>) {
        *self.pairs.entry((activation, analyser)).or_insert(0) += 1;
        self.scans += 1;
    }

    /// The MS2 scans counted.
    pub fn scans(&self) -> usize {
        self.scans
    }

    /// The MS2 scans with `activation`, whatever their analyser.
    pub fn activation_count(&self, activation: ActivationMethod) -> usize {
        self.pairs
            .iter()
            .filter(|((a, _), _)| *a == Some(activation))
            .map(|(_, &n)| n)
            .sum()
    }

    /// The most frequent activation, and the analyser of its scans
    /// ([`Ms2Tally::analyser_of`]), so that the pair names scans the run has.
    pub fn dominant(&self) -> (Option<ActivationMethod>, Option<InstrumentType>) {
        let activation = self.dominant_activation();
        (activation, self.analyser_of(activation))
    }

    /// The most frequent activation; `None` when no scan records one. A tie goes to the
    /// variant declared first.
    pub fn dominant_activation(&self) -> Option<ActivationMethod> {
        most_frequent(
            self.pairs
                .iter()
                .filter_map(|(&(a, _), &n)| a.map(|a| (a, n))),
            |a: ActivationMethod| a as u8,
        )
    }

    /// The most frequent analyser among the scans of `activation` (`None`: the scans that
    /// record no activation), with PQD counted as CID, as model routing folds it. When the
    /// scans of `activation` record no analyser, there is none: the analyser of scans of
    /// another activation is not borrowed. When no counted scan has `activation`, for example
    /// an activation passed with `--fragmentation` that the run does not record, it is the
    /// most frequent analyser of all scans. A tie goes to the variant declared first.
    pub fn analyser_of(&self, activation: Option<ActivationMethod>) -> Option<InstrumentType> {
        let class = activation.map(routing_class);
        let recorded = self.has_activation(activation);
        most_frequent(
            self.pairs
                .iter()
                .filter(|((a, _), _)| !recorded || a.map(routing_class) == class)
                .filter_map(|(&(_, i), &n)| i.map(|i| (i, n))),
            |i: InstrumentType| i as u8,
        )
    }

    /// Whether a counted scan has `activation` (`None`: records no activation), with PQD
    /// counted as CID.
    pub fn has_activation(&self, activation: Option<ActivationMethod>) -> bool {
        let class = activation.map(routing_class);
        self.pairs
            .keys()
            .any(|(a, _)| a.map(routing_class) == class)
    }

    /// The CID or PQD scans read in the ion trap and in the Orbitrap or FT-ICR, when the tally
    /// holds both.
    pub fn cid_analyser_split(&self) -> Option<(usize, usize)> {
        let (mut ion_trap, mut orbitrap_ft) = (0, 0);
        for (&(a, i), &n) in &self.pairs {
            if !matches!(a, Some(ActivationMethod::CID | ActivationMethod::PQD)) {
                continue;
            }
            match i.map(InstrumentType::family_fallback) {
                Some(InstrumentType::LowRes) => ion_trap += n,
                Some(InstrumentType::QExactive | InstrumentType::HighRes) => orbitrap_ft += n,
                _ => {}
            }
        }
        (ion_trap > 0 && orbitrap_ft > 0).then_some((ion_trap, orbitrap_ft))
    }

    /// The warning for `file` when its CID scans were read in both analyser classes: the run
    /// gets one model and one fragment tolerance, so the CID scans of one class are scored as
    /// the other.
    pub fn mixed_cid_analysers_warning(&self, file: &Path) -> Option<String> {
        let (ion_trap, orbitrap_ft) = self.cid_analyser_split()?;
        Some(format!(
            "{}: of the first {} MS2 scans, {ion_trap} CID scans were read in the ion trap and \
             {orbitrap_ft} in the Orbitrap/FT. All CID scans of the run are scored with one \
             model and one fragment tolerance, chosen from the analyser of the first input's \
             scans of the run's activation; pass --model and --fragment-tol-ppm or \
             --fragment-tol-da to choose explicitly.",
            file.display(),
            self.scans
        ))
    }

    /// Logs [`Ms2Tally::mixed_cid_analysers_warning`] once per run, for the first file that
    /// has one.
    pub fn warn_mixed_cid_analysers(&self, file: &Path) {
        static WARNED: std::sync::Once = std::sync::Once::new();
        if let Some(w) = self.mixed_cid_analysers_warning(file) {
            WARNED.call_once(|| log::warn!(target: "input", "{w}"));
        }
    }
}

/// The activation model routing keys `activation` by: PQD is keyed as CID.
pub(crate) fn routing_class(activation: ActivationMethod) -> ActivationMethod {
    match activation {
        ActivationMethod::PQD => ActivationMethod::CID,
        other => other,
    }
}

/// The acquisition metadata read from the head of a spectrum file: its dominant MS2
/// activation and analyser, and the per-scan (activation, analyser) tally they come from
/// where the reader pairs the two per scan (Thermo .raw). Other formats have no tally: mzML
/// reads the activation from the spectra and the analyser from a separate pass over the
/// instrument configurations, and timsTOF and SCIEX files record one of each.
#[derive(Debug, Default, Clone)]
pub struct AcquisitionMetadata {
    /// The most frequent MS2 activation; `None` when no scan records one.
    pub activation: Option<ActivationMethod>,
    /// The MS2 analyser of the scans of `activation`; `None` when none is recorded.
    pub analyser: Option<InstrumentType>,
    /// The per-scan tally, for a reader that pairs activation and analyser per scan.
    pub tally: Option<Ms2Tally>,
}

impl AcquisitionMetadata {
    /// The metadata of a file whose activation and analyser are not paired per scan.
    pub fn unpaired(
        activation: Option<ActivationMethod>,
        analyser: Option<InstrumentType>,
    ) -> Self {
        AcquisitionMetadata {
            activation,
            analyser,
            tally: None,
        }
    }

    /// The metadata of a file whose scans were tallied per (activation, analyser) pair.
    pub fn from_tally(tally: Ms2Tally) -> Self {
        let (activation, analyser) = tally.dominant();
        AcquisitionMetadata {
            activation,
            analyser,
            tally: Some(tally),
        }
    }

    /// The dominant activation, and the MS2 analyser of the scans of the activation the run
    /// is scored with: `requested` (from `--fragmentation`) when given, else the dominant
    /// one. With a tally this is [`Ms2Tally::analyser_of`], so a requested activation is
    /// paired with the analyser its own scans were read in, and one the tally does not hold
    /// takes the most frequent analyser of all scans. Without a tally it is the recorded
    /// analyser, whatever `requested` is.
    pub fn for_activation(
        &self,
        requested: Option<ActivationMethod>,
    ) -> (Option<ActivationMethod>, Option<InstrumentType>) {
        let analyser = match (&self.tally, requested) {
            (Some(t), Some(r)) => t.analyser_of(Some(r)),
            _ => self.analyser,
        };
        (self.activation, analyser)
    }

    /// Whether the tally holds scans of `activation` (PQD counted as CID); `None` without a
    /// tally.
    pub fn records(&self, activation: ActivationMethod) -> Option<bool> {
        self.tally
            .as_ref()
            .map(|t| t.has_activation(Some(activation)))
    }
}

/// The key with the largest summed count; a tie goes to the smallest `rank`.
fn most_frequent<K: Copy + Eq + Hash>(
    counts: impl Iterator<Item = (K, usize)>,
    rank: impl Fn(K) -> u8,
) -> Option<K> {
    let mut sums: HashMap<K, usize> = HashMap::new();
    for (k, n) in counts {
        *sums.entry(k).or_insert(0) += n;
    }
    sums.into_iter()
        .max_by_key(|&(k, n)| (n, std::cmp::Reverse(rank(k))))
        .map(|(k, _)| k)
}

#[cfg(test)]
#[path = "acquisition/tests/acquisition.rs"]
mod tests;
