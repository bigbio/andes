//! The run-level acquisition of a spectrum file: its dominant MS2 activation and the MS2
//! analyser of the scans with that activation, decided from a tally of the first MS2 scans,
//! and the warning when CID scans were read in both the ion trap and the Orbitrap or FT-ICR.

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

    /// The most frequent activation, and the most frequent analyser among the scans of that
    /// activation, so that the pair names scans the run has. When no scan records an
    /// activation, the analyser is the most frequent of all scans; when the scans of the
    /// dominant activation record no analyser, there is none, and the analyser of scans of
    /// another activation is not borrowed. A tie goes to the variant declared first.
    pub fn dominant(&self) -> (Option<ActivationMethod>, Option<InstrumentType>) {
        let activation = most_frequent(
            self.pairs
                .iter()
                .filter_map(|(&(a, _), &n)| a.map(|a| (a, n))),
            |a: ActivationMethod| a as u8,
        );
        let analyser = most_frequent(
            self.pairs
                .iter()
                .filter(|((a, _), _)| *a == activation)
                .filter_map(|(&(_, i), &n)| i.map(|i| (i, n))),
            |i: InstrumentType| i as u8,
        );
        (activation, analyser)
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
             model and one fragment tolerance, chosen from the dominant analyser of the first \
             input; pass --model and --fragment-tol-ppm or --fragment-tol-da to choose \
             explicitly.",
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
