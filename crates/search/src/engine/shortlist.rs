//! The open search's shortlists: the peptide forms chosen for each spectrum, their
//! candidates, and the scoring of a chunk of spectra against them.

use std::cmp::Ordering;

use rayon::prelude::*;
use smallvec::SmallVec;

use super::run::merge_units;
use super::{recalibrate_strong_over_spectrum, recentred_spectra, PreparedSearch};
use crate::candidates::expand_base_record_bounded;
use crate::candidates::records::MmapCandidateIndex;
use crate::params::ScoreMode;
use crate::psm::TopNQueue;
use crate::SearchParams;
use model::Spectrum;

/// Margin (Da) of the largest form mass, for the rounding of the record masses.
const FORM_MASS_MARGIN_DA: f64 = 1.0;

/// The smallest and largest mass (Da) a form of the database may have.
pub(super) fn global_form_bounds(mmap: &MmapCandidateIndex, params: &SearchParams) -> (f64, f64) {
    let total = mmap.len();
    let global_lo = if total == 0 {
        0.0
    } else {
        mmap.record_at(0).mass_milli as f64 / 1000.0
    };
    let global_last = if total == 0 {
        0.0
    } else {
        mmap.record_at(total - 1).mass_milli as f64 / 1000.0
    };
    let max_mod = params
        .aa_set
        .distinct_mods()
        .iter()
        .filter(|m| !m.fixed)
        .map(|m| m.mass_delta.max(0.0))
        .fold(0.0_f64, f64::max);
    let max_sites = params.max_variable_mods_per_peptide + params.max_label_sites;
    (
        global_lo,
        global_last + max_mod * f64::from(max_sites) + FORM_MASS_MARGIN_DA,
    )
}

/// One base peptide form selected by the open fragment-index query. `record` is the base
/// record index in the shared mmap candidate index and `k` the form ordinal in that record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OpenFormRef {
    pub(crate) record: u32,
    pub(crate) k: u32,
}

/// The selected open-search forms of one spectrum, one list per precursor charge tried.
#[derive(Clone, Debug, Default)]
pub struct OpenSpectrumShortlists {
    per_charge: SmallVec<[(u8, Vec<OpenFormRef>); 4]>,
}

impl OpenSpectrumShortlists {
    pub(crate) fn forms_for(&self, charge: u8) -> Option<&[OpenFormRef]> {
        self.per_charge
            .iter()
            .find(|(z, _)| *z == charge)
            .map(|(_, forms)| forms.as_slice())
    }

    pub(crate) fn push_charge(&mut self, charge: u8, forms: Vec<OpenFormRef>) {
        self.per_charge.push((charge, forms));
    }
}

#[derive(Clone, Copy)]
pub(super) struct ScoredForm {
    pub(super) form: OpenFormRef,
    pub(super) mass: f64,
    pub(super) votes: u16,
    pub(super) intensity: f32,
}

impl PartialEq for ScoredForm {
    fn eq(&self, other: &Self) -> bool {
        Ord::cmp(self, other).is_eq()
    }
}

impl Eq for ScoredForm {}

impl PartialOrd for ScoredForm {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(Ord::cmp(self, other))
    }
}

/// The better form is the smaller one.
impl Ord for ScoredForm {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .votes
            .cmp(&self.votes)
            .then_with(|| other.intensity.total_cmp(&self.intensity))
            .then_with(|| self.mass.total_cmp(&other.mass))
            .then_with(|| self.form.record.cmp(&other.form.record))
            .then_with(|| self.form.k.cmp(&other.form.k))
    }
}

impl PreparedSearch<'_> {
    /// Whether the open search is on.
    pub fn open_shortlists_enabled(&self) -> bool {
        self.params.open_search.is_some()
    }

    /// Materialises one spectrum's selected open forms as candidates, in the same order as
    /// `ChunkFragmentIndex::materialise` does on a full index.
    pub(crate) fn materialize_open_shortlist(
        &self,
        shortlist: &OpenSpectrumShortlists,
        charge: u8,
        params: &SearchParams,
        tables: &crate::candidates::FormWalkTables,
    ) -> Vec<crate::candidates::Candidate> {
        let Some(forms) = shortlist.forms_for(charge) else {
            return Vec::new();
        };
        if forms.is_empty() {
            return Vec::new();
        }
        let mut refs: Vec<(u32, u32)> = forms.iter().map(|f| (f.record, f.k)).collect();
        refs.sort_unstable();
        let total = self.mmap_index.len();
        let (mass_lo, mass_hi) = if total == 0 {
            (0.0, 0.0)
        } else {
            global_form_bounds(&self.mmap_index, params)
        };
        let mut out = Vec::with_capacity(refs.len());
        let mut i = 0usize;
        while i < refs.len() {
            let record = refs[i].0;
            let mut ks: Vec<u32> = Vec::new();
            while i < refs.len() && refs[i].0 == record {
                ks.push(refs[i].1);
                i += 1;
            }
            let rec = self.mmap_index.record_at(record as usize);
            out.extend(expand_base_record_bounded(
                self.idx, params, tables, &rec, mass_lo, mass_hi, &ks,
            ));
        }
        super::relabel_collision_decoys_with(&mut out, &self.target_bare_seqs);
        if let Some(filter) = &self.candidate_filter {
            out.retain(|c| filter(c));
        }
        out
    }
}

impl PreparedSearch<'_> {
    pub(super) fn score_chunk_open(
        &self,
        spectra: &[Spectrum],
        spectrum_idx_offset: usize,
        params: &SearchParams,
        top_only: bool,
        shortlists: &[OpenSpectrumShortlists],
    ) -> Vec<TopNQueue> {
        let shifted;
        let spectra = match recentred_spectra(spectra, self.scorer.fragment_recentre_ppm()) {
            Some(v) => {
                shifted = v;
                &shifted[..]
            }
            None => spectra,
        };
        let has_charge = |s: &Spectrum| s.precursor_charge.is_some_and(|z| z > 0);
        if params.fragment_index_top_k == 0
            || params.charge_range.clone().count() < 2
            || spectra.iter().all(has_charge)
        {
            let queues = self
                .run_chunk_inner(
                    spectra,
                    spectrum_idx_offset,
                    params,
                    top_only,
                    top_only,
                    Some(shortlists),
                )
                .into_iter()
                .map(|(queue, _pool)| queue)
                .collect();
            self.frag_pred_cache.clear();
            return queues;
        }
        let mass = crate::fragments::index::index_order_mass;
        let (lo, hi) = spectra
            .iter()
            .map(mass)
            .fold((f64::MAX, f64::MIN), |(lo, hi), m| (lo.min(m), hi.max(m)));
        let span_da = (hi - lo).max(1.0);
        let mut units: Vec<(usize, Option<i32>)> = Vec::with_capacity(spectra.len());
        for (i, s) in spectra.iter().enumerate() {
            if has_charge(s) {
                units.push((i, None));
            } else {
                for z in params.charge_range.clone() {
                    units.push((i, Some(z as i32)));
                }
            }
        }
        let unit_mass = |&(i, z): &(usize, Option<i32>)| match z {
            None => mass(&spectra[i]),
            Some(z) => {
                let z = if z > 0 { z } else { 2 };
                spectra[i].precursor_mz * f64::from(z)
            }
        };
        units.sort_by(|a, b| unit_mass(a).total_cmp(&unit_mass(b)).then(a.0.cmp(&b.0)));
        let mut merged: Vec<TopNQueue> = (0..spectra.len())
            .map(|_| TopNQueue::new(params.top_n_psms_per_spectrum))
            .collect();
        let mut pools: Vec<Vec<f32>> = vec![Vec::new(); spectra.len()];
        let complete_later = params.score_mode == ScoreMode::Strong && params.open_search.is_none();
        let mut start = 0;
        while start < units.len() {
            let take =
                crate::fragments::index::index_chunk_len(&units[start..], unit_mass, span_da);
            let part = &units[start..start + take];
            start += take;
            let owners: Vec<usize> = part.iter().map(|&(i, _)| i).collect();
            let chunk: Vec<Spectrum> = part
                .iter()
                .map(|&(i, z)| {
                    let mut unit = spectra[i].clone();
                    if z.is_some() {
                        unit.precursor_charge = z;
                    }
                    unit
                })
                .collect();
            let chunk_shortlists: Vec<OpenSpectrumShortlists> = part
                .iter()
                .map(|&(i, z)| {
                    let key = z.and_then(|z| u8::try_from(z).ok()).or_else(|| {
                        spectra[i]
                            .precursor_charge
                            .and_then(|z| u8::try_from(z).ok())
                    });
                    let mut one = OpenSpectrumShortlists::default();
                    if let Some(key) = key {
                        if let Some(forms) = shortlists[i].forms_for(key) {
                            one.push_charge(key, forms.to_vec());
                        }
                    }
                    one
                })
                .collect();
            let got = self.run_chunk_inner(
                &chunk,
                0,
                params,
                complete_later,
                top_only,
                Some(&chunk_shortlists),
            );
            merge_units(got, &owners, &mut merged, &mut pools, spectrum_idx_offset);
        }
        merged
            .par_iter_mut()
            .zip(pools.par_iter())
            .for_each(|(queue, pool)| {
                queue.trim_to_capacity(params.top_n_psms_per_spectrum);
                recalibrate_strong_over_spectrum(queue, pool);
            });
        if complete_later && !top_only {
            self.complete_kept_features(spectra, &mut merged);
        }
        self.frag_pred_cache.clear();
        merged
    }
}
