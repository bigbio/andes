//! Memory-budgeted mass slicing of the open-search fragment index.
//!
//! The full open index of a large proteome (for example the pangenome database) can take
//! tens of gigabytes. The open stage only needs a fixed-modification form per base peptide;
//! this module builds one mass slice of `ChunkFragmentIndex` at a time, queries the spectra
//! whose open precursor window overlaps that slice, and keeps a bounded top-k shortlist per
//! (spectrum, charge). The slices are dropped between iterations, so the largest slice is
//! the memory peak instead of the whole database index.

use std::cmp::Ordering;

use model::mass::PROTON;
use rayon::prelude::*;
use smallvec::SmallVec;

use super::PreparedSearch;
use crate::candidates::expand_base_record_bounded;
use crate::candidates::records::{IndexRecord, MmapCandidateIndex};
use crate::fragments::index::{
    projected_index_bytes, vote_peaks_for, ChunkFragmentIndex, VOTE_BIN_REF_MZ,
};
use crate::params::FRAGMENT_INDEX_MIN_MATCHED;
use crate::SearchParams;
use model::Spectrum;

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

struct QueryUnit {
    spectrum: usize,
    charge: u8,
    lo: f64,
    hi: f64,
}

#[derive(Clone, Copy)]
struct ScoredForm {
    form: OpenFormRef,
    mass: f64,
    votes: u16,
    intensity: f32,
}

impl ScoredForm {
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

/// Merges the already-ranked `incoming` forms of one slice into one unit's ranked top-k,
/// preserving the full index's order: higher votes, then higher matched intensity, then the
/// lower form in the full index's `(form mass, record index, form ordinal)` order.
fn merge_top_k(acc: &mut Vec<ScoredForm>, mut incoming: Vec<ScoredForm>, top_k: usize) {
    if incoming.is_empty() {
        return;
    }
    if acc.is_empty() {
        incoming.truncate(top_k);
        *acc = incoming;
        return;
    }
    let mut merged = Vec::with_capacity((acc.len() + incoming.len()).min(top_k.max(1)));
    let (mut i, mut j) = (0usize, 0usize);
    while merged.len() < top_k && (i < acc.len() || j < incoming.len()) {
        let take_acc = match (acc.get(i), incoming.get(j)) {
            (Some(a), Some(b)) => a.cmp(b) != Ordering::Greater,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (None, None) => break,
        };
        if take_acc {
            merged.push(acc[i]);
            i += 1;
        } else {
            merged.push(incoming[j]);
            j += 1;
        }
    }
    *acc = merged;
}

/// Picks the next mass slice starting at record `start`: the records that pass the full
/// index's global form bounds (`global_lo..=global_hi`), in mass order, with their original
/// mmap record indices. Stops before the record whose addition would exceed `target_bytes`.
/// Returns `(records, global record indices, next start)`.
fn choose_slice_records(
    mmap: &MmapCandidateIndex,
    idx: &crate::SearchIndex,
    tables: &crate::candidates::FormWalkTables,
    global_lo: f64,
    global_hi: f64,
    start: usize,
    target_bytes: u64,
    bin_width: f64,
) -> (Vec<IndexRecord>, Vec<u32>, usize) {
    let total = mmap.len();
    let mut records: Vec<IndexRecord> = Vec::new();
    let mut globals: Vec<u32> = Vec::new();
    let mut entries = 0u64;
    let mut i = start;
    while i < total {
        let rec = mmap.record_at(i);
        // With one fixed-modification form per record, the real form mass differs from the
        // rounded `mass_milli` by at most 0.5 mDa. Only records whose rounded mass sits at
        // the lower global bound can fall outside it; every later record passes.
        let may_be_outside_lower = (rec.mass_milli as f64 / 1000.0) <= global_lo + 0.0005;
        if may_be_outside_lower
            && !crate::candidates::record_may_have_forms_in(
                idx, tables, &rec, global_lo, global_hi,
            )
        {
            i += 1;
            continue;
        }
        let ions = 2u64 * u64::from(rec.length.saturating_sub(1));
        let n = records.len() as u64 + 1;
        let new_entries = entries + ions;
        let last_mass = rec.mass_milli as f64 / 1000.0;
        let hi = last_mass + 1.0;
        let n_bins = ((hi + PROTON + 1.0) / bin_width) as u64 + 2;
        let projected = projected_index_bytes(n, new_entries, n_bins.max(2), n);
        if !records.is_empty() && projected > target_bytes {
            break;
        }
        records.push(rec);
        globals.push(i as u32);
        entries = new_entries;
        i += 1;
    }
    let next = if records.is_empty() {
        i.max(start)
    } else {
        i
    };
    (records, globals, next)
}

/// Whether the full open index fits the current memory budget without slicing. Only
/// database indexes small enough to scan cheaply here can take the full-index path; a
/// production pangenome database (`149M` records) always uses the sliced path.
pub(super) fn full_open_index_fits(
    mmap: &MmapCandidateIndex,
    params: &SearchParams,
    tolerance: model::tolerance::Tolerance,
    budget: Option<super::IndexBudget>,
) -> bool {
    const MAX_SCAN_RECORDS: usize = 4_000_000;
    let total = mmap.len();
    if total == 0 || total > MAX_SCAN_RECORDS {
        return false;
    }
    let budget_bytes = std::env::var("ANDES_OPEN_INDEX_BUDGET_MB")
        .ok()
        .and_then(|v| v.parse::<u64>().ok())
        .map(|mb| mb.saturating_mul(1024 * 1024))
        .or_else(|| budget.and_then(|f| f()));
    let Some(budget_bytes) = budget_bytes else {
        return false;
    };
    let mut entries = 0u64;
    let mut last_mass = 0.0;
    for i in 0..total {
        let rec = mmap.record_at(i);
        entries += 2u64 * u64::from(rec.length.saturating_sub(1));
        last_mass = rec.mass_milli as f64 / 1000.0;
    }
    let max_mod = params
        .aa_set
        .distinct_mods()
        .iter()
        .filter(|m| !m.fixed)
        .map(|m| m.mass_delta.max(0.0))
        .fold(0.0_f64, f64::max);
    let max_sites = params.max_variable_mods_per_peptide + params.max_label_sites;
    let hi = last_mass + max_mod * f64::from(max_sites) + 1.0;
    let bin_width = tolerance.as_da(crate::fragments::index::VOTE_BIN_REF_MZ).max(0.001);
    let n_bins = ((hi + PROTON + 1.0) / bin_width) as u64 + 2;
    let projected = projected_index_bytes(total as u64, entries, n_bins.max(2), total as u64);
    projected <= budget_bytes
}

impl PreparedSearch<'_> {
    /// Whether the open search runs on mass-sliced shortlists instead of one full
    /// `ChunkFragmentIndex`.
    pub fn open_shortlists_enabled(&self) -> bool {
        self.params.open_search.is_some()
            && self.open_index.is_none()
            && self.index_budget.is_some()
    }

    /// Computes the open-search shortlist of every `(spectrum, charge)` in `spectra` by
    /// building the fixed-form open index in memory-budgeted mass slices, one at a time,
    /// and merging each slice's ranked top-k with the same order the full index uses.
    pub fn open_shortlists(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
    ) -> Vec<OpenSpectrumShortlists> {
        let t0 = std::time::Instant::now();
        let mut out: Vec<OpenSpectrumShortlists> = vec![Default::default(); spectra.len()];
        if spectra.is_empty() || params.open_search.is_none() {
            return out;
        }
        let mut accs: Vec<SmallVec<[(u8, Vec<ScoredForm>); 4]>> =
            vec![SmallVec::new(); spectra.len()];
        let mut units: Vec<QueryUnit> = Vec::new();
        for (i, spec) in spectra.iter().enumerate() {
            if spec.peaks.len() < params.min_peaks as usize {
                continue;
            }
            let charges: SmallVec<[u8; 4]> = match spec
                .precursor_charge
                .and_then(|z| u8::try_from(z).ok())
            {
                Some(z) if z > 0 => smallvec::smallvec![z],
                _ => params.charge_range.clone().collect(),
            };
            for z in charges {
                let (mut lo, mut hi) = (f64::MAX, f64::MIN);
                crate::precursor::matching::for_each_precursor_neutral_window(
                    spec,
                    z,
                    params,
                    params.precursor_mass_shift_ppm,
                    |a, b| {
                        lo = lo.min(a);
                        hi = hi.max(b);
                    },
                );
                if lo <= hi {
                    units.push(QueryUnit {
                        spectrum: i,
                        charge: z,
                        lo,
                        hi,
                    });
                    accs[i].push((z, Vec::new()));
                }
            }
        }
        if units.is_empty() {
            log::debug!(
                target: "open-slice",
                "no open precursor windows in {} spectra; no slices built",
                spectra.len()
            );
            return out;
        }

        let tolerance = self.scorer.feature_match_tolerance();
        let bin_width = tolerance.as_da(VOTE_BIN_REF_MZ).max(0.001);
        let top_k = params.fragment_index_top_k as usize;
        let min_matched = FRAGMENT_INDEX_MIN_MATCHED;
        let vote_peaks = vote_peaks_for(tolerance);
        let peaks_scale = super::recentre_scale(self.scorer.fragment_recentre_ppm()).unwrap_or(1.0);
        let budget = std::env::var("ANDES_OPEN_INDEX_BUDGET_MB")
            .ok()
            .and_then(|v| v.parse::<u64>().ok())
            .map(|mb| mb.saturating_mul(1024 * 1024))
            .or_else(|| self.index_budget.and_then(|f| f()))
            .unwrap_or(u64::MAX);
        let target = budget;
        log::debug!(
            target: "open-slice",
            "mass-sliced open index over {} records, budget {:.2} GB, target slice {:.2} GB",
            self.mmap_index.len(),
            budget as f64 / (1u64 << 30) as f64,
            target as f64 / (1u64 << 30) as f64
        );

        let total = self.mmap_index.len();
        let global_lo = if total == 0 {
            0.0
        } else {
            self.mmap_index.record_at(0).mass_milli as f64 / 1000.0
        };
        let global_last = if total == 0 {
            0.0
        } else {
            self.mmap_index.record_at(total - 1).mass_milli as f64 / 1000.0
        };
        let max_mod = params
            .aa_set
            .distinct_mods()
            .iter()
            .filter(|m| !m.fixed)
            .map(|m| m.mass_delta.max(0.0))
            .fold(0.0_f64, f64::max);
        let max_sites =
            params.max_variable_mods_per_peptide + params.max_label_sites;
        let global_hi = global_last + max_mod * f64::from(max_sites) + 1.0;
        let tables = crate::candidates::FormWalkTables::new(params);
        let mut start = 0usize;
        let mut n_slices = 0usize;
        while start < total {
            let (records, mut globals, next_start) = choose_slice_records(
                &self.mmap_index,
                self.idx,
                &tables,
                global_lo,
                global_hi,
                start,
                target,
                bin_width,
            );
            if records.is_empty() {
                if next_start <= start {
                    break;
                }
                start = next_start;
                continue;
            }
            let first_mass = records[0].mass_milli as f64 / 1000.0;
            let last_mass = records[records.len() - 1].mass_milli as f64 / 1000.0;
            let record_lo = first_mass - 0.01;
            let record_hi = last_mass + 0.01;
            if !units
                .iter()
                .any(|u| u.lo <= record_hi && u.hi >= record_lo)
            {
                start = next_start;
                continue;
            }
            // Widen the slice's own form bounds past the rounded record masses: the global
            // bounds filter above already selected the same records as the full index, so
            // this keeps `ChunkPlan::count` from dropping any of them.
            let lo = first_mass - 1.0;
            let hi = last_mass + 1.0;
            let mut built = Some(ChunkFragmentIndex::build_open_fixed(
                records,
                self.idx,
                params,
                tolerance,
                lo,
                hi,
            ));
            let mut halved = false;
            while built.is_none() && globals.len() > 1 {
                halved = true;
                let keep = globals.len() / 2;
                globals.truncate(keep);
                let records: Vec<IndexRecord> = globals
                    .iter()
                    .map(|&i| self.mmap_index.record_at(i as usize))
                    .collect();
                let first = records[0].mass_milli as f64 / 1000.0;
                let last = records[records.len() - 1].mass_milli as f64 / 1000.0;
                let lo = first - 1.0;
                let hi = last + 1.0;
                built = Some(ChunkFragmentIndex::build_open_fixed(
                    records,
                    self.idx,
                    params,
                    tolerance,
                    lo,
                    hi,
                ));
            }
            let Some(index) = built else {
                log::warn!(
                    target: "open-slice",
                    "a single-record open slice at {} does not fit the {:.2} GB memory budget; skipping it",
                    start,
                    budget as f64 / (1u64 << 30) as f64
                );
                start = globals.first().map_or(next_start, |&g| g as usize + 1);
                continue;
            };
            self.query_open_slice(
                &index,
                &globals,
                spectra,
                &units,
                &mut accs,
                params,
                tolerance,
                top_k,
                min_matched,
                vote_peaks,
                peaks_scale,
            );
            n_slices += 1;
            drop(index);
            if let Some(release) = self.memory_release {
                release();
            }
            // The next unprocessed record follows the last record this slice built:
            // when the projection chose the slice that is also `next_start`; when a build
            // retry halved it, it is the record after its last retained record.
            start = if halved {
                globals.last().map_or(next_start, |&g| g as usize + 1)
            } else {
                next_start
            };
        }
        for (slot, per_charge) in out.iter_mut().zip(accs.into_iter()) {
            for (z, forms) in per_charge {
                slot.push_charge(z, forms.into_iter().map(|s| s.form).collect());
            }
        }
        if !self.open_slice_logged.swap(true, std::sync::atomic::Ordering::Relaxed) {
            log::info!(
                target: "open-search-index",
                "mass-sliced open index: {n_slices} slices over {total} base records in {:.1} s",
                t0.elapsed().as_secs_f64()
            );
        } else {
            log::debug!(
                target: "open-slice",
                "mass-sliced open index: {n_slices} slices over {total} base records in {:.1} s",
                t0.elapsed().as_secs_f64()
            );
        }
        out
    }

    #[allow(clippy::too_many_arguments)]
    fn query_open_slice(
        &self,
        index: &ChunkFragmentIndex,
        record_globals: &[u32],
        spectra: &[Spectrum],
        units: &[QueryUnit],
        accs: &mut [SmallVec<[(u8, Vec<ScoredForm>); 4]>],
        params: &SearchParams,
        tolerance: model::tolerance::Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
        peaks_scale: f64,
    ) {
        let Some((slice_lo, slice_hi)) = index.form_mass_range() else {
            return;
        };
        let keep = |_| true;
        let queried: Vec<(usize, u8, Vec<ScoredForm>)> = units
            .par_iter()
            .filter(|unit| unit.lo <= slice_hi && unit.hi >= slice_lo)
            .filter_map(|unit| {
                let ranked = index.query_where_ranked(
                    &spectra[unit.spectrum],
                    &[unit.charge],
                    params,
                    tolerance,
                    top_k,
                    min_matched,
                    vote_peaks,
                    &keep,
                    None,
                    peaks_scale,
                );
                if ranked.is_empty() {
                    return None;
                }
                let incoming: Vec<ScoredForm> = ranked
                    .into_iter()
                    .map(|(id, votes, intensity)| ScoredForm {
                        form: OpenFormRef {
                            record: record_globals[index.form_record_at(id) as usize],
                            k: index.form_k_at(id),
                        },
                        mass: index.form_mass(id),
                        votes,
                        intensity,
                    })
                    .collect();
                Some((unit.spectrum, unit.charge, incoming))
            })
            .collect();
        for (spectrum, charge, incoming) in queried {
            let Some(acc) = accs[spectrum]
                .iter_mut()
                .find(|(z, _)| *z == charge)
                .map(|(_, forms)| forms)
            else {
                continue;
            };
            merge_top_k(acc, incoming, top_k);
        }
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
            let lo = self.mmap_index.record_at(0).mass_milli as f64 / 1000.0;
            let hi = self.mmap_index.record_at(total - 1).mass_milli as f64 / 1000.0 + 1.0;
            (lo, hi)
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
