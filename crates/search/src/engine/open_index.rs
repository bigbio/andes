//! Memory-bounded mass slicing of the open-search fragment index.
//!
//! The full open index of a large proteome (for example the pangenome database) can take
//! tens of gigabytes. This module builds one mass slice of `ChunkFragmentIndex` at a time,
//! queries the spectra whose open precursor window overlaps that slice, and keeps a bounded
//! top-k shortlist per (spectrum, charge). The slices are dropped between iterations, so the
//! largest slice is the memory peak instead of the whole database index.

use std::cmp::Ordering;

use model::mass::PROTON;
use rayon::prelude::*;
use smallvec::SmallVec;

use super::run::merge_units;
use super::{recalibrate_strong_over_spectrum, recentred_spectra, PreparedSearch};
use crate::candidates::records::{IndexRecord, MmapCandidateIndex};
use crate::candidates::{
    expand_base_record_bounded, record_form_metrics_bounded, record_may_have_forms_in,
};
use crate::fragments::index::{
    plan_open_query_cache, prepare_open_query, prepared_query_upper_bound, projected_index_bytes,
    vote_peaks_for, ChunkFragmentIndex, OpenVoteQuery, PRECURSOR_GATE_MARGIN_DA, VOTE_BIN_REF_MZ,
};
use crate::params::{ScoreMode, FRAGMENT_INDEX_MIN_MATCHED};
use crate::psm::TopNQueue;
use crate::SearchParams;
use model::Spectrum;

/// Target final heap size of one mass slice of the open fragment index.
const OPEN_SLICE_TARGET_BYTES: u64 = 150 * 1024 * 1024;
/// Rounded `mass_milli` differs from the exact form mass by at most 0.5 mDa.
const RECORD_MASS_ROUNDING_DA: f64 = 0.0005;
/// Margin when checking whether a precursor window overlaps a slice or record range.
const SLICE_OVERLAP_MARGIN_DA: f64 = 0.01;
/// Extra form-mass margin around the slice's record mass bounds.
const SLICE_MASS_MARGIN_DA: f64 = 1.0;
/// Numerical slack when passing exact scanned form masses back as builder bounds.
const SLICE_FORM_BOUND_SLACK_DA: f64 = 1e-6;
const OPEN_RELEASE_STRIDE: usize = 8;
const OPEN_QUERY_CACHE_SHARE: u64 = 8;
const OPEN_QUERY_CACHE_MAX_BYTES: u64 = 512 * 1024 * 1024;

fn global_form_bounds(mmap: &MmapCandidateIndex, params: &SearchParams) -> (f64, f64) {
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
        global_last + max_mod * f64::from(max_sites) + SLICE_MASS_MARGIN_DA,
    )
}

fn open_slice_multi_form(params: &SearchParams) -> bool {
    let variable = params.max_variable_mods_per_peptide > 0
        && params
            .aa_set
            .distinct_mods()
            .iter()
            .any(|m| !m.fixed);
    let labels = params.max_label_sites > 0 && params.aa_set.has_label_channels();
    variable || labels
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

/// Per-spectrum charge shortlist accumulator used while merging slices.
type FormAccs = SmallVec<[(u8, Vec<ScoredForm>); 4]>;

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
#[allow(clippy::too_many_arguments)]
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
        let may_be_outside_lower =
            (rec.mass_milli as f64 / 1000.0) <= global_lo + RECORD_MASS_ROUNDING_DA;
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
        let hi = last_mass + SLICE_MASS_MARGIN_DA;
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

struct FormSlice {
    records: Vec<IndexRecord>,
    globals: Vec<u32>,
    next_start: usize,
    form_lo: f64,
    form_hi: f64,
}

const SLICE_METRIC_BATCH: usize = 1 << 16;

#[derive(Clone, Copy)]
struct SliceRecordMetric {
    forms: u32,
    lo: f64,
    hi: f64,
}

struct FormSlicePlanner<'a> {
    mmap: &'a MmapCandidateIndex,
    db: &'a crate::SearchIndex,
    params: &'a SearchParams,
    tables: &'a crate::candidates::FormWalkTables,
    global_lo: f64,
    global_hi: f64,
    bin_width: f64,
    target_bytes: u64,
    active_lo: f64,
    active_hi: f64,
    cache_start: usize,
    cache: Vec<SliceRecordMetric>,
}

impl<'a> FormSlicePlanner<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        mmap: &'a MmapCandidateIndex,
        db: &'a crate::SearchIndex,
        params: &'a SearchParams,
        tables: &'a crate::candidates::FormWalkTables,
        global_lo: f64,
        global_hi: f64,
        bin_width: f64,
        target_bytes: u64,
        active_lo: f64,
        active_hi: f64,
    ) -> Self {
        Self {
            mmap,
            db,
            params,
            tables,
            global_lo,
            global_hi,
            bin_width,
            target_bytes,
            active_lo,
            active_hi,
            cache_start: 0,
            cache: Vec::new(),
        }
    }

    fn metric_at(&mut self, i: usize) -> SliceRecordMetric {
        let cache_end = self.cache_start + self.cache.len();
        if i < self.cache_start || i >= cache_end {
            let end = (i + SLICE_METRIC_BATCH).min(self.mmap.len());
            self.cache = (i..end)
                .into_par_iter()
                .map(|idx| {
                    let rec = self.mmap.record_at(idx);
                    if !record_may_have_forms_in(
                        self.db,
                        self.tables,
                        &rec,
                        self.active_lo,
                        self.active_hi,
                    ) {
                        return SliceRecordMetric {
                            forms: 0,
                            lo: f64::INFINITY,
                            hi: f64::NEG_INFINITY,
                        };
                    }
                    let m = record_form_metrics_bounded(
                        self.db,
                        self.params,
                        self.tables,
                        &rec,
                        self.global_lo,
                        self.global_hi,
                    );
                    SliceRecordMetric {
                        forms: m.forms,
                        lo: m.lo,
                        hi: m.hi,
                    }
                })
                .collect();
            self.cache_start = i;
        }
        self.cache[i - self.cache_start]
    }

    fn take_slice(&mut self, start: usize) -> FormSlice {
        let mut records: Vec<IndexRecord> = Vec::new();
        let mut globals: Vec<u32> = Vec::new();
        let mut forms = 0u64;
        let mut entries = 0u64;
        let mut form_lo = f64::INFINITY;
        let mut form_hi = f64::NEG_INFINITY;
        let mut i = start;
        let total = self.mmap.len();
        while i < total {
            let rec = self.mmap.record_at(i);
            let m = self.metric_at(i);
            if m.forms == 0 {
                i += 1;
                continue;
            }
            let ions = 2u64 * u64::from(rec.length.saturating_sub(1));
            let new_forms = forms + u64::from(m.forms);
            let new_entries = entries + u64::from(m.forms) * ions;
            let new_lo = form_lo.min(m.lo);
            let new_hi = form_hi.max(m.hi);
            let n_bins = if new_hi > 0.0 {
                ((new_hi + SLICE_FORM_BOUND_SLACK_DA + PROTON + 1.0) / self.bin_width) as u64
                    + 2
            } else {
                2
            };
            let projected = projected_index_bytes(
                new_forms,
                new_entries,
                n_bins.max(2),
                records.len() as u64 + 1,
            );
            if !records.is_empty() && projected > self.target_bytes {
                break;
            }
            records.push(rec);
            globals.push(i as u32);
            forms = new_forms;
            entries = new_entries;
            form_lo = new_lo;
            form_hi = new_hi;
            i += 1;
        }
        let next_start = if records.is_empty() { i.max(start) } else { i };
        FormSlice {
            records,
            globals,
            next_start,
            form_lo,
            form_hi,
        }
    }
}

impl PreparedSearch<'_> {
    /// Whether the open search runs on mass-sliced shortlists.
    pub fn open_shortlists_enabled(&self) -> bool {
        self.params.open_search.is_some()
    }

    /// Computes the open-search shortlist of every `(spectrum, charge)` in `spectra` by
    /// building the open index in mass slices, one at a time, and merging each slice's
    /// ranked top-k with the same order the full index uses.
    pub fn open_shortlists(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
    ) -> Result<Vec<OpenSpectrumShortlists>, String> {
        self.open_shortlists_with_target(spectra, params, OPEN_SLICE_TARGET_BYTES)
    }

    #[allow(clippy::too_many_arguments)]
    fn prepare_open_queries(
        &self,
        spectra: &[Spectrum],
        units: &[QueryUnit],
        params: &SearchParams,
        tolerance: model::tolerance::Tolerance,
        vote_peaks: usize,
        peaks_scale: f64,
    ) -> Vec<Option<Box<OpenVoteQuery>>> {
        let cache_budget = self
            .index_budget
            .and_then(|budget| budget())
            .map(|budget| (budget / OPEN_QUERY_CACHE_SHARE).min(OPEN_QUERY_CACHE_MAX_BYTES))
            .unwrap_or(0);
        let slot_bytes = (units.len() as u64)
            .saturating_mul(std::mem::size_of::<Option<Box<OpenVoteQuery>>>() as u64);
        let cache_budget = cache_budget.saturating_sub(slot_bytes);
        let estimates = units
            .iter()
            .map(|unit| prepared_query_upper_bound(&spectra[unit.spectrum], params));
        let (cache_mask, cached_bytes) = plan_open_query_cache(estimates, cache_budget);
        if cached_bytes == 0 {
            return Vec::new();
        }
        units
            .par_iter()
            .enumerate()
            .map(|(i, unit)| {
                if !cache_mask[i] {
                    return None;
                }
                prepare_open_query(
                    &spectra[unit.spectrum],
                    unit.charge,
                    params,
                    tolerance,
                    vote_peaks,
                    peaks_scale,
                )
                .map(Box::new)
            })
            .collect()
    }

    /// [`Self::open_shortlists`] with an explicit final slice size, for tests that compare
    /// one slice with several.
    pub(crate) fn open_shortlists_with_target(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
        target: u64,
    ) -> Result<Vec<OpenSpectrumShortlists>, String> {
        let t0 = std::time::Instant::now();
        let mut out: Vec<OpenSpectrumShortlists> = vec![Default::default(); spectra.len()];
        if spectra.is_empty() || params.open_search.is_none() {
            return Ok(out);
        }
        let mut accs: Vec<FormAccs> = vec![SmallVec::new(); spectra.len()];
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
            return Ok(out);
        }

        let tolerance = self.scorer.feature_match_tolerance();
        let bin_width = tolerance.as_da(VOTE_BIN_REF_MZ).max(0.001);
        let top_k = params.fragment_index_top_k as usize;
        let min_matched = FRAGMENT_INDEX_MIN_MATCHED;
        let vote_peaks = vote_peaks_for(tolerance);
        let peaks_scale = super::recentre_scale(self.scorer.fragment_recentre_ppm()).unwrap_or(1.0);
        log::debug!(
            target: "open-slice",
            "mass-sliced open index over {} records, target slice {:.1} MiB",
            self.mmap_index.len(),
            target as f64 / (1024.0 * 1024.0)
        );
        let t_prepare = std::time::Instant::now();
        let prepared_queries =
            self.prepare_open_queries(spectra, &units, params, tolerance, vote_peaks, peaks_scale);
        let prepare_secs = t_prepare.elapsed().as_secs_f64();

        let total = self.mmap_index.len();
        let (global_lo, global_hi) = global_form_bounds(&self.mmap_index, params);
        let tables = crate::candidates::FormWalkTables::new(params);
        let multi_form = open_slice_multi_form(params);
        let active_lo = units
            .iter()
            .map(|u| u.lo)
            .fold(f64::INFINITY, f64::min)
            - PRECURSOR_GATE_MARGIN_DA;
        let active_hi = units
            .iter()
            .map(|u| u.hi)
            .fold(f64::NEG_INFINITY, f64::max)
            + PRECURSOR_GATE_MARGIN_DA;
        let mut planner = FormSlicePlanner::new(
            &self.mmap_index,
            self.idx,
            params,
            &tables,
            global_lo,
            global_hi,
            bin_width,
            target,
            active_lo,
            active_hi,
        );
        let mut plan_secs = 0.0f64;
        let mut build_secs = 0.0f64;
        let mut query_secs = 0.0f64;
        let mut start = 0usize;
        let mut n_slices = 0usize;
        let mut slices_since_release = 0usize;
        while start < total {
            let (records, globals, next_start, form_bounds) = if multi_form {
                let t = std::time::Instant::now();
                let slice = planner.take_slice(start);
                plan_secs += t.elapsed().as_secs_f64();
                (
                    slice.records,
                    slice.globals,
                    slice.next_start,
                    Some((slice.form_lo, slice.form_hi)),
                )
            } else {
                let (records, globals, next_start) = choose_slice_records(
                    &self.mmap_index,
                    self.idx,
                    &tables,
                    global_lo,
                    global_hi,
                    start,
                    target,
                    bin_width,
                );
                (records, globals, next_start, None)
            };
            if records.is_empty() {
                if next_start <= start {
                    break;
                }
                start = next_start;
                continue;
            }
            let (overlap_lo, overlap_hi) = match form_bounds {
                Some((lo, hi)) => (lo, hi),
                None => {
                    let first_mass = records[0].mass_milli as f64 / 1000.0;
                    let last_mass = records[records.len() - 1].mass_milli as f64 / 1000.0;
                    (
                        first_mass - SLICE_OVERLAP_MARGIN_DA,
                        last_mass + SLICE_OVERLAP_MARGIN_DA,
                    )
                }
            };
            if !units.iter().any(|u| {
                u.lo <= overlap_hi + PRECURSOR_GATE_MARGIN_DA
                    && u.hi >= overlap_lo - PRECURSOR_GATE_MARGIN_DA
            }) {
                start = next_start;
                continue;
            }
            let t_build = std::time::Instant::now();
            let index = if let Some((form_lo, form_hi)) = form_bounds {
                let index = ChunkFragmentIndex::build(
                    records,
                    self.idx,
                    params,
                    tolerance,
                    form_lo - SLICE_FORM_BOUND_SLACK_DA,
                    form_hi + SLICE_FORM_BOUND_SLACK_DA,
                );
                if index.base_record_count() != globals.len() {
                    return Err(
                        "open-search slice dropped base records during enumeration".to_string(),
                    );
                }
                index
            } else {
                let first_mass = records[0].mass_milli as f64 / 1000.0;
                let last_mass = records[records.len() - 1].mass_milli as f64 / 1000.0;
                ChunkFragmentIndex::build_open_fixed(
                    records,
                    self.idx,
                    params,
                    tolerance,
                    first_mass - SLICE_MASS_MARGIN_DA,
                    last_mass + SLICE_MASS_MARGIN_DA,
                )?
            };
            build_secs += t_build.elapsed().as_secs_f64();
            let t_query = std::time::Instant::now();
            self.query_open_slice(
                &index,
                &globals,
                spectra,
                &units,
                &prepared_queries,
                &mut accs,
                params,
                tolerance,
                top_k,
                min_matched,
                vote_peaks,
                peaks_scale,
            );
            query_secs += t_query.elapsed().as_secs_f64();
            n_slices += 1;
            drop(index);
            slices_since_release += 1;
            if slices_since_release >= OPEN_RELEASE_STRIDE {
                if let Some(release) = self.memory_release {
                    release();
                }
                slices_since_release = 0;
            }
            start = next_start;
        }
        if slices_since_release > 0 {
            if let Some(release) = self.memory_release {
                release();
            }
        }
        for (slot, per_charge) in out.iter_mut().zip(accs) {
            for (z, forms) in per_charge {
                slot.push_charge(z, forms.into_iter().map(|s| s.form).collect());
            }
        }
        log::info!(
            target: "open-search-index",
            "mass-sliced open index: {n_slices} slices over {total} base records in {:.1} s (plan {:.1} s, prepare {:.1} s, build {:.1} s, query {:.1} s)",
            t0.elapsed().as_secs_f64(),
            plan_secs,
            prepare_secs,
            build_secs,
            query_secs
        );
        Ok(out)
    }

    #[allow(clippy::too_many_arguments)]
    fn query_open_slice(
        &self,
        index: &ChunkFragmentIndex,
        record_globals: &[u32],
        spectra: &[Spectrum],
        units: &[QueryUnit],
        queries: &[Option<Box<OpenVoteQuery>>],
        accs: &mut [FormAccs],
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
            .enumerate()
            .filter(|(_, unit)| {
                unit.lo <= slice_hi + PRECURSOR_GATE_MARGIN_DA
                    && unit.hi >= slice_lo - PRECURSOR_GATE_MARGIN_DA
            })
            .filter_map(|(idx, unit)| {
                let ranked = match queries.get(idx).and_then(|q| q.as_deref()) {
                    Some(query) => {
                        index.query_prepared_ranked(query, tolerance, top_k, min_matched)
                    }
                    None => index.query_where_ranked(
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
                    ),
                };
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
