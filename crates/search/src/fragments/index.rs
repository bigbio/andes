use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;

use crate::candidates::{
    expand_base_record_bounded, for_each_record_form_masses_bounded, record_may_have_forms_in,
    Candidate, FormWalkTables,
};
use crate::candidates::records::IndexRecord;
use crate::index::SearchIndex;
use crate::params::SearchParams;
use crate::precursor::calibration::observed_neutral_mass;
use model::mass::{H2O, PROTON};
use model::spectrum::Spectrum;
use model::tolerance::Tolerance;

mod peaks;

pub(crate) use peaks::{
    take_votes, BlockCounts, PeakBlock, PeakQuery, BLOCK_QUERIES, INDEXED_PEAK_BYTES,
};

struct GroupPass1 {
    forms: Vec<(f64, u32, u32)>,
    forms_per_record: Vec<u32>,
    counts: Vec<u32>,
}

/// The per-thread buffers of [`ChunkFragmentIndex::vote`]: one partition's counts, the
/// matches in vote order, the same matches grouped by partition, the partition ends, and the
/// peak intensities [`vote_intensity_floor`] selects from.
struct VoteBuffers {
    counts: Vec<(u16, f32)>,
    pairs: Vec<(u32, f32)>,
    grouped: Vec<(u32, f32)>,
    ends: Vec<usize>,
    intensities: Vec<f32>,
}

/// log2 of the form ids per vote partition: a partition's counts (8 bytes per form) fill
/// 32 KiB, so they stay in the L1 data cache while its matches are summed.
const VOTE_PARTITION_BITS: u32 = 12;

thread_local! {
    static VOTE_BUF: std::cell::RefCell<VoteBuffers> = const {
        std::cell::RefCell::new(VoteBuffers {
            counts: Vec::new(),
            pairs: Vec::new(),
            grouped: Vec::new(),
            ends: Vec::new(),
            intensities: Vec::new(),
        })
    };
}

pub struct ChunkFragmentIndex {
    records: Vec<IndexRecord>,
    tables: FormWalkTables,
    mass_lo: f64,
    mass_hi: f64,
    form_record: Vec<u32>,
    form_k: Vec<u32>,
    form_mass: Vec<f64>,
    bin_width: f64,
    bin_start: Vec<u64>,
    entries: Vec<(u32, f32)>,
    n_blocks: usize,
    block_first_id: Vec<u32>,
    block_off: Vec<u32>,
    form_rt_min: Vec<std::sync::OnceLock<f32>>,
    rt_sigma_min: f64,
}

/// What a query needs to compute a form's calibrated RT on first use: the andes-rt model, the
/// search's cache of its raw predictions and the run's prior.
pub struct FormRtSource<'a> {
    pub db: &'a SearchIndex,
    pub params: &'a SearchParams,
    pub model: &'a crate::dia::FormRtModel,
    pub cache: &'a crate::dia::FormRtCache,
    pub prior: &'a crate::dia::DiaRtPrior,
}

/// Mean ion entries per (bin, form-id block) cell; sets the block granularity a query's
/// form-id range is cut to inside each bin.
const ENTRIES_PER_CELL: usize = 4;
/// m/z at which one bin is one fragment tolerance wide. Bins are narrower than the tolerance
/// above it, so a peak reads little more than its own tolerance window of ions.
const VOTE_BIN_REF_MZ: f64 = 500.0;

pub(crate) fn by_ions_from_masses(masses: &[f64], out: &mut Vec<f32>) {
    let n = masses.len();
    if n < 2 {
        return;
    }
    let mut prefix = 0.0;
    for m in &masses[..n - 1] {
        prefix += m;
        out.push((prefix + PROTON) as f32);
    }
    let mut suffix = 0.0;
    for m in masses[1..].iter().rev() {
        suffix += m;
        out.push((suffix + H2O + PROTON) as f32);
    }
}

#[inline]
pub(crate) fn neutral_mass(masses: &[f64]) -> f64 {
    masses.iter().sum::<f64>() + H2O
}

/// Share of the memory budget the bin counts of a counting pass may take, over all its groups
/// of records.
const BIN_COUNTS_BUDGET_SHARE: f64 = 0.25;

/// Forms a group of records counts between two checks of the whole pass against the budget.
const FORMS_PER_BUDGET_CHECK: u64 = 4096;

/// A chunk index that was not built: the arrays it allocates after its counting pass would
/// not fit the memory budget.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ChunkTooLarge {
    /// Bytes the index would allocate after its counting pass, estimated from the records
    /// counted when the pass stopped.
    pub projected_bytes: u64,
    /// Bytes the caller allowed.
    pub budget_bytes: u64,
}

/// What the counting pass of a chunk index leaves to the pass that fills it: the records
/// with forms in the mass window, their forms, and the ion count of every bin, per group of
/// records.
struct ChunkPlan {
    records: Vec<IndexRecord>,
    tables: FormWalkTables,
    mass_lo: f64,
    mass_hi: f64,
    bin_width: f64,
    n_bins: usize,
    groups: Vec<std::ops::Range<usize>>,
    pass1: Vec<GroupPass1>,
}

/// Bytes of the arrays a chunk index allocates after its counting pass, for `n_forms` forms
/// and `n_entries` ion entries of `n_records` records over `n_bins` bins: the mass-sorted
/// form list and the per-form tables, the ion entries, the per-bin block offsets and the
/// bin and record starts.
fn projected_bytes(n_forms: u64, n_entries: u64, n_bins: u64, n_records: u64) -> u64 {
    use std::mem::size_of;
    let per_form = size_of::<(f64, u32, u32)>() + 3 * size_of::<u32>() + size_of::<f64>();
    let n_blocks = block_count(n_entries, n_bins);
    n_forms
        .saturating_mul(per_form as u64)
        .saturating_add(n_entries.saturating_mul(size_of::<(u32, f32)>() as u64))
        .saturating_add(
            n_bins
                .saturating_mul(n_blocks + 1)
                .saturating_mul(size_of::<u32>() as u64),
        )
        .saturating_add((n_blocks + 1).saturating_mul(size_of::<u32>() as u64))
        .saturating_add((n_bins + n_records + 2).saturating_mul(size_of::<u64>() as u64))
}

/// What the groups of a counting pass have counted so far, together, and the budget it is held
/// to.
struct CountTally {
    n_bins: u64,
    n_records: u64,
    budget_bytes: Option<u64>,
    forms: AtomicU64,
    entries: AtomicU64,
    records: AtomicU64,
}

impl CountTally {
    fn new(n_bins: usize, n_records: usize, budget_bytes: Option<u64>) -> Self {
        Self {
            n_bins: n_bins as u64,
            n_records: n_records as u64,
            budget_bytes,
            forms: AtomicU64::new(0),
            entries: AtomicU64::new(0),
            records: AtomicU64::new(0),
        }
    }

    /// Adds what a group counted since it last reported. Fails once the index of the forms and
    /// ions counted so far would not fit the budget, with the size of the whole chunk's index
    /// at the forms and ions per record counted so far.
    fn add(&self, forms: u64, entries: u64, records: u64) -> Result<(), ChunkTooLarge> {
        let forms = self.forms.fetch_add(forms, Ordering::Relaxed) + forms;
        let entries = self.entries.fetch_add(entries, Ordering::Relaxed) + entries;
        let records = self.records.fetch_add(records, Ordering::Relaxed) + records;
        let Some(budget_bytes) = self.budget_bytes else {
            return Ok(());
        };
        if projected_bytes(forms, entries, self.n_bins, self.n_records) <= budget_bytes {
            return Ok(());
        }
        let whole = |n: u64| {
            let scaled = u128::from(n) * u128::from(self.n_records) / u128::from(records.max(1));
            u64::try_from(scaled).unwrap_or(u64::MAX).max(n)
        };
        Err(ChunkTooLarge {
            projected_bytes: projected_bytes(
                whole(forms),
                whole(entries),
                self.n_bins,
                self.n_records,
            ),
            budget_bytes,
        })
    }
}

/// The groups `n_records` records are counted in on `threads` threads: a few per thread, and
/// no more than keep the bin counts within their share of the budget.
fn count_groups(
    threads: usize,
    n_records: usize,
    n_bins: usize,
    budget_bytes: Option<u64>,
) -> usize {
    let affordable = budget_bytes.map_or(usize::MAX, |budget| {
        let counts_bytes = n_bins.max(1) * std::mem::size_of::<u32>();
        (budget as f64 * BIN_COUNTS_BUDGET_SHARE) as usize / counts_bytes
    });
    (threads * 4).min(affordable).clamp(1, n_records.max(1))
}

/// The form-id blocks each bin of an index of `n_entries` ion entries over `n_bins` bins is
/// cut into.
fn block_count(n_entries: u64, n_bins: u64) -> u64 {
    (n_entries / (n_bins.max(1) * ENTRIES_PER_CELL as u64)).clamp(1, u64::from(u16::MAX))
}

impl ChunkFragmentIndex {
    /// Builds the index of the forms of `records` with a mass in `mass_lo..=mass_hi`,
    /// whatever memory it takes.
    pub fn build(
        records: Vec<IndexRecord>,
        db: &SearchIndex,
        params: &SearchParams,
        fragment_tol: Tolerance,
        mass_lo: f64,
        mass_hi: f64,
    ) -> Self {
        match Self::build_within(records, db, params, fragment_tol, mass_lo, mass_hi, None) {
            Ok(index) => index,
            Err(_) => unreachable!("an index without a budget is always built"),
        }
    }

    /// [`Self::build`] under a memory budget: when the arrays allocated after the counting
    /// pass would take more than `budget_bytes`, the pass stops as soon as it has counted that
    /// much, none of them is allocated and the projected size is returned. Without a budget
    /// the index is always built.
    pub fn build_within(
        records: Vec<IndexRecord>,
        db: &SearchIndex,
        params: &SearchParams,
        fragment_tol: Tolerance,
        mass_lo: f64,
        mass_hi: f64,
        budget_bytes: Option<u64>,
    ) -> Result<Self, ChunkTooLarge> {
        let (_, plan) = ChunkPlan::count(
            records,
            db,
            params,
            fragment_tol,
            (mass_lo, mass_hi),
            budget_bytes,
        );
        Ok(plan?.fill(db, params))
    }
}

impl ChunkPlan {
    /// The counting pass: keeps the records with forms in the mass window and counts their
    /// forms and the ions of every bin, until the index would not fit `budget_bytes`. The
    /// tally holds what was counted either way.
    fn count(
        records: Vec<IndexRecord>,
        db: &SearchIndex,
        params: &SearchParams,
        fragment_tol: Tolerance,
        (mass_lo, mass_hi): (f64, f64),
        budget_bytes: Option<u64>,
    ) -> (CountTally, Result<Self, ChunkTooLarge>) {
        let bin_width = fragment_tol.as_da(VOTE_BIN_REF_MZ).max(0.001);
        let tables = FormWalkTables::new(params);
        let records: Vec<IndexRecord> = records
            .into_par_iter()
            .filter(|rec| record_may_have_forms_in(db, &tables, rec, mass_lo, mass_hi))
            .collect();
        let n_bins = if mass_hi > 0.0 {
            ((mass_hi + PROTON + 1.0) / bin_width) as usize + 2
        } else {
            2
        };

        let n_groups = count_groups(
            rayon::current_num_threads(),
            records.len(),
            n_bins,
            budget_bytes,
        );
        let group_len = records.len().div_ceil(n_groups).max(1);
        let groups: Vec<std::ops::Range<usize>> = (0..records.len())
            .step_by(group_len)
            .map(|a| a..(a + group_len).min(records.len()))
            .collect();

        let tally = CountTally::new(n_bins, records.len(), budget_bytes);
        let pass1: Result<Vec<GroupPass1>, ChunkTooLarge> = groups
            .par_iter()
            .map(|range| {
                let mut forms: Vec<(f64, u32, u32)> = Vec::new();
                let mut forms_per_record: Vec<u32> = Vec::with_capacity(range.len());
                let mut counts = vec![0u32; n_bins];
                let mut ions: Vec<f32> = Vec::new();
                let mut entries = 0u64;
                let mut reported = (0u64, 0u64, range.start);
                for r in range.clone() {
                    let before = forms.len();
                    for_each_record_form_masses_bounded(
                        db,
                        params,
                        &tables,
                        &records[r],
                        mass_lo,
                        mass_hi,
                        |k, masses| {
                            forms.push((neutral_mass(masses), r as u32, k as u32));
                            ions.clear();
                            by_ions_from_masses(masses, &mut ions);
                            entries += ions.len() as u64;
                            for &mz in &ions {
                                counts[(mz as f64 / bin_width) as usize] += 1;
                            }
                        },
                    );
                    forms_per_record.push((forms.len() - before) as u32);
                    let n_forms = forms.len() as u64;
                    if r + 1 == range.end || n_forms - reported.0 >= FORMS_PER_BUDGET_CHECK {
                        tally.add(
                            n_forms - reported.0,
                            entries - reported.1,
                            (r + 1 - reported.2) as u64,
                        )?;
                        reported = (n_forms, entries, r + 1);
                    }
                }
                Ok(GroupPass1 {
                    forms,
                    forms_per_record,
                    counts,
                })
            })
            .collect();
        let plan = pass1
            .and_then(|pass1| tally.add(0, 0, 0).map(|()| pass1))
            .map(|pass1| Self {
                records,
                tables,
                mass_lo,
                mass_hi,
                bin_width,
                n_bins,
                groups,
                pass1,
            });
        (tally, plan)
    }

    /// The filling pass: sorts the forms by mass and writes every ion into its bin.
    fn fill(self, db: &SearchIndex, params: &SearchParams) -> ChunkFragmentIndex {
        let Self {
            records,
            tables,
            mass_lo,
            mass_hi,
            bin_width,
            n_bins,
            groups,
            pass1,
        } = self;
        let mut cursors: Vec<Vec<u32>> = Vec::with_capacity(pass1.len());
        let mut bin_start = vec![0u64; n_bins + 1];
        let mut running = vec![0u32; n_bins];
        let mut forms_by_group: Vec<Vec<(f64, u32, u32)>> = Vec::with_capacity(pass1.len());
        let mut record_form_start: Vec<u64> = Vec::with_capacity(records.len() + 1);
        record_form_start.push(0);
        for g in pass1 {
            let mut c = g.counts;
            for (slot, run) in c.iter_mut().zip(running.iter_mut()) {
                let n = *slot;
                *slot = *run;
                *run += n;
            }
            cursors.push(c);
            for n in g.forms_per_record {
                let last = *record_form_start.last().unwrap();
                record_form_start.push(last + n as u64);
            }
            forms_by_group.push(g.forms);
        }
        for b in 0..n_bins {
            bin_start[b + 1] = bin_start[b] + running[b] as u64;
        }
        drop(running);
        let n_entries = bin_start[n_bins] as usize;

        let mut all: Vec<(f64, u32, u32)> = forms_by_group.into_iter().flatten().collect();
        all.par_sort_unstable_by(|a, b| {
            a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2))
        });
        let n_forms = all.len();
        let form_record: Vec<u32> = all.par_iter().map(|f| f.1).collect();
        let form_k: Vec<u32> = all.par_iter().map(|f| f.2).collect();
        let form_mass: Vec<f64> = all.par_iter().map(|f| f.0).collect();
        let mut form_ids = vec![0u32; n_forms];
        for (id, &(_, r, k)) in all.iter().enumerate() {
            form_ids[(record_form_start[r as usize] + k as u64) as usize] = id as u32;
        }
        drop(all);
        log::debug!(
            target: "fragment-index",
            "chunk window {:.1}-{:.1} Da, {} records, {} forms, {} ion entries, {} bins",
            mass_lo,
            mass_hi,
            records.len(),
            n_forms,
            n_entries,
            n_bins
        );

        let mut entries: Vec<(u32, f32)> = vec![(0, 0.0); n_entries];
        {
            let base = entries.as_mut_ptr() as usize;
            groups
                .par_iter()
                .zip(cursors.into_par_iter())
                .for_each(|(range, mut cursor)| {
                    let mut ions: Vec<f32> = Vec::new();
                    for r in range.clone() {
                        let first = record_form_start[r] as usize;
                        for_each_record_form_masses_bounded(
                            db,
                            params,
                            &tables,
                            &records[r],
                            mass_lo,
                            mass_hi,
                            |k, masses| {
                                let form_id = form_ids[first + k];
                                ions.clear();
                                by_ions_from_masses(masses, &mut ions);
                                for &mz in &ions {
                                    let b = (mz as f64 / bin_width) as usize;
                                    let pos = bin_start[b] as usize + cursor[b] as usize;
                                    cursor[b] += 1;
                                    debug_assert!(pos < bin_start[b + 1] as usize);
                                    // SAFETY: pass 1 counted exactly these ions
                                    unsafe {
                                        (base as *mut (u32, f32)).add(pos).write((form_id, mz));
                                    }
                                }
                            },
                        );
                    }
                });
        }
        let n_blocks = block_count(n_entries as u64, n_bins as u64) as usize;
        let block_first_id: Vec<u32> = (0..=n_blocks)
            .map(|k| {
                if k == 0 {
                    0
                } else if k == n_blocks {
                    n_forms as u32
                } else {
                    let edge = mass_lo + (mass_hi - mass_lo) * (k as f64) / (n_blocks as f64);
                    form_mass.partition_point(|&m| m < edge) as u32
                }
            })
            .collect();
        let mut block_off = vec![0u32; n_bins * (n_blocks + 1)];
        {
            let starts = &bin_start;
            let first = &block_first_id;
            let base = entries.as_mut_ptr() as usize;
            block_off
                .par_chunks_mut(n_blocks + 1)
                .enumerate()
                .for_each(|(b, offs)| {
                    let (lo, hi) = (starts[b] as usize, starts[b + 1] as usize);
                    // SAFETY: bins are disjoint ranges of `entries`, and no
                    let seg = unsafe {
                        std::slice::from_raw_parts_mut((base as *mut (u32, f32)).add(lo), hi - lo)
                    };
                    sort_bin_by_block(seg, first, offs);
                });
        }
        ChunkFragmentIndex {
            records,
            tables,
            mass_lo,
            mass_hi,
            form_record,
            form_k,
            form_mass,
            bin_width,
            bin_start,
            entries,
            n_blocks,
            block_first_id,
            block_off,
            form_rt_min: Vec::new(),
            rt_sigma_min: f64::NAN,
        }
    }
}

impl ChunkFragmentIndex {
    /// Makes the DIA queries rank the vote cut with the RT term of [`crate::dia`]: a
    /// form's calibrated RT (minutes), predicted from its own sequence and mapped by the prior
    /// of the query's [`FormRtSource`], is computed the first time a query ranks the form.
    /// Forms the model cannot encode get NaN and the capped penalty.
    pub fn enable_rt(&mut self, prior: &crate::dia::DiaRtPrior) {
        self.form_rt_min = (0..self.form_mass.len())
            .map(|_| std::sync::OnceLock::new())
            .collect();
        self.rt_sigma_min = prior.sigma_min();
    }

    /// The calibrated RT (minutes) of form `id`.
    fn form_rt(&self, id: u32, rt: &FormRtSource<'_>) -> f32 {
        *self.form_rt_min[id as usize].get_or_init(|| {
            let cands = expand_base_record_bounded(
                rt.db,
                rt.params,
                &self.tables,
                &self.records[self.form_record[id as usize] as usize],
                self.mass_lo,
                self.mass_hi,
                &[self.form_k[id as usize]],
            );
            let raw = cands
                .first()
                .map_or(f32::NAN, |c| rt.cache.get_or_predict(&c.peptide, rt.model));
            rt.prior.apply(f64::from(raw)) as f32
        })
    }

    /// Rank key of the RT-aware vote cut for one form at scan RT `scan_rt_min`.
    #[inline]
    fn rt_key(&self, id: u32, votes: u16, scan_rt_min: f64, rt: &FormRtSource<'_>) -> f64 {
        let pred = f64::from(self.form_rt(id, rt));
        f64::from(votes) + crate::dia::rt_penalty(scan_rt_min - pred, self.rt_sigma_min)
    }

    pub fn n_forms(&self) -> usize {
        self.form_mass.len()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn query(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
    ) -> Vec<(u32, u16)> {
        self.query_where(
            spec,
            charges,
            params,
            fragment_tol,
            top_k,
            min_matched,
            vote_peaks,
            &|_| true,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn query_where(
        &self,
        spec: &Spectrum,
        charges: &[u8],
        params: &SearchParams,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
        keep: &dyn Fn(f64) -> bool,
        rt: Option<&FormRtSource<'_>>,
    ) -> Vec<(u32, u16)> {
        let shift_ppm = params.precursor_mass_shift_ppm;
        let mut exact: smallvec::SmallVec<[(f64, f64); 16]> = smallvec::SmallVec::new();
        for &z in charges {
            crate::precursor::matching::for_each_precursor_neutral_window(
                spec,
                z,
                params,
                shift_ppm,
                |w_lo, w_hi| exact.push(with_gate_margin(w_lo, w_hi)),
            );
        }
        if exact.is_empty() {
            return Vec::new();
        }
        let complement_mass: Option<f64> = match (params.open_search.is_some(), charges) {
            (true, &[z]) => Some(observed_neutral_mass(
                spec.precursor_mz,
                f64::from(z),
                shift_ppm,
            )),
            _ => None,
        };
        let ranges = merged_ranges(&exact);
        let mut sel = self.vote(
            spec,
            &ranges,
            fragment_tol,
            min_matched,
            vote_peaks,
            complement_mass.as_slice(),
        );
        match (
            spec.rt_seconds
                .filter(|t| params.dia && t.is_finite() && !self.form_rt_min.is_empty()),
            rt,
        ) {
            (Some(t), Some(rt)) => {
                let scan_rt_min = t / SECS_PER_MIN;
                select_top_k_kept_by(
                    &mut sel,
                    top_k,
                    |id| keep(self.form_mass[id as usize]),
                    |id, v| self.rt_key(id, v, scan_rt_min, rt),
                );
            }
            _ => {
                sel.retain(|&(id, _, _)| keep(self.form_mass[id as usize]));
                select_top_k(&mut sel, top_k)
            }
        }
        sel.into_iter().map(|(id, v, _)| (id, v)).collect()
    }

    #[allow(clippy::too_many_arguments)]
    pub fn query_mass_range(
        &self,
        spec: &Spectrum,
        lo: f64,
        hi: f64,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
        vote_peaks: usize,
    ) -> Vec<(u32, u16)> {
        if lo > hi {
            return Vec::new();
        }
        let mut sel = self.vote(
            spec,
            &[(lo, hi)],
            fragment_tol,
            min_matched,
            vote_peaks,
            &[],
        );
        select_top_k(&mut sel, top_k);
        sel.into_iter().map(|(id, v, _)| (id, v)).collect()
    }

    pub fn form_mass(&self, id: u32) -> f64 {
        self.form_mass[id as usize]
    }

    /// Form `id`'s base record (its position among the records kept) and its ordinal there.
    #[cfg(test)]
    pub(crate) fn form_origin(&self, id: u32) -> (u32, u32) {
        (self.form_record[id as usize], self.form_k[id as usize])
    }

    #[allow(clippy::too_many_arguments)]
    /// Counts, for every form whose mass lies in one of `mass_ranges` (sorted, disjoint), the
    /// peaks of `spec` that match one of its b/y ions, and returns the forms with at least
    /// `min_matched` matches as `(form id, matches, summed matched intensity)`.
    fn vote(
        &self,
        spec: &Spectrum,
        mass_ranges: &[(f64, f64)],
        fragment_tol: Tolerance,
        min_matched: u16,
        vote_peaks: usize,
        complement_masses: &[f64],
    ) -> Vec<(u32, u16, f32)> {
        let block_of = |id: u32| self.block_first_id.partition_point(|&f| f <= id) - 1;
        let spans: smallvec::SmallVec<[(u32, u32, usize, usize); 16]> = mass_ranges
            .iter()
            .filter_map(|&(lo, hi)| {
                let a = self.form_mass.partition_point(|&m| m < lo) as u32;
                let b = self.form_mass.partition_point(|&m| m <= hi) as u32;
                (a < b).then(|| (a, b, block_of(a), block_of(b - 1)))
            })
            .collect();
        let (Some(first_span), Some(last_span)) = (spans.first(), spans.last()) else {
            return Vec::new();
        };
        let (id_lo, id_hi) = (first_span.0, last_span.1);
        let n_bins = self.bin_start.len() - 1;
        let width = (id_hi - id_lo) as usize;
        let row_len = self.n_blocks + 1;
        VOTE_BUF.with(|cell| {
            let mut buf = cell.borrow_mut();
            let VoteBuffers {
                counts,
                pairs,
                grouped,
                ends,
                intensities,
            } = &mut *buf;
            let part_len = 1usize << VOTE_PARTITION_BITS;
            if counts.len() < part_len {
                counts.resize(part_len, (0, 0.0));
            }
            pairs.clear();
            let floor = vote_intensity_floor(&spec.peaks, vote_peaks, intensities);
            let vote = |mz: f64, intensity: f32, pairs: &mut Vec<(u32, f32)>, clip: bool| {
                let tol_da = fragment_tol.as_da(mz);
                let b = (mz / self.bin_width) as usize;
                if clip && b >= n_bins {
                    return;
                }
                let span = ((tol_da / self.bin_width).ceil() as usize).max(1);
                let first = (((mz - tol_da - VOTE_BIN_MARGIN_DA).max(0.0) / self.bin_width)
                    as usize)
                    .max(b.saturating_sub(span));
                let last = (((mz + tol_da + VOTE_BIN_MARGIN_DA) / self.bin_width) as usize)
                    .min(b + span)
                    .min(n_bins - 1);
                for bb in first..=last {
                    let base = self.bin_start[bb] as usize;
                    let row = &self.block_off[bb * row_len..(bb + 1) * row_len];
                    for &(s_lo, s_hi, blk_lo, blk_hi) in &spans {
                        let seg = &self.entries
                            [base + row[blk_lo] as usize..base + row[blk_hi + 1] as usize];
                        for e in seg {
                            if e.0 < s_lo {
                                continue;
                            }
                            if e.0 >= s_hi {
                                break;
                            }
                            if ((e.1 as f64) - mz).abs() <= tol_da {
                                pairs.push((e.0 - id_lo, intensity));
                            }
                        }
                    }
                }
            };
            for &(mz, intensity) in &spec.peaks {
                if intensity < floor {
                    continue;
                }
                vote(mz, intensity, pairs, false);
            }
            for &base in complement_masses {
                for &(mz, intensity) in &spec.peaks {
                    if intensity < floor {
                        continue;
                    }
                    let q = base + 2.0 * PROTON - mz;
                    if q <= 0.0 {
                        continue;
                    }
                    vote(q, intensity, pairs, true);
                }
            }
            let n_parts = (width >> VOTE_PARTITION_BITS) + 1;
            ends.clear();
            let src: &[(u32, f32)] = if n_parts == 1 {
                ends.push(pairs.len());
                pairs
            } else {
                ends.resize(n_parts, 0);
                for &(rel, _) in pairs.iter() {
                    ends[(rel >> VOTE_PARTITION_BITS) as usize] += 1;
                }
                let mut at = 0;
                for e in ends.iter_mut() {
                    let n = *e;
                    *e = at;
                    at += n;
                }
                grouped.clear();
                grouped.resize(pairs.len(), (0, 0.0));
                for &p in pairs.iter() {
                    let slot = &mut ends[(p.0 >> VOTE_PARTITION_BITS) as usize];
                    grouped[*slot] = p;
                    *slot += 1;
                }
                grouped
            };
            let mask = (part_len - 1) as u32;
            let mut sel = Vec::new();
            let mut lo = 0;
            for &hi in ends.iter() {
                let part = &src[lo..hi];
                lo = hi;
                for &(rel, intensity) in part {
                    let slot = &mut counts[(rel & mask) as usize];
                    slot.0 += 1;
                    slot.1 += intensity;
                }
                for &(rel, _) in part {
                    let slot = &mut counts[(rel & mask) as usize];
                    if slot.0 == 0 {
                        continue;
                    }
                    if slot.0 >= min_matched {
                        sel.push((id_lo + rel, slot.0, slot.1));
                    }
                    *slot = (0, 0.0);
                }
            }
            sel
        })
    }

    pub fn materialise(
        &self,
        selected: &[(u32, u16)],
        db: &SearchIndex,
        params: &SearchParams,
        relabel: &dyn Fn(&mut [Candidate]),
    ) -> Vec<Candidate> {
        let mut by_record: Vec<(u32, u32)> = selected
            .iter()
            .map(|&(f, _)| (self.form_record[f as usize], self.form_k[f as usize]))
            .collect();
        by_record.sort_unstable();
        let mut out = Vec::with_capacity(by_record.len());
        let mut ks: Vec<u32> = Vec::new();
        for group in by_record.chunk_by(|a, b| a.0 == b.0) {
            ks.clear();
            ks.extend(group.iter().map(|&(_, k)| k));
            let rec = &self.records[group[0].0 as usize];
            let mut forms = expand_base_record_bounded(
                db,
                params,
                &self.tables,
                rec,
                self.mass_lo,
                self.mass_hi,
                &ks,
            );
            relabel(&mut forms);
            out.extend(forms);
        }
        out
    }
}

/// `ranges` sorted by start, with overlapping or touching ranges merged.
fn merged_ranges(ranges: &[(f64, f64)]) -> smallvec::SmallVec<[(f64, f64); 16]> {
    let mut v: smallvec::SmallVec<[(f64, f64); 16]> = ranges.iter().copied().collect();
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: smallvec::SmallVec<[(f64, f64); 16]> = smallvec::SmallVec::new();
    for (a, b) in v {
        match out.last_mut() {
            Some(last) if a <= last.1 => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

/// Slack (Da) on each side of a precursor window when its forms are shortlisted: above the
/// rounding of a form's mass, so no form the exact precursor check accepts is missed.
const PRECURSOR_GATE_MARGIN_DA: f64 = 1e-6;

/// The masses a precursor window shortlists (see [`PRECURSOR_GATE_MARGIN_DA`]). An index built
/// from these bounds holds every form its spectra can shortlist, whichever other spectra
/// share it.
pub(crate) fn with_gate_margin(lo: f64, hi: f64) -> (f64, f64) {
    (lo - PRECURSOR_GATE_MARGIN_DA, hi + PRECURSOR_GATE_MARGIN_DA)
}

/// Slack (Da) on the fragment tolerance when choosing the bins a peak votes in: far above the
/// rounding of the bin arithmetic, far below a bin, so no bin that holds a matching ion is
/// skipped.
const VOTE_BIN_MARGIN_DA: f64 = 1e-6;
const SECS_PER_MIN: f64 = 60.0;

fn sort_bin_by_block(seg: &mut [(u32, f32)], block_first_id: &[u32], offs: &mut [u32]) {
    seg.sort_unstable_by_key(|e| e.0);
    let n_blocks = offs.len() - 1;
    let mut i = 0usize;
    for k in 0..n_blocks {
        while i < seg.len() && seg[i].0 < block_first_id[k] {
            i += 1;
        }
        offs[k] = i as u32;
    }
    offs[n_blocks] = seg.len() as u32;
}

pub fn index_order_mass(s: &Spectrum) -> f64 {
    let z = s.precursor_charge.filter(|z| *z > 0).unwrap_or(2) as f64;
    s.precursor_mz * z
}

pub const INDEX_CHUNK_SIZE: usize = 20_000;

/// Narrowest precursor-mass span a fragment-index chunk is cut to, in Da: a chunk whose
/// index does not fit the memory budget is split only into pieces that can span this much.
pub const INDEX_SLICE_MIN_DA: f64 = 10.0;

/// Widest precursor-mass span of one fragment-index chunk, in Da: the width every chunk
/// starts at before any split.
pub const INDEX_SLICE_MAX_DA: f64 = 150.0;

/// Share of the memory budget the index of one piece of a split chunk is sized to: a chunk
/// whose index is projected at `p` bytes under a budget of `b` bytes is cut into
/// `ceil(p / (b * INDEX_FIT_FACTOR))` pieces, so a piece with more than its share of the
/// chunk's forms still fits.
pub const INDEX_FIT_FACTOR: f64 = 0.8;

/// The pieces a chunk whose index is projected at `projected_bytes` is cut into to fit
/// `budget_bytes` (see [`INDEX_FIT_FACTOR`]); at least two.
pub fn pieces_needed(projected_bytes: u64, budget_bytes: u64) -> usize {
    let pieces = (projected_bytes as f64 / (budget_bytes as f64 * INDEX_FIT_FACTOR)).ceil();
    if pieces.is_nan() {
        return usize::MAX;
    }
    (pieces as usize).max(2)
}

/// A chunk of spectra that can be split by precursor mass: `order` lists the spectra by
/// ascending [`index_order_mass`] (ties in input order).
pub struct ChunkSplit {
    pub order: Vec<usize>,
    masses: Vec<f64>,
}

impl ChunkSplit {
    /// Whether the spectra were already in mass order, so each piece is a contiguous slice.
    pub fn is_in_order(&self) -> bool {
        self.order.iter().enumerate().all(|(i, &o)| i == o)
    }

    /// The positions in `order` at which the chunk is cut into at most `pieces` pieces (see
    /// [`split_points`]): piece `j` is `order[cuts[j - 1]..cuts[j]]`.
    pub fn cuts(&self, pieces: usize) -> Vec<usize> {
        split_points(&self.masses, pieces)
    }
}

/// The mass order of a chunk that may be split when its fragment index does not fit the
/// memory budget. `None` for a chunk that spans less than twice [`INDEX_SLICE_MIN_DA`], which
/// is never split.
pub fn chunk_split(spectra: &[Spectrum]) -> Option<ChunkSplit> {
    let mut order: Vec<usize> = (0..spectra.len()).collect();
    order.sort_by(|&a, &b| {
        index_order_mass(&spectra[a])
            .total_cmp(&index_order_mass(&spectra[b]))
            .then(a.cmp(&b))
    });
    let masses: Vec<f64> = order
        .iter()
        .map(|&i| index_order_mass(&spectra[i]))
        .collect();
    let span = masses.last()? - masses.first()?;
    if span.is_nan() || span < 2.0 * INDEX_SLICE_MIN_DA {
        return None;
    }
    Some(ChunkSplit { order, masses })
}

/// Where ascending `masses` are cut into at most `pieces` pieces of near-equal spectrum
/// count: the index each piece after the first starts at. The number of pieces is capped at
/// the chunk's span over [`INDEX_SLICE_MIN_DA`]. Cut `j` is at `j * len / pieces`, moved up
/// as little as needed to start at least [`INDEX_SLICE_MIN_DA`] above the start of the piece
/// before it, and down so that the spectrum before the cut is at least that far below the top
/// of the chunk (the last piece may be a single spectrum); cuts the floor leaves no room for
/// are dropped. A chunk spanning at least twice the floor always has a cut, so every piece is
/// smaller than the chunk it comes from. Empty for a span under twice the floor.
fn split_points(masses: &[f64], pieces: usize) -> Vec<usize> {
    let (Some(&lo), Some(&hi)) = (masses.first(), masses.last()) else {
        return Vec::new();
    };
    let span = hi - lo;
    if span.is_nan() || span < 2.0 * INDEX_SLICE_MIN_DA {
        return Vec::new();
    }
    let pieces = pieces.min((span / INDEX_SLICE_MIN_DA) as usize);
    let last = masses.partition_point(|&m| m <= hi - INDEX_SLICE_MIN_DA);
    let mut cuts: Vec<usize> = Vec::new();
    let mut piece_start = lo;
    for j in 1..pieces {
        let first = masses.partition_point(|&m| m < piece_start + INDEX_SLICE_MIN_DA);
        if first > last {
            break;
        }
        let target = (j as u128 * masses.len() as u128 / pieces as u128) as usize;
        let cut = target.clamp(first, last);
        piece_start = masses[cut];
        cuts.push(cut);
    }
    cuts
}

pub fn index_chunk_len<T>(rest: &[T], mass: impl Fn(&T) -> f64, span_da: f64) -> usize {
    let Some(head) = rest.first() else {
        return 0;
    };
    let first = mass(head);
    let mut take = 1;
    while take < rest.len() && take < INDEX_CHUNK_SIZE && mass(&rest[take]) - first <= span_da {
        take += 1;
    }
    take
}

pub fn covers_activation(activation: model::activation::ActivationMethod) -> bool {
    use model::activation::ActivationMethod;
    matches!(
        activation,
        ActivationMethod::CID
            | ActivationMethod::HCD
            | ActivationMethod::PQD
            | ActivationMethod::EThcD
    )
}

pub fn is_high_resolution(fragment_tol: Tolerance) -> bool {
    match fragment_tol {
        Tolerance::Ppm(_) => true,
        Tolerance::Da(d) => d <= 0.05,
    }
}

pub fn vote_peaks_for(fragment_tol: Tolerance) -> usize {
    if is_high_resolution(fragment_tol) {
        0
    } else {
        crate::params::FRAGMENT_INDEX_LOWRES_VOTE_PEAKS
    }
}

/// The intensity of the `vote_peaks`-th most intense peak (0 when every peak votes), selected
/// in `intensities`, a reused buffer whose contents are replaced.
pub(crate) fn vote_intensity_floor(
    peaks: &[(f64, f32)],
    vote_peaks: usize,
    intensities: &mut Vec<f32>,
) -> f32 {
    if vote_peaks == 0 || peaks.len() <= vote_peaks {
        return 0.0;
    }
    intensities.clear();
    intensities.extend(peaks.iter().map(|p| p.1));
    let (_, nth, _) = intensities.select_nth_unstable_by(vote_peaks - 1, |a, b| b.total_cmp(a));
    *nth
}

pub(crate) fn select_top_k(sel: &mut Vec<(u32, u16, f32)>, top_k: usize) {
    let order = |a: &(u32, u16, f32), b: &(u32, u16, f32)| {
        b.1.cmp(&a.1)
            .then_with(|| b.2.total_cmp(&a.2))
            .then_with(|| a.0.cmp(&b.0))
    };
    if top_k == 0 {
        sel.clear();
        return;
    }
    if sel.len() > top_k {
        sel.select_nth_unstable_by(top_k - 1, order);
        sel.truncate(top_k);
    }
    sel.sort_unstable_by(order);
}

/// Keeps the `top_k` forms with the highest `key(form, votes)`, the vote intensity breaking
/// ties and then the lower form id, sorted best first.
#[cfg(test)]
pub(crate) fn select_top_k_by(
    sel: &mut Vec<(u32, u16, f32)>,
    top_k: usize,
    key: impl Fn(u32, u16) -> f64,
) {
    if top_k == 0 {
        sel.clear();
        return;
    }
    let mut keyed: Vec<(f64, (u32, u16, f32))> = sel.iter().map(|&e| (key(e.0, e.1), e)).collect();
    let order = |a: &(f64, (u32, u16, f32)), b: &(f64, (u32, u16, f32))| {
        b.0.total_cmp(&a.0)
            .then_with(|| b.1 .2.total_cmp(&a.1 .2))
            .then_with(|| a.1 .0.cmp(&b.1 .0))
    };
    if keyed.len() > top_k {
        keyed.select_nth_unstable_by(top_k - 1, order);
        keyed.truncate(top_k);
    }
    keyed.sort_unstable_by(order);
    sel.clear();
    sel.extend(keyed.into_iter().map(|(_, e)| e));
}

/// A form ranked by the vote cut's order: higher key, then higher vote intensity, then lower id.
#[derive(Clone, Copy)]
struct Ranked(f64, (u32, u16, f32));

impl Ranked {
    fn order(&self, other: &Self) -> std::cmp::Ordering {
        self.0
            .total_cmp(&other.0)
            .then_with(|| self.1 .2.total_cmp(&other.1 .2))
            .then_with(|| other.1 .0.cmp(&self.1 .0))
    }
}

impl PartialEq for Ranked {
    fn eq(&self, other: &Self) -> bool {
        self.order(other).is_eq()
    }
}
impl Eq for Ranked {}
impl PartialOrd for Ranked {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Ranked {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.order(other)
    }
}

/// The result of `sel.retain(keep)` followed by [`select_top_k_by`]`(sel, top_k, key)`, for a
/// `key(form, votes)` that is never above `votes`: forms are visited by descending votes and
/// the visit stops once no later form can enter the top `top_k`, so `keep` and `key` run only
/// for the forms that could. The form ids of `sel` are distinct, as
/// [`ChunkFragmentIndex::vote`] returns them, so no two forms rank equal.
pub(crate) fn select_top_k_kept_by(
    sel: &mut Vec<(u32, u16, f32)>,
    top_k: usize,
    keep: impl Fn(u32) -> bool,
    key: impl Fn(u32, u16) -> f64,
) {
    if top_k == 0 {
        sel.clear();
        return;
    }
    sel.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    let mut best: std::collections::BinaryHeap<std::cmp::Reverse<Ranked>> =
        std::collections::BinaryHeap::with_capacity(top_k + 1);
    for &e in sel.iter() {
        if let Some(worst) = best.peek().filter(|_| best.len() == top_k) {
            if f64::from(e.1) < worst.0 .0 {
                break;
            }
        }
        if !keep(e.0) {
            continue;
        }
        let r = Ranked(key(e.0, e.1), e);
        if best.len() < top_k {
            best.push(std::cmp::Reverse(r));
        } else if best.peek().is_some_and(|w| r > w.0) {
            best.pop();
            best.push(std::cmp::Reverse(r));
        }
    }
    sel.clear();
    sel.extend(best.into_sorted_vec().into_iter().map(|r| r.0 .1));
}

#[cfg(test)]
#[path = "index/tests/count.rs"]
mod count_tests;

#[cfg(test)]
mod select_top_k_tests {
    use super::{select_top_k, select_top_k_by, select_top_k_kept_by};

    #[test]
    fn the_bounded_cut_equals_filter_then_keyed_cut() {
        let mut x = 12345u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for round in 0..200 {
            let n = (next() % 300) as usize;
            let base: Vec<(u32, u16, f32)> = (0..n)
                .map(|i| (i as u32 * 7 % 1009, (next() % 12) as u16 + 3, (next() % 50) as f32))
                .collect();
            let pen = |id: u32| -((id % 13) as f64) * 0.75;
            let keep = |id: u32| !id.is_multiple_of(5);
            for k in [0usize, 1, 5, 40, 100, 400] {
                let mut a = base.clone();
                a.retain(|e| keep(e.0));
                select_top_k_by(&mut a, k, |id, v| f64::from(v) + pen(id));
                let mut b = base.clone();
                select_top_k_kept_by(&mut b, k, keep, |id, v| f64::from(v) + pen(id));
                assert_eq!(a, b, "round {round} top {k}");
            }
        }
    }

    #[test]
    fn a_form_at_its_predicted_rt_beats_one_with_one_more_vote_far_off_it() {
        let mut sel = vec![(1u32, 6u16, 1.0f32), (2u32, 5u16, 1.0f32)];
        let penalty = |id: u32| if id == 1 { -8.0 } else { 0.0 };
        select_top_k_by(&mut sel, 1, |id, v| f64::from(v) + penalty(id));
        assert_eq!(sel[0].0, 2);
    }

    #[test]
    fn with_no_rt_term_the_keyed_cut_equals_the_vote_cut() {
        let base = vec![
            (5u32, 3u16, 1.0f32),
            (2u32, 7u16, 4.0f32),
            (9u32, 3u16, 9.0f32),
            (4u32, 7u16, 4.0f32),
            (3u32, 1u16, 2.0f32),
        ];
        for k in 0..=6 {
            let (mut a, mut b) = (base.clone(), base.clone());
            select_top_k(&mut a, k);
            select_top_k_by(&mut b, k, |_, v| f64::from(v));
            assert_eq!(a, b, "top {k}");
        }
    }

    #[test]
    fn a_tie_is_broken_by_evidence_not_by_position_in_the_index() {
        let mut by_evidence = vec![(7u32, 5u16, 900.0f32), (3u32, 5u16, 10.0f32)];
        select_top_k(&mut by_evidence, 1);
        assert_eq!(
            by_evidence[0].0, 7,
            "with the intensity tie-break the better-supported form survives"
        );
    }

    #[test]
    fn a_higher_vote_count_still_wins_outright() {
        let mut sel = vec![(1u32, 9u16, 1.0f32), (2u32, 4u16, 5000.0f32)];
        select_top_k(&mut sel, 1);
        assert_eq!(sel[0].0, 1, "9 votes must beat 4 regardless of intensity");
    }

    #[test]
    fn ordering_is_deterministic_under_a_full_tie() {
        let mut a = vec![
            (5u32, 3u16, 1.0f32),
            (2u32, 3u16, 1.0f32),
            (9u32, 3u16, 1.0f32),
        ];
        let mut b = vec![
            (9u32, 3u16, 1.0f32),
            (5u32, 3u16, 1.0f32),
            (2u32, 3u16, 1.0f32),
        ];
        select_top_k(&mut a, 2);
        select_top_k(&mut b, 2);
        assert_eq!(a, b, "input order must not survive into the selection");
    }
}

#[cfg(test)]
mod split_tests {
    use super::*;

    #[test]
    fn a_chunk_under_twice_the_floor_is_never_split() {
        assert!(split_points(&[], 2).is_empty());
        assert!(split_points(&[1000.0], 2).is_empty());
        assert!(split_points(&[1000.0, 1005.0, 1019.9], usize::MAX).is_empty());
        let dense: Vec<f64> = (0..2000).map(|i| 1000.0 + f64::from(i) * 0.009).collect();
        assert!(split_points(&dense, usize::MAX).is_empty());
        assert!(split_points(&[1000.0, f64::NAN], 2).is_empty());
    }

    #[test]
    fn a_wide_chunk_is_cut_into_pieces_of_equal_spectrum_count() {
        let masses: Vec<f64> = (0..100).map(|i| 1000.0 + f64::from(i)).collect();
        assert_eq!(split_points(&masses, 2), vec![50]);
        assert_eq!(split_points(&masses, 5), vec![20, 40, 60, 80]);
        assert_eq!(split_points(&[1000.0, 1020.0], 2), vec![1]);
    }

    #[test]
    fn a_projection_of_three_and_a_half_budgets_asks_for_five_pieces() {
        assert_eq!(pieces_needed(350, 100), 5);
        assert_eq!(pieces_needed(101, 100), 2);
        assert_eq!(pieces_needed(80, 100), 2);
        assert_eq!(pieces_needed(800, 100), 10);
        assert_eq!(pieces_needed(1, 0), usize::MAX);
        let masses: Vec<f64> = (0..100).map(|i| 1000.0 + f64::from(i)).collect();
        assert_eq!(split_points(&masses, pieces_needed(350, 100)).len() + 1, 5);
    }

    #[test]
    fn the_pieces_are_capped_by_the_floor() {
        let masses: Vec<f64> = (0..=350).map(|i| 1000.0 + f64::from(i) * 0.1).collect();
        let cuts = split_points(&masses, 10);
        assert_eq!(cuts, vec![117, 234]);
        let all = split_points(&masses, usize::MAX);
        assert_eq!(all.len() + 1, 3);
        let mut start = masses[0];
        for &c in &all {
            assert!(masses[c] >= start + INDEX_SLICE_MIN_DA);
            start = masses[c];
        }
    }

    #[test]
    fn the_cuts_stay_the_floor_away_from_both_ends() {
        let mut low_heavy: Vec<f64> = (0..90).map(|i| 1000.0 + f64::from(i) * 0.01).collect();
        low_heavy.extend((0..10).map(|i| 1011.0 + f64::from(i) * 10.0));
        assert_eq!(split_points(&low_heavy, 2), vec![90]);
        assert_eq!(split_points(&low_heavy, 4), vec![90, 91, 92]);

        let mut high_heavy: Vec<f64> = (0..10).map(|i| 1000.0 + f64::from(i) * 10.0).collect();
        high_heavy.extend((0..90).map(|i| 1099.0 + f64::from(i) * 0.01));
        assert_eq!(split_points(&high_heavy, 2), vec![9]);
        assert!(high_heavy[8] <= high_heavy[99] - INDEX_SLICE_MIN_DA);
        assert_eq!(split_points(&high_heavy, 3), vec![9]);
        assert_eq!(split_points(&[1000.0, 1009.0, 1020.0, 1021.0], 2), vec![2]);
    }

    #[test]
    fn the_projected_size_is_dominated_by_eight_bytes_per_ion() {
        let small = projected_bytes(1_000, 40_000, 100, 10);
        let large = projected_bytes(1_000, 80_000, 100, 10);
        assert!(large - small >= 40_000 * 8);
        assert!(small >= 40_000 * 8 + 1_000 * 36);
    }
}

#[cfg(test)]
mod sort_bin_by_block_tests {
    use super::sort_bin_by_block;

    #[test]
    fn sorts_by_id_and_records_block_starts() {
        let first = vec![0u32, 10, 10, 25, 40];
        let ids = [33u32, 2, 39, 10, 0, 24, 11, 2, 30, 9];
        let mut seg: Vec<(u32, f32)> = ids.iter().map(|&i| (i, i as f32)).collect();
        let mut offs = vec![0u32; first.len()];
        sort_bin_by_block(&mut seg, &first, &mut offs);
        let got: Vec<u32> = seg.iter().map(|e| e.0).collect();
        let mut want = ids.to_vec();
        want.sort_unstable();
        assert_eq!(got, want);
        for (k, &off) in offs.iter().enumerate().take(first.len() - 1) {
            assert_eq!(
                off as usize,
                got.partition_point(|&id| id < first[k]),
                "block {k}"
            );
        }
        assert_eq!(*offs.last().unwrap() as usize, ids.len());
        assert!(
            seg.iter().all(|e| e.1 == e.0 as f32),
            "entries keep their m/z"
        );
    }

    #[test]
    fn a_single_block_is_a_plain_sort() {
        let mut seg = vec![(3u32, 0.0f32), (1, 0.0), (2, 0.0)];
        let mut offs = vec![0u32; 2];
        sort_bin_by_block(&mut seg, &[0, 4], &mut offs);
        assert_eq!(seg.iter().map(|e| e.0).collect::<Vec<_>>(), vec![1, 2, 3]);
        assert_eq!(offs, vec![0, 3]);
    }
}

#[cfg(test)]
mod vote_peaks_tests {
    use super::{vote_intensity_floor, vote_peaks_for};
    use model::tolerance::Tolerance;

    #[test]
    fn high_resolution_is_never_capped() {
        assert_eq!(vote_peaks_for(Tolerance::Ppm(20.0)), 0);
        assert_eq!(vote_peaks_for(Tolerance::Da(0.02)), 0);
    }

    #[test]
    fn low_resolution_is_capped() {
        assert_eq!(
            vote_peaks_for(Tolerance::Da(0.5)),
            crate::params::FRAGMENT_INDEX_LOWRES_VOTE_PEAKS
        );
    }

    #[test]
    fn floor_admits_exactly_the_most_intense_peaks() {
        let peaks = vec![(100.0, 5.0), (200.0, 1.0), (300.0, 9.0), (400.0, 3.0)];
        let floor = vote_intensity_floor(&peaks, 2, &mut Vec::new());
        let voting: Vec<f64> = peaks.iter().filter(|p| p.1 >= floor).map(|p| p.0).collect();
        assert_eq!(voting, vec![100.0, 300.0]);
    }

    #[test]
    fn no_cap_or_a_cap_above_the_peak_count_lets_every_peak_vote() {
        let peaks = vec![(100.0, 5.0), (200.0, 1.0)];
        assert_eq!(vote_intensity_floor(&peaks, 0, &mut Vec::new()), 0.0);
        assert_eq!(vote_intensity_floor(&peaks, 2, &mut Vec::new()), 0.0);
        assert_eq!(vote_intensity_floor(&peaks, 10, &mut Vec::new()), 0.0);
    }

    #[test]
    fn peaks_tied_at_the_cut_all_vote() {
        let peaks = vec![(100.0, 4.0), (200.0, 2.0), (300.0, 2.0), (400.0, 1.0)];
        let floor = vote_intensity_floor(&peaks, 2, &mut Vec::new());
        assert_eq!(peaks.iter().filter(|p| p.1 >= floor).count(), 3);
    }
}
