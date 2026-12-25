//! The open-search shortlists, found by streaming the database past an index of the spectra.
//! Every peptide form is generated, counted against the spectra whose precursor window holds
//! its mass, and dropped, so the memory does not depend on the size of the database.

use std::collections::BinaryHeap;
use std::ops::Range;
use std::sync::atomic::{AtomicU16, AtomicU64, Ordering::Relaxed};
use std::sync::Mutex;

use rayon::prelude::*;

use super::shortlist::{global_form_bounds, OpenFormRef, OpenSpectrumShortlists, ScoredForm};
use super::PreparedSearch;
use crate::candidates::{
    for_each_record_form_masses_bounded, record_may_have_forms_in, FormWalkTables,
};
use crate::fragments::index::{
    by_ions_from_masses, neutral_mass, take_votes, vote_peaks_for, BlockCounts, PeakBlock,
    PeakQuery, BLOCK_QUERIES, INDEXED_PEAK_BYTES,
};
use crate::params::FRAGMENT_INDEX_MIN_MATCHED;
use crate::SearchParams;
use model::Spectrum;

/// Largest size of the peak index; spectra beyond it are searched in further passes, each over
/// the part of the database in its spectra's mass range.
const PEAK_INDEX_BYTES: u64 = 256 * 1024 * 1024;
/// Database records one task streams.
const TASK_RECORDS: usize = 16 * 1024;
/// Forms counted against one block before the next block's peaks are loaded.
const BATCH_FORMS: usize = 256;
/// Allowance (Da) for the rounding of the record masses.
const RECORD_MASS_MARGIN_DA: f64 = 1.0;

/// The best forms of one query and the votes a further form needs to join them.
struct Shortlist {
    best: Mutex<BinaryHeap<ScoredForm>>,
    least_votes: AtomicU16,
}

impl Shortlist {
    fn offer(&self, form: ScoredForm, top_k: usize) {
        let mut best = self.best.lock().unwrap_or_else(|e| e.into_inner());
        if best.len() < top_k {
            best.push(form);
        } else if let Some(mut worst) = best.peek_mut().filter(|worst| form < **worst) {
            *worst = form;
        }
        if best.len() == top_k {
            if let Some(worst) = best.peek() {
                self.least_votes.store(worst.votes, Relaxed);
            }
        }
    }
}

struct Form {
    form: OpenFormRef,
    mass: f64,
    ions: Range<usize>,
}

struct Batch {
    forms: Vec<Form>,
    ions: Vec<f32>,
    counts: Box<BlockCounts>,
    least: Box<BlockCounts>,
    matched: Vec<u32>,
}

impl Batch {
    fn new() -> Self {
        Self {
            forms: Vec::with_capacity(BATCH_FORMS),
            ions: Vec::new(),
            counts: Box::new([0; BLOCK_QUERIES]),
            least: Box::new([u16::MAX; BLOCK_QUERIES]),
            matched: Vec::new(),
        }
    }

    fn search(&mut self, blocks: &[PeakBlock<'_>], lists: &[Shortlist], top_k: usize) {
        for (block, lists) in blocks.iter().zip(lists.chunks(BLOCK_QUERIES)) {
            let in_block = |f: &&Form| block.lo <= f.mass && f.mass <= block.hi;
            if !self.forms.iter().any(|f| in_block(&f)) {
                continue;
            }
            self.least.fill(u16::MAX);
            for (least, list) in self.least.iter_mut().zip(lists) {
                *least = list.least_votes.load(Relaxed);
            }
            for f in self.forms.iter().filter(in_block) {
                let ions = &self.ions[f.ions.clone()];
                block.count(ions, &mut self.counts);
                let matched = &mut self.matched;
                take_votes(&mut self.counts, &self.least, |q, votes| {
                    if let Some(intensity) = block.matched_intensity(q, f.mass, ions, matched) {
                        let scored = ScoredForm {
                            form: f.form,
                            mass: f.mass,
                            votes,
                            intensity,
                        };
                        lists[q].offer(scored, top_k);
                    }
                });
            }
        }
        self.forms.clear();
        self.ions.clear();
    }
}

/// The largest mass (Da) that modifications add to and take from a record's own mass.
fn mass_shifts(params: &SearchParams) -> (f64, f64) {
    let mods = params.aa_set.distinct_mods();
    let largest = |fixed: bool, sign: f64| {
        mods.iter()
            .filter(|m| m.fixed == fixed)
            .map(|m| (sign * m.mass_delta).max(0.0))
            .fold(0.0, f64::max)
    };
    let sites = f64::from(params.max_variable_mods_per_peptide + params.max_label_sites);
    (
        sites * (largest(false, 1.0) + largest(true, -1.0)) + RECORD_MASS_MARGIN_DA,
        sites * (largest(false, -1.0) + largest(true, 1.0)) + RECORD_MASS_MARGIN_DA,
    )
}

impl PreparedSearch<'_> {
    /// The open-search shortlist of every spectrum of `spectra`, one list per precursor charge
    /// tried: the `fragment_index_top_k` forms with the most votes, then the highest matched
    /// intensity, then the lowest mass.
    pub fn open_shortlists(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
    ) -> Vec<OpenSpectrumShortlists> {
        self.open_shortlists_within(spectra, params, PEAK_INDEX_BYTES)
    }

    pub(super) fn open_shortlists_within(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
        index_bytes: u64,
    ) -> Vec<OpenSpectrumShortlists> {
        let started = std::time::Instant::now();
        let mut out: Vec<OpenSpectrumShortlists> = vec![Default::default(); spectra.len()];
        if params.open_search.is_none() {
            return out;
        }
        let mut queries: Vec<(usize, PeakQuery<'_>)> = Vec::new();
        for (i, spectrum) in spectra.iter().enumerate() {
            if spectrum.peaks.len() < params.min_peaks as usize || spectrum.peaks.is_empty() {
                continue;
            }
            let own = spectrum.precursor_charge.and_then(|z| u8::try_from(z).ok());
            let charges = match own.filter(|&z| z > 0) {
                Some(z) => z..=z,
                None => params.charge_range.clone(),
            };
            queries.extend(
                charges.filter_map(|z| Some((i, PeakQuery::new(spectrum, z, params)?))),
            );
        }
        queries.sort_by(|a, b| a.1.lo().total_cmp(&b.1.lo()));
        let (owners, queries): (Vec<usize>, Vec<PeakQuery<'_>>) = queries.into_iter().unzip();

        let mut found: Vec<(usize, u8, Vec<ScoredForm>)> = Vec::with_capacity(queries.len());
        let (mut start, mut passes, mut forms) = (0, 0, 0);
        while start < queries.len() {
            let mut bytes = 0;
            let fits = |q: &&PeakQuery<'_>| {
                bytes += 2 * q.spectrum.peaks.len() as u64 * INDEXED_PEAK_BYTES;
                bytes <= index_bytes
            };
            let len = queries[start..].iter().take_while(fits).count().max(1);
            let (lists, streamed) = self.stream_past(&queries[start..start + len], params);
            for (i, list) in (start..).zip(lists) {
                found.push((owners[i], queries[i].charge, list));
            }
            (start, passes, forms) = (start + len, passes + 1, forms + streamed);
        }
        found.sort_by_key(|&(owner, charge, _)| (owner, charge));
        for (owner, charge, list) in found {
            out[owner].push_charge(charge, list.iter().map(|s| s.form).collect());
        }
        if let Some(release) = self.memory_release {
            release();
        }
        log::info!(
            target: "open-search",
            "open search: {forms} peptide forms against {} queries in {passes} passes, {:.1} s",
            queries.len(),
            started.elapsed().as_secs_f64()
        );
        out
    }

    /// The best forms of every query, best first, and the number of forms generated.
    fn stream_past(
        &self,
        queries: &[PeakQuery<'_>],
        params: &SearchParams,
    ) -> (Vec<Vec<ScoredForm>>, u64) {
        let top_k = params.fragment_index_top_k as usize;
        if top_k == 0 {
            return (queries.iter().map(|_| Vec::new()).collect(), 0);
        }
        let tolerance = self.scorer.feature_match_tolerance();
        let peaks_scale = super::recentre_scale(self.scorer.fragment_recentre_ppm()).unwrap_or(1.0);
        let vote_peaks = vote_peaks_for(tolerance);
        let blocks: Vec<PeakBlock<'_>> = queries
            .par_chunks(BLOCK_QUERIES)
            .map(|q| PeakBlock::new(q, params, tolerance, vote_peaks, peaks_scale))
            .collect();
        let lists: Vec<Shortlist> = queries
            .iter()
            .map(|_| Shortlist {
                best: Mutex::new(BinaryHeap::new()),
                least_votes: AtomicU16::new(FRAGMENT_INDEX_MIN_MATCHED.max(1)),
            })
            .collect();
        let lo = blocks.iter().map(|b| b.lo).fold(f64::INFINITY, f64::min);
        let hi = blocks.iter().map(|b| b.hi).fold(f64::NEG_INFINITY, f64::max);

        let records = &self.mmap_index;
        let (added, removed) = mass_shifts(params);
        let mass = |milli: u64| milli as f64 / 1000.0;
        let first = records.partition_point(|m| mass(m) < lo - added);
        let end = records.partition_point(|m| mass(m) <= hi + removed);
        let (global_lo, global_hi) = global_form_bounds(records, params);
        let tables = FormWalkTables::new(params);
        let forms = AtomicU64::new(0);
        (0..end.saturating_sub(first).div_ceil(TASK_RECORDS))
            .into_par_iter()
            .for_each_init(Batch::new, |batch, task| {
                let from = first + task * TASK_RECORDS;
                let mut streamed = 0;
                for i in from..(from + TASK_RECORDS).min(end) {
                    let record = records.record_at(i);
                    if !record_may_have_forms_in(self.idx, &tables, &record, lo, hi) {
                        continue;
                    }
                    for_each_record_form_masses_bounded(
                        self.idx,
                        params,
                        &tables,
                        &record,
                        global_lo,
                        global_hi,
                        |k, masses| {
                            let mass = neutral_mass(masses);
                            if !(lo..=hi).contains(&mass) {
                                return;
                            }
                            streamed += 1;
                            let at = batch.ions.len();
                            by_ions_from_masses(masses, &mut batch.ions);
                            batch.forms.push(Form {
                                form: OpenFormRef {
                                    record: i as u32,
                                    k: k as u32,
                                },
                                mass,
                                ions: at..batch.ions.len(),
                            });
                            if batch.forms.len() >= BATCH_FORMS {
                                batch.search(&blocks, &lists, top_k);
                            }
                        },
                    );
                }
                batch.search(&blocks, &lists, top_k);
                forms.fetch_add(streamed, Relaxed);
            });
        let lists = lists
            .into_par_iter()
            .map(|l| {
                let best = l.best.into_inner().unwrap_or_else(|e| e.into_inner());
                best.into_sorted_vec()
            })
            .collect();
        (lists, forms.into_inner())
    }
}
