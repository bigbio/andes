//! Unit tests of the counting pass of a chunk's fragment index under a memory budget.

use super::*;
use crate::candidates::records::MmapCandidateIndex;
use model::{AminoAcidSetBuilder, Protein, ProteinDb};

const WINDOW_DA: (f64, f64) = (600.0, 3000.0);
const TOLERANCE: Tolerance = Tolerance::Da(0.5);

fn database() -> SearchIndex {
    let residues = b"AAGGLLLIVSSTTPEEDDKKRRNQFYWMCH";
    let mut state = 11u64;
    let mut residue = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        residues[((state >> 33) % residues.len() as u64) as usize]
    };
    let proteins = (0..600)
        .map(|i| Protein {
            accession: format!("P{i}"),
            description: "".into(),
            sequence: (0..300).map(|_| residue()).collect(),
            annotation: None,
        })
        .collect();
    SearchIndex::from_target_db(&ProteinDb { proteins }, "XXX")
}

fn params() -> SearchParams {
    SearchParams::default_tryptic(AminoAcidSetBuilder::new_standard().build().unwrap())
}

fn records(idx: &SearchIndex, params: &SearchParams) -> Vec<IndexRecord> {
    let mut records = MmapCandidateIndex::build_in_memory(idx, params, "XXX")
        .unwrap()
        .records();
    records.sort_unstable_by_key(|r| (r.protein_index, r.start_offset, r.length));
    records
}

/// The forms and records a counting pass on two threads got to, and the size it projects.
fn count(idx: &SearchIndex, budget_bytes: Option<u64>) -> (u64, u64, Result<u64, ChunkTooLarge>) {
    let params = params();
    let records = records(idx, &params);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let (tally, plan) = pool
        .install(|| ChunkPlan::count(records, idx, &params, TOLERANCE, WINDOW_DA, budget_bytes));
    let forms = tally.forms.into_inner();
    let entries = tally.entries.into_inner();
    let size = plan.map(|_| projected_bytes(forms, entries, tally.n_bins, tally.n_records));
    (forms, tally.records.into_inner(), size)
}

#[test]
fn counting_stops_once_the_index_would_not_fit_the_budget() {
    let idx = database();
    let (all_forms, all_records, whole) = count(&idx, None);
    let whole = whole.unwrap();
    let budget = whole / 10;
    let (forms, records, stopped) = count(&idx, Some(budget));
    let stopped = stopped.unwrap_err();
    assert!(all_forms > 30_000, "{all_forms}");
    assert!(
        2 * forms < all_forms && 2 * records < all_records,
        "{forms} of {all_forms} forms and {records} of {all_records} records were counted"
    );
    assert_eq!(stopped.budget_bytes, budget);
    let ratio = stopped.projected_bytes as f64 / whole as f64;
    assert!(
        (0.7..1.4).contains(&ratio),
        "projected {ratio} times the size of the whole index"
    );
}

#[test]
fn an_index_is_built_exactly_when_its_size_is_within_the_budget() {
    let idx = database();
    let whole = count(&idx, None).2.unwrap();
    assert_eq!(count(&idx, Some(whole)).2, Ok(whole));
    let stopped = count(&idx, Some(whole - 1)).2.unwrap_err();
    assert!(stopped.projected_bytes > stopped.budget_bytes);
}

#[test]
fn a_chunk_without_records_still_respects_the_budget() {
    let (idx, params) = (database(), params());
    let build = |budget| {
        let (lo, hi) = WINDOW_DA;
        ChunkFragmentIndex::build_within(Vec::new(), &idx, &params, TOLERANCE, lo, hi, budget)
            .map(|index| index.n_forms())
    };
    assert_eq!(build(None), Ok(0));
    assert!(build(Some(0)).is_err());
}

#[test]
fn the_index_does_not_depend_on_how_many_groups_count_it() {
    let (idx, params) = (database(), params());
    let build = |threads| {
        let records = records(&idx, &params);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let (lo, hi) = WINDOW_DA;
            ChunkFragmentIndex::build(records, &idx, &params, TOLERANCE, lo, hi)
        })
    };
    let (one, many) = (build(1), build(7));
    assert!(one.n_forms() > 0);
    assert_eq!(one.form_mass, many.form_mass);
    assert_eq!(one.form_record, many.form_record);
    assert_eq!(one.bin_start, many.bin_start);
    assert_eq!(one.block_off, many.block_off);
    let forms = |index: &ChunkFragmentIndex| index.entries.iter().map(|e| e.0).collect::<Vec<_>>();
    assert_eq!(forms(&one), forms(&many));
}

#[test]
fn the_bin_counts_of_all_groups_stay_within_their_share_of_the_budget() {
    let n_bins = 500_000;
    let counts_bytes = 2_000_000;
    assert_eq!(count_groups(16, 1_000_000, n_bins, None), 64);
    assert_eq!(
        count_groups(16, 1_000_000, n_bins, Some(1_000 * counts_bytes)),
        64
    );
    assert_eq!(
        count_groups(16, 1_000_000, n_bins, Some(40 * counts_bytes)),
        10
    );
    assert_eq!(count_groups(16, 1_000_000, n_bins, Some(0)), 1);
    assert_eq!(count_groups(16, 3, n_bins, None), 3);
    assert_eq!(count_groups(16, 0, n_bins, None), 1);
}
