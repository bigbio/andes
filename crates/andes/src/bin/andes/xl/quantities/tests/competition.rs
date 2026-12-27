//! Tests of the summary of each transfer competition and of the warning that names the
//! competitions where no transfer reaches the threshold.

use quant::lfq::{FeatureQuant, LfqParams};
use quant::tdc::{picked_competition, Pair};

use super::super::{Evidence, Spot};
use super::*;

fn p(t: Option<f32>, d: Option<f32>) -> Pair {
    Pair {
        target: t,
        decoy: d,
    }
}

fn settings(sample_of: Vec<usize>) -> Settings {
    Settings {
        params: LfqParams::default(),
        rt_window_s: None,
        xl_fdr: 0.01,
        transfer_fdr: 0.05,
        mbr: true,
        family: None,
        sample_of,
    }
}

fn stratum(name: &str, pairs: &[Pair], accepted: usize) -> Stratum {
    Stratum {
        name: name.to_string(),
        runs: 1,
        attempted: pairs.len() + 3,
        measured: pairs.len(),
        accepted,
        competition: picked_competition(pairs).1,
    }
}

/// A competition whose two highest scores are decoys': 18 transfers rank below them, then two
/// decoys, 3 transfers and a decoy, so its smallest q is 3 / 18.
fn decoy_on_top() -> Vec<Pair> {
    let mut pairs = vec![p(Some(0.3), Some(0.99)), p(None, Some(0.98))];
    pairs.extend((0..18).map(|i| p(Some(0.9 - i as f32 * 0.01), None)));
    pairs.extend([p(None, Some(0.65)), p(Some(0.1), Some(0.64))]);
    pairs.extend((0..3).map(|i| p(Some(0.5 - i as f32 * 0.01), None)));
    pairs.push(p(Some(0.1), Some(0.4)));
    pairs
}

#[test]
fn a_competition_with_a_decoy_on_top_is_named_with_its_counts_and_the_remedy() {
    let clean: Vec<Pair> = (0..30)
        .map(|i| p(Some(0.9 - i as f32 * 0.01), None))
        .collect();
    let strata = [
        stratum("run_02", &clean, 30),
        stratum("run_04", &decoy_on_top(), 0),
    ];
    assert_eq!(
        unreached_warning(&strata, 0.05, false).as_deref(),
        Some(
            "no transfer reaches q <= 0.05 in 1 of 2 transfer competitions, so their runs get no \
             transferred values: run_04 (1 run): 29 attempted, 26 measured, 21 transfers and 5 \
             decoys won, smallest q 0.167 (18 transfers, 2 decoys), a decoy has the highest \
             score. A competition reaches q <= 0.05 only at a score with at least 20 transfers \
             at or above it, and about 20 more for each decoy win at or above it. Without --sdrf \
             each run is its own competition; runs of one sample compete together when an SDRF \
             (--sdrf) gives them one source name. Transfers into a run of another sample or \
             fraction are mostly ions that are absent there and are expected to fail. \
             --quant-transfer-fdr sets the threshold"
        )
    );
    assert_eq!(unreached_warning(&strata[..1], 0.05, false), None);
}

/// A competition whose highest score is a decoy's, with 40 transfers below it: 2 / 40 puts all
/// of them at 0.05 although none ranks above the first decoy win.
fn decoy_on_top_then_forty() -> Vec<Pair> {
    let mut pairs = vec![p(Some(0.3), Some(0.99))];
    pairs.extend((0..40).map(|i| p(Some(0.9 - i as f32 * 0.01), None)));
    pairs
}

#[test]
fn a_competition_with_a_decoy_on_top_that_reaches_the_threshold_is_not_named() {
    let pairs = decoy_on_top_then_forty();
    let reaching = stratum("run_03", &pairs, 40);
    let c = reaching.competition;
    assert_eq!(c.above_first_decoy, 0);
    let best = c.best.expect("a transfer wins");
    assert_eq!((best.q, best.targets, best.decoys), (0.05, 40, 1));
    let needed = fewest_targets_for(0.05).expect("0.05 is reachable");
    assert!(best.targets >= needed * (best.decoys + 1));
    let strata = [reaching, stratum("run_04", &decoy_on_top(), 0)];
    let warning = unreached_warning(&strata, 0.05, false).expect("a warning");
    assert!(
        warning.contains("in 1 of 2 transfer competitions"),
        "{warning}"
    );
    assert!(!warning.contains("run_03"), "{warning}");
    assert!(
        warning.contains(
            "only at a score with at least 20 transfers at or above it, and about 20 more for \
             each decoy win at or above it"
        ),
        "{warning}"
    );
    assert!(!warning.contains("first decoy win, and"), "{warning}");
}

#[test]
fn a_q_value_just_above_the_threshold_never_prints_as_the_threshold() {
    assert_eq!(q_text(10.0 / 199.0, 0.05), "0.0503");
    assert_eq!(q_text(3.0 / 18.0, 0.05), "0.167");
    assert_eq!(q_text(0.05, 0.05), "0.050");
    assert_eq!(q_text(0.0500001, 0.05), "0.0500001");
    assert_eq!(q_text(1.0, 0.05), "1.000");
    assert_eq!(q_text(0.2, f64::NAN), "0.200");
    let mut pairs: Vec<Pair> = (0..199)
        .map(|i| p(Some(0.9 - i as f32 * 0.001), None))
        .collect();
    pairs.extend((0..9).map(|i| p(Some(0.1), Some(0.95 - i as f32 * 0.001))));
    let warning =
        unreached_warning(&[stratum("run_05", &pairs, 0)], 0.05, false).expect("a warning");
    assert!(
        warning.contains("smallest q 0.0503 (199 transfers, 9 decoys)"),
        "{warning}"
    );
}

#[test]
fn a_competition_too_small_for_the_threshold_says_so_and_the_list_is_cut() {
    let few: Vec<Pair> = (0..5)
        .map(|i| p(Some(0.9 - i as f32 * 0.01), None))
        .collect();
    let strata: Vec<Stratum> = (0..7).map(|k| stratum(&format!("s{k}"), &few, 0)).collect();
    let warning = unreached_warning(&strata, 0.05, true).expect("a warning");
    assert!(
        warning.contains("in 7 of 7 transfer competitions"),
        "{warning}"
    );
    assert!(
        warning.contains(
            "s4 (1 run): 8 attempted, 5 measured, 5 transfers and 0 decoys won, smallest q 0.200 \
             (5 transfers, 0 decoys), no decoy won, fewer transfers won than the 20 that q <= \
             0.05 needs even with no decoy win; and 2 more."
        ),
        "{warning}"
    );
    assert!(!warning.contains("s5 ("), "{warning}");
    assert!(
        warning.contains("With --sdrf the runs of one source name"),
        "{warning}"
    );
}

#[test]
fn a_competition_without_a_scored_transfer_or_decoy_is_not_named() {
    let strata = [stratum("empty", &[p(None, None)], 0)];
    assert_eq!(unreached_warning(&strata, 0.05, false), None);
}

fn transfer(run: usize, q: Option<f64>, measured: bool) -> Row {
    let feature = FeatureQuant {
        apex_rt: 100.0,
        rt_start: 90.0,
        rt_stop: 110.0,
        area: 1e6,
        apex_intensity: 1e5,
        isotope_areas: vec![1.0; 4],
        cosine: 0.95,
        n_isotopes_found: 4,
        rt_delta_s: 0.0,
        n_scans: 20,
    };
    Row {
        group: 0,
        spot: Spot {
            ion: 0,
            run,
            evidence: Evidence::Transferred,
            rt: 100.0,
            sd_s: 5.0,
            window_s: 40.0,
            voltage: None,
        },
        scan: 0,
        csm_score: 0.0,
        n_csms: 0,
        feature: measured.then_some(feature),
        shift_s: 0.0,
        channel: 0,
        decoy: None,
        score: None,
        q,
        lost_to: None,
        apex_to_limit: None,
        apex_to_threshold: None,
    }
}

#[test]
fn a_competition_is_named_after_its_run_or_its_sample_and_counts_its_transfers() {
    let rows = [
        transfer(0, Some(0.01), true),
        transfer(0, Some(0.2), true),
        transfer(1, None, false),
        transfer(2, Some(0.3), true),
    ];
    let summary = picked_competition(&[p(Some(0.5), None)]).1;
    let competitions: BTreeMap<usize, Competition> =
        [(0, summary), (1, summary), (2, summary)].into();
    let runs = ["a", "b", "c"];
    let by_run = strata(&rows, &competitions, &settings(Vec::new()), &runs, &[]);
    let names: Vec<&str> = by_run.iter().map(|s| s.name.as_str()).collect();
    assert_eq!(names, ["a", "b", "c"]);
    assert_eq!(
        (by_run[0].attempted, by_run[0].measured, by_run[0].accepted),
        (2, 2, 1)
    );
    assert_eq!((by_run[1].attempted, by_run[1].measured), (1, 0));
    let samples = vec!["HSA 1x".to_string(), "c".to_string()];
    let competitions: BTreeMap<usize, Competition> = [(0, summary), (1, summary)].into();
    let by_sample = strata(
        &rows,
        &competitions,
        &settings(vec![0, 0, 1]),
        &runs,
        &samples,
    );
    assert_eq!(by_sample[0].name, "HSA 1x");
    assert_eq!(
        (
            by_sample[0].runs,
            by_sample[0].attempted,
            by_sample[0].accepted
        ),
        (2, 3, 1)
    );
    assert_eq!((by_sample[1].name.as_str(), by_sample[1].runs), ("c", 1));
}
