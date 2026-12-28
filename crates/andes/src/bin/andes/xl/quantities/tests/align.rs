//! Tests of the run alignment of a cross-link experiment: which linear peptides anchor it,
//! the common time scale, and where a group is looked for in the runs that lack it.

use model::amino_acid::AminoAcid;
use model::modification::{ModLocation, Modification, ResidueSpec};

use super::super::groups::Support;
use super::super::labelled::ChannelShift;
use super::*;

/// The offset of each run's retention times against the first run, in seconds.
const RUN_OFFSET_S: [f64; 3] = [0.0, 40.0, -25.0];
const N_LINEAR: usize = 80;

fn peptide(sequence: &[u8], modified: Option<(usize, bool)>) -> Peptide {
    let mut residues: Vec<AminoAcid> = sequence
        .iter()
        .map(|&r| AminoAcid::standard(r).expect("standard residue"))
        .collect();
    if let Some((at, fixed)) = modified {
        let m: &'static Modification = Box::leak(Box::new(Modification::new(
            "test",
            57.021464,
            ResidueSpec::Specific(sequence[at]),
            ModLocation::Anywhere,
            fixed,
        )));
        residues[at].mod_ = Some(m);
    }
    Peptide::new(residues, b'K', b'A')
}

#[test]
fn a_peptide_with_a_variable_modification_is_no_anchor() {
    assert!(has_one_form(&peptide(b"ACDEK", None)));
    assert!(
        has_one_form(&peptide(b"ACDEK", Some((1, true)))),
        "a fixed modification"
    );
    assert!(!has_one_form(&peptide(b"ACDEK", Some((4, false)))));
}

/// Linear peptides eluting every 60 s from 600 s on, in every run at the run's offset.
fn linear() -> Vec<BTreeMap<LinearKey, f64>> {
    RUN_OFFSET_S
        .iter()
        .map(|offset| {
            (0..N_LINEAR)
                .map(|i| ((i as u64, 2u8), 600.0 + 60.0 * i as f64 + offset))
                .collect()
        })
        .collect()
}

fn peak(ion: usize, run: usize, rt: f64, area: f64) -> Peak {
    Peak {
        matched: 0,
        ion,
        run,
        rt,
        shift: ChannelShift::NONE,
        time: None,
        component: None,
        area,
    }
}

fn group(members: Vec<usize>) -> Group {
    Group {
        pair: 0,
        index: 1,
        time: Some(0.0),
        peaks: members.clone(),
        members,
        support: vec![Support {
            sites: 0,
            runs: 1,
            decisive_runs: 1,
            score: 1.0,
            any_score: 1.0,
        }],
        resolved: true,
        scale: (None, Some(0)),
    }
}

#[test]
fn runs_are_put_on_one_time_scale_by_their_linear_peptides() {
    let aligned = fit(&[], &linear(), 3);
    assert_eq!(aligned.counts.aligned_runs, 3);
    assert_eq!(aligned.counts.linear_anchors, N_LINEAR);
    assert_eq!(aligned.counts.xl_anchors, 0);
    let at = |run: usize| {
        aligned
            .time(run, 2000.0 + RUN_OFFSET_S[run])
            .expect("aligned")
    };
    assert!((at(0) - at(1)).abs() < 1.0, "{} vs {}", at(0), at(1));
    assert!((at(0) - at(2)).abs() < 1.0, "{} vs {}", at(0), at(2));
    assert!(aligned.residual_sd_s() < 1.0, "{}", aligned.residual_sd_s());
    assert_eq!(aligned.time(7, 2000.0), None, "no such run");
}

#[test]
fn too_few_shared_peptides_leave_the_runs_unaligned() {
    let few: Vec<BTreeMap<LinearKey, f64>> = linear()
        .into_iter()
        .map(|run| run.into_iter().take(5).collect())
        .collect();
    let aligned = fit(&[], &few, 3);
    assert_eq!(aligned.counts.aligned_runs, 0);
    assert_eq!(aligned.time(0, 700.0), None);
    assert_eq!(aligned.residual_sd_s(), 0.0);
}

#[test]
fn the_apex_of_a_group_in_a_run_is_that_of_its_largest_member() {
    let peaks = vec![
        peak(0, 0, 1000.0, 5.0),
        peak(1, 0, 1002.0, 50.0),
        peak(0, 1, 1040.0, 7.0),
    ];
    let apexes = group_apexes(&[group(vec![0, 1, 2])], &peaks);
    assert_eq!(apexes.len(), 1);
    assert_eq!(apexes[0].get(&0), Some(&1002.0));
    assert_eq!(apexes[0].get(&1), Some(&1040.0));
    assert_eq!(apexes[0].get(&2), None);
}

#[test]
fn a_group_is_transferred_to_the_other_charge_at_its_apex_and_to_other_runs_by_alignment() {
    let peaks = vec![
        peak(0, 0, 2000.0, 5.0),
        peak(1, 1, 2000.0 + RUN_OFFSET_S[1], 50.0),
    ];
    let groups = vec![group(vec![0, 1])];
    let aligned = fit(&group_apexes(&groups, &peaks), &linear(), 3);
    assert_eq!(aligned.counts.xl_anchors, 1);
    let found = transfers(&groups, &peaks, &aligned, 3);
    assert_eq!(
        found.len(),
        4,
        "two ions in three runs, less the two features"
    );
    let of = |ion: usize, run: usize| {
        found
            .iter()
            .find(|t| t.ion == ion && t.run == run)
            .unwrap_or_else(|| panic!("no transfer of ion {ion} to run {run}"))
    };
    assert_eq!(
        (of(1, 0).rt, of(1, 0).sd_s),
        (2000.0, 0.0),
        "at the apex of the other charge"
    );
    assert_eq!((of(0, 1).rt, of(0, 1).sd_s), (2040.0, 0.0));
    for ion in 0..2 {
        let t = of(ion, 2);
        assert!((t.rt - (2000.0 + RUN_OFFSET_S[2])).abs() < 2.0, "{t:?}");
        assert!(t.sd_s.is_finite() && t.sd_s >= 0.0);
        assert_eq!(t.group, 0);
    }
}

#[test]
fn the_donor_of_a_transfer_is_the_largest_feature_of_its_ion() {
    let donor = |ion: usize, run: usize, area: f64, matched: usize| Peak {
        matched,
        ..peak(ion, run, 2000.0 + RUN_OFFSET_S[run], area)
    };
    let peaks = vec![
        donor(0, 0, 5.0, 4),
        donor(0, 1, 50.0, 7),
        donor(1, 0, 500.0, 9),
    ];
    let groups = vec![group(vec![0, 1, 2])];
    let aligned = fit(&group_apexes(&groups, &peaks), &linear(), 3);
    let found: Vec<(usize, usize, usize)> = transfers(&groups, &peaks, &aligned, 3)
        .iter()
        .map(|t| (t.ion, t.run, t.donor))
        .collect();
    assert_eq!(found, vec![(1, 1, 9), (0, 2, 7), (1, 2, 9)]);
}

#[test]
fn nothing_is_transferred_into_a_run_that_is_not_aligned() {
    let peaks = vec![peak(0, 0, 2000.0, 5.0)];
    let groups = vec![group(vec![0])];
    let mut two_runs = linear();
    two_runs[2].clear();
    let aligned = fit(&group_apexes(&groups, &peaks), &two_runs, 3);
    assert_eq!(aligned.counts.aligned_runs, 2);
    let found = transfers(&groups, &peaks, &aligned, 3);
    assert_eq!(found.len(), 1);
    assert_eq!((found[0].ion, found[0].run), (0, 1));
}

#[test]
fn cross_link_features_align_the_runs_when_the_linear_peptides_are_too_few() {
    use super::super::library::{Ion, Match};
    let few: Vec<BTreeMap<LinearKey, f64>> = linear()
        .into_iter()
        .map(|run| run.into_iter().take(5).collect())
        .collect();
    assert_eq!(fit(&[], &few, 3).counts.aligned_runs, 0);
    let n = 90;
    let lib = Library {
        ions: (0..n)
            .map(|pair| Ion {
                pair,
                charge: 3,
                mono_mz: 500.0,
                envelope: vec![1.0],
                isotope_share: 1.0,
                channels: Vec::new(),
            })
            .collect(),
        matches: (0..n)
            .flat_map(|ion| {
                (0..3).map(move |run| Match {
                    ion,
                    sites: ion,
                    run,
                    rt: 0.0,
                    scan: 1,
                    score: 1.0,
                    site_margin: f64::INFINITY,
                    channel: 0,
                    voltage: None,
                })
            })
            .collect(),
        ..Library::default()
    };
    let mut peaks: Vec<Peak> = lib
        .matches
        .iter()
        .enumerate()
        .map(|(i, m)| Peak {
            matched: i,
            ion: m.ion,
            run: m.run,
            rt: 700.0 + 55.0 * m.ion as f64 + RUN_OFFSET_S[m.run],
            shift: ChannelShift::NONE,
            time: None,
            component: None,
            area: 10.0,
        })
        .collect();
    peaks.push(Peak {
        rt: 9000.0,
        area: 1.0,
        ..peaks[0].clone()
    });
    let anchors = identity_apexes(&peaks, &lib);
    assert_eq!(anchors.len(), n);
    assert_eq!(
        anchors[0].get(&0),
        Some(&700.0),
        "the largest feature of the run"
    );
    let aligned = fit(&anchors, &few, 3);
    assert_eq!(aligned.counts.aligned_runs, 3);
    assert_eq!(aligned.counts.xl_anchors, n);
    let at = |run: usize| {
        aligned
            .time(run, 2000.0 + RUN_OFFSET_S[run])
            .expect("aligned")
    };
    assert!((at(0) - at(1)).abs() < 1.0 && (at(0) - at(2)).abs() < 1.0);
}

#[test]
fn a_run_with_few_anchors_is_placed_by_a_straight_line() {
    const THIN_OFFSET_S: f64 = 30.0;
    const THIN_SLOPE: f64 = 1.02;
    let thin_rt = |t: f64| THIN_OFFSET_S + THIN_SLOPE * t;
    let mut runs = linear();
    runs[2] = (0..N_LINEAR)
        .step_by(4)
        .map(|i| ((i as u64, 2u8), thin_rt(600.0 + 60.0 * i as f64)))
        .collect();
    assert!(runs[2].len() >= MIN_LINE_ANCHORS && runs[2].len() < MIN_ANCHORS);
    let aligned = fit(&[], &runs, 3);
    assert_eq!(aligned.counts.aligned_runs, 3);
    assert_eq!(aligned.counts.line_runs, 1);
    let t0 = aligned.time(0, 2000.0).expect("aligned");
    let t2 = aligned.time(2, thin_rt(2000.0)).expect("placed");
    assert!((t0 - t2).abs() < 1.0, "{t0} vs {t2}");
    let few: Vec<BTreeMap<LinearKey, f64>> = vec![
        runs[0].clone(),
        runs[1].clone(),
        runs[2]
            .iter()
            .take(MIN_LINE_ANCHORS - 1)
            .map(|(k, v)| (*k, *v))
            .collect(),
    ];
    let unplaced = fit(&[], &few, 3);
    assert_eq!(
        (unplaced.counts.aligned_runs, unplaced.counts.line_runs),
        (2, 0)
    );
}

#[test]
fn a_thin_run_is_placed_on_the_time_scale_of_the_component_it_joins() {
    const B_SHIFT_S: f64 = 300.0;
    const THIN_OFFSET_S: f64 = 30.0;
    let at = |i: usize| 600.0 + 40.0 * i as f64;
    let key = |i: usize| (i as u64, 2u8);
    let shared: Vec<usize> = (200..210).collect();
    let a_only: Vec<usize> = (0..60).collect();
    let b_only: Vec<usize> = (100..160).collect();
    let mut runs: Vec<BTreeMap<LinearKey, f64>> = Vec::new();
    for _ in 0..2 {
        runs.push(
            a_only
                .iter()
                .chain(&shared)
                .map(|&i| (key(i), at(i)))
                .collect(),
        );
    }
    for _ in 0..3 {
        runs.push(
            b_only
                .iter()
                .chain(&shared)
                .map(|&i| (key(i), at(i) + B_SHIFT_S))
                .collect(),
        );
    }
    runs.push(
        shared
            .iter()
            .chain(&a_only[..5])
            .map(|&i| (key(i), at(i) + THIN_OFFSET_S))
            .collect(),
    );
    let aligned = fit(&[], &runs, 6);
    let c = |r: u16| aligned.alignment.component(r);
    assert_ne!(
        c(0),
        c(2),
        "the two groups share too few anchors to be one component"
    );
    assert_eq!(aligned.counts.line_runs, 1);
    assert_eq!(
        c(5),
        c(0),
        "the thin run shares more anchors with the first group"
    );
    let a_only_peptide = a_only[30];
    let ids: BTreeMap<LinearKey, u32> = {
        let mut seen: BTreeMap<LinearKey, usize> = BTreeMap::new();
        for run in &runs {
            for k in run.keys() {
                *seen.entry(*k).or_insert(0) += 1;
            }
        }
        seen.into_iter()
            .filter(|(_, n)| *n >= 2)
            .enumerate()
            .map(|(id, (k, _))| (k, id as u32))
            .collect()
    };
    let (rt, _) = aligned
        .alignment
        .predict(ids[&key(a_only_peptide)], 5)
        .expect("predicted");
    let expected = at(a_only_peptide) + THIN_OFFSET_S;
    assert!((rt - expected).abs() < 1.0, "{rt} vs {expected}");
}

/// A thin run joins the component it shares the most anchors with, unless no line fits that
/// component's times: then the next one.
#[test]
fn a_thin_run_joins_the_next_component_when_the_first_fits_no_line() {
    let n = MIN_LINE_ANCHORS as u32;
    let flat: BTreeMap<u32, f64> = (0..n + 2).map(|p| (p, 500.0)).collect();
    let sloped = |from: u32, count: u32| -> BTreeMap<u32, f64> {
        (from..from + count)
            .map(|p| (p, 100.0 * f64::from(p - from)))
            .collect()
    };
    let own_of = |scales: &BTreeMap<u32, BTreeMap<u32, f64>>| -> Vec<(u32, f64)> {
        scales
            .values()
            .flat_map(|times| {
                times
                    .iter()
                    .map(|(&p, &t)| (p, 30.0 + 1.02 * t + f64::from(p % 2)))
            })
            .collect()
    };
    let size = BTreeMap::from([(0, 3), (1, 2)]);
    let scales = BTreeMap::from([(0, flat), (1, sloped(100, n))]);
    let (component, line) = placement(&own_of(&scales), &scales, &size, 1.0).expect("placed");
    assert_eq!(
        component, 1,
        "all anchors of the first component are at one time"
    );
    assert_eq!(line.anchors, MIN_LINE_ANCHORS);
    let scales = BTreeMap::from([(0, sloped(0, n + 2)), (1, sloped(100, n))]);
    let (component, line) = placement(&own_of(&scales), &scales, &size, 1.0).expect("placed");
    assert_eq!(
        component, 0,
        "a line fits the component of the most anchors"
    );
    assert_eq!(line.anchors, MIN_LINE_ANCHORS + 2);
}

#[test]
fn the_straight_line_of_a_thin_run_ignores_a_few_wrong_anchors() {
    let mut pairs: Vec<(f64, f64)> = (0..10)
        .map(|i| {
            let t = 100.0 * f64::from(i);
            (t, 20.0 + 1.05 * t)
        })
        .collect();
    pairs[3].1 += 400.0;
    pairs[7].1 -= 250.0;
    let (intercept, slope) = robust_line(&pairs).expect("line");
    assert!((slope - 1.05).abs() < 1e-9 && (intercept - 20.0).abs() < 1e-6);
    assert_eq!(robust_line(&[(1.0, 2.0)]), None, "one point gives no slope");
}

#[test]
fn a_run_is_aligned_from_the_number_of_anchors_the_warning_names() {
    assert_eq!(params().min_anchors, MIN_ANCHORS);
    assert_eq!(
        AlignParams::default().min_anchors,
        MIN_ANCHORS,
        "the default of quant::align"
    );
}
