//! Tests of which elution group keeps a peak that several rows of one ion and run found.

use quant::lfq::LfqParams;

use super::super::{accepted, Spot};
use super::*;

fn settings() -> Settings {
    Settings {
        params: LfqParams::default(),
        rt_window_s: None,
        xl_fdr: 0.01,
        transfer_fdr: 0.05,
        mbr: true,
        sample_of: Vec::new(),
        family: None,
    }
}

/// A row of `group` whose feature has its apex at `apex_s` and reaches 10 s to either side.
fn row(group: usize, evidence: Evidence, apex_s: f64, score: f32, off_s: f64) -> Row {
    Row {
        group,
        spot: Spot {
            ion: 0,
            run: 0,
            evidence,
            rt: apex_s - off_s,
            sd_s: 5.0,
            window_s: 40.0,
            voltage: None,
        },
        scan: 0,
        csm_score: 1.0,
        n_csms: 1,
        feature: Some(FeatureQuant {
            apex_rt: apex_s,
            rt_start: apex_s - 10.0,
            rt_stop: apex_s + 10.0,
            area: 1e6,
            apex_intensity: 1e5,
            isotope_areas: vec![1.0; 4],
            cosine: 0.99,
            n_isotopes_found: 4,
            rt_delta_s: off_s,
            n_scans: 20,
        }),
        shift_s: 0.0,
        channel: 0,
        decoy: None,
        score: Some(score),
        q: Some(0.001),
        lost_to: None,
        apex_to_limit: None,
        apex_to_threshold: None,
    }
}

#[test]
fn features_are_one_peak_when_an_apex_lies_within_the_other() {
    let at = |apex: f64| {
        row(0, Evidence::Transferred, apex, 0.5, 0.0)
            .feature
            .expect("feature")
    };
    let one = |a: f64, b: f64| same_peak((&at(a), 0, 0.0), (&at(b), 0, 0.0));
    assert!(one(100.0, 100.0));
    assert!(one(100.0, 109.0));
    assert!(!one(100.0, 111.0), "bounds that only touch are two peaks");
}

/// The features of a labelled reagent family's channels are compared on the time of the first
/// channel: a channel's feature, bounds and apex, less its shift.
#[test]
fn features_of_two_channels_are_compared_on_the_first_channels_time() {
    let at = |apex: f64| {
        row(0, Evidence::Identified, apex, 0.5, 0.0)
            .feature
            .expect("feature")
    };
    let (light, heavy) = (at(100.0), at(100.0));
    assert!(
        !same_peak((&light, 0, 0.0), (&heavy, 1, -14.0)),
        "one raw apex is two peaks 14 s apart"
    );
    assert!(
        same_peak((&light, 1, -14.0), (&heavy, 1, -14.0)),
        "one channel"
    );
    let earlier = at(88.0);
    assert!(
        same_peak((&light, 0, 0.0), (&earlier, 1, -14.0)),
        "a heavy apex at 88 s lies at 102 s, within the light bounds"
    );
    assert!(!same_peak((&light, 0, 0.0), (&earlier, 1, 0.0)));
}

/// Two features of one channel are one signal at one m/z: where they overlap as measured they
/// are one peak, even when two shifts, the ion's own for one and the run's for the other, put
/// them apart on the first channel's time.
#[test]
fn features_of_one_channel_are_one_peak_where_they_overlap_as_measured() {
    let at = |apex: f64| {
        row(0, Evidence::Identified, apex, 0.5, 0.0)
            .feature
            .expect("feature")
    };
    let (own, run) = ((&at(92.5), 1, -14.0), (&at(93.5), 1, 0.0));
    assert!(same_peak(own, run));
    assert!(same_peak(run, own));
    assert!(
        !same_peak((&at(92.5), 0, -14.0), (&at(93.5), 1, 0.0)),
        "of two channels, they lie 13 s apart"
    );
}

/// Of two groups whose rows have features of one channel at one peak, one keeps it, whatever
/// the shifts that put the two on the first channel's time.
#[test]
fn rows_of_one_channel_at_one_peak_resolve_it_whatever_their_shifts() {
    let s = Settings {
        mbr: false,
        ..settings()
    };
    let at = |group: usize, apex: f64, score: f32, shift_s: f64| Row {
        channel: 1,
        shift_s,
        ..row(group, Evidence::Identified, apex, score, 0.0)
    };
    let mut rows = vec![at(0, 92.5, 0.6, -14.0), at(1, 93.5, 0.3, 0.0)];
    assert_eq!(resolve(&mut rows, &s), 1);
    assert_eq!(rows[1].lost_to, Some(0));
    let mut apart = vec![at(0, 92.5, 0.6, -14.0), at(1, 93.5, 0.3, 0.0)];
    apart[1].channel = 0;
    assert_eq!(resolve(&mut apart, &s), 0, "two channels 13 s apart");
}

#[test]
fn an_identification_keeps_its_peak_against_a_transfer_with_a_better_score() {
    let s = settings();
    let mut rows = vec![
        row(0, Evidence::Transferred, 101.0, 0.9, 0.0),
        row(1, Evidence::Identified, 100.0, 0.2, 5.0),
    ];
    assert_eq!(resolve(&mut rows, &s), 1);
    assert_eq!(rows[0].lost_to, Some(1));
    assert_eq!(rows[1].lost_to, None);
    assert!(!accepted(&rows[0], &s) && accepted(&rows[1], &s));
    assert!(passes(&rows[0], &s), "its own feature passed");
}

/// Without match between runs every row is an identification; two groups of one ion and
/// run at one peak still give it to one of them, as `run` resolves claims with and without
/// `--mbr`.
#[test]
fn of_two_identifications_at_one_peak_the_better_score_keeps_it() {
    let s = Settings {
        mbr: false,
        ..settings()
    };
    let mut rows = vec![
        row(0, Evidence::Identified, 100.0, 0.3, 1.0),
        row(1, Evidence::Identified, 102.0, 0.6, 1.0),
    ];
    assert_eq!(resolve(&mut rows, &s), 1);
    assert_eq!(rows[0].lost_to, Some(1));
    assert!(!accepted(&rows[0], &s) && accepted(&rows[1], &s));
}

#[test]
fn of_two_transfers_the_better_score_then_the_closer_apex_keeps_the_peak() {
    let s = settings();
    let mut rows = vec![
        row(0, Evidence::Transferred, 100.0, 0.3, 1.0),
        row(1, Evidence::Transferred, 100.0, 0.7, 9.0),
        row(2, Evidence::Transferred, 100.0, 0.7, 2.0),
    ];
    assert_eq!(resolve(&mut rows, &s), 2);
    assert_eq!(
        rows.iter().map(|r| r.lost_to).collect::<Vec<_>>(),
        vec![Some(2), Some(2), None]
    );
}

#[test]
fn separate_peaks_other_ions_and_other_runs_are_left_alone() {
    let s = settings();
    let mut far = row(1, Evidence::Transferred, 300.0, 0.1, 0.0);
    let mut other_ion = row(2, Evidence::Transferred, 100.0, 0.1, 0.0);
    other_ion.spot.ion = 1;
    let mut other_run = row(3, Evidence::Transferred, 100.0, 0.1, 0.0);
    other_run.spot.run = 1;
    let mut rejected = row(4, Evidence::Transferred, 100.0, 0.99, 0.0);
    rejected.q = Some(0.5);
    let mut rows = vec![
        row(0, Evidence::Identified, 100.0, 0.9, 0.0),
        far.clone(),
        other_ion.clone(),
        other_run.clone(),
        rejected.clone(),
    ];
    assert_eq!(resolve(&mut rows, &s), 0);
    assert!(rows.iter().all(|r| r.lost_to.is_none()));
    far.feature = None;
    other_ion.feature = None;
    other_run.feature = None;
    rejected.feature = None;
    assert_eq!(resolve(&mut [far, other_ion, other_run, rejected], &s), 0);
}

#[test]
fn two_rows_of_one_group_at_one_peak_do_not_take_it_from_each_other() {
    let s = settings();
    let mut rows = vec![
        row(0, Evidence::Identified, 100.0, 0.9, 0.0),
        row(0, Evidence::Transferred, 101.0, 0.5, 0.0),
    ];
    assert_eq!(resolve(&mut rows, &s), 0);
}
