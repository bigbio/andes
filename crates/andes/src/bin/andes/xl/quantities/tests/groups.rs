//! Tests of the elution groups: which features are one peak, and which group stands for a
//! pair of link sites.

use super::super::library::{Ion, Match, Pair, Side, Sites};
use super::*;

fn side(peptide: &str, site: usize) -> Side {
    Side {
        peptide: peptide.into(),
        bare: peptide.into(),
        site,
        site_kind: "K".into(),
    }
}

fn sites(pair: usize, a: usize, b: usize) -> Sites {
    Sites {
        pair,
        key: format!("DSS|AKAK@{a}|GKGK@{b}"),
        sides: [side("AKAK", a), side("GKGK", b)],
        residue_pair: format!("P:{a} -- P:{}", 10 + b),
        protein_pair: "P -- P".into(),
        link: "intra",
        q: 0.0,
        protein_pair_q: None,
    }
}

/// One peptide pair with two site assignments (0: K2-K2, 1: K4-K2) and the charges 3 and 4
/// (ions 0 and 1); a second pair with one ion (2) and its own sites (2).
fn library(matches: Vec<Match>) -> Library {
    let ion = |pair: usize, charge: u8| Ion {
        pair,
        charge,
        mono_mz: 500.0,
        envelope: vec![0.4, 0.3, 0.2, 0.1],
        isotope_share: 1.0,
        channels: Vec::new(),
    };
    let pair = |key: &str| Pair {
        key: key.into(),
        linker: "DSS".into(),
    };
    Library {
        pairs: vec![pair("DSS|AKAK|GKGK"), pair("DSS|CK|DK")],
        sites: vec![sites(0, 2, 2), sites(0, 4, 2), sites(1, 1, 1)],
        ions: vec![ion(0, 3), ion(0, 4), ion(1, 3)],
        matches,
    }
}

fn matched(ion: usize, sites: usize, run: usize, score: f64) -> Match {
    placed(ion, sites, run, score, f64::INFINITY)
}

fn placed(ion: usize, sites: usize, run: usize, score: f64, site_margin: f64) -> Match {
    Match {
        ion,
        sites,
        run,
        rt: 0.0,
        scan: 1,
        score,
        site_margin,
        channel: 0,
        voltage: None,
    }
}

fn peak(matched: usize, lib: &Library, time: Option<f64>, rt: f64, area: f64) -> Peak {
    Peak {
        matched,
        ion: lib.matches[matched].ion,
        run: lib.matches[matched].run,
        rt,
        shift: ChannelShift::NONE,
        time,
        component: time.map(|_| 0),
        area,
    }
}

#[test]
fn the_gap_is_a_peak_width_and_the_alignment_error_of_two_runs() {
    assert!((gap_s(5.0, 0.0) - FWHM_PER_SD * 5.0).abs() < 1e-12);
    let expected = FWHM_PER_SD * 5.0 + 3.0 * 2.0f64.sqrt() * 4.0;
    assert!((gap_s(5.0, 4.0) - expected).abs() < 1e-12);
}

#[test]
fn features_close_in_time_are_one_group_and_distant_ones_another() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 8.0),
        matched(0, 0, 2, 7.0),
        matched(0, 0, 0, 6.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 101.0, 5.0),
        peak(1, &lib, Some(108.0), 95.0, 4.0),
        peak(2, &lib, Some(117.0), 130.0, 3.0),
        peak(3, &lib, Some(300.0), 301.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 2);
    assert_eq!(
        groups[0].members,
        vec![0, 1, 2],
        "neighbours within the gap chain"
    );
    assert_eq!(groups[0].time, Some(108.0));
    assert_eq!((groups[0].index, groups[1].index), (1, 2));
    assert_eq!(groups[1].members, vec![3]);
    assert_eq!(cluster(&peaks, &lib, 5.0).len(), 4);
    assert!(cluster(&[], &lib, 10.0).is_empty());
}

#[test]
fn a_group_keeps_the_largest_feature_of_each_ion_and_run_and_every_match() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 0, 8.0),
        matched(1, 0, 0, 7.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(104.0), 104.0, 50.0),
        peak(2, &lib, Some(101.0), 101.0, 1.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    assert_eq!(
        groups[0].members,
        vec![1, 2],
        "the larger of ion 0, and ion 1"
    );
    assert_eq!(groups[0].peaks, vec![0, 2, 1], "every peak, by time");
    assert_eq!(groups[0].support.len(), 1);
    assert_eq!(
        (groups[0].support[0].runs, groups[0].support[0].score),
        (1, 9.0)
    );
}

#[test]
fn peptide_pairs_are_grouped_apart_and_charges_together() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(1, 0, 1, 8.0),
        matched(2, 2, 0, 7.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 99.0, 4.0),
        peak(2, &lib, Some(100.5), 100.5, 3.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 2);
    assert_eq!((groups[0].pair, groups[0].members.clone()), (0, vec![0, 1]));
    assert_eq!((groups[1].pair, groups[1].index), (1, 1));
}

#[test]
fn a_run_that_is_not_aligned_is_grouped_on_its_own_time() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 8.0),
        matched(0, 0, 1, 7.0),
        matched(0, 0, 2, 6.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, None, 100.0, 4.0),
        peak(2, &lib, None, 400.0, 3.0),
        peak(3, &lib, None, 100.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(
        groups.len(),
        4,
        "no feature of an unaligned run joins another run's"
    );
    assert_eq!(groups[0].time, Some(100.0));
    assert!(groups[1..].iter().all(|g| g.time.is_none()));
    assert_eq!(
        groups.iter().map(|g| g.index).collect::<Vec<_>>(),
        vec![1, 2, 3, 4]
    );
}

/// Two alignment components share no time scale: features at the same time on each are two
/// groups, while features of two runs of one component are one.
#[test]
fn features_of_two_alignment_components_are_not_one_group() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 8.0),
        matched(0, 0, 2, 7.0),
    ]);
    let on = |matched: usize, component: u32| Peak {
        component: Some(component),
        ..peak(matched, &lib, Some(1200.0), 1200.0, 5.0)
    };
    let peaks = vec![on(0, 0), on(1, 0), on(2, 1)];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 2);
    assert_eq!(
        groups.iter().map(|g| g.members.len()).collect::<Vec<_>>(),
        vec![2, 1]
    );
    assert!(
        groups.iter().all(|g| g.resolved),
        "groups of disjoint runs do not compete for their sites"
    );
}

#[test]
fn matches_that_disagree_on_the_sites_leave_a_group_unresolved() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 5.0),
        matched(0, 1, 2, 20.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(102.0), 102.0, 3.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    let g = &groups[0];
    assert!(!g.resolved);
    assert_eq!(g.sites(), 0, "two runs outweigh one better score");
    assert_eq!(
        g.support
            .iter()
            .map(|s| (s.sites, s.runs))
            .collect::<Vec<_>>(),
        vec![(0, 2), (1, 1)]
    );
}

#[test]
fn of_two_groups_with_the_same_sites_the_better_supported_one_is_resolved() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 8.0),
        matched(0, 0, 2, 30.0),
        matched(0, 1, 0, 4.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(500.0), 500.0, 3.0),
        peak(3, &lib, Some(900.0), 900.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 3);
    assert!(groups[0].resolved, "two runs name these sites here");
    assert!(
        !groups[1].resolved,
        "an isomer the spectra do not tell apart from the first"
    );
    assert_eq!(groups[1].sites(), 0);
    assert!(groups[2].resolved, "the only group of the other sites");
    assert_eq!(groups[2].sites(), 1);
}

#[test]
fn sites_that_an_unresolved_group_supports_better_are_resolved_nowhere() {
    let lib = library(vec![
        matched(0, 0, 0, 9.0),
        matched(0, 0, 1, 9.0),
        matched(0, 1, 2, 9.0),
        matched(0, 0, 0, 9.0),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(102.0), 102.0, 3.0),
        peak(3, &lib, Some(500.0), 500.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 2);
    assert!(!groups[0].resolved, "its matches name two site pairs");
    assert!(
        !groups[1].resolved,
        "the first group has more support for its sites"
    );
}

#[test]
fn a_match_that_does_not_place_its_link_decisively_neither_confirms_nor_contradicts() {
    let decisive = DECISIVE_SITE_MARGIN;
    let weak = DECISIVE_SITE_MARGIN - 0.5;
    let lib = library(vec![
        placed(0, 0, 0, 9.0, decisive),
        placed(0, 0, 1, 8.0, decisive),
        placed(0, 1, 2, 20.0, weak),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(102.0), 102.0, 3.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    let g = &groups[0];
    assert_eq!(g.sites(), 0);
    assert_eq!(
        g.support
            .iter()
            .map(|s| (s.sites, s.runs, s.decisive_runs))
            .collect::<Vec<_>>(),
        vec![(0, 2, 2), (1, 1, 0)]
    );
    assert!(
        g.resolved,
        "the one disagreeing match does not place its link"
    );
}

#[test]
fn a_group_whose_matches_all_place_their_link_weakly_is_unresolved() {
    let weak = DECISIVE_SITE_MARGIN - 0.5;
    let lib = library(vec![placed(0, 0, 0, 9.0, weak), placed(0, 0, 1, 8.0, weak)]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    assert!(!groups[0].resolved);
    assert_eq!(groups[0].sites(), 0, "it keeps the sites its matches name");
}

/// Two site assignments with one decisive and one weak match each: the decisive scores
/// order them (12 against 9), not the higher score of a weak match (30).
#[test]
fn a_weak_match_does_not_raise_the_score_that_orders_the_sites() {
    let decisive = DECISIVE_SITE_MARGIN;
    let weak = DECISIVE_SITE_MARGIN - 0.5;
    let lib = library(vec![
        placed(0, 0, 0, 9.0, decisive),
        placed(0, 0, 1, 30.0, weak),
        placed(0, 1, 2, 12.0, decisive),
        placed(0, 1, 3, 5.0, weak),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(102.0), 102.0, 3.0),
        peak(3, &lib, Some(103.0), 103.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    let g = &groups[0];
    assert!(!g.resolved, "both sites are placed decisively somewhere");
    assert_eq!(
        g.support
            .iter()
            .map(|s| (s.sites, s.score))
            .collect::<Vec<_>>(),
        vec![(1, 12.0), (0, 9.0)]
    );
}

/// Two elution groups of one pair name the same sites with equal decisive support: the better
/// weak match of one does not give it the sites, and neither is resolved.
#[test]
fn a_weak_match_does_not_decide_which_group_owns_the_sites() {
    let decisive = DECISIVE_SITE_MARGIN;
    let weak = DECISIVE_SITE_MARGIN - 0.5;
    let lib = library(vec![
        placed(0, 0, 0, 9.0, decisive),
        placed(0, 0, 1, 30.0, weak),
        placed(0, 0, 2, 9.0, decisive),
        placed(0, 0, 3, 5.0, weak),
    ]);
    let peaks = vec![
        peak(0, &lib, Some(100.0), 100.0, 5.0),
        peak(1, &lib, Some(101.0), 101.0, 4.0),
        peak(2, &lib, Some(400.0), 400.0, 3.0),
        peak(3, &lib, Some(401.0), 401.0, 2.0),
    ];
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 2);
    assert!(groups.iter().all(|g| g.sites() == 0));
    assert!(
        groups.iter().all(|g| !g.resolved),
        "equal decisive support for one pair of sites resolves neither group"
    );
}
