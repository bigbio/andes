//! Tests of which cross-link quantities are accepted, of their q-values and of the rows of
//! the identifications.

use super::groups::{cluster, Peak};
use super::library::{Ion, Library, Match, Pair, Side, Sites};
use super::measure::Matched;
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

fn feature(cosine: f32, apex_intensity: f32) -> FeatureQuant {
    FeatureQuant {
        apex_rt: 100.0,
        rt_start: 90.0,
        rt_stop: 110.0,
        area: 1e6,
        apex_intensity,
        isotope_areas: vec![1.0; 4],
        cosine,
        n_isotopes_found: 4,
        rt_delta_s: 0.0,
        n_scans: 20,
    }
}

fn spot(evidence: Evidence, ion: usize, run: usize) -> Spot {
    Spot {
        ion,
        run,
        evidence,
        rt: 100.0,
        sd_s: 5.0,
        window_s: 40.0,
        voltage: None,
    }
}

fn row(evidence: Evidence, target: Option<FeatureQuant>, decoy: Option<FeatureQuant>) -> Row {
    Row {
        group: 0,
        spot: spot(evidence, 0, 0),
        scan: 0,
        csm_score: 1.0,
        n_csms: 1,
        feature: target,
        shift_s: 0.0,
        channel: 0,
        decoy,
        score: None,
        q: None,
        lost_to: None,
        apex_to_limit: None,
        apex_to_threshold: None,
    }
}

#[test]
fn an_identification_is_accepted_when_its_isotope_pattern_fits() {
    let s = settings();
    let mut rows = vec![
        row(Evidence::Identified, Some(feature(0.95, 1e5)), None),
        row(Evidence::Identified, Some(feature(0.40, 1e5)), None),
        row(Evidence::Identified, None, Some(feature(0.95, 1e5))),
    ];
    score_rows(&mut rows, &s);
    assert!(accepted(&rows[0], &s));
    assert!(!accepted(&rows[1], &s), "below the minimum cosine");
    assert!(!accepted(&rows[2], &s), "no feature");
    assert_eq!(rows[1].score, None);
    assert!(s.fits(&feature(0.95, 1.0)) && !s.fits(&feature(0.40, 1.0)));
    assert!(!s.fits(&feature(f32::NAN, 1.0)));
}

#[test]
fn a_transfer_is_accepted_at_the_transfer_fdr_of_its_competition() {
    let s = settings();
    let mut rows: Vec<Row> = (0..40)
        .map(|_| {
            row(
                Evidence::Transferred,
                Some(feature(0.99, 1e6)),
                Some(feature(0.75, 1e3)),
            )
        })
        .collect();
    rows.push(row(
        Evidence::Transferred,
        Some(feature(0.80, 1e3)),
        Some(feature(0.99, 1e6)),
    ));
    rows.push(row(Evidence::Transferred, Some(feature(0.99, 1e6)), None));
    score_rows(&mut rows, &s);
    assert!(
        rows[..40].iter().all(|r| accepted(r, &s)),
        "{:?}",
        rows[0].q
    );
    assert!(!accepted(&rows[40], &s), "its decoy wins: {:?}", rows[40].q);
    assert!(accepted(&rows[41], &s));
    let strict = Settings {
        transfer_fdr: 0.0,
        ..settings()
    };
    assert!(rows.iter().all(|r| !accepted(r, &strict)));
}

#[test]
fn a_feature_away_from_where_it_was_looked_for_scores_lower() {
    let s = settings();
    let at = |delta_s: f64, cosine: f32, height: f32| {
        let f = FeatureQuant {
            rt_delta_s: delta_s,
            ..feature(cosine, height)
        };
        feature_score(&f, &spot(Evidence::Transferred, 0, 0), 1e6, &s)
    };
    let centred = at(0.0, 1.0, 1e6).expect("score");
    assert!((centred - 1.0).abs() < 1e-6);
    let one_sd = at(5.0, 1.0, 1e6).expect("score");
    assert!(
        (f64::from(one_sd) - (-0.5f64).exp()).abs() < 1e-6,
        "{one_sd}"
    );
    assert_eq!(at(-5.0, 1.0, 1e6), Some(one_sd));
    assert!(at(15.0, 1.0, 1e6).expect("score") < 0.02);
    assert!(at(0.0, 0.9, 1e6).expect("score") < centred);
    assert!(
        (at(0.0, 1.0, 2.5e5).expect("score") - 0.5).abs() < 1e-6,
        "the root of the height"
    );
    assert_eq!(at(0.0, 0.5, 1e6), None, "below the minimum cosine");
    assert_eq!(at(0.0, 1.0, 1e6).map(|_| ()), Some(()));
}

#[test]
fn the_evidence_is_written_as_the_benchmark_tables_read_it() {
    assert_eq!(Evidence::Identified.as_str(), "identified");
    assert_eq!(Evidence::Transferred.as_str(), "transferred");
}

fn side(peptide: &str) -> Side {
    Side {
        peptide: peptide.into(),
        bare: peptide.into(),
        site: 2,
        site_kind: "K".into(),
    }
}

/// One ion with three matches: two in run 0 along one peak, one in run 1 without a fitting
/// feature.
fn one_ion() -> (Library, Matched) {
    let matched = |run: usize, rt: f64, scan: i32, score: f64| Match {
        ion: 0,
        sites: 0,
        run,
        rt,
        scan,
        score,
        site_margin: f64::INFINITY,
        channel: 0,
        voltage: None,
    };
    let lib = Library {
        pairs: vec![Pair {
            key: "DSS|AKA|GKG".into(),
            linker: "DSS".into(),
        }],
        sites: vec![Sites {
            pair: 0,
            key: "DSS|AKA@2|GKG@2".into(),
            sides: [side("AKA"), side("GKG")],
            residue_pair: "P:2 -- P:9".into(),
            protein_pair: "P -- P".into(),
            link: "intra",
            q: 0.0,
            protein_pair_q: None,
        }],
        ions: vec![Ion {
            pair: 0,
            charge: 3,
            mono_mz: 500.0,
            envelope: vec![0.4, 0.3, 0.2, 0.1],
            isotope_share: 1.0,
            channels: Vec::new(),
        }],
        matches: vec![
            matched(0, 95.0, 11, 3.0),
            matched(0, 104.0, 12, 8.0),
            matched(1, 99.0, 21, 5.0),
        ],
    };
    let found = Matched {
        spots: lib
            .matches
            .iter()
            .map(|m| Spot {
                rt: m.rt,
                ..spot(Evidence::Identified, m.ion, m.run)
            })
            .collect(),
        features: vec![
            (Some(feature(0.95, 1e5)), None),
            (Some(feature(0.96, 1e5)), Some(feature(0.2, 1.0))),
            (Some(feature(0.30, 1e5)), None),
        ],
        apex_to_limit: vec![Some(20.0), Some(3.0), None],
        apex_to_threshold: vec![Some(8.0), Some(1.2), None],
        linear: Vec::new(),
        scales: Vec::new(),
        shifts: Vec::new(),
    };
    (lib, found)
}

#[test]
fn only_features_whose_pattern_fits_become_peaks() {
    let (lib, found) = one_ion();
    let peaks = peaks_of(&lib, &found, &settings());
    assert_eq!(peaks.len(), 2);
    assert_eq!((peaks[0].matched, peaks[1].matched), (0, 1));
    assert!(peaks
        .iter()
        .all(|p| p.time.is_none() && p.rt == 100.0 && p.run == 0));
}

#[test]
fn an_identified_row_has_the_feature_of_its_peak_and_the_best_match_behind_it() {
    let (lib, found) = one_ion();
    let peaks: Vec<Peak> = peaks_of(&lib, &found, &settings());
    let groups = cluster(&peaks, &lib, 10.0);
    assert_eq!(groups.len(), 1);
    let rows = identified_rows(&lib, &found, &peaks, &groups);
    assert_eq!(rows.len(), 1, "two matches along one peak are one row");
    let r = &rows[0];
    assert_eq!((r.group, r.spot.ion, r.spot.run), (0, 0, 0));
    assert_eq!((r.scan, r.csm_score, r.n_csms), (12, 8.0, 2));
    assert_eq!(r.spot.evidence, Evidence::Identified);
    assert!(r.feature.is_some());
}

/// Ninety peptide pairs, each identified at charge 3 in three runs that are offset against
/// each other, and `n_linear` linear peptides in every run.
fn three_runs(
    n_linear: usize,
) -> (
    Library,
    Vec<Peak>,
    Vec<std::collections::BTreeMap<align::LinearKey, f64>>,
) {
    const OFFSET_S: [f64; 3] = [0.0, 40.0, -25.0];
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
    let peaks = lib
        .matches
        .iter()
        .enumerate()
        .map(|(i, m)| Peak {
            matched: i,
            ion: m.ion,
            run: m.run,
            rt: 700.0 + 55.0 * m.ion as f64 + OFFSET_S[m.run],
            shift: labelled::ChannelShift::NONE,
            time: None,
            component: None,
            area: 10.0,
        })
        .collect();
    let linear = OFFSET_S
        .iter()
        .map(|offset| {
            (0..n_linear)
                .map(|i| ((i as u64, 2u8), 600.0 + 60.0 * i as f64 + offset))
                .collect()
        })
        .collect();
    (lib, peaks, linear)
}

#[test]
fn the_time_scale_comes_from_the_linear_peptides_when_they_align_every_run() {
    let (lib, peaks, linear) = three_runs(80);
    let aligned = common_time_scale(&lib, &peaks, &linear, 3);
    assert_eq!(aligned.counts.aligned_runs, 3);
    assert_eq!(
        aligned.counts.xl_anchors, 0,
        "no cross-link anchor was needed"
    );
}

#[test]
fn the_time_scale_takes_the_cross_links_when_the_linear_peptides_are_too_few() {
    let (lib, peaks, linear) = three_runs(5);
    let aligned = common_time_scale(&lib, &peaks, &linear, 3);
    assert_eq!(aligned.counts.aligned_runs, 3);
    assert_eq!(aligned.counts.xl_anchors, 90);
    let (lib, _, linear) = three_runs(5);
    let none = common_time_scale(&lib, &[], &linear, 3);
    assert_eq!(
        none.counts.aligned_runs, 0,
        "nothing aligns runs that share too little"
    );
}

#[test]
fn match_between_runs_is_recommended_only_where_it_is_supported() {
    let label_free = Settings {
        mbr: false,
        ..settings()
    };
    let hint = mbr_off_hint(&label_free, true);
    assert!(hint.is_some_and(|h| h.contains("--mbr")), "{hint:?}");
    assert_eq!(mbr_off_hint(&label_free, false), None, "one run");
    assert_eq!(mbr_off_hint(&settings(), true), None, "--mbr is on");
    let labelled = Settings {
        mbr: false,
        family: Some(super::labelled::tests::family("BS3", "BS3-d4")),
        ..settings()
    };
    assert_eq!(
        mbr_off_hint(&labelled, true),
        None,
        "a labelled reagent family refuses --mbr"
    );
}
