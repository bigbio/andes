//! Tests of the cross-link quantification tables.

use quant::lfq::{FeatureQuant, LfqParams};

use super::super::groups::Support;
use super::super::library::{Ion, Pair, Side, Sites};
use super::super::{Evidence, Spot};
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

/// The label-free tables of `rows`.
fn tables<'a>(
    report_base: &'a Path,
    lib: &'a Library,
    groups: &'a [Group],
    rows: &'a [Row],
    runs: &'a [&'a str],
    settings: &'a Settings,
) -> Tables<'a> {
    Tables {
        report_base,
        lib,
        groups,
        rows,
        runs,
        settings,
        labelled: None,
    }
}

fn side(peptide: &str, site: usize) -> Side {
    Side {
        peptide: peptide.into(),
        bare: peptide.into(),
        site,
        site_kind: "K".into(),
    }
}

fn sites(a: usize) -> Sites {
    Sites {
        pair: 0,
        key: format!("DSS|AKAK@{a}|GKG@2"),
        sides: [side("AKAK", a), side("GKG", 2)],
        residue_pair: format!("P:{a} -- P:9"),
        protein_pair: "P -- P".into(),
        link: "intra",
        q: 0.004,
        protein_pair_q: None,
    }
}

/// One peptide pair at the charges 3 and 4 (ions 0 and 1) with the site assignments 0
/// (K2) and 1 (K4).
fn library() -> Library {
    let ion = |charge: u8| Ion {
        pair: 0,
        charge,
        mono_mz: 500.0,
        envelope: vec![0.4, 0.3, 0.2, 0.1],
        isotope_share: 0.95,
        channels: Vec::new(),
    };
    Library {
        pairs: vec![Pair {
            key: "DSS|AKAK|GKG".into(),
            linker: "DSS".into(),
        }],
        sites: vec![sites(2), sites(4)],
        ions: vec![ion(3), ion(4)],
        matches: Vec::new(),
    }
}

fn group(index: u32, support: &[usize], resolved: bool) -> Group {
    Group {
        pair: 0,
        index,
        time: Some(100.0),
        members: Vec::new(),
        peaks: Vec::new(),
        support: support
            .iter()
            .map(|&sites| Support {
                sites,
                runs: 1,
                decisive_runs: 1,
                score: 1.0,
                any_score: 1.0,
            })
            .collect(),
        resolved,
        scale: (None, Some(0)),
    }
}

fn row(group: usize, ion: usize, run: usize, evidence: Evidence, area: f64, q: Option<f64>) -> Row {
    Row {
        group,
        spot: Spot {
            ion,
            run,
            evidence,
            rt: 100.0,
            sd_s: 5.0,
            window_s: 40.0,
        },
        scan: 17,
        csm_score: 12.5,
        n_csms: 2,
        feature: Some(FeatureQuant {
            apex_rt: 101.0,
            rt_start: 95.0,
            rt_stop: 108.0,
            area,
            apex_intensity: 1e5,
            isotope_areas: vec![4.0, 3.0, 2.0, 1.0],
            cosine: 0.99,
            n_isotopes_found: 4,
            rt_delta_s: 1.0,
            n_scans: 30,
        }),
        shift_s: 0.0,
        channel: 0,
        decoy: None,
        score: Some(0.9),
        q,
        lost_to: None,
        apex_to_limit: None,
        apex_to_threshold: None,
    }
}

#[test]
fn a_residue_pair_is_the_sum_of_the_accepted_ions_of_its_resolved_group_per_run() {
    let lib = library();
    let groups = vec![
        group(1, &[0], true),
        group(2, &[0], false),
        group(3, &[1, 0], false),
    ];
    let rows = vec![
        row(0, 0, 0, Evidence::Identified, 100.0, Some(0.0)),
        row(0, 1, 0, Evidence::Identified, 50.0, Some(0.0)),
        row(0, 0, 1, Evidence::Transferred, 30.0, Some(0.01)),
        row(0, 1, 1, Evidence::Transferred, 999.0, Some(0.5)),
        row(1, 0, 0, Evidence::Identified, 7000.0, Some(0.0)),
        row(2, 0, 1, Evidence::Identified, 9000.0, Some(0.0)),
    ];
    let dir = tempfile::tempdir().expect("tempdir");
    let path = dir.path().join("out.xl.residue_pairs.quant.tsv");
    let pairs = residue_pairs(&lib, &groups, &values_of(&rows, None, &settings()), 2, 1);
    assert_eq!(
        pairs.len(),
        1,
        "the sites of the third group are resolved nowhere"
    );
    let long = residue_pair_rows(&pairs, &columns(&["a", "b"], &[]));
    assert_eq!(long.len(), 2, "one row per residue pair and run");
    assert_eq!((long[0].run.as_str(), long[0].quantity), ("a", Some(150.0)));
    assert_eq!(
        (
            long[0].n_values,
            long[0].n_identified,
            long[0].n_transferred
        ),
        (2, 2, 0)
    );
    assert_eq!((long[1].run.as_str(), long[1].quantity), ("b", Some(30.0)));
    assert_eq!(
        (
            long[1].n_values,
            long[1].n_identified,
            long[1].n_transferred
        ),
        (1, 0, 1)
    );
    assert_eq!(long[1].residue_pair_q, 0.004);
    write_matrix(&path, &pairs, &columns(&["a", "b"], &[])).expect("written");
    let text = std::fs::read_to_string(&path).expect("read");
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(
        lines[0],
        "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors\ta\tb"
    );
    assert_eq!(
        lines[1],
        "P:2 -- P:9\tP -- P\tintra\t0.004000\t2\t150.0\t30.0"
    );
    assert_eq!(lines.len(), 2);
}

#[test]
fn a_feature_row_carries_the_group_its_sites_and_the_measurement() {
    let lib = library();
    let groups = vec![group(1, &[0], true), group(2, &[1, 0], false)];
    let s = settings();
    let resolved = feature_row(
        &row(0, 1, 0, Evidence::Transferred, 30.0, Some(0.01)),
        &lib,
        &groups,
        true,
        "a",
        &s,
    );
    assert_eq!(resolved.run, "a");
    assert_eq!(resolved.precursor, "DSS|AKAK@2|GKG@2/4#1");
    assert_eq!(resolved.residue_pair, "P:2 -- P:9");
    assert_eq!(resolved.evidence, "transferred");
    assert!(resolved.accepted && resolved.site_resolved);
    assert_eq!(resolved.quantity, Some(30.0));
    assert_eq!(
        (resolved.alpha_peptide.as_str(), resolved.alpha_site),
        ("AKAK", 2)
    );
    assert_eq!((resolved.charge, resolved.n_isotopes), (4, 4));
    assert_eq!((resolved.elution_group, resolved.anchor_sd_s), (1, 5.0));
    assert_eq!(resolved.site_candidates, "P:2 -- P:9");
    let ambiguous = feature_row(
        &row(1, 0, 0, Evidence::Transferred, 30.0, Some(0.5)),
        &lib,
        &groups,
        true,
        "a",
        &s,
    );
    assert_eq!(ambiguous.precursor, "DSS|AKAK@4|GKG@2/3#2");
    assert!(!ambiguous.accepted && !ambiguous.site_resolved);
    assert_eq!(
        ambiguous.quantity,
        Some(30.0),
        "the value stays in the table"
    );
    assert_eq!(ambiguous.site_candidates, "P:4 -- P:9 | P:2 -- P:9");
}

#[test]
fn a_value_that_is_the_peak_of_another_group_is_not_a_quantity_of_its_residue_pair() {
    let lib = library();
    let groups = vec![group(1, &[0], true), group(2, &[1], true)];
    let mut lost = row(0, 0, 0, Evidence::Transferred, 500.0, Some(0.01));
    lost.lost_to = Some(1);
    let rows = vec![lost, row(1, 0, 0, Evidence::Identified, 70.0, Some(0.0))];
    let s = settings();
    let written = feature_row(&rows[0], &lib, &groups, true, "a", &s);
    assert!(!written.accepted);
    assert_eq!(
        written.claimed_by,
        Some(2),
        "the position of the group that has the peak"
    );
    assert_eq!(written.quantity, Some(500.0));
    assert_eq!(
        feature_row(&rows[1], &lib, &groups, true, "a", &s).claimed_by,
        None
    );
    let dir = tempfile::tempdir().expect("tempdir");
    let path = dir.path().join("out.xl.residue_pairs.quant.tsv");
    let pairs = residue_pairs(&lib, &groups, &values_of(&rows, None, &s), 1, 1);
    let long = residue_pair_rows(&pairs, &columns(&["a"], &[]));
    assert_eq!(
        (long[0].quantity, long[0].n_values),
        (None, 0),
        "a run without a value"
    );
    assert_eq!((long[1].quantity, long[1].n_identified), (Some(70.0), 1));
    write_matrix(&path, &pairs, &columns(&["a"], &[])).expect("written");
    let text = std::fs::read_to_string(&path).expect("read");
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[1], "P:2 -- P:9\tP -- P\tintra\t0.004000\t0\t");
    assert_eq!(lines[2], "P:4 -- P:9\tP -- P\tintra\t0.004000\t1\t70.0");
}

#[test]
fn the_precursor_key_names_the_group_only_when_the_pair_has_several() {
    let lib = library();
    let g = group(1, &[0], true);
    assert_eq!(precursor_key(&lib, &g, 3, false), "DSS|AKAK@2|GKG@2/3");
    assert_eq!(precursor_key(&lib, &g, 3, true), "DSS|AKAK@2|GKG@2/3#1");
    assert_eq!(elution_group_key(&lib, &g, false), "DSS|AKAK@2|GKG@2");
    assert_eq!(elution_group_key(&lib, &g, true), "DSS|AKAK@2|GKG@2#1");
    let groups = vec![group(1, &[0], true), group(2, &[1], true)];
    assert_eq!(groups_per_pair(&groups).get(&0), Some(&2));
}

fn inter_sites(a: usize, protein_pair: &str, q: Option<f64>) -> Sites {
    Sites {
        residue_pair: format!("P:{a} -- Q:9"),
        protein_pair: protein_pair.into(),
        link: "inter",
        protein_pair_q: q,
        ..sites(a)
    }
}

/// Sites 0 and 1 link P and Q (q 0.003), 2 links P and R, 3 is an intra-link of P, and 4
/// links P and S, whose protein pair is above `--xl-fdr`.
fn inter_library() -> Library {
    Library {
        sites: vec![
            inter_sites(2, "P -- Q", Some(0.003)),
            inter_sites(4, "P -- Q", Some(0.003)),
            inter_sites(2, "P -- R", Some(0.001)),
            sites(4),
            inter_sites(2, "P -- S", Some(0.02)),
        ],
        ..library()
    }
}

#[test]
fn a_group_counts_toward_a_protein_pair_only_when_all_the_sites_it_stands_for_link_it() {
    let lib = inter_library();
    let xl_fdr = settings().xl_fdr;
    let counts = |support: &[usize], resolved: bool| {
        counts_toward_protein_pair(&lib, &group(1, support, resolved), xl_fdr)
    };
    assert!(counts(&[0], true));
    assert!(
        counts(&[0, 3], true),
        "a resolved group stands for its first sites alone"
    );
    assert!(
        counts(&[0, 1], false),
        "site isomers of one protein pair count toward it"
    );
    assert!(
        !counts(&[0, 2], false),
        "candidates in two protein pairs count toward neither"
    );
    assert!(
        !counts(&[0, 3], false),
        "an intra-link candidate keeps the group out"
    );
    assert!(!counts(&[3], true), "an intra-link has no protein pair");
    assert!(!counts(&[4], true), "the protein pair is above --xl-fdr");
    assert!(
        counts_toward_protein_pair(&lib, &group(1, &[0], true), 0.003),
        "a protein pair at --xl-fdr counts"
    );
}

#[test]
fn a_feature_row_carries_its_elution_group_key_and_protein_pair_q_value() {
    let lib = inter_library();
    let groups = vec![group(1, &[0, 1], false), group(2, &[3], true)];
    let s = settings();
    let inter = feature_row(
        &row(0, 0, 0, Evidence::Identified, 30.0, Some(0.0)),
        &lib,
        &groups,
        true,
        "a",
        &s,
    );
    assert_eq!(inter.elution_group_key, "DSS|AKAK@2|GKG@2#1");
    assert_eq!(inter.protein_pair_q, Some(0.003));
    assert!(inter.protein_pair_member && !inter.site_resolved);
    let intra = feature_row(
        &row(1, 0, 0, Evidence::Identified, 30.0, Some(0.0)),
        &lib,
        &groups,
        true,
        "a",
        &s,
    );
    assert_eq!(intra.protein_pair_q, None);
    assert!(!intra.protein_pair_member);
}

#[test]
fn the_tables_are_named_after_the_report_without_a_pin_extension() {
    assert_eq!(
        sibling(Path::new("out/run.pin"), ".xl.features.parquet"),
        PathBuf::from("out/run.xl.features.parquet")
    );
    assert_eq!(
        sibling(Path::new("out/run.v2"), ".xl.features.parquet"),
        PathBuf::from("out/run.v2.xl.features.parquet")
    );
}

/// A run with nothing to quantify writes its tables with no rows over those of an earlier run
/// under the same name, and leaves no partial file.
#[test]
fn a_run_with_nothing_to_quantify_replaces_the_tables_of_an_earlier_one() {
    let lib = library();
    let groups = vec![group(1, &[0], true)];
    let rows = vec![row(0, 0, 0, Evidence::Identified, 100.0, Some(0.0))];
    let s = settings();
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("out.pin");
    let earlier = write(&tables(&base, &lib, &groups, &rows, &["a"], &s)).expect("written");
    assert_eq!(earlier.residue_pairs, 1);
    let empty = write(&tables(&base, &lib, &[], &[], &["a"], &s)).expect("written");
    assert_eq!(empty.residue_pairs, 0);
    let rows_in = |name: &str| -> usize {
        let path = sibling(&base, name);
        let table = if name.ends_with("features.parquet") {
            output::crosslinks::features::read_xl_features(&path)
        } else {
            output::crosslinks::residue_pairs::read_xl_residue_pair_quant(&path)
        };
        table
            .expect("read")
            .batches
            .iter()
            .map(|b| b.num_rows())
            .sum()
    };
    assert_eq!(rows_in(".xl.features.parquet"), 0);
    assert_eq!(rows_in(".xl.residue_pairs.quant.parquet"), 0);
    let matrix =
        std::fs::read_to_string(sibling(&base, ".xl.residue_pairs.quant.tsv")).expect("read");
    assert_eq!(
        matrix,
        "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors\ta\n"
    );
    let partial = std::fs::read_dir(dir.path())
        .expect("list")
        .flatten()
        .filter(|e| e.file_name().to_string_lossy().ends_with(".partial"))
        .count();
    assert_eq!(partial, 0);
}

/// A label-free run writes the feature table 1.3 and the residue-pair table 1.1 with the
/// values of the earlier versions, every channel column and `label` null, no channel
/// metadata, and the same residue-pair matrix.
#[test]
fn a_label_free_run_writes_the_channel_columns_null_and_the_values_unchanged() {
    use arrow::array::{Array, Float64Array, StringArray, UInt32Array};
    use arrow::record_batch::RecordBatch;

    fn col<'a, T: 'static>(b: &'a RecordBatch, name: &str) -> &'a T {
        b.column_by_name(name)
            .and_then(|c| c.as_any().downcast_ref::<T>())
            .unwrap_or_else(|| panic!("column {name}"))
    }

    let lib = library();
    let groups = vec![group(1, &[0], true)];
    let rows = vec![
        row(0, 1, 1, Evidence::Transferred, 30.0, Some(0.01)),
        row(0, 0, 0, Evidence::Identified, 100.0, Some(0.0)),
        row(0, 1, 0, Evidence::Identified, 50.0, Some(0.0)),
    ];
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("out.pin");
    let s = settings();
    let written = write(&tables(&base, &lib, &groups, &rows, &["a", "b"], &s)).expect("written");
    assert_eq!(written.residue_pairs, 1);

    let features =
        output::crosslinks::features::read_xl_features(&written.features).expect("read features");
    assert_eq!(
        features
            .meta
            .get("andes.xl_features.schema")
            .map(String::as_str),
        Some("1.3")
    );
    assert!(!features
        .meta
        .keys()
        .any(|k| k.starts_with("andes.xl_features.") && k != "andes.xl_features.schema"));
    let b = &features.batches[0];
    assert_eq!(b.num_rows(), 3);
    let precursor = col::<StringArray>(b, "precursor");
    let run = col::<StringArray>(b, "run");
    let quantity = col::<Float64Array>(b, "quantity");
    let order: Vec<(&str, &str, f64)> = (0..3)
        .map(|i| (precursor.value(i), run.value(i), quantity.value(i)))
        .collect();
    assert_eq!(
        order,
        vec![
            ("DSS|AKAK@2|GKG@2/3", "a", 100.0),
            ("DSS|AKAK@2|GKG@2/4", "a", 50.0),
            ("DSS|AKAK@2|GKG@2/4", "b", 30.0),
        ]
    );
    assert_eq!(col::<Float64Array>(b, "quant_q").value(2), 0.01);
    assert_eq!(col::<UInt32Array>(b, "n_csms").value(0), 2);
    assert_eq!(col::<UInt32Array>(b, "channel").null_count(), 3);
    for name in ["label", "channel_status", "rt_shift_level"] {
        assert_eq!(col::<StringArray>(b, name).null_count(), 3, "{name}");
    }
    for name in [
        "channel_q",
        "quantity_se",
        "log2_ratio",
        "log2_ratio_se",
        "rt_shift_s",
    ] {
        assert_eq!(col::<Float64Array>(b, name).null_count(), 3, "{name}");
    }

    let pairs = output::crosslinks::residue_pairs::read_xl_residue_pair_quant(&sibling(
        &base,
        ".xl.residue_pairs.quant.parquet",
    ))
    .expect("read residue pairs");
    assert_eq!(
        pairs
            .meta
            .get("andes.xl_residue_pair_quant.schema")
            .map(String::as_str),
        Some("1.1")
    );
    let b = &pairs.batches[0];
    assert_eq!(b.num_rows(), 2, "one row per residue pair and run");
    assert_eq!(col::<StringArray>(b, "label").null_count(), 2);
    let quantity = col::<Float64Array>(b, "quantity");
    assert_eq!((quantity.value(0), quantity.value(1)), (150.0, 30.0));

    let matrix =
        std::fs::read_to_string(sibling(&base, ".xl.residue_pairs.quant.tsv")).expect("read");
    assert_eq!(
        matrix,
        "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors\ta\tb\n\
         P:2 -- P:9\tP -- P\tintra\t0.004000\t2\t150.0\t30.0\n"
    );
}

/// The joint fit of a row whose channels hold `amplitudes`, at a quantity of ten times the
/// amplitude.
fn group_fit(amplitudes: &[f64]) -> quant::label::GroupFit {
    let n = amplitudes.len();
    quant::label::GroupFit {
        t0: 100.0,
        w: 4.0,
        llr: 100.0,
        rt_z: 0.0,
        n_points: 20,
        channels: amplitudes
            .iter()
            .map(|&a| quant::label::ChannelFit {
                amplitude: a,
                amplitude_se: 0.1 * a,
                quantity: 10.0 * a,
                quantity_se: a,
                llr: 50.0,
                envelope_cos: 0.99,
                coherence: 0.9,
                m1_ratio: 0.0,
                mass_err_ppm: Some(1.0),
                apex_offset: 0.0,
                trace_quantity: 10.0 * a,
            })
            .collect(),
        amplitude_cov: vec![0.0; n * n],
    }
}

/// A labelled run: ion 0 of `library` in the channels of `family`, identified in run `a` in
/// both channels (matches 0 and 1) and in run `b` in the first (match 2).
#[test]
fn a_labelled_run_writes_a_row_per_channel_and_the_channels_of_each_residue_pair() {
    use super::super::labelled::tests::{family, feature_at};
    use super::super::labelled::{ChannelId, ChannelShift, ShiftLevel, Shifts};
    use super::super::library::{ChannelIon, Match};
    use arrow::array::{Array, BooleanArray, Float64Array, Int32Array, StringArray, UInt32Array};
    use arrow::record_batch::RecordBatch;
    use quant::label::ChannelEnvelope;

    fn col<'a, T: 'static>(b: &'a RecordBatch, name: &str) -> &'a T {
        b.column_by_name(name)
            .and_then(|c| c.as_any().downcast_ref::<T>())
            .unwrap_or_else(|| panic!("column {name}"))
    }

    let f = family("BS3", "BS3-d4");
    let mut lib = library();
    lib.pairs[0].linker = f.name.clone();
    let model = ChannelEnvelope::spanning(&[0.5, 0.3, 0.2], 0, 1.0, 0, 1.0);
    lib.ions[0].channels = vec![
        ChannelIon {
            mono_mz: 500.0,
            envelope: vec![0.4, 0.3, 0.2, 0.1],
            isotope_share: 0.95,
            model,
        },
        ChannelIon {
            mono_mz: 501.0,
            envelope: vec![0.3, 0.3, 0.2, 0.1, 0.1],
            isotope_share: 0.9,
            model,
        },
    ];
    let at = |run: usize, channel: usize, scan: i32, rt: f64| Match {
        ion: 0,
        sites: 0,
        run,
        rt,
        scan,
        score: 3.0 + scan as f64,
        site_margin: f64::INFINITY,
        channel,
    };
    lib.matches = vec![at(0, 0, 11, 100.0), at(0, 1, 12, 97.0), at(1, 0, 21, 100.0)];
    let groups = vec![group(1, &[0], true)];
    let mut heavy_anchor = row(0, 0, 0, Evidence::Identified, 100.0, Some(0.0));
    heavy_anchor.spot.rt = 97.0;
    heavy_anchor.shift_s = -2.5;
    heavy_anchor.channel = 1;
    let rows = vec![
        row(0, 0, 1, Evidence::Identified, 100.0, Some(0.0)),
        heavy_anchor,
    ];
    let id = |best: usize| Some(ChannelId { best, n_csms: 1 });
    let shift = |shift_s: f64, level: ShiftLevel| vec![None, Some(ChannelShift { shift_s, level })];
    let fits = vec![
        RowFit {
            fit: Some(group_fit(&[40.0, 30.0])),
            ids: vec![id(2), None],
            shifts: shift(-14.5, ShiftLevel::Pooled),
        },
        RowFit {
            fit: Some(group_fit(&[40.0, 20.0])),
            ids: vec![id(0), id(1)],
            shifts: shift(-2.5, ShiftLevel::Ion),
        },
    ];
    let matched = Matched {
        spots: Vec::new(),
        features: lib
            .matches
            .iter()
            .map(|m| (Some(feature_at(m.rt + 1.0)), None))
            .collect(),
        apex_to_limit: vec![Some(5.0), Some(6.0), Some(7.0)],
        apex_to_threshold: vec![Some(2.5), Some(3.5), None],
        linear: Vec::new(),
        scales: Vec::new(),
        shifts: vec![
            Some(Shifts {
                shift_s: vec![0.0, -2.854],
                level: vec![ShiftLevel::None, ShiftLevel::Run],
                pairs: vec![0, 25],
                pooled: vec![0, 30],
                ..Shifts::none(2)
            }),
            Some(Shifts {
                shift_s: vec![0.0, -14.5],
                level: vec![ShiftLevel::None, ShiftLevel::Pooled],
                pairs: vec![0, 4],
                pooled: vec![0, 30],
                ..Shifts::none(2)
            }),
        ],
    };
    let mut s = settings();
    s.mbr = false;
    s.family = Some(f.clone());
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("out.pin");
    let written = write(&Tables {
        labelled: Some((&fits, &matched)),
        ..tables(&base, &lib, &groups, &rows, &["a", "b"], &s)
    })
    .expect("written");
    assert_eq!(written.residue_pairs, 1);

    let features =
        output::crosslinks::features::read_xl_features(&written.features).expect("read features");
    let meta = |key: &str| features.meta.get(key).cloned().unwrap_or_default();
    assert_eq!(meta("andes.xl_features.channels"), "1: DSS\n2: DSS-d4");
    assert_eq!(
        meta("andes.xl_features.channel_shifts"),
        "a\tDSS-d4\t-2.854\t25\trun\nb\tDSS-d4\t-14.500\t30\tpooled",
        "a pooled shift counts the links of every run"
    );
    assert_eq!(
        meta("andes.xl_features.enrichment"),
        "2H: 0.99\n13C/15N: 0.99"
    );
    let b = &features.batches[0];
    assert_eq!(b.num_rows(), 4, "two channel rows per precursor and run");
    let run = col::<StringArray>(b, "run");
    let channel = col::<UInt32Array>(b, "channel");
    let label = col::<StringArray>(b, "label");
    let order: Vec<(&str, u32, &str)> = (0..4)
        .map(|i| (run.value(i), channel.value(i), label.value(i)))
        .collect();
    assert_eq!(
        order,
        vec![
            ("a", 1, "DSS"),
            ("a", 2, "DSS-d4"),
            ("b", 1, "DSS"),
            ("b", 2, "DSS-d4")
        ]
    );
    for i in 0..4 {
        assert_eq!(col::<StringArray>(b, "crosslinker").value(i), f.name);
        assert_eq!(col::<StringArray>(b, "evidence").value(i), "identified");
        assert_eq!(col::<Float64Array>(b, "quant_q").value(i), 0.0);
        assert!(col::<Float64Array>(b, "channel_q").is_null(i));
    }
    let status = col::<StringArray>(b, "channel_status");
    let quantity = col::<Float64Array>(b, "quantity");
    let accepted = col::<BooleanArray>(b, "accepted");
    let ratio = col::<Float64Array>(b, "log2_ratio");
    assert_eq!(
        (status.value(0), status.value(1)),
        ("identified", "identified")
    );
    assert_eq!((quantity.value(0), quantity.value(1)), (400.0, 200.0));
    assert_eq!(col::<Float64Array>(b, "quantity_se").value(1), 20.0);
    assert!(ratio.is_null(0));
    assert_eq!(ratio.value(1), -1.0);
    assert!(col::<Float64Array>(b, "log2_ratio_se").value(1) > 0.0);
    assert!(accepted.value(0) && accepted.value(1));
    assert_eq!(col::<Float64Array>(b, "mono_mz").value(1), 501.0);
    assert_eq!(col::<UInt32Array>(b, "n_isotopes").value(1), 5);
    assert_eq!(col::<Int32Array>(b, "scan").value(1), 12);
    assert_eq!(col::<Float64Array>(b, "csm_score").value(1), 15.0);
    assert_eq!(col::<Float64Array>(b, "apex_rt_s").value(1), 98.0);
    assert_eq!(col::<Float64Array>(b, "apex_to_limit").value(1), 6.0);
    assert_eq!(col::<Float64Array>(b, "apex_to_threshold").value(1), 3.5);
    assert_eq!(col::<Int32Array>(b, "scan").value(2), 21);
    assert!(status.is_null(3) && quantity.is_null(3) && ratio.is_null(3));
    assert!(!accepted.value(3));
    assert_eq!(col::<Int32Array>(b, "scan").value(3), 0);
    assert_eq!(col::<UInt32Array>(b, "n_csms").value(3), 0);
    for name in ["csm_score", "apex_rt_s", "cosine", "apex_to_limit"] {
        assert!(col::<Float64Array>(b, name).is_null(3), "{name}");
    }
    let anchor = col::<Float64Array>(b, "anchor_rt_s");
    assert_eq!(
        (0..4).map(|i| anchor.value(i)).collect::<Vec<_>>(),
        vec![99.5, 99.5, 100.0, 100.0],
        "a heavy anchor is put on the first channel's time"
    );
    let shift_s = col::<Float64Array>(b, "rt_shift_s");
    let shift_level = col::<StringArray>(b, "rt_shift_level");
    assert_eq!((shift_s.value(1), shift_level.value(1)), (-2.5, "ion"));
    assert_eq!((shift_s.value(3), shift_level.value(3)), (-14.5, "pooled"));
    for i in [0, 2] {
        assert!(shift_s.is_null(i) && shift_level.is_null(i), "channel 1");
    }

    let pairs = output::crosslinks::residue_pairs::read_xl_residue_pair_quant(&sibling(
        &base,
        ".xl.residue_pairs.quant.parquet",
    ))
    .expect("read residue pairs");
    let b = &pairs.batches[0];
    assert_eq!(b.num_rows(), 4, "one row per residue pair, run and label");
    let run = col::<StringArray>(b, "run");
    let label = col::<StringArray>(b, "label");
    let quantity = col::<Float64Array>(b, "quantity");
    let long: Vec<(&str, &str, Option<f64>)> = (0..4)
        .map(|i| {
            (
                run.value(i),
                label.value(i),
                (!quantity.is_null(i)).then(|| quantity.value(i)),
            )
        })
        .collect();
    assert_eq!(
        long,
        vec![
            ("a", "DSS", Some(400.0)),
            ("a", "DSS-d4", Some(200.0)),
            ("b", "DSS", Some(400.0)),
            ("b", "DSS-d4", None)
        ]
    );
    let matrix =
        std::fs::read_to_string(sibling(&base, ".xl.residue_pairs.quant.tsv")).expect("read");
    assert_eq!(
        matrix,
        "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors\ta:DSS\ta:DSS-d4\tb:DSS\t\
         b:DSS-d4\nP:2 -- P:9\tP -- P\tintra\t0.004000\t1\t400.0\t200.0\t400.0\t\n"
    );
}
