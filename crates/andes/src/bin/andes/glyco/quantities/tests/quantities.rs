//! Tests of glycopeptide quantification.

use super::mbr::{
    build_transfers, fit_rt_map, keep_confident_donors, Alignment, MBR_MIN_ANCHORS,
    MBR_MIN_WINDOW_S,
};
use super::measure::{extracted_envelope, measure_identified};
use super::tables::{composition_label, output_path, write_rollup_tables};
use glyco::glycan::db::GlycanComp;

use super::*;

#[test]
fn the_extracted_envelope_starts_at_the_monoisotopic_peak() {
    let full = Formula::averagine(3000.0).envelope(ENVELOPE_ISOTOPES);
    let env = extracted_envelope(&full);
    assert!((env[1] / env[0] - full[1] / full[0]).abs() < 1e-9);
    assert!((env.iter().sum::<f64>() - 1.0).abs() < 1e-9);
    assert!(env.len() <= MAX_ISOTOPES && env.len() >= MIN_ISOTOPES);
}

#[test]
fn an_empty_envelope_is_a_single_isotope() {
    assert_eq!(extracted_envelope(&[]), vec![1.0]);
}

#[test]
fn a_large_glycopeptide_extracts_more_isotopes_than_a_peptide() {
    let peptide = Formula::peptide(b"PEPTIDEK".iter().map(|&r| (r, 0.0)));
    let mut glyco = Formula::peptide(b"IGNTTNA".iter().map(|&r| (r, 0.0)));
    glyco.add(Formula::glycan(8, 2, 0, 0, 0));
    let a = extracted_envelope(&peptide.envelope(ENVELOPE_ISOTOPES));
    let b = extracted_envelope(&glyco.envelope(ENVELOPE_ISOTOPES));
    assert!(b.len() >= a.len(), "{} vs {}", a.len(), b.len());
    assert!(b.len() > 4, "a 2 kDa glycopeptide needs more than 4: {b:?}");
}

#[test]
fn composition_labels_match_the_pin_tag() {
    let comp = GlycanComp::from_tree_str("(N(N(H(H(H(H))(H)(H))(H(H)))))").unwrap();
    assert_eq!(
        composition_label(&comp),
        format!(
            "HexNAc{}Hex{}Fuc{}NeuAc{}NeuGc{}",
            comp.hexnac, comp.hex, comp.fuc, comp.neuac, comp.neugc
        )
    );
}

#[test]
fn output_paths_sit_beside_the_pin() {
    let p = output_path(Path::new("/d/run.glyco.pin"), "quant");
    assert_eq!(p, PathBuf::from("/d/run.glyco.quant.tsv"));
}

pub(super) fn settings() -> Settings {
    Settings {
        params: LfqParams::default(),
        psm_fdr: 0.01,
        transfer_fdr: 0.05,
        core: GlycanCore::NGlycan,
        mbr: false,
        match_train: None,
    }
}

pub(super) fn target(mono_mz: f64, charge: u8, anchor_rt: f64) -> Target {
    let mut f = Formula::peptide(b"IGNTTNA".iter().map(|&r| (r, 0.0)));
    f.add(Formula::glycan(8, 2, 0, 0, 0));
    Target {
        run_idx: 0,
        run: "r1".into(),
        spec_id: "scan=1_glyco_1_1".into(),
        scan: 1,
        evidence: Evidence::Identified,
        id_q: Some(0.001),
        id_score: 1.0,
        window_s: 60.0,
        peptide: "K.IGNTTNA.-".into(),
        glycan: "HexNAc2Hex8Fuc0NeuAc0NeuGc0".into(),
        topology: "(N(N(H(H(H(H))(H)(H))(H(H)))))".into(),
        site: "N3".into(),
        proteins: "P1".into(),
        charge,
        isotope_offset: 0,
        mono_mz,
        theo_mz: mono_mz,
        ppm: 0.0,
        anchor_rt,
        faims_cv: None,
        envelope: extracted_envelope(&f.envelope(ENVELOPE_ISOTOPES)),
        search_s: 0.0,
        donor: None,
        identity_decoy: false,
    }
}

fn synthetic_run(t: &Target) -> quant::ms1::Ms1RunIndex {
    let z = t.charge as f64;
    let scans = (0..200)
        .map(|i| {
            let rt = i as f64;
            let g = (-0.5 * ((rt - 100.0) / 4.0).powi(2)).exp();
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for (k, e) in t.envelope.iter().enumerate() {
                let inten = (1e6 * e * g) as f32;
                if inten > 1.0 {
                    peaks.push((t.mono_mz + k as f64 * ISOTOPE / z, inten));
                }
            }
            peaks.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            model::scan::Ms1Scan {
                rt,
                peaks,
                ..model::scan::Ms1Scan::default()
            }
        })
        .collect();
    quant::ms1::Ms1RunIndex::new(scans)
}

#[test]
fn measures_a_synthetic_glycopeptide_envelope() {
    let t = target(800.0, 2, 97.0);
    let index = synthetic_run(&t);
    let m = measure_identified(&index, &t, &LfqParams::default());
    let f = m.feature.as_ref().expect("feature");
    assert!((f.apex_rt - 100.0).abs() <= 1.0, "{f:?}");
    assert!(f.cosine > 0.99, "{f:?}");
    assert!(f.n_isotopes_found >= MIN_ISOTOPES as u32, "{f:?}");
    let expected = 1e6 * 4.0 * (2.0 * std::f64::consts::PI).sqrt();
    assert!((f.area / expected - 1.0).abs() < 0.03, "{f:?}");
    assert!(m.decoy.is_none(), "{:?}", m.decoy);
}

fn synthetic_run_mono_only(t: &Target) -> quant::ms1::Ms1RunIndex {
    let scans = (0..200)
        .map(|i| {
            let rt = i as f64;
            let g = (-0.5 * ((rt - 100.0) / 4.0).powi(2)).exp();
            let inten = (1e6 * t.envelope[0] * g) as f32;
            let peaks = if inten > 1.0 {
                vec![(t.mono_mz, inten)]
            } else {
                Vec::new()
            };
            model::scan::Ms1Scan {
                rt,
                peaks,
                ..model::scan::Ms1Scan::default()
            }
        })
        .collect();
    quant::ms1::Ms1RunIndex::new(scans)
}

#[test]
fn mono_intensity_survives_dropped_isotope_traces() {
    let t = target(800.0, 2, 97.0);
    let full = measure_identified(&synthetic_run(&t), &t, &LfqParams::default());
    let mono_only = measure_identified(&synthetic_run_mono_only(&t), &t, &LfqParams::default());
    let a = full.feature.as_ref().expect("full feature").area;
    let b = mono_only.feature.as_ref().expect("mono-only feature").area;
    assert!((a / b - 1.0).abs() < 0.03, "{a} vs {b}");
    let f = mono_only.feature.as_ref().unwrap();
    let expected = f.isotope_areas[0] / t.envelope[0];
    assert!((f.area / expected - 1.0).abs() < 1e-12, "{f:?}");
}

fn feature(area: f64, cosine: f32) -> FeatureQuant {
    FeatureQuant {
        apex_rt: 100.0,
        rt_start: 90.0,
        rt_stop: 110.0,
        area,
        apex_intensity: 1e6,
        isotope_areas: vec![area],
        cosine,
        n_isotopes_found: 4,
        rt_delta_s: 3.0,
        n_scans: 21,
    }
}

fn row(t: Target, area: f64, score: f32, q: f64) -> FeatureRow {
    FeatureRow {
        target: t,
        feature: Some(feature(area, 0.99)),
        decoy: None,
        score: Some(score),
        q: Some(q),
        match_score: None,
        decoy_match: None,
    }
}

#[test]
fn a_transfer_below_the_least_envelope_cosine_is_not_accepted() {
    let settings = settings();
    let mut transfer = target(800.0, 2, 100.0);
    transfer.evidence = Evidence::Transferred;
    let measured = |cosine: f32| Measurement {
        feature: Some(feature(100.0, cosine)),
        decoy: None,
        match_score: Some(0.9),
        decoy_match: Some(0.1),
    };
    let mut quantified = vec![measured(0.99); 40];
    quantified.push(measured(settings.params.min_cosine - 0.1));
    let mut rows = feature_rows(vec![transfer; 41], quantified, &settings);
    assign_qvalues(&mut rows, &settings);
    assert!(rows[..40].iter().all(|r| accepted(r, &settings)));
    assert!(!accepted(&rows[40], &settings), "{:?}", rows[40].score);
}

fn read(path: &Path) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

#[test]
fn the_rollup_dedupes_scans_sums_charges_and_drops_rejected_features() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("run.glyco.pin");
    let mut a = row(target(800.0, 2, 97.0), 100.0, 0.9, 0.001);
    a.target.scan = 1;
    let mut b = row(target(800.0, 2, 97.0), 100.0, 0.5, 0.001);
    b.target.scan = 2;
    let mut c = row(target(800.0, 3, 97.0), 50.0, 0.8, 0.002);
    c.target.scan = 3;
    c.target.charge = 3;
    let mut rejected = row(target(800.0, 2, 97.0), 999.0, 0.99, 0.5);
    rejected.target.evidence = Evidence::Transferred;
    rejected.target.scan = 0;
    let rows = vec![a, b, c, rejected];
    let kept = write_rollup_tables(&pin, &rows, &["r1"], &settings()).unwrap();
    assert_eq!(kept.glycopeptides, 1);
    assert_eq!(kept.sites, 1);

    let q = read(&dir.path().join("run.glyco.quant.tsv"));
    assert_eq!(q.len(), 2);
    assert_eq!(
        q[0],
        vec![
            "Run",
            "Peptide",
            "Glycosite",
            "Glycan",
            "Proteins",
            "Charges",
            "NScans",
            "NTransferred",
            "BestCosine",
            "BestQValue",
            "Area"
        ]
    );
    let r = &q[1];
    assert_eq!(r[0], "r1");
    assert_eq!(r[1], "K.IGNTTNA.-");
    assert_eq!(r[5], "2;3");
    assert_eq!(r[6], "2");
    assert_eq!(r[7], "0", "an identified-only row has no transfers");
    assert!((r[10].parse::<f64>().unwrap() - 150.0).abs() < 1e-6);

    let s = read(&dir.path().join("run.glyco.site.tsv"));
    assert_eq!(s.len(), 2);
    assert!((s[1][7].parse::<f64>().unwrap() - 1.0).abs() < 1e-9);

    let p = read(&dir.path().join("run.glyco.protein.tsv"));
    assert_eq!(p.len(), 2);
    assert!((p[1][3].parse::<f64>().unwrap() - 150.0).abs() < 1e-6);
    assert!((p[1][4].parse::<f64>().unwrap() - 150.0).abs() < 1e-6);
}

#[test]
fn an_identified_feature_is_not_vetoed_by_its_decoy_q() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("run.glyco.pin");
    let identified = row(target(800.0, 2, 97.0), 100.0, 0.9, 0.5);
    let mut transfer = row(target(800.0, 2, 98.0), 50.0, 0.9, 0.5);
    transfer.target.evidence = Evidence::Transferred;
    transfer.target.scan = 0;
    transfer.target.spec_id = "donor_mbr_1".into();
    let kept = write_rollup_tables(&pin, &[identified, transfer], &["r1"], &settings()).unwrap();
    assert_eq!(kept.glycopeptides, 1);

    let q = read(&dir.path().join("run.glyco.quant.tsv"));
    let r = &q[1];
    assert_eq!(r[7], "0", "the transfer is q-gated out: {r:?}");
    assert!((r[10].parse::<f64>().unwrap() - 100.0).abs() < 1e-6);
}

#[test]
fn the_matrices_pivot_runs_and_leave_missing_cells_empty() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("run.glyco.pin");
    let mut a = row(target(800.0, 2, 97.0), 100.0, 0.9, 0.001);
    a.target.run = "r1".into();
    let mut b = row(target(800.0, 2, 97.0), 40.0, 0.9, 0.001);
    b.target.run = "r2".into();
    let mut other = row(target(800.0, 2, 97.0), 7.0, 0.9, 0.001);
    other.target.run = "r2".into();
    other.target.glycan = "HexNAc3Hex4Fuc0NeuAc0NeuGc0".into();
    let kept = write_rollup_tables(&pin, &[a, b, other], &["r1", "r2"], &settings()).unwrap();
    assert_eq!((kept.glycopeptides, kept.sites), (3, 2));

    let m = read(&dir.path().join("run.glyco.matrix.tsv"));
    assert_eq!(
        m[0],
        vec![
            "Peptide",
            "Glycosite",
            "Glycan",
            "Proteins",
            "NRuns",
            "r1",
            "r2"
        ]
    );
    assert_eq!(m[1][2], "HexNAc2Hex8Fuc0NeuAc0NeuGc0");
    assert_eq!(m[1][4], "2");
    assert!((m[1][5].parse::<f64>().unwrap() - 100.0).abs() < 1e-6);
    assert!((m[1][6].parse::<f64>().unwrap() - 40.0).abs() < 1e-6);
    assert_eq!(m[2][2], "HexNAc3Hex4Fuc0NeuAc0NeuGc0");
    assert_eq!(m[2][4], "1");
    assert_eq!(m[2][5], "", "r1 did not quantify this glycoform: {m:?}");
    assert!((m[2][6].parse::<f64>().unwrap() - 7.0).abs() < 1e-6);

    let p = read(&dir.path().join("run.glyco.protein_matrix.tsv"));
    assert_eq!(
        p[0],
        vec![
            "Protein",
            "r1_SummedArea",
            "r1_Top3",
            "r2_SummedArea",
            "r2_Top3"
        ]
    );
    assert_eq!(p[1][0], "P1");
    assert!((p[1][1].parse::<f64>().unwrap() - 100.0).abs() < 1e-6);
    assert!((p[1][3].parse::<f64>().unwrap() - 47.0).abs() < 1e-6);
    assert!((p[1][4].parse::<f64>().unwrap() - 47.0).abs() < 1e-6);
}

#[test]
fn the_rt_map_recovers_a_linear_shift() {
    let pairs: Vec<(f64, f64)> = (0..100)
        .map(|i| {
            let x = i as f64 * 3.0;
            (x, 4.0 + 1.1 * x)
        })
        .collect();
    let map = fit_rt_map(&pairs).expect("map");
    assert!(map.sigma_s < 1e-9, "{map:?}");
    for x in [0.0, 123.0, 297.0] {
        let want = 4.0 + 1.1 * x;
        assert!((map.forward(x) - want).abs() < 1e-6, "{x}: {map:?}");
    }
    let rt_ref = map.forward(123.0);
    assert!((map.inverse(rt_ref).unwrap() - 123.0).abs() < 1e-6);
}

#[test]
fn the_rt_map_follows_a_non_linear_warp() {
    let pairs: Vec<(f64, f64)> = (0..900)
        .map(|i| {
            let x = i as f64 * 4.0;
            let phase = x / 3600.0 * std::f64::consts::PI;
            (x, x + 40.0 * (phase).sin())
        })
        .collect();
    let map = fit_rt_map(&pairs).expect("map");
    assert!(map.sigma_s < 10.0, "{map:?}");
    for x in [400.0, 1800.0, 3200.0] {
        let want = x + 40.0 * (x / 3600.0 * std::f64::consts::PI).sin();
        assert!(
            (map.forward(x) - want).abs() < 5.0,
            "{x}: {} vs {want}",
            map.forward(x)
        );
        assert!((map.inverse(want).unwrap() - x).abs() < 5.0, "{x}");
    }
}

#[test]
fn the_rt_map_drops_gross_outliers() {
    let mut pairs: Vec<(f64, f64)> = (0..900)
        .map(|i| {
            let x = i as f64 * 3.0;
            (x, 4.0 + 1.1 * x)
        })
        .collect();
    for i in (0..900).step_by(180) {
        pairs[i].1 += 1000.0;
    }
    let map = fit_rt_map(&pairs).expect("map");
    for x in [100.0, 1400.0, 2600.0] {
        assert!(
            (map.forward(x) - (4.0 + 1.1 * x)).abs() < 1.0,
            "{x}: {map:?}"
        );
    }
    assert!(map.sigma_s < 0.5, "{map:?}");
}

fn identified_row(
    key: usize,
    run_idx: usize,
    run: &str,
    apex_rt: f64,
    q: f64,
    score: f32,
) -> FeatureRow {
    let mut t = target(800.0, 2, apex_rt);
    t.run_idx = run_idx;
    t.run = run.to_string();
    t.peptide = format!("K.PEPTIDE{key}K.-");
    t.spec_id = format!("{run}_scan{key}");
    let mut f = feature(100.0, 0.99);
    f.apex_rt = apex_rt;
    FeatureRow {
        target: t,
        feature: Some(f),
        decoy: None,
        score: Some(score),
        q: Some(q),
        match_score: None,
        decoy_match: None,
    }
}

#[test]
fn transfers_fill_the_runs_that_missed_the_glycopeptide() {
    let n = MBR_MIN_ANCHORS + 10;
    let mut rows = Vec::new();
    for k in 0..n {
        let rt = 100.0 + 2.0 * k as f64;
        rows.push(identified_row(k, 0, "r1", rt, 0.01, 10.0));
        rows.push(identified_row(k, 1, "r2", 0.8 * rt + 50.0, 0.01, 10.0));
    }
    rows.push(identified_row(n, 0, "r1", 500.0, 0.01, 20.0));
    rows.push(identified_row(n + 1, 0, "r1", 520.0, 0.01, 20.0));
    let mut rejected = identified_row(n + 1, 1, "r2", 466.0, 0.5, 20.0);
    rejected.score = None;
    rows.push(rejected);

    let settings = settings();
    let alignment = Alignment::build(&rows, &["r1", "r2"], &settings);
    let (transfers, counts) = build_transfers(&rows, &["r1", "r2"], &settings, &alignment);
    assert_eq!(counts.maps, 2, "both runs have an RT map");
    assert_eq!(counts.anchors, n);
    assert_eq!(counts.candidates, 1);
    let t = &transfers[0];
    assert_eq!(t.run_idx, 1);
    assert_eq!(t.evidence, Evidence::Transferred);
    assert_eq!(t.scan, 0);
    assert!(t.spec_id.ends_with("_mbr_r2"), "{}", t.spec_id);
    let expected = 0.8 * 500.0 + 50.0;
    assert!(
        (t.anchor_rt - expected).abs() < 1e-6,
        "{} vs {expected}",
        t.anchor_rt
    );
    assert!(
        (t.window_s - MBR_MIN_WINDOW_S).abs() < 1e-9,
        "{:?}",
        t.window_s
    );
}

#[test]
fn too_few_shared_glycopeptides_mean_no_map_and_no_transfers() {
    let n = MBR_MIN_ANCHORS - 1;
    let mut rows = Vec::new();
    for k in 0..n {
        let rt = 100.0 + 2.0 * k as f64;
        rows.push(identified_row(k, 0, "r1", rt, 0.01, 10.0));
        rows.push(identified_row(k, 1, "r2", rt + 10.0, 0.01, 10.0));
    }
    rows.push(identified_row(999, 0, "r1", 500.0, 0.01, 20.0));
    let settings = settings();
    let alignment = Alignment::build(&rows, &["r1", "r2"], &settings);
    let (transfers, counts) = build_transfers(&rows, &["r1", "r2"], &settings, &alignment);
    assert_eq!(counts.maps, 1, "only the reference run is mapped");
    assert_eq!(counts.candidates, 0);
    assert!(transfers.is_empty(), "{transfers:?}");
}

#[test]
fn a_transferred_row_is_counted_and_not_given_a_scan_number() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("run.glyco.pin");
    let mut a = row(target(800.0, 2, 97.0), 100.0, 0.9, 0.001);
    a.target.run = "r1".into();
    a.target.scan = 7;
    let mut b = row(target(800.0, 2, 97.0), 40.0, 0.9, 0.001);
    b.target.run = "r2".into();
    b.target.scan = 0;
    b.target.evidence = Evidence::Transferred;
    b.target.spec_id = "r1_scan7_glyco_1_1_mbr_r2".into();
    write_rollup_tables(&pin, &[a, b], &["r1", "r2"], &settings()).unwrap();

    let q = read(&dir.path().join("run.glyco.quant.tsv"));
    let r2 = q.iter().find(|r| r[0] == "r2").expect("r2 row");
    assert_eq!(r2[6], "0", "a transfer has no identifying scan: {r2:?}");
    assert_eq!(r2[7], "1");
    assert!((r2[10].parse::<f64>().unwrap() - 40.0).abs() < 1e-6);
    let r1 = q.iter().find(|r| r[0] == "r1").expect("r1 row");
    assert_eq!(r1[6], "1");
    assert_eq!(r1[7], "0");
}

#[test]
fn without_an_identification_the_tables_of_an_earlier_run_are_replaced() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("run.glyco.pin");
    let kinds = [
        "lfq",
        "quant",
        "site",
        "protein",
        "matrix",
        "protein_matrix",
    ];
    for kind in kinds {
        std::fs::write(output_path(&pin, kind), "old\nold\n").unwrap();
    }
    write_empty_tables(&pin, &[], &settings()).unwrap();
    for kind in kinds {
        let table = read(&output_path(&pin, kind));
        assert_eq!(table.len(), 1, "{kind}: {table:?}");
        assert_ne!(table[0][0], "old", "{kind}");
    }
}

pub(super) fn psm(spec_id: &str, q_value: f64) -> (String, output::PercolatorPsm) {
    let psm = output::PercolatorPsm {
        psm_id: spec_id.into(),
        q_value,
        pooled_q_value: None,
        pep: q_value,
        score: Some(1.0),
        peptide: "K.IGNTTNA.-".into(),
        proteins: "P1".into(),
    };
    (spec_id.into(), psm)
}

#[test]
fn only_glycopeptides_identified_at_the_psm_fdr_are_quantified() {
    let named = |spec_id: &str| {
        let mut t = target(800.0, 2, 97.0);
        t.spec_id = spec_id.into();
        t.id_q = None;
        t
    };
    let mut targets = ["good", "at_the_cut", "bad", "not_rescored"]
        .map(named)
        .to_vec();
    for spec_id in ["good_decoy", "bad_decoy"] {
        let mut decoy = named(spec_id);
        decoy.identity_decoy = true;
        targets.push(decoy);
    }
    let rescored = Rescored {
        targets: [
            psm("good", 0.001),
            psm("at_the_cut", 0.01),
            psm("bad", 0.02),
        ]
        .into(),
        decoys: [psm("good_decoy", 0.005), psm("bad_decoy", 0.02)].into(),
    };
    let kept = keep_identified(targets, &rescored, 0.01);
    let kept: Vec<_> = kept.iter().map(|t| (t.spec_id.as_str(), t.id_q)).collect();
    assert_eq!(
        kept,
        [
            ("good", Some(0.001)),
            ("at_the_cut", Some(0.01)),
            ("good_decoy", Some(0.005))
        ]
    );
}

#[test]
fn decoy_glycopeptides_take_the_steps_of_a_donor_and_align_no_runs() {
    let study = |n_decoys: usize| {
        let mut rows = Vec::new();
        for k in 0..MBR_MIN_ANCHORS + n_decoys {
            let is_decoy = k >= MBR_MIN_ANCHORS;
            let rt = 100.0 + 2.0 * k as f64;
            let shift = if is_decoy { 40.0 } else { 5.0 };
            for (run_idx, run, rt) in [(0, "r1", rt), (1, "r2", rt + shift)] {
                let mut anchor = identified_row(k, run_idx, run, rt, 0.01, 10.0);
                anchor.target.identity_decoy = is_decoy;
                rows.push(anchor);
            }
            let mut donor = identified_row(1000 + k, 0, "r1", rt, 0.01, 10.0);
            donor.target.identity_decoy = is_decoy;
            rows.push(donor);
        }
        let settings = settings();
        let alignment = Alignment::build(&rows, &["r1", "r2"], &settings);
        let (transfers, counts) = build_transfers(&rows, &["r1", "r2"], &settings, &alignment);
        (alignment.maps, transfers, counts)
    };
    let (maps, transfers, counts) = study(0);
    let (with_maps, with_transfers, with_counts) = study(20);
    assert_eq!(with_maps, maps);
    assert_eq!(with_counts, counts);
    assert_eq!(counts.candidates, transfers.len());
    let decoys = with_transfers.iter().filter(|t| t.identity_decoy).count();
    assert_eq!((decoys, with_transfers.len()), (20, transfers.len() + 20));
}

#[test]
fn a_donor_is_ranked_by_the_best_psm_of_its_glycopeptide_in_any_run() {
    let row = |key: usize, run_idx: usize, id_score: f64, is_decoy: bool| {
        let mut row = identified_row(key, run_idx, "r", 100.0, 0.01, 10.0);
        row.target.id_score = id_score;
        row.target.identity_decoy = is_decoy;
        row
    };
    let mut rows: Vec<FeatureRow> = (0..100).map(|k| row(k, 0, 5.0, false)).collect();
    rows.push(row(100, 0, 1.0, false));
    rows.push(row(101, 0, 1.0, false));
    rows.push(row(200, 0, 2.0, true));
    rows.push(row(201, 0, 2.0, true));
    let transfers: Vec<Target> = rows.iter().map(|r| r.target.clone()).collect();
    let kept = |rows: &[FeatureRow], fdr: f64| {
        let kept = keep_confident_donors(transfers.clone(), rows, fdr);
        let decoys = kept.iter().filter(|t| t.identity_decoy).count();
        (kept.len() - decoys, decoys)
    };
    assert_eq!(kept(&rows, 0.01), (100, 0));
    assert_eq!(kept(&rows, 0.02), (102, 2));
    rows.push(row(101, 1, 4.0, false));
    assert_eq!(kept(&rows, 0.01), (101, 0));
}

#[test]
fn a_transferred_decoy_counts_only_where_it_beats_its_own_twin() {
    let settings = settings();
    let lowest_q = |decoy_score: f32| {
        let mut transfer = target(800.0, 2, 100.0);
        transfer.evidence = Evidence::Transferred;
        let mut decoy = transfer.clone();
        decoy.identity_decoy = true;
        let measured = |score: f32| Measurement {
            feature: Some(feature(100.0, 0.99)),
            decoy: Some(feature(100.0, 0.99)),
            match_score: Some(score),
            decoy_match: Some(0.5),
        };
        let mut targets = vec![transfer; 100];
        targets.extend(vec![decoy; 4]);
        let mut quantified = vec![measured(0.9); 100];
        quantified.extend(vec![measured(decoy_score); 4]);
        let mut rows = feature_rows(targets, quantified, &settings);
        let at_cut = assign_qvalues(&mut rows, &settings);
        assert!(rows[100..].iter().all(|r| r.q.is_none()));
        (rows[0].q, at_cut)
    };
    assert_eq!(lowest_q(0.95), (Some(0.05), 4));
    assert_eq!(lowest_q(0.4), (Some(0.01), 0));
}

#[test]
fn the_rt_maps_are_the_same_every_time_they_are_fitted() {
    let mut rows = Vec::new();
    let mut key = 0;
    for (apex_rt, n) in [(1000.0, 8), (1100.0, 24), (1200.0, 28)] {
        for k in 0..n {
            let offset = k as f64 - n as f64 / 2.0;
            rows.push(identified_row(key, 0, "r1", apex_rt + offset, 0.01, 10.0));
            rows.push(identified_row(key, 1, "r2", apex_rt, 0.01, 10.0));
            key += 1;
        }
    }
    let settings = settings();
    let maps = || Alignment::build(&rows, &["r1", "r2"], &settings).maps;
    let first = maps();
    assert!(first[1].is_some(), "the runs have no RT map");
    for _ in 0..20 {
        assert_eq!(maps(), first);
    }
}

#[test]
fn the_summed_area_is_the_same_every_time_it_is_summed() {
    let rows: Vec<FeatureRow> = (2..14_u8)
        .map(|z| row(target(800.0, z, 97.0), 1e10 / f64::from(z), 0.9, 0.001))
        .collect();
    let table = || {
        let dir = tempfile::tempdir().unwrap();
        let pin = dir.path().join("run.glyco.pin");
        write_rollup_tables(&pin, &rows, &["r1"], &settings()).unwrap();
        std::fs::read_to_string(dir.path().join("run.glyco.quant.tsv")).unwrap()
    };
    let first = table();
    for _ in 0..20 {
        assert_eq!(table(), first);
    }
}
