//! Tests of per-run quantification.

use super::artifacts::scan_scores;
use super::collect::{QuantCollector, RunCapture, RunScans};
use super::hits::{isobaric_hits, select_hits, select_table_rows, table_hits, Hit};
use super::scans::{
    bracket, check_unique_stems, check_unique_xl_stems, covers_reporters, foreign_signal,
    isolation_window_record, peptide_ion_current,
};
use super::settings::QuantSettings;
use crate::cli::Cli;
use model::scan::{Ms1Scan, ProductScan, ScanContext};
use model::Tolerance;
use quant::isobaric::Plex;
use quant::lfq::LfqParams;
use quant::ms1::Ms1RunIndex;
use scoring_crate::psm::ions::{predict_by_ions, IonKind};
use search::psm::PsmMatch;

use super::*;

fn faims_run() -> Ms1RunIndex {
    Ms1RunIndex::new(
        (0..6)
            .map(|i| Ms1Scan {
                rt: i as f64,
                peaks: Vec::new(),
                id: format!("scan={}", i + 1),
                faims_cv: Some(if i % 2 == 0 { -40.0 } else { -60.0 }),
                mobility: Vec::new(),
            })
            .collect(),
    )
}

fn context(parent: Option<&str>, cv: Option<f32>) -> ScanContext {
    ScanContext {
        id: "scan=99".into(),
        parent_id: parent.map(str::to_string),
        scan_window: None,
        faims_cv: cv,
        noise: None,
        ion_mobility: None,
    }
}

fn candidate(seq: &[u8], is_decoy: bool) -> Candidate {
    let residues = seq
        .iter()
        .map(|&r| model::AminoAcid::standard(r).unwrap())
        .collect();
    Candidate {
        peptide: model::Peptide::new(residues, b'K', b'S'),
        protein_index: 0,
        start_offset_in_protein: 0,
        is_decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    }
}

fn psm(rank_score: f32, candidate: u32, co_isolated_mz: Option<f64>) -> PsmMatch {
    PsmMatch {
        spectrum_idx: 0,
        candidate_idxs: vec![candidate].into(),
        charge_used: 2,
        mass_error_ppm: 0.0,
        score: rank_score,
        rank_score,
        edge_score: 0,
        activation_method: None,
        features: search::psm::PsmFeatures::default(),
        isotope_offset: 0,
        precursor_mz_override: co_isolated_mz,
        co_isolated: co_isolated_mz.is_some(),
        site_evidence: None,
        tie_key: 0,
    }
}

fn one_spectrum(psms: Vec<PsmMatch>) -> (QuantCollector, Vec<Spectrum>, Vec<TopNQueue>) {
    let mut c = QuantCollector::new(settings(true, Some("q")));
    c.runs.push(RunCapture {
        stem: "run".into(),
        title_prefix: None,
        span: 0..1,
        ms1: None,
        ms3_reporters: HashMap::new(),
        contexts: HashMap::new(),
    });
    let spec = Spectrum {
        title: "Scan 1".into(),
        precursor_mz: 500.0,
        precursor_intensity: None,
        precursor_charge: Some(2),
        rt_seconds: Some(60.0),
        scan: Some(1),
        peaks: vec![],
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    };
    let mut queue = TopNQueue::new(10);
    for p in psms {
        queue.push(p);
    }
    (c, vec![spec], vec![queue])
}

fn selected(hits: &[Hit<'_>]) -> Vec<(String, bool, bool)> {
    hits.iter()
        .map(|h| (h.spec_id.clone(), h.cand.is_decoy, h.co_isolated))
        .collect()
}

#[test]
fn plain_search_quantifies_rank1_rows_only() {
    let cands = vec![
        candidate(b"PEPTIDEK", false),
        candidate(b"SAMPLERK", false),
        candidate(b"KEDITPEP", true),
    ];
    let (c, spectra, queues) = one_spectrum(vec![
        psm(10.0, 0, None),
        psm(9.0, 1, None),
        psm(8.0, 2, None),
    ]);
    let hits = select_table_rows(&c, &spectra, &queues, &cands, None);
    assert_eq!(
        selected(&hits),
        vec![("Scan 1_1_1_0".to_string(), false, false)]
    );
}

#[test]
fn chimeric_search_quantifies_each_co_isolated_precursor() {
    let cands = vec![
        candidate(b"PEPTIDEK", false),
        candidate(b"SAMPLERK", false),
        candidate(b"LLLLLLLK", false),
        candidate(b"KEDITPEP", true),
    ];
    let (c, spectra, queues) = one_spectrum(vec![
        psm(12.0, 1, Some(600.3)),
        psm(10.0, 0, None),
        psm(9.0, 2, None),
        psm(7.0, 3, Some(450.2)),
    ]);
    let hits = select_table_rows(&c, &spectra, &queues, &cands, None);
    assert_eq!(
        selected(&hits),
        vec![
            ("Scan 1_1_1_0".to_string(), false, true),
            ("Scan 1_1_2_1".to_string(), false, false),
            ("Scan 1_1_4_3".to_string(), true, true),
        ]
    );
    let hits = select_hits(&c, &spectra, &queues, &cands, None, &HashSet::new(), None);
    assert_eq!(hits.len(), 2);
    let mut rescore = HashMap::new();
    for (id, q) in [("Scan 1_1_1_0", 0.2), ("Scan 1_1_2_1", 0.001)] {
        rescore.insert(
            id.to_string(),
            PercolatorPsm {
                pooled_q_value: None,
                psm_id: id.to_string(),
                q_value: q,
                pep: 0.0,
                score: Some(1.0),
                peptide: String::new(),
                proteins: String::new(),
            },
        );
    }
    let hits = select_hits(
        &c,
        &spectra,
        &queues,
        &cands,
        Some(&rescore),
        &HashSet::new(),
        None,
    );
    assert_eq!(
        selected(&hits),
        vec![("Scan 1_1_2_1".to_string(), false, false)]
    );
    assert_eq!(hits[0].psm_index, 1);
}

fn rescored(rows: &[(&str, f64)]) -> HashMap<String, PercolatorPsm> {
    rows.iter()
        .map(|&(id, q_value)| {
            let psm = PercolatorPsm {
                pooled_q_value: None,
                psm_id: id.to_string(),
                q_value,
                pep: 0.0,
                score: Some(1.0),
                peptide: String::new(),
                proteins: String::new(),
            };
            (id.to_string(), psm)
        })
        .collect()
}

#[test]
fn the_psm_that_rescoring_keeps_is_quantified_at_any_rank() {
    let cands = vec![candidate(b"PEPTIDEK", false), candidate(b"SAMPLERK", false)];
    let (c, spectra, queues) = one_spectrum(vec![psm(10.0, 0, None), psm(9.0, 1, None)]);
    let left_out: HashSet<String> = ["Scan 1_1_1_0".to_string()].into();
    let select = |rescore: Option<&HashMap<String, PercolatorPsm>>| {
        let hits = select_hits(&c, &spectra, &queues, &cands, rescore, &left_out, None);
        hits.iter()
            .map(|h| (h.spec_id.clone(), h.psm_index))
            .collect::<Vec<_>>()
    };
    let kept = rescored(&[("Scan 1_1_2_1", 0.001)]);
    assert_eq!(select(Some(&kept)), vec![("Scan 1_1_2_1".to_string(), 0)]);
    let rejected = rescored(&[("Scan 1_1_2_1", 0.2)]);
    assert!(select(Some(&rejected)).is_empty());
    assert!(select(None).is_empty());
}

#[test]
fn a_precursor_with_two_accepted_ranks_is_quantified_once() {
    let cands = vec![candidate(b"PEPTIDEK", false), candidate(b"SAMPLERK", false)];
    let (c, spectra, queues) = one_spectrum(vec![psm(10.0, 0, None), psm(9.0, 1, None)]);
    let both = rescored(&[("Scan 1_1_1_0", 0.001), ("Scan 1_1_2_1", 0.001)]);
    let none = HashSet::new();
    let hits = select_hits(&c, &spectra, &queues, &cands, Some(&both), &none, None);
    assert_eq!(
        selected(&hits),
        vec![("Scan 1_1_1_0".to_string(), false, false)]
    );
}

#[test]
fn the_run_table_holds_rank_1_and_the_psm_that_rescoring_keeps() {
    let cands = vec![
        candidate(b"PEPTIDEK", false),
        candidate(b"KEDITPEP", true),
        candidate(b"SAMPLERK", false),
    ];
    let (c, spectra, queues) = one_spectrum(vec![
        psm(10.0, 0, None),
        psm(9.0, 1, None),
        psm(8.0, 2, None),
    ]);
    let left_out: HashSet<String> = ["Scan 1_1_1_0".to_string(), "Scan 1_1_3_2".to_string()].into();
    let hits = select_table_rows(&c, &spectra, &queues, &cands, Some(&left_out));
    assert_eq!(
        selected(&hits),
        vec![
            ("Scan 1_1_1_0".to_string(), false, false),
            ("Scan 1_1_2_1".to_string(), true, false),
        ]
    );
}

#[test]
fn the_marker_and_not_the_reported_mz_says_that_a_psm_is_co_isolated() {
    let cands = vec![candidate(b"PEPTIDEK", false), candidate(b"SAMPLERK", false)];
    let mut unmarked = psm(12.0, 0, Some(600.3));
    unmarked.co_isolated = false;
    let marked = psm(10.0, 1, Some(450.2));
    let (c, spectra, queues) = one_spectrum(vec![unmarked, marked]);
    let hits = select_hits(&c, &spectra, &queues, &cands, None, &HashSet::new(), None);
    assert_eq!(
        selected(&hits),
        vec![
            ("Scan 1_1_1_0".to_string(), false, false),
            ("Scan 1_1_2_1".to_string(), false, true),
        ]
    );
    let quantified: Vec<&str> = isobaric_hits(&hits, 0)
        .map(|h| h.spec_id.as_str())
        .collect();
    assert_eq!(quantified, ["Scan 1_1_1_0"]);
}

#[test]
fn a_reporter_ion_run_table_leaves_out_co_isolated_psms() {
    let cands = vec![candidate(b"PEPTIDEK", false), candidate(b"SAMPLERK", false)];
    let (mut c, spectra, queues) =
        one_spectrum(vec![psm(12.0, 0, Some(600.3)), psm(10.0, 1, None)]);
    let hits = select_table_rows(&c, &spectra, &queues, &cands, None);
    let ids = |c: &QuantCollector| -> Vec<String> {
        let rows = table_hits(c, &hits, 0);
        rows.iter().map(|h| h.spec_id.clone()).collect()
    };
    assert_eq!(ids(&c), ["Scan 1_1_1_0", "Scan 1_1_2_1"]);
    c.settings.plex = Some(quant::Plex::Tmt10);
    assert_eq!(ids(&c), ["Scan 1_1_2_1"]);
}

#[test]
fn a_row_psms_parquet_leaves_out_takes_no_psm_index() {
    let cands = vec![candidate(b"KEDITPEP", true), candidate(b"PEPTIDEK", false)];
    let (c, spectra, queues) = one_spectrum(vec![psm(12.0, 0, Some(600.3)), psm(10.0, 1, None)]);
    let mut rescore = HashMap::new();
    rescore.insert(
        "Scan 1_1_2_1".to_string(),
        PercolatorPsm {
            pooled_q_value: None,
            psm_id: "Scan 1_1_2_1".to_string(),
            q_value: 0.001,
            pep: 0.0,
            score: Some(1.0),
            peptide: String::new(),
            proteins: String::new(),
        },
    );
    let omitted: HashSet<String> = ["Scan 1_1_1_0".to_string()].into();
    let hits = select_hits(
        &c,
        &spectra,
        &queues,
        &cands,
        Some(&rescore),
        &omitted,
        None,
    );
    assert_eq!(
        selected(&hits),
        vec![("Scan 1_1_2_1".to_string(), false, false)]
    );
    assert_eq!(hits[0].psm_index, 0);
    let hits = select_hits(
        &c,
        &spectra,
        &queues,
        &cands,
        Some(&rescore),
        &HashSet::new(),
        None,
    );
    assert_eq!(hits[0].psm_index, 1);
}

#[test]
fn omitted_rows_are_skipped_without_rescoring() {
    let cands = vec![candidate(b"PEPTIDEK", false), candidate(b"KEDITPEP", false)];
    let (c, spectra, queues) = one_spectrum(vec![psm(12.0, 0, None)]);
    let hits = select_hits(&c, &spectra, &queues, &cands, None, &HashSet::new(), None);
    assert_eq!(hits.len(), 1);
    let omitted: HashSet<String> = [hits[0].spec_id.clone()].into();
    assert!(select_hits(&c, &spectra, &queues, &cands, None, &omitted, None).is_empty());
}

fn settings(lfq: bool, quant_dir: Option<&str>) -> QuantSettings {
    QuantSettings {
        plex: None,
        tmt_level: 2,
        tmt_tol: Tolerance::Ppm(20.0),
        correction: None,
        lfq,
        lfq_params: LfqParams::default(),
        feature_fdr: 0.05,
        psm_fdr: 0.01,
        pep_cap: None,
        quant_dir: quant_dir.map(PathBuf::from),
        fragment_tol: Some(Tolerance::Ppm(20.0)),
        unmix: None,
        tmt_mbr: false,
        scratch_dir: PathBuf::from("."),
        label: None,
    }
}

#[test]
fn quant_dir_needs_ms1_scans_from_every_input() {
    let mut c = QuantCollector::new(settings(true, Some("q")));
    let e = c
        .finish_file(Path::new("/in/run_a.mzML"), None, RunScans::default(), 0)
        .unwrap_err();
    assert!(e.contains("/in/run_a.mzML") && e.contains("MS1"), "{e}");
    let mut c = QuantCollector::new(settings(true, None));
    c.finish_file(Path::new("/in/run_a.mzML"), None, RunScans::default(), 0)
        .unwrap();
}

#[test]
fn two_directories_with_one_file_name_are_one_run_name_for_cross_link_quantification() {
    let apart = [
        PathBuf::from("/condition_A/sample_1.mzML"),
        PathBuf::from("/condition_B/sample_2.mzML"),
    ];
    check_unique_xl_stems(&apart).unwrap();
    check_unique_xl_stems(&apart[..1]).unwrap();
    let same = [
        PathBuf::from("/condition_A/sample.mzML"),
        PathBuf::from("/condition_B/sample.mzML"),
    ];
    let e = check_unique_xl_stems(&same).unwrap_err();
    assert!(e.starts_with("--xl --lfq: "), "{e}");
    assert!(
        e.contains("/condition_A/sample.mzML")
            && e.contains("/condition_B/sample.mzML")
            && e.contains("\"sample\""),
        "{e}"
    );
    let other_format = [
        PathBuf::from("a/sample.raw"),
        PathBuf::from("b/sample.mzML.gz"),
    ];
    assert!(check_unique_xl_stems(&other_format).is_err());
}

#[test]
fn duplicate_run_stems_name_both_inputs() {
    let ok = [
        PathBuf::from("a/run1.mzML"),
        PathBuf::from("a/run2.mzML.gz"),
    ];
    check_unique_stems(&ok).unwrap();
    let dup = [
        PathBuf::from("a/run1.mzML"),
        PathBuf::from("b/run2.raw"),
        PathBuf::from("b/run1.mzML.gz"),
    ];
    let e = check_unique_stems(&dup).unwrap_err();
    assert!(
        e.contains("a/run1.mzML ") && e.contains("b/run1.mzML.gz") && e.contains("\"run1\""),
        "{e}"
    );
}

#[test]
fn a_scan_without_a_measure_has_no_score_for_it() {
    let names = |s: Vec<(String, f64, bool)>| s.into_iter().map(|x| x.0).collect::<Vec<_>>();
    let all = scan_scores(Some(0.8), Some(0.4), Some(90.0), Some(0.25)).collect();
    assert_eq!(
        names(all),
        [
            "precursor_purity",
            "explained_ion_current",
            "reporter_sn_sum",
            "interference"
        ]
    );
    let some = scan_scores(Some(0.8), None, None, None).collect();
    assert_eq!(names(some), ["precursor_purity"]);
}

#[test]
fn reporter_coverage_needs_the_whole_channel_range() {
    let tol = Tolerance::Ppm(20.0);
    assert!(covers_reporters(None, Plex::Tmt16, tol));
    assert!(covers_reporters(Some((100.0, 2000.0)), Plex::Tmt16, tol));
    assert!(covers_reporters(Some((126.0, 2000.0)), Plex::Tmt16, tol));
    assert!(!covers_reporters(Some((130.0, 2000.0)), Plex::Tmt16, tol));
    assert!(!covers_reporters(Some((148.0, 1866.0)), Plex::Tmt10, tol));
    assert!(!covers_reporters(Some((100.0, 134.0)), Plex::Tmt16, tol));
    let tol = Tolerance::Ppm(10.0);
    assert!(covers_reporters(Some((126.0, 135.1625)), Plex::Tmt35, tol));
    assert!(!covers_reporters(Some((126.0, 135.1590)), Plex::Tmt35, tol));
    assert!(!covers_reporters(Some((126.2, 2000.0)), Plex::Tmt32, tol));
}

fn search_args(extra: &[&str]) -> Cli {
    use clap::{CommandFactory, FromArgMatches};
    let mut argv = vec![
        "andes",
        "--spectrum",
        "x",
        "--database",
        "y",
        "--output-pin",
        "o",
    ];
    argv.extend_from_slice(extra);
    let matches = crate::TopCli::command()
        .try_get_matches_from(argv)
        .expect("parse args");
    crate::SearchArgs::from_arg_matches(&matches).unwrap()
}

#[test]
fn tmt_mbr_is_refused_for_ms3_reporters_and_low_resolution_ms2() {
    let from = |extra: &[&str], high_res: bool, level: u8| {
        let mut a = vec!["--tmt", "tmt11", "--mbr", "--rescore"];
        a.extend_from_slice(extra);
        QuantSettings::from_cli(&search_args(&a), high_res, level)
    };
    let s = from(&[], true, 2).unwrap().unwrap();
    assert!(s.tmt_mbr);
    let e = from(&[], true, 3).unwrap_err();
    assert!(e.contains("SPS-MS3"), "{e}");
    let e = from(&["--tmt-level", "3"], false, 3).unwrap_err();
    assert!(e.contains("SPS-MS3"), "{e}");
    let e = from(&[], false, 2).unwrap_err();
    assert!(e.contains("low-resolution"), "{e}");
    let plain = |high_res: bool, level: u8| {
        QuantSettings::from_cli(&search_args(&["--tmt", "tmt11"]), high_res, level)
            .unwrap()
            .unwrap()
    };
    assert!(!plain(true, 2).tmt_mbr);
    assert!(!plain(true, 3).tmt_mbr);
}

#[test]
fn dia_quant_dir_alone_builds_no_collector() {
    let from = |extra: &[&str]| QuantSettings::from_cli(&search_args(extra), true, 2).unwrap();
    assert!(from(&["--dia", "--quant-dir", "q"]).is_none());
    assert!(from(&["--quant-dir", "q"]).is_some());
    assert!(from(&["--dia", "--quant-dir", "q", "--lfq"]).is_some());
    assert!(from(&["--dia"]).is_none());
}

#[test]
fn command_line_checks_need_no_input() {
    let ok = |extra: &[&str]| QuantSettings::check_args(&search_args(extra));
    assert!(ok(&[]).is_ok());
    assert!(ok(&["--tmt", "tmt35"]).is_ok());
    assert!(ok(&["--tmt", "tmt35", "--tmt-tol", "10ppm"]).is_ok());
    assert!(ok(&["--tmt", "tmt10", "--tmt-correction", "lot.txt"]).is_ok());
    let e = ok(&["--tmt", "tmt35", "--tmt-correction", "lot.txt"]).unwrap_err();
    assert!(e.contains("not supported for tmt35plex"), "{e}");
    let e = ok(&["--tmt", "tmt32", "--tmt-tol", "20ppm"]).unwrap_err();
    assert!(e.contains("e.g. 10ppm"), "{e}");
    let e = ok(&["--lfq", "--tmt-correction", "lot.txt"]).unwrap_err();
    assert!(e.contains("needs --tmt"), "{e}");
    let e = ok(&["--tmt", "tmt10", "--tmt-level", "4"]).unwrap_err();
    assert!(e.contains("--tmt-level"), "{e}");
    assert!(ok(&["--tmt", "tmt16", "--tmt-unmix", "on"]).is_ok());
    assert!(ok(&["--tmt-unmix", "auto"]).is_ok());
    assert!(ok(&["--tmt", "tmt16", "--tmt-level", "3"]).is_ok());
    assert!(ok(&["--tmt-unmix", "off"]).is_ok());
    let e = ok(&["--tmt-unmix", "on"]).unwrap_err();
    assert!(e.contains("needs --tmt"), "{e}");
    let e = ok(&["--tmt", "tmt16", "--tmt-level", "3", "--tmt-unmix", "on"]).unwrap_err();
    assert!(e.contains("--tmt-level 3"), "{e}");
}

#[test]
fn peptide_ion_current_skips_the_reporter_region() {
    let peaks = [
        (126.13, 1e6f32),
        (134.15, 1e6),
        (135.1, 5.0),
        (300.0, 10.0),
        (800.0, 20.0),
    ];
    assert_eq!(peptide_ion_current(&peaks, Plex::Tmt16), 30.0);
}

/// Three surveys 10 s apart, whose window at 500 Th holds 25 %, 50 % and 75 % of the precursor, and
/// an MS2 scan halfway between the last two whose master scan is the first.
fn scan_after_its_master() -> (Ms1RunIndex, QuantCollector, Spectrum) {
    let survey = |i: usize, own: f32, other: f32| Ms1Scan {
        rt: 10.0 * i as f64,
        peaks: vec![(500.0, own), (500.2, other)],
        id: format!("scan={i}"),
        ..Ms1Scan::default()
    };
    let ms1 = Ms1RunIndex::new(vec![
        survey(1, 100.0, 300.0),
        survey(2, 100.0, 100.0),
        survey(3, 300.0, 100.0),
    ]);
    let (mut c, mut spectra, _) = one_spectrum(vec![]);
    let mut spec = spectra.remove(0);
    spec.rt_seconds = Some(25.0);
    spec.isolation_lower_offset = Some(0.2);
    spec.isolation_upper_offset = Some(0.4);
    spec.isolation_target_mz = Some(500.0);
    let master = context(Some("scan=1"), None);
    c.runs[0].contexts.insert(spec.title.clone(), master);
    (ms1, c, spec)
}

#[test]
fn the_window_record_is_interpolated_between_the_surveys_around_the_scan() {
    let (ms1, c, spec) = scan_after_its_master();
    let context = c.runs[0].contexts.get(&spec.title);
    let record = isolation_window_record(&ms1, context, &spec, 500.0, 2).unwrap();
    assert!((record.precursor - 200.0).abs() < 1e-9, "{record:?}");
    assert!((record.total - 300.0).abs() < 1e-9, "{record:?}");
}

#[test]
fn the_purity_is_interpolated_between_the_surveys_around_the_scan() {
    let (ms1, c, spec) = scan_after_its_master();
    let view = RunView {
        collector: &c,
        run: &c.runs[0],
        ms1: Some(&ms1),
    };
    let purity = view.purity(&spec, 500.0, 2).unwrap();
    assert!((purity - 2.0 / 3.0).abs() < 1e-6, "{purity}");
}

#[test]
fn the_surveys_around_a_scan_share_its_voltage() {
    let ms1 = faims_run();
    let around = |cv: Option<f32>, rt: f64| {
        let b = bracket(&ms1, Some(&context(Some("scan=1"), cv)), rt);
        (b.before.map(|s| s.rt), b.after.map(|s| s.rt))
    };
    assert_eq!(around(None, 3.5), (Some(3.0), Some(4.0)));
    assert_eq!(around(Some(-40.0), 3.5), (Some(2.0), Some(4.0)));
    assert_eq!(around(Some(-60.0), 3.5), (Some(3.0), Some(5.0)));
    assert_eq!(around(Some(-60.0), 5.5), (Some(5.0), None));
    assert_eq!(around(Some(-60.0), 0.5), (None, Some(1.0)));
    assert_eq!(around(Some(-80.0), 3.5), (None, None));
    assert_eq!(around(None, f64::NAN), (None, None));
}

/// The records of the reporter transfers between the simulated runs. Every scan has a noise of 10 per channel, and each run's survey scan holds all
/// precursors at one intensity, 0.37 Th apart: three in each isolation window.
fn transferred() -> Vec<FeatureRecord> {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let [targets, decoys] = crate::quant::tmt::mbr::tests::simulated_runs(dir);
    let mut s = settings(false, None);
    s.plex = Some(Plex::Tmt11);
    s.tmt_mbr = true;
    s.quant_dir = Some(dir.to_path_buf());
    let mut c = QuantCollector::new(s);
    let mut spectra: Vec<Spectrum> = Vec::new();
    for stem in ["a", "b"] {
        let path = crate::quant::artifact(dir, stem, crate::quant::MS2_SUFFIX);
        let start = spectra.len();
        let mut contexts = HashMap::new();
        for scan in output::ms2::read_ms2_table(&path).unwrap().scans {
            let (title, number) = scan.spec_key.rsplit_once('_').unwrap();
            let noise = [(126.0, 10.0), (132.0, 10.0)];
            let mut context = context(None, None);
            context.noise = model::scan::NoiseProfile::reporter_region(noise);
            contexts.insert(title.to_string(), context);
            spectra.push(Spectrum {
                title: title.to_string(),
                precursor_mz: scan.precursor_mz,
                precursor_intensity: None,
                precursor_charge: Some(2),
                rt_seconds: Some(scan.rt),
                scan: number.parse().ok(),
                peaks: vec![],
                activation_method: None,
                isolation_lower_offset: Some(0.7),
                isolation_upper_offset: Some(0.7),
                isolation_target_mz: Some(scan.precursor_mz),
                mobility_window: None,
                faims_cv: None,
            });
        }
        let survey = Ms1RunIndex::new(vec![Ms1Scan {
            rt: 0.0,
            peaks: (0..1400)
                .map(|i| (400.0 + 0.37 * f64::from(i), 100.0))
                .collect(),
            ..Ms1Scan::default()
        }]);
        c.runs.push(RunCapture {
            stem: stem.into(),
            title_prefix: None,
            span: start..spectra.len(),
            ms1: Some(Ms1Cache::store(&survey, stem, dir).unwrap()),
            ms3_reporters: HashMap::new(),
            contexts,
        });
    }
    let db = model::ProteinDb {
        proteins: vec![model::Protein {
            accession: "P1".into(),
            description: String::new(),
            sequence: b"LPEPTVDEK".to_vec(),
            annotation: None,
        }],
    };
    let mbr = TmtMbrInput {
        decoys: &decoys,
        source: "simulated",
        library_fdr: 0.5,
        accept_q: 0.01,
        wrong_log2: 0.5,
    };
    let q = QuantInputs {
        collector: &c,
        spectra: &spectra,
        candidates: &[],
        index: &SearchIndex::from_target_db(&db, "XXX"),
        rescore: Some(&targets),
        parquet_dir: Some(dir),
        want_records: true,
        staged: false,
        mbr: Some(&mbr),
        hits: &[],
        hits_by_psm: &HashMap::new(),
        stem: "x",
        dir,
    };
    let mut records = Vec::new();
    let mut summary = output::QuantSummary::default();
    quantify_tmt(&q, Plex::Tmt11, &mut summary, &mut records, &mut 1).unwrap();
    records.into_iter().map(|(_, record)| record).collect()
}

#[test]
fn an_accepted_reporter_transfer_carries_the_purity_and_signal_to_noise_of_its_scan() {
    let score = |r: &FeatureRecord, name: &str| {
        let found = r.additional_scores.iter().find(|s| s.0 == name);
        found.map(|s| s.1)
    };
    let open = transferred();
    assert!(open.len() >= 800, "{} transfers", open.len());
    for r in &open {
        let sum: f32 = r.intensities.iter().map(|i| i.1).sum();
        let sn = score(r, "reporter_sn_sum").expect("the scan has noise");
        assert!((sn - f64::from(sum) / 10.0).abs() < 1e-2, "{sn} of {sum}");
        let purity = score(r, "precursor_purity").expect("the run has a survey scan");
        assert!(purity <= 0.51, "{purity}");
        assert!(score(r, "p_wrong").is_some());
        assert_eq!(score(r, "explained_ion_current"), None);
        assert_eq!(score(r, "quant_weight"), None);
    }
}

#[test]
fn an_ms3_scan_keeps_the_peaks_of_its_ms2_inside_its_windows() {
    let tmp = tempfile::tempdir().unwrap();
    let mut s = settings(false, None);
    s.plex = Some(Plex::Tmt11);
    s.tmt_level = 3;
    s.scratch_dir = tmp.path().to_path_buf();
    let mut c = QuantCollector::new(s);
    let (_, spectra, _) = one_spectrum(vec![]);
    for (title, first) in [("a:scan=1", 400.0), ("a:scan=3", 500.0)] {
        let mut spec = spectra[0].clone();
        spec.title = title.into();
        spec.peaks = vec![(first, 5.0), (first + 1.5, 7.0), (900.0, 9.0)];
        c.on_spectrum(&spec);
    }
    let ms3 = |parent: &str, windows: Vec<(f64, f64)>| ProductScan {
        id: format!("ms3 of {parent}"),
        ms_level: 3,
        parent_id: Some(parent.into()),
        peaks: vec![(126.127726, 10.0)],
        windows,
        ..ProductScan::default()
    };
    let scans = RunScans {
        ms3: vec![
            ms3("scan=1", vec![(399.0, 401.0), (899.0, 901.0)]),
            ms3("scan=3", vec![]),
        ],
        ..RunScans::default()
    };
    c.finish_file(Path::new("/in/a.mzML"), Some("a:"), scans, 2)
        .unwrap();
    let kept = |id: &str| c.runs[0].ms3_reporters[id].isolated.clone();
    assert_eq!(kept("scan=1"), [(400.0, 5.0), (900.0, 9.0)]);
    assert!(kept("scan=3").is_empty());
}

fn modification(name: &str, mass_delta: f64, neutral_losses: Vec<f64>) -> model::Modification {
    model::Modification {
        name: name.into(),
        mass_delta,
        residue: model::modification::ResidueSpec::Wildcard,
        location: model::modification::ModLocation::Anywhere,
        fixed: true,
        accession: None,
        loss_class: u8::from(!neutral_losses.is_empty()),
        neutral_losses,
        annotated_site_mass: None,
        blocks_cleavage: false,
        diagnostic_ions: Vec::new(),
        parts: Vec::new(),
    }
}

/// `sequence` with the TMT tag at its first residue and `others` at their positions.
fn labelled(sequence: &[u8], others: Vec<(usize, model::Modification)>) -> model::Peptide {
    let mut residues: Vec<model::AminoAcid> = sequence
        .iter()
        .map(|&r| model::AminoAcid::standard(r).unwrap())
        .collect();
    let tag = model::Modification {
        accession: Some("UNIMOD:737".into()),
        ..modification("TMT6plex", 229.162932, Vec::new())
    };
    for (position, m) in others.into_iter().chain([(0, tag)]) {
        residues[position].mod_ = Some(Box::leak(Box::new(m)));
    }
    model::Peptide::new(residues, b'K', b'S')
}

fn fragment_mz(peptide: &model::Peptide, kind: IonKind, position: u32) -> f64 {
    predict_by_ions(peptide, 1..=1)
        .iter()
        .find(|i| i.kind == kind && i.position == position)
        .unwrap()
        .mz
}

#[test]
fn the_foreign_share_of_an_ms3_scan_counts_tagged_fragments_as_its_own() {
    let peptide = labelled(b"PEPTIDER", vec![]);
    let b3 = fragment_mz(&peptide, IonKind::B, 3);
    let y4 = fragment_mz(&peptide, IonKind::Y, 4);
    let peaks = [(b3, 30.0), (y4, 1000.0), (450.123, 10.0)];
    let share = |p: &model::Peptide| foreign_signal(p, 2, &peaks, model::Tolerance::Ppm(20.0));
    assert_eq!(share(&peptide), Some(0.25));
    let mut bare = peptide.residues.clone();
    bare[0].mod_ = None;
    assert_eq!(
        foreign_signal(
            &model::Peptide::new(bare, b'K', b'S'),
            2,
            &[(y4, 1000.0), (450.123, 10.0)],
            model::Tolerance::Ppm(20.0)
        ),
        Some(1.0),
        "without a tag no fragment yields reporters"
    );
}

#[test]
fn a_fragment_that_lost_its_phosphate_is_the_peptide_s_own() {
    const PHOSPHATE: f64 = 97.976896;
    let phospho = modification("Phospho", 79.966331, vec![PHOSPHATE]);
    let peptide = labelled(b"PESTIDER", vec![(2, phospho)]);
    let b4 = fragment_mz(&peptide, IonKind::B, 4);
    let y7 = fragment_mz(&peptide, IonKind::Y, 7);
    let peaks = [
        (b4 - PHOSPHATE, 30.0),
        (y7 - PHOSPHATE, 1000.0),
        (450.123, 10.0),
    ];
    assert_eq!(
        foreign_signal(&peptide, 2, &peaks, model::Tolerance::Ppm(20.0)),
        Some(0.25)
    );
}

#[test]
fn the_mbr_table_has_no_reporters_of_a_scan_range_that_misses_channels() {
    let tmp = tempfile::tempdir().unwrap();
    let mut s = settings(false, None);
    s.plex = Some(Plex::Tmt11);
    s.tmt_mbr = true;
    s.quant_dir = Some(tmp.path().to_path_buf());
    s.scratch_dir = tmp.path().to_path_buf();
    let mut c = QuantCollector::new(s);
    let (_, spectra, _) = one_spectrum(vec![]);
    let mut contexts = Vec::new();
    for (i, first_mass) in [130.0, 100.0].into_iter().enumerate() {
        let id = format!("scan={i}");
        let mut spec = spectra[0].clone();
        spec.title = id.clone();
        spec.scan = Some(i as i32);
        spec.precursor_charge = None;
        spec.isolation_lower_offset = Some(0.7);
        spec.isolation_upper_offset = Some(0.7);
        spec.peaks = vec![(130.134825, 50.0), (131.138180, 60.0)];
        c.on_spectrum(&spec);
        contexts.push(ScanContext {
            id,
            scan_window: Some((first_mass, 2000.0)),
            ..ScanContext::default()
        });
    }
    let survey = Ms1Scan {
        rt: 1.0,
        peaks: vec![(500.0, 100.0)],
        ..Ms1Scan::default()
    };
    let scans = RunScans {
        ms1: vec![survey],
        contexts,
        ..RunScans::default()
    };
    c.finish_file(Path::new("/in/r.mzML"), None, scans, 2)
        .unwrap();
    let path = crate::quant::artifact(tmp.path(), "r", crate::quant::MS2_SUFFIX);
    let table = output::ms2::read_ms2_table(&path).unwrap();
    let reporters = |id: &str| {
        let scan = table.scans.iter().find(|s| s.native_id == id).unwrap();
        scan.reporters.clone().unwrap()
    };
    assert_eq!(reporters("scan=0").raw, Vec::<f32>::new());
    let covered = reporters("scan=1");
    assert_eq!(covered.raw.len(), 11);
    assert_eq!(covered.raw[9], 60.0);
    assert_eq!(covered.purity, None, "a purity needs the charge");
}
