//! Unit tests of the whole-window search: which peptides of the isolation window are candidates
//! beside those of the recorded precursor, and the precursor they report.

use super::*;
use crate::params::{ScoreMode, WindowSearch};
use model::mass::ISOTOPE;
use model::scan::Ms1Scan;
use model::{AminoAcid, AminoAcidSetBuilder, Protein, ProteinDb};
use scoring_crate::psm::ions::predict_by_ions;

const RT: f64 = 100.0;
const FIRST: &str = "DAFLGSFLYEYSR";
const SECOND: &str = "SAFLWEYSPLLTNNGVR";
const THIRD: &str = "LVNELTEFAK";

fn peptide(sequence: &str) -> Peptide {
    let aas: Vec<AminoAcid> = sequence
        .bytes()
        .map(|r| AminoAcid::standard(r).unwrap())
        .collect();
    Peptide::new(aas, b'K', b'K')
}

fn mz(p: &Peptide, z: u8) -> f64 {
    p.mass() / f64::from(z) + PROTON
}

/// A spectrum with the b and y ions of `peptides`, isolated from `window.0` to `window.1`.
fn spectrum(
    precursor_mz: f64,
    charge: Option<i32>,
    window: (f64, f64),
    peptides: &[&Peptide],
) -> Spectrum {
    let mut peaks: Vec<(f64, f32)> = peptides
        .iter()
        .flat_map(|p| predict_by_ions(p, 1..=1))
        .map(|ion| (ion.mz, 100.0_f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    Spectrum {
        title: "window".into(),
        precursor_mz,
        precursor_charge: charge,
        rt_seconds: Some(RT),
        peaks,
        isolation_target_mz: Some(precursor_mz),
        isolation_lower_offset: Some(precursor_mz - window.0),
        isolation_upper_offset: Some(window.1 - precursor_mz),
        ..Default::default()
    }
}

fn survey(rt: f64, peaks: &[(f64, f32)]) -> Ms1Scan {
    let mut peaks = peaks.to_vec();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ms1Scan {
        rt,
        peaks,
        ..Default::default()
    }
}

fn database(sequence: &str) -> SearchIndex {
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: "".into(),
            sequence: sequence.as_bytes().to_vec(),
            annotation: None,
        }],
    };
    SearchIndex::from_target_db(&db, "XXX")
}

fn three_peptides() -> SearchIndex {
    database(&format!("GK{FIRST}K{SECOND}K{THIRD}"))
}

fn parameters(window: WindowSearch, index_top_k: u32) -> SearchParams {
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.charge_range = 2..=4;
    params.fragment_index_top_k = index_top_k;
    params.top_n_psms_per_spectrum = 100;
    params.window = window;
    params
}

/// One reported PSM: spectrum, sequence, decoy, charge, marker, precursor m/z override, mass
/// error, isotope offset and the calibrated strong score.
#[derive(Debug, Clone, PartialEq)]
struct Found {
    spectrum: usize,
    sequence: String,
    is_decoy: bool,
    charge: u8,
    co_isolated: bool,
    observed_mz: Option<f64>,
    mass_error_ppm: f64,
    isotope_offset: i8,
    strong_score_cal: f32,
}

fn sequence(p: &Peptide) -> String {
    p.residues.iter().map(|a| a.residue as char).collect()
}

fn search(
    idx: &SearchIndex,
    params: &SearchParams,
    ms1: Vec<Ms1Scan>,
    spectra: &[Spectrum],
    budget: Option<IndexBudget>,
) -> (Vec<Found>, usize) {
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut prepared =
        PreparedSearch::prepare_in_memory(idx, params, &scorer, 0.02, "XXX").unwrap();
    prepared.set_dia_ms1(ms1);
    prepared.set_index_budget(budget);
    let mut found: Vec<Found> = prepared
        .run_chunk(spectra, 0)
        .into_iter()
        .flat_map(TopNQueue::into_sorted_vec)
        .map(|p| Found {
            spectrum: p.spectrum_idx,
            sequence: sequence(&prepared.candidate_peptide(p.primary_candidate_idx())),
            is_decoy: prepared.candidate_is_decoy(p.primary_candidate_idx()),
            charge: p.charge_used,
            co_isolated: p.co_isolated,
            observed_mz: p.precursor_mz_override,
            mass_error_ppm: p.mass_error_ppm,
            isotope_offset: p.isotope_offset,
            strong_score_cal: p.features.strong_score_cal,
        })
        .collect();
    found.sort_by(|a, b| {
        (a.spectrum, a.charge, a.is_decoy, &a.sequence, a.co_isolated).cmp(&(
            b.spectrum,
            b.charge,
            b.is_decoy,
            &b.sequence,
            b.co_isolated,
        ))
    });
    (found, prepared.index_splits())
}

fn hits<'f>(found: &'f [Found], sequence: &str) -> Vec<&'f Found> {
    found.iter().filter(|f| f.sequence == sequence).collect()
}

/// A scan recording [`FIRST`] at 2+, whose window also holds [`SECOND`] at 3+.
fn two_precursors() -> (Spectrum, f64) {
    let (first, second) = (peptide(FIRST), peptide(SECOND));
    let (recorded, other) = (mz(&first, 2), mz(&second, 3));
    let window = (other - 0.5, recorded + 0.5);
    (
        spectrum(recorded, Some(2), window, &[&first, &second]),
        other,
    )
}

#[test]
fn a_co_isolated_peptide_is_reported_beside_the_recorded_one_at_its_own_charge() {
    let idx = three_peptides();
    let (spec, other) = two_precursors();
    let peak = other * (1.0 + 2e-6);
    for top_k in [0, 100] {
        let params = parameters(WindowSearch::On, top_k);
        let ms1 = vec![survey(RT - 0.1, &[(peak, 10.0)])];
        let (found, _) = search(&idx, &params, ms1, std::slice::from_ref(&spec), None);
        let first = hits(&found, FIRST);
        assert_eq!(first.len(), 1, "top_k {top_k}: {found:?}");
        assert_eq!((first[0].charge, first[0].co_isolated), (2, false));
        assert_eq!(first[0].observed_mz, None);
        let second = hits(&found, SECOND);
        assert_eq!(second.len(), 1, "top_k {top_k}: {found:?}");
        assert_eq!((second[0].charge, second[0].co_isolated), (3, true));
        assert_eq!(second[0].observed_mz, Some(peak));
        assert!((second[0].mass_error_ppm + 2.0).abs() < 0.01, "{second:?}");
    }
}

#[test]
fn a_peptide_without_an_ms1_peak_is_a_candidate_only_of_the_recorded_precursor() {
    let idx = three_peptides();
    let (spec, other) = two_precursors();
    for top_k in [0, 100] {
        let params = parameters(WindowSearch::On, top_k);
        let ms1 = vec![survey(RT, &[(other + 0.1, 10.0)])];
        let (found, _) = search(&idx, &params, ms1, std::slice::from_ref(&spec), None);
        assert_eq!(hits(&found, FIRST).len(), 1, "top_k {top_k}: {found:?}");
        assert!(hits(&found, SECOND).is_empty(), "top_k {top_k}: {found:?}");
    }
}

#[test]
fn a_peptide_isolated_through_its_second_isotope_is_found() {
    let idx = three_peptides();
    let third = peptide(THIRD);
    let mono = mz(&third, 2);
    let second_isotope = mono + ISOTOPE / 2.0;
    let window = (second_isotope - 0.2, second_isotope + 0.2);
    let spec = spectrum(second_isotope, Some(3), window, &[&third]);
    for top_k in [0, 100] {
        let params = parameters(WindowSearch::On, top_k);
        let with_mono = vec![survey(RT, &[(mono, 10.0), (second_isotope, 5.0)])];
        let (found, _) = search(&idx, &params, with_mono, std::slice::from_ref(&spec), None);
        let got = hits(&found, THIRD);
        assert_eq!(got.len(), 1, "top_k {top_k}: {found:?}");
        assert_eq!((got[0].charge, got[0].co_isolated), (2, true));
        assert_eq!(got[0].observed_mz, Some(mono));
        let without_mono = vec![survey(RT, &[(second_isotope, 5.0)])];
        let (found, _) = search(
            &idx,
            &params,
            without_mono,
            std::slice::from_ref(&spec),
            None,
        );
        assert!(hits(&found, THIRD).is_empty(), "top_k {top_k}: {found:?}");
    }
}

/// Spectra of recorded precursors with a mass error, an isotope error and no charge, and the
/// survey peaks of the peptides in their windows.
fn mixed_spectra() -> (Vec<Spectrum>, Vec<Ms1Scan>) {
    let all = [peptide(FIRST), peptide(SECOND), peptide(THIRD)];
    let [first, second, third] = &all;
    let (a, b, c) = (mz(first, 2), mz(second, 3), mz(third, 2));
    let off = a * (1.0 + 4e-6);
    let isotope = b + ISOTOPE / 3.0;
    let spectra = vec![
        spectrum(off, Some(2), (b - 1.0, a + 1.0), &[first, second]),
        spectrum(isotope, Some(3), (c - 1.0, b + 1.0), &[second, third]),
        spectrum(c, None, (c - 1.0, a + 1.0), &[third, first]),
    ];
    let peaks: Vec<(f64, f32)> = all
        .iter()
        .flat_map(|p| (2..=4u8).map(|z| (mz(p, z) * (1.0 - 1e-6), 10.0)))
        .collect();
    (spectra, vec![survey(RT, &peaks)])
}

#[test]
fn every_plain_candidate_stays_one_and_keeps_its_mass_error() {
    let idx = three_peptides();
    let (spectra, ms1) = mixed_spectra();
    for top_k in [0, 100] {
        let plain = parameters(WindowSearch::Off, top_k);
        let window = parameters(WindowSearch::On, top_k);
        let (plain, _) = search(&idx, &plain, ms1.clone(), &spectra, None);
        let (window, _) = search(&idx, &window, ms1.clone(), &spectra, None);
        assert!(plain.len() >= spectra.len(), "top_k {top_k}: {plain:?}");
        for p in &plain {
            assert!(!p.co_isolated && p.observed_mz.is_none(), "{p:?}");
            let kept = window.iter().any(|w| {
                Found {
                    strong_score_cal: p.strong_score_cal,
                    ..w.clone()
                } == *p
            });
            assert!(kept, "top_k {top_k}: {p:?} is missing from {window:?}");
        }
        assert!(window.iter().any(|w| w.co_isolated), "top_k {top_k}");
        for (i, w) in window.iter().enumerate() {
            let again = window[i + 1..].iter().any(|o| {
                (o.spectrum, o.charge, &o.sequence, o.is_decoy)
                    == (w.spectrum, w.charge, &w.sequence, w.is_decoy)
            });
            assert!(!again, "top_k {top_k}: {w:?} is reported twice");
        }
    }
}

#[test]
fn without_a_window_or_survey_scans_the_search_is_the_plain_one() {
    let idx = three_peptides();
    let (mut spectra, ms1) = mixed_spectra();
    for top_k in [0, 100] {
        let plain = parameters(WindowSearch::Off, top_k);
        let window = parameters(WindowSearch::On, top_k);
        let (want, _) = search(&idx, &plain, Vec::new(), &spectra, None);
        let (got, _) = search(&idx, &window, Vec::new(), &spectra, None);
        assert_eq!(want, got, "top_k {top_k}, no survey scans");
    }
    for s in &mut spectra {
        s.isolation_lower_offset = None;
    }
    let (want, _) = search(
        &idx,
        &parameters(WindowSearch::Off, 100),
        ms1.clone(),
        &spectra,
        None,
    );
    let (got, _) = search(
        &idx,
        &parameters(WindowSearch::On, 100),
        ms1,
        &spectra,
        None,
    );
    assert_eq!(want, got, "no isolation window");
}

#[test]
fn a_target_and_a_decoy_on_one_ms1_peak_report_the_same_precursor() {
    let target = "DAFLGSFLYEYSK";
    let idx = database(&format!("K{target}{THIRD}"));
    let params = parameters(WindowSearch::On, 100);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    let (first, third) = (peptide(target), peptide(THIRD));
    let decoy = prepared
        .candidates_where(|_, _| true)
        .into_iter()
        .find(|c| c.is_decoy && (c.peptide.mass() - first.mass()).abs() < 1e-6)
        .expect("a decoy with the residues of the target")
        .peptide;
    let (shared, other) = (mz(&first, 2), mz(&third, 2));
    let recorded = shared + 0.3;
    let spec = spectrum(
        recorded,
        Some(4),
        (other - 0.5, shared + 0.8),
        &[&first, &decoy, &third],
    );
    let ms1 = vec![survey(
        RT,
        &[(shared * (1.0 + 1e-6), 10.0), (other * (1.0 - 1e-6), 10.0)],
    )];
    let (found, _) = search(&idx, &params, ms1, &[spec], None);
    let precursors = |s: &str, is_decoy: bool| -> Vec<(u8, Option<f64>)> {
        hits(&found, s)
            .into_iter()
            .filter(|f| f.is_decoy == is_decoy)
            .map(|f| (f.charge, f.observed_mz))
            .collect()
    };
    let of_target = precursors(target, false);
    assert_eq!(of_target, vec![(2, Some(shared * (1.0 + 1e-6)))], "{found:?}");
    assert_eq!(precursors(&sequence(&decoy), true), of_target, "{found:?}");
    let of_third = precursors(THIRD, false);
    assert_eq!(of_third, vec![(2, Some(other * (1.0 - 1e-6)))], "{found:?}");
    assert_ne!(of_third, of_target);
}

#[test]
fn the_precursor_shift_is_taken_off_the_survey_peak() {
    let idx = three_peptides();
    let (spec, other) = two_precursors();
    let mut params = parameters(WindowSearch::On, 100);
    params.precursor_mass_shift_ppm = 8.0;
    let peak = other * (1.0 + 8e-6);
    let ms1 = vec![survey(RT, &[(peak, 10.0)])];
    let (found, _) = search(&idx, &params, ms1, &[spec], None);
    let second = hits(&found, SECOND);
    assert_eq!(second.len(), 1, "{found:?}");
    assert_eq!(second[0].observed_mz, Some(peak));
    assert!(second[0].mass_error_ppm.abs() < 0.05, "{second:?}");
}

fn nothing_fits() -> Option<u64> {
    Some(0)
}

#[test]
fn the_result_does_not_depend_on_the_index_splits() {
    let idx = three_peptides();
    let (spectra, ms1) = mixed_spectra();
    for mode in [ScoreMode::Rank, ScoreMode::Strong] {
        let mut params = parameters(WindowSearch::On, 100);
        params.score_mode = mode;
        let (whole, whole_splits) = search(&idx, &params, ms1.clone(), &spectra, None);
        let (split, splits) = search(&idx, &params, ms1.clone(), &spectra, Some(nothing_fits));
        assert_eq!(whole_splits, 0);
        assert!(splits > 0, "{mode:?}");
        assert!(whole.iter().any(|f| f.co_isolated), "{mode:?}");
        assert_eq!(whole, split, "{mode:?}");
    }
}

#[test]
fn the_survey_peak_is_the_most_intense_of_the_nearest_scan_that_has_one() {
    let idx = three_peptides();
    let params = parameters(WindowSearch::On, 100);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    prepared.set_dia_ms1(vec![
        survey(90.0, &[(500.0, 900.0), (700.0, 1.0)]),
        survey(99.0, &[(500.0005, 10.0), (500.001, 20.0), (500.0015, 20.0)]),
        survey(104.0, &[(500.0, 800.0), (600.0, 5.0), (700.001, 9.0)]),
        survey(120.0, &[(800.0, 5.0)]),
    ]);
    let peak = |mz: f64| prepared.dia_ms1_peak(Some(RT), None, mz, 5.0);
    assert_eq!(peak(500.0), Some(500.001));
    assert_eq!(peak(600.0), Some(600.0));
    assert_eq!(peak(700.0), Some(700.001));
    assert_eq!(peak(800.0), None);
    assert_eq!(prepared.dia_ms1_peak(None, None, 500.0, 5.0), None);
}

fn at_voltage(cv: f32, scan: Ms1Scan) -> Ms1Scan {
    Ms1Scan {
        faims_cv: Some(cv),
        ..scan
    }
}

#[test]
fn the_survey_peak_comes_from_a_scan_at_the_voltage_of_the_spectrum() {
    let idx = three_peptides();
    let params = parameters(WindowSearch::On, 100);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    prepared.set_dia_ms1(vec![
        at_voltage(-45.0, survey(90.0, &[(800.0, 5.0)])),
        at_voltage(-45.0, survey(96.0, &[(600.0, 5.0)])),
        at_voltage(-60.0, survey(98.0, &[(500.0, 9.0)])),
        at_voltage(-60.0, survey(99.9, &[(500.0, 9.0), (600.001, 9.0)])),
        at_voltage(-60.0, survey(101.0, &[(500.0, 9.0)])),
        at_voltage(-45.0, survey(104.0, &[(700.0, 5.0)])),
    ]);
    let peak = |cv: Option<f32>, mz: f64| prepared.dia_ms1_peak(Some(RT), cv, mz, 5.0);
    assert_eq!(peak(Some(-45.0), 500.0), None);
    assert_eq!(peak(Some(-60.0), 500.0), Some(500.0));
    assert_eq!(peak(None, 500.0), Some(500.0));
    assert_eq!(peak(Some(-45.0), 600.0), Some(600.0));
    assert_eq!(peak(Some(-45.0), 700.0), Some(700.0));
    assert_eq!(peak(Some(-45.0), 800.0), Some(800.0));
    assert_eq!(peak(Some(-75.0), 500.0), None);
    prepared.set_dia_ms1(vec![survey(99.9, &[(500.0, 9.0)])]);
    assert_eq!(prepared.dia_ms1_peak(Some(RT), Some(-45.0), 500.0, 5.0), Some(500.0));
}

#[test]
fn a_peptide_with_a_survey_peak_only_at_another_voltage_is_not_co_isolated() {
    let idx = three_peptides();
    let (mut spec, other) = two_precursors();
    spec.faims_cv = Some(-45.0);
    let with_peak = |cv: f32| {
        [-45.0, -60.0].map(|v| {
            let mz = if v == cv { other } else { other + 0.1 };
            at_voltage(v, survey(RT + f64::from(v) / 100.0, &[(mz, 10.0)]))
        })
    };
    for top_k in [0, 100] {
        let params = parameters(WindowSearch::On, top_k);
        for (cv, expected) in [(-45.0, 1), (-60.0, 0)] {
            let ms1 = with_peak(cv).to_vec();
            let (found, _) = search(&idx, &params, ms1, std::slice::from_ref(&spec), None);
            assert_eq!(hits(&found, FIRST).len(), 1, "top_k {top_k}: {found:?}");
            assert_eq!(hits(&found, SECOND).len(), expected, "{cv} V: {found:?}");
        }
    }
}
