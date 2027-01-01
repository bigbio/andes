//! Glycopeptide quantification of synthetic runs, from the identified spectra to the tables.

use std::collections::HashMap;
use std::path::Path;

use clap::Parser;
use glyco::glycan::db::GlycanComp;
use glyco::hybrid::Source;
use glyco::psm::GlycoPsmKey;
use model::protein::ProteinDb;
use model::scan::{Ms1Scan, ScanContext};
use search::glycopeptides::FullGlycoPsm;
use search::psm::{PsmFeatures, PsmMatch};

use super::tests::{psm, settings, target};
use super::*;
use crate::glyco::matching;
use crate::quant::run::{QuantCollector, QuantSettings, RunScans};

const CHARGE: u8 = 2;
const HEIGHT: f64 = 1e6;

#[derive(Parser)]
struct Wrap {
    #[command(flatten)]
    args: Cli,
}

fn cli(dir: &Path, flags: &[&str]) -> Cli {
    let dir = dir.to_str().unwrap();
    let args = ["andes", "--glyco", "--rescore", "--lfq", "--temp-dir", dir];
    Wrap::try_parse_from(args.iter().chain(flags))
        .unwrap_or_else(|e| panic!("{e}"))
        .args
}

fn glycan() -> GlycanComp {
    GlycanComp::from_counts(2, 8, 0, 0, 0, 0)
}

fn candidate(sequence: &[u8], is_decoy: bool) -> Candidate {
    let residues = sequence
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

/// An ion eluting around `apex_rt` with its whole isotope envelope.
struct Ion {
    mono_mz: f64,
    envelope: Vec<f64>,
    apex_rt: f64,
}

impl Ion {
    fn of(cand: &Candidate, apex_rt: f64) -> Self {
        let comp = glycan();
        let mut formula = peptide_formula(cand);
        formula.add(Formula::glycan(comp.hex, comp.hexnac, 0, 0, 0));
        Ion {
            mono_mz: (cand.peptide.mass() + comp.mass) / f64::from(CHARGE) + PROTON,
            envelope: formula.envelope(ENVELOPE_ISOTOPES),
            apex_rt,
        }
    }
}

/// One survey scan a second.
fn scans(ions: &[Ion], seconds: usize) -> Vec<Ms1Scan> {
    (0..seconds)
        .map(|i| {
            let rt = i as f64;
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for ion in ions {
                let elution = (-0.5 * ((rt - ion.apex_rt) / 4.0).powi(2)).exp();
                for (k, share) in ion.envelope.iter().enumerate() {
                    let intensity = (HEIGHT * share * elution) as f32;
                    if intensity > 1.0 {
                        let mz = ion.mono_mz + k as f64 * ISOTOPE / f64::from(CHARGE);
                        peaks.push((mz, intensity));
                    }
                }
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ms1Scan {
                rt,
                peaks,
                ..Ms1Scan::default()
            }
        })
        .collect()
}

#[derive(Default)]
struct Input {
    scans: Vec<Ms1Scan>,
    contexts: Vec<ScanContext>,
    end: usize,
}

fn collector(cli: &Cli, inputs: Vec<Input>) -> QuantCollector {
    let settings = QuantSettings::from_cli(cli, true, 2).unwrap().unwrap();
    let mut collector = QuantCollector::new(settings);
    for (i, input) in inputs.into_iter().enumerate() {
        let scans = RunScans {
            ms1: input.scans,
            contexts: input.contexts,
            ..RunScans::default()
        };
        collector
            .finish_file(Path::new(&format!("r{i}.mzML")), None, scans, input.end)
            .unwrap();
    }
    collector
}

/// Runs with their survey scans and the glycopeptides identified in them.
#[derive(Default)]
struct Study {
    candidates: Vec<Candidate>,
    inputs: Vec<Input>,
    spectra: Vec<Spectrum>,
    results: Vec<GlycoSpectrumResult>,
    psms: Rescored,
    /// The Percolator score of a candidate's PSMs, 1 where it has none here.
    scores: HashMap<usize, f64>,
}

impl Study {
    fn add_run(&mut self, scans: Vec<Ms1Scan>) {
        self.inputs.push(Input {
            scans,
            contexts: Vec::new(),
            end: self.spectra.len(),
        });
    }

    /// Identifies candidate `cand` in the last run, on isotope `isotope` of its envelope.
    fn identify(&mut self, cand: usize, rt: f64, isotope: i8, faims_cv: Option<f32>) {
        let spectrum_idx = self.spectra.len();
        let scan = spectrum_idx as i32 + 1;
        let title = format!("r{}_scan={scan}", self.inputs.len() - 1);
        let comp = glycan();
        let mono_mz = Ion::of(&self.candidates[cand], rt).mono_mz;
        self.spectra.push(Spectrum {
            title: title.clone(),
            precursor_mz: mono_mz + f64::from(isotope) * ISOTOPE / f64::from(CHARGE),
            precursor_charge: Some(i32::from(CHARGE)),
            rt_seconds: Some(rt),
            scan: Some(scan),
            ..Spectrum::default()
        });
        let matched = PsmMatch {
            spectrum_idx,
            candidate_idxs: vec![cand as u32].into(),
            charge_used: CHARGE,
            mass_error_ppm: 0.0,
            score: 10.0,
            rank_score: 10.0,
            edge_score: 0,
            activation_method: None,
            features: PsmFeatures::default(),
            isotope_offset: isotope,
            precursor_mz_override: None,
            co_isolated: false,
            site_evidence: None,
            tie_key: 0,
        };
        let glycan_key = GlycoPsmKey {
            spectrum_idx,
            glycan_mass: comp.mass,
            glycan: Some(comp),
            glycan_source: Source::Db,
            oxonium_summed_frac: 0.0,
            n_core_oxonium_ions: 0,
            y_ladder_intensity_score: 0.0,
            y_hit_frac: 0.0,
            partial_glycan_by: 0.0,
            y0y1_anchor_score: 0.0,
            sialic_consistency: 0.0,
            core_y_hits: 0,
            backbone_mass: 0.0,
            cz_hyperscore: 0.0,
            cz_intensity: 0.0,
            cz_explained: 0.0,
            cz_chance_llr: 0.0,
        };
        self.results.push(GlycoSpectrumResult {
            spectrum_idx,
            hits: vec![FullGlycoPsm {
                glycan_key,
                psm: matched,
            }],
        });
        let (id, mut accepted) = psm(&format!("{title}_glyco_{scan}_1"), 0.001);
        accepted.score = Some(self.scores.get(&cand).copied().unwrap_or(1.0));
        if self.candidates[cand].is_decoy {
            self.psms.decoys.insert(id, accepted);
        } else {
            self.psms.targets.insert(id, accepted);
        }
        let input = self.inputs.last_mut().unwrap();
        input.end = self.spectra.len();
        input.contexts.push(ScanContext {
            id: title,
            faims_cv,
            ..ScanContext::default()
        });
    }

    /// The rows of `.glyco.lfq.tsv` by column name.
    fn quantify(self, flags: &[&str]) -> Vec<HashMap<String, String>> {
        let dir = tempfile::tempdir().unwrap();
        let cli = cli(dir.path(), flags);
        let collector = collector(&cli, self.inputs);
        let index = SearchIndex {
            db: ProteinDb::new(),
            has_alternative_entries: false,
            decoy_prefix: "XXX".into(),
            decoy_suffix: None,
        };
        let searched = Searched {
            spectra: &self.spectra,
            results: &self.results,
            candidates: &self.candidates,
            index: &index,
            rescored: &self.psms,
        };
        let pin = dir.path().join("study.glyco.pin");
        run(&pin, &searched, &collector.run_ms1(), &cli).unwrap();
        let text = std::fs::read_to_string(dir.path().join("study.glyco.lfq.tsv")).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
        lines
            .map(|l| {
                let cells = l.split('\t').map(str::to_string);
                header.iter().map(|h| h.to_string()).zip(cells).collect()
            })
            .collect()
    }
}

fn number(row: &HashMap<String, String>, column: &str) -> f64 {
    row[column].parse().unwrap_or(f64::NAN)
}

#[test]
fn the_area_does_not_depend_on_the_isotope_the_precursor_was_matched_at() {
    let cand = candidate(b"NGTVAK", false);
    let mut study = Study::default();
    study.add_run(scans(&[Ion::of(&cand, 100.0)], 200));
    study.candidates.push(cand);
    for isotope in 0..=2 {
        study.identify(0, 97.0, isotope, None);
    }
    let rows = study.quantify(&[]);
    assert_eq!(rows.len(), 3);
    let areas: Vec<f64> = rows.iter().map(|r| number(r, "Area")).collect();
    assert!(areas[0] > 0.0, "{areas:?}");
    for a in &areas {
        assert!((a / areas[0] - 1.0).abs() < 1e-9, "{areas:?}");
    }
}

/// The area of a glycopeptide seen at -40 V only, with or without scans at -60 V between.
fn area_at_40_volts(other_voltage: bool) -> f64 {
    let cand = candidate(b"NGTVAK", false);
    let survey = scans(&[Ion::of(&cand, 100.0)], 200)
        .into_iter()
        .enumerate()
        .filter(|(i, _)| other_voltage || i % 2 == 0)
        .map(|(i, mut scan)| {
            if i % 2 == 0 {
                scan.faims_cv = Some(-40.0);
            } else {
                scan.faims_cv = Some(-60.0);
                scan.peaks.clear();
            }
            scan
        })
        .collect();
    let mut study = Study::default();
    study.add_run(survey);
    study.candidates.push(cand);
    study.identify(0, 97.0, 0, Some(-40.0));
    let rows = study.quantify(&[]);
    assert_eq!(rows.len(), 1);
    number(&rows[0], "Area")
}

#[test]
fn a_glycopeptide_is_traced_in_the_survey_scans_of_its_own_faims_voltage() {
    let alone = area_at_40_volts(false);
    let interleaved = area_at_40_volts(true);
    assert!(alone > 0.0, "{alone}");
    assert!(
        (interleaved / alone - 1.0).abs() < 1e-9,
        "{interleaved} with a second voltage, {alone} without"
    );
}

#[test]
fn a_transfer_is_traced_only_where_the_run_has_scans_at_its_faims_voltage() {
    let run = |voltages: &'static [Option<f32>]| {
        let scans = voltages
            .iter()
            .map(|&faims_cv| Ms1Scan {
                faims_cv,
                ..Ms1Scan::default()
            })
            .collect();
        let input = Input {
            scans,
            ..Input::default()
        };
        let dir = tempfile::tempdir().unwrap();
        let collector = collector(&cli(dir.path(), &[]), vec![input]);
        let series = measure::Series::load(&collector.run_ms1()[0]).unwrap();
        move |cv: Option<f32>| series.at(cv).map(|ms1| ms1.len())
    };
    let without = run(&[None, None]);
    assert_eq!((without(None), without(Some(-40.0))), (Some(2), Some(2)));
    let one = run(&[Some(-40.0), Some(-40.0)]);
    assert_eq!((one(None), one(Some(-40.0))), (Some(2), Some(2)));
    assert_eq!(one(Some(-60.0)), None);
    let two = run(&[Some(-40.0), Some(-60.0), Some(-40.0)]);
    assert_eq!((two(Some(-40.0)), two(Some(-60.0))), (Some(2), Some(1)));
    assert_eq!((two(None), two(Some(-50.0))), (None, None));
}

/// An ion of the fixture target at `mono_mz`.
fn fixture_ion(mono_mz: f64, apex_rt: f64) -> Ion {
    Ion {
        mono_mz,
        envelope: target(mono_mz, CHARGE, apex_rt).envelope,
        apex_rt,
    }
}

/// The measured row of the fixture target in run 0, identified by an MS2 scan at `ms2_rt`.
fn donor_row(runs: &[RunMs1<'_>], settings: &Settings, ms2_rt: f64) -> Vec<FeatureRow> {
    let donor = vec![target(800.0, CHARGE, ms2_rt)];
    let (_, measured) = measure(&donor, runs, settings, "identified").unwrap();
    let rows = feature_rows(donor, measured, settings);
    assert!(rows[0].feature.is_some(), "the donor has no feature");
    rows
}

fn transfer_of(donor: &Target, predicted_rt: f64) -> Target {
    let mut t = donor.clone();
    t.run_idx = 1;
    t.evidence = Evidence::Transferred;
    t.anchor_rt = predicted_rt;
    t.window_s = 10.0;
    t.search_s = 60.0;
    t.donor = Some(0);
    t
}

#[test]
fn a_donor_window_predicted_at_its_own_apex_is_not_shifted() {
    let dir = tempfile::tempdir().unwrap();
    let input = Input {
        scans: scans(&[fixture_ion(800.0, 500.0)], 1000),
        ..Input::default()
    };
    let collector = collector(&cli(dir.path(), &[]), vec![input]);
    let runs = collector.run_ms1();
    let settings = settings();
    let rows = donor_row(&runs, &settings, 490.0);
    let apex_rt = rows[0].feature.as_ref().unwrap().apex_rt;
    let transfer = transfer_of(&rows[0].target, apex_rt);
    let refs = build_match_references(&rows, &[transfer], &runs, &settings).unwrap();
    let reference = &refs[&0].target;
    let ms1 = runs[0].load().unwrap();
    let predicted = reference.window_start(apex_rt);
    let found = matching::best_match(&ms1, reference, predicted, 60.0, settings.params.tol)
        .expect("a scored window");
    assert_eq!(
        found.features[7], 0.0,
        "the donor's own window is off its prediction: {found:?}"
    );
}

#[test]
fn a_decoy_twin_is_matched_against_the_donor_peak_as_its_target_is() {
    let dir = tempfile::tempdir().unwrap();
    let settings = settings();
    let twin_mz = 800.0 + settings.params.decoy_mz_shift;
    let donor = Input {
        scans: scans(&[fixture_ion(800.0, 500.0)], 1000),
        ..Input::default()
    };
    let same_peak_at_both = Input {
        scans: scans(
            &[fixture_ion(800.0, 520.0), fixture_ion(twin_mz, 520.0)],
            1000,
        ),
        ..Input::default()
    };
    let collector = collector(&cli(dir.path(), &[]), vec![donor, same_peak_at_both]);
    let runs = collector.run_ms1();
    let rows = donor_row(&runs, &settings, 498.0);
    let transfers = [transfer_of(&rows[0].target, 515.0)];
    let refs = build_match_references(&rows, &transfers, &runs, &settings).unwrap();
    let (_, measured) = measure_transfers(&transfers, &refs, &runs, &settings).unwrap();
    let score = measured[0].match_score.expect("a match score");
    let twin = measured[0].decoy_match.expect("a decoy match score");
    assert!(
        (score - twin).abs() < 1e-4,
        "one peak shape scores {score} for the target and {twin} for its decoy"
    );
}

/// The transferred rows of a two-run study in which 50 glycopeptides are identified in both
/// runs, and 24 targets and `n_decoys` decoys only in the first, though the second has them.
/// The PSMs of the targets score 1 and those of the decoys `decoy_score`.
fn transferred_rows(n_decoys: usize, decoy_score: f64) -> Vec<HashMap<String, String>> {
    const SHARED: usize = 50;
    const TARGETS: usize = SHARED + 24;
    let mut study = Study::default();
    for i in 0..TARGETS + n_decoys {
        let mut sequence = b"NGT".to_vec();
        sequence.extend(vec![b'A'; i % 9]);
        sequence.extend(vec![b'V'; i / 9]);
        study.candidates.push(candidate(&sequence, i >= TARGETS));
        if i >= TARGETS {
            study.scores.insert(i, decoy_score);
        }
    }
    let apex = |i: usize, run: usize| 200.0 + 15.0 * i as f64 + 5.0 * run as f64;
    for run in 0..2 {
        let ions: Vec<Ion> = study
            .candidates
            .iter()
            .enumerate()
            .map(|(i, cand)| Ion::of(cand, apex(i, run)))
            .collect();
        study.add_run(scans(&ions, 1700));
        let identified = [study.candidates.len(), SHARED][run];
        for i in 0..identified {
            study.identify(i, apex(i, run) - 2.0, 0, None);
        }
    }
    let rows = study.quantify(&["--mbr"]);
    let identified = |r: &&HashMap<String, String>| r["Evidence"] == "Identified";
    assert_eq!(rows.iter().filter(identified).count(), SHARED + TARGETS);
    rows.into_iter()
        .filter(|r| r["Evidence"] == "Transferred")
        .collect()
}

#[test]
fn a_transfer_needs_a_donor_that_outranks_the_decoys() {
    let accepted =
        |rows: &[HashMap<String, String>]| rows.iter().filter(|r| r["Accepted"] == "1").count();
    let alone = transferred_rows(0, 1.0);
    assert_eq!((alone.len(), accepted(&alone)), (24, 24));
    let better_than_decoys = transferred_rows(6, 0.5);
    assert_eq!(
        (better_than_decoys.len(), accepted(&better_than_decoys)),
        (24, 24)
    );
    for (a, b) in alone.iter().zip(&better_than_decoys) {
        for column in ["Peptide", "AnchorRT", "ApexRT", "Area"] {
            assert_eq!(a[column], b[column], "{column}");
        }
    }
    assert!(transferred_rows(6, 1.0).is_empty());
}
