use super::*;
use crate::cli::{ImModel, Ms2Model, PredictPlan, PredictProperty, RtModel};

fn spectrum(title: &str, scan: i32, rt_min: f64) -> Spectrum {
    Spectrum {
        title: title.to_string(),
        precursor_mz: 500.0,
        precursor_intensity: None,
        precursor_charge: Some(2),
        rt_seconds: Some(rt_min * 60.0),
        scan: Some(scan),
        peaks: vec![(100.0, 1.0)],
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    }
}

fn plan(predict: &[PredictProperty], predictor: &[&str]) -> PredictPlan {
    let choices: Vec<_> = predictor
        .iter()
        .map(|s| crate::cli::parse_predictor(s).unwrap())
        .collect();
    PredictPlan::resolve(predict, &choices).unwrap()
}

#[test]
fn an_ion_mobility_plan_loads_only_the_ccs_graph_of_one_peptdeep_source() {
    use PredictProperty::{Im, Ms2, Rt};
    let p = plan(&[Rt, Ms2, Im], &["im=peptdeep"]);
    assert_eq!(
        p,
        PredictPlan {
            rt: Some(RtModel::Andes),
            ms2: Some(Ms2Model::Andes),
            im: Some(ImModel::PeptDeep),
            novo: false,
        }
    );
    let only_ccs = Graphs {
        rt: false,
        ms2: false,
        ccs: true,
    };
    assert_eq!(
        blocks(&p),
        vec![Block::AndesRt, Block::AndesMs2, Block::PeptDeep(only_ccs)]
    );
}

#[test]
fn ion_mobility_uses_the_bundled_andes_ccs_source_by_default() {
    use PredictProperty::{Im, Ms2, Rt};
    let p = plan(&[Rt, Ms2, Im], &[]);
    assert_eq!(p.im, Some(ImModel::Andes));
    assert_eq!(
        blocks(&p),
        vec![Block::AndesRt, Block::AndesMs2, Block::AndesIm]
    );
    assert_eq!(blocks(&plan(&[Im], &["im=andes"])), vec![Block::AndesIm]);
}

#[test]
fn sources_keep_the_column_order_of_the_old_model_values() {
    use PredictProperty::{Im, Ms2, Rt};
    assert!(blocks(&plan(&[PredictProperty::None], &[])).is_empty());
    assert_eq!(
        blocks(&plan(&[Ms2, Rt, Rt], &[])),
        vec![Block::AndesRt, Block::AndesMs2]
    );
    let all = Graphs {
        rt: true,
        ms2: true,
        ccs: true,
    };
    assert_eq!(
        blocks(&plan(
            &[Rt, Ms2, Im],
            &["rt=peptdeep", "ms2=peptdeep", "im=peptdeep"]
        )),
        vec![Block::PeptDeep(all)]
    );
    let ms2_only = Graphs {
        rt: false,
        ms2: true,
        ccs: false,
    };
    assert_eq!(
        blocks(&plan(&[Rt, Ms2], &["rt=deeplc", "ms2=peptdeep"])),
        vec![Block::PeptDeep(ms2_only), Block::DeepLc]
    );
}

#[test]
fn rows_locate_their_spectrum_by_spec_id_and_scan() {
    let spectra = vec![
        spectrum("run.10.10.2", 10, 1.0),
        spectrum("", 11, 2.0),
        spectrum("a_b", 12, 3.0),
    ];
    let b = spectrum_bases(&spectra);
    assert_eq!(locate(&b, &spectra, "run.10.10.2_10_1", 10), 0);
    assert_eq!(locate(&b, &spectra, "run.10.10.2_10_2_1", 10), 0);
    assert_eq!(locate(&b, &spectra, "scan=11_11_1", 11), 1);
    assert_eq!(locate(&b, &spectra, "a_b_12_1_0", 12), 2);
    assert_eq!(locate(&b, &spectra, "run.10.10.2_10_1", 9), NONE);
    assert_eq!(locate(&b, &spectra, "other_5_1", 5), NONE);
}

#[test]
fn unlocated_and_peakless_rows_get_no_prediction_of_a_located_row() {
    let mut empty = spectrum("run.11.11.2", 11, 2.0);
    empty.peaks.clear();
    let spectra = vec![spectrum("run.10.10.2", 10, 1.0), empty];
    let row = |spec: u32, form: u32| PinRow {
        spec,
        form,
        charge: 2,
        decoy: false,
        score: 0.0,
        rich_ion_llr: f32::NAN,
    };
    let rows = [row(0, 7), row(NONE, 7), row(1, 7), row(0, 8)];
    let fz_ix = FxHashMap::from_iter([((7u32, 2u8), 0u32)]);
    assert_eq!(
        prediction_of_rows(&rows, &spectra, &fz_ix),
        [0, NONE, NONE, NONE]
    );
}

#[test]
fn row_charge_recovers_a_charge_beyond_the_columns() {
    let mz = 500.0;
    let exp = |z: f64| Some(z * (mz - model::PROTON));
    assert_eq!(row_charge(Some(3), (2, 4), exp(3.0), Some(mz)), 3);
    assert_eq!(row_charge(Some(4), (2, 4), exp(6.0), Some(mz)), 6);
    assert_eq!(row_charge(Some(2), (2, 4), exp(1.0), Some(mz)), 1);
    assert_eq!(row_charge(Some(4), (2, 4), exp(4.0), Some(mz)), 4);
    assert_eq!(row_charge(Some(4), (2, 4), Some(3456.789), Some(mz)), 4);
    assert_eq!(row_charge(Some(4), (2, 4), None, Some(mz)), 4);
    assert_eq!(row_charge(Some(4), (2, 4), exp(6.0), None), 4);
    assert_eq!(row_charge(None, (2, 4), exp(6.0), Some(mz)), 0);
}

#[test]
fn anchors_are_confident_best_rows_per_file() {
    let mut rows = Vec::new();
    for s in 0..40u32 {
        rows.push(PinRow {
            spec: s,
            form: 0,
            charge: 2,
            decoy: s == 39,
            score: 100.0 - s as f64,
            rich_ion_llr: f32::NAN,
        });
        rows.push(PinRow {
            spec: s,
            form: 0,
            charge: 2,
            decoy: false,
            score: 0.0,
            rich_ion_llr: f32::NAN,
        });
    }
    let a = anchor_rows(&rows, 1, &|_| 0, &|_| true);
    assert_eq!(a.len(), 1);
    assert_eq!(a[0].0.len(), 39);
    assert_eq!(a[0].1, CalibrationScore::Search);
    assert!(a[0].0.iter().all(|&i| i % 2 == 0 && !rows[i].decoy));
}

#[test]
fn a_run_without_confident_scores_takes_its_anchors_from_the_rich_ion_llr() {
    let rows: Vec<PinRow> = (0..200u32)
        .map(|s| PinRow {
            spec: s,
            form: s,
            charge: 2,
            decoy: s % 4 == 0,
            score: 1.0,
            rich_ion_llr: if s % 4 == 0 { -1.0 } else { s as f32 },
        })
        .collect();
    let a = anchor_rows(&rows, 1, &|_| 0, &|_| true);
    assert_eq!(a[0].1, CalibrationScore::RichIonLlr);
    assert_eq!(a[0].0.len(), 150);
    assert!(a[0].0.windows(2).all(|w| w[0] < w[1]));
    assert!(a[0].0.iter().all(|&i| !rows[i].decoy));
}

#[test]
fn rows_without_a_usable_retention_time_do_not_decide_the_ranking() {
    let rows: Vec<PinRow> = (0..200u32)
        .map(|s| PinRow {
            spec: s,
            form: s,
            charge: 2,
            decoy: s >= 30 && s % 4 == 0,
            score: if s < 30 { 10.0 } else { 1.0 },
            rich_ion_llr: match s {
                0..30 => f32::NAN,
                _ if s % 4 == 0 => -1.0,
                _ => s as f32,
            },
        })
        .collect();
    let all = anchor_rows(&rows, 1, &|_| 0, &|_| true);
    assert_eq!(all[0].1, CalibrationScore::RichIonLlr);
    let a = anchor_rows(&rows, 1, &|_| 0, &|i| i < 30);
    assert_eq!(a[0].1, CalibrationScore::Search);
    assert_eq!(a[0].0, (0..30).collect::<Vec<_>>());
}

#[test]
fn an_anchor_is_calibrated_without_its_own_retention_time() {
    let anchors: Vec<(f64, f64)> = (0..90)
        .map(|i| (i as f64, if i == 45 { 90.0 } else { i as f64 }))
        .collect();
    let folds: Vec<usize> = (0..90).map(|i| i % RT_FOLDS).collect();
    let held = cross_fit_calibrations(&anchors, &folds);
    for (k, cal) in held.iter().enumerate() {
        let outside: Vec<(f64, f64)> = anchors
            .iter()
            .zip(&folds)
            .filter(|&(_, &fold)| fold != k)
            .map(|(&pt, _)| pt)
            .collect();
        assert_eq!(cal, &RtCalibration::fit(&outside));
    }
    let full = RtCalibration::fit(&anchors).unwrap();
    let own = held[folds[45]].as_ref().unwrap();
    assert!((own.apply(45.0) - 45.0).abs() < 1e-9);
    assert!(full.apply(45.0) > 50.0, "{}", full.apply(45.0));
}

/// A table with one row per peptide of `peptides`, in that order, each its own form.
fn table_of(peptides: &[String]) -> PinTable {
    PinTable {
        rows: (0..peptides.len() as u32)
            .map(|f| PinRow {
                spec: f,
                form: f,
                charge: 2,
                decoy: false,
                score: 1.0,
                rich_ion_llr: f32::NAN,
            })
            .collect(),
        forms: peptides
            .iter()
            .map(|p| onnx_infer::predictors::form::parse_peptide(p).unwrap())
            .collect(),
        peptide_col: 0,
    }
}

/// The folds of `table`'s rows, each taken as an anchor.
fn folds_of(table: &PinTable) -> Vec<usize> {
    let anchors: Vec<(usize, f64, f64)> = (0..table.rows.len()).map(|i| (i, 0.0, 0.0)).collect();
    anchor_folds(table, &anchors)
}

#[test]
fn another_peptide_in_the_pin_leaves_the_folds_of_the_anchors_as_they_are() {
    let residues = ["A", "D", "E", "F", "G", "H", "L", "N", "S", "T", "V", "Y"];
    let peptides: Vec<String> = residues
        .iter()
        .flat_map(|a| residues.iter().map(move |b| format!("K.{a}{b}PEPTLDEK.A")))
        .collect();
    let folds = folds_of(&table_of(&peptides));
    for k in 0..RT_FOLDS {
        let n = folds.iter().filter(|&&f| f == k).count();
        assert!(
            n > peptides.len() / 5,
            "fold {k} holds {n} of {}",
            peptides.len()
        );
    }

    let mut with_another = vec!["K.WWWWWWWK.A".to_string()];
    with_another.extend(peptides);
    assert_eq!(folds_of(&table_of(&with_another))[1..], folds);
}

#[test]
fn a_peptidoform_is_told_from_its_modified_form_but_not_from_its_isoleucine_twin() {
    let fold = |p: String| rt_fold(&onnx_infer::predictors::form::parse_peptide(&p).unwrap().0);
    let residues = ["A", "D", "E", "F", "G", "H", "L", "N", "S", "T", "V", "Y"];
    assert!(residues
        .iter()
        .all(|a| fold(format!("K.{a}MPEPTLDEK.A")) == fold(format!("K.{a}MPEPTIDEK.A"))));
    assert!(residues
        .iter()
        .any(|a| fold(format!("K.{a}MPEPTLDEK.A")) != fold(format!("K.{a}M+15.99491PEPTLDEK.A"))));
}

#[test]
fn impute_uses_the_median_of_scored_rows() {
    let mut col = vec![1.0, f64::NAN, 3.0, 100.0, 2.0];
    let miss = vec![false, true, false, true, false];
    impute_median(&mut col, &miss);
    assert_eq!(col, vec![1.0, 2.0, 3.0, 2.0, 2.0]);
}

#[test]
fn split_before_field_matches_split_and_join() {
    for line in ["a\tb\tc\td", "a\t\t\tb", "\ta\tb", "a\tb\t"] {
        let x: Vec<&str> = line.split('\t').collect();
        for k in 0..x.len() {
            assert_eq!(
                split_before_field(line, k),
                Some((x[..k].join("\t").as_str(), x[k..].join("\t").as_str())),
                "{line:?} k {k}"
            );
        }
        assert_eq!(split_before_field(line, x.len()), None);
    }
}

#[test]
fn values_format_compactly() {
    let mut s = String::new();
    for v in [
        0.0,
        1.0,
        0.5,
        0.123456789,
        12.3456789,
        1234.56789,
        1e-7,
        2.5e7,
        -0.25,
    ] {
        push_value(&mut s, v);
        s.push(' ');
    }
    assert_eq!(
        s.trim_end(),
        "0 1 0.500000 0.123457 12.3457 1234.57 1.00000e-7 25000000 -0.250000"
    );
}

#[test]
fn the_table_of_a_pin_describes_it_after_columns_are_added() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let mut text =
        String::from("SpecId\tLabel\tScanNr\tRawScore\tcharge2\tcharge3\tPeptide\tProteins\n");
    let mut spectra = Vec::new();
    let peptides = [
        "K.AEFVEVTK.L",
        "K.YLYEIAR.R",
        "K.AEFVEVTK.L",
        "R.HPEYAVSVLLR.L",
    ];
    for (i, p) in peptides.iter().enumerate() {
        let scan = i as i32 + 1;
        let title = format!("t.{scan}");
        spectra.push(spectrum(&title, scan, 10.0 + i as f64));
        let (z2, z3) = if i % 2 == 0 { (1, 0) } else { (0, 1) };
        text.push_str(&format!(
            "{title}_{scan}_1\t1\t{scan}\t{}\t{z2}\t{z3}\t{p}\tP1\n",
            5 - i
        ));
    }
    std::fs::write(&pin, &text).unwrap();
    let cols = vec!["a_x".to_string(), "a_y".to_string()];
    let mut table = read_pin(&pin, &spectra, &cols).unwrap();
    write_pin(&pin, &table, &cols, &[vec![1.0; 4], vec![2.0; 4]]).unwrap();
    table.peptide_col += cols.len();
    let fresh = read_pin(&pin, &spectra, &["b".to_string()]).unwrap();
    assert_eq!(table.peptide_col, fresh.peptide_col);
    assert_eq!(table.rows.len(), fresh.rows.len());
    for (a, b) in table.rows.iter().zip(&fresh.rows) {
        assert_eq!(
            (a.spec, a.form, a.charge, a.decoy, a.score.to_bits()),
            (b.spec, b.form, b.charge, b.decoy, b.score.to_bits())
        );
    }
    let forms = |t: &PinTable| -> Vec<Form> { t.forms.iter().map(|f| f.0.clone()).collect() };
    assert_eq!(forms(&table), forms(&fresh));
    assert!(check_new_columns(&pin, &cols).is_err());
    assert!(check_new_columns(&pin, &["b".to_string()]).is_ok());
}

#[test]
fn pin_gets_native_rt_columns_before_peptide() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("x.pin");
    let peptides = [
        "K.LGEYGFQNALIVR.Y",
        "K.AEFVEVTK.L",
        "R.HPEYAVSVLLR.L",
        "K.YLYEIAR.R",
        "K.SLHTLFGDELCK.V",
    ];
    let mut text = String::from("SpecId\tLabel\tScanNr\tRawScore\tcharge2\tPeptide\tProteins\n");
    let mut spectra = Vec::new();
    for i in 0..60 {
        let p = peptides[i % peptides.len()];
        let scan = i as i32 + 1;
        let title = format!("t.{scan}");
        spectra.push(spectrum(&title, scan, 10.0 + i as f64));
        let decoy = i >= 55;
        text.push_str(&format!(
            "{title}_{scan}_1\t{}\t{scan}\t{}\t1\t{p}\tP1\n",
            if decoy { -1 } else { 1 },
            200 - i
        ));
    }
    std::fs::write(&pin, &text).unwrap();
    let preds = Predictors {
        sources: vec![Source {
            pred: Box::new(NativeRt::from_bytes(ANDES_RT_WEIGHTS).unwrap()),
            sessions: Vec::new(),
            rt: true,
            ms2: false,
            ccs: false,
        }],
        tol: FragmentTolerance::Ppm(20.0),
        threads: 2,
        batch: 7,
        dia: false,
    };
    preds
        .add_to_pin(
            &pin,
            &spectra,
            crate::dia::Runs::new(&[spectra.len()], &[]),
            false,
        )
        .unwrap();
    let out = std::fs::read_to_string(&pin).unwrap();
    let mut lines = out.lines();
    assert_eq!(
        lines.next().unwrap(),
        "SpecId\tLabel\tScanNr\tRawScore\tcharge2\tandesrt_rt_diff\tandesrt_predicted_rt\t\
         andesrt_missing\tPeptide\tProteins"
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 60);
    for r in &rows {
        assert_eq!(r.len(), 10);
        assert_eq!(r[7], "0");
        let d: f64 = r[5].parse().unwrap();
        assert!(d.is_finite() && d >= 0.0);
    }
    assert!(!dir.path().join("x.pin.predict.tmp").exists());
    assert!(preds
        .add_to_pin(
            &pin,
            &spectra,
            crate::dia::Runs::new(&[spectra.len()], &[]),
            false
        )
        .is_err());

    std::fs::write(&pin, &text).unwrap();
    for s in &mut spectra {
        s.rt_seconds = None;
    }
    preds
        .add_to_pin(
            &pin,
            &spectra,
            crate::dia::Runs::new(&[spectra.len()], &[]),
            false,
        )
        .unwrap();
    let out = std::fs::read_to_string(&pin).unwrap();
    let mut lines = out.lines();
    assert_eq!(
        lines.next().unwrap(),
        "SpecId\tLabel\tScanNr\tRawScore\tcharge2\tandesrt_rt_diff\tandesrt_predicted_rt\t\
         andesrt_missing\tPeptide\tProteins"
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 60);
    for r in &rows {
        assert_eq!((r[5], r[6], r[7]), ("0", "0", "1"));
    }
}
