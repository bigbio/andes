//! The bundled andes-ccs weights against the PyTorch model they were exported from.
//!
//! `fixtures/andes_ccs_parity.tsv`: 387 held-out-sequence (peptidoform, charge) pairs, charges
//! 1 to 4, half of them modified, with the PyTorch prediction (`ccs_pred`, Å²) and the measured
//! precursor 1/K0 (`k0_label`, Vs/cm2) of the timsTOF ddaPASEF label set.

use std::path::PathBuf;

use onnx_infer::ccs::CcsModel;
use onnx_infer::predictors::ccs_to_k0;
use onnx_infer::rt::{RtPeptide, Scratch};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

struct Row {
    form: String,
    charge: u8,
    mz: f64,
    ccs: f32,
    k0: f64,
}

fn rows() -> Vec<Row> {
    let text = std::fs::read_to_string(root().join("fixtures/andes_ccs_parity.tsv"))
        .expect("parity fixture");
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Row {
                form: f[0].to_string(),
                charge: f[1].parse().expect("charge"),
                mz: f[2].parse().expect("mz"),
                ccs: f[3].parse().expect("ccs_pred"),
                k0: f[4].parse().expect("k0_label"),
            }
        })
        .collect()
}

fn model() -> CcsModel {
    CcsModel::load(root().join("../../resources/predictors/andes_ccs.accs")).expect("weights")
}

#[test]
fn bundled_ccs_weights_reproduce_the_pytorch_predictions() {
    let m = model();
    assert_eq!(m.max_charge(), 6);
    let rows = rows();
    assert_eq!(rows.len(), 387);
    let mut s = Scratch::default();
    let mut worst = 0.0f32;
    for r in &rows {
        let p = RtPeptide::from_proforma(&r.form).unwrap_or_else(|| panic!("parse {}", r.form));
        let got = m
            .predict_with(&p, r.charge, &mut s)
            .unwrap_or_else(|| panic!("unsupported {} {}", r.form, r.charge));
        assert!(got.is_finite(), "non-finite CCS for {} {}", r.form, r.charge);
        worst = worst.max((got - r.ccs).abs() / r.ccs);
    }
    assert!(worst < 1e-4, "largest relative difference {worst}");
}

#[test]
fn predicted_mobility_is_within_two_percent_of_the_measured_one() {
    let m = model();
    let mut err: Vec<f64> = rows()
        .iter()
        .map(|r| {
            let p = RtPeptide::from_proforma(&r.form).expect("parse");
            let ccs = m.predict(&p, r.charge).expect("supported");
            (ccs_to_k0(f64::from(ccs), r.mz, r.charge) - r.k0).abs() / r.k0
        })
        .collect();
    err.sort_by(f64::total_cmp);
    let median = err[err.len() / 2];
    assert!(median < 0.02, "median relative 1/K0 error {median}");
}

#[test]
fn charges_outside_the_trained_range_are_unsupported() {
    let m = model();
    let p = RtPeptide::from_proforma("PEPTIDEK").expect("parse");
    assert!(m.supports(&p, 1) && m.supports(&p, 6));
    assert!(!m.supports(&p, 0) && !m.supports(&p, 7));
    assert!(m.predict(&p, 0).is_none() && m.predict(&p, 7).is_none());
    let (z2, z3) = (m.predict(&p, 2).expect("z2"), m.predict(&p, 3).expect("z3"));
    assert!(z3 > z2, "CCS rises with charge: {z2} at 2+, {z3} at 3+");
}
