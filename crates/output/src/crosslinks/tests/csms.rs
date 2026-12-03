use arrow::array::Array;

use super::*;
use crate::versioned::column;

fn side(peptide: &str, site: u32, decoy: bool) -> XlCsmSide {
    XlCsmSide {
        peptide: peptide.into(),
        peptidoform: peptide.into(),
        site,
        site_kind: "K".into(),
        site_margin: Some(4.5),
        proteins: "P1;P2".into(),
        decoy,
        score: Some(12.0),
    }
}

#[test]
fn matches_round_trip_with_their_runs_sides_and_missing_values() {
    let t = tempfile::tempdir().unwrap();
    let p = t.path().join("s.xl.csms.parquet");
    let target = XlCsmRow {
        run: "run1".into(),
        spectrum: "run1.1234.1234.3".into(),
        spec_id: "xl7".into(),
        scan: Some(1234),
        rt_s: Some(1834.5),
        charge: 3,
        precursor_mass: 2400.123,
        mono_mz: 801.048,
        isotope: 1,
        precursor_err_ppm: -1.2,
        crosslinker: "DSSO".into(),
        class: "TT".into(),
        link: "intra".into(),
        pair_kind: "full".into(),
        pair_score: 30.5,
        score: Some(1.25),
        score_source: "percolator".into(),
        search_score: Some(30.5),
        q_value: Some(0.004),
        formula: [120, 190, 34, 40, 1],
        alpha: side("PEPKTIDE", 4, false),
        beta: side("AKR", 2, false),
        residue_pair: "P1:10 -- P1:40".into(),
        protein_pair: "P1 -- P1".into(),
        residue_pair_q: Some(0.002),
        protein_pair_q: None,
    };
    let decoy = XlCsmRow {
        run: "run2".into(),
        scan: None,
        rt_s: None,
        score: None,
        q_value: None,
        alpha: XlCsmSide {
            site_margin: None,
            score: None,
            ..side("EDITKPEP", 5, true)
        },
        residue_pair_q: None,
        ..target.clone()
    };
    write_xl_csms(&p, &[target, decoy]).unwrap();
    let back = read_xl_csms(&p).unwrap();
    assert_eq!(back.meta.get(TABLE.key).map(String::as_str), Some("1.0"));
    let b = &back.batches[0];
    assert_eq!(b.num_rows(), 2);
    assert_eq!(b.num_columns(), schema().fields().len());
    let run = column::<StringArray>(b, "run", &p).unwrap();
    let scan = column::<Int32Array>(b, "scan", &p).unwrap();
    let rt = column::<Float64Array>(b, "rt_s", &p).unwrap();
    let q = column::<Float64Array>(b, "q_value", &p).unwrap();
    let site = column::<UInt32Array>(b, "alpha_site", &p).unwrap();
    let decoy = column::<BooleanArray>(b, "alpha_decoy", &p).unwrap();
    let margin = column::<Float64Array>(b, "alpha_site_margin", &p).unwrap();
    let beta = column::<StringArray>(b, "beta_peptide", &p).unwrap();
    let ppi_q = column::<Float64Array>(b, "protein_pair_q", &p).unwrap();
    let spec_id = column::<StringArray>(b, "spec_id", &p).unwrap();
    let carbon = column::<UInt32Array>(b, "formula_c", &p).unwrap();
    let sulfur = column::<UInt32Array>(b, "formula_s", &p).unwrap();
    assert_eq!(spec_id.value(0), "xl7");
    assert_eq!((carbon.value(1), sulfur.value(1)), (120, 1));
    assert_eq!((run.value(0), run.value(1)), ("run1", "run2"));
    assert_eq!(scan.value(0), 1234);
    assert!(scan.is_null(1));
    assert_eq!(rt.value(0), 1834.5);
    assert!(rt.is_null(1) && q.is_null(1));
    assert_eq!((site.value(0), site.value(1)), (4, 5));
    assert_eq!((decoy.value(0), decoy.value(1)), (false, true));
    assert_eq!(margin.value(0), 4.5);
    assert!(margin.is_null(1));
    assert_eq!(beta.value(1), "AKR");
    assert!(ppi_q.is_null(0));
}
