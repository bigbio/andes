use super::siblings::{
    at_supported_charges, charge_siblings, charge_support_summary, sibling_pairs,
    supported_charges,
};
use super::*;
use crate::dia::rt::PinTable;
use onnx_infer::predictors::form::{H2O, PROTON};

fn nominee(decoy: bool, llr: f64, ions: Vec<(f64, f32)>) -> Nominee {
    Nominee {
        run: 0,
        charge: 2,
        decoy,
        prec_mz: 500.0,
        pred_rt: 10.0,
        rt_missing: false,
        raw_rt: f64::NAN,
        apex_rt: 10.0,
        dia_llr: llr,
        mobility: f64::NAN,
        pred_k0: f64::NAN,
        ions,
        seq: "PEPTIDEK".into(),
        peptide: "-.PEPTIDEK.-".into(),
        proteins: "P1".into(),
        spec_id: "s_1_1".into(),
        xfer: false,
        confident: !decoy && llr > CONFIDENT_LLR,
        anchor_rt: f64::NAN,
    }
}

fn window(n_cycles: usize, ions: &[f64], on: std::ops::Range<usize>) -> (Vec<Vec<(f64, f32)>>, Vec<f64>) {
    let mut scans = Vec::new();
    let mut rt = Vec::new();
    for c in 0..n_cycles {
        let mut p: Vec<(f64, f32)> = vec![(150.0, 10.0), (999.0, 10.0)];
        if on.contains(&c) {
            let h = 1.0 + (5.0 - (c as f64 - 33.0).abs()).max(0.0);
            for (j, &mz) in ions.iter().enumerate() {
                p.push((mz, (1000.0 * h * (1.0 + j as f64)) as f32));
            }
        }
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        scans.push(p);
        rt.push(c as f64 * 0.02);
    }
    (scans, rt)
}

fn place(centre: f64, half: f64, mobility: Option<(u32, u32)>, first: u32) -> Place {
    Place {
        centre,
        iso: (centre - half, centre + half),
        mobility,
        k0: None,
        first,
    }
}

#[test]
fn window_of_picks_by_mz_then_mobility_and_breaks_ties_by_first_spectrum() {
    let slices = [
        place(500.0, 1.6, Some((600, 700)), 40),
        place(500.0, 1.6, Some((650, 750)), 10),
        place(500.0, 1.6, Some((700, 800)), 20),
        place(520.0, 1.6, Some((650, 750)), 5),
    ];
    assert_eq!(window_of(&slices, 500.2, 700.0), Some(1));
    assert_eq!(window_of(&slices, 500.2, 750.0), Some(2));
    assert_eq!(window_of(&slices, 500.2, 640.0), Some(0));
    assert_eq!(window_of(&slices, 500.2, 900.0), Some(2), "nearest slice when none holds it");
    assert_eq!(window_of(&slices, 500.2, f64::NAN), Some(1), "earliest of equal slices");
    let fenced = [place(500.0, 1.6, Some((600, 640)), 1), place(501.0, 1.6, Some((650, 700)), 2)];
    assert_eq!(window_of(&fenced, 500.2, 660.0), Some(1), "the window that holds it");
    assert_eq!(window_of(&fenced, 503.0, 660.0), None, "outside both isolation ranges");
    let astral = [place(512.0, 1.6, None, 30), place(500.0, 1.6, None, 7), place(503.0, 1.6, None, 3)];
    assert_eq!(window_of(&astral, 501.0, f64::NAN), Some(1));
    assert_eq!(window_of(&astral, 501.5, f64::NAN), Some(2), "a tie goes to the first spectrum");
    assert_eq!(window_of(&astral, 520.0, f64::NAN), None);
}

#[test]
fn a_precursor_inside_a_wide_isolation_window_is_placed_in_it() {
    let wide = [place(500.0, 10.0, None, 1), place(520.0, 10.0, None, 2)];
    assert_eq!(window_of(&wide, 503.0, f64::NAN), Some(0), "3 Th from the centre of a 20 Th window");
    assert_eq!(window_of(&wide, 509.9, f64::NAN), Some(0));
    assert_eq!(window_of(&wide, 512.5, f64::NAN), Some(1));
    assert_eq!(window_of(&wide, 531.0, f64::NAN), None, "above every window");
    let pasef = [
        place(612.5, 12.5, Some((300, 420)), 4),
        place(612.5, 12.5, Some((420, 540)), 9),
        place(637.5, 12.5, Some((300, 420)), 2),
    ];
    assert_eq!(window_of(&pasef, 621.0, 500.0), Some(1), "the m/z window, then the mobility slice");
    assert_eq!(window_of(&pasef, 630.0, 350.0), Some(2));
    let asym = [Place { centre: 700.0, iso: (699.0, 712.0), mobility: None, k0: None, first: 0 }];
    assert_eq!(window_of(&asym, 711.0, f64::NAN), Some(0), "asymmetric offsets");
    assert_eq!(window_of(&asym, 698.5, f64::NAN), None);
    let gap = [place(381.42325, 1.0, None, 1), place(383.42416, 1.0, None, 2)];
    assert_eq!(window_of(&gap, 382.4237, f64::NAN), Some(0), "inside the 0.9 mTh gap");
}

#[test]
fn isolation_range_uses_the_offsets_and_falls_back_to_the_window_layout() {
    let mut s = Spectrum {
        isolation_target_mz: Some(600.0),
        isolation_lower_offset: Some(12.5),
        isolation_upper_offset: Some(12.5),
        ..Default::default()
    };
    assert_eq!(isolation_range(&s), Some((587.5, 612.5)));
    assert_eq!(
        window_range(600.0, isolation_range(&s), &[590.0, 600.0, 604.0]),
        (587.5, 612.5),
        "explicit offsets stay authoritative"
    );
    s.isolation_upper_offset = None;
    assert_eq!(isolation_range(&s), None);
    let layout = [590.0, 600.0, 610.0, 630.0];
    assert_eq!(window_range(600.0, None, &layout), (595.0, 605.0));
    assert_eq!(window_range(590.0, None, &layout), (585.0, 595.0), "lower edge");
    assert_eq!(window_range(630.0, None, &layout), (620.0, 640.0), "upper edge");
    assert_eq!(
        window_range(600.0, None, &[600.0]),
        (f64::NEG_INFINITY, f64::INFINITY)
    );
    assert!(window_range(f64::NAN, None, &layout).0.is_nan());
}

#[test]
fn windows_without_offsets_leave_no_gap_between_uneven_centres() {
    let layout = [400.0, 402.0, 405.0];
    let ranges: Vec<(f64, f64)> = layout.iter().map(|&t| window_range(t, None, &layout)).collect();
    assert_eq!(ranges, [(399.0, 401.0), (401.0, 403.5), (403.5, 406.5)]);
    assert!(ranges.windows(2).all(|w| w[0].1 == w[1].0), "adjacent windows meet");
    let places: Vec<Place> = layout
        .iter()
        .zip(&ranges)
        .enumerate()
        .map(|(k, (&c, &r))| Place {
            centre: c,
            iso: r,
            mobility: None,
            k0: None,
            first: k as u32,
        })
        .collect();
    assert_eq!(window_of(&places, 403.4, f64::NAN), Some(1));
    assert_eq!(window_of(&places, 403.6, f64::NAN), Some(2));
}

fn test_geo_half3() -> Geometry {
    Geometry {
        width: 3.0,
        half: 3,
        coelute_half: 3,
        far_cycles: 3,
        ms1_half: 5,
        ms1_per_cycle: 1.0,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        ms1_ppm: DEFAULT_PRESENT_PPM,
    }
}

fn edge_features(on: std::ops::Range<usize>, rt_cal_cycle: usize, n_cycles: usize) -> RowFeatures {
    let mzs: Vec<f64> = (0..12).map(|j| 300.0 + 50.0 * j as f64).collect();
    let (scans, rt) = window(n_cycles, &mzs, on);
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ids: Vec<u32> = (0..n_cycles as u32).collect();
    let n = nominee(false, 20.0, mzs.iter().map(|&m| (m, 1.0)).collect());
    let rt_cal = rt[rt_cal_cycle];
    let t = trace(&w, &n, rt_cal, 1.0);
    let terms = [(2.0, -1.0); TOP_IONS];
    row_features(&w, &ids, &n, &t, &terms, &test_geo_half3(), rt_cal, rt_cal)
}

#[test]
fn a_run_without_ms1_scans_gets_the_missing_ms1_mass_error_not_zero() {
    let geo = test_geo_half3();
    let ms1_sd = 2.5;
    let mut out = vec![(0usize, edge_features(30..40, 35, 120))];
    ms1_absent(&mut out, ms1_sd, &geo);
    let got = out[0].1.vals[col_ix("p2_ms1_ppm")];
    let n = nominee(false, 20.0, vec![(300.0, 1.0)]);
    let empty = quant::Ms1RunIndex::new(vec![model::scan::Ms1Scan {
        rt: 0.0,
        ..Default::default()
    }]);
    let cols = ms1::ms1_columns(&empty, &n, 0.0, &[], &[], ms1_sd, geo.ms1_ppm, 5);
    assert!(got > 0.0);
    assert_eq!(got, cols[5] as f32, "the same value as an MS1 window without a match");
    let off = out[0].1.vals[col_ix("p2_ms1_off")];
    assert_eq!(off, ms1::MS1_OFF_MISSING as f32, "no MS1 apex, not an exact apex match");
    assert_eq!(cols[2], ms1::MS1_OFF_MISSING, "same apex offset as a window without a match");
}

#[test]
fn an_empty_ms1_run_gets_the_missing_apex_offset() {
    let n = nominee(false, 20.0, vec![(300.0, 1.0)]);
    let none = quant::Ms1RunIndex::new(Vec::new());
    let cols = ms1::ms1_columns(&none, &n, 0.0, &[], &[], 2.5, 20.0, 5);
    assert_eq!(cols[2], ms1::MS1_OFF_MISSING);
}

#[test]
fn lsum3_stays_bounded_when_the_best_cycle_is_the_first_of_the_run() {
    let f = edge_features(0..1, 0, 120);
    let v = |c: &str| f.vals[col_ix(c)];
    assert_eq!(v("p2_llr"), 24.0);
    assert_eq!(v("p2_lsum3"), (LLR_FLOOR + 24.0 - 12.0) as f32);
    let f = edge_features(119..120, 119, 120);
    assert_eq!(
        f.vals[col_ix("p2_lsum3")],
        (LLR_FLOOR + 24.0 - 12.0) as f32,
        "last cycle of the run"
    );
}

#[test]
fn lsum3_counts_the_best_cycle_once_at_the_trace_edge() {
    let f = edge_features(0..120, 33 + HALF_CYCLES, 200);
    let v = |c: &str| f.vals[col_ix(c)];
    assert_eq!(
        f.apex, 3,
        "the top at trace cycle 0 moves to the first cycle whose window fits"
    );
    assert_eq!(v("p2_llr"), 24.0);
    assert_eq!(v("p2_lsum3"), (24.0 + 24.0 + 24.0) as f32);
    let short_mid = edge_features(0..3, 1, 3);
    let v = |c: &str| short_mid.vals[col_ix(c)];
    assert_eq!(short_mid.apex, HALF_CYCLES);
    assert_eq!(
        v("p2_llr2"),
        LLR_FLOOR as f32,
        "no far cycle in a three-cycle run"
    );
    assert_eq!(
        v("p2_lsum3"),
        (24.0 + 24.0 + 24.0) as f32,
        "centre tie has both neighbours valid"
    );
    let short_edge = edge_features(0..3, 0, 3);
    let v = |c: &str| short_edge.vals[col_ix(c)];
    assert_eq!(short_edge.apex, HALF_CYCLES);
    assert_eq!(
        v("p2_llr2"),
        LLR_FLOOR as f32,
        "no far cycle in a three-cycle run"
    );
    assert_eq!(
        v("p2_lsum3"),
        (LLR_FLOOR + 24.0 + 24.0) as f32,
        "best at first cycle of a three-cycle run"
    );
}

#[test]
fn rows_without_an_rt_prediction_stay_out_of_the_ridge() {
    let mut noms: Vec<Nominee> = (0..200)
        .map(|i| {
            let mut n = nominee(false, 20.0, vec![(300.0, 1.0)]);
            n.pred_rt = i as f64 * 0.1;
            n.apex_rt = 1.0 + 0.9 * n.pred_rt;
            n
        })
        .collect();
    let clean: Vec<&Nominee> = noms.iter().collect();
    let (cal_clean, sigma_clean) = calibrate_rt(&clean);
    noms.extend((0..200).map(|i| {
        let mut n = nominee(false, 20.0, vec![(300.0, 1.0)]);
        n.pred_rt = 10.0;
        n.apex_rt = i as f64 * 0.3;
        n.rt_missing = true;
        n
    }));
    let all: Vec<&Nominee> = noms.iter().collect();
    let (cal_all, sigma_all) = calibrate_rt(&all);
    assert_eq!(&cal_all[..200], &cal_clean[..]);
    assert_eq!(sigma_all, sigma_clean, "and out of the RT prior's spread");
}

#[test]
fn pass2_llr_peaks_at_the_coeluting_cycle() {
    let mzs: Vec<f64> = (0..12).map(|j| 300.0 + 50.0 * j as f64).collect();
    let (scans, rt) = window(120, &mzs, 32..36);
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ids: Vec<u32> = (0..120).collect();
    let n = nominee(false, 20.0, mzs.iter().map(|&m| (m, 1.0)).collect());
    let rt_cal = rt[33];
    let t = trace(&w, &n, rt_cal, 1.0);
    let mut terms = [(2.0, -1.0); TOP_IONS];
    terms[11] = (1.0, -0.5);
    let f = row_features(&w, &ids, &n, &t, &terms, &test_geo_half3(), rt_cal, rt_cal);
    let v = |c: &str| f.vals[col_ix(c)];
    assert!(v("p2_rtstar") >= rt[30] as f32 && v("p2_rtstar") <= rt[36] as f32);
    assert_eq!(v("p2_n6"), 6.0);
    assert_eq!(v("p2_nall"), 12.0);
    assert!(v("p2_llr") > v("p2_llr2"));
    assert!(v("p2_cor") > 0.9);
}

#[test]
fn pass2_apex_is_the_intensity_top_not_the_first_present_cycle() {
    let mzs: Vec<f64> = (0..12).map(|j| 300.0 + 50.0 * j as f64).collect();
    let mut scans = Vec::with_capacity(120);
    let mut rt = Vec::with_capacity(120);
    for c in 0..120usize {
        let mut p: Vec<(f64, f32)> = vec![(150.0, 10.0), (999.0, 10.0)];
        if (30..=40).contains(&c) {
            let h = (10.0 - (c as f64 - 37.0).abs()).max(1.0);
            for (j, &mz) in mzs.iter().enumerate() {
                p.push((mz, (1000.0 * h * (1.0 + j as f64)) as f32));
            }
        }
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        scans.push(p);
        rt.push(c as f64 * 0.02);
    }
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ids: Vec<u32> = (0..120).collect();
    let n = nominee(false, 20.0, mzs.iter().map(|&m| (m, 1.0)).collect());
    let rt_cal = rt[33];
    let t = trace(&w, &n, rt_cal, 1.0);
    let terms = [(2.0, -1.0); TOP_IONS];
    let f = row_features(&w, &ids, &n, &t, &terms, &test_geo_half3(), rt_cal, rt_cal);
    let v = |c: &str| f.vals[col_ix(c)];
    assert_eq!(v("p2_rtstar"), rt[37] as f32);
    assert_eq!(v("p2_llr"), v("p2_llr_max"));
    assert!(f.moved_apex);
}

#[test]
fn pass2_shared_peak_goes_to_the_higher_llr() {
    let mk = |llr: f32, key: PeakKey| {
        let mut vals = [0f32; COLUMNS.len()];
        vals[col_ix("p2_llr")] = llr;
        RowFeatures {
            vals,
            tr_full: [0.0; CYCLES],
            tt: [0.0; CYCLES],
            claims: vec![(key, 2.0)],
            apex: 0,
            moved_apex: false,
            quant: RowQuant::default(),
            quant_window: None,
            quant_rt: None,
        }
    };
    let mut rows = vec![(0, mk(10.0, (5, 7))), (1, mk(4.0, (5, 7)))];
    share_peaks(&mut rows);
    assert_eq!(rows[0].1.vals[col_ix("p2_shared")], 0.0);
    assert_eq!(rows[1].1.vals[col_ix("p2_shared")], 1.0);
    assert_eq!(rows[1].1.vals[col_ix("p2_lone")], 2.0);
}

#[test]
fn transferred_rows_stay_out_of_the_rt_ridge_and_the_rates() {
    let mut noms: Vec<Nominee> = (0..200)
        .map(|i| {
            let mut n = nominee(false, 20.0, vec![(300.0, 1.0)]);
            n.pred_rt = i as f64 * 0.1;
            n.apex_rt = 1.0 + 0.9 * n.pred_rt;
            n
        })
        .collect();
    let own: Vec<&Nominee> = noms.iter().collect();
    let (cal_own, sigma_own) = calibrate_rt(&own);
    noms.extend((0..200).map(|i| {
        let mut n = nominee(i % 2 == 0, 20.0, vec![(300.0, 1.0)]);
        n.pred_rt = i as f64 * 0.1;
        n.apex_rt = 50.0 - n.pred_rt;
        n.xfer = true;
        n
    }));
    let all: Vec<&Nominee> = noms.iter().collect();
    let (cal_all, sigma_all) = calibrate_rt(&all);
    assert_eq!(&cal_all[..200], &cal_own[..]);
    assert_eq!(sigma_all, sigma_own);

    let mzs: Vec<f64> = (0..12).map(|j| 300.0 + 50.0 * j as f64).collect();
    let (scans, rt) = window(120, &mzs, 32..36);
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ions: Vec<(f64, f32)> = mzs.iter().map(|&m| (m, 1.0)).collect();
    for decoy in [false, true] {
        let mut n = nominee(decoy, 20.0, ions.clone());
        n.apex_rt = rt[33];
        let t = trace(&w, &n, rt[33], 1.0);
        let r = collect_rates(&w, &n, &t);
        assert!(r.qn.iter().chain(&r.pn).sum::<f64>() > 0.0);
        n.xfer = true;
        let r = collect_rates(&w, &n, &t);
        assert_eq!(r.qn.iter().chain(&r.pn).sum::<f64>(), 0.0);
        assert!(!confident(&n) && !null_member(&n));
    }
}

#[test]
fn xfer_column_marks_transferred_rows() {
    let mut noms = vec![
        nominee(false, 20.0, vec![(300.0, 1.0)]),
        nominee(true, 20.0, vec![(300.0, 1.0)]),
        nominee(false, TRANSFER_DIA_LLR, vec![(300.0, 1.0)]),
    ];
    let p2 = Pass2 {
        cols: (0..COLUMNS.len())
            .map(|c| if COLUMNS[c] == "p2_ok" { vec![1.0; 3] } else { vec![0.0; 3] })
            .collect(),
        joint: vec![vec![0.0; 3]; crate::dia::joint::COLUMNS.len()],
        quant: vec![
            RowQuant {
                ions: Some(IonQuant {
                    n: 2,
                    area: [3.0; TOP_IONS],
                    background: [1.0; TOP_IONS],
                    corr: [0.5; TOP_IONS],
                }),
                ..RowQuant::default()
            },
            RowQuant {
                frag: Some(5.0),
                n_frag: 2,
                ms1: Some(7.0),
                ions: Some(IonQuant {
                    n: 1,
                    ..IonQuant::default()
                }),
                place: Some(output::dia::pass2::QuantPlace { window: 4, rt_min: [1.0, 1.5] }),
                ion_own: Some([0.25; TOP_IONS]),
            },
            RowQuant::default(),
        ],
        frag_ppm: vec![7.0],
        ms1_window: vec![(10.0, 2)],
        mobility: None,
    };
    assert!(to_table(&noms, &p2).feature(XFER_COLUMN).is_none());
    assert!(
        to_table(&noms, &p2).feature("p2_im_err").is_none(),
        "no mobility columns without a CCS source"
    );
    noms[2].xfer = true;
    let t = to_table(&noms, &p2);
    assert_eq!(t.feature(XFER_COLUMN).unwrap(), &[0.0, 0.0, 1.0]);
    assert_eq!(t.features.last().unwrap().0, XFER_COLUMN);
    assert_eq!(t.quant_frag, vec![None, Some(5.0), None]);
    assert_eq!(t.quant_ms1, vec![None, Some(7.0), None]);
    assert_eq!(t.quant_n_frag, vec![0, 2, 0]);
    assert_eq!(t.quant_ions.rows(), 3);
    assert_eq!(t.quant_ions.row(0).len(), 2);
    assert_eq!(t.quant_ions.area, vec![3.0, 3.0]);
    assert!(t.quant_ions.own.iter().all(|o| o.is_nan()), "a row without a mixture fit has no own share");
    assert_eq!(t.quant_ions.mz[0], 300.0, "ions carry the nominee's m/z");
    assert!(t.quant_ions.mz[1].is_nan(), "an ion beyond the nominee's list has none");
    assert_eq!(t.quant_place[1].map(|p| p.window), Some(4));
    assert_eq!(t.quant_place[0], None);
    assert!(t.quant_ions.row(1).is_empty(), "a decoy row has no per-ion quantities");
    assert!(t.quant_ions.row(2).is_empty());
    assert!(t.features.iter().all(|(n, _)| !n.starts_with("quant")));
}

#[test]
fn a_one_run_table_keeps_its_fragment_tolerance_without_rows() {
    let noms = vec![nominee(false, 20.0, vec![(300.0, 1.0)])];
    let p2 = Pass2 {
        cols: vec![vec![0.0; 1]; COLUMNS.len()],
        joint: vec![vec![0.0; 1]; crate::dia::joint::COLUMNS.len()],
        quant: vec![RowQuant::default()],
        frag_ppm: vec![12.5],
        ms1_window: vec![(10.0, 2)],
        mobility: None,
    };
    let t = to_table(&noms, &p2);
    assert!(t.is_empty(), "a row without p2_ok is not kept");
    assert_eq!(t.frag_ppm, Some(12.5));
    let none = Pass2 {
        cols: vec![Vec::new(); COLUMNS.len()],
        joint: vec![Vec::new(); crate::dia::joint::COLUMNS.len()],
        quant: Vec::new(),
        frag_ppm: vec![9.0],
        ms1_window: vec![(10.0, 2)],
        mobility: None,
    };
    assert_eq!(to_table(&[], &none).frag_ppm, Some(9.0));
    let two_runs = Pass2 {
        frag_ppm: vec![9.0, 11.0],
        ..none
    };
    assert_eq!(to_table(&[], &two_runs).frag_ppm, None);
}

#[test]
fn ion_correlations_follow_the_shared_elution_profile() {
    let g = gauss(41, 20.0, 2.0);
    let valid = [true; 41];
    let mut traces: Vec<Vec<f32>> = (0..4)
        .map(|j| g.iter().map(|v| v * 100.0 * (j + 1) as f32).collect())
        .collect();
    traces.push(gauss(41, 26.0, 2.0).iter().map(|v| v * 100.0).collect());
    let c = ion_correlations(&traces, &valid, 20, 6);
    assert!(c[..4].iter().all(|&r| r > 0.95), "{c:?}");
    assert!(c[4] < c[0], "an ion eluting elsewhere correlates less: {c:?}");
    assert_eq!(ion_correlations(&traces, &[false; 41], 20, 6), vec![0.0; 5]);
    let a = ion_areas(&traces, &valid, 17..24, 3);
    let (frag, n) = fragment_sum(&a);
    assert_eq!(n, 5);
    let want: f64 = a.iter().flatten().map(|x| x.0).sum();
    assert!((frag.unwrap() - want).abs() < 1e-9 * want);
}

#[test]
fn quantity_window_moves_onto_the_co_eluting_ions() {
    let valid = [true; CYCLES];
    let mut traces: Vec<Vec<f32>> = (0..CO_ELUTING_IONS)
        .map(|_| gauss(CYCLES, 31.0, 1.5).iter().map(|v| v * 100.0).collect())
        .collect();
    traces.extend((0..4).map(|_| gauss(CYCLES, 29.0, 1.0).iter().map(|v| v * 2000.0).collect::<Vec<f32>>()));
    let mut corr = vec![0.9; CO_ELUTING_IONS];
    corr.extend([0.1; 4]);
    let first = 27..32;
    let areas = ion_areas(&traces, &valid, first.clone(), 2);
    assert_eq!(recentred(&traces, &valid, &areas, &corr, first.clone(), 2), 29..34);
    let low: Vec<f64> = corr.iter().map(|c| 1.0 - c).collect();
    assert_eq!(
        recentred(&traces, &valid, &areas, &low, first.clone(), 2),
        first,
        "on the interfering ions the apex stays"
    );
    let mut cut = valid;
    cut[33] = false;
    assert_eq!(
        recentred(&traces, &cut, &areas, &corr, first.clone(), 2),
        first,
        "a moved window must stay inside the traced cycles"
    );
    let flat = vec![vec![0f32; CYCLES]; 12];
    let none = ion_areas(&flat, &valid, first.clone(), 2);
    assert_eq!(recentred(&flat, &valid, &none, &corr, first.clone(), 2), first, "no signal: no move");
}

/// Gaussian elution profile over `cycles` cycles, apex at `apex`, sd `sd` cycles.
fn gauss(cycles: usize, apex: f64, sd: f64) -> Vec<f32> {
    (0..cycles)
        .map(|k| (-((k as f64 - apex).powi(2)) / (2.0 * sd * sd)).exp() as f32)
        .collect()
}

fn area(t: &[f32], w: Range<usize>) -> f64 {
    t[w].iter().map(|&v| f64::from(v)).sum()
}

#[test]
fn fragment_quantity_sums_the_six_most_intense_predicted_fragments() {
    let g = gauss(41, 20.0, 2.0);
    let valid = [true; 41];
    let mut traces: Vec<Vec<f32>> = (0..6)
        .map(|j| g.iter().map(|v| v * 1000.0 * (j + 1) as f32).collect())
        .collect();
    traces.push(g.iter().map(|v| v * 1e6).collect());
    let w = 17..24;
    let (q, n) = fragment_quantity(&traces, &valid, w.clone(), 3);
    assert_eq!(n, 6);
    let want: f64 = traces[..6].iter().map(|t| area(t, w.clone())).sum();
    let got = q.unwrap();
    assert!((got - want).abs() < 1e-6 * want, "{got} vs {want}");
}

#[test]
fn fragment_quantity_subtracts_each_fragment_background() {
    let g = gauss(41, 20.0, 2.0);
    let valid = [true; 41];
    let floor = [50.0f32, 0.0, 400.0];
    let traces: Vec<Vec<f32>> = [300.0f32, 900.0, 150.0]
        .iter()
        .zip(floor)
        .map(|(a, b)| g.iter().map(|v| v * a + b).collect())
        .collect();
    let w = 17..24;
    let (q, n) = fragment_quantity(&traces, &valid, w.clone(), 3);
    assert_eq!(n, 3);
    let want: f64 = [300.0f64, 900.0, 150.0]
        .iter()
        .map(|a| a * area(&g, w.clone()))
        .sum();
    assert!((q.unwrap() - want).abs() < 1e-3 * want, "{q:?} vs {want}");
    let mut few = [false; 41];
    few[14..27].fill(true);
    let (q, _) = fragment_quantity(&traces, &few, w.clone(), 3);
    let raw: f64 = traces.iter().map(|t| area(t, w.clone())).sum();
    assert!((q.unwrap() - raw).abs() < 1e-6 * raw, "without background cycles nothing is subtracted");
}

#[test]
fn quantity_missing_without_signal() {
    let valid = [true; 41];
    let zero = vec![vec![0f32; 41]; 6];
    assert_eq!(fragment_quantity(&zero, &valid, 17..24, 3), (None, 0));
    let flat = vec![vec![70f32; 41]; 6];
    assert_eq!(fragment_quantity(&flat, &valid, 17..24, 3), (None, 0), "background only");
    let g = gauss(41, 20.0, 2.0);
    let one = vec![g.clone()];
    assert_eq!(fragment_quantity(&one, &valid, 20..20, 3), (None, 0), "empty window");
    assert_eq!(fragment_quantity(&[], &valid, 17..24, 3), (None, 0), "no fragments");
    let g = gauss(21, 10.0, 2.0);
    assert_eq!(ms1_quantity(&[0.0; 9], &[0.0; 9], 0..9), None);
    assert_eq!(ms1_quantity(&[0.0; 9], &[5.0; 9], 0..9), None, "M+1 alone is not a quantity");
    let mono: Vec<f32> = g.iter().map(|v| v * 1e4).collect();
    let m1: Vec<f32> = g.iter().map(|v| v * 5e3).collect();
    let q = ms1_quantity(&mono, &m1, 6..15).unwrap();
    let want = area(&mono, 6..15) + area(&m1, 6..15);
    assert!((q - want).abs() < 1e-6 * want);
    assert_eq!(ms1_quantity(&mono, &m1, 30..40), None, "window past the trace");
}

#[test]
fn transferred_row_at_window_edge_is_missing() {
    let mzs: Vec<f64> = (0..12).map(|j| 300.0 + 50.0 * j as f64).collect();
    let rt: Vec<f64> = (0..40).map(|c| c as f64 * 0.02).collect();
    let scans: Vec<Vec<(f64, f32)>> = (0..40)
        .map(|c| {
            let h = (c as usize).saturating_sub(29) as f32 * 1000.0;
            mzs.iter().filter(|_| h > 0.0).map(|&m| (m, h)).collect()
        })
        .collect();
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ions: Vec<(f64, f32)> = mzs.iter().map(|&m| (m, 1.0)).collect();
    let mut n = nominee(false, TRANSFER_DIA_LLR, ions);
    n.xfer = true;
    let terms = [(2.0, -1.0); TOP_IONS];
    let ids: Vec<u32> = (0..40).collect();
    let geo = test_geo_half3();
    for rt_cal in [rt[39], rt[39] + 100.0] {
        let t = trace(&w, &n, rt_cal, 1.0);
        let f = row_features(&w, &ids, &n, &t, &terms, &geo, rt_cal, rt_cal);
        let (q, win) = row_quantity(&t, n.ions.len(), f.apex, 3);
        assert_eq!(q, RowQuant::default(), "rt_cal {rt_cal}");
        assert!(win.is_none());
    }
    let (scans, rt) = window(120, &mzs, 28..39);
    let w = Window {
        centre: 500.0,
        iso: (499.0, 501.0),
        mobility: None,
        frag_ppm: crate::dia::joint::DEFAULT_PRESENT_PPM,
        rt: rt.clone(),
        scans: scans.iter().map(|s| s.as_slice()).collect(),
    };
    let ids: Vec<u32> = (0..120).collect();
    let t = trace(&w, &n, rt[33], 1.0);
    let f = row_features(&w, &ids, &n, &t, &terms, &geo, rt[33], rt[33]);
    let (q, win) = row_quantity(&t, n.ions.len(), f.apex, 3);
    let win = win.unwrap();
    assert!(win.len() >= 7 && win.len() % 2 == 1, "window {win:?}");
    assert_eq!(
        t.rt(&w, win.start + win.len() / 2),
        rt[33],
        "the window is centred on the trace maximum"
    );
    assert_eq!(q.n_frag, 6);
    assert!(q.frag.is_some_and(|v| v > 0.0));
    let ions = q.ions.unwrap();
    assert_eq!(usize::from(ions.n), n.ions.len().min(TOP_IONS));
    let top: f64 = (0..usize::from(ions.n).min(QUANT_TOP_FRAGMENTS))
        .map(|j| f64::from(ions.area[j]))
        .sum();
    assert!((top - q.frag.unwrap()).abs() <= 1e-5 * top, "per-ion areas sum to the quantity");
}

#[test]
fn rt_sigma_fallback_scales_with_nominee_rt_span() {
    let mk = |rts: &[f64]| -> Vec<Nominee> {
        rts.iter()
            .map(|&rt| {
                let mut n = nominee(false, 1.0, vec![(300.0, 1.0)]);
                n.apex_rt = rt;
                n
            })
            .collect()
    };
    let short = mk(&[0.0, 15.0]);
    let (_, s_short) = calibrate_rt(&short.iter().collect::<Vec<_>>());
    assert!((s_short - 0.5).abs() < 1e-12, "15-min span: {s_short}");
    let long = mk(&[5.0, 65.0]);
    let (_, s_long) = calibrate_rt(&long.iter().collect::<Vec<_>>());
    assert!((s_long - 2.0).abs() < 1e-12, "60-min span: {s_long}");
    let flat = mk(&[10.0, 10.0]);
    let (_, s_flat) = calibrate_rt(&flat.iter().collect::<Vec<_>>());
    assert!((s_flat - 0.5).abs() < 1e-12, "zero span: {s_flat}");
    let (_, s_empty) = calibrate_rt(&[]);
    assert!((s_empty - 0.5).abs() < 1e-12, "empty: {s_empty}");
}

#[test]
fn ridge_recovers_a_linear_rt_map() {
    let noms: Vec<Nominee> = (0..200)
        .map(|i| {
            let mut n = nominee(false, 20.0, vec![(300.0, 1.0)]);
            n.pred_rt = i as f64 * 0.1;
            n.apex_rt = 1.0 + 0.9 * n.pred_rt;
            n
        })
        .collect();
    let refs: Vec<&Nominee> = noms.iter().collect();
    let (cal, _) = calibrate_rt(&refs);
    for (n, c) in noms.iter().zip(&cal) {
        assert!((n.apex_rt - c).abs() < 0.05, "{} vs {}", n.apex_rt, c);
    }
}

/// A trace of 4 ions with a strong peak near cycle 20, each ion's apex `shift` cycles after the
/// previous one's, and a weaker co-eluting one at cycle 50.
fn two_peak_trace(shift: f32) -> (Trace, [f64; CYCLES]) {
    let mut x = vec![[0f32; TOP_IONS]; CYCLES];
    for (k, row) in x.iter_mut().enumerate() {
        let b = 30.0 * (-((k as f32 - 50.0) / 1.5).powi(2)).exp();
        for (j, v) in row.iter_mut().take(4).enumerate() {
            let a = 100.0 * (-((k as f32 - 18.0 - shift * j as f32) / 1.5).powi(2)).exp();
            *v = a + b;
        }
    }
    let mut tt = [0f64; CYCLES];
    for (k, t) in tt.iter_mut().enumerate() {
        *t = 10.0 + 0.01 * k as f64;
    }
    let t = Trace {
        c0: 0,
        valid: [true; CYCLES],
        x,
        peak: vec![[u32::MAX; TOP_IONS]; CYCLES],
    };
    (t, tt)
}

#[test]
fn quantity_window_moves_to_an_anchor_where_the_ions_co_elute_better() {
    let (t, tt) = two_peak_trace(1.5);
    let (own, win) = row_quantity(&t, 4, 20, 2);
    let win = win.unwrap();
    assert!(!win.contains(&49));
    let (moved, at) = anchor::moved_to_anchor(&t, 4, &tt, tt[49], 2, &own, Some(&win)).unwrap();
    assert!(at.contains(&50), "{at:?}");
    assert!(moved.frag.unwrap() < own.frag.unwrap());
    let inside = (win.start + win.end) / 2;
    assert!(anchor::moved_to_anchor(&t, 4, &tt, tt[inside], 2, &own, Some(&win)).is_none());
    assert!(anchor::moved_to_anchor(&t, 4, &tt, tt[49], 2, &own, None).is_none());
    assert!(anchor::moved_to_anchor(&t, 4, &tt, f64::NAN, 2, &own, Some(&win)).is_none());
    assert!(anchor::moved_to_anchor(&t, 4, &tt, 99.0, 2, &own, Some(&win)).is_none());
}

#[test]
fn an_anchored_window_that_climbs_away_from_the_anchor_is_not_taken() {
    let (t, tt) = two_peak_trace(1.5);
    let (own, win) = row_quantity(&t, 4, 20, 2);
    let win = win.unwrap();
    let (_, climbed) = row_quantity(&t, 4, 40, 2);
    let climbed = climbed.unwrap();
    assert!(!climbed.contains(&40), "the climb from cycle 40 ends at the peak at 50: {climbed:?}");
    assert!(
        anchor::moved_to_anchor(&t, 4, &tt, tt[40], 2, &own, Some(&win)).is_none(),
        "a window that leaves out the anchor's cycle never replaces the own one"
    );
}

#[test]
fn quantity_window_stays_where_the_ions_co_elute_as_well() {
    let (t, tt) = two_peak_trace(0.0);
    let (own, win) = row_quantity(&t, 4, 20, 2);
    assert!(anchor::moved_to_anchor(&t, 4, &tt, tt[49], 2, &own, win.as_ref()).is_none());
}

/// Two peptidoforms of precursor mass 1000 (neutral plus water) and five pool rows over three
/// runs (one spectrum each): rows 0 and 1 nominate form 0 at charges 2 and 3 in run 0, rows 2
/// and 4 form 0 at charge 2 in runs 1 and 2, and row 3 (form 1, charge 4, not nominated) widens
/// the table's charge range to 2..=4.
fn sibling_table() -> (PinTable, Vec<usize>, Vec<usize>) {
    use onnx_infer::predictors::form::{Form, Mass};
    let form = || {
        (
            Form { seq: "AA".into(), mods: Vec::new() },
            Mass { res: vec![(1000.0 - H2O) / 2.0; 2], nterm: 0.0 },
        )
    };
    let row = |spec: u32, form: u32, charge: u8| crate::dia::rt::PinRow {
        spec,
        form,
        charge,
        decoy: false,
        score: 0.0,
        rich_ion_llr: f32::NAN,
    };
    let table = PinTable {
        rows: vec![row(0, 0, 2), row(0, 0, 3), row(1, 0, 2), row(0, 1, 4), row(2, 0, 2)],
        forms: vec![form(), form()],
        peptide_col: 0,
    };
    (table, vec![0, 1, 2, 4], vec![1, 2, 3])
}

#[test]
fn charge_siblings_are_the_other_in_window_charges_of_each_nominated_peptidoform_and_run() {
    let (table, want, run_ends) = sibling_table();
    let run_of = |s: usize| run_ends.partition_point(|&e| e <= s);
    let mz = |z: u8| 1000.0 / f64::from(z) + PROTON;
    assert!((mz(4) - 251.007).abs() < 0.01 && (mz(3) - 334.34).abs() < 0.01);
    let iso = vec![
        vec![(330.0, 340.0), (495.0, 505.0)],
        vec![(245.0, 255.0), (330.0, 340.0)],
        vec![(245.0, 255.0), (330.0, 340.0)],
    ];
    let siblings = charge_siblings(&table, &want, &run_of, &iso);
    assert_eq!(siblings, vec![(2, 3), (2, 4), (3, 3), (3, 4)]);
    let edge = vec![vec![(mz(4) + mz(4) * 5e-6, 300.0)], Vec::new(), Vec::new()];
    assert_eq!(charge_siblings(&table, &want, &run_of, &edge), vec![(0, 4)]);
    assert!(charge_siblings(&table, &want, &run_of, &[]).is_empty());
}

#[test]
fn sibling_pairs_are_predicted_once_across_runs_and_never_when_already_held() {
    let (table, want, _) = sibling_table();
    let siblings = vec![(2, 3), (2, 4), (3, 3), (3, 4)];
    let held = |f: u32, z: u8| {
        want.iter()
            .any(|&i| (table.rows[i].form, table.rows[i].charge) == (f, z))
    };
    assert_eq!(sibling_pairs(&table, &want, &siblings, held), vec![(0, 4)]);
    assert_eq!(sibling_pairs(&table, &want, &siblings, |_, _| false), vec![(0, 3), (0, 4)]);
}

#[test]
fn sibling_charges_need_a_share_of_the_runs_confident_targets() {
    let mut noms: Vec<Nominee> = Vec::new();
    let mut rows = Vec::new();
    let mut push = |spec: u32, charge: u8, decoy: bool, n: usize, l: f64| {
        for _ in 0..n {
            rows.push(crate::dia::rt::PinRow {
                spec,
                form: 0,
                charge,
                decoy,
                score: 0.0,
                rich_ion_llr: f32::NAN,
            });
            noms.push(Nominee {
                run: spec,
                charge,
                ..nominee(decoy, l, vec![(300.0, 1.0)])
            });
        }
    };
    push(0, 2, false, 199, 20.0);
    push(0, 3, false, 1, 20.0);
    push(0, 3, true, 50, 20.0);
    push(0, 3, false, 50, 0.0);
    push(1, 2, false, 90, 20.0);
    push(1, 3, false, 10, 20.0);
    push(1, 4, true, 1, 20.0);
    let table = PinTable { rows, forms: Vec::new(), peptide_col: 0 };
    let want: Vec<usize> = (0..table.rows.len()).collect();
    let run_ends = [1usize, 2];
    let run_of = |s: usize| run_ends.partition_point(|&e| e <= s);
    let support = supported_charges(&noms);
    let expected: std::collections::HashSet<(usize, u8)> =
        [(0, 2), (1, 2), (1, 3)].into_iter().collect();
    assert_eq!(support, expected);
    assert_eq!(charge_support_summary(&support), "z2 in 1 run, z2/3 in 1 run");
    let first = |spec: u32, decoy: bool| {
        table
            .rows
            .iter()
            .position(|r| r.spec == spec && r.decoy == decoy)
            .unwrap()
    };
    let (t0, d0, t1, d1) = (first(0, false), first(0, true), first(1, false), first(1, true));
    let siblings = vec![(t0, 3), (d0, 3), (t0, 2), (d0, 2), (t1, 3), (d1, 3), (t1, 4), (d1, 4)];
    assert_eq!(
        at_supported_charges(&table, &want, &run_of, &support, siblings),
        vec![(t0, 2), (d0, 2), (t1, 3), (d1, 3)]
    );
    assert!(supported_charges(&[]).is_empty());
    assert_eq!(charge_support_summary(&std::collections::HashSet::new()), "none");
}

#[test]
fn sibling_charges_follow_the_runs_learned_first_pass_cutoff() {
    let mut noms: Vec<Nominee> = (0..MIN_CONFIDENT)
        .map(|_| Nominee { charge: 3, ..nominee(false, 10.0, vec![(300.0, 1.0)]) })
        .collect();
    noms.push(nominee(true, -5.0, vec![(300.0, 1.0)]));
    assert!(supported_charges(&noms).is_empty(), "under the fixed cutoff none is confident");
    let llr: Vec<f64> = noms.iter().map(|n| n.dia_llr).collect();
    mark_confident(&mut noms, &llr);
    assert!(
        noms.iter().filter(|n| !n.decoy).all(|n| n.confident),
        "{MIN_CONFIDENT} targets at dia_llr 10 pass q <= {CONFIDENT_Q}, below the fixed \
         {CONFIDENT_LLR}"
    );
    let expected: std::collections::HashSet<(usize, u8)> = [(0, 3)].into_iter().collect();
    assert_eq!(supported_charges(&noms), expected);
    let mut few = noms[MIN_CONFIDENT - 10..].to_vec();
    let llr: Vec<f64> = few.iter().map(|n| n.dia_llr).collect();
    mark_confident(&mut few, &llr);
    assert!(supported_charges(&few).is_empty(), "too few at q keep the fixed cutoff");
}

#[test]
fn mark_confident_gives_tied_targets_and_decoys_one_q() {
    let mut noms: Vec<Nominee> = (0..MIN_CONFIDENT)
        .map(|k| nominee(false, 100.0 + k as f64, vec![(300.0, 1.0)]))
        .collect();
    noms.extend((0..60).map(|_| nominee(false, 15.8, vec![(300.0, 1.0)])));
    noms.extend((0..40).map(|_| nominee(true, 15.8, vec![(300.0, 1.0)])));
    let scores: Vec<f64> = noms.iter().map(|n| n.dia_llr).collect();
    mark_confident_by(&mut noms, &scores, "p2_llr");
    assert_eq!(noms.iter().filter(|n| n.confident).count(), MIN_CONFIDENT);
    assert!(
        noms.iter()
            .filter(|n| n.dia_llr == 15.8)
            .all(|n| !n.confident),
        "a tie block above 1 % decoys is never confident, whatever its order"
    );
}

#[test]
fn mark_confident_uses_pass1_q() {
    let mut noms: Vec<Nominee> = (0..1000)
        .map(|k| nominee(false, (1000 - k) as f64 / 50.0, vec![(300.0, 1.0)]))
        .collect();
    for d in 0..20 {
        noms.push(nominee(true, 1.01 + 0.2 * d as f64, vec![(300.0, 1.0)]));
    }
    let mut xfer = nominee(false, 30.0, vec![(300.0, 1.0)]);
    xfer.xfer = true;
    noms.push(xfer);

    let q_raw = |x: f64| -> f64 {
        let t = noms
            .iter()
            .filter(|n| !n.xfer && !n.decoy && n.dia_llr >= x)
            .count()
            .max(1);
        let d = noms
            .iter()
            .filter(|n| !n.xfer && n.decoy && n.dia_llr >= x)
            .count();
        d as f64 / t as f64
    };
    let tail_q: Vec<(f64, f64)> = noms
        .iter()
        .filter(|n| !n.xfer)
        .map(|n| (n.dia_llr, q_raw(n.dia_llr)))
        .collect();
    let expected_cutoff = noms
        .iter()
        .filter(|n| !n.xfer && !n.decoy)
        .filter(|n| {
            tail_q
                .iter()
                .any(|&(x, q)| x <= n.dia_llr && q <= CONFIDENT_Q)
        })
        .map(|n| n.dia_llr)
        .fold(f64::INFINITY, f64::min);
    assert!(expected_cutoff < CONFIDENT_LLR);

    let scores: Vec<f64> = noms.iter().map(|n| n.dia_llr).collect();
    mark_confident_by(&mut noms, &scores, "dia_llr");

    let xfer_row = noms.last().unwrap();
    assert!(xfer_row.xfer && !xfer_row.confident && !confident(xfer_row));
    for n in &noms {
        if n.decoy || n.xfer {
            assert!(!n.confident && !confident(n));
        } else {
            let want = n.dia_llr >= expected_cutoff;
            assert_eq!(n.confident, want, "dia_llr {}", n.dia_llr);
            assert_eq!(confident(n), want, "dia_llr {}", n.dia_llr);
        }
    }
    let just_below = noms
        .iter()
        .filter(|n| !n.xfer && !n.decoy && n.dia_llr < expected_cutoff)
        .max_by(|a, b| a.dia_llr.total_cmp(&b.dia_llr))
        .unwrap();
    assert!(!just_below.confident && !confident(just_below));

    let mut small: Vec<Nominee> = (0..100)
        .map(|k| {
            let mut n = nominee(false, (100 - k) as f64 / 5.0, vec![(300.0, 1.0)]);
            n.confident = true;
            n
        })
        .collect();
    let small_scores: Vec<f64> = small.iter().map(|n| n.dia_llr).collect();
    mark_confident_by(&mut small, &small_scores, "dia_llr");
    for n in &small {
        let want = n.dia_llr > CONFIDENT_LLR;
        assert_eq!(n.confident, want, "fallback dia_llr {}", n.dia_llr);
        assert_eq!(confident(n), want, "fallback dia_llr {}", n.dia_llr);
    }
}

#[test]
fn mark_confident_cutoff_can_exceed_the_fallback() {
    let mut noms: Vec<Nominee> = (0..1000)
        .map(|_| nominee(false, 0.0, vec![(300.0, 1.0)]))
        .collect();
    let mut scores: Vec<f64> = (0..1000).map(|k| (1000 - k) as f64 / 25.0).collect();
    for d in 0..20 {
        noms.push(nominee(true, 0.0, vec![(300.0, 1.0)]));
        scores.push(5.1 + d as f64);
    }

    let q_raw = |x: f64| -> f64 {
        let t = noms
            .iter()
            .zip(&scores)
            .filter(|&(n, &s)| !n.xfer && !n.decoy && s >= x)
            .count()
            .max(1);
        let d = noms
            .iter()
            .zip(&scores)
            .filter(|&(n, &s)| !n.xfer && n.decoy && s >= x)
            .count();
        d as f64 / t as f64
    };
    let tail_q: Vec<(f64, f64)> = noms
        .iter()
        .zip(&scores)
        .filter(|&(n, _)| !n.xfer)
        .map(|(_, &s)| (s, q_raw(s)))
        .collect();
    let expected_cutoff = noms
        .iter()
        .zip(&scores)
        .filter(|&(n, _)| !n.xfer && !n.decoy)
        .filter(|&(_, &s)| tail_q.iter().any(|&(x, q)| x <= s && q <= CONFIDENT_Q))
        .map(|(_, &s)| s)
        .fold(f64::INFINITY, f64::min);
    assert!(expected_cutoff > CONFIDENT_LLR);

    mark_confident_by(&mut noms, &scores, "p2_llr");

    for (n, &s) in noms.iter().zip(&scores) {
        if n.decoy || n.xfer {
            assert!(!n.confident && !confident(n));
        } else {
            let want = s >= expected_cutoff;
            assert_eq!(n.confident, want, "score {s}");
            assert_eq!(confident(n), want, "score {s}");
        }
    }
    let just_below = noms
        .iter()
        .zip(&scores)
        .filter(|&(n, &s)| !n.xfer && !n.decoy && s < expected_cutoff)
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    assert!(!just_below.confident && !confident(just_below));
}

#[test]
fn unscored_rows_do_not_count_towards_the_confident_cutoff() {
    let mut noms: Vec<Nominee> = (0..MIN_CONFIDENT)
        .map(|_| nominee(false, 10.0, vec![(300.0, 1.0)]))
        .collect();
    let mut scores: Vec<f64> = (0..MIN_CONFIDENT - 1).map(|k| 100.0 + k as f64).collect();
    scores.push(f64::NEG_INFINITY);
    mark_confident_by(&mut noms, &scores, "p2_llr");
    assert!(
        noms.iter().all(|n| !n.confident),
        "499 scored targets keep the dia_llr fallback, whatever an unscored row does"
    );
    scores[MIN_CONFIDENT - 1] = 50.0;
    mark_confident_by(&mut noms, &scores, "p2_llr");
    assert_eq!(noms.iter().filter(|n| n.confident).count(), MIN_CONFIDENT);
}

#[test]
fn quantity_window_widens_only_while_a_background_stays_measurable() {
    let mut x = vec![[0f32; TOP_IONS]; CYCLES];
    for (k, row) in x.iter_mut().enumerate() {
        for v in row.iter_mut().take(4) {
            *v = 10.0 + if (28..=32).contains(&k) { 10.0 } else { 0.0 };
        }
    }
    let mut valid = [false; CYCLES];
    valid[24..37].iter_mut().for_each(|v| *v = true);
    let t = Trace {
        c0: 0,
        valid,
        x: x.clone(),
        peak: vec![[u32::MAX; TOP_IONS]; CYCLES],
    };
    let (q, win) = row_quantity(&t, 4, 30, 2);
    assert_eq!(win, Some(28..33), "a nine-cycle window would leave no background cycle");
    let area = q.ions.map(|i| i.area[0]).unwrap_or(f32::NAN);
    assert!((area - 50.0).abs() < 1e-3, "peak above a flat background of 10: {area}");
    let wide = Trace {
        c0: 0,
        valid: [true; CYCLES],
        x,
        peak: vec![[u32::MAX; TOP_IONS]; CYCLES],
    };
    let (_, win) = row_quantity(&wide, 4, 30, 2);
    assert_eq!(win, Some(26..35));
}

/// One MS1 scan at `rt_s` seconds of (m/z, intensity, 1/K0) peaks; without `with_mobility` the
/// scan has no 1/K0 array.
fn mobility_scan(
    rt_s: f64,
    peaks: &[(f64, f32, f32)],
    with_mobility: bool,
) -> model::scan::Ms1Scan {
    model::scan::Ms1Scan {
        rt: rt_s,
        peaks: peaks.iter().map(|&(mz, i, _)| (mz, i)).collect(),
        id: String::new(),
        faims_cv: None,
        mobility: if with_mobility {
            peaks.iter().map(|&(_, _, k)| k).collect()
        } else {
            Vec::new()
        },
    }
}

/// Five MS1 scans around 10 min: a precursor at m/z 500 (charge 2) with its M0 (and, with
/// `m1`, its M+1) at 1/K0 0.950, and a stronger M0-only interferer of the same m/z at 1.100.
fn mobility_run(m1: bool, with_mobility: bool) -> Ms1RunIndex {
    let mz1 = 500.0 + model::mass::ISOTOPE / 2.0;
    let shape = [(-2.0f32, 1.0f32), (-1.0, 2.0), (0.0, 4.0), (1.0, 2.0), (2.0, 1.0)];
    let scans = (0..5)
        .map(|s| {
            let mut peaks = Vec::new();
            for &(d, w) in &shape {
                peaks.push((500.0, 1000.0 * w, 0.950 + 0.001 * d));
                if m1 {
                    peaks.push((mz1, 600.0 * w, 0.950 + 0.001 * d));
                }
                peaks.push((500.0, 20000.0 * w, 1.100 + 0.001 * d));
            }
            mobility_scan(598.0 + s as f64, &peaks, with_mobility)
        })
        .collect();
    Ms1RunIndex::new(scans)
}

#[test]
fn apex_mobility_follows_the_isotope_pair_not_a_stronger_monoisotopic_interferer() {
    let n = nominee(false, 20.0, vec![(300.0, 1.0)]);
    let k0 = ms1::apex_mobility(&mobility_run(true, true), &n, 10.0, 10.0, 2).unwrap();
    assert!((k0 - 0.950).abs() < 0.002, "{k0}");
    assert!(ms1::apex_mobility(&mobility_run(false, true), &n, 10.0, 10.0, 2).is_none());
    assert!(ms1::apex_mobility(&mobility_run(true, false), &n, 10.0, 10.0, 2).is_none());
}

#[test]
fn apex_mobility_rejects_a_corrupt_1k0_without_overflow() {
    let n = nominee(false, 20.0, vec![(300.0, 1.0)]);
    let mz1 = 500.0 + model::mass::ISOTOPE / 2.0;
    let peaks = [(500.0, 1000.0, f32::MAX), (mz1, 600.0, 0.950)];
    let run = Ms1RunIndex::new(vec![mobility_scan(600.0, &peaks, true)]);
    assert!(ms1::apex_mobility(&run, &n, 10.0, 10.0, 2).is_none());
}

/// `n` calibration pairs on `meas = 1.02 * pred - 0.01` with a small symmetric spread and
/// every 20th pair (5 %) a gross outlier.
fn k0_pairs(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let pred = 0.7 + 0.6 * i as f64 / n as f64;
            let noise = (((i * 7919) % 101) as f64 / 100.0 - 0.5) * 0.01;
            let outlier = match i % 40 {
                0 => 0.15,
                20 => -0.15,
                _ => 0.0,
            };
            (pred, 1.02 * pred - 0.01 + noise + outlier)
        })
        .collect()
}

#[test]
fn mobility_calibration_is_an_l1_line_robust_to_outliers() {
    let c = mobility::calibrate(&k0_pairs(500)).unwrap();
    assert!(c.linear);
    assert!((c.a - 1.02).abs() < 0.005, "slope {}", c.a);
    assert!((c.b + 0.01).abs() < 0.005, "offset {}", c.b);
    assert!(c.sigma >= 0.002);
}

#[test]
fn mobility_calibration_falls_back_to_an_offset_then_to_none() {
    let c = mobility::calibrate(&k0_pairs(120)).unwrap();
    assert!(!c.linear);
    assert_eq!(c.a, 1.0);
    assert!(mobility::calibrate(&k0_pairs(30)).is_none());
}

#[test]
fn missing_mobility_rows_get_the_label_blind_median() {
    let cal = mobility::K0Calibration {
        a: 1.0,
        b: 0.0,
        sigma: 0.01,
        linear: true,
    };
    let pred = [0.95, 0.95, 0.95, f64::NAN, 0.95];
    let meas = [Some(0.96), Some(0.98), None, Some(0.95), Some(2.0)];
    let (err, missing) = mobility::run_columns(&pred, &meas, Some(&cal));
    assert!((err[0] - 1.0).abs() < 1e-4 && (err[1] - 3.0).abs() < 1e-4);
    assert_eq!(err[4], 10.0, "the error is capped");
    assert_eq!(err[2], 3.0, "median of 1, 3 and 10");
    assert_eq!(err[3], err[2]);
    assert_eq!(missing, vec![0.0f32, 0.0, 1.0, 1.0, 0.0]);
    let (err, missing) = mobility::run_columns(&pred, &meas, None);
    assert!(err.iter().all(|&e| e == 0.0) && missing.iter().all(|&m| m == 1.0));
}

#[test]
fn mobility_columns_are_the_same_for_a_missing_target_and_a_missing_decoy() {
    let mut noms: Vec<Nominee> = (0..60)
        .map(|i| Nominee {
            pred_k0: 0.95 + 0.002 * ((i % 3) as f64 - 1.0),
            ..nominee(false, 20.0, vec![(300.0, 1.0)])
        })
        .collect();
    noms.push(nominee(false, 20.0, vec![(300.0, 1.0)]));
    noms.push(nominee(true, 20.0, vec![(300.0, 1.0)]));
    let n = noms.len();
    let mut p2 = Pass2 {
        cols: COLUMNS
            .iter()
            .map(|&c| match c {
                "p2_ok" => vec![1.0; n],
                "p2_rtstar" => vec![10.0; n],
                _ => vec![0.0; n],
            })
            .collect(),
        joint: vec![vec![0.0; n]; crate::dia::joint::COLUMNS.len()],
        quant: vec![RowQuant::default(); n],
        frag_ppm: vec![10.0],
        ms1_window: vec![(10.0, 2)],
        mobility: None,
    };
    add_mobility(&noms, &mut p2, &[Some(mobility_run(true, true))]);
    let [err, missing] = p2.mobility.clone().unwrap();
    assert!(missing[..60].iter().all(|&m| m == 0.0));
    assert_eq!(missing[60..].to_vec(), vec![1.0f32, 1.0]);
    let mut present: Vec<f64> = err[..60].iter().map(|&e| f64::from(e)).collect();
    let median = model::stats::median_mut(&mut present, model::stats::Even::Mean).unwrap();
    assert!(median > 0.0);
    assert_eq!(err[60], err[61], "target and decoy get the same value");
    assert!((f64::from(err[60]) - median).abs() < 1e-6, "{} vs {median}", err[60]);
    let t = to_table(&noms, &p2);
    let names: Vec<&str> = t.features.iter().map(|(n, _)| n.as_str()).collect();
    let at = names.len() - 2;
    assert_eq!(&names[at..], &["p2_im_err", "p2_im_missing"]);
    assert_eq!(t.feature("p2_im_missing").unwrap()[61], 1.0);
}

fn slices_with_k0() -> Vec<Place> {
    [(1.10, 1.20), (1.05, 1.15), (1.00, 1.10), (0.95, 1.05)]
        .iter()
        .enumerate()
        .map(|(j, &(lo, hi))| {
            let scan = 100 + 50 * j as u32;
            Place {
                k0: Some((lo, hi)),
                ..place(500.0, 12.5, Some((scan, scan + 100)), j as u32)
            }
        })
        .collect()
}

fn sibling_at(decoy: bool, pred_k0: f64) -> Nominee {
    Nominee { xfer: true, confident: false, pred_k0, ..nominee(decoy, -5.0, vec![]) }
}

#[test]
fn charge_siblings_go_to_the_slice_of_their_calibrated_predicted_k0() {
    let places = slices_with_k0();
    let mut noms: Vec<Nominee> = (0..300)
        .map(|k| {
            let (lo, hi) = places[k % 4].k0.unwrap();
            Nominee {
                mobility: 150.0 + 50.0 * (k % 4) as f64,
                pred_k0: 0.5 * (lo + hi) - 0.02,
                ..nominee(false, 50.0, vec![])
            }
        })
        .collect();
    noms.push(sibling_at(false, 0.98));
    noms.push(sibling_at(true, 1.08));
    let refs: Vec<&Nominee> = noms.iter().collect();
    let mut at: Vec<Option<usize>> =
        refs.iter().map(|n| window_of(&places, n.prec_mz, n.mobility)).collect();
    assert_eq!(&at[300..], &[Some(0), Some(0)], "by m/z alone both take the first slice");
    let own = at[..300].to_vec();
    let rt = vec![10.0; refs.len()];
    assert!(mobility::place_siblings(0, &places, (&refs, &rt), None, &mut at));
    assert_eq!(&at[..300], own.as_slice(), "nominated rows keep their slice");
    assert_eq!(&at[300..], &[Some(3), Some(1)], "target and decoy siblings alike");
}

#[test]
fn scan_tables_place_a_sibling_in_the_second_slice_at_the_same_mz() {
    let table = input::DiaScanMobility {
        tables: vec![(0..1000).map(|scan| 1.3 - 0.001 * scan as f32).collect()],
        table_for_scan: vec![Some(0); 4],
    };
    let spectrum = |scan: i32, window: (u32, u32)| Spectrum {
        scan: Some(scan),
        mobility_window: Some(window),
        ..Default::default()
    };
    let spectra = [spectrum(1, (100, 400)), spectrum(2, (500, 800))];
    let k0 = |s: &Spectrum, t: Option<&input::DiaScanMobility>| slice_k0(t, s);
    assert!(k0(&spectra[0], None).is_none(), "no scan table, no 1/K0 range");
    let places: Vec<Place> = spectra
        .iter()
        .enumerate()
        .map(|(j, s)| Place {
            k0: k0(s, Some(&table)),
            ..place(500.0, 12.5, s.mobility_window, j as u32)
        })
        .collect();
    let (lo, hi) = places[1].k0.unwrap();
    assert!((lo - 0.5).abs() < 1e-5 && (hi - 0.8).abs() < 1e-5, "{lo}-{hi}");
    let mut noms: Vec<Nominee> = (0..300)
        .map(|k| {
            let (lo, hi) = places[k % 2].k0.unwrap();
            Nominee {
                mobility: 250.0 + 400.0 * (k % 2) as f64,
                pred_k0: 0.5 * (lo + hi) - 0.02,
                ..nominee(false, 50.0, vec![])
            }
        })
        .collect();
    noms.push(sibling_at(false, 0.63));
    let refs: Vec<&Nominee> = noms.iter().collect();
    let mut at: Vec<Option<usize>> =
        refs.iter().map(|n| window_of(&places, n.prec_mz, n.mobility)).collect();
    assert_eq!(at[300], Some(0), "by m/z alone the sibling takes the first slice");
    let rt = vec![10.0; refs.len()];
    assert!(mobility::place_siblings(0, &places, (&refs, &rt), None, &mut at));
    assert_eq!(at[300], Some(1), "its calibrated 1/K0 selects the second slice");
}

#[test]
fn charge_siblings_stay_without_scan_tables_or_a_calibration() {
    let mut no_k0 = slices_with_k0();
    for p in &mut no_k0 {
        p.k0 = None;
    }
    let sib = sibling_at(false, 0.98);
    let mut at = vec![Some(0)];
    let ms1 = mobility_run(true, true);
    let apex = Some((&ms1, 10.0, 2));
    assert!(!mobility::place_siblings(0, &no_k0, (&[&sib], &[10.0]), apex, &mut at));
    assert_eq!(at, vec![Some(0)], "no 1/K0 ranges");
    assert!(!mobility::place_siblings(0, &slices_with_k0(), (&[&sib], &[10.0]), None, &mut at));
    assert_eq!(at, vec![Some(0)], "no confident targets to calibrate on and no MS1");
    let flat = mobility_run(true, false);
    let no_k0_peaks = Some((&flat, 10.0, 2));
    assert!(!mobility::place_siblings(0, &slices_with_k0(), (&[&sib], &[10.0]), no_k0_peaks, &mut at));
    assert_eq!(at, vec![Some(0)], "MS1 without 1/K0 per peak");
}

#[test]
fn without_a_prediction_a_sibling_goes_to_the_slice_of_its_ms1_apex_k0() {
    let places = slices_with_k0();
    let ms1 = mobility_run(true, true);
    let apex = Some((&ms1, 10.0, 2));
    let sib = sibling_at(false, f64::NAN);
    let mut at = vec![Some(0)];
    assert!(mobility::place_siblings(0, &places, (&[&sib], &[10.0]), apex, &mut at));
    assert_eq!(at, vec![Some(3)], "apex 0.950 lies in the 0.95-1.05 slice only");
    let mz1 = 500.0 + model::mass::ISOTOPE / 2.0;
    let mut scans: Vec<model::scan::Ms1Scan> = (0..5)
        .map(|s| mobility_scan(598.0 + s as f64, &[(500.0, 1e3, 0.950), (mz1, 6e2, 0.950)], true))
        .collect();
    scans.extend(
        (0..5).map(|s| mobility_scan(1798.0 + s as f64, &[(500.0, 1e3, 1.060), (mz1, 6e2, 1.060)], true)),
    );
    let two = Ms1RunIndex::new(scans);
    let at_rt = |noms: &[&Nominee], rt: &[f64]| {
        let mut at = vec![Some(0); noms.len()];
        mobility::place_siblings(0, &places, (noms, rt), Some((&two, 10.0, 2)), &mut at);
        at[noms.len() - 1]
    };
    assert_eq!(at_rt(&[&sib], &[30.0]), Some(2), "its own RT centre: apex 1.060");
    let other_charge = Nominee { charge: 3, ..nominee(false, 5.0, vec![]) };
    assert_eq!(
        at_rt(&[&other_charge, &sib], &[10.0, 30.0]),
        Some(3),
        "the nominating RT (10 min) of its other charge comes first"
    );
    let decoy = sibling_at(true, f64::NAN);
    let mut at = vec![Some(0)];
    mobility::place_siblings(0, &places, (&[&decoy], &[10.0]), apex, &mut at);
    assert_eq!(at, vec![Some(3)], "decoys alike");
}

#[test]
fn window_by_on_the_k0_axis_matches_window_of_on_scans() {
    let places = slices_with_k0();
    assert_eq!(window_by(&places, 500.0, 1.00, |p| p.k0), Some(3));
    assert_eq!(window_by(&places, 500.0, 1.15, |p| p.k0), Some(0));
    assert_eq!(window_by(&places, 500.0, f64::NAN, |p| p.k0), window_of(&places, 500.0, f64::NAN));
    assert_eq!(window_by(&places, 540.0, 1.00, |p| p.k0), None, "outside the m/z window");
}
