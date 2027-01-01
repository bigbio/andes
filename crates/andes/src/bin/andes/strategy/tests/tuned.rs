use super::*;

fn ppm(v: f64) -> PrecursorTolerance {
    PrecursorTolerance::symmetric(Tolerance::Ppm(v))
}

fn params(shift_ppm: f64, tolerance: PrecursorTolerance) -> SearchParams {
    let mut p = SearchParams::default_tryptic(
        model::amino_acid::set::AminoAcidSetBuilder::new_standard()
            .build()
            .unwrap(),
    );
    p.precursor_mass_shift_ppm = shift_ppm;
    p.precursor_tolerance = tolerance;
    p
}

/// A sample searched on a database of its own learns its own calibration. What it chose is run
/// with the calibration of the run, so the sample's shift and tolerance must not reach it.
#[test]
fn a_choice_takes_the_calibration_of_the_run_and_keeps_a_tolerance_the_sample_chose() {
    let (semi, wide) = (params(3.0, ppm(6.0)), params(3.0, ppm(50.0)));
    let compared = |stage: &str, params: Option<SearchParams>| Decision {
        stage: stage.to_string(),
        params,
        kept: true,
        note: String::new(),
    };
    let mut tuned = Tuned {
        main: params(3.0, ppm(6.0)),
        kept: vec![
            ("semi".to_string(), semi.clone()),
            ("tolerance".to_string(), wide.clone()),
        ],
        decisions: vec![
            compared("semi", Some(semi)),
            compared("tolerance", Some(wide)),
            compared("other", None),
        ],
        spectra: 5000,
    };
    tuned.recalibrate(ppm(6.0), (4.5, ppm(7.0)));
    let seen = |p: &SearchParams| (p.precursor_mass_shift_ppm, p.precursor_tolerance);
    assert_eq!(seen(&tuned.main), (4.5, ppm(7.0)));
    assert_eq!(seen(&tuned.kept[0].1), (4.5, ppm(7.0)));
    assert_eq!(seen(&tuned.kept[1].1), (4.5, ppm(50.0)));
    let written: Vec<_> = tuned
        .decisions
        .iter()
        .filter_map(|d| d.params.as_ref().map(seen))
        .collect();
    assert_eq!(written, vec![(4.5, ppm(7.0)), (4.5, ppm(50.0))]);
}
