//! Tests of the MS1 series of a run by FAIMS voltage.

use quant::ms1::Ms1Scan;

use super::*;

/// A run of twelve scans, one a second, that cycles through `voltages`.
fn run(voltages: &[Option<f32>]) -> Voltages {
    let scans = (0..12)
        .zip(voltages.iter().cycle())
        .map(|(i, &faims_cv)| Ms1Scan {
            rt: f64::from(i),
            peaks: vec![(500.0, 1000.0)],
            faims_cv,
            ..Ms1Scan::default()
        })
        .collect();
    Voltages::of(Ms1RunIndex::new(scans))
}

/// The first scan time and the number of scans of the series at `voltage`.
fn series(run: &Voltages, voltage: Option<f32>) -> Option<(f64, usize)> {
    let ms1 = run.at(voltage)?;
    Some((ms1.rt(0), ms1.len()))
}

#[test]
fn each_voltage_of_a_run_is_a_series_of_its_own() {
    let run = run(&[Some(-45.0), Some(-60.0), Some(-75.0)]);
    assert_eq!(series(&run, Some(-45.0)), Some((0.0, 4)));
    assert_eq!(series(&run, Some(-60.0)), Some((1.0, 4)));
    assert_eq!(series(&run, Some(-75.0)), Some((2.0, 4)));
    assert_eq!(series(&run, Some(-50.0)), None, "no scans at this voltage");
    assert_eq!(series(&run, None), None, "the voltage is not known");
    assert_eq!(run.step_s(), Some(3.0), "between scans of one voltage");
}

#[test]
fn a_run_of_at_most_one_voltage_is_one_series() {
    for voltage in [None, Some(-45.0)] {
        let run = run(&[voltage]);
        for asked in [None, Some(-45.0), Some(-60.0)] {
            assert_eq!(series(&run, asked), Some((0.0, 12)));
        }
        assert_eq!(run.step_s(), Some(1.0));
    }
}
