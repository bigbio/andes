//! Tests of the DIA calibrations: the retention-time calibration sizes and the trial fragment
//! offsets of the fragment error measurement.

use super::calibrate::{dia_rt_cal_sizes, measures_fragment_error, trial_fragment_offsets};

#[test]
fn trial_fragment_offsets_cover_the_measurement_window_without_gaps() {
    let window = search::fragments::error::MEASURE_WINDOW_PPM;
    let (step, trials) = trial_fragment_offsets(window);
    assert!(step > 0.0);
    assert!(trials.contains(&0.0));
    assert_eq!(trials.len() % 2, 1);
    for pair in trials.windows(2) {
        assert!((pair[1] - pair[0] - step).abs() < 1e-9);
    }
    let last = trials.last().copied().unwrap_or(0.0);
    assert!(last <= window);
    assert!(last + step >= window);
    assert_eq!(trials.first().copied().unwrap_or(0.0), -last);
}

#[test]
fn the_rt_calibration_sample_doubles_up_to_the_whole_run() {
    assert_eq!(
        dia_rt_cal_sizes(292_883),
        [5_858, 11_716, 23_432, 46_864, 93_728, 187_456, 292_883]
    );
    assert_eq!(dia_rt_cal_sizes(12_032), [2_000, 4_000, 8_000, 12_032]);
    assert_eq!(dia_rt_cal_sizes(1_500), [1_500]);
    assert_eq!(dia_rt_cal_sizes(4_000), [2_000, 4_000]);
}

#[test]
fn only_a_fragment_tolerance_flag_turns_the_fragment_error_measurement_off() {
    assert!(measures_fragment_error(true, false, false), "automatic or no fixed tolerance");
    assert!(!measures_fragment_error(true, true, false), "--fragment-tol-* given");
    assert!(!measures_fragment_error(false, false, false), "low-resolution MS2");
    assert!(!measures_fragment_error(true, false, true), "standalone search");
}
