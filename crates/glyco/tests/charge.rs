//! `--glyco-y-max-charge` below 3: the setting is one per process, so this file holds one test.

use glyco::backbone::{
    best_frag_intensity, init_y_max_charge, y0y1_anchor_intensity, SpectrumStats,
};
use glyco::glycan::mass::PROTON;

#[test]
fn y_ions_above_the_largest_charge_are_not_matched() {
    init_y_max_charge(1);
    let neutral = 1_500.0;
    let peak = |z: f64| vec![(neutral / z + PROTON, 100.0_f32)];
    let matched = |peaks: &[(f64, f32)]| best_frag_intensity(peaks, true, neutral, 20.0, 4);
    assert_eq!(matched(&peak(1.0)), 100.0);
    assert_eq!(
        matched(&peak(2.0)),
        0.0,
        "a 2+ ion at a largest charge of 1"
    );
    assert_eq!(
        matched(&peak(3.0)),
        0.0,
        "a 3+ ion at a largest charge of 1"
    );

    let anchor = |peaks: &[(f64, f32)]| {
        y0y1_anchor_intensity(peaks, &SpectrumStats::new(peaks), neutral, 3, 20.0)
    };
    assert_eq!(anchor(&peak(1.0)), 1.0);
    assert_eq!(anchor(&peak(2.0)), 0.0);
}
