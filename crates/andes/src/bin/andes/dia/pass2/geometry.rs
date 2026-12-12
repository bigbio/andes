//! Per-run scan windows and mass tolerances for DIA pass 2.
//!
//! Derives pass 2's cycle windows from the joint model's pilot peak width and its MS1 matching
//! tolerance from the run's measured MS1 mass-error spread, anchored so an Orbitrap Astral run
//! reproduces the previous fixed cycle windows.

use crate::dia::joint::{
    COELUTE_PER_WIDTH, DEFAULT_PEAK_WIDTH, DEFAULT_PRESENT_PPM, PRESENT_PER_SPREAD, PRESENT_PPM_MIN,
};

use super::{HALF_CYCLES, QUANT_MIN_HALF_CYCLES};

/// Ratio of the quantity and correlation half-window to the run's peak width: 2 cycles at the
/// default width [`DEFAULT_PEAK_WIDTH`] (dimensionless).
const HALF_PER_WIDTH: f64 = 0.8;
/// Ratio of the MS1 half-window to the run's peak width, both in time: 5 scans at the default
/// width [`DEFAULT_PEAK_WIDTH`] with one MS1 scan per cycle (dimensionless).
const MS1_HALF_PER_WIDTH: f64 = 2.0;
/// MS1 window (ppm) in which a run's MS1 mass errors are first measured; wide enough for TOF MS1.
/// It also caps the learned MS1 tolerance: errors are only measured inside it.
pub(super) const MS1_PILOT_PPM: f64 = 20.0;

/// Per-run scan windows (cycles / scans) and mass tolerances (ppm) for pass 2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Geometry {
    /// Run peak width (cycles, ~FWHM): the joint pilot's `width`.
    pub(super) width: f64,
    /// Quantity / correlation half-window (cycles); replaces the old `half`.
    pub(super) half: usize,
    /// Co-elution correlation half-window around the apex (cycles).
    pub(super) coelute_half: usize,
    /// Minimum cycle separation from the apex for the second-best cycle: a second-best cycle must
    /// lie outside the co-elution window.
    pub(super) far_cycles: usize,
    /// Half-window of MS1 scans around the fragment apex (scans); at most the trace's half-window
    /// in cycles converted to MS1 scans with `ms1_per_cycle`.
    pub(super) ms1_half: usize,
    /// MS1 scans per cycle of the run ([`ms1_scans_per_cycle`]); 1 when it cannot be measured.
    pub(super) ms1_per_cycle: f64,
    /// Fragment peak matching tolerance (ppm) around each shifted fragment m/z.
    pub(super) frag_ppm: f64,
    /// Precursor isotope matching tolerance (ppm) in MS1 scans.
    pub(super) ms1_ppm: f64,
}

/// Builds a run's pass-2 scan windows from its pilot peak width `width` (cycles), fragment
/// matching tolerance `frag_ppm` (ppm) and MS1 cadence `ms1_per_cycle` (MS1 scans per cycle,
/// [`ms1_scans_per_cycle`]; `None` counts as one); `ms1_ppm` starts at [`DEFAULT_PRESENT_PPM`] and
/// is updated once the run's MS1 mass-error spread has been measured.
pub(super) fn from_width(width: f64, frag_ppm: f64, ms1_per_cycle: Option<f64>) -> Geometry {
    let w = if width.is_finite() && width > 0.0 {
        width
    } else {
        DEFAULT_PEAK_WIDTH
    };
    let max_half = HALF_CYCLES - 1;
    let half = ((HALF_PER_WIDTH * w).round() as usize).clamp(QUANT_MIN_HALF_CYCLES, max_half);
    let coelute_half = ((COELUTE_PER_WIDTH * w).round() as usize).clamp(1, max_half);
    let ms1_per_cycle = ms1_per_cycle
        .filter(|r| r.is_finite() && *r > 0.0)
        .unwrap_or(1.0);
    let ms1_max_half = ((max_half as f64 * ms1_per_cycle).round() as usize).max(1);
    let ms1_half =
        ((MS1_HALF_PER_WIDTH * w * ms1_per_cycle).round() as usize).clamp(1, ms1_max_half);
    Geometry {
        width: w,
        half,
        coelute_half,
        far_cycles: coelute_half,
        ms1_half,
        ms1_per_cycle,
        frag_ppm,
        ms1_ppm: DEFAULT_PRESENT_PPM,
    }
}

/// MS1 scans per cycle of a run: the median spacing of consecutive cycles of its isolation
/// windows (`window_rt`, one RT series per window) over the median spacing of consecutive MS1
/// scans (`ms1_rt`), both in the same unit. `None` when either spacing cannot be measured.
pub(super) fn ms1_scans_per_cycle(window_rt: &[&[f64]], ms1_rt: &[f64]) -> Option<f64> {
    let median_step = |steps: Vec<f64>| -> Option<f64> {
        let mut v: Vec<f64> = steps
            .into_iter()
            .filter(|d| d.is_finite() && *d > 0.0)
            .collect();
        if v.is_empty() {
            return None;
        }
        v.sort_by(f64::total_cmp);
        let n = v.len();
        Some(if n % 2 == 1 {
            v[n / 2]
        } else {
            0.5 * (v[n / 2 - 1] + v[n / 2])
        })
    };
    let cycle = median_step(
        window_rt
            .iter()
            .flat_map(|rt| rt.windows(2).map(|w| w[1] - w[0]))
            .collect(),
    )?;
    let ms1 = median_step(ms1_rt.windows(2).map(|w| w[1] - w[0]).collect())?;
    Some(cycle / ms1)
}

/// MS1 peak matching tolerance (ppm) from the run's measured MS1 mass-error spread (robust SD)
/// and median offset `offset_ppm`: MS1 peaks are looked up at the uncorrected precursor m/z, so
/// the window covers the offset as well as the spread. Falls back to [`DEFAULT_PRESENT_PPM`]
/// widened by the offset (at most [`MS1_PILOT_PPM`]) when `ms1_sd` is absent, non-finite or
/// non-positive; the offset is 0 when it was not measured.
pub(super) fn ms1_tolerance(ms1_sd: Option<f64>, offset_ppm: f64) -> f64 {
    let offset = if offset_ppm.is_finite() { offset_ppm.abs() } else { 0.0 };
    match ms1_sd.filter(|s| s.is_finite() && *s > 0.0) {
        Some(sd) => (PRESENT_PER_SPREAD * sd + offset).clamp(PRESENT_PPM_MIN, MS1_PILOT_PPM),
        None => (DEFAULT_PRESENT_PPM + offset).min(MS1_PILOT_PPM),
    }
}

/// Logs one run's resolved pass-2 scan windows and mass tolerances.
pub(super) fn log(
    run: usize,
    geo: &Geometry,
    n_profiles: usize,
    run_spread: Option<f64>,
    ms1_sd: Option<f64>,
) {
    let width_src = if n_profiles > 0 {
        format!("{n_profiles} confident profiles")
    } else {
        "fallback".to_string()
    };
    let frag_src = match run_spread.filter(|s| s.is_finite() && *s > 0.0) {
        Some(s) => format!("from spread {s:.2} ppm"),
        None => "default".to_string(),
    };
    let ms1_src = match ms1_sd.filter(|s| s.is_finite() && *s > 0.0) {
        Some(s) => format!("from spread {s:.2} ppm"),
        None => "fallback".to_string(),
    };
    log::info!(
        target: "dia",
        "pass 2 geometry, run {run}: peak width {:.2} cycles ({width_src}), quantity ±{}, \
         co-elution ±{}, far > {}, MS1 ±{} scans ({:.2} MS1 scans per cycle), fragment {:.1} ppm ({frag_src}), \
         MS1 {:.1} ppm ({ms1_src})",
        geo.width,
        geo.half,
        geo.coelute_half,
        geo.far_cycles,
        geo.ms1_half,
        geo.ms1_per_cycle,
        geo.frag_ppm,
        geo.ms1_ppm,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dia::pass2::Window;

    #[test]
    fn astral_width_reproduces_the_old_windows() {
        let g = from_width(2.55, 7.15, Some(1.0));
        assert_eq!(g.half, 2);
        assert_eq!(g.coelute_half, 3);
        assert_eq!(g.far_cycles, 3);
        assert_eq!(g.ms1_half, 5);
        assert!((g.frag_ppm - 7.15).abs() < 1e-12);
    }

    #[test]
    fn the_ms1_window_follows_the_runs_ms1_cadence() {
        let cycle: Vec<f64> = (0..20).map(|k| 0.01 * f64::from(k)).collect();
        let ms1: Vec<f64> = (0..40).map(|k| 0.005 * f64::from(k)).collect();
        let r = ms1_scans_per_cycle(&[cycle.as_slice(), cycle.as_slice()], &ms1).unwrap();
        assert!((r - 2.0).abs() < 1e-9);
        assert_eq!(from_width(2.55, 7.15, Some(r)).ms1_half, 10);
        assert_eq!(from_width(2.55, 7.15, Some(f64::NAN)).ms1_half, 5);
        assert_eq!(ms1_scans_per_cycle(&[cycle.as_slice()], &[1.0]), None);
        let one: &[f64] = &[1.0];
        assert_eq!(ms1_scans_per_cycle(&[one], &ms1), None);
    }

    #[test]
    fn the_ms1_window_bound_is_the_trace_reach_in_ms1_scans() {
        let max_half = HALF_CYCLES - 1;
        assert_eq!(from_width(10.0, 7.0, Some(1.0)).ms1_half, 20);
        assert_eq!(from_width(10.0, 7.0, Some(2.0)).ms1_half, 40, "20 cycles at 2 scans a cycle");
        assert_eq!(from_width(100.0, 7.0, Some(1.0)).ms1_half, max_half);
        assert_eq!(from_width(100.0, 7.0, Some(2.0)).ms1_half, 2 * max_half);
        assert_eq!(from_width(100.0, 7.0, Some(0.5)).ms1_half, max_half.div_ceil(2));
        assert_eq!(from_width(2.55, 7.15, Some(0.01)).ms1_half, 1);
    }

    #[test]
    fn wide_peaks_widen_every_window() {
        let g = from_width(4.5, 21.0, None);
        assert_eq!(g.half, 4);
        assert_eq!(g.coelute_half, 5);
        assert_eq!(g.far_cycles, 5);
        assert_eq!(g.ms1_half, 9);
    }

    #[test]
    fn windows_stay_inside_the_trace() {
        let wide = from_width(100.0, 7.0, Some(1.0));
        assert!(wide.half < HALF_CYCLES);
        assert!(wide.coelute_half < HALF_CYCLES);
        assert!(wide.far_cycles < HALF_CYCLES);
        assert!(wide.ms1_half < HALF_CYCLES);

        let narrow = from_width(0.1, 7.0, Some(1.0));
        assert_eq!(narrow.half, QUANT_MIN_HALF_CYCLES);
        assert_eq!(narrow.coelute_half, 1);
        assert_eq!(narrow.far_cycles, 1);
        assert_eq!(narrow.ms1_half, 1);
    }

    #[test]
    fn ms1_tolerance_follows_the_spread_and_the_offset() {
        assert_eq!(ms1_tolerance(Some(0.5), 0.0), 2.5);
        assert_eq!(ms1_tolerance(Some(0.5), -4.0), 6.5);
        assert_eq!(ms1_tolerance(Some(4.0), 0.0), MS1_PILOT_PPM);
        assert_eq!(ms1_tolerance(Some(0.1), 0.0), PRESENT_PPM_MIN);
        assert_eq!(ms1_tolerance(None, 0.0), DEFAULT_PRESENT_PPM);
        assert_eq!(ms1_tolerance(None, 3.0), DEFAULT_PRESENT_PPM + 3.0);
        assert_eq!(ms1_tolerance(Some(f64::NAN), 0.0), DEFAULT_PRESENT_PPM);
    }

    #[test]
    fn window_peak_honours_its_tolerance() {
        let mz = 500.0;
        let scan = [(mz * (1.0 + 10.0 * 1e-6), 100.0f32)];
        let mut w = Window::for_test(vec![1.0], vec![scan.as_slice()]);
        w.frag_ppm = 21.0;
        assert_eq!(w.peak(0, mz), Some((100.0, 0)));
        w.frag_ppm = 7.0;
        assert_eq!(w.peak(0, mz), None);
    }
}
