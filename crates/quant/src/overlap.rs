//! Isotope peaks of other known ions on a probe's traces.
//!
//! For every probe (a target or any decoy hypothesis of one library entry in one run), counts the
//! known ions of the run (the caller's choice; finalize uses the identified targets) that put one
//! of the isotope peaks their own fit used on a trace the probe used, inside the mass tolerance,
//! while co-eluting (apex distance within the sum of the two widths), and the largest height ratio
//! of such a peak to the probe's own height on that trace. The same computation runs for targets
//! and decoys.

use crate::evidence::MAX_ISOTOPES;
use model::mass::ISOTOPE;

/// The largest height ratio kept; a ratio this large already means the trace is the other ion's.
pub const MAX_SHARE: f32 = 1.0e3;

/// A known ion of the run: library entry, scan series, monoisotopic m/z, charge, apex, width, the
/// bit mask of the isotope traces its fit used and the fitted height on each isotope trace.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Known {
    pub precursor: u32,
    pub series: u32,
    pub mz: f64,
    pub charge: u8,
    pub t0: f64,
    pub w: f64,
    pub used: u8,
    pub heights: [f64; MAX_ISOTOPES],
}

/// A probe: library entry, scan series (FAIMS compensation voltage group; only ions of the same
/// series share traces), probed monoisotopic m/z, charge, fitted apex and width, the bit mask of
/// the isotope traces its fit used and its fitted height on each trace.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Query {
    pub precursor: u32,
    pub series: u32,
    pub mz: f64,
    pub charge: u8,
    pub t0: f64,
    pub w: f64,
    pub used: u8,
    pub heights: [f64; MAX_ISOTOPES],
}

/// The overlap of one probe: the number of other known ions with a peak on its used traces, and
/// the largest height ratio of such a peak to the probe's own height on that trace (0 when none).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Overlap {
    pub n: u16,
    pub share: f32,
}

/// The overlap of every query against the known ions, with the mass tolerance `tol_ppm`.
pub fn overlaps(known: &[Known], queries: &[Query], tol_ppm: f64) -> Vec<Overlap> {
    let mut peaks: Vec<(f64, u32, u8)> = Vec::with_capacity(known.len() * MAX_ISOTOPES);
    for (j, k) in known.iter().enumerate() {
        if !(k.t0.is_finite() && k.w.is_finite()) {
            continue;
        }
        let step = ISOTOPE / f64::from(k.charge.max(1));
        for i in 0..MAX_ISOTOPES {
            if (k.used >> i) & 1 == 1 && k.heights[i] > 0.0 {
                peaks.push((k.mz + i as f64 * step, j as u32, i as u8));
            }
        }
    }
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mzs: Vec<f64> = peaks.iter().map(|p| p.0).collect();
    let mut hits: Vec<u32> = Vec::new();
    queries
        .iter()
        .map(|q| {
            hits.clear();
            let mut share = 0.0f64;
            if !(q.t0.is_finite() && q.w.is_finite()) {
                return Overlap::default();
            }
            let step = ISOTOPE / f64::from(q.charge.max(1));
            for i in 0..MAX_ISOTOPES {
                if (q.used >> i) & 1 == 0 || q.heights[i] <= 0.0 {
                    continue;
                }
                let own = q.mz + i as f64 * step;
                let tol = own * tol_ppm * 1e-6;
                let lo = mzs.partition_point(|&m| m < own - tol);
                let hi = mzs.partition_point(|&m| m <= own + tol);
                for &(_, j, k) in &peaks[lo..hi] {
                    let other = &known[j as usize];
                    if other.precursor == q.precursor
                        || other.series != q.series
                        || (other.t0 - q.t0).abs() > other.w + q.w
                    {
                        continue;
                    }
                    hits.push(j);
                    share = share.max(other.heights[k as usize] / q.heights[i]);
                }
            }
            hits.sort_unstable();
            hits.dedup();
            Overlap {
                n: hits.len().min(u16::MAX as usize) as u16,
                share: (share as f32).min(MAX_SHARE),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn known(precursor: u32, mz: f64, charge: u8, t0: f64, h: f64) -> Known {
        Known {
            precursor,
            series: 0,
            mz,
            charge,
            t0,
            w: 5.0,
            used: 0b1111,
            heights: [h, h / 2.0, h / 4.0, h / 8.0],
        }
    }

    fn query(precursor: u32, mz: f64, t0: f64, used: u8) -> Query {
        Query {
            precursor,
            series: 0,
            mz,
            charge: 2,
            t0,
            w: 5.0,
            used,
            heights: [100.0, 50.0, 25.0, 12.5],
        }
    }

    #[test]
    fn another_ions_isotope_peak_on_a_used_trace_counts_with_its_height_ratio() {
        let other = known(7, 500.0 - ISOTOPE / 2.0, 2, 100.0, 400.0);
        let o = overlaps(&[other], &[query(1, 500.0, 102.0, 0b0111)], 10.0);
        assert_eq!(o[0].n, 1);
        assert!((o[0].share - 2.0).abs() < 1e-6);
    }

    #[test]
    fn the_probes_own_entry_a_distant_apex_or_an_unused_trace_do_not_count() {
        let own = known(1, 500.0, 2, 100.0, 400.0);
        let late = known(7, 500.0, 2, 200.0, 400.0);
        let on_m3 = known(8, 500.0 + 3.0 * ISOTOPE / 2.0, 2, 100.0, 400.0);
        let o = overlaps(&[own, late, on_m3], &[query(1, 500.0, 100.0, 0b0111)], 10.0);
        assert_eq!(o[0], Overlap::default());
    }

    #[test]
    fn a_peak_outside_the_mass_tolerance_does_not_count_and_ions_count_once() {
        let near = known(7, 500.0 * (1.0 + 20e-6), 2, 100.0, 50.0);
        let twice = known(9, 500.0, 1, 100.0, 50.0);
        let o = overlaps(&[near, twice], &[query(1, 500.0, 100.0, 0b1111)], 10.0);
        assert_eq!(o[0].n, 1);
        assert!((o[0].share - 1.0).abs() < 1e-6);
    }

    #[test]
    fn another_series_a_non_positive_own_height_or_a_non_finite_apex_does_not_count() {
        let mut other_cv = known(7, 500.0 - ISOTOPE / 2.0, 2, 100.0, 400.0);
        other_cv.series = 2;
        let o = overlaps(&[other_cv], &[query(1, 500.0, 100.0, 0b0111)], 10.0);
        assert_eq!(o[0], Overlap::default());
        let on_m0 = known(7, 500.0, 2, 100.0, 400.0);
        let mut flat = query(1, 500.0, 100.0, 0b0001);
        flat.heights[0] = -5.0;
        assert_eq!(overlaps(&[on_m0], &[flat], 10.0)[0], Overlap::default());
        let mut nan = query(1, 500.0, f64::NAN, 0b0001);
        nan.heights[0] = 100.0;
        assert_eq!(overlaps(&[on_m0], &[nan], 10.0)[0], Overlap::default());
    }

    #[test]
    fn a_known_ions_unused_or_empty_trace_does_not_count() {
        let mut other = known(7, 500.0 - ISOTOPE / 2.0, 2, 100.0, 400.0);
        other.used = 0b0101;
        let mut empty = known(9, 500.0 - ISOTOPE, 2, 100.0, 400.0);
        empty.heights[2] = 0.0;
        let o = overlaps(&[other, empty], &[query(1, 500.0, 100.0, 0b0001)], 10.0);
        assert_eq!(o[0], Overlap::default());
    }
}
