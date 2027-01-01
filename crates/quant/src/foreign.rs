//! The share of the signal of an MS3 scan that is not the identified peptide's, from the
//! fragments isolated for it.

use model::mass::ISOTOPE;
use model::Tolerance;

/// Peaks of a fragment's isotope pattern that count as its own, the monoisotopic one included.
const ISOTOPE_PEAKS: u8 = 3;

/// A fragment ion of the identified peptide by its monoisotopic m/z; `tagged` when it carries
/// the isobaric tag, so that it yields reporter ions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FragmentIon {
    pub mz: f64,
    pub charge: u8,
    pub tagged: bool,
}

/// The `peaks` inside any of the m/z `windows`.
pub fn isolated(peaks: &[(f64, f32)], windows: &[(f64, f64)]) -> Vec<(f64, f32)> {
    peaks
        .iter()
        .filter(|p| windows.iter().any(|w| (w.0..=w.1).contains(&p.0)))
        .copied()
        .collect()
}

/// The share of the isolated signal that no tagged fragment explains; what only an untagged
/// fragment explains yields no reporters and counts for neither side. `None` without a signal.
pub fn foreign_share(isolated: &[(f64, f32)], ions: &[FragmentIon], tol: Tolerance) -> Option<f32> {
    let (tagged, untagged) = (isotope_ladder(ions, true), isotope_ladder(ions, false));
    let (mut own, mut foreign) = (0.0f64, 0.0f64);
    for &(mz, intensity) in isolated {
        if matches_any(&tagged, mz, tol) {
            own += f64::from(intensity);
        } else if !matches_any(&untagged, mz, tol) {
            foreign += f64::from(intensity);
        }
    }
    let total = own + foreign;
    (total > 0.0).then(|| (foreign / total) as f32)
}

fn isotope_ladder(ions: &[FragmentIon], tagged: bool) -> Vec<f64> {
    let mut mzs: Vec<f64> = ions
        .iter()
        .filter(|i| i.tagged == tagged)
        .flat_map(|i| {
            let spacing = ISOTOPE / f64::from(i.charge.max(1));
            (0..ISOTOPE_PEAKS).map(move |k| i.mz + f64::from(k) * spacing)
        })
        .collect();
    mzs.sort_by(f64::total_cmp);
    mzs
}

fn matches_any(sorted: &[f64], mz: f64, tol: Tolerance) -> bool {
    let tol = tol.as_da(mz);
    let next = sorted.partition_point(|&m| m < mz - tol);
    sorted.get(next).is_some_and(|&m| m <= mz + tol)
}

#[cfg(test)]
mod tests {
    use super::*;

    const TOL: Tolerance = Tolerance::Ppm(20.0);

    fn ion(mz: f64, charge: u8, tagged: bool) -> FragmentIon {
        FragmentIon { mz, charge, tagged }
    }

    #[test]
    fn only_the_peaks_inside_a_window_are_isolated() {
        let peaks = [
            (399.0, 1.0),
            (400.0, 2.0),
            (402.0, 3.0),
            (402.1, 4.0),
            (500.0, 5.0),
        ];
        assert_eq!(
            isolated(&peaks, &[(400.0, 402.0), (401.5, 402.05), (499.0, 501.0)]),
            [(400.0, 2.0), (402.0, 3.0), (500.0, 5.0)]
        );
        assert!(isolated(&peaks, &[]).is_empty());
    }

    #[test]
    fn what_no_fragment_explains_is_foreign() {
        let peaks = [(400.0, 30.0), (400.3, 10.0)];
        assert_eq!(
            foreign_share(&peaks, &[ion(400.0, 1, true)], TOL),
            Some(0.25)
        );
        assert_eq!(foreign_share(&peaks, &[], TOL), Some(1.0));
    }

    #[test]
    fn the_isotope_peaks_of_a_fragment_are_its_own() {
        let peaks = [
            (400.0, 20.0),
            (400.0 + ISOTOPE / 2.0, 10.0),
            (400.0 + ISOTOPE, 10.0),
            (400.0 + 1.5 * ISOTOPE, 40.0),
        ];
        assert_eq!(
            foreign_share(&peaks, &[ion(400.0, 2, true)], TOL),
            Some(0.5)
        );
    }

    #[test]
    fn a_fragment_without_the_tag_gives_no_reporters_and_counts_for_neither() {
        let peaks = [(400.0, 30.0), (400.3, 10.0), (410.0, 500.0)];
        let ions = [ion(400.0, 1, true), ion(410.0, 1, false)];
        assert_eq!(foreign_share(&peaks, &ions, TOL), Some(0.25));
        let both = [ion(400.0, 1, true), ion(400.0, 1, false)];
        assert_eq!(foreign_share(&peaks[..2], &both, TOL), Some(0.25));
    }

    #[test]
    fn without_a_signal_there_is_no_share() {
        assert_eq!(foreign_share(&[], &[ion(400.0, 1, true)], TOL), None);
        let untagged = [ion(400.0, 1, false)];
        assert_eq!(foreign_share(&[(400.0, 5.0)], &untagged, TOL), None);
    }
}
