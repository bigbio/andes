//! The share of the signal of an MS3 scan that is not the identified peptide's, from the
//! fragments isolated for it.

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
