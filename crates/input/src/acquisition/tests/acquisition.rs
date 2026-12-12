//! Tests of the per-scan (activation, analyser) tally and the mixed-CID-analyser warning.

use super::*;

const CID: Option<ActivationMethod> = Some(ActivationMethod::CID);
const HCD: Option<ActivationMethod> = Some(ActivationMethod::HCD);
const ION_TRAP: Option<InstrumentType> = Some(InstrumentType::LowRes);
const ORBITRAP: Option<InstrumentType> = Some(InstrumentType::QExactive);

fn tally(scans: &[(Option<ActivationMethod>, Option<InstrumentType>, usize)]) -> Ms2Tally {
    let mut t = Ms2Tally::default();
    for &(a, i, n) in scans {
        for _ in 0..n {
            t.add(a, i);
        }
    }
    t
}

#[test]
fn analyzer_is_kept_when_no_scan_names_an_activation() {
    let t = tally(&[(None, Some(InstrumentType::OrbitrapAstral), 64)]);
    assert_eq!(t.dominant(), (None, Some(InstrumentType::OrbitrapAstral)));
}

#[test]
fn activation_is_kept_when_no_scan_names_an_analyzer() {
    let t = tally(&[(Some(ActivationMethod::ETD), None, 3)]);
    assert_eq!(t.dominant(), (Some(ActivationMethod::ETD), None));
}

#[test]
fn dominant_acquisition_is_the_most_frequent_activation_and_its_analyser() {
    let t = tally(&[(CID, ION_TRAP, 10), (HCD, ORBITRAP, 54)]);
    assert_eq!(t.dominant(), (HCD, ORBITRAP));
    let t = tally(&[(CID, ORBITRAP, 64)]);
    assert_eq!(t.dominant(), (CID, ORBITRAP));
}

#[test]
fn the_analyser_is_taken_from_the_scans_of_the_dominant_activation() {
    let t = tally(&[(CID, ION_TRAP, 30), (CID, ORBITRAP, 4), (HCD, ORBITRAP, 30)]);
    assert_eq!(t.dominant(), (CID, ION_TRAP));
    let t = tally(&[(HCD, ORBITRAP, 40), (CID, ION_TRAP, 24)]);
    assert_eq!(t.dominant(), (HCD, ORBITRAP));
}

#[test]
fn no_analyser_is_borrowed_from_the_scans_of_another_activation() {
    let t = tally(&[(CID, None, 40), (HCD, ORBITRAP, 10)]);
    assert_eq!(t.dominant(), (CID, None));
}

#[test]
fn activation_count_sums_over_analysers() {
    let t = tally(&[(CID, ION_TRAP, 3), (CID, ORBITRAP, 2), (HCD, ORBITRAP, 7)]);
    assert_eq!(t.activation_count(ActivationMethod::CID), 5);
    assert_eq!(t.activation_count(ActivationMethod::ETD), 0);
    assert_eq!(t.scans(), 12);
}

#[test]
fn cid_read_in_both_analysers_is_reported() {
    let file = Path::new("dir/run.raw");
    let pqd = Some(ActivationMethod::PQD);
    let t = tally(&[(CID, ORBITRAP, 40), (pqd, ION_TRAP, 24)]);
    assert_eq!(t.cid_analyser_split(), Some((24, 40)));
    let w = t.mixed_cid_analysers_warning(file).expect("a warning");
    assert!(
        w.starts_with("dir/run.raw: of the first 64 MS2 scans"),
        "{w}"
    );
    assert!(
        w.contains("24 CID scans were read in the ion trap and 40 in the Orbitrap/FT"),
        "{w}"
    );
    assert!(
        w.contains("--model") && w.contains("--fragment-tol-ppm"),
        "{w}"
    );
    let ft_icr = tally(&[(CID, Some(InstrumentType::HighRes), 1), (CID, ION_TRAP, 1)]);
    assert_eq!(ft_icr.cid_analyser_split(), Some((1, 1)));
}

#[test]
fn cid_read_in_one_analyser_is_not_reported() {
    let file = Path::new("run.raw");
    for t in [
        tally(&[(CID, ORBITRAP, 64)]),
        tally(&[(CID, ION_TRAP, 64)]),
        tally(&[(HCD, ORBITRAP, 40), (CID, ION_TRAP, 24)]),
        tally(&[(CID, ORBITRAP, 40), (HCD, ION_TRAP, 24)]),
    ] {
        assert_eq!(t.mixed_cid_analysers_warning(file), None, "{t:?}");
    }
}

/// The reviewer's mixed .raw tallies: the dominant activation and its analyser disagree with
/// the analyser of the other activation's scans.
fn cid_majority() -> Ms2Tally {
    tally(&[(CID, ION_TRAP, 30), (CID, ORBITRAP, 4), (HCD, ORBITRAP, 30)])
}

fn hcd_majority() -> Ms2Tally {
    tally(&[(HCD, ORBITRAP, 40), (CID, ION_TRAP, 24)])
}

#[test]
fn an_explicit_activation_takes_the_analyser_of_its_own_scans() {
    let meta = AcquisitionMetadata::from_tally(cid_majority());
    assert_eq!(meta.for_activation(HCD), (CID, ORBITRAP));
    assert_eq!(meta.for_activation(CID), (CID, ION_TRAP));
    assert_eq!(meta.for_activation(None), (CID, ION_TRAP));
    let meta = AcquisitionMetadata::from_tally(hcd_majority());
    assert_eq!(meta.for_activation(CID), (HCD, ION_TRAP));
    assert_eq!(meta.for_activation(HCD), (HCD, ORBITRAP));
    assert_eq!(meta.for_activation(None), (HCD, ORBITRAP));
}

#[test]
fn an_activation_the_tally_lacks_takes_the_analyser_of_all_scans() {
    let etd = Some(ActivationMethod::ETD);
    let meta = AcquisitionMetadata::from_tally(cid_majority());
    assert_eq!(meta.records(ActivationMethod::ETD), Some(false));
    assert_eq!(meta.for_activation(etd), (CID, ORBITRAP));
    let meta = AcquisitionMetadata::from_tally(tally(&[(CID, ION_TRAP, 40), (CID, ORBITRAP, 24)]));
    assert_eq!(meta.for_activation(HCD), (CID, ION_TRAP));
    let meta = AcquisitionMetadata::from_tally(tally(&[(CID, None, 64)]));
    assert_eq!(meta.for_activation(HCD), (CID, None));
}

#[test]
fn pqd_scans_count_as_cid_scans() {
    let pqd = Some(ActivationMethod::PQD);
    let t = tally(&[
        (pqd, ION_TRAP, 20),
        (CID, ORBITRAP, 10),
        (HCD, ORBITRAP, 25),
    ]);
    assert_eq!(t.analyser_of(CID), ION_TRAP);
    assert_eq!(t.analyser_of(pqd), ION_TRAP);
    let meta = AcquisitionMetadata::from_tally(t);
    assert_eq!(meta.records(ActivationMethod::CID), Some(true));
    assert_eq!(meta.for_activation(CID), (HCD, ION_TRAP));
    let meta = AcquisitionMetadata::from_tally(tally(&[(pqd, ION_TRAP, 30), (HCD, ORBITRAP, 20)]));
    assert_eq!(meta.for_activation(None), (pqd, ION_TRAP));
}

#[test]
fn a_file_without_a_tally_keeps_its_recorded_analyser() {
    let meta = AcquisitionMetadata::unpaired(CID, ORBITRAP);
    assert_eq!(meta.records(ActivationMethod::HCD), None);
    for requested in [None, CID, HCD] {
        assert_eq!(meta.for_activation(requested), (CID, ORBITRAP));
    }
    let none = AcquisitionMetadata::default();
    assert_eq!(none.for_activation(HCD), (None, None));
    let empty = AcquisitionMetadata::from_tally(Ms2Tally::default());
    assert_eq!(empty.for_activation(HCD), (None, None));
}

#[test]
fn pqd_read_from_the_thermo_filter_keeps_an_ion_trap_run_on_the_ion_trap() {
    let pqd_it = "ITMS + c NSI d w Full ms2 445.12@pqd35.00 [110.00-1790.00]";
    let recovered =
        crate::mzml::filter_last_reaction_is_pqd(pqd_it).then_some(ActivationMethod::PQD);
    assert_eq!(recovered, Some(ActivationMethod::PQD));
    let t = tally(&[(recovered, ION_TRAP, 60), (CID, ORBITRAP, 4)]);
    assert_eq!(t.dominant(), (recovered, ION_TRAP));
    assert_eq!(t.cid_analyser_split(), Some((60, 4)));
    let meta = AcquisitionMetadata::from_tally(t);
    assert_eq!(meta.for_activation(CID), (recovered, ION_TRAP));
    assert_eq!(meta.for_activation(None), (recovered, ION_TRAP));
    let unrecovered = tally(&[(None, ION_TRAP, 60), (CID, ORBITRAP, 4)]);
    assert_eq!(unrecovered.analyser_of(CID), ORBITRAP);
}
