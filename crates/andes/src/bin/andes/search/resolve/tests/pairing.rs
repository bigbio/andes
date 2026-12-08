//! Regression tests of the analyser an explicit `--fragmentation` is paired with on a Thermo
//! .raw tally whose dominant activation was read in another analyser than the scans of the
//! explicit one: the acquisition and the routed model follow the scans of the explicit
//! activation, as input detection and model resolution compute them.

use std::path::Path;

use input::acquisition::{AcquisitionMetadata, Ms2Tally};
use model::enzyme::Enzyme;
use model::{ActivationMethod, InstrumentType};

use super::inputs::detected_acquisition;
use super::scorer::routed_selection;
use crate::acquisition::Acquisition;
use crate::cli::{Fragmentation, Protocol};
use crate::models::load_param_from_store;

const CID: ActivationMethod = ActivationMethod::CID;
const HCD: ActivationMethod = ActivationMethod::HCD;
const ION_TRAP: InstrumentType = InstrumentType::LowRes;
const ORBITRAP: InstrumentType = InstrumentType::QExactive;

fn raw(scans: &[(ActivationMethod, InstrumentType, usize)]) -> AcquisitionMetadata {
    let mut t = Ms2Tally::default();
    for &(a, i, n) in scans {
        for _ in 0..n {
            t.add(Some(a), Some(i));
        }
    }
    AcquisitionMetadata::from_tally(t)
}

/// The model id and the resolution class of a tryptic run of `meta` with `fragmentation`,
/// resolved as `detect_inputs` and `resolve_scoring_model` do.
fn resolve(meta: &AcquisitionMetadata, fragmentation: Fragmentation) -> (String, bool) {
    let file = Path::new("run.raw");
    let detected = detected_acquisition(meta, fragmentation, file);
    let acquisition = Acquisition::resolve(
        detected.0,
        detected.1,
        None,
        None,
        None,
        input::Ms2MetaSample::default(),
    )
    .with_raw_file(true);
    let (activation, instrument) = routed_selection(
        detected,
        fragmentation,
        (None, None),
        &acquisition,
        file,
        true,
    );
    let (model_id, _) = load_param_from_store(
        activation,
        instrument,
        Protocol::Auto,
        Enzyme::Trypsin,
        None,
        None,
    )
    .expect("bundled store");
    (model_id, acquisition.high_res)
}

#[test]
fn explicit_hcd_on_a_cid_majority_run_takes_the_orbitrap_of_the_hcd_scans() {
    let meta = raw(&[(CID, ION_TRAP, 30), (CID, ORBITRAP, 4), (HCD, ORBITRAP, 30)]);
    assert_eq!(
        resolve(&meta, Fragmentation::Hcd),
        ("hcd_qexactive_tryp".to_string(), true)
    );
    assert_eq!(
        resolve(&meta, Fragmentation::Auto),
        ("cid_lowres_tryp".to_string(), false)
    );
    assert_eq!(
        resolve(&meta, Fragmentation::Cid),
        ("cid_lowres_tryp".to_string(), false)
    );
}

#[test]
fn explicit_cid_on_an_hcd_majority_run_takes_the_ion_trap_of_the_cid_scans() {
    let meta = raw(&[(HCD, ORBITRAP, 40), (CID, ION_TRAP, 24)]);
    assert_eq!(
        resolve(&meta, Fragmentation::Cid),
        ("cid_lowres_tryp".to_string(), false)
    );
    assert_eq!(
        resolve(&meta, Fragmentation::Auto),
        ("hcd_qexactive_tryp".to_string(), true)
    );
    assert_eq!(
        resolve(&meta, Fragmentation::Hcd),
        ("hcd_qexactive_tryp".to_string(), true)
    );
}

#[test]
fn an_explicit_activation_the_run_lacks_takes_the_analyser_of_all_scans() {
    let meta = raw(&[
        (CID, ION_TRAP, 30),
        (ActivationMethod::ETD, ORBITRAP, 20),
        (ActivationMethod::UVPD, ORBITRAP, 14),
    ]);
    assert_eq!(meta.analyser, Some(ION_TRAP));
    assert_eq!(
        detected_acquisition(&meta, Fragmentation::Hcd, Path::new("run.raw")),
        (Some(CID), Some(ORBITRAP))
    );
    assert_eq!(
        resolve(&meta, Fragmentation::Hcd),
        ("hcd_qexactive_tryp".to_string(), true)
    );
}

#[test]
fn an_mzml_without_a_tally_keeps_its_recorded_analyser() {
    let meta = AcquisitionMetadata::unpaired(Some(CID), Some(ION_TRAP));
    assert_eq!(
        detected_acquisition(&meta, Fragmentation::Hcd, Path::new("run.mzML")),
        (Some(CID), Some(ION_TRAP))
    );
}
