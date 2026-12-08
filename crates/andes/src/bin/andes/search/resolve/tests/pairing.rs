//! Regression tests of the analyser an explicit `--fragmentation` is paired with on a Thermo
//! .raw tally whose dominant activation was read in another analyser than the scans of the
//! explicit one: the acquisition and the routed model follow the scans of the explicit
//! activation, as input detection and model resolution compute them. Also the peak cross-check
//! of CID read in the Orbitrap, which reads only the sampled spectra of the routed activation.

use std::path::Path;

use input::acquisition::{AcquisitionMetadata, Ms2Tally};
use model::enzyme::Enzyme;
use model::{ActivationMethod, InstrumentType};

use super::inputs::{detected_acquisition, sample_evidence};
use super::scorer::routed_selection;
use crate::acquisition::Acquisition;
use crate::cli::{Fragmentation, Protocol};
use crate::models::{
    cli_fragmentation_to_activation_opt, load_param_from_store, peak_cross_check_applies,
};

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
    resolve_with_sample(meta, fragmentation, None)
}

/// [`resolve`] with a spectrum sample of the first input for the peak cross-check, its
/// evidence read as `detect_inputs` reads it.
fn resolve_with_sample(
    meta: &AcquisitionMetadata,
    fragmentation: Fragmentation,
    sample: Option<&[model::Spectrum]>,
) -> (String, bool) {
    resolve_with_probes(meta, fragmentation, sample.map(<[_]>::to_vec), None)
}

/// [`resolve`] with the spectrum sample the input probes read (`probed`) and the one the peak
/// cross-check reads itself when they read none (`on_demand`).
fn resolve_with_probes(
    meta: &AcquisitionMetadata,
    fragmentation: Fragmentation,
    mut probed: Option<Vec<model::Spectrum>>,
    on_demand: Option<Vec<model::Spectrum>>,
) -> (String, bool) {
    let file = Path::new("run.raw");
    let detected = detected_acquisition(meta, fragmentation, file);
    let routed = cli_fragmentation_to_activation_opt(fragmentation).or(detected.0);
    let cross_check = peak_cross_check_applies(routed, detected.1, None);
    let evidence = sample_evidence(
        &mut probed,
        || on_demand,
        routed,
        (false, cross_check, true),
    );
    let acquisition = Acquisition::resolve(
        detected.0,
        detected.1,
        None,
        None,
        evidence,
        input::Ms2MetaSample::default(),
    )
    .with_raw_file(meta.tally.is_some());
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

/// `n` MS2 spectra of `activation` with 30 fragments of random m/z, each with its first 13C
/// isotope peak 1.00335 Da above when `isotopes` (Orbitrap-like), and 60 random peaks of noise.
fn spectra(
    activation: ActivationMethod,
    n: usize,
    isotopes: bool,
    seed: u64,
) -> Vec<model::Spectrum> {
    let mut state = seed;
    let mut uniform = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    (0..n)
        .map(|_| {
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for _ in 0..30 {
                let mz = 150.0 + 1200.0 * uniform();
                peaks.push((mz, 1000.0));
                if isotopes {
                    peaks.push((mz + model::mass::ISOTOPE, 600.0));
                }
            }
            for _ in 0..60 {
                peaks.push((150.0 + 1200.0 * uniform(), 100.0));
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            model::Spectrum {
                peaks,
                activation_method: Some(activation),
                ..Default::default()
            }
        })
        .collect()
}

#[test]
fn ion_trap_cid_with_orbitrap_metadata_is_not_hidden_by_orbitrap_hcd_spectra() {
    let meta = AcquisitionMetadata::unpaired(Some(CID), Some(ORBITRAP));
    let mut sample = spectra(CID, 300, false, 3);
    sample.extend(spectra(HCD, 300, true, 5));
    let pooled = input::infer_fragment_resolution(&sample);
    assert_ne!(pooled.high_res, Some(false), "{}", pooled.describe());
    for fragmentation in [Fragmentation::Auto, Fragmentation::Cid] {
        assert_eq!(
            resolve_with_sample(&meta, fragmentation, Some(sample.as_slice())),
            ("cid_lowres_tryp".to_string(), true)
        );
    }
    let mut few_cid = spectra(CID, 10, false, 3);
    few_cid.extend(spectra(HCD, 300, true, 5));
    assert_eq!(
        resolve_with_sample(&meta, Fragmentation::Auto, Some(few_cid.as_slice())),
        ("hcd_qexactive_tryp".to_string(), true)
    );
}

#[test]
fn orbitrap_cid_is_not_rerouted_by_ion_trap_etd_spectra() {
    let meta = AcquisitionMetadata::unpaired(Some(ActivationMethod::ETD), Some(ORBITRAP));
    let mut sample = spectra(CID, 100, true, 7);
    sample.extend(spectra(ActivationMethod::ETD, 900, false, 11));
    assert_eq!(
        resolve_with_sample(&meta, Fragmentation::Cid, Some(sample.as_slice())),
        ("hcd_qexactive_tryp".to_string(), true)
    );
}

/// The evidence `detect_inputs` reads from the sample: none when neither the metadataless
/// inference nor the cross-check applies, the routed activation's spectra for the
/// cross-check, and the whole sample for a run without analyser metadata.
#[test]
fn the_cross_check_reads_the_routed_activation_and_metadataless_inference_the_whole_sample() {
    let mut sample = spectra(CID, 300, false, 3);
    sample.extend(spectra(HCD, 200, true, 5));
    let read = |metadataless, cross_check| {
        sample_evidence(
            &mut Some(sample.clone()),
            || None,
            Some(CID),
            (metadataless, cross_check, true),
        )
        .map(|e| e.spectra)
    };
    assert_eq!(read(false, false), None);
    assert_eq!(read(false, true), Some(300));
    assert_eq!(read(true, false), Some(500));
    assert_eq!(
        sample_evidence(&mut None, || None, Some(CID), (true, true, true)),
        None
    );
}

/// The cross-check reads the spectrum sample itself when the input probes read none (a
/// `.raw` without isobaric-label detection, an mzML with `--fragment-tol-da`), so ion-trap CID
/// peaks under Orbitrap metadata keep the CID model whether or not labels are detected; it
/// reads nothing under `--model`, which skips the peak check, nor when it does not apply.
#[test]
fn the_cross_check_reads_a_sample_the_input_probes_did_not() {
    let meta = AcquisitionMetadata::unpaired(Some(CID), Some(ORBITRAP));
    let ion_trap = spectra(CID, 300, false, 3);
    for fragmentation in [Fragmentation::Auto, Fragmentation::Cid] {
        assert_eq!(
            resolve_with_probes(&meta, fragmentation, None, Some(ion_trap.clone())),
            ("cid_lowres_tryp".to_string(), true)
        );
    }
    let reads = |cross_check, peak_check, probed: Option<Vec<model::Spectrum>>| {
        let mut read = false;
        let mut sample = probed;
        let evidence = sample_evidence(
            &mut sample,
            || {
                read = true;
                Some(ion_trap.clone())
            },
            Some(CID),
            (false, cross_check, peak_check),
        );
        (read, evidence.map(|e| e.spectra))
    };
    assert_eq!(reads(true, true, None), (true, Some(300)));
    assert_eq!(reads(true, false, None), (false, None));
    assert_eq!(reads(false, true, None), (false, None));
    let probed = spectra(CID, 100, false, 7);
    assert_eq!(reads(true, true, Some(probed)), (false, Some(100)));
}
