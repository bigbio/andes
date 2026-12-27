//! Tests of model routing for CID read in the Orbitrap or FT-ICR cell, the peak cross-check
//! of its analyser metadata, and the routes of the other activations of such a run.

use super::*;
use crate::acquisition::Acquisition;
use model::enzyme::Enzyme;

const ORBITRAP_OR_FT: [InstrumentType; 3] = [
    InstrumentType::QExactive,
    InstrumentType::HighRes,
    InstrumentType::OrbitrapAstral,
];

fn entries() -> Vec<SelectionEntry> {
    ModelStore::open(&bundled_store_path())
        .expect("bundled store")
        .selection_entries()
}

#[test]
fn cid_read_in_an_orbitrap_scores_with_the_hcd_model_of_that_analyser() {
    let entries = entries();
    let protocols = [
        Protocol::Auto,
        Protocol::Standard,
        Protocol::Tmt,
        Protocol::Phospho,
        Protocol::Itraq,
        Protocol::ItraqPhospho,
    ];
    for inst in ORBITRAP_OR_FT {
        let analyser = if inst == InstrumentType::OrbitrapAstral {
            "Astral"
        } else {
            "Orbitrap"
        };
        for act in [ActivationMethod::CID, ActivationMethod::PQD] {
            for protocol in protocols {
                for enzyme in [Enzyme::Trypsin, Enzyme::LysC, Enzyme::NoCleavage] {
                    let cid = choose_model(&entries, act, Some(inst), protocol, enzyme);
                    let hcd = choose_model(
                        &entries,
                        ActivationMethod::HCD,
                        Some(inst),
                        protocol,
                        enzyme,
                    );
                    let cell = format!("{act:?}/{inst:?}/{protocol:?}/{enzyme:?}");
                    assert_eq!(cid.model_id, hcd.model_id, "{cell}");
                    assert_eq!(
                        (cid.key.activation.as_str(), cid.key.instrument.as_str()),
                        (hcd.key.activation.as_str(), hcd.key.instrument.as_str()),
                        "{cell}"
                    );
                    assert_eq!(cid.key.experiment_class, hcd.key.experiment_class, "{cell}");
                    let warning = cid.warning.unwrap_or_default();
                    assert!(
                        warning.contains(&format!("trained for CID / {analyser} /")),
                        "{cell}: {warning}"
                    );
                }
            }
        }
        let key = build_selection_key(
            ActivationMethod::CID,
            Some(inst),
            Protocol::Tmt,
            Enzyme::Trypsin,
        );
        assert_eq!(key.activation, "HCD", "{inst:?}");
        assert_eq!(key.instrument, inst.family_fallback().name(), "{inst:?}");
        assert!(
            !key.experiment_class.is_empty(),
            "{inst:?}: protocol dropped"
        );
        let (id, param) = load_param_from_store(
            ActivationMethod::CID,
            Some(inst),
            Protocol::Auto,
            Enzyme::Trypsin,
            None,
            None,
        )
        .expect("bundled store");
        assert!(param.apply_deconvolution, "{inst:?} -> {id}");
        assert!(
            param.data_type.instrument.is_high_resolution(),
            "{inst:?} -> {id}"
        );
    }
}

#[test]
fn cid_read_in_the_ion_trap_keeps_the_cid_model() {
    let entries = entries();
    let ion_trap = Some(InstrumentType::LowRes);
    for (protocol, expected) in [
        (Protocol::Auto, "cid_lowres_tryp"),
        (Protocol::Tmt, "cid_lowres_tryp_tmt"),
    ] {
        for act in [ActivationMethod::CID, ActivationMethod::PQD] {
            let c = choose_model(&entries, act, ion_trap, protocol, Enzyme::Trypsin);
            assert_eq!(c.model_id, expected, "{act:?}/{protocol:?}");
            assert_eq!(c.warning, None, "{act:?}/{protocol:?}");
        }
    }
    let (id, param) = load_param_from_store(
        ActivationMethod::CID,
        ion_trap,
        Protocol::Auto,
        Enzyme::Trypsin,
        None,
        None,
    )
    .expect("bundled store");
    assert_eq!(id, "cid_lowres_tryp");
    assert!(!param.apply_deconvolution);
}

#[test]
fn other_activations_of_a_cid_orbitrap_run_route_against_its_orbitrap_model() {
    let store_path = bundled_store_path();
    let orbitrap = Some(InstrumentType::QExactive);
    let (run_id, run_param) = load_param_from_store(
        ActivationMethod::CID,
        orbitrap,
        Protocol::Auto,
        Enzyme::Trypsin,
        None,
        None,
    )
    .expect("bundled store");
    assert_eq!(run_id, "hcd_qexactive_tryp");
    let run_analyser = analyser_of(run_param.data_type.instrument.name());
    let route = |act| {
        load_activation_route(
            act,
            orbitrap,
            Protocol::Auto,
            Enzyme::Trypsin,
            &store_path,
            &run_id,
            run_analyser,
        )
        .expect("route")
        .map(|(id, _)| id)
    };
    assert_eq!(route(ActivationMethod::HCD), None);
    assert_eq!(
        route(ActivationMethod::EThcD).as_deref(),
        Some("ethcd_qexactive_tryp")
    );
}

#[test]
fn metadataless_cid_with_high_res_peaks_takes_the_hcd_model() {
    let entries = entries();
    let pick = |high: Option<bool>| {
        let (act, inst) = resolve_metadataless_selection(
            Some(ActivationMethod::CID),
            Fragmentation::Auto,
            None,
            None,
            high,
        );
        choose_model(&entries, act, inst, Protocol::Auto, Enzyme::Trypsin).model_id
    };
    assert_eq!(pick(Some(true)), "hcd_qexactive_tryp");
    assert_eq!(pick(Some(false)), "cid_lowres_tryp");
}

fn evidence(high_res: Option<bool>) -> input::ResolutionEvidence {
    input::ResolutionEvidence {
        spectra: 500,
        peaks: 50_000,
        isotope_pairs: 100,
        chance_pairs: 90.0,
        enrichment: 1.1,
        high_res,
    }
}

fn acquisition(
    activation: ActivationMethod,
    analyzer: Option<InstrumentType>,
    high_res_peaks: Option<bool>,
) -> Acquisition {
    Acquisition::resolve(
        Some(activation),
        analyzer,
        None,
        None,
        Some(evidence(high_res_peaks)),
        input::Ms2MetaSample::default(),
    )
}

#[test]
fn cid_with_orbitrap_metadata_but_low_res_peaks_keeps_the_ion_trap_model() {
    let file = Path::new("run.mzML");
    let orbitrap = Some(InstrumentType::QExactive);
    let routed = |act, analyzer, peaks| {
        peak_checked_instrument(
            act,
            analyzer,
            &acquisition(act, analyzer, peaks),
            None,
            file,
        )
    };
    for act in [ActivationMethod::CID, ActivationMethod::PQD] {
        assert_eq!(
            routed(act, orbitrap, Some(false)),
            Some(InstrumentType::LowRes)
        );
        assert_eq!(routed(act, orbitrap, Some(true)), orbitrap);
        assert_eq!(routed(act, orbitrap, None), orbitrap);
        let ft_icr = Some(InstrumentType::HighRes);
        assert_eq!(
            routed(act, ft_icr, Some(false)),
            Some(InstrumentType::LowRes)
        );
    }
    assert_eq!(
        routed(ActivationMethod::HCD, orbitrap, Some(false)),
        orbitrap
    );
    let ion_trap = Some(InstrumentType::LowRes);
    assert_eq!(
        routed(ActivationMethod::CID, ion_trap, Some(true)),
        ion_trap
    );
    let tof = Some(InstrumentType::TOF);
    assert_eq!(routed(ActivationMethod::CID, tof, Some(false)), tof);
    let peaks_only = acquisition(ActivationMethod::CID, None, Some(false));
    assert_eq!(
        peak_checked_instrument(ActivationMethod::CID, orbitrap, &peaks_only, None, file),
        orbitrap
    );
}

#[test]
fn only_cid_or_pqd_read_in_the_orbitrap_or_ft_is_cross_checked() {
    for inst in ORBITRAP_OR_FT {
        assert!(cid_read_in_orbitrap_or_ft(
            Some(ActivationMethod::CID),
            Some(inst)
        ));
        assert!(cid_read_in_orbitrap_or_ft(
            Some(ActivationMethod::PQD),
            Some(inst)
        ));
        assert!(!cid_read_in_orbitrap_or_ft(
            Some(ActivationMethod::HCD),
            Some(inst)
        ));
        assert!(!cid_read_in_orbitrap_or_ft(None, Some(inst)));
    }
    for inst in [
        None,
        Some(InstrumentType::LowRes),
        Some(InstrumentType::TOF),
        Some(InstrumentType::TimsTOF),
    ] {
        assert!(!cid_read_in_orbitrap_or_ft(
            Some(ActivationMethod::CID),
            inst
        ));
    }
}

#[test]
fn an_explicit_ppm_fragment_tolerance_skips_the_peak_cross_check() {
    let file = Path::new("run.mzML");
    let orbitrap = Some(InstrumentType::QExactive);
    let cid = ActivationMethod::CID;
    let low_res_peaks = acquisition(cid, orbitrap, Some(false));
    assert_eq!(
        peak_checked_instrument(cid, orbitrap, &low_res_peaks, Some(10.0), file),
        orbitrap
    );
    assert!(!peak_cross_check_applies(Some(cid), orbitrap, Some(10.0)));
    assert!(peak_cross_check_applies(Some(cid), orbitrap, None));

    let with_da = Acquisition::resolve(
        Some(cid),
        orbitrap,
        None,
        Some(0.5),
        Some(evidence(Some(false))),
        input::Ms2MetaSample::default(),
    );
    assert_eq!(
        peak_checked_instrument(cid, orbitrap, &with_da, None, file),
        Some(InstrumentType::LowRes)
    );
}

#[test]
fn a_missing_modification_table_is_an_error_that_names_the_folders_looked_in() {
    let e = check_mod_table(&model::unimod::UnimodDb::default()).unwrap_err();
    assert!(e.contains("Carbamidomethyl (C)"), "{e}");
    for root in resource_roots() {
        assert!(e.contains(&root.display().to_string()), "{e}");
    }
    check_builtin_mods().unwrap();
}
