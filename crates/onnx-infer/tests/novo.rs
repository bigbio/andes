#![cfg(feature = "tract")]
//! The Rust scorer against the PyTorch one, on the committed fixture model.
//!
//! `scripts/novo/fixture.py` writes both the graphs and `reference.json`; rerun it after any change
//! to the exported graphs or to the vocabulary.

use std::path::PathBuf;

use onnx_infer::novo::{self, NovoModel, Peaks, Precursor};
use onnx_infer::rt::RtPeptide;
use onnx_infer::BackendKind;
use serde::Deserialize;

const TOLERANCE: f32 = 1e-4;

#[derive(Deserialize)]
struct Parts {
    total: f32,
    mean: f32,
}

#[derive(Deserialize)]
struct Spectrum {
    mz: Vec<f32>,
    intensity: Vec<f32>,
}

#[derive(Deserialize)]
struct Case {
    proforma: String,
    tokens: Vec<u32>,
    mass: f64,
    charge: u32,
    mz: Vec<f32>,
    intensity: Vec<f32>,
    own: Parts,
    gain: Parts,
}

#[derive(Deserialize)]
struct Reference {
    against: Spectrum,
    cases: Vec<Case>,
}

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("fixtures/novo")
}

fn model() -> NovoModel {
    NovoModel::load(fixtures(), BackendKind::Tract).expect("load the fixture decoder")
}

fn reference() -> Reference {
    let path = fixtures().join("reference.json");
    let text = std::fs::read_to_string(&path).expect("read reference.json");
    serde_json::from_str(&text).expect("parse reference.json")
}

fn close(got: f32, want: f32, what: &str) {
    assert!(
        (got - want).abs() < TOLERANCE,
        "{what}: got {got}, PyTorch gives {want}"
    );
}

#[test]
fn one_pass_matches_the_python_log_probabilities() {
    let mut model = model();
    let reference = reference();
    for case in &reference.cases {
        let peptide = RtPeptide::from_proforma(&case.proforma).expect("parse the case peptide");
        let tokens = novo::vocab::tokenise(&peptide).expect("tokenise the case peptide");
        assert_eq!(tokens, case.tokens, "{}", case.proforma);
        let spectrum = model
            .encode(Peaks {
                mz: &case.mz,
                intensity: &case.intensity,
            })
            .expect("encode the case spectrum");
        let precursor = Precursor {
            mass_da: case.mass,
            charge: case.charge,
        };
        let per = model
            .token_logprobs(&spectrum, precursor, &tokens)
            .expect("score the case peptide");
        assert_eq!(per.len(), tokens.len() + 1, "{}", case.proforma);
        let total: f32 = per.iter().sum();
        close(total, case.own.total, &format!("{} total", case.proforma));
        close(
            total / per.len() as f32,
            case.own.mean,
            &format!("{} mean", case.proforma),
        );
    }
}

#[test]
fn the_feature_is_the_difference_of_two_passes() {
    let mut model = model();
    let reference = reference();
    let against = model
        .encode(Peaks {
            mz: &reference.against.mz,
            intensity: &reference.against.intensity,
        })
        .expect("encode the comparison spectrum");
    for case in &reference.cases {
        let peptide = RtPeptide::from_proforma(&case.proforma).expect("parse the case peptide");
        let spectrum = model
            .encode(Peaks {
                mz: &case.mz,
                intensity: &case.intensity,
            })
            .expect("encode the case spectrum");
        let precursor = Precursor {
            mass_da: case.mass,
            charge: case.charge,
        };
        let score = novo::score(&mut model, &spectrum, &against, precursor, &peptide)
            .expect("score the case peptide");
        assert!(score.present, "{}", case.proforma);
        close(
            score.total,
            case.gain.total,
            &format!("{} gain", case.proforma),
        );
        close(
            score.mean,
            case.gain.mean,
            &format!("{} mean gain", case.proforma),
        );
    }
}

#[test]
fn a_peptide_compared_against_its_own_spectrum_gains_nothing() {
    let mut model = model();
    let reference = reference();
    let case = &reference.cases[0];
    let peptide = RtPeptide::from_proforma(&case.proforma).expect("parse the case peptide");
    let spectrum = model
        .encode(Peaks {
            mz: &case.mz,
            intensity: &case.intensity,
        })
        .expect("encode the case spectrum");
    let score = novo::score(
        &mut model,
        &spectrum,
        &spectrum,
        Precursor {
            mass_da: case.mass,
            charge: case.charge,
        },
        &peptide,
    )
    .expect("score the case peptide");
    assert_eq!((score.total, score.mean), (0.0, 0.0));
    assert!(score.present);
}

#[test]
fn a_peptidoform_the_decoder_cannot_read_has_no_score() {
    let mut model = model();
    let reference = reference();
    let case = &reference.cases[0];
    let spectrum = model
        .encode(Peaks {
            mz: &case.mz,
            intensity: &case.intensity,
        })
        .expect("encode the case spectrum");
    let precursor = Precursor {
        mass_da: case.mass,
        charge: case.charge,
    };
    let too_long = "A".repeat(novo::vocab::MAX_TOKENS + 1);
    let unknown = "AAAK[UNIMOD:999]";
    for proforma in [too_long.as_str(), unknown] {
        let peptide = RtPeptide::from_proforma(proforma).expect("parse the peptide");
        let score = novo::score(&mut model, &spectrum, &spectrum, precursor, &peptide)
            .expect("score the peptide");
        assert!(!score.present, "{proforma}");
    }
    let longest = "A".repeat(novo::vocab::MAX_TOKENS);
    let peptide = RtPeptide::from_proforma(&longest).expect("parse the peptide");
    assert!(
        novo::score(&mut model, &spectrum, &spectrum, precursor, &peptide)
            .expect("score the peptide")
            .present
    );
}

#[test]
fn a_decoy_peptide_goes_through_the_same_call() {
    let mut model = model();
    let reference = reference();
    let case = &reference.cases[0];
    let spectrum = model
        .encode(Peaks {
            mz: &case.mz,
            intensity: &case.intensity,
        })
        .expect("encode the case spectrum");
    let against = model
        .encode(Peaks {
            mz: &reference.against.mz,
            intensity: &reference.against.intensity,
        })
        .expect("encode the comparison spectrum");
    let precursor = Precursor {
        mass_da: case.mass,
        charge: case.charge,
    };
    let target = RtPeptide::from_proforma("PEPTLDEK").expect("parse the target");
    let decoy = RtPeptide::from_proforma("EDLTPEPK").expect("parse the decoy");
    let scored = |model: &mut NovoModel, peptide: &RtPeptide| {
        novo::score(model, &spectrum, &against, precursor, peptide).expect("score the peptide")
    };
    let a = scored(&mut model, &target);
    let b = scored(&mut model, &decoy);
    assert!(a.present && b.present);
    assert_ne!(a.total, b.total);
}

#[test]
fn a_model_trained_on_another_vocabulary_is_refused() {
    let dir = tempfile::tempdir().expect("a temporary directory");
    let original = std::fs::read_to_string(fixtures().join("manifest.json")).expect("read");
    let mut manifest: serde_json::Value = serde_json::from_str(&original).expect("parse");
    manifest["config"]["size"] = serde_json::json!(7);
    for name in [novo::ENCODER_FILE, novo::DECODER_FILE] {
        std::fs::copy(fixtures().join(name), dir.path().join(name)).expect("copy a graph");
    }
    std::fs::write(
        dir.path().join(novo::MANIFEST_FILE),
        serde_json::to_string(&manifest).expect("write the manifest"),
    )
    .expect("write");
    let Err(err) = NovoModel::load(dir.path(), BackendKind::Tract) else {
        panic!("a model trained on another vocabulary must be refused");
    };
    assert!(
        err.to_string().contains("token ids would not line up"),
        "{err}"
    );
}

#[test]
fn a_model_trained_on_another_peak_count_is_refused() {
    let dir = tempfile::tempdir().expect("a temporary directory");
    let original = std::fs::read_to_string(fixtures().join("manifest.json")).expect("read");
    let mut manifest: serde_json::Value = serde_json::from_str(&original).expect("parse");
    assert_eq!(
        manifest["top_peaks"].as_u64().expect("a peak count"),
        novo::TOP_PEAKS as u64,
        "the fixture must record the peak count this build gives the decoder"
    );
    manifest["top_peaks"] = serde_json::json!(novo::TOP_PEAKS + 1);
    for name in [novo::ENCODER_FILE, novo::DECODER_FILE] {
        std::fs::copy(fixtures().join(name), dir.path().join(name)).expect("copy a graph");
    }
    std::fs::write(
        dir.path().join(novo::MANIFEST_FILE),
        serde_json::to_string(&manifest).expect("write the manifest"),
    )
    .expect("write");
    let Err(err) = NovoModel::load(dir.path(), BackendKind::Tract) else {
        panic!("a model trained on another peak count must be refused");
    };
    assert!(
        err.to_string().contains("peaks, this build gives"),
        "{err}"
    );
}

#[test]
fn a_model_trained_against_another_vocabulary_table_is_refused() {
    let dir = tempfile::tempdir().expect("a temporary directory");
    let original = std::fs::read_to_string(fixtures().join("manifest.json")).expect("read");
    let mut manifest: serde_json::Value = serde_json::from_str(&original).expect("parse");
    let was = manifest["vocab_fnv1a64"].as_u64().expect("a fingerprint");
    manifest["vocab_fnv1a64"] = serde_json::json!(was ^ 1);
    for name in [novo::ENCODER_FILE, novo::DECODER_FILE] {
        std::fs::copy(fixtures().join(name), dir.path().join(name)).expect("copy a graph");
    }
    std::fs::write(
        dir.path().join(novo::MANIFEST_FILE),
        serde_json::to_string(&manifest).expect("write the manifest"),
    )
    .expect("write");
    let Err(err) = NovoModel::load(dir.path(), BackendKind::Tract) else {
        panic!("a model trained against another vocabulary table must be refused");
    };
    assert!(
        err.to_string()
            .contains("token ids would mean something else"),
        "{err}"
    );
    assert!(
        NovoModel::load(fixtures(), BackendKind::Tract).is_ok(),
        "the fixture's own fingerprint must pass"
    );
}

/// The first case's spectrum and precursor, encoded, for the beam-search tests.
fn first_case() -> (NovoModel, novo::Encoded, Precursor) {
    let reference = reference();
    let case = reference.cases.first().expect("a case");
    let mut model = model();
    let encoded = model
        .encode(Peaks {
            mz: &case.mz,
            intensity: &case.intensity,
        })
        .expect("encode the spectrum");
    let precursor = Precursor {
        mass_da: case.mass,
        charge: case.charge,
    };
    (model, encoded, precursor)
}

#[test]
fn the_first_token_distribution_does_not_depend_on_the_filler() {
    let (mut model, spectrum, precursor) = first_case();
    let first = model
        .next_logprobs(&spectrum, precursor, &[])
        .expect("the first distribution");
    assert_eq!(first.len(), onnx_infer::novo::vocab::size());
    for token in [4u32, 17, 30] {
        let teacher = model
            .token_logprobs(&spectrum, precursor, &[token])
            .expect("a one-token pass");
        assert!(
            (first[token as usize] - teacher[0]).abs() < TOLERANCE,
            "the distribution after the start token must not see the token that follows it: \
             token {token} reads {} alone and {} in a one-token pass",
            first[token as usize],
            teacher[0]
        );
    }
}

#[test]
fn every_candidate_explains_the_precursor_mass() {
    let (mut model, spectrum, precursor) = first_case();
    let beam = novo::Beam {
        width: novo::BEAM_WIDTH,
        mass_tolerance_da: 50.0,
    };
    let found = novo::candidates(&mut model, &spectrum, precursor, beam).expect("beam search");
    assert!(
        !found.is_empty(),
        "the fixture decoder is untrained, so the candidates are arbitrary, but a tolerance this \
         wide must still let the beam finish some sequence"
    );
    assert!(
        found.len() <= beam.width,
        "beam search returned {} candidates for a width of {}",
        found.len(),
        beam.width
    );
    for candidate in &found {
        assert!(
            (candidate.mass_da - precursor.mass_da).abs() <= beam.mass_tolerance_da,
            "{:?} weighs {} against a precursor of {}",
            candidate.tokens,
            candidate.mass_da,
            precursor.mass_da
        );
        let peptidoform = onnx_infer::novo::vocab::proforma(&candidate.tokens)
            .expect("a candidate is a peptidoform");
        assert!(
            !peptidoform.contains('<'),
            "{peptidoform} holds a token no peptidoform can"
        );
        assert!(
            RtPeptide::from_proforma(&peptidoform).is_some(),
            "{peptidoform} cannot be read back"
        );
        assert!(candidate.tokens.len() <= onnx_infer::novo::vocab::MAX_TOKENS);
    }
    let ranked: Vec<f32> = found.iter().map(|c| c.mean).collect();
    let mut sorted = ranked.clone();
    sorted.sort_by(|a, b| b.partial_cmp(a).expect("comparable scores"));
    assert_eq!(ranked, sorted, "candidates come back best first");
}

#[test]
fn beam_search_returns_the_same_candidates_every_time() {
    let (mut model, spectrum, precursor) = first_case();
    let beam = novo::Beam::new(0.02);
    let once = novo::candidates(&mut model, &spectrum, precursor, beam).expect("beam search");
    let twice = novo::candidates(&mut model, &spectrum, precursor, beam).expect("beam search");
    assert_eq!(
        once, twice,
        "the search must not depend on anything but its inputs"
    );
}

#[test]
fn a_precursor_no_peptide_can_weigh_gives_no_candidates() {
    let (mut model, spectrum, _) = first_case();
    let tiny = Precursor {
        mass_da: 20.0,
        charge: 1,
    };
    let found =
        novo::candidates(&mut model, &spectrum, tiny, novo::Beam::new(0.02)).expect("beam search");
    assert!(
        found.is_empty(),
        "no peptidoform weighs 20 Da, but {found:?} came back"
    );
}

#[test]
fn a_beam_of_no_width_searches_nothing() {
    let (mut model, spectrum, precursor) = first_case();
    let beam = novo::Beam {
        width: 0,
        mass_tolerance_da: 0.02,
    };
    let found = novo::candidates(&mut model, &spectrum, precursor, beam).expect("beam search");
    assert!(found.is_empty());
}
