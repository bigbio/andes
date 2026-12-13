use super::*;
use crate::strategy::Decision;

fn params() -> SearchParams {
    let mut p = SearchParams::default_tryptic(
        model::amino_acid::set::AminoAcidSetBuilder::new_standard()
            .build()
            .unwrap(),
    );
    p.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(10.0));
    p.min_length = 7;
    p.top_n_psms_per_spectrum = 3;
    p.charge_range = 2..=5;
    p
}

fn tuned() -> Tuned {
    let main = params();
    let mut semi = main.clone();
    semi.num_tolerable_termini = 1;
    semi.min_length = 6;
    let mut wide = semi.clone();
    wide.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(50.0));
    Tuned {
        main: main.clone(),
        kept: vec![("semi", semi.clone())],
        decisions: vec![
            Decision {
                stage: "semi",
                params: Some(semi),
                kept: true,
                note: "1,043 PSMs on the sample; kept".to_string(),
            },
            Decision {
                stage: "tolerance",
                params: Some(wide),
                kept: false,
                note: "894 PSMs on the sample; not kept".to_string(),
            },
        ],
        spectra: 5000,
    }
}

#[test]
fn the_suggested_file_replays_the_kept_stages() {
    let strategy = crate::strategy::stages::preset("advanced").unwrap();
    let text = yaml(&strategy, &tuned(), "run.raw");
    assert!(text.contains("  precursor_tol: 10ppm\n"), "{text}");
    assert!(
        text.contains("  charge: \"2..5\"\n") && text.contains("  top_n: 3\n"),
        "{text}"
    );
    assert!(
        text.contains("    - {kind: widen, name: semi, digestion: {termini: 1, min_length: 6}}"),
        "{text}"
    );
    assert!(
        text.contains("    # - {kind: widen, name: tolerance, digestion: {termini: 1, min_length: 6}, precursor_tol: 50ppm}"),
        "the stage left out is a comment: {text}"
    );
    let value: serde_yaml::Value = serde_yaml::from_str(&text).unwrap();
    let def: crate::strategy::stages::Def =
        serde_yaml::from_value(value["strategy"].clone()).unwrap();
    let replay = def.resolve("suggested").unwrap();
    replay.check_runnable().unwrap();
    assert!(!replay.tune() && replay.runs_stages());
    assert_eq!(replay.widen_names(), vec!["semi"]);
    assert_eq!(value["search"]["top_n"].as_u64(), Some(3));
}

#[test]
fn a_chemistry_tier_path_with_a_comma_replays() {
    let strategy = Strategy {
        source: "tiers".to_string(),
        stages: vec![
            Stage::Main,
            Stage::Chemistry {
                config: Some(std::path::PathBuf::from("tiers/oxidation,extra.yaml")),
            },
        ],
    };
    let text = yaml(&strategy, &tuned(), "run.raw");
    let value: serde_yaml::Value = serde_yaml::from_str(&text).unwrap();
    let def: crate::strategy::stages::Def =
        serde_yaml::from_value(value["strategy"].clone()).unwrap();
    let replay = def.resolve("suggested").unwrap();
    assert!(replay.stages.iter().any(|s| matches!(
        s,
        Stage::Chemistry { config: Some(p) } if p.to_str() == Some("tiers/oxidation,extra.yaml")
    )));
}
