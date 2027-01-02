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
        kept: vec![("semi".to_string(), semi.clone())],
        decisions: vec![
            Decision {
                stage: "semi".to_string(),
                params: Some(semi),
                kept: true,
                note: "1,043 PSMs on the sample; kept".to_string(),
            },
            Decision {
                stage: "tolerance".to_string(),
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

#[test]
fn a_stage_name_reads_back_from_the_written_file() {
    let strategy = crate::strategy::stages::preset("advanced").unwrap();
    for name in [
        "semi_custom",
        "semi, min 6",
        "true",
        "12",
        "a: b",
        "say \"semi\"",
        "semi\u{85}custom",
        "semi\u{2028}custom",
        "semi\u{2029}custom",
        "semi\u{9b}custom",
        "halbspezifisch \u{e4}\u{1f600}",
    ] {
        let mut tuned = tuned();
        tuned.decisions[0].stage = name.to_string();
        let text = yaml(&strategy, &tuned, "run.raw");
        let value: serde_yaml::Value = serde_yaml::from_str(&text).unwrap();
        let def: crate::strategy::stages::Def =
            serde_yaml::from_value(value["strategy"].clone()).unwrap();
        let replay = def.resolve("suggested").unwrap();
        assert_eq!(replay.widen_names(), vec![name], "{text}");
    }
}

#[derive(clap::Parser)]
struct Args {
    #[command(flatten)]
    search: Cli,
}

/// Mutated decoys do not cover a semi-specific digest, which a run of the strategy refuses before
/// it searches. The fallback to the advanced preset has to refuse it too, rather than compare the
/// semi-specific arm against decoys of another digest.
#[test]
fn a_suggestion_is_refused_when_a_widen_stage_cannot_use_the_decoys() {
    use clap::Parser;
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("targets.fasta");
    std::fs::write(&fasta, ">P1\nMAGLEVTDPLSKPEPTIDEKAAR\n").unwrap();
    let cli = Args::try_parse_from([
        "andes",
        "--spectrum",
        "absent.mgf",
        "--database",
        fasta.to_str().unwrap(),
        "--decoy-strategy",
        "mutate",
    ])
    .expect("parse")
    .search;
    let out = dir.path().join("strategy.yaml");
    let err = suggest(cli, ParamSources::default(), &out)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("the widen stage semi cannot search this database"),
        "{err}"
    );
    assert!(!out.exists());
}
