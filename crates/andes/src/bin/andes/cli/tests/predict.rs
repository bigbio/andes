//! Tests of `--predict` properties, `--predictor` entries and the resolved plan.

use super::options::SearchArgs;
use super::predict::{
    parse_predictor, ImModel, Ms2Model, PredictPlan, PredictorChoice, RtModel, PREDICTORS,
};

use clap::Parser;

#[derive(Parser, Debug)]
struct Wrap {
    #[command(flatten)]
    args: SearchArgs,
}

fn parse(argv: &[&str]) -> Result<SearchArgs, String> {
    let argv = std::iter::once("andes").chain(argv.iter().copied());
    Wrap::try_parse_from(argv)
        .map(|w| w.args)
        .map_err(|e| e.to_string())
}

fn resolved(argv: &[&str]) -> Result<PredictPlan, String> {
    let a = parse(argv)?;
    PredictPlan::resolve(&a.predict, &a.predictor)
}

fn fails(argv: &[&str], fragment: &str) {
    match resolved(argv) {
        Ok(p) => panic!("{argv:?} was accepted: {p:?}"),
        Err(e) => assert!(e.contains(fragment), "{argv:?}: {e}"),
    }
}

#[test]
fn the_de_novo_decoder_is_a_property_with_one_model() {
    let plan = resolved(&["--predict", "rt,novo"]).unwrap();
    assert!(plan.novo);
    assert_eq!(plan.rt, Some(RtModel::Andes));
    assert!(!resolved(&["--predict", "rt"]).unwrap().novo);
    assert!(!resolved(&["--predict", "none"]).unwrap().novo);
    let alone = resolved(&["--predict", "novo"]).unwrap();
    assert!(
        alone.novo && alone.is_empty(),
        "the decoder is not a predictor of peptide properties"
    );
    fails(&["--predict", "novo", "--predictor", "novo=andes"], "novo");
}

#[test]
fn a_predictor_list_names_one_model_per_property() {
    let a = parse(&[
        "--predict",
        "rt,ms2",
        "--predictor",
        "rt=deeplc,ms2=peptdeep",
    ])
    .unwrap();
    assert_eq!(
        a.predictor,
        vec![
            PredictorChoice::Rt(RtModel::DeepLc),
            PredictorChoice::Ms2(Ms2Model::PeptDeep)
        ]
    );
    assert_eq!(
        PredictPlan::resolve(&a.predict, &a.predictor).unwrap(),
        PredictPlan {
            rt: Some(RtModel::DeepLc),
            ms2: Some(Ms2Model::PeptDeep),
            im: None,
            novo: false,
        }
    );
}

#[test]
fn every_listed_predictor_parses_back_to_its_name() {
    for (name, _) in PREDICTORS {
        assert_eq!(parse_predictor(name).unwrap().text(), *name);
    }
}

#[test]
fn malformed_unknown_and_invalid_predictor_entries_are_rejected() {
    fails(
        &["--predictor", "rt:deeplc"],
        "invalid predictor entry `rt:deeplc`: expected PROP=MODEL with PROP rt|ms2|im",
    );
    fails(
        &["--predictor", "foo=andes"],
        "unknown property `foo`, expected rt|ms2|im",
    );
    fails(
        &["--predict", "rt,ms2", "--predictor", "ms2=deeplc"],
        "the ms2 models are andes|peptdeep",
    );
    fails(
        &["--predictor", "rt=prosit"],
        "the rt models are andes|peptdeep|deeplc",
    );
    fails(
        &["--predictor", "rt=deeplc,rt=andes"],
        "--predictor names rt twice",
    );
    fails(
        &["--predict", "rt", "--predictor", "ms2=peptdeep"],
        "ms2 is not in --predict",
    );
    fails(
        &["--predict", "none", "--predictor", "rt=deeplc"],
        "rt is not in --predict",
    );
}

#[test]
fn ion_mobility_defaults_to_the_bundled_andes_ccs_model() {
    let p = resolved(&["--predict", "im"]).unwrap();
    assert_eq!(p.im, Some(ImModel::Andes));
    assert!(p.third_party().is_empty() && p.model_files().is_empty());
    let p = resolved(&["--predict", "im", "--predictor", "im=andes"]).unwrap();
    assert_eq!(p.im, Some(ImModel::Andes));
    let p = resolved(&["--predict", "im", "--predictor", "im=peptdeep"]).unwrap();
    assert_eq!(p.im, Some(ImModel::PeptDeep));
    assert_eq!(p.third_party(), vec!["im=peptdeep"]);
    assert_eq!(
        p.model_files(),
        vec!["peptdeep_ccs_dynamic.json", "peptdeep_mods.json"]
    );
}

#[test]
fn the_default_plan_is_andes_rt_and_none_predicts_nothing() {
    let p = resolved(&[]).unwrap();
    assert_eq!(
        p,
        PredictPlan {
            rt: Some(RtModel::Andes),
            ms2: None,
            im: None,
            novo: false,
        }
    );
    assert!(p.third_party().is_empty());
    assert!(resolved(&["--predict", "none"]).unwrap().is_empty());
    fails(
        &["--predict", "none,rt"],
        "--predict none cannot be combined with other entries",
    );
}
