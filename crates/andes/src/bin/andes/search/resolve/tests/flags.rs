//! Tests of incompatible flag combinations.

use super::checks::{check_flag_combinations, resolve_predict_plan};

use super::*;
use clap::Parser;

#[derive(Parser, Debug)]
struct Wrap {
    #[command(flatten)]
    args: Cli,
}

fn args(extra: &[&str]) -> Cli {
    let argv = std::iter::once("andes").chain(extra.iter().copied());
    Wrap::try_parse_from(argv).unwrap().args
}

/// The start-up checks of `prepare_cli`: the prediction plan, then the flag combinations.
fn checked(extra: &[&str]) -> Result<(), String> {
    let mut cli = args(extra);
    resolve_predict_plan(&mut cli)?;
    check_flag_combinations(&cli)
}

fn accepted(extra: &[&str]) {
    if let Err(e) = checked(extra) {
        panic!("{extra:?} was rejected: {e}");
    }
}

fn rejected(extra: &[&str], fragment: &str) {
    match checked(extra) {
        Ok(()) => panic!("{extra:?} was accepted"),
        Err(e) => assert!(e.contains(fragment), "{extra:?}: {e}"),
    }
}

#[test]
fn typical_runs_are_accepted() {
    accepted(&[]);
    accepted(&["--rescore"]);
    accepted(&["--rescore", "--localize", "ipf"]);
    accepted(&["--rescore", "--chimeric", "--refine"]);
    accepted(&["--dia"]);
    accepted(&["--open-search"]);
    accepted(&["--lfq", "--mbr", "--rescore"]);
    accepted(&["--glyco", "--glyco-index-sequon-only"]);
    accepted(&["--glyco", "--lfq", "--mbr"]);
    accepted(&["--xl", "DSSO"]);
}

#[test]
fn top_n_must_be_positive() {
    rejected(&["--top-n", "0"], "--top-n must be at least 1");
}

#[test]
fn localize_needs_rescoring() {
    rejected(&["--localize", "ipf"], "--localize ipf needs --rescore");
}

#[test]
fn external_percolator_flags_are_unknown() {
    for removed in [
        "--percolator-bin",
        "--percolator-docker",
        "--percolator-image",
        "--percolator-args",
    ] {
        let err = Wrap::try_parse_from(["andes", "--rescore", removed]).unwrap_err();
        assert_eq!(
            err.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{removed}"
        );
    }
}

#[test]
fn crosslink_rescoring_follows_the_engine_rule_of_psms() {
    accepted(&["--xl", "DSSO", "--rescore"]);
    for removed in ["--xl-rescore-intra", "--xl-rescore-inter"] {
        let err = Wrap::try_parse_from(["andes", "--xl", "DSSO", removed]).unwrap_err();
        assert_eq!(
            err.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{removed}"
        );
    }
}

#[test]
fn rescore_native_is_an_unknown_flag() {
    let argv = ["andes", "--rescore-native"];
    let err = Wrap::try_parse_from(argv).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
}

#[test]
fn dia_is_not_combined_with_other_modes() {
    rejected(&["--dia", "--chimeric"], "--dia and --chimeric");
    rejected(&["--dia", "--open-search"], "--dia and --open-search");
    rejected(&["--dia", "--refine"], "--dia and --refine");
    rejected(&["--dia", "--glyco"], "--dia and --glyco");
    rejected(&["--dia", "--xl", "DSSO"], "--dia and --xl");
}

#[test]
fn predicted_mobility_needs_dia() {
    rejected(
        &["--predict", "rt,im", "--predictor", "im=peptdeep"],
        "--predict im scores DIA runs: add --dia",
    );
    rejected(
        &["--dia", "--predict", "rt,im"],
        "--predict im needs --predictor im=peptdeep (no bundled andes ion-mobility model yet)",
    );
    rejected(
        &["--dia", "--predict", "rt", "--predictor", "ms2=peptdeep"],
        "ms2 is not in --predict",
    );
    accepted(&["--dia", "--predict", "rt,ms2,im", "--predictor", "im=peptdeep"]);
}

#[test]
fn sequon_only_needs_glyco() {
    rejected(
        &["--glyco-index-sequon-only"],
        "--glyco-index-sequon-only requires --glyco",
    );
}

#[test]
fn open_search_is_not_combined_with_other_modes() {
    rejected(&["--open-search", "--glyco"], "not supported with --glyco");
    rejected(&["--open-search", "--chimeric"], "with --chimeric");
    rejected(&["--open-search", "--label", "x"], "with --label");
    rejected(&["--open-search", "--tmt", "tmt10plex"], "with --tmt");
    rejected(&["--open-search", "--lfq"], "with --lfq or --mbr");
    rejected(&["--open-search", "--mbr"], "with --lfq or --mbr");
    rejected(&["--open-search", "--refine"], "with --refine");
    rejected(&["--open-search", "--xl", "DSSO"], "with --xl");
    rejected(
        &["--open-search", "--isotope-error", "0..2"],
        "remove --isotope-error",
    );
}

#[test]
fn xl_rejects_the_flags_it_does_not_support() {
    rejected(
        &[
            "--xl",
            "DSSO",
            "--output-tsv",
            "out.tsv",
            "--chimeric",
            "--refine",
        ],
        "--xl does not support: --output-tsv, --refine, --chimeric",
    );
    rejected(
        &["--xl", "DSSO", "--tmt", "tmt10plex"],
        "--xl does not support: --tmt",
    );
}

#[test]
fn xl_quantification_is_lfq_with_optional_match_between_runs() {
    accepted(&["--xl", "DSSO", "--lfq"]);
    accepted(&["--xl", "DSSO", "--lfq", "--mbr"]);
    accepted(&[
        "--xl",
        "BS3",
        "--lfq",
        "--mbr",
        "--xl-fdr",
        "0.05",
        "--xl-cohort-fdr",
        "out/cohort",
    ]);
    rejected(&["--xl", "DSSO", "--mbr"], "--xl --mbr needs --lfq");
    let cli = args(&["--xl", "DSSO", "--lfq"]);
    assert_eq!(cli.xl_fdr, 0.01);
    assert_eq!(cli.xl_cohort_fdr, None);
}

#[test]
fn xl_quantification_rejects_two_inputs_that_share_a_run_name() {
    let dir = tempfile::tempdir().unwrap();
    let scratch = dir.path().to_string_lossy().into_owned();
    let pin = dir.path().join("out.pin").to_string_lossy().into_owned();
    let run = |extra: &[&str]| {
        let mut argv = vec![
            "--xl",
            "DSSO",
            "--spectrum",
            "/condition_A/sample.mzML",
            "--spectrum",
            "/condition_B/sample.mzML",
            "--temp-dir",
            &scratch,
            "--output-pin",
            &pin,
        ];
        argv.extend_from_slice(extra);
        let mut cli = args(&argv);
        super::inputs::prepare_run(&mut cli)
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    for quantified in [&["--lfq"][..], &["--lfq", "--mbr"]] {
        let e = run(quantified).expect_err("two runs named `sample`");
        assert!(e.starts_with("--xl --lfq: "), "{e}");
        assert!(
            e.contains("/condition_A/sample.mzML") && e.contains("/condition_B/sample.mzML"),
            "{e}"
        );
    }
    run(&[]).expect("without quantification the search does not name runs by their stem");
}

#[test]
fn glyco_rejects_the_flags_it_does_not_support() {
    rejected(
        &[
            "--glyco",
            "--output-parquet",
            "out",
            "--rescore",
            "--pep",
            "0.01",
        ],
        "--glyco does not support: --output-parquet, --rescore, --pep",
    );
    rejected(
        &["--glyco", "--refine"],
        "--glyco does not support: --refine",
    );
}

#[test]
fn glyco_match_between_runs_needs_lfq() {
    rejected(&["--glyco", "--mbr"], "--glyco --mbr needs --lfq");
}

#[test]
fn optimize_is_not_supported_with_glyco() {
    rejected(
        &["--glyco", "--optimize"],
        "--optimize is not supported with --glyco",
    );
}
