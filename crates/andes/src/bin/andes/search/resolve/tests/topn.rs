//! Tests of the PSMs kept per spectrum: `--top-n` or the config value when given, else the
//! default of the run's MS2 resolution and mode, and the DIA re-rank pool over it.

use clap::{CommandFactory, FromArgMatches, Parser};

use super::checks::resolve_predict_plan;
use super::*;

#[derive(Parser, Debug)]
struct Wrap {
    #[command(flatten)]
    args: Cli,
}

fn args(extra: &[&str]) -> Cli {
    let argv = std::iter::once("andes").chain(extra.iter().copied());
    let mut cli = Wrap::try_parse_from(argv).unwrap().args;
    resolve_predict_plan(&mut cli).unwrap();
    cli
}

fn kept(extra: &[&str], high_res: bool) -> u32 {
    resolve_top_n(&args(extra), high_res, false).kept
}

#[test]
fn high_resolution_ms2_keeps_two_psms_per_spectrum() {
    let top_n = resolve_top_n(&args(&[]), true, false);
    assert_eq!(top_n.kept, TOP_N_HIGH_RES);
    assert_eq!(top_n.kept, 2);
    assert_eq!(top_n.reason, Some("high-resolution MS2"));
}

#[test]
fn low_resolution_ms2_keeps_ten_psms_per_spectrum() {
    let top_n = resolve_top_n(&args(&[]), false, false);
    assert_eq!(top_n.kept, TOP_N_LOW_RES);
    assert_eq!(top_n.kept, 10);
    assert_eq!(top_n.reason, Some("low-resolution MS2"));
}

#[test]
fn an_explicit_top_n_wins_at_either_resolution() {
    for high_res in [true, false] {
        let top_n = resolve_top_n(&args(&["--top-n", "5"]), high_res, false);
        assert_eq!(top_n, TopN { kept: 5, reason: None });
    }
    assert_eq!(kept(&["--top-n", "10"], true), 10);
    assert_eq!(kept(&["--top-n", "2"], false), 2);
}

#[test]
fn a_config_top_n_wins_over_the_resolution_default() {
    let m = crate::TopCli::command()
        .try_get_matches_from(["andes"])
        .expect("parse args");
    let mut cli = Cli::from_arg_matches(&m).expect("search args");
    let mut sources = crate::params::sources::from_command_line(&m);
    let cfg = crate::config::RunConfig::from_yaml_str("search:\n  top_n: 4\n").unwrap();
    crate::config::apply(cfg, &mut cli, &m, &mut sources).unwrap();
    for high_res in [true, false] {
        assert_eq!(resolve_top_n(&cli, high_res, false).kept, 4);
    }
}

#[test]
fn modes_that_keep_the_lower_ranks_keep_ten_on_high_resolution_ms2() {
    assert_eq!(kept(&["--dia"], true), TOP_N_LOW_RES);
    assert_eq!(kept(&["--strategy", "open"], true), TOP_N_LOW_RES);
    let chimeric = args(&["--chimeric"]);
    assert_eq!(resolve_top_n(&chimeric, true, true).kept, TOP_N_LOW_RES);
    assert_eq!(resolve_top_n(&chimeric, true, false).kept, TOP_N_HIGH_RES);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("chemistry.yaml");
    std::fs::write(&path, "strategy:\n  stages: [main, chemistry]\n").unwrap();
    assert_eq!(kept(&["--strategy", path.to_str().unwrap()], true), TOP_N_LOW_RES);
    assert_eq!(kept(&["--strategy", "advanced"], true), TOP_N_HIGH_RES);
}

#[test]
fn dia_without_top_n_keeps_ten_and_widens_to_the_rerank_pool() {
    let plain = args(&["--dia"]);
    let top_n = resolve_top_n(&plain, false, false).kept;
    assert_eq!(top_n, TOP_N_LOW_RES);
    assert_eq!(retained_top_n(&plain, top_n), TOP_N_LOW_RES);
    let predicted = args(&["--dia", "--predict", "rt,ms2"]);
    let top_n = resolve_top_n(&predicted, true, false).kept;
    assert_eq!(top_n, TOP_N_LOW_RES);
    assert_eq!(retained_top_n(&predicted, top_n), crate::dia::RERANK_POOL);
    let window = args(&["--chimeric=window", "--predict", "rt,ms2"]);
    let pool = retained_top_n(&window, TOP_N_LOW_RES);
    assert_eq!(pool, crate::dia::RERANK_POOL);
    let unpredicted = args(&["--chimeric=window"]);
    assert_eq!(retained_top_n(&unpredicted, TOP_N_LOW_RES), TOP_N_LOW_RES);
    let precursor = args(&["--chimeric", "--predict", "rt,ms2"]);
    assert_eq!(retained_top_n(&precursor, TOP_N_LOW_RES), TOP_N_LOW_RES);
    let explicit = args(&["--chimeric=window", "--top-n", "20"]);
    assert_eq!(resolve_top_n(&explicit, true, true).kept, 20);
    let dda = args(&["--predict", "rt,ms2"]);
    assert_eq!(retained_top_n(&dda, TOP_N_HIGH_RES), TOP_N_HIGH_RES);
}
