use super::*;
use clap::Parser;

#[derive(Parser)]
struct Args {
    #[command(flatten)]
    search: Cli,
}

fn plan(args: &[&str]) -> Cli {
    let mut cli = Args::try_parse_from(args).expect("parse").search;
    cli.predict_plan =
        crate::cli::PredictPlan::resolve(&cli.predict, &cli.predictor).expect("resolve --predict");
    cli
}

#[test]
fn the_de_novo_decoder_keeps_the_peaks_it_reads_when_the_pin_is_written() {
    let cli = plan(&["andes", "--predict", "novo"]);
    assert!(
        keeps_peaks(&cli, false),
        "--predict novo builds no predictor, so nothing else asks for the peaks"
    );
}

#[test]
fn a_plain_search_releases_the_peaks() {
    assert!(!keeps_peaks(&plan(&["andes"]), false));
    assert!(!keeps_peaks(&plan(&["andes", "--predict", "rt"]), false));
}

#[test]
fn a_predictor_that_reads_peaks_keeps_them_without_the_decoder() {
    assert!(keeps_peaks(&plan(&["andes"]), true));
}

#[test]
fn reporters_come_from_the_ms3_when_the_ms2_cannot_separate_the_channels() {
    assert_eq!(default_tmt_level(false, true), 3);
    assert_eq!(default_tmt_level(true, true), 2);
    assert_eq!(default_tmt_level(false, false), 2);
}
