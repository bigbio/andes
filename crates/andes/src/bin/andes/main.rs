use std::process::ExitCode;

use clap::{Parser, Subcommand};

mod acquisition;
mod cli;
mod cohort;
mod config;
mod database;
mod dia;
mod glyco;
mod inference;
mod logging;
mod memory;
mod models;
mod monoisotopic;
mod params;
mod quant;
mod report;
mod sdrf;
mod search;
mod spectra;
mod strategy;
mod tag;
mod train;
mod transfers;
mod xl;

use crate::cli::{
    parse_charge_range, parse_isotope_error_range, parse_open_fdr, parse_open_search_delta,
    parse_precursor_cal, parse_precursor_tol, parse_uniprot_evidence, Cli, ScoreFlag, SearchArgs,
};
use crate::strategy::run;
use crate::train::intensity::{
    run_train_intensity_gbdt, run_train_rich_ion_llr, TrainIntensityGbdtArgs, TrainRichIonLlrArgs,
};
use crate::train::{run_train, run_train_from_search, TrainArgs, TrainFromSearchArgs};

/// Time between two progress lines at the default level; every chunk's line is a debug
/// line.
const PROGRESS_INTERVAL: std::time::Duration = std::time::Duration::from_secs(10);

/// When the last default-level progress line finished writing; `None` until the first one.
static LAST_PROGRESS: std::sync::Mutex<Option<std::time::Instant>> = std::sync::Mutex::new(None);
static PROCESS_START: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();

fn report_search_progress(scored: usize, start: std::time::Instant) {
    let secs = start.elapsed().as_secs_f64();
    let rate = if secs > 0.0 {
        scored as f64 / secs
    } else {
        0.0
    };
    let mut last = LAST_PROGRESS.lock().unwrap_or_else(|e| e.into_inner());
    let since = last.unwrap_or(*PROCESS_START.get_or_init(std::time::Instant::now));
    if since.elapsed() >= PROGRESS_INTERVAL {
        log::info!(target: "search", "{scored} spectra scored (~{rate:.0}/s)");
        *last = Some(std::time::Instant::now());
    } else {
        log::debug!(target: "search", "{scored} spectra scored (~{rate:.0}/s)");
    }
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Train a scoring model from externally labelled, high-confidence PSMs
    /// given as flat training parquets, without a bootstrap search.
    #[command(hide = true)]
    Train(Box<TrainArgs>),

    /// Train a scoring model from spectra and a FASTA database, writing the
    /// result to a Parquet model store.
    #[command(name = "train-from-search", hide = true)]
    TrainFromSearch(Box<TrainFromSearchArgs>),

    /// Train a v3 GBDT fragment-intensity regressor from flat training
    /// parquets and embed it in a Parquet model store alongside existing
    /// rank-core models.
    #[command(name = "train-intensity-gbdt", hide = true)]
    TrainIntensityGbdt(Box<TrainIntensityGbdtArgs>),

    /// Train a GBDT rich-ion LLR classifier (logistic; decoy-aware) from flat
    /// training parquets and embed it in a Parquet model store alongside
    /// existing rank-core models.
    #[command(name = "train-rich-ion-llr", hide = true)]
    TrainRichIonLlr(Box<TrainRichIonLlrArgs>),

    /// Match between runs in stages over a --quant-dir: library, extract (per run), finalize
    ///
    /// The same result as a search with --lfq --mbr on the same inputs.
    #[command(subcommand)]
    Quant(cli::QuantCommand),

    /// Analyse the SDRFs of several projects together
    ///
    /// `plan` reads the `cohort` section of a config file and the SDRFs it lists, checks
    /// them, and writes every run's settings and the groups that share one FDR as JSON.
    #[command(subcommand)]
    Cohort(cli::CohortCommand),

    /// Inspect, choose or explain a search strategy
    ///
    /// `show` prints the stages of a preset or a strategy file, `suggest` writes the strategy a
    /// tune stage chooses on a sample, `explain` prints what each stage of a past run won.
    #[command(subcommand)]
    Strategy(cli::StrategyCommand),

    /// Target + decoy database of a study or cohort, with the decoy-target overlap report
    ///
    /// Writes the FASTA of the targets and their decoys, a settings table and an overlap
    /// report. Every search given the FASTA as --database searches these decoys, and stops
    /// when its decoy settings or digest are not the database's.
    Database(Box<cli::DatabaseCmdArgs>),

    /// Protein groups with protein-level q-values over the rescored PSMs of one or more runs
    ///
    /// Writes the QPX protein-group view.
    Inference(Box<cli::InferenceArgs>),

    #[command(
        hide = true,
        about = "Run the native rescoring engine on a Percolator command line",
        long_about = "Run the native rescoring engine on a Percolator command line\n\n\
The engine implements the Percolator algorithm (Käll et al., Nat. Methods 2007) and tracks \
upstream Percolator master (commit a9783ee8); it takes Percolator's arguments and writes \
Percolator's result files."
    )]
    Rescore(Box<cli::RescoreArgs>),
}

const USAGE: &str = "andes --spectrum <FILE>... --database <FILE> --output-pin <FILE> [OPTIONS]
       andes <COMMAND> [OPTIONS]";

const AFTER_HELP: &str = "Example:
  andes --spectrum run.mzML --database human.fasta --output-pin run.pin --rescore

`andes --help` shows every option.";

const AFTER_LONG_HELP: &str = "Example:
  andes --spectrum run.mzML --database human.fasta --output-pin run.pin --rescore

The full reference is DOCS.md.";

#[derive(Parser, Debug)]
#[command(
    name = "andes",
    version = env!("CARGO_PKG_VERSION"),
    about = "andes: peptide identification and quantification from MS/MS spectra \
             (database search, rescoring, protein groups, TMT, label-free, SILAC)",
    override_usage = USAGE,
    after_help = AFTER_HELP,
    after_long_help = AFTER_LONG_HELP,
    allow_hyphen_values = true,
)]
struct TopCli {
    #[command(subcommand)]
    command: Option<Command>,

    /// Print only warnings and errors to stderr
    #[arg(long, global = true)]
    quiet: bool,

    /// Also print debug lines to stderr
    #[arg(long, global = true)]
    verbose: bool,

    #[command(flatten)]
    search: SearchArgs,
}

fn main() -> ExitCode {
    PROCESS_START.get_or_init(std::time::Instant::now);
    #[cfg(feature = "thermo")]
    configure_bundled_dotnet();
    let matches = <TopCli as clap::CommandFactory>::command().get_matches();
    let mut top =
        <TopCli as clap::FromArgMatches>::from_arg_matches(&matches).unwrap_or_else(|e| e.exit());
    logging::init(logging::level_from_flags(top.quiet, top.verbose));
    let result = match top.command.take() {
        Some(Command::Train(args)) => run_train(*args),
        Some(Command::TrainFromSearch(args)) => run_train_from_search(*args),
        Some(Command::TrainIntensityGbdt(args)) => run_train_intensity_gbdt(*args),
        Some(Command::TrainRichIonLlr(args)) => run_train_rich_ion_llr(*args),
        Some(Command::Quant(mut cmd)) => {
            if let cli::QuantCommand::Finalize(a) = &mut cmd {
                let sub = matches
                    .subcommand_matches("quant")
                    .and_then(|q| q.subcommand_matches("finalize"));
                if let Some(Err(e)) = sub.map(|m| config::apply_protein_config(&mut a.proteins, m))
                {
                    log::error!("{e}");
                    return ExitCode::from(2);
                }
            }
            quant::run_quant_command(cmd)
        }
        Some(Command::Inference(mut args)) => {
            if let Some(Err(e)) = matches
                .subcommand_matches("inference")
                .map(|m| config::apply_protein_config(&mut args.proteins, m))
            {
                log::error!("{e}");
                return ExitCode::from(2);
            }
            inference::run_inference(*args)
        }
        Some(Command::Rescore(args)) => misplaced_rescore_option(top.search.rescore_memory_gb)
            .map_err(Into::into)
            .and_then(|()| run_rescore(*args)),
        Some(Command::Database(args)) => database::run(*args),
        Some(Command::Cohort(cmd)) => {
            let configured = match matches.subcommand_matches("cohort") {
                Some(m) => cohort::command::with_config(cmd, m),
                None => Ok(cmd),
            };
            match configured {
                Ok(cmd) => cohort::command::run(cmd),
                Err(e) => {
                    log::error!("{e}");
                    return ExitCode::from(2);
                }
            }
        }
        Some(Command::Strategy(cmd)) => strategy::run_command(cmd, run_suggest),
        None => {
            let (search, sources) = match resolved_search(top.search, &matches) {
                Ok(r) => r,
                Err(e) => {
                    log::error!("{e}");
                    return ExitCode::from(2);
                }
            };
            if let Some(dest) = search.print_config.as_deref() {
                return print_config(dest, &sources);
            }
            if search.spectrum.is_empty() {
                log::error!("--spectrum is required for search (or use `andes train`)");
                return ExitCode::from(2);
            }
            let database = match search.database {
                Some(p) => p,
                None => {
                    log::error!("--database is required for search");
                    return ExitCode::from(2);
                }
            };
            if search.output_pin.is_none() && !search.rescore {
                log::error!("--output-pin is required for search (or use --rescore)");
                return ExitCode::from(2);
            }
            if (search.psm_fdr.is_some() || search.pep.is_some()) && !search.rescore {
                log::warn!(
                    "--psm-fdr/--pep set without --rescore; they are ignored (add --rescore \
                     to rescore with Percolator, or feed the PIN to Percolator yourself)."
                );
            }
            run(
                Cli {
                    database: Some(database),
                    ..search
                },
                sources,
            )
        }
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            log::error!("{e}");
            ExitCode::from(1)
        }
    }
}

/// The precursor tolerance in ppm of a glycopeptide search that is given none. A glycopeptide weighs
/// about twice its peptide, so the default of the other searches would be a window twice as wide
/// in Da.
const GLYCO_PRECURSOR_PPM: f64 = 10.0;

/// The search options of `matches` with the config file and the SDRF they name applied, and
/// checked; records whether the missed cleavages were given.
fn resolved_search(
    mut search: SearchArgs,
    matches: &clap::ArgMatches,
) -> Result<(SearchArgs, params::sources::ParamSources), String> {
    models::check_builtin_mods()?;
    let mut cfg_missed_cleavages = false;
    let mut sources = params::sources::from_command_line(matches);
    if let Some(cfg_path) = search.config.clone() {
        config::RunConfig::load(&cfg_path).and_then(|c| {
            cfg_missed_cleavages = c.search.max_missed_cleavages.is_some();
            config::apply(c, &mut search, matches, &mut sources)
        })?;
    }
    if let Some(sdrf_path) = search.sdrf.clone() {
        let lines = sdrf::read(&sdrf_path)
            .and_then(|s| sdrf::apply(&s, &mut search, matches, &mut sources))?;
        lines.iter().for_each(|l| match l.strip_prefix("WARN: ") {
            Some(w) => log::warn!(target: "sdrf", "{w}"),
            None => log::info!(target: "sdrf", "{l}"),
        });
    }
    if search.glyco && sources.source("precursor_tol") == params::sources::Source::Default {
        search.precursor_tol = model::Tolerance::Ppm(GLYCO_PRECURSOR_PPM);
        sources.record_default("precursor_tol", format!("{GLYCO_PRECURSOR_PPM}ppm").into());
    }
    config::check_resolved(&search).and_then(|()| config::check_xl_settings(&search, &sources))?;
    let _ = EXPLICIT_MISSED_CLEAVAGES.set(missed_cleavages_explicit(
        matches.value_source("max_missed_cleavages"),
        cfg_missed_cleavages,
    ));
    Ok((search, sources))
}

/// `andes strategy suggest`: the search options after `--` are read as a search's (config file
/// and SDRF included), then the tune stage writes its strategy file.
fn run_suggest(args: cli::StrategySuggestArgs) -> Result<(), Box<dyn std::error::Error>> {
    let argv = std::iter::once("andes".to_string()).chain(args.search);
    let matches = <TopCli as clap::CommandFactory>::command().try_get_matches_from(argv)?;
    let top = <TopCli as clap::FromArgMatches>::from_arg_matches(&matches)?;
    if top.command.is_some() {
        return Err(
            "andes strategy suggest: the options after -- are a search's, not a command".into(),
        );
    }
    let (search, sources) = resolved_search(top.search, &matches)?;
    if search.spectrum.is_empty() || search.database.is_none() {
        return Err("andes strategy suggest: give --spectrum and --database after --".into());
    }
    strategy::suggest(search, sources, &args.output)
}

fn print_config(dest: &std::path::Path, sources: &params::sources::ParamSources) -> ExitCode {
    let text = match params::render::effective_config(sources) {
        Ok(text) => text,
        Err(e) => {
            log::error!("{e}");
            return ExitCode::from(2);
        }
    };
    let cli_only = params::render::command_line_only(sources);
    if !cli_only.is_empty() {
        log::warn!(
            "--print-config: {} has no config key; the printed config lists it as a comment, \
             pass it again on the command line to reproduce the run",
            cli_only.join(" ")
        );
    }
    let written = if dest == std::path::Path::new("-") {
        use std::io::Write;
        std::io::stdout().write_all(text.as_bytes())
    } else {
        std::fs::write(dest, &text)
    };
    match written {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            log::error!("cannot write the config to {}: {e}", dest.display());
            ExitCode::from(1)
        }
    }
}

/// `--rescore-memory-gb` given before the `rescore` subcommand lands on the search options, which
/// `rescore` does not read; an error says where it goes instead of running at the default budget.
fn misplaced_rescore_option(search_gb: Option<u64>) -> Result<(), String> {
    match search_gb {
        Some(gb) => Err(format!(
            "--rescore-memory-gb is an option of the rescore subcommand: write \
             `andes rescore --rescore-memory-gb {gb} ...`, after `rescore`"
        )),
        None => Ok(()),
    }
}

fn run_rescore(args: cli::RescoreArgs) -> Result<(), Box<dyn std::error::Error>> {
    cli::ensure_scratch_dir(&args.temp_dir)?;
    let limit = memory::rescore_memory(args.rescore_memory_gb, args.temp_dir);
    output::run_native_percolator(&args.args, limit)?;
    Ok(())
}

#[cfg(feature = "thermo")]
fn configure_bundled_dotnet() {
    if std::env::var_os("DOTNET_ROOT").is_some() {
        return;
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(dir) = exe.parent() {
            let bundled = dir.join("dotnet");
            if bundled
                .join("shared")
                .join("Microsoft.NETCore.App")
                .is_dir()
            {
                std::env::set_var("DOTNET_ROOT", &bundled);
            }
        }
    }
}

fn arg_present(flag: &str) -> bool {
    std::env::args().any(|a| a == flag || a.starts_with(&format!("{flag}=")))
}

static EXPLICIT_MISSED_CLEAVAGES: std::sync::OnceLock<bool> = std::sync::OnceLock::new();

fn missed_cleavages_explicit(
    cli_source: Option<clap::parser::ValueSource>,
    in_config: bool,
) -> bool {
    in_config || matches!(cli_source, Some(clap::parser::ValueSource::CommandLine))
}

#[cfg(test)]
mod misplaced_rescore_option_tests {
    use super::{misplaced_rescore_option, Command, TopCli};
    use clap::Parser;

    #[test]
    fn the_budget_before_rescore_is_an_error_that_names_its_place() {
        let top = TopCli::try_parse_from([
            "andes",
            "--rescore-memory-gb",
            "8",
            "rescore",
            "--temp-dir",
            "t",
            "x.pin",
        ])
        .unwrap();
        assert!(matches!(top.command, Some(Command::Rescore(ref a)) if a.rescore_memory_gb.is_none()));
        let err = misplaced_rescore_option(top.search.rescore_memory_gb).unwrap_err();
        assert!(err.contains("andes rescore --rescore-memory-gb 8"), "{err}");
        let top = TopCli::try_parse_from([
            "andes",
            "rescore",
            "--rescore-memory-gb",
            "8",
            "--temp-dir",
            "t",
            "x.pin",
        ])
        .unwrap();
        assert!(misplaced_rescore_option(top.search.rescore_memory_gb).is_ok());
        assert!(matches!(top.command, Some(Command::Rescore(ref a)) if a.rescore_memory_gb == Some(8)));
    }
}

#[cfg(test)]
mod chimeric_option_tests {
    use super::TopCli;
    use crate::cli::ChimericMode;
    use clap::Parser;

    #[test]
    fn chimeric_leaves_the_option_after_it_alone() {
        for (given, mode) in [
            ("--chimeric", ChimericMode::Precursor),
            ("--chimeric=precursor", ChimericMode::Precursor),
            ("--chimeric=window", ChimericMode::Window),
        ] {
            let top = TopCli::try_parse_from(["andes", given, "--top-n", "7"]).unwrap();
            assert_eq!(top.search.chimeric, Some(mode), "{given}");
            assert_eq!(top.search.top_n, Some(7), "{given}");
        }
    }
}

#[cfg(test)]
mod missed_cleavages_explicit_tests {
    use super::missed_cleavages_explicit;
    use clap::parser::ValueSource;

    #[test]
    fn config_value_is_explicit() {
        assert!(missed_cleavages_explicit(
            Some(ValueSource::DefaultValue),
            true
        ));
        assert!(missed_cleavages_explicit(
            Some(ValueSource::CommandLine),
            false
        ));
        assert!(!missed_cleavages_explicit(
            Some(ValueSource::DefaultValue),
            false
        ));
        assert!(!missed_cleavages_explicit(None, false));
    }
}

#[cfg(test)]
mod glyco_precursor_tol_tests {
    use super::{resolved_search, TopCli};
    use clap::{CommandFactory, FromArgMatches};
    use model::Tolerance;

    #[test]
    fn a_glycopeptide_search_without_a_precursor_tolerance_takes_10_ppm() {
        let tolerance = |args: &[&str]| {
            let argv = ["andes"].iter().chain(args);
            let matches = TopCli::command().try_get_matches_from(argv).unwrap();
            let top = TopCli::from_arg_matches(&matches).unwrap();
            let (search, _) = resolved_search(top.search, &matches).unwrap();
            search.precursor_tol
        };
        let glyco = ["--glyco", "--glyco-species", "mouse"];
        assert_eq!(tolerance(&glyco), Tolerance::Ppm(10.0));
        assert_eq!(tolerance(&[]), Tolerance::Ppm(20.0));
        let given = [&glyco[..], &["--precursor-tol", "20ppm"]].concat();
        assert_eq!(tolerance(&given), Tolerance::Ppm(20.0));
    }

    #[test]
    fn the_printed_config_of_a_glycopeptide_search_shows_10_ppm_as_its_default() {
        let argv = ["andes", "--glyco", "--glyco-species", "mouse"];
        let matches = TopCli::command().try_get_matches_from(argv).unwrap();
        let top = TopCli::from_arg_matches(&matches).unwrap();
        let (_, sources) = resolved_search(top.search, &matches).unwrap();
        let text = crate::params::render::effective_config(&sources).unwrap();
        let line = text.lines().find(|l| l.contains("precursor_tol:")).unwrap();
        assert!(
            line.trim_start().starts_with("# precursor_tol: 10ppm"),
            "{line}"
        );
        assert!(line.ends_with("default"), "{line}");
    }
}

#[cfg(test)]
#[path = "tests/params_table.rs"]
mod params_table;

#[cfg(test)]
#[path = "tests/params_sources.rs"]
mod params_sources;

#[cfg(test)]
#[path = "tests/params_render.rs"]
mod params_render_tests;
