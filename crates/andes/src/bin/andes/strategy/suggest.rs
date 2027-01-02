//! The strategy file a `tune` stage chose: `andes strategy suggest` writes it from a sample
//! without searching the run, and a run whose strategy has a `tune` stage writes it next to its
//! PIN. Given to `--config`, the file searches with the chosen settings and stages.

use std::fmt::Write as _;
use std::path::Path;

use model::tolerance::{PrecursorTolerance, Tolerance};
use search::SearchParams;

use super::stages::{Stage, Strategy};
use super::Tuned;
use crate::cli::Cli;
use crate::params::sources::ParamSources;

/// `andes strategy suggest`: runs the `tune` stage of `cli`'s strategy on its sample (the
/// `advanced` preset when the strategy has none) and writes the strategy file it chose to
/// `out`, without searching the run. Fails before the sample is searched when a widen stage cannot
/// be searched with the run's decoys, as a run of the strategy does.
pub(crate) fn suggest(
    mut cli: Cli,
    sources: ParamSources,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if !cli.strategy.tune() {
        log::info!(
            target: "strategy",
            "strategy {} has no tune stage; suggesting from the advanced preset",
            cli.strategy.source
        );
        cli.strategy = super::stages::preset("advanced").ok_or("the advanced preset")?;
    }
    if cli.output_pin.is_none() {
        cli.output_pin = Some(out.with_extension("pin"));
    }
    super::driver::check_stage_decoys(&cli)?;
    cli.tune_only = true;
    let strategy = cli.strategy.clone();
    let sample = cli
        .spectrum
        .first()
        .map(|p| p.display().to_string())
        .unwrap_or_default();
    let Some(tuned) = crate::search::run(cli, sources)?.tuned else {
        return Err("the tune sample could not be scored; no strategy file is written".into());
    };
    write(out, &strategy, &tuned, &sample)?;
    log::info!(target: "strategy", "wrote the suggested strategy to {}", out.display());
    Ok(())
}

/// Writes the strategy file of `tuned` (the choice of `strategy`'s tune stage on a sample of
/// `sample`) to `path`.
pub(crate) fn write(
    path: &Path,
    strategy: &Strategy,
    tuned: &Tuned,
    sample: &str,
) -> Result<(), String> {
    std::fs::write(path, yaml(strategy, tuned, sample))
        .map_err(|e| format!("cannot write {}: {e}", path.display()))
}

/// The tolerance as `--precursor-tol` takes it, when both sides are equal.
fn tolerance_text(t: &PrecursorTolerance) -> Option<String> {
    match (t.left, t.right) {
        (Tolerance::Ppm(l), Tolerance::Ppm(r)) if l == r => Some(format!("{l}ppm")),
        (Tolerance::Da(l), Tolerance::Da(r)) if l == r => Some(format!("{l}da")),
        _ => None,
    }
}

/// A stage name as a YAML scalar inside a flow mapping: plain when it reads back as the same
/// string, quoted otherwise, with the characters YAML reads as a line break or refuses escaped.
fn name_text(name: &str) -> String {
    let plain = name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-'))
        && serde_yaml::from_str::<serde_yaml::Value>(name).is_ok_and(|v| v.as_str() == Some(name));
    if plain {
        name.to_string()
    } else {
        serde_json::Value::from(name)
            .to_string()
            .chars()
            .map(|c| match c {
                '\u{2028}' | '\u{2029}' | '\u{feff}' => format!("\\u{:04X}", u32::from(c)),
                c if c.is_control() => format!("\\u{:04X}", u32::from(c)),
                c => c.to_string(),
            })
            .collect()
    }
}

/// The settings of the widen stage `stage` whose search parameters are `params`, as a stage of
/// the strategy file: what differs from the main stage `main`; `None` when nothing does.
fn widen_stage(stage: &str, params: &SearchParams, main: &SearchParams) -> Option<String> {
    let mut digestion = Vec::new();
    if params.num_tolerable_termini != main.num_tolerable_termini {
        digestion.push(format!("termini: {}", params.num_tolerable_termini));
    }
    if params.min_length != main.min_length {
        digestion.push(format!("min_length: {}", params.min_length));
    }
    let mut fields = vec![
        "kind: widen".to_string(),
        format!("name: {}", name_text(stage)),
    ];
    if !digestion.is_empty() {
        fields.push(format!("digestion: {{{}}}", digestion.join(", ")));
    }
    if params.precursor_tolerance != main.precursor_tolerance {
        fields.push(format!(
            "precursor_tol: {}",
            tolerance_text(&params.precursor_tolerance)?
        ));
    }
    (fields.len() > 2).then(|| format!("{{{}}}", fields.join(", ")))
}

/// The strategy file text: the main stage's chosen search settings under `search:`, and the
/// stages, with the stages the sample did not keep written as comments, each with its sample
/// line.
pub(crate) fn yaml(strategy: &Strategy, tuned: &Tuned, sample: &str) -> String {
    let main = &tuned.main;
    let mut out = String::new();
    let _ = writeln!(
        out,
        "# The choice of the tune stage of strategy {} on {} spectra sampled from {sample}.",
        strategy.source, tuned.spectra
    );
    let _ = writeln!(
        out,
        "# `andes --config <this file>` searches with these settings and stages."
    );
    let _ = writeln!(out, "search:");
    match tolerance_text(&main.precursor_tolerance) {
        Some(t) => {
            let _ = writeln!(out, "  precursor_tol: {t}");
        }
        None => {
            let _ = writeln!(out, "  # precursor_tol: asymmetric, as configured");
        }
    }
    let _ = writeln!(
        out,
        "  charge: \"{}..{}\"",
        main.charge_range.start(),
        main.charge_range.end()
    );
    let _ = writeln!(out, "  top_n: {}", main.top_n_psms_per_spectrum);
    let _ = writeln!(out, "strategy:");
    let _ = writeln!(out, "  stages:");
    for stage in &strategy.stages {
        match stage {
            Stage::Tune => {}
            Stage::Main => {
                let _ = writeln!(out, "    - main");
            }
            Stage::Open => {
                let _ = writeln!(out, "    - open");
            }
            Stage::Chemistry { config: None } => {
                let _ = writeln!(out, "    - chemistry");
            }
            Stage::Chemistry { config: Some(p) } => {
                let path = serde_json::to_string(&p.display().to_string()).unwrap_or_default();
                let _ = writeln!(out, "    - {{kind: chemistry, config: {path}}}");
            }
            Stage::Novo { config: None } => {
                let _ = writeln!(out, "    - novo");
            }
            Stage::Novo { config: Some(p) } => {
                let path = serde_json::to_string(&p.display().to_string()).unwrap_or_default();
                let _ = writeln!(out, "    - {{kind: novo, config: {path}}}");
            }
            Stage::Widen(_) => {}
        }
        if *stage == Stage::Main {
            for d in &tuned.decisions {
                let line = d
                    .params
                    .as_ref()
                    .and_then(|p| widen_stage(&d.stage, p, main));
                match (line, d.kept) {
                    (Some(l), true) => {
                        let _ = writeln!(out, "    - {l}   # {}", d.note);
                    }
                    (Some(l), false) => {
                        let _ = writeln!(out, "    # - {l}   # {}", d.note);
                    }
                    (None, _) => {
                        let _ = writeln!(out, "    # widen {}: {}", d.stage, d.note);
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "tests/suggest.rs"]
mod tests;
