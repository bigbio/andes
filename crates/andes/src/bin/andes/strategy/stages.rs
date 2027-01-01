//! The stages of a search strategy: the presets of `--strategy`, the strategy YAML file and the
//! checks that decide which strategies this release runs.

use std::path::{Path, PathBuf};

use serde::Deserialize;

use super::{SEMI_MIN_LENGTH, SEMI_TERMINI};

/// The preset names `--strategy` accepts besides a file.
pub(crate) const PRESETS: [&str; 3] = ["standard", "advanced", "open"];

/// What a `widen` stage changes against the main search.
#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct Widen {
    pub(crate) name: Option<String>,
    /// Enzymatic termini a peptide needs.
    pub(crate) termini: Option<u8>,
    pub(crate) min_length: Option<u32>,
    /// `auto` or a tolerance such as `50ppm`.
    pub(crate) precursor_tol: Option<String>,
}

impl Widen {
    /// The semi-specific stage of the `advanced` preset.
    fn semi() -> Self {
        Widen {
            name: Some("semi".to_string()),
            termini: Some(SEMI_TERMINI),
            min_length: Some(SEMI_MIN_LENGTH),
            precursor_tol: None,
        }
    }

    /// The two widen stages a `tune` stage compares: the semi stage, then the tolerance stage.
    fn pair() -> [Self; 2] {
        [Widen::semi(), Widen::tolerance()]
    }

    /// The data-derived tolerance stage of the `advanced` preset.
    fn tolerance() -> Self {
        Widen {
            name: Some("tolerance".to_string()),
            precursor_tol: Some("auto".to_string()),
            ..Widen::default()
        }
    }

    fn same_search(&self, other: &Widen) -> bool {
        self.termini == other.termini
            && self.min_length == other.min_length
            && self.precursor_tol == other.precursor_tol
    }
}

/// One stage of a strategy.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Stage {
    /// The parameter grid (precursor tolerance, top-N, charge) on a sample of the first file;
    /// it sets the parameters of the search stage that follows it.
    Tune,
    /// The main search as configured.
    Main,
    /// The open (mass-offset) search.
    Open,
    /// A search that widens the main search's space.
    Widen(Widen),
    /// The second pass over the confident proteins with a further modification tier, read from
    /// `config` or the built-in tier.
    Chemistry { config: Option<PathBuf> },
    /// The de novo stage: the decoder sequences the scans the database stages leave unexplained
    /// and its candidates are scored and combined per precursor as their own arm. `config` holds
    /// the beam settings, or the built-in ones.
    Novo { config: Option<PathBuf> },
}

impl Stage {
    fn kind(&self) -> &'static str {
        match self {
            Stage::Tune => "tune",
            Stage::Main => "main",
            Stage::Open => "open",
            Stage::Widen(_) => "widen",
            Stage::Chemistry { .. } => "chemistry",
            Stage::Novo { .. } => "novo",
        }
    }
}

/// A resolved strategy: where it came from and its stages, in order.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Strategy {
    /// The preset name, or the file the strategy was read from.
    pub(crate) source: String,
    pub(crate) stages: Vec<Stage>,
}

impl Strategy {
    fn has(&self, kind: &str) -> bool {
        self.stages.iter().any(|s| s.kind() == kind)
    }

    /// The search stage is the open (mass-offset) search.
    pub(crate) fn open(&self) -> bool {
        self.search() == Some(&Stage::Open)
    }

    /// An `open` stage after the `main` stage: its own open search, combined per precursor.
    pub(crate) fn open_after_main(&self) -> bool {
        self.has("open") && !self.open()
    }

    /// A `tune` stage sets the search parameters on a sample.
    pub(crate) fn tune(&self) -> bool {
        self.has("tune")
    }

    /// The `widen` stages are compared on the `tune` sample, which keeps those that add enough.
    pub(crate) fn arms(&self) -> bool {
        self.tune() && self.has("widen")
    }

    /// The names of the two `widen` stages the `tune` sample compares, the semi-specific one first;
    /// `None` when it compares none.
    pub(crate) fn arm_names(&self) -> Option<[String; 2]> {
        self.arms()
            .then(|| self.widen_names())
            .and_then(|names| names.try_into().ok())
    }

    /// The `widen` stages, in order.
    pub(crate) fn widens(&self) -> Vec<&Widen> {
        self.stages
            .iter()
            .filter_map(|s| match s {
                Stage::Widen(w) => Some(w),
                _ => None,
            })
            .collect()
    }

    /// The `widen` stages run as their own searches after the main one and the combiner merges
    /// the stages' PSMs per scan.
    pub(crate) fn runs_stages(&self) -> bool {
        self.has("widen") || self.open_after_main() || self.novo().is_some()
    }

    /// The novo stage: `Some` with its settings file (`None` for the built-in beam) when the
    /// strategy has one.
    pub(crate) fn novo(&self) -> Option<Option<&Path>> {
        self.stages.iter().find_map(|s| match s {
            Stage::Novo { config } => Some(config.as_deref()),
            _ => None,
        })
    }

    /// The chemistry stage: `Some` with its tier file (`None` for the built-in tier) when the
    /// strategy has one.
    pub(crate) fn chemistry(&self) -> Option<Option<&Path>> {
        self.stages.iter().find_map(|s| match s {
            Stage::Chemistry { config } => Some(config.as_deref()),
            _ => None,
        })
    }

    /// The name of each `widen` stage, in order: its `name`, or `widen<n>` for the n-th widen
    /// stage without one.
    pub(crate) fn widen_names(&self) -> Vec<String> {
        self.widens()
            .iter()
            .enumerate()
            .map(|(i, w)| w.name.clone().unwrap_or_else(|| format!("widen{}", i + 1)))
            .collect()
    }

    /// The kinds of the stages besides `main`, in order; empty for the `standard` strategy.
    pub(crate) fn extra_stages(&self) -> Vec<&'static str> {
        self.stages
            .iter()
            .filter(|s| **s != Stage::Main)
            .map(Stage::kind)
            .collect()
    }

    /// The search stage: the first stage after `tune`.
    fn search(&self) -> Option<&Stage> {
        self.stages.iter().find(|s| **s != Stage::Tune)
    }

    /// One line per stage, as `andes strategy show` prints them.
    pub(crate) fn describe(&self) -> Vec<String> {
        let how = if self.has("widen") {
            ": each widen stage is its own search and the stages are combined per scan"
        } else {
            ""
        };
        let mut out = vec![format!("strategy {}{how}", self.source)];
        for (i, stage) in self.stages.iter().enumerate() {
            let text = match stage {
                Stage::Tune => "tune: precursor tolerance, top-N and charge chosen on a sample \
                                of the first file"
                    .to_string(),
                Stage::Main => "main: the configured main search".to_string(),
                Stage::Open if self.open_after_main() => "open: the open (mass-offset) search as \
                    its own stage, last; its targets are accepted at no less than their q within \
                    their mass-offset group, and the combiner merges it per precursor"
                    .to_string(),
                Stage::Open => "open: the open (mass-offset) search".to_string(),
                Stage::Chemistry { config: None } => {
                    "chemistry: second pass over the confident proteins, built-in tier".to_string()
                }
                Stage::Chemistry { config: Some(p) } => format!(
                    "chemistry: second pass over the confident proteins, tier {}",
                    p.display()
                ),
                Stage::Novo { config: None } => {
                    "novo: the de novo decoder sequences the scans the \
                     database stages leave unexplained, built-in beam settings"
                        .to_string()
                }
                Stage::Novo { config: Some(p) } => format!(
                    "novo: the de novo decoder sequences the scans the database stages leave \
                     unexplained, beam settings {}",
                    p.display()
                ),
                Stage::Widen(w) => {
                    let mut parts = Vec::new();
                    if let Some(t) = w.termini {
                        parts.push(format!("termini {t}"));
                    }
                    if let Some(l) = w.min_length {
                        parts.push(format!("min length {l}"));
                    }
                    if let Some(t) = &w.precursor_tol {
                        parts.push(format!("precursor tolerance {t}"));
                    }
                    let report = if !self.arms() {
                        ""
                    } else if w.precursor_tol.is_some() {
                        " (searched whenever wider than the stage before; the combiner decides)"
                    } else {
                        " (kept when it adds >= 0.5 % on the tune sample)"
                    };
                    format!(
                        "widen{}: {}{report}",
                        w.name
                            .as_deref()
                            .map(|n| format!(" {n}"))
                            .unwrap_or_default(),
                        parts.join(", ")
                    )
                }
            };
            out.push(format!("  {}. {text}", i + 1));
        }
        out
    }

    /// Fails for a strategy this release cannot run. `widen` stages need `main` as the search
    /// stage; after a `tune` stage they are the two of the `advanced` preset (semi-specific, then
    /// the data-derived tolerance), which the sample compares. An `open` stage after `main` runs
    /// after every widen stage.
    pub(crate) fn check_runnable(&self) -> Result<(), String> {
        if self.has("novo") && self.search() != Some(&Stage::Main) {
            return Err(format!(
                "strategy {}: the novo stage sequences the spectra the database stages leave \
                 unexplained, so it needs a main stage to leave them",
                self.source
            ));
        }
        let widen = self.widens();
        if !widen.is_empty() {
            if self.search() != Some(&Stage::Main) {
                return Err(format!(
                    "strategy {}: widen stages with an open search stage are not executed in \
                     this release; they widen a main stage",
                    self.source
                ));
            }
            let arms = Widen::pair();
            let as_arms =
                widen.len() == arms.len() && widen.iter().zip(&arms).all(|(w, a)| w.same_search(a));
            if self.tune() && !as_arms {
                return Err(format!(
                    "strategy {}: after a tune stage, widen stages other than the two of the \
                     advanced preset (semi-specific with termini {SEMI_TERMINI} and min_length \
                     {SEMI_MIN_LENGTH}, then precursor_tol auto) are not executed in this release",
                    self.source
                ));
            }
        }
        if self.open_after_main() {
            let last_widen = self
                .stages
                .iter()
                .rposition(|s| matches!(s, Stage::Widen(_)));
            let open_at = self.stages.iter().position(|s| *s == Stage::Open);
            if last_widen > open_at {
                return Err(format!(
                    "strategy {}: the open stage comes after every widen stage (it is searched \
                     last)",
                    self.source
                ));
            }
        }
        Ok(())
    }

    /// One warning naming the risks of the combinations that are not validated, or `None`.
    pub(crate) fn warning(&self) -> Option<String> {
        let mut risks = Vec::new();
        if self.open() && self.chemistry().is_some() {
            risks.push(
                "open and chemistry: the chemistry pass anchors on open-search PSMs and its rows \
                 share the PIN with them, with no rule that equates a mass offset with a \
                 modification",
            );
        }
        if self.open_after_main() {
            risks.push(
                "open after main: a scan that the open stage explains with another sequence \
                 than a closed stage is removed (no rule equates a mass offset with a \
                 modification), and the open stage's FDR is not checked by entrapment",
            );
        }
        if self.runs_stages() && self.chemistry().is_some() {
            risks.push(
                "widen and chemistry: the chemistry pass runs inside the main stage and its rows \
                 enter the combiner with the main stage's q-values",
            );
        }
        if risks.is_empty() {
            return None;
        }
        Some(format!(
            "strategy {}: a combination that is not validated: {}",
            self.source,
            risks.join("; ")
        ))
    }
}

/// The preset `name`, or `None` when it is not one.
pub(crate) fn preset(name: &str) -> Option<Strategy> {
    let stages = match name {
        "standard" => vec![Stage::Main],
        "advanced" => {
            let [semi, tolerance] = Widen::pair();
            vec![
                Stage::Tune,
                Stage::Main,
                Stage::Widen(semi),
                Stage::Widen(tolerance),
            ]
        }
        "open" => vec![Stage::Open],
        _ => return None,
    };
    Some(Strategy {
        source: name.to_string(),
        stages,
    })
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct FileDef {
    strategy: Def,
}

/// The `strategy:` mapping of a strategy file or of `--config`.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Def {
    stages: Vec<StageDef>,
}

#[derive(Debug, Deserialize)]
#[serde(untagged)]
enum StageDef {
    Kind(String),
    Full(StageMap),
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct StageMap {
    kind: String,
    name: Option<String>,
    digestion: Option<Digestion>,
    precursor_tol: Option<String>,
    config: Option<PathBuf>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Digestion {
    termini: Option<u8>,
    min_length: Option<u32>,
}

fn stage(def: StageDef, source: &str) -> Result<Stage, String> {
    let map = match def {
        StageDef::Kind(kind) => StageMap {
            kind,
            name: None,
            digestion: None,
            precursor_tol: None,
            config: None,
        },
        StageDef::Full(map) => map,
    };
    let only = |allowed: &str, extra: bool| {
        if extra {
            Err(format!(
                "strategy {source}: a {} stage takes {allowed}",
                map.kind
            ))
        } else {
            Ok(())
        }
    };
    let bare = map.name.is_some()
        || map.digestion.is_some()
        || map.precursor_tol.is_some()
        || map.config.is_some();
    match map.kind.as_str() {
        "tune" => {
            only("no settings", bare)?;
            Ok(Stage::Tune)
        }
        "open" => {
            only("no settings (the open-search options set it)", bare)?;
            Ok(Stage::Open)
        }
        "main" => {
            only("no settings", bare)?;
            Ok(Stage::Main)
        }
        "chemistry" => {
            only(
                "only `config`",
                map.name.is_some() || map.digestion.is_some() || map.precursor_tol.is_some(),
            )?;
            Ok(Stage::Chemistry { config: map.config })
        }
        "novo" => {
            only(
                "only `config`",
                map.name.is_some() || map.digestion.is_some() || map.precursor_tol.is_some(),
            )?;
            Ok(Stage::Novo { config: map.config })
        }
        "widen" => {
            only("no `config`", map.config.is_some())?;
            let (termini, min_length) = map
                .digestion
                .map_or((None, None), |d| (d.termini, d.min_length));
            if termini.is_none() && min_length.is_none() && map.precursor_tol.is_none() {
                return Err(format!(
                    "strategy {source}: a widen stage sets `digestion` or `precursor_tol`"
                ));
            }
            if termini.is_some_and(|t| t > 2) {
                return Err(format!(
                    "strategy {source}: `digestion.termini` is 0, 1 or 2"
                ));
            }
            if min_length == Some(0) {
                return Err(format!(
                    "strategy {source}: `digestion.min_length` is at least 1"
                ));
            }
            if let Some(t) = map.precursor_tol.as_deref().filter(|t| *t != "auto") {
                crate::cli::parse_precursor_tol(t)
                    .map_err(|e| format!("strategy {source}: {e}"))?;
            }
            Ok(Stage::Widen(Widen {
                name: map.name,
                termini,
                min_length,
                precursor_tol: map.precursor_tol,
            }))
        }
        other => Err(format!(
            "strategy {source}: unknown stage kind `{other}` (tune, main, open, widen, chemistry \
             or novo)"
        )),
    }
}

impl Def {
    /// The strategy this mapping describes, named `source` in messages.
    pub(crate) fn resolve(self, source: &str) -> Result<Strategy, String> {
        let stages = self
            .stages
            .into_iter()
            .map(|d| stage(d, source))
            .collect::<Result<Vec<_>, _>>()?;
        let count = |kind: &str| stages.iter().filter(|s| s.kind() == kind).count();
        for kind in ["tune", "main", "open", "chemistry", "novo"] {
            if count(kind) > 1 {
                return Err(format!("strategy {source}: at most one `{kind}` stage"));
            }
        }
        if count("tune") == 1 && stages.first() != Some(&Stage::Tune) {
            return Err(format!(
                "strategy {source}: `tune` is the first stage (it sets the search that follows it)"
            ));
        }
        let search = stages.iter().find(|s| **s != Stage::Tune);
        if !matches!(search, Some(Stage::Main | Stage::Open)) {
            return Err(format!(
                "strategy {source}: the first stage (after `tune`) is `main` or `open`"
            ));
        }
        if count("main") == 1 && search != Some(&Stage::Main) {
            return Err(format!(
                "strategy {source}: `main` is the first stage (after `tune`)"
            ));
        }
        let strategy = Strategy {
            source: source.to_string(),
            stages,
        };
        let names = strategy.widen_names();
        for (i, name) in names.iter().enumerate() {
            if names[..i].contains(name) {
                return Err(format!(
                    "strategy {source}: two widen stages are named `{name}`; each stage writes \
                     its PIN under its name, so the names differ"
                ));
            }
            if ["main", "open", "novo"].contains(&name.as_str()) {
                return Err(format!(
                    "strategy {source}: a widen stage cannot be named `{name}`, the name of another \
                     stage"
                ));
            }
            if name.is_empty() || name.contains(['/', '\\', '.', '\t', '\r', '\n']) {
                return Err(format!(
                    "strategy {source}: the widen stage name `{name}` is part of a file name and \
                     a table column: no `/`, `\\`, `.`, tab or line break, and not empty"
                ));
            }
        }
        Ok(strategy)
    }
}

/// The strategy of the YAML text of a strategy file (`strategy:` with `stages`),
/// named `source` in messages.
pub(crate) fn from_yaml(text: &str, source: &str) -> Result<Strategy, String> {
    let def: FileDef = serde_yaml::from_str(text).map_err(|e| format!("strategy {source}: {e}"))?;
    def.strategy.resolve(source)
}

/// The strategy file at `path`, as written; [`Strategy::check_runnable`] is not applied.
pub(crate) fn read(path: &Path) -> Result<Strategy, String> {
    let text = std::fs::read_to_string(path).map_err(|e| {
        format!(
            "--strategy: `{}` is not a preset ({}) and cannot be read as a file: {e}",
            path.display(),
            PRESETS.join(", ")
        )
    })?;
    from_yaml(&text, &path.display().to_string())
}

/// `--strategy`: a preset name or a strategy file this release can run.
pub(crate) fn parse_strategy(s: &str) -> Result<Strategy, String> {
    parse_strategy_in(Path::new(""), s)
}

pub(crate) fn parse_strategy_in(dir: &Path, s: &str) -> Result<Strategy, String> {
    let strategy = match preset(s.trim()) {
        Some(p) => p,
        None => read(&dir.join(s))?,
    };
    strategy.check_runnable()?;
    Ok(strategy)
}

#[cfg(test)]
#[path = "tests/stages.rs"]
mod tests;
