//! Cohorts: the SDRFs of several projects analysed together.
//!
//! `andes cohort plan` reads the `cohort` section of a `--config` file and every SDRF it
//! lists, resolves each run's search settings, groups the runs that can share one FDR, and
//! writes the plan as JSON. It searches nothing; a job array or the pipeline runs the plan.

pub(crate) mod class;
pub(crate) mod command;
pub(crate) mod fdr;
pub(crate) mod finalize;
pub(crate) mod peptidoform;
pub(crate) mod stage;
pub(crate) mod units;
pub(crate) mod walk;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use model::modification::{spec, Modification};
use serde::{Deserialize, Serialize};

use crate::config::{RunConfig, SearchCfg};
use crate::sdrf::{self, Acquisition, Quant, SdrfSettings};
use units::UnitKind;

/// Run name template used when the cohort section gives none.
pub const DEFAULT_RUN_NAME: &str = "{project}.{stem}";

#[derive(Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CohortCfg {
    pub name: Option<String>,
    /// Folder holding the spectrum files, in any layout below it; unset: next to each SDRF.
    pub data_dir: Option<PathBuf>,
    /// Folder for every run's and group's outputs; unset: `<name>/` next to the config.
    pub output_dir: Option<PathBuf>,
    /// Folder of the fragment index cache every search shares, a relative one read from the
    /// config's folder; unset: `index` in the output folder.
    pub index_cache_dir: Option<PathBuf>,
    pub sdrfs: Vec<CohortSdrf>,
    pub run_name: Option<String>,
    pub overrides: Vec<Override>,
    pub exclude: Vec<String>,
    /// How the FDR of a TMT group is controlled: one pooled rescoring of all its runs
    /// (`pooled`, the default), or each project rescored on its own and the peptide and
    /// protein FDR set across projects (`dataset`).
    pub fdr: Option<FdrMode>,
    /// In `dataset` mode, the PSM q-value of a project's own rescoring a PSM needs to be a
    /// candidate for the cohort FDR [default: 0.05].
    pub candidate_fdr: Option<f64>,
}

/// How a cohort's TMT groups control their FDR (see [`CohortCfg::fdr`]).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum FdrMode {
    #[default]
    Pooled,
    Dataset,
}

/// The candidate pool's PSM q-value when `cohort.candidate_fdr` is unset.
pub const DEFAULT_CANDIDATE_FDR: f64 = 0.05;

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CohortSdrf {
    pub project: String,
    pub sdrf: PathBuf,
}

/// Settings for one project that replace what its SDRF gives (or lacks).
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Override {
    pub project: String,
    #[serde(default)]
    pub search: OverrideSearch,
    /// The project's fraction class, in place of the one its modifications give; `ptyr` is
    /// only chosen here.
    #[serde(default)]
    pub class: Option<class::FractionClass>,
}

#[derive(Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct OverrideSearch {
    pub enzyme: Option<String>,
    pub precursor_tol: Option<String>,
    pub fixed_mods: Option<String>,
    pub variable_mods: Option<String>,
    pub xl: Option<String>,
}

/// The kind of data a run holds; it decides the stages its group runs after the search.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Kind {
    Dda,
    Lfq,
    Tmt,
    Xl,
}

impl Kind {
    pub fn name(&self) -> &'static str {
        match self {
            Kind::Dda => "dda",
            Kind::Lfq => "lfq",
            Kind::Tmt => "tmt",
            Kind::Xl => "xl",
        }
    }

    /// The units a group of this kind runs once all its runs are searched, in order; a TMT
    /// group in `dataset` FDR mode adds the cohort FDR between rescoring and finalize.
    pub fn stages(&self, fdr: FdrMode) -> Vec<UnitKind> {
        match self {
            Kind::Tmt if fdr == FdrMode::Dataset => {
                vec![UnitKind::Rescore, UnitKind::CohortFdr, UnitKind::TmtFinalize]
            }
            Kind::Dda => vec![UnitKind::Rescore, UnitKind::Inference],
            Kind::Lfq => vec![
                UnitKind::Rescore,
                UnitKind::Library,
                UnitKind::Extract,
                UnitKind::LfqFinalize,
            ],
            Kind::Tmt => vec![UnitKind::Rescore, UnitKind::TmtFinalize],
            Kind::Xl => vec![UnitKind::XlFdr],
        }
    }

    /// The names of [`Kind::stages`], as the plan lists them.
    pub fn stage_names(&self, fdr: FdrMode) -> Vec<String> {
        self.stages(fdr).iter().map(|k| k.name().to_string()).collect()
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PlannedRun {
    /// Unique name of the run in the cohort, from the run name template.
    pub run: String,
    pub project: String,
    pub sdrf: PathBuf,
    /// The spectrum file: the SDRF's name found under `data_dir` (by its real path, symbolic
    /// links to folders resolved), or next to the SDRF.
    pub file: PathBuf,
    /// The run's output folder, relative to the plan's `output_dir`; its search writes
    /// `<dir>/<run>.pin` and the tables beside it.
    pub dir: PathBuf,
    /// The name to give the spectrum file when it is staged, so that its stem (the PIN
    /// `SpecId` prefix) is the run name.
    pub stage_as: String,
    pub kind: Kind,
    pub group: String,
    /// The `andes` search flags that set this run's settings; the runner adds the spectrum,
    /// `--config` and the outputs. Relative `--quant-dir` and `--index-cache-dir` values are
    /// relative to the plan's `output_dir`.
    pub args: Vec<String>,
    /// The modifications the run is searched with, whichever of the overrides, the config
    /// file, the SDRF or the search defaults sets them.
    #[serde(default)]
    pub mods: Mods,
    /// The project's fraction class: proteome (`global`) or the PTM enrichment its variable
    /// modifications or its override name.
    #[serde(default)]
    pub class: class::FractionClass,
}

/// A run's fixed and variable modifications, each a `Name (sites)` label as the search
/// flags and the config file write it (`Carbamidomethyl (C)`, `TMTpro (K)`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Mods {
    pub fixed: Vec<String>,
    pub variable: Vec<String>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct PlannedGroup {
    pub name: String,
    pub kind: Kind,
    pub stages: Vec<String>,
    pub projects: Vec<String>,
    pub runs: Vec<String>,
    /// The group's output folder, relative to the plan's `output_dir`; its stages write
    /// `<dir>/<group>.*`.
    pub dir: PathBuf,
    /// The run outputs the group's first stage reads, one per run, relative to the plan's
    /// `output_dir`.
    pub inputs: Vec<PathBuf>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct Plan {
    pub cohort: String,
    /// The cohort root, absolute; the run and group paths are relative to it.
    pub output_dir: PathBuf,
    /// The config the plan was made from, absolute; a unit that runs from the plan reads its
    /// search settings from it. A plan written before it was recorded has none.
    #[serde(default)]
    pub config: PathBuf,
    pub runs: Vec<PlannedRun>,
    pub groups: Vec<PlannedGroup>,
    /// The searches and group stages, in an order that runs each after the units it needs.
    pub units: Vec<units::Unit>,
    pub warnings: Vec<String>,
    #[serde(default)]
    pub fdr: FdrMode,
    #[serde(default = "default_candidate_fdr")]
    pub candidate_fdr: f64,
}

fn default_candidate_fdr() -> f64 {
    DEFAULT_CANDIDATE_FDR
}

/// Every problem found while planning, so that one report lists them all.
#[derive(Debug, Default)]
pub struct Problems {
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

/// One settings group of one project: the rows of its SDRF that share every setting.
struct Part {
    project: String,
    sdrf: PathBuf,
    settings: SdrfSettings,
}

/// The settings a run is searched with, after the overrides and the config file.
#[derive(Debug, Clone, PartialEq)]
struct Resolved {
    kind: Kind,
    enzyme: Option<String>,
    precursor_tol: Option<String>,
    fixed_mods: Option<Vec<String>>,
    variable_mods: Option<Vec<String>>,
    quant_flag: Option<(String, Option<String>)>,
    xl: Vec<String>,
    mods: Mods,
    class: class::FractionClass,
    /// Why the fraction class could not be chosen; an error of `fdr: dataset` only, which
    /// alone reads the class.
    class_error: Option<String>,
}

impl Resolved {
    fn args(&self) -> Vec<String> {
        let mut a = Vec::new();
        let mut push = |flag: &str, v: &str| {
            a.push(flag.to_string());
            a.push(v.to_string());
        };
        if let Some(e) = &self.enzyme {
            push("--enzyme", e);
        }
        if let Some(t) = &self.precursor_tol {
            push("--precursor-tol", t);
        }
        if let Some(m) = &self.fixed_mods {
            push("--fixed-mods", &list(m));
        }
        if let Some(m) = &self.variable_mods {
            push("--variable-mods", &list(m));
        }
        if !self.xl.is_empty() {
            push("--xl", &self.xl.join("; "));
        }
        if let Some((flag, value)) = &self.quant_flag {
            a.push(flag.clone());
            if let Some(v) = value {
                a.push(v.clone());
            }
        }
        a
    }

    /// The key of the FDR group: the kind of data alone. Runs of one kind are one pooled
    /// list with one FDR, whatever their modifications, crosslinker or instrument; those only
    /// set each run's search. The group's last stage reads the union of its runs'
    /// modifications, and its runs must share one protease (see [`units::units`]).
    fn group_key(&self) -> Kind {
        self.kind.clone()
    }
}

/// A modification list as the `--fixed-mods` / `--variable-mods` value; an empty list is the
/// empty string, which those flags read as no modifications.
fn list(m: &[String]) -> String {
    m.join(", ")
}

/// The items of a `--fixed-mods` / `--variable-mods` value: split at the commas outside
/// parentheses and trimmed, as the flags read it; `none` and the empty string are no item. A
/// value the flags would reject is one item.
pub(crate) fn mod_items(v: &str) -> Vec<String> {
    if v.trim().eq_ignore_ascii_case("none") {
        return Vec::new();
    }
    model::modification::spec::split_list(v)
        .map(|items| items.into_iter().map(str::to_string).collect())
        .unwrap_or_else(|_| vec![v.trim().to_string()])
}

/// The modifications a run is searched with: the chosen list (`chosen`, from an override or
/// the SDRF), else the config file's (`in_config`), else the search default.
fn effective_mods(
    chosen: &Option<Vec<String>>,
    in_config: Option<&Vec<serde_yaml::Value>>,
    default: &str,
) -> Vec<String> {
    match (chosen, in_config) {
        (Some(m), _) => m.clone(),
        (None, Some(items)) => crate::config::mods::mod_labels(items, peptidoform::MASS_MATCH_DA),
        (None, None) => mod_items(default),
    }
}

fn refuse_label(project: &str, why: &str, problems: &mut Problems) {
    let e = format!(
        "{project}: {why} (SILAC or dimethyl); a cohort makes no label ratios. Search the \
         project by itself with --rescore, or exclude {project}"
    );
    if !problems.errors.contains(&e) {
        problems.errors.push(e);
    }
}

fn listed_mods(
    chosen: &Option<Vec<String>>,
    in_config: Option<&Vec<serde_yaml::Value>>,
    fixed: bool,
) -> Result<Vec<Modification>, String> {
    let key = if fixed {
        "search.fixed_mods"
    } else {
        "search.variable_mods"
    };
    match (chosen, in_config) {
        (Some(items), _) => spec::parse_mod_list(&list(items), fixed).map_err(|e| e.to_string()),
        (None, Some(items)) => crate::config::mods::mod_list(key, items, fixed).map(|l| l.0),
        (None, None) => Ok(Vec::new()),
    }
}

fn tag_to_add(
    part: &Part,
    (kind, label): (&Kind, input::IsobaricLabel),
    (ov, sc): (Option<&OverrideSearch>, &SearchCfg),
    (fixed, variable): (&Option<Vec<String>>, &Option<Vec<String>>),
    problems: &mut Problems,
) -> Result<Vec<Modification>, String> {
    let fixed_given = sc.fixed_mods.is_some() || ov.is_some_and(|o| o.fixed_mods.is_some());
    let variable_given =
        sc.variable_mods.is_some() || ov.is_some_and(|o| o.variable_mods.is_some());
    let mut warn = |what: String| {
        let sheet = part.sdrf.display();
        let warning = format!(
            "{}: {sheet}: the peptides are labelled, but {what}",
            part.project
        );
        if !problems.warnings.contains(&warning) {
            problems.warnings.push(warning);
        }
    };
    let mut mods = listed_mods(fixed, sc.fixed_mods.as_ref(), true)?;
    mods.extend(listed_mods(variable, sc.variable_mods.as_ref(), false)?);
    if let Some(what) = crate::tag::of_another_kit(label, &mods) {
        warn(what);
    }
    let mut tag = Vec::new();
    if !fixed_given && *kind != Kind::Xl {
        tag = crate::tag::missing(label, &mods);
        tag.retain(|m| m.fixed || !variable_given);
    }
    if !tag.is_empty() {
        warn(format!(
            "no isobaric tag is listed; the searches add {}. List the tag in the SDRF if the kit \
             is another one, or set cohort.overrides search.fixed_mods to search without it",
            crate::tag::by_kind(&tag)
        ));
    }
    if let Some(items) = crate::tag::untagged(label, mods.iter().chain(&tag)) {
        warn(format!(
            "the modification lists lack {items}: peptides tagged there are not found. Add it to \
             the list in use (the SDRF, search.fixed_mods or cohort.overrides)"
        ));
    }
    Ok(tag)
}

/// The `--xl` spec of an SDRF `comment[cross-linker]` cell: the reagent name and its sites.
fn xl_spec(cell: &str) -> Result<String, String> {
    let x = xl::spec::from_sdrf(cell, model::unimod::bundled()).map_err(|e| e.to_string())?;
    Ok(format!("{} ({})", x.name, x.describe_sites()))
}

/// Check an override's values once per project, so that a bad value is reported once.
fn check_override(project: &str, o: &OverrideSearch, problems: &mut Problems) {
    let mut check = |key: &str, v: &Option<String>, f: &dyn Fn(&str) -> Result<(), String>| {
        if let Some(v) = v {
            if let Err(e) = f(v) {
                problems.errors.push(format!(
                    "cohort.overrides: {project}: search.{key} `{v}`: {e}"
                ));
            }
        }
    };
    check("enzyme", &o.enzyme, &|v| {
        crate::cli::parse_enzyme_list(v).map(|_| ())
    });
    check("precursor_tol", &o.precursor_tol, &|v| {
        crate::parse_precursor_tol(v).map(|_| ())
    });
    let none = |v: &str| {
        if v.trim().eq_ignore_ascii_case("none") {
            String::new()
        } else {
            v.to_string()
        }
    };
    check("fixed_mods", &o.fixed_mods, &|v| {
        crate::cli::parse_fixed_mods(&none(v)).map(|_| ())
    });
    check("variable_mods", &o.variable_mods, &|v| {
        crate::cli::parse_variable_mods(&none(v)).map(|_| ())
    });
    check("xl", &o.xl, &|v| crate::cli::parse_xl(v).map(|_| ()));
}

/// An override value, else nothing when the config file sets the key for every run, else
/// the SDRF's value.
fn choose(over: Option<&String>, in_config: bool, sdrf: Option<String>) -> Option<String> {
    match over {
        Some(v) => Some(v.clone()),
        None if in_config => None,
        None => sdrf,
    }
}

fn resolve(
    part: &Part,
    ov: Option<&OverrideSearch>,
    class_over: Option<class::FractionClass>,
    cfg: &RunConfig,
    problems: &mut Problems,
) -> Option<Resolved> {
    let s = &part.settings;
    let p = &part.project;
    let sc = &cfg.search;
    let enzyme = choose(
        ov.and_then(|o| o.enzyme.as_ref()),
        sc.enzyme.is_some(),
        s.enzyme.clone(),
    );
    let precursor_tol = choose(
        ov.and_then(|o| o.precursor_tol.as_ref()),
        sc.precursor_tol.is_some(),
        s.precursor_tol.clone(),
    );
    let fixed = choose(
        ov.and_then(|o| o.fixed_mods.as_ref()),
        sc.fixed_mods.is_some(),
        s.fixed_mods.as_ref().map(|m| list(m)),
    );
    let variable = choose(
        ov.and_then(|o| o.variable_mods.as_ref()),
        sc.variable_mods.is_some(),
        s.variable_mods.as_ref().map(|m| list(m)),
    );
    let xl_over = ov.and_then(|o| o.xl.as_ref());
    let mut xl_sdrf = Vec::new();
    let mut ok = true;
    if let Some(t) = &precursor_tol {
        if let Err(e) = crate::parse_precursor_tol(t) {
            problems.errors.push(format!(
                "{p}: {}: precursor tolerance `{t}`: {e}",
                part.sdrf.display()
            ));
            ok = false;
        }
    }
    if xl_over.is_none() {
        for cell in &s.xl {
            match xl_spec(cell) {
                Ok(spec) => xl_sdrf.push(spec),
                Err(e) => {
                    problems.errors.push(format!(
                        "{p}: {}: `comment[cross-linker]` {cell}: {e}",
                        part.sdrf.display()
                    ));
                    ok = false;
                }
            }
        }
    }
    let xl = choose(
        xl_over,
        sc.xl.is_some(),
        (!xl_sdrf.is_empty()).then(|| xl_sdrf.join("; ")),
    );
    let default_fixed = fixed.is_none() && sc.fixed_mods.is_none();
    let default_variable = variable.is_none() && sc.variable_mods.is_none();
    if s.unknown_mods && (default_fixed || default_variable) {
        problems.warnings.push(format!(
            "{p}: {} names no modification; its runs use the default modifications \
             (set cohort.overrides search.fixed_mods and search.variable_mods to change them)",
            part.sdrf.display()
        ));
    }
    let fixed_given = sc.fixed_mods.is_some() || ov.is_some_and(|o| o.fixed_mods.is_some());
    let variable_given =
        sc.variable_mods.is_some() || ov.is_some_and(|o| o.variable_mods.is_some());
    for (is_fixed, note) in &s.mod_notes {
        let given = if *is_fixed {
            fixed_given
        } else {
            variable_given
        };
        let warning = format!("{p}: {}: {note}", part.sdrf.display());
        if !given && !problems.warnings.contains(&warning) {
            problems.warnings.push(warning);
        }
    }
    if precursor_tol.is_none() && sc.precursor_tol.is_none() {
        problems.warnings.push(format!(
            "{p}: {} gives no precursor tolerance; its runs use the default {} \
             (set cohort.overrides search.precursor_tol to change it)",
            part.sdrf.display(),
            crate::cli::default_value::<crate::cli::SearchArgs>("precursor_tol")
        ));
    }
    let to_list = |v: Option<String>| v.map(|v| mod_items(&v));
    let xl: Vec<String> = xl
        .map(|v| v.split("; ").map(str::to_string).collect())
        .unwrap_or_default();
    let (kind, quant_flag) = if !xl.is_empty() || sc.xl.is_some() {
        (Kind::Xl, None)
    } else {
        let q = &cfg.quant;
        if q.tmt.is_some() || q.lfq.is_some() || q.label.is_some() {
            let kind = if q.tmt.is_some() {
                Kind::Tmt
            } else if q.label.is_some() {
                refuse_label(p, "the config sets quant.label", problems);
                return None;
            } else if q.lfq == Some(true) {
                Kind::Lfq
            } else {
                Kind::Dda
            };
            let in_sdrf = s.quant.as_ref().map(|quant| match quant {
                Quant::Lfq => Kind::Lfq.name(),
                Quant::Isobaric(_) => Kind::Tmt.name(),
                Quant::Label(_) => "label",
            });
            if let Some(in_sdrf) = in_sdrf.filter(|k| *k != kind.name()) {
                problems.warnings.push(format!(
                    "{p}: the config's quant section makes its runs {}, not the {in_sdrf} the \
                     label column of {} gives",
                    kind.name(),
                    part.sdrf.display()
                ));
            }
            if let Some(why) = s.unread_labels.as_ref().filter(|_| q.tmt.is_none()) {
                problems.warnings.push(format!(
                    "{p}: {}: {why}; the config's quant section makes its runs {}",
                    part.sdrf.display(),
                    kind.name()
                ));
            }
            (kind, None)
        } else {
            match &s.quant {
                Some(Quant::Lfq) => (Kind::Lfq, Some(("--lfq".into(), None))),
                Some(Quant::Isobaric(plex)) => {
                    if let Some(what) = &s.mixed_kits {
                        let warning = format!("{p}: {}: {what}", part.sdrf.display());
                        problems.warnings.push(warning);
                    }
                    (Kind::Tmt, Some(("--tmt".into(), Some(plex.clone()))))
                }
                Some(Quant::Label(spec)) => {
                    let why = format!("{} has the label channels {spec}", part.sdrf.display());
                    refuse_label(p, &why, problems);
                    return None;
                }
                None => {
                    if let Some(why) = &s.unread_labels {
                        let error = format!("{p}: {}: {why}", part.sdrf.display());
                        if !problems.errors.contains(&error) {
                            problems.errors.push(error);
                        }
                        return None;
                    }
                    (Kind::Dda, None)
                }
            }
        }
    };
    let mut fixed_mods = to_list(fixed);
    let mut variable_mods = to_list(variable);
    let labels = match &s.quant {
        Some(Quant::Isobaric(plex)) => Some(plex),
        _ => None,
    };
    let plex = cfg.quant.tmt.as_ref().or(labels);
    let label =
        plex.map(|plex| crate::cli::parse_plex(plex).map(crate::search::isobaric_label_of_plex));
    let has_fixed_list = fixed_mods.is_some() || sc.fixed_mods.is_some();
    let tag = label.transpose().and_then(|label| match label {
        Some(label) if has_fixed_list => tag_to_add(
            part,
            (&kind, label),
            (ov, sc),
            (&fixed_mods, &variable_mods),
            problems,
        ),
        Some(label) if kind == Kind::Tmt => {
            let variable = listed_mods(&variable_mods, sc.variable_mods.as_ref(), false)?;
            match crate::tag::taken_site(label, &variable) {
                Some(why) => Err(why),
                None => Ok(crate::tag::on_amines(label)),
            }
        }
        _ => Ok(Vec::new()),
    });
    let mut mods = Mods {
        fixed: effective_mods(
            &fixed_mods,
            sc.fixed_mods.as_ref(),
            crate::models::DEFAULT_FIXED_MODS,
        ),
        variable: effective_mods(
            &variable_mods,
            sc.variable_mods.as_ref(),
            crate::models::DEFAULT_VARIABLE_MODS,
        ),
    };
    let tag = tag.unwrap_or_else(|e| {
        problems.errors.push(format!("{p}: {e}"));
        ok = false;
        Vec::new()
    });
    for (fixed, list, searched) in [
        (true, &mut fixed_mods, &mut mods.fixed),
        (false, &mut variable_mods, &mut mods.variable),
    ] {
        let added = crate::tag::items(&tag, fixed);
        searched.extend(added.iter().cloned());
        if let Some(list) = list {
            list.extend(added);
        }
    }
    let (class, class_error) = match class::ProjectMods::new(&mods)
        .and_then(|m| class::class_of(&m, class_over))
    {
        Ok(c) => (c, None),
        Err(e) => (class::FractionClass::Global, Some(format!("{p}: {e}"))),
    };
    ok.then_some(Resolved {
        class,
        kind,
        enzyme,
        precursor_tol,
        fixed_mods,
        variable_mods,
        quant_flag,
        xl,
        mods,
        class_error,
    })
}

/// Whether a run name can be a folder and file name: one path component, not `.` or `..`, without
/// control characters, and without the `:` that separates the parts of a unit's id
/// ([`units::marker`]).
fn valid_run_name(run: &str) -> bool {
    !run.is_empty()
        && run != "."
        && run != ".."
        && !run.contains(|c: char| matches!(c, '/' | '\\' | ':') || c.is_control())
}

/// The run name for one spectrum file: the template with `{project}` and `{stem}` filled.
pub fn run_name(template: &str, project: &str, file: &Path) -> String {
    let name = file
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let (stem, _) = split_name(&name);
    template
        .replace("{project}", project)
        .replace("{stem}", stem)
}

/// A file name split into its stem and its format suffix: the longest [`CONVERTED`] suffix
/// it ends with, ignoring case (`x.d.zip` -> `x` + `.d.zip`), else its last extension.
fn split_name(name: &str) -> (&str, &str) {
    let lower = name.to_ascii_lowercase();
    let known = CONVERTED
        .iter()
        .map(|e| format!(".{}", e.to_ascii_lowercase()))
        .filter(|e| e.len() < lower.len() && lower.ends_with(e.as_str()))
        .map(|e| e.len())
        .max();
    let at = match known {
        Some(n) => name.len() - n,
        None => name.rfind('.').filter(|&i| i > 0).unwrap_or(name.len()),
    };
    name.split_at(at)
}

fn check_template(t: &str) -> Result<(), String> {
    if !t.contains("{stem}") {
        return Err(format!("run_name `{t}` must contain {{stem}}"));
    }
    let rest = t.replace("{project}", "").replace("{stem}", "");
    if rest.contains('{') || rest.contains('}') {
        return Err(format!(
            "run_name `{t}`: only {{project}} and {{stem}} can be filled in"
        ));
    }
    if t.contains('/') || t.contains('\\') {
        return Err(format!("run_name `{t}` must not contain a path separator"));
    }
    Ok(())
}

/// Whether andes reads the file as spectra: mzML, Thermo `.raw`, Bruker `.d` or a `.d`
/// archive, or MGF, the first and last optionally gzipped. Any other name would be read as
/// MGF.
fn readable(file: &Path) -> bool {
    if crate::spectra::is_d_archive(file) {
        return true;
    }
    let name = file
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    [".mzml", ".raw", ".d", ".mgf"]
        .iter()
        .any(|e| name.ends_with(e))
}

/// The spectrum files below a folder by lower-cased file name. A Bruker `.d` folder is one
/// entry; its contents are not listed. A link whose target is missing is not listed. Symbolic links to folders are followed, and each
/// folder is listed once, under its real path, however many links lead to it, so a link
/// loop ends and a file reached through a link keeps the project folder it is really in.
fn index_files(root: &Path) -> Result<BTreeMap<String, Vec<PathBuf>>, String> {
    let mut out: BTreeMap<String, Vec<PathBuf>> = BTreeMap::new();
    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();
    let mut todo = vec![root.to_path_buf()];
    while let Some(dir) = todo.pop() {
        let real = std::fs::canonicalize(&dir)
            .map_err(|e| format!("cohort.data_dir: cannot read {}: {e}", dir.display()))?;
        if !seen.insert(real.clone()) {
            continue;
        }
        let dir = real;
        let entries = std::fs::read_dir(&dir)
            .map_err(|e| format!("cohort.data_dir: cannot read {}: {e}", dir.display()))?;
        for e in entries {
            let path = e
                .map_err(|e| format!("cohort.data_dir: cannot read {}: {e}", dir.display()))?
                .path();
            let name = path
                .file_name()
                .map(|n| n.to_string_lossy().to_ascii_lowercase())
                .unwrap_or_default();
            if std::fs::metadata(&path).is_err() {
                continue;
            }
            if path.is_dir() && !name.ends_with(".d") {
                todo.push(path);
            } else {
                out.entry(name).or_default().push(path);
            }
        }
    }
    for v in out.values_mut() {
        v.sort();
    }
    Ok(out)
}

/// Spectrum formats a file named in an SDRF may have been converted to, tried when the
/// named file itself is not under `data_dir`.
const CONVERTED: &[&str] = &[
    "mzML", "mzML.gz", "raw", "d", "d.zip", "d.tar", "d.tar.gz", "d.tgz", "d.gz", "mgf", "mgf.gz",
];

/// Find the file an SDRF names under `data_dir`: the name itself, else a converted copy
/// with the same stem; two converted copies (`x.mzML` and `x.mgf`) are ambiguous. When `<data_dir>/<project>/` exists only that folder is searched;
/// otherwise the whole of `data_dir` is, except the folders of the other `projects`, so a
/// project never takes another project's file of the same name.
fn locate(
    index: &BTreeMap<String, Vec<PathBuf>>,
    root: &Path,
    project: &str,
    projects: &[&str],
    name: &str,
) -> Result<PathBuf, String> {
    let lower = name.to_ascii_lowercase();
    let (stem, _) = split_name(&lower);
    let real = |d: PathBuf| std::fs::canonicalize(&d).unwrap_or(d);
    let own = root.join(project);
    let (scope, others): (PathBuf, Vec<PathBuf>) = if own.is_dir() {
        (real(own), Vec::new())
    } else {
        (
            real(root.to_path_buf()),
            projects
                .iter()
                .filter(|p| **p != project)
                .map(|p| root.join(p))
                .filter(|d| d.is_dir())
                .map(real)
                .collect(),
        )
    };
    let in_scope = |n: &str| -> Vec<&PathBuf> {
        index
            .get(n)
            .map(|v| {
                v.iter()
                    .filter(|p| p.starts_with(&scope) && !others.iter().any(|o| p.starts_with(o)))
                    .collect()
            })
            .unwrap_or_default()
    };
    let exact = in_scope(&lower);
    let found: Vec<&PathBuf> = if exact.is_empty() {
        CONVERTED
            .iter()
            .map(|e| format!("{stem}.{}", e.to_ascii_lowercase()))
            .filter(|n| *n != lower)
            .flat_map(|n| in_scope(&n))
            .collect()
    } else {
        exact
    };
    match found.len() {
        0 => Err(format!("{name}: not found under {}", scope.display())),
        1 => Ok(found[0].clone()),
        k => Err(format!(
            "{name}: {k} files under {} match ({}); keep one, or put each project's files in \
             <data_dir>/<project>/",
            scope.display(),
            found
                .iter()
                .map(|p| p.display().to_string())
                .collect::<Vec<_>>()
                .join(", ")
        )),
    }
}

/// Resolve a cohort config into a plan. `base` is the directory the config's relative
/// SDRF paths are read from. Returns the plan, or every error found. Every path the plan
/// records is absolute: a relative `base` is made absolute first, so that the plan does not
/// depend on the folder `andes` was started in.
pub fn plan(cfg: &RunConfig, base: &Path) -> Result<Plan, Problems> {
    let base = &std::path::absolute(base).unwrap_or_else(|_| base.to_path_buf());
    let mut problems = Problems::default();
    let Some(cohort) = &cfg.cohort else {
        problems
            .errors
            .push("the config has no `cohort` section".into());
        return Err(problems);
    };
    if cohort.sdrfs.is_empty() {
        problems.errors.push("cohort.sdrfs lists no SDRF".into());
    }
    let template = cohort.run_name.as_deref().unwrap_or(DEFAULT_RUN_NAME);
    if let Err(e) = check_template(template) {
        problems.errors.push(format!("cohort.{e}"));
    }

    let projects = check_projects(cohort, &mut problems);

    let abs = |p: &Path| {
        if p.is_absolute() {
            p.to_path_buf()
        } else {
            base.join(p)
        }
    };
    let data_dir = cohort.data_dir.as_deref().map(abs);
    let index = match &data_dir {
        Some(d) => match index_files(d) {
            Ok(i) => Some(i),
            Err(e) => {
                problems.errors.push(e);
                None
            }
        },
        None => None,
    };
    let cohort_name = cohort.name.clone().unwrap_or_else(|| "cohort".into());
    let output_dir = cohort
        .output_dir
        .as_deref()
        .map(abs)
        .unwrap_or_else(|| base.join(&cohort_name));

    let parts = read_parts(cohort, base, &mut problems);
    if cfg.search.dia == Some(true) {
        for s in cohort
            .sdrfs
            .iter()
            .filter(|s| !cohort.exclude.contains(&s.project))
        {
            problems.errors.push(dia_error(&s.project, "the config sets search.dia"));
        }
    }

    let mut runs: Vec<PlannedRun> = Vec::new();
    let mut keys: Vec<(Kind, String)> = Vec::new();
    let mut names: BTreeMap<String, String> = BTreeMap::new();
    let mut owner: BTreeMap<PathBuf, String> = BTreeMap::new();
    let mut class_errors: Vec<String> = Vec::new();
    for part in &parts {
        let found = cohort.overrides.iter().find(|o| o.project == part.project);
        let ov = found.map(|o| &o.search);
        let class_over = found.and_then(|o| o.class);
        if part.settings.acquisition == Some(Acquisition::Dia) {
            let not_dia = |q: &Part| q.settings.acquisition != Some(Acquisition::Dia);
            let mixed = parts.iter().any(|q| q.sdrf == part.sdrf && not_dia(q));
            let why = if mixed {
                format!("{} has {} DIA rows", part.sdrf.display(), part.settings.rows)
            } else {
                format!("{} is DIA", part.sdrf.display())
            };
            problems.errors.push(dia_error(&part.project, &why));
            continue;
        }
        let Some(r) = resolve(part, ov, class_over, cfg, &mut problems) else {
            continue;
        };
        if let Some(e) = &r.class_error {
            if !class_errors.contains(e) {
                class_errors.push(e.clone());
            }
        }
        let key = r.group_key();
        let group = match keys.iter().find(|(k, _)| *k == key) {
            Some((_, g)) => g.clone(),
            None => {
                let g = key.name().to_string();
                keys.push((key, g.clone()));
                g
            }
        };
        let args = r.args();
        let files = part_files(part, &data_dir, &index, &projects, &mut problems);
        for file in &files {
            let run = run_name(template, &part.project, file);
            if !valid_run_name(&run) {
                problems.errors.push(format!(
                    "{}: run name `{run}` is not a single file name; use a project and a file \
                     name without a path separator, `:` or control character",
                    part.project
                ));
                continue;
            }
            let id = std::fs::canonicalize(file).unwrap_or_else(|_| file.clone());
            if let Some(first) = owner.get(&id) {
                problems.errors.push(format!(
                    "{} is the spectrum file of both {first} and {run}; give each project its own \
                     copy (<data_dir>/<project>/) or list the file in one SDRF",
                    file.display()
                ));
            } else {
                owner.insert(id, run.clone());
            }
            if let Some(first) = names.get(&run) {
                let whose = if *first == part.project {
                    format!("of project {first}")
                } else {
                    format!("of projects {first} and {}", part.project)
                };
                problems.errors.push(format!(
                    "run name {run} is given to two spectrum files {whose} (the second from {}); \
                     make cohort.run_name include {{project}} or rename the files",
                    part.sdrf.display()
                ));
            } else {
                names.insert(run.clone(), part.project.clone());
            }
            let fname = file
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_default();
            let (_, ext) = split_name(&fname);
            runs.push(PlannedRun {
                stage_as: format!("{run}{ext}"),
                dir: Path::new("runs").join(&run),
                run,
                project: part.project.clone(),
                sdrf: part.sdrf.clone(),
                file: file.clone(),
                kind: r.kind.clone(),
                group: group.clone(),
                args: args.clone(),
                mods: r.mods.clone(),
                class: r.class,
            });
        }
    }

    let fdr = cohort.fdr.unwrap_or_default();
    let candidate_fdr = cohort.candidate_fdr.unwrap_or(DEFAULT_CANDIDATE_FDR);
    if !(candidate_fdr > 0.0 && candidate_fdr <= 1.0) {
        problems.errors.push(format!(
            "cohort.candidate_fdr {candidate_fdr} must be above 0 and at most 1"
        ));
    }
    check_lfq_tol(&keys, cfg, &mut problems);
    problems.errors.extend(units::check_kits(&runs, fdr));
    if fdr == FdrMode::Dataset {
        problems.errors.extend(class_errors);
        check_dataset_groups(&keys, &runs, &mut problems);
        check_project_classes(&runs, &mut problems);
        check_candidate_pool(cfg, candidate_fdr, &mut problems);
        check_dataset_strategy(cfg, base, &mut problems);
    }
    if !problems.errors.is_empty() {
        return Err(problems);
    }
    let groups = plan_groups(&keys, &runs, fdr);
    let index_cache = cohort.index_cache_dir.as_deref().map(abs).or_else(|| {
        cfg.search
            .index_cache_dir
            .is_none()
            .then(|| PathBuf::from("index"))
    });
    for r in &mut runs {
        plan_flags(r, cfg, index_cache.as_deref());
    }
    let mut plan = Plan {
        cohort: cohort_name,
        output_dir,
        config: PathBuf::new(),
        runs,
        groups,
        units: Vec::new(),
        warnings: problems.warnings,
        fdr,
        candidate_fdr,
    };
    match units::units(&plan) {
        Ok(u) => {
            plan.units = u;
            let left_out = units::left_out_mods(&plan);
            plan.warnings.extend(left_out);
        }
        Err(e) => {
            return Err(Problems {
                errors: vec![e],
                warnings: plan.warnings,
            })
        }
    }
    Ok(plan)
}

fn check_lfq_tol(keys: &[(Kind, String)], cfg: &RunConfig, problems: &mut Problems) {
    let Some(tol) = &cfg.quant.lfq_tol else {
        return;
    };
    if !keys.iter().any(|(k, _)| *k == Kind::Lfq) {
        return;
    }
    let checked =
        crate::parse_precursor_tol(tol).and_then(|t| crate::quant::evidence_params(Some(t)));
    if let Err(e) = checked {
        problems.errors.push(format!("quant.lfq_tol `{tol}`: {e}"));
    }
}

fn check_candidate_pool(cfg: &RunConfig, candidate_fdr: f64, problems: &mut Problems) {
    if let Some(psm_fdr) = cfg.rescoring.psm_fdr.filter(|q| *q > candidate_fdr) {
        problems.errors.push(format!(
            "rescoring.psm_fdr {psm_fdr} is above cohort.candidate_fdr {candidate_fdr}, and the \
             cohort FDR keeps no PSM above that; raise candidate_fdr or lower psm_fdr"
        ));
    }
}

fn check_dataset_strategy(cfg: &RunConfig, base: &Path, problems: &mut Problems) {
    let Some(value) = &cfg.strategy else {
        return;
    };
    match crate::config::strategy_of(value.clone(), base) {
        Ok(s) if s.chemistry().is_some() => problems.errors.push(
            "the chemistry stage of `strategy` finds further modifications, and cohort.fdr: \
             dataset only splits peptide masses into the modifications of the plan; leave the \
             stage out, or set cohort.fdr: pooled"
                .into(),
        ),
        Ok(_) => {}
        Err(e) => problems.errors.push(e),
    }
}

/// The checks of `fdr: dataset`: every group is TMT and has a proteome (global) project,
/// whose evidence gives the protein groups.
fn check_dataset_groups(keys: &[(Kind, String)], runs: &[PlannedRun], problems: &mut Problems) {
    for (kind, name) in keys {
        if *kind != Kind::Tmt {
            problems.errors.push(format!(
                "group {name}: cohort.fdr: dataset supports TMT groups only, not {}; remove \
                 the key or exclude the group's projects",
                kind.name()
            ));
            continue;
        }
        let global = runs
            .iter()
            .any(|r| &r.group == name && r.class == class::FractionClass::Global);
        if !global {
            problems.errors.push(format!(
                "group {name}: dataset FDR needs at least one proteome (global) project for \
                 protein groups"
            ));
        }
    }
}

/// The check of `fdr: dataset` that the runs of a project in a group share one fraction class,
/// since the project's rescored PSM files are split by that class.
fn check_project_classes(runs: &[PlannedRun], problems: &mut Problems) {
    let mut classes: BTreeMap<(&str, &str), Vec<class::FractionClass>> = BTreeMap::new();
    for r in runs {
        let c = classes.entry((r.group.as_str(), r.project.as_str())).or_default();
        if !c.contains(&r.class) {
            c.push(r.class);
        }
    }
    for ((group, project), c) in classes {
        if c.len() > 1 {
            let names: Vec<&str> = c.iter().map(|c| c.name()).collect();
            problems.errors.push(format!(
                "{project}: its runs in group {group} have the fraction classes {}; dataset FDR \
                 needs one class per project: split the SDRF into one project per class",
                names.join(" and ")
            ));
        }
    }
}

/// The error for a project with DIA data, which andes cohorts do not search.
fn dia_error(project: &str, why: &str) -> String {
    format!(
        "{project}: {why} (data-independent acquisition); andes cohorts search DDA data, analyse \
         DIA projects with quantmsdiann or exclude {project}"
    )
}

/// The projects `cohort.sdrfs` lists, in order; duplicate projects, and `exclude` or `overrides`
/// entries naming an unlisted project, are recorded in `problems`.
fn check_projects<'a>(cohort: &'a CohortCfg, problems: &mut Problems) -> Vec<&'a str> {
    let mut projects: Vec<&str> = Vec::new();
    for s in &cohort.sdrfs {
        if projects.contains(&s.project.as_str()) {
            problems.errors.push(format!(
                "cohort.sdrfs: project {} is listed twice",
                s.project
            ));
        }
        if !valid_run_name(&s.project) {
            problems.errors.push(format!(
                "cohort.sdrfs: project `{}` is not a single file name; its runs and files are \
                 named after it, so use a name without a path separator, `:` or control character",
                s.project
            ));
        }
        projects.push(&s.project);
    }
    for p in &cohort.exclude {
        if !projects.contains(&p.as_str()) {
            problems
                .errors
                .push(format!("cohort.exclude: {p} is not in cohort.sdrfs"));
        }
    }
    let mut overridden: Vec<&str> = Vec::new();
    for o in &cohort.overrides {
        if !projects.contains(&o.project.as_str()) {
            problems.errors.push(format!(
                "cohort.overrides: {} is not in cohort.sdrfs",
                o.project
            ));
        }
        if overridden.contains(&o.project.as_str()) {
            problems
                .errors
                .push(format!("cohort.overrides: {} has two entries", o.project));
        }
        overridden.push(&o.project);
        check_override(&o.project, &o.search, problems);
    }
    projects
}

/// Each listed SDRF that is not excluded, split into its settings groups; unreadable or
/// unparsable SDRFs are recorded in `problems`.
fn read_parts(cohort: &CohortCfg, base: &Path, problems: &mut Problems) -> Vec<Part> {
    let mut parts: Vec<Part> = Vec::new();
    for s in cohort
        .sdrfs
        .iter()
        .filter(|s| !cohort.exclude.contains(&s.project))
    {
        let path = if s.sdrf.is_absolute() {
            s.sdrf.clone()
        } else {
            base.join(&s.sdrf)
        };
        let text = match std::fs::read_to_string(&path) {
            Ok(t) => t,
            Err(e) => {
                problems.errors.push(format!(
                    "{}: cannot read {}: {e}",
                    s.project,
                    path.display()
                ));
                continue;
            }
        };
        let dir = path.parent().unwrap_or_else(|| Path::new("."));
        match sdrf::split(&text, dir) {
            Ok(groups) => {
                if groups.len() > 1 {
                    problems.warnings.push(format!(
                        "{}: {} splits into {} settings groups; each is searched with its own \
                         settings",
                        s.project,
                        path.display(),
                        groups.len()
                    ));
                }
                for settings in groups {
                    parts.push(Part {
                        project: s.project.clone(),
                        sdrf: path.clone(),
                        settings,
                    });
                }
            }
            Err(e) => problems
                .errors
                .push(format!("{}: {}: {e}", s.project, path.display())),
        }
    }
    parts
}

/// The spectrum files of one part: found under `data_dir` through `index`, or next to the
/// SDRF when `data_dir` is unset. Missing, empty and unreadable files are recorded in `problems`.
fn part_files(
    part: &Part,
    data_dir: &Option<PathBuf>,
    index: &Option<BTreeMap<String, Vec<PathBuf>>>,
    projects: &[&str],
    problems: &mut Problems,
) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = Vec::new();
    let mut missing: Vec<String> = Vec::new();
    for (k, f) in part.settings.data_files.iter().enumerate() {
        let name = part
            .settings
            .data_names
            .get(k)
            .and_then(|n| Path::new(n).file_name())
            .or_else(|| f.file_name())
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        match (data_dir, index) {
            (Some(root), Some(idx)) => match locate(idx, root, &part.project, projects, &name) {
                Ok(p) => files.push(p),
                Err(e) => missing.push(e),
            },
            (Some(_), None) => {}
            (None, _) => {
                if !f.exists() {
                    missing.push(format!("{name}: not found next to the SDRF"));
                }
                files.push(f.clone());
            }
        }
    }
    if !missing.is_empty() {
        let msg = format!(
            "{}: {} of {} data files in {} are missing: {}",
            part.project,
            missing.len(),
            part.settings.data_files.len(),
            part.sdrf.display(),
            missing.join("; ")
        );
        if data_dir.is_some() {
            problems.errors.push(msg);
        } else {
            problems.warnings.push(format!(
                "{msg}; set cohort.data_dir to the folder that holds them"
            ));
        }
    }
    let empty: Vec<&PathBuf> = files
        .iter()
        .filter(|f| std::fs::metadata(f).is_ok_and(|m| m.is_file() && m.len() == 0))
        .collect();
    if let Some(first) = empty.first() {
        problems.errors.push(format!(
            "{}: {} of {} data files in {} are empty (e.g. {}); an interrupted download? \
             fetch them again",
            part.project,
            empty.len(),
            files.len(),
            part.sdrf.display(),
            first.display()
        ));
    }
    let unread: Vec<&PathBuf> = files.iter().filter(|f| !readable(f)).collect();
    if let Some(first) = unread.first() {
        problems.warnings.push(format!(
            "{}: {} of {} data files in {} are not spectrum files andes reads (e.g. {}); \
             convert or extract each to mzML, Thermo .raw, Bruker .d or MGF with the same \
             stem and plan again",
            part.project,
            unread.len(),
            files.len(),
            part.sdrf.display(),
            first.display()
        ));
    }
    files
}

/// The search flags the plan sets for a run beyond its own settings, written once the run's
/// group is final: `--quant-dir groups/<group>/quant` for label-free runs, the
/// shared `--index-cache-dir` (none when the config file sets `search.index_cache_dir` and the
/// cohort section does not), and `--predict rt,ms2` unless the config file sets
/// `rescoring.predict`.
fn plan_flags(r: &mut PlannedRun, cfg: &RunConfig, index_cache: Option<&Path>) {
    let mut push = |flag: &str, v: String| {
        r.args.push(flag.to_string());
        r.args.push(v);
    };
    if r.kind == Kind::Lfq {
        let quant = Path::new("groups").join(&r.group).join("quant");
        push("--quant-dir", quant.display().to_string());
    }
    if let Some(d) = index_cache {
        push("--index-cache-dir", d.display().to_string());
    }
    if cfg.rescoring.predict.is_none() {
        push("--predict", "rt,ms2".to_string());
    }
}

/// One group per settings key, with its members' runs, projects and rescoring inputs.
fn plan_groups(keys: &[(Kind, String)], runs: &[PlannedRun], fdr: FdrMode) -> Vec<PlannedGroup> {
    keys.iter()
        .map(|(key, name)| {
            let members: Vec<&PlannedRun> = runs.iter().filter(|r| &r.group == name).collect();
            let mut projects: Vec<String> = Vec::new();
            for r in &members {
                if !projects.contains(&r.project) {
                    projects.push(r.project.clone());
                }
            }
            let input = |r: &PlannedRun| match key {
                Kind::Xl => r.dir.join(format!("{}.xl.tsv", r.run)),
                _ => r.dir.join(format!("{}.pin", r.run)),
            };
            PlannedGroup {
                name: name.clone(),
                kind: key.clone(),
                stages: key.stage_names(fdr),
                projects,
                runs: members.iter().map(|r| r.run.clone()).collect(),
                dir: Path::new("groups").join(name),
                inputs: members.iter().map(|r| input(r)).collect(),
            }
        })
        .collect()
}

#[cfg(test)]
#[path = "cohort/tests/cohort.rs"]
mod tests;

#[cfg(test)]
#[path = "cohort/tests/tag.rs"]
mod tag_tests;
