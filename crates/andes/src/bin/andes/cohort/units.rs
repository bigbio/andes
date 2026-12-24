//! The work units of a cohort plan: one search per run and the stages of each group, with
//! the units each one needs, the files it writes (its marker below `.done` among them) and the
//! threads and memory of its first attempt, so a pipeline can schedule the plan unit by unit.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use super::class::FractionClass;
use super::{FdrMode, Kind, Plan, PlannedGroup, PlannedRun};

/// What a unit does.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum UnitKind {
    Search,
    Rescore,
    CohortFdr,
    TmtFinalize,
    Library,
    Extract,
    LfqFinalize,
    Inference,
    XlFdr,
}

/// The threads and memory a unit asks for on its first attempt.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Size {
    pub threads: u32,
    pub memory_gb: u32,
}

/// One step of the plan.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Unit {
    pub id: String,
    pub kind: UnitKind,
    pub group: String,
    pub run: Option<String>,
    pub needs: Vec<String>,
    pub outputs: Vec<PathBuf>,
    pub size: Size,
    /// The project of a per-project unit (rescoring in `dataset` FDR mode).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub project: Option<String>,
    /// The `andes` flags of a group's last stage: the protease its runs share and the union
    /// of their modifications. A pipeline does not read them; the unit runner does.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub args: Vec<String>,
}

impl UnitKind {
    /// The unit kind's name in the plan and in unit ids.
    pub fn name(&self) -> &'static str {
        match self {
            UnitKind::Search => "search",
            UnitKind::Rescore => "rescore",
            UnitKind::CohortFdr => "cohort-fdr",
            UnitKind::TmtFinalize => "tmt-finalize",
            UnitKind::Library => "library",
            UnitKind::Extract => "extract",
            UnitKind::LfqFinalize => "lfq-finalize",
            UnitKind::Inference => "inference",
            UnitKind::XlFdr => "xl-fdr",
        }
    }

    /// The threads and memory of a first attempt; rescoring's memory is [`rescore_memory_gb`].
    fn size(&self) -> Size {
        let (threads, memory_gb) = match self {
            UnitKind::Search => (SEARCH_THREADS, SEARCH_MEMORY_GB),
            UnitKind::Extract => (EXTRACT_THREADS, EXTRACT_MEMORY_GB),
            UnitKind::Rescore => (RESCORE_THREADS, RESCORE_MIN_MEMORY_GB),
            UnitKind::Library
            | UnitKind::CohortFdr
            | UnitKind::TmtFinalize
            | UnitKind::LfqFinalize
            | UnitKind::Inference
            | UnitKind::XlFdr => (GROUP_THREADS, GROUP_MEMORY_GB),
        };
        Size { threads, memory_gb }
    }
}

/// Threads of a search unit.
const SEARCH_THREADS: u32 = 16;
/// Memory of a search unit's first attempt, in GB.
const SEARCH_MEMORY_GB: u32 = 32;
/// Threads of an extract unit (one run's quantities).
const EXTRACT_THREADS: u32 = 8;
/// Memory of an extract unit's first attempt, in GB.
const EXTRACT_MEMORY_GB: u32 = 16;
/// Threads of a group unit other than rescoring: library, finalize, inference, xl-fdr.
const GROUP_THREADS: u32 = 32;
/// Memory of such a group unit's first attempt, in GB.
const GROUP_MEMORY_GB: u32 = 64;
/// Threads of a group's rescoring.
const RESCORE_THREADS: u32 = 32;
/// Memory of a group's rescoring per GB of the group's spectrum files.
const RESCORE_MEMORY_PER_RAW_GB: f64 = 0.25;
/// The least memory a group's rescoring asks for, in GB.
const RESCORE_MIN_MEMORY_GB: u32 = 32;
/// The most memory a group's rescoring asks for, in GB; the pipeline may grow it on retry.
const RESCORE_MAX_MEMORY_GB: u32 = 480;
/// Bytes in a GB of [`Size::memory_gb`] (binary, as schedulers count memory).
const BYTES_PER_GB: f64 = (1u64 << 30) as f64;
/// The folder, below the plan's `output_dir`, of the markers a finished unit writes.
const DONE_DIR: &str = ".done";

/// The id of a run's search unit.
pub fn search_id(run: &str) -> String {
    format!("search:{run}")
}

/// A unit's marker, relative to the plan's `output_dir`: the last file the unit writes. Each
/// part of the id is a folder level (`search:A.r1` is `.done/search/A.r1`), as `:` cannot be
/// part of a file name on Windows.
pub fn marker(id: &str) -> PathBuf {
    id.split(':').fold(PathBuf::from(DONE_DIR), |path, part| path.join(part))
}

/// The units of a plan: each run's search, then each group's stages in order. A unit needs
/// the units of the step before it; an extract unit is per run, and the step after it needs
/// every run's. Each unit's outputs end with its marker (see [`marker`]); a search's begin with
/// the table its group reads. Paths are relative to the plan's `output_dir`. A run and its group
/// that do not name each other are an error.
pub fn units(plan: &Plan) -> Result<Vec<Unit>, String> {
    let mut out: Vec<Unit> = Vec::new();
    for r in &plan.runs {
        let g = plan
            .groups
            .iter()
            .find(|g| g.name == r.group)
            .ok_or_else(|| {
                format!(
                    "run {} names group {}, which the plan lacks",
                    r.run, r.group
                )
            })?;
        let k = g
            .runs
            .iter()
            .position(|x| *x == r.run)
            .ok_or_else(|| format!("group {} does not list its run {}", g.name, r.run))?;
        let mut outputs: Vec<PathBuf> = g.inputs.get(k).cloned().into_iter().collect();
        match r.kind {
            Kind::Lfq | Kind::Label => {
                let quant = g.dir.join("quant");
                for t in ["ms1", "ms2", "quant"] {
                    outputs.push(quant.join(format!("{}.{t}.parquet", r.run)));
                }
            }
            Kind::Tmt => outputs.push(r.dir.join(format!("{}.tmt.parquet", r.run))),
            Kind::Dda | Kind::Xl => {}
        }
        out.push(unit(
            search_id(&r.run),
            UnitKind::Search,
            &g.name,
            Some(&r.run),
            Vec::new(),
            outputs,
        ));
    }
    for g in &plan.groups {
        for r in &g.runs {
            if !plan.runs.iter().any(|x| x.run == *r && x.group == g.name) {
                return Err(format!(
                    "group {} lists run {r}, which the plan lacks",
                    g.name
                ));
            }
        }
        if plan.fdr == FdrMode::Dataset && g.kind == Kind::Tmt {
            dataset_units(plan, g, &mut out)?;
            continue;
        }
        let mut before: Vec<String> = g.runs.iter().map(|r| search_id(r)).collect();
        for kind in g.kind.stages(plan.fdr) {
            let name = kind.name();
            if kind == UnitKind::Extract {
                let mut ids = Vec::new();
                for r in &g.runs {
                    let id = format!("{name}:{}:{r}", g.name);
                    let table = g.dir.join("quant").join(format!("{r}.extract.parquet"));
                    out.push(unit(
                        id.clone(),
                        kind,
                        &g.name,
                        Some(r),
                        before.clone(),
                        vec![table],
                    ));
                    ids.push(id);
                }
                before = ids;
                continue;
            }
            let id = format!("{name}:{}", g.name);
            let mut u = unit(
                id.clone(),
                kind,
                &g.name,
                None,
                before,
                stage_outputs(g, kind),
            );
            match kind {
                UnitKind::Rescore => u.size.memory_gb = rescore_memory_gb(plan, g, None),
                UnitKind::TmtFinalize | UnitKind::LfqFinalize | UnitKind::Inference => {
                    u.args = last_stage_args(plan, g)?;
                }
                _ => {}
            }
            out.push(u);
            before = vec![id];
        }
    }
    let mut seen: BTreeSet<&str> = BTreeSet::new();
    if let Some(u) = out.iter().find(|u| !seen.insert(u.id.as_str())) {
        return Err(format!("two units have the id {}", u.id));
    }
    Ok(out)
}

/// The units of a TMT group in `dataset` FDR mode: one rescoring per project (id
/// `rescore:<group>.<project>`, its marker a file beside pooled mode's), the cohort FDR over
/// every project's rescoring, then one finalize that quantifies every project.
fn dataset_units(plan: &Plan, g: &PlannedGroup, out: &mut Vec<Unit>) -> Result<(), String> {
    let mut rescores = Vec::new();
    for p in &g.projects {
        let runs: Vec<&PlannedRun> = plan
            .runs
            .iter()
            .filter(|r| r.group == g.name && r.project == *p)
            .collect();
        let prefix = project_prefix(g, p);
        let file = |s: &str| PathBuf::from(format!("{}{s}", prefix.display()));
        let id = format!("{}:{}.{p}", UnitKind::Rescore.name(), g.name);
        let mut u = unit(
            id.clone(),
            UnitKind::Rescore,
            &g.name,
            None,
            runs.iter().map(|r| search_id(&r.run)).collect(),
            [".target.psms.txt", ".decoy.psms.txt", ".weights.txt"]
                .iter()
                .map(|s| file(s))
                .collect(),
        );
        u.size.memory_gb = rescore_memory_gb(plan, g, Some(p));
        u.project = Some(p.clone());
        out.push(u);
        rescores.push(id);
    }
    let mut cohort_outputs: Vec<PathBuf> = Vec::new();
    for p in &g.projects {
        for s in COHORT_PSM_SUFFIXES {
            cohort_outputs.push(PathBuf::from(format!("{}{s}", project_prefix(g, p).display())));
        }
    }
    cohort_outputs.push(g.dir.join(format!("{}{COHORT_FDR_SUFFIX}", g.name)));
    let fdr_id = format!("{}:{}", UnitKind::CohortFdr.name(), g.name);
    out.push(unit(
        fdr_id.clone(),
        UnitKind::CohortFdr,
        &g.name,
        None,
        rescores,
        cohort_outputs,
    ));
    let mut finalize_outputs: Vec<PathBuf> = Vec::new();
    for p in &g.projects {
        let dir = g.dir.join(p);
        finalize_outputs.push(dir.join(format!("{p}.tmt.parquet")));
        for f in ["quantms.feature.parquet", "quantms.pg.parquet"] {
            finalize_outputs.push(dir.join("qpx").join(f));
        }
    }
    let mut f = unit(
        format!("{}:{}", UnitKind::TmtFinalize.name(), g.name),
        UnitKind::TmtFinalize,
        &g.name,
        None,
        vec![fdr_id],
        finalize_outputs,
    );
    f.args = evidence_args(plan, g)?;
    out.push(f);
    Ok(())
}

/// Suffixes of a project's cohort PSM files after [`project_prefix`].
pub const COHORT_PSM_SUFFIXES: [&str; 2] = [".cohort.target.psms.txt", ".cohort.decoy.psms.txt"];
/// Suffix of a group's cohort FDR summary after `<group dir>/<group>`.
pub const COHORT_FDR_SUFFIX: &str = ".cohort.fdr.tsv";

/// The path prefix of a project's files in a `dataset` FDR group, relative to the plan's
/// `output_dir`: `groups/<group>/<project>/<project>`.
pub fn project_prefix(g: &PlannedGroup, project: &str) -> PathBuf {
    g.dir.join(project).join(project)
}

/// The flags of a `dataset` FDR group's finalize, which infers the protein groups from its
/// proteome (global) projects: [`last_stage_args`] over those projects' runs. A fixed
/// modification that shares its site with a different fixed modification of another of them
/// (two isobaric labels on K) is moved to the variable list, so one database search allows
/// both.
fn evidence_args(plan: &Plan, g: &PlannedGroup) -> Result<Vec<String>, String> {
    let runs: Vec<&PlannedRun> = plan
        .runs
        .iter()
        .filter(|r| r.group == g.name && r.class == FractionClass::Global)
        .collect();
    let mut args = stage_args_of(&runs, g)?;
    let site = |m: &str| -> String {
        m.rsplit_once(" (")
            .map(|(_, s)| s.trim_end_matches(')').to_string())
            .unwrap_or_default()
    };
    let at = |flag: &str, args: &[String]| args.iter().position(|a| a == flag);
    let Some(fi) = at("--fixed-mods", &args) else {
        return Ok(args);
    };
    let fixed = super::mod_items(&args[fi + 1]);
    let (keep, moved): (Vec<String>, Vec<String>) = fixed.iter().cloned().partition(|m| {
        !fixed.iter().any(|o| o != m && site(o) == site(m))
    });
    if moved.is_empty() {
        return Ok(args);
    }
    args[fi + 1] = keep.join(", ");
    let mut variable: BTreeSet<String> = match at("--variable-mods", &args) {
        Some(vi) => super::mod_items(&args[vi + 1]).into_iter().collect(),
        None => BTreeSet::new(),
    };
    variable.extend(moved);
    let joined = variable.into_iter().collect::<Vec<_>>().join(", ");
    match at("--variable-mods", &args) {
        Some(vi) => args[vi + 1] = joined,
        None => args.extend(["--variable-mods".to_string(), joined]),
    }
    Ok(args)
}

/// A unit with the size of its kind and its marker after `outputs`.
fn unit(
    id: String,
    kind: UnitKind,
    group: &str,
    run: Option<&String>,
    needs: Vec<String>,
    mut outputs: Vec<PathBuf>,
) -> Unit {
    outputs.push(marker(&id));
    Unit {
        id,
        kind,
        group: group.to_string(),
        run: run.cloned(),
        needs,
        outputs,
        size: kind.size(),
        project: None,
        args: Vec::new(),
    }
}

/// The value after `flag` in a run's search flags.
fn flag_value<'a>(r: &'a PlannedRun, flag: &str) -> Option<&'a str> {
    let i = r.args.iter().position(|a| a == flag)?;
    r.args.get(i + 1).map(String::as_str)
}

/// The flags of a group's last stage (finalize or inference): its runs' `--enzyme`, which
/// must be one value since it sets the digestion protein inference reads, and the union of
/// their `--fixed-mods` and of their `--variable-mods` (each value split as the flags read
/// it), each deduplicated and sorted. A modification that is variable in any run is left out
/// of the fixed union: one residue cannot carry it both ways, and the runs that searched it
/// fixed found it on every such residue, which the variable search also allows. A flag no
/// run has is left out (the config sets it). Runs with two enzymes are an error naming each
/// project's.
fn last_stage_args(plan: &Plan, g: &PlannedGroup) -> Result<Vec<String>, String> {
    let runs: Vec<&PlannedRun> = plan.runs.iter().filter(|r| r.group == g.name).collect();
    stage_args_of(&runs, g)
}

/// [`last_stage_args`] over `runs` of group `g`.
fn stage_args_of(runs: &[&PlannedRun], g: &PlannedGroup) -> Result<Vec<String>, String> {
    let enzymes: BTreeSet<Option<&str>> = runs.iter().map(|r| flag_value(r, "--enzyme")).collect();
    let mut args = Vec::new();
    if enzymes.len() > 1 {
        let mut by_project: Vec<(&str, Vec<&str>)> = Vec::new();
        for r in runs {
            let e = flag_value(r, "--enzyme").unwrap_or("the config's");
            match by_project.iter_mut().find(|(p, _)| *p == r.project) {
                Some((_, es)) if !es.contains(&e) => es.push(e),
                Some(_) => {}
                None => by_project.push((&r.project, vec![e])),
            }
        }
        let list: Vec<String> = by_project
            .iter()
            .map(|(p, es)| format!("{p}: {}", es.join(", ")))
            .collect();
        return Err(format!(
            "group {}: its runs must share one enzyme, which sets the digestion of its protein \
             inference, but they use {} ({}); set cohort.overrides search.enzyme or exclude a \
             project",
            g.name,
            enzymes.len(),
            list.join("; ")
        ));
    }
    if let Some(Some(e)) = enzymes.first() {
        args.extend(["--enzyme".to_string(), e.to_string()]);
    }
    let union = |flag: &str| -> Option<BTreeSet<String>> {
        let values: Vec<&str> = runs.iter().filter_map(|r| flag_value(r, flag)).collect();
        (!values.is_empty()).then(|| values.iter().flat_map(|v| super::mod_items(v)).collect())
    };
    let variable = union("--variable-mods");
    let fixed = union("--fixed-mods").map(|f| match &variable {
        Some(v) => f.difference(v).cloned().collect(),
        None => f,
    });
    for (flag, mods) in [("--fixed-mods", fixed), ("--variable-mods", variable)] {
        if let Some(mods) = mods {
            args.push(flag.to_string());
            args.push(mods.into_iter().collect::<Vec<_>>().join(", "));
        }
    }
    Ok(args)
}

/// The files a group stage writes besides its marker; an extract unit's table is added
/// where its run is known.
fn stage_outputs(g: &PlannedGroup, kind: UnitKind) -> Vec<PathBuf> {
    let file = |suffix: &str| g.dir.join(format!("{}{suffix}", g.name));
    match kind {
        UnitKind::Rescore => [".target.psms.txt", ".decoy.psms.txt", ".weights.txt"]
            .iter()
            .map(|s| file(s))
            .collect(),
        UnitKind::TmtFinalize | UnitKind::LfqFinalize => {
            ["quantms.feature.parquet", "quantms.pg.parquet"]
                .iter()
                .map(|f| g.dir.join("qpx").join(f))
                .collect()
        }
        UnitKind::XlFdr => g
            .projects
            .iter()
            .flat_map(|p| {
                [".xl.tsv", ".xl.residue_pairs.tsv", ".xl.ppi.tsv"]
                    .iter()
                    .map(move |s| file(&format!(".{p}{s}")))
            })
            .collect(),
        UnitKind::Library => [
            output::library::LIBRARY_FILE,
            output::library::ALIGNMENT_FILE,
        ]
        .iter()
        .map(|f| g.dir.join("quant").join(f))
        .collect(),
        UnitKind::Inference => vec![file(".pg.parquet")],
        UnitKind::Search | UnitKind::Extract | UnitKind::CohortFdr => Vec::new(),
    }
}

/// The memory of a group's rescoring, or of one project's (`project`):
/// [`RESCORE_MEMORY_PER_RAW_GB`] of its runs' spectrum files, rounded up and kept between
/// [`RESCORE_MIN_MEMORY_GB`] and [`RESCORE_MAX_MEMORY_GB`]. A file that cannot be read at plan
/// time counts as empty.
fn rescore_memory_gb(plan: &Plan, g: &PlannedGroup, project: Option<&String>) -> u32 {
    let bytes: u64 = plan
        .runs
        .iter()
        .filter(|r| r.group == g.name && project.is_none_or(|p| r.project == *p))
        .map(|r| size_on_disk(&r.file))
        .sum();
    let gb = (bytes as f64 * RESCORE_MEMORY_PER_RAW_GB / BYTES_PER_GB).ceil();
    gb.clamp(RESCORE_MIN_MEMORY_GB as f64, RESCORE_MAX_MEMORY_GB as f64) as u32
}

/// The bytes of a file, or of every file below a folder (a Bruker `.d`); 0 when unreadable.
fn size_on_disk(path: &Path) -> u64 {
    let Ok(m) = std::fs::metadata(path) else {
        return 0;
    };
    if !m.is_dir() {
        return m.len();
    }
    std::fs::read_dir(path)
        .map(|entries| {
            entries
                .filter_map(Result::ok)
                .map(|e| size_on_disk(&e.path()))
                .sum()
        })
        .unwrap_or(0)
}

#[cfg(test)]
#[path = "tests/units.rs"]
mod tests;
