//! `andes cohort stage`: run one group unit of a plan (rescore, tmt-finalize, library,
//! extract, lfq-finalize, inference or xl-fdr) as child andes processes, with the flags the
//! plan derives from the group's runs, then write the unit's marker.
//!
//! A unit runs only when every unit it needs has its marker and left its outputs; its own
//! marker is removed before its commands start and written last, so a failed or killed unit
//! leaves none.

use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

use super::command::{database_of, decoys_of, identity, inputs_by_project, link, write_marker};
use super::units::{marker, project_prefix, search_id, Size, Unit, UnitKind};
use super::walk::remove_dependents;
use super::{FdrMode, Plan, PlannedGroup, PlannedRun};
use crate::config::RunConfig;

/// Percent of a rescoring unit's memory given to the engine's `--rescore-memory-gb` cap. The
/// engine overshoots its cap by a share of it: a cap of 120 GB peaked at 137 GB resident
/// (+14 %), so a fixed margin never absorbs the overshoot of a retry with more memory, while
/// three quarters leaves room for it at any size.
const RESCORE_MEMORY_PERCENT: u32 = 75;
/// The most threads the rescoring engine's `--num-threads` accepts.
const RESCORE_MAX_THREADS: u32 = 128;
/// The SDRF column of a project's modification parameters, which the merged SDRF of a
/// group leaves out: a group of one data kind mixes projects with other modifications, and
/// the finalize flags carry the union of them.
const MODIFICATION_COLUMN: &str = "comment[modification parameters]";
/// The SDRF column of the data files, which the merged SDRF names as the runs were staged.
const DATA_FILE_COLUMN: &str = "comment[data file]";
/// The value of a column a project's SDRF does not have.
const NOT_AVAILABLE: &str = "not available";

/// The andes command lines of a group unit, in the order they run, with every path joined to
/// `root`. The database, enzyme and modifications come from the group's runs: the enzyme
/// and modifications from the unit's last-stage `args`, the database from the runs' search
/// flags else the config. The thresholds are the ones the config sets. `plan_file` is the
/// plan's path, which `cohort xl-fdr` reads for each run's project.
pub(crate) fn stage_args(
    plan: &Plan,
    plan_file: &Path,
    unit: &Unit,
    root: &Path,
    cfg: &RunConfig,
) -> Result<Vec<Vec<OsString>>, String> {
    let g = group_of(plan, unit)?;
    let runs = runs_of(plan, g);
    let dir = root.join(&g.dir);
    let file = |suffix: &str| dir.join(format!("{}{suffix}", g.name));
    let base = dir.join(&g.name);
    let (target, decoy) = (file(".target.psms.txt"), file(".decoy.psms.txt"));
    let threads = unit.size.threads.to_string();
    let quant = dir.join("quant");
    let with_proteins = |mut a: Vec<OsString>| -> Result<Vec<OsString>, String> {
        let db = group_database(plan, g, &runs, cfg)?;
        a.extend(["--database".into(), db.into()]);
        a.extend(["--config".into(), plan.config.clone().into()]);
        a.extend(unit.args.iter().map(OsString::from));
        a.extend(["--psms".into(), target.clone().into()]);
        a.extend(["--decoy-psms".into(), decoy.clone().into()]);
        Ok(a)
    };
    let finalize = |quant_dir: PathBuf| -> Result<Vec<OsString>, String> {
        let mut a = with_proteins(vec![
            "quant".into(),
            "finalize".into(),
            "--quant-dir".into(),
            quant_dir.into(),
            "-o".into(),
            base.clone().into(),
        ])?;
        a.extend([
            "--output-parquet".into(),
            dir.join("qpx").into(),
            "--temp-dir".into(),
            dir.join("tmp").into(),
            "--threads".into(),
            threads.clone().into(),
        ]);
        Ok(a)
    };
    let mut lines = match unit.kind {
        UnitKind::Search => {
            return Err(format!(
                "{}: a search unit; run it with `andes cohort search`",
                unit.id
            ))
        }
        UnitKind::Rescore => {
            let inputs = rescore_inputs(plan, g, unit);
            let pin = match pooled_pin(plan, g, unit, root) {
                Some(p) => p,
                None => root.join(
                    inputs
                        .first()
                        .ok_or_else(|| format!("{}: group {} has no runs", unit.id, g.name))?,
                ),
            };
            let (work, out) = match &unit.project {
                Some(p) => (
                    dir.join(p),
                    root.join(project_prefix(g, p)).into_os_string(),
                ),
                None => (dir.clone(), base.clone().into_os_string()),
            };
            let at = |suffix: &str| {
                let mut f = out.clone();
                f.push(suffix);
                f
            };
            let memory = (unit.size.memory_gb * RESCORE_MEMORY_PERCENT / 100).max(1);
            let threads = unit.size.threads.min(RESCORE_MAX_THREADS);
            vec![vec![
                "rescore".into(),
                "--rescore-memory-gb".into(),
                memory.to_string().into(),
                "--temp-dir".into(),
                work.join("tmp").into(),
                "-Y".into(),
                "--num-threads".into(),
                threads.to_string().into(),
                "--results-psms".into(),
                at(".target.psms.txt"),
                "--decoy-results-psms".into(),
                at(".decoy.psms.txt"),
                "--weights".into(),
                at(".weights.txt"),
                pin.into(),
            ]]
        }
        UnitKind::TmtFinalize if plan.fdr == FdrMode::Dataset => {
            let db = group_database(plan, g, &runs, cfg)?;
            let mut a = cohort_line("finalize", plan_file, g, root);
            a.extend(["--database".into(), db.into()]);
            a.extend(["--config".into(), plan.config.clone().into()]);
            a.extend(unit.args.iter().map(OsString::from));
            a.extend(["--threads".into(), threads.clone().into()]);
            vec![a]
        }
        UnitKind::TmtFinalize => {
            let mut a = finalize(dir.join("tmt_tables"))?;
            a.extend(["--sdrf".into(), file(".sdrf.tsv").into()]);
            vec![a]
        }
        UnitKind::Library => {
            let mut a: Vec<OsString> = vec![
                "quant".into(),
                "library".into(),
                "--quant-dir".into(),
                quant.clone().into(),
                "--psms".into(),
                target.clone().into(),
                "--decoy-psms".into(),
                decoy.clone().into(),
                "--threads".into(),
                threads.clone().into(),
                "--runs".into(),
            ];
            a.extend(g.runs.iter().map(OsString::from));
            vec![a]
        }
        UnitKind::Extract => {
            let run = unit
                .run
                .as_ref()
                .ok_or_else(|| format!("{}: an extract unit without its run", unit.id))?;
            vec![vec![
                "quant".into(),
                "extract".into(),
                "--quant-dir".into(),
                quant.clone().into(),
                "--run".into(),
                run.into(),
                "--threads".into(),
                threads.clone().into(),
            ]]
        }
        UnitKind::LfqFinalize => vec![finalize(quant.clone())?],
        UnitKind::Inference => {
            let mut a = with_proteins(vec!["inference".into()])?;
            a.extend(["-o".into(), base.clone().into()]);
            vec![a]
        }
        UnitKind::XlFdr => xl_fdr_lines(plan, plan_file, g, &runs, root, cfg),
        UnitKind::CohortFdr => vec![cohort_line("fdr", plan_file, g, root)],
    };
    for l in &mut lines {
        l.extend(thresholds(unit.kind, cfg));
    }
    Ok(lines)
}

fn thresholds(kind: UnitKind, cfg: &RunConfig) -> Vec<OsString> {
    let (rescoring, quant) = (&cfg.rescoring, &cfg.quant);
    let number = |v: Option<f64>| v.map(|v| v.to_string());
    let psm = ("--psm-fdr", number(rescoring.psm_fdr));
    let pep = ("--pep", number(rescoring.pep));
    let protein = [
        psm.clone(),
        ("--proteoform-fdr", number(rescoring.proteoform_fdr)),
        ("--protein-fdr", number(rescoring.protein_fdr)),
    ];
    let transfers = [
        ("--quant-fdr", number(quant.quant_fdr)),
        ("--quant-transfer-fdr", number(quant.quant_transfer_fdr)),
    ];
    let flags: Vec<(&str, Option<String>)> = match kind {
        UnitKind::Search | UnitKind::Rescore | UnitKind::XlFdr => Vec::new(),
        UnitKind::CohortFdr => vec![("--fdr", number(rescoring.psm_fdr))],
        UnitKind::Library => vec![psm, pep, ("--mbr-donor-fdr", number(quant.mbr_donor_fdr))],
        UnitKind::Extract => vec![("--lfq-tol", quant.lfq_tol.clone())],
        UnitKind::LfqFinalize => protein.into_iter().chain(transfers).collect(),
        UnitKind::TmtFinalize => protein.into_iter().chain([pep]).collect(),
        UnitKind::Inference => protein.into(),
    };
    flags
        .into_iter()
        .filter_map(|(flag, v)| Some([OsString::from(flag), v?.into()]))
        .flatten()
        .collect()
}

pub(super) fn fingerprint(
    plan: &Plan,
    unit: &Unit,
    root: &Path,
    cfg: &RunConfig,
) -> Result<String, String> {
    let g = group_of(plan, unit)?;
    let mut sized = unit.clone();
    sized.size = Size {
        threads: 1,
        memory_gb: 1,
    };
    let lines = stage_args(plan, Path::new("plan.json"), &sized, Path::new(""), cfg)?;
    let mut out: Vec<String> = lines
        .iter()
        .map(|l| {
            let words: Vec<String> = l.iter().map(|w| real_path(Path::new(w))).collect();
            format!("args\t{}", words.join("\u{1f}"))
        })
        .collect();
    for file in files_needed(plan, unit) {
        let state = file_state(&root.join(file))?;
        out.push(format!("need\t{}\t{state}", file.display()));
    }
    match unit.kind {
        UnitKind::CohortFdr => {
            out.push(format!("candidate_fdr\t{}", plan.candidate_fdr));
            out.extend(runs_of(plan, g).iter().map(|r| {
                let (fixed, variable) = (r.mods.fixed.join(", "), r.mods.variable.join(", "));
                let class = r.class.name();
                format!(
                    "run\t{}\t{}\t{class}\t{fixed}\t{variable}",
                    r.run, r.project
                )
            }));
        }
        UnitKind::TmtFinalize => {
            let runs = runs_of(plan, g);
            let of_project = |p: &String| runs.iter().find(|r| r.project == *p);
            for sdrf in g.projects.iter().filter_map(of_project).map(|r| &r.sdrf) {
                out.push(format!("sdrf\t{}\t{}", real_path(sdrf), file_state(sdrf)?));
            }
        }
        _ => {}
    }
    Ok(out.join("\n"))
}

fn files_needed<'a>(plan: &'a Plan, unit: &'a Unit) -> impl Iterator<Item = &'a PathBuf> {
    let needed = plan
        .units
        .iter()
        .filter(move |u| unit.needs.contains(&u.id));
    needed.flat_map(|u| {
        let read = match u.kind {
            UnitKind::Search => 1,
            _ => u.outputs.len().saturating_sub(1),
        };
        u.outputs.iter().take(read)
    })
}

fn real_path(word: &Path) -> String {
    let real = if word.is_absolute() {
        std::fs::canonicalize(word).ok()
    } else {
        None
    };
    real.as_deref().unwrap_or(word).display().to_string()
}

fn file_state(file: &Path) -> Result<String, String> {
    let meta =
        std::fs::metadata(file).map_err(|e| format!("cannot read {}: {e}", file.display()))?;
    let (len, mtime) = identity(&meta);
    Ok(format!("{len}\t{mtime}"))
}

/// `andes cohort <sub> --plan <plan_file> --group <group> --root <root>`.
fn cohort_line(sub: &str, plan_file: &Path, g: &PlannedGroup, root: &Path) -> Vec<OsString> {
    vec![
        "cohort".into(),
        sub.into(),
        "--plan".into(),
        plan_file.into(),
        "--group".into(),
        g.name.clone().into(),
        "--root".into(),
        root.into(),
    ]
}

/// The PINs a rescoring unit reads: its project's, for a unit of one project, else the
/// group's.
fn rescore_inputs(plan: &Plan, g: &PlannedGroup, unit: &Unit) -> Vec<PathBuf> {
    match &unit.project {
        Some(p) => inputs_by_project(plan, &g.inputs)
            .into_iter()
            .filter(|(q, _)| q == p)
            .flat_map(|(_, pins)| pins)
            .collect(),
        None => g.inputs.clone(),
    }
}

/// One `andes cohort xl-fdr` per project of an xl group, over its runs' CSM tables, written
/// to `<group>.<project>.xl.*`; with the database and decoys of the project's searches when
/// they name one, as `andes cohort run` does.
fn xl_fdr_lines(
    plan: &Plan,
    plan_file: &Path,
    g: &PlannedGroup,
    runs: &[&PlannedRun],
    root: &Path,
    cfg: &RunConfig,
) -> Vec<Vec<OsString>> {
    let dir = root.join(&g.dir);
    inputs_by_project(plan, &g.inputs)
        .into_iter()
        .map(|(project, tables)| {
            let mut a: Vec<OsString> = vec!["cohort".into(), "xl-fdr".into()];
            a.extend(tables.iter().map(|t| root.join(t).into_os_string()));
            a.extend([
                "-o".into(),
                dir.join(format!("{}.{project}", g.name)).into(),
                "--plan".into(),
                plan_file.into(),
            ]);
            let run = runs.iter().find(|r| r.project == project);
            if let Some((r, db)) = run.and_then(|r| Some((r, database_of(r, cfg, &plan.config)?))) {
                let decoys = decoys_of(r, cfg);
                a.extend(["--database".into(), db.into()]);
                a.extend(["--decoy-prefix".into(), decoys.prefix.into()]);
                if let Some(s) = decoys.suffix {
                    a.extend(["--decoy-suffix".into(), s.into()]);
                }
            }
            a
        })
        .collect()
}

/// Run a group unit with the current executable and write its marker.
pub(crate) fn run_stage(
    plan: &Plan,
    plan_file: &Path,
    unit: &Unit,
    root: &Path,
) -> Result<(), Box<dyn Error>> {
    run_with(&std::env::current_exe()?, plan, plan_file, unit, root)
}

/// [`run_stage`] with the program that runs the commands, so that tests can stub it. The
/// unit's marker, and those of the units that need it, are removed once the unit is found
/// ready; its own is written after every command succeeded and holds the [`fingerprint`]
/// taken before they started.
pub(super) fn run_with(
    exe: &Path,
    plan: &Plan,
    plan_file: &Path,
    unit: &Unit,
    root: &Path,
) -> Result<(), Box<dyn Error>> {
    check_ready(plan, unit, root)?;
    let cfg = RunConfig::load(&plan.config)?;
    let print = fingerprint(plan, unit, root, &cfg)?;
    let lines = stage_args(plan, plan_file, unit, root, &cfg)?;
    let done = root.join(marker(&unit.id));
    match std::fs::remove_file(&done) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            return Err(format!("cannot remove {}: {e}", done.display()).into())
        }
        _ => {}
    }
    remove_dependents(plan, root, &unit.id)?;
    let g = group_of(plan, unit)?;
    let dir = root.join(&g.dir);
    let mut dirs = vec![dir.join("tmp"), dir.join("logs")];
    if let Some(p) = &unit.project {
        dirs.push(dir.join(p).join("tmp"));
    }
    for d in dirs {
        std::fs::create_dir_all(&d).map_err(|e| format!("cannot create {}: {e}", d.display()))?;
    }
    let start = std::time::Instant::now();
    log::debug!(target: "cohort", "stage {}", unit.id);
    let pooled = match unit.kind {
        UnitKind::Rescore => pooled_pin(plan, g, unit, root),
        _ => None,
    };
    let log_path = dir.join("logs").join(format!("{}.log", unit.id));
    let result = prepare(plan, unit, g, root, pooled.as_deref())
        .map_err(|e| -> Box<dyn Error> { e.into() })
        .and_then(|()| run_lines(exe, &plan.config, unit, &lines, &log_path));
    if let Some(p) = &pooled {
        match std::fs::remove_file(p) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                log::warn!(target: "cohort", "cannot remove {}: {e}", p.display())
            }
            _ => {}
        }
    }
    result?;
    write_marker(&done, &print)?;
    log::info!(
        target: "cohort",
        "stage {} done in {:.0} s",
        unit.id,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

/// The files a unit's commands read that the unit writes itself: the pooled PIN of a
/// rescoring over several runs, and a TMT group's merged SDRF and table folder.
fn prepare(
    plan: &Plan,
    unit: &Unit,
    g: &PlannedGroup,
    root: &Path,
    pooled: Option<&Path>,
) -> Result<(), String> {
    match unit.kind {
        UnitKind::Rescore => match pooled {
            Some(out) => {
                let pins: Vec<PathBuf> = rescore_inputs(plan, g, unit)
                    .iter()
                    .map(|p| root.join(p))
                    .collect();
                concat_pins(&pins, out)
            }
            None => Ok(()),
        },
        UnitKind::TmtFinalize if plan.fdr == FdrMode::Dataset => {
            for p in &g.projects {
                let runs: Vec<&PlannedRun> = runs_of(plan, g)
                    .into_iter()
                    .filter(|r| r.project == *p)
                    .collect();
                tmt_inputs(&runs, &root.join(&g.dir).join(p), p, root)?;
            }
            Ok(())
        }
        UnitKind::TmtFinalize => tmt_inputs(&runs_of(plan, g), &root.join(&g.dir), &g.name, root),
        _ => Ok(()),
    }
}

/// Run each command line with `exe` in the config's folder, its output appended to
/// `log_path`; the first that fails stops the unit.
fn run_lines(
    exe: &Path,
    config: &Path,
    unit: &Unit,
    lines: &[Vec<OsString>],
    log_path: &Path,
) -> Result<(), Box<dyn Error>> {
    let log = std::fs::File::create(log_path)
        .map_err(|e| format!("cannot write {}: {e}", log_path.display()))?;
    for l in lines {
        let status = std::process::Command::new(exe)
            .current_dir(config.parent().unwrap_or(config))
            .args(l)
            .stdout(log.try_clone()?)
            .stderr(log.try_clone()?)
            .status()
            .map_err(|e| format!("{}: cannot start {}: {e}", unit.id, exe.display()))?;
        if !status.success() {
            return Err(format!(
                "{}: `andes {}` failed ({status}); see {}",
                unit.id,
                command_name(l),
                log_path.display()
            )
            .into());
        }
    }
    Ok(())
}

/// The subcommand of a command line: `rescore`, `inference`, `quant finalize`, ...
fn command_name(line: &[OsString]) -> String {
    let words: Vec<String> = line
        .iter()
        .take(2)
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    match words.first().map(String::as_str) {
        Some("quant") | Some("cohort") => words.join(" "),
        _ => words.into_iter().next().unwrap_or_default(),
    }
}

/// The group a unit belongs to.
fn group_of<'a>(plan: &'a Plan, unit: &Unit) -> Result<&'a PlannedGroup, String> {
    plan.groups
        .iter()
        .find(|g| g.name == unit.group)
        .ok_or_else(|| format!("{}: the plan has no group {}", unit.id, unit.group))
}

/// The runs of a group, in plan order.
fn runs_of<'a>(plan: &'a Plan, g: &PlannedGroup) -> Vec<&'a PlannedRun> {
    plan.runs.iter().filter(|r| r.group == g.name).collect()
}

/// The one database a group's runs search: protein inference and finalize read one.
fn group_database(
    plan: &Plan,
    g: &PlannedGroup,
    runs: &[&PlannedRun],
    cfg: &RunConfig,
) -> Result<PathBuf, String> {
    let mut dbs: BTreeSet<PathBuf> = BTreeSet::new();
    for r in runs {
        let db = database_of(r, cfg, &plan.config).ok_or_else(|| {
            format!(
                "group {}: run {} names no database; set io.database in {}",
                g.name,
                r.run,
                plan.config.display()
            )
        })?;
        dbs.insert(db);
    }
    if dbs.len() > 1 {
        let list: Vec<String> = dbs.iter().map(|d| d.display().to_string()).collect();
        return Err(format!(
            "group {}: its runs search {} databases ({}); its protein inference reads one",
            g.name,
            dbs.len(),
            list.join(", ")
        ));
    }
    dbs.into_iter()
        .next()
        .ok_or_else(|| format!("group {} has no runs", g.name))
}

/// The PIN a rescoring over several runs reads: their PINs, one header, in the group folder,
/// or for a unit of one project in that project's folder.
fn pooled_pin(plan: &Plan, g: &PlannedGroup, unit: &Unit, root: &Path) -> Option<PathBuf> {
    (rescore_inputs(plan, g, unit).len() > 1).then(|| match &unit.project {
        Some(p) => root.join(&g.dir).join(p).join(format!("{p}.pin.tmp")),
        None => root.join(&g.dir).join(format!("{}.pin.tmp", g.name)),
    })
}

/// Whether a unit can run: its group's runs are the plan's, a first stage needs the search of
/// every run of the group, and every unit it needs has its marker and left its outputs, each
/// one non-empty. The error names the unfinished units (with their runs) or the missing
/// file.
fn check_ready(plan: &Plan, unit: &Unit, root: &Path) -> Result<(), String> {
    let g = group_of(plan, unit)?;
    let planned: Vec<&str> = runs_of(plan, g).iter().map(|r| r.run.as_str()).collect();
    let listed: BTreeSet<&str> = g.runs.iter().map(String::as_str).collect();
    if planned.len() != g.runs.len() || planned.iter().any(|r| !listed.contains(r)) {
        return Err(format!(
            "{}: group {} lists {} runs, the plan puts {} in it; write the plan again",
            unit.id,
            g.name,
            g.runs.len(),
            planned.len()
        ));
    }
    if unit.needs.iter().any(|n| n.starts_with("search:")) {
        let of_unit: Vec<&str> = runs_of(plan, g)
            .iter()
            .filter(|r| unit.project.as_ref().is_none_or(|p| r.project == *p))
            .map(|r| r.run.as_str())
            .collect();
        let lacking: Vec<&str> = of_unit
            .iter()
            .filter(|r| !unit.needs.contains(&search_id(r)))
            .copied()
            .collect();
        if !lacking.is_empty() {
            return Err(format!(
                "{}: does not need the search of {}, a run of group {}; write the plan again",
                unit.id,
                lacking.join(", "),
                g.name
            ));
        }
    }
    let unfinished: Vec<&str> = unit
        .needs
        .iter()
        .filter(|n| !root.join(marker(n)).is_file())
        .map(String::as_str)
        .collect();
    if !unfinished.is_empty() {
        return Err(format!(
            "{}: {} of the {} units it needs have not finished: {} (no marker in {}); run \
             them first",
            unit.id,
            unfinished.len(),
            unit.needs.len(),
            unfinished.join(", "),
            root.join(".done").display()
        ));
    }
    for n in &unit.needs {
        let need = plan
            .units
            .iter()
            .find(|u| u.id == *n)
            .ok_or_else(|| format!("{}: needs {n}, which the plan lacks", unit.id))?;
        let mark = marker(n);
        for o in need.outputs.iter().filter(|o| **o != mark) {
            let p = root.join(o);
            if std::fs::metadata(&p).map_or(0, |m| m.len()) == 0 {
                return Err(format!(
                    "{}: {n} has finished, but its output {} is missing or empty; run {n} again",
                    unit.id,
                    p.display()
                ));
            }
        }
    }
    Ok(())
}

struct ProjectSdrf {
    project: String,
    path: PathBuf,
    text: String,
}

/// The TMT finalize inputs of the runs `runs` in `dir`: `<name>.sdrf.tsv`, the merge of their
/// projects' SDRFs ([`merge_sdrfs`]), and `tmt_tables/`, a link to
/// each run's `<run>.tmt.parquet` and nothing else. A pooled group passes all its runs, its
/// folder and its name; a `dataset` FDR group one project's runs, its folder and its name.
fn tmt_inputs(runs: &[&PlannedRun], dir: &Path, name: &str, root: &Path) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    let runs = runs.to_vec();
    let mut inputs: Vec<ProjectSdrf> = Vec::new();
    for r in &runs {
        if inputs
            .iter()
            .any(|i| i.project == r.project && i.path == r.sdrf)
        {
            continue;
        }
        let text = std::fs::read_to_string(&r.sdrf)
            .map_err(|e| format!("cannot read {}: {e}", r.sdrf.display()))?;
        inputs.push(ProjectSdrf {
            project: r.project.clone(),
            path: r.sdrf.clone(),
            text,
        });
    }
    let merged = merge_sdrfs(&inputs, &runs)?;
    let out = dir.join(format!("{name}.sdrf.tsv"));
    let tmp = dir.join(format!("{name}.sdrf.tsv.tmp"));
    std::fs::write(&tmp, merged).map_err(|e| format!("cannot write {}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, &out).map_err(|e| format!("cannot write {}: {e}", out.display()))?;
    let tables = dir.join("tmt_tables");
    std::fs::create_dir_all(&tables)
        .map_err(|e| format!("cannot create {}: {e}", tables.display()))?;
    let mut names: BTreeSet<OsString> = BTreeSet::new();
    for r in &runs {
        let name = format!("{}.tmt.parquet", r.run);
        let src = root.join(&r.dir).join(&name);
        if !src.is_file() {
            return Err(format!(
                "run {}: no TMT table {}; search the run again",
                r.run,
                src.display()
            ));
        }
        let at = tables.join(&name);
        link(&src, &at).map_err(|e| format!("cannot link {}: {e}", at.display()))?;
        names.insert(name.into());
    }
    let entries =
        std::fs::read_dir(&tables).map_err(|e| format!("cannot read {}: {e}", tables.display()))?;
    for e in entries {
        let e = e.map_err(|e| format!("cannot read {}: {e}", tables.display()))?;
        if !names.contains(&e.file_name()) {
            std::fs::remove_file(e.path())
                .map_err(|x| format!("cannot remove {}: {x}", e.path().display()))?;
        }
    }
    Ok(())
}

/// The SDRF of a TMT group: the projects' SDRFs `inputs` as one table. A column is keyed by
/// its name (case and spacing ignored) and its occurrence among the columns of
/// that name, so repeated columns stay distinct; the columns are in the order first seen and
/// every `comment[modification parameters]` column is left out (the projects of one group may
/// carry other modifications). The last column, `comment[cohort project]`, names each row's
/// project, so that two projects that measured the same labelled samples (a proteome and its
/// phosphoproteome) are two plexes. A row keeps its cells, `not available` where its SDRF
/// lacks the column, and every row is kept in input order, empty channels included. A data
/// file of one of `runs` (its project, its SDRF and its file's stem) is named as the run was
/// staged, which is how the TMT tables name their runs.
fn merge_sdrfs(inputs: &[ProjectSdrf], runs: &[&PlannedRun]) -> Result<String, String> {
    let key_of = |header: &str| -> Vec<(String, usize)> {
        let mut seen: BTreeMap<String, usize> = BTreeMap::new();
        header
            .split('\t')
            .map(|h| {
                let name = crate::sdrf::norm_header(h);
                let n = seen.entry(name.clone()).or_insert(0);
                *n += 1;
                (name, *n - 1)
            })
            .collect()
    };
    let mut columns: Vec<(String, usize)> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for i in inputs {
        let header = i
            .text
            .lines()
            .next()
            .ok_or_else(|| format!("{}: an empty SDRF", i.path.display()))?;
        for (key, name) in key_of(header).into_iter().zip(header.split('\t')) {
            if key.0 != MODIFICATION_COLUMN && !columns.contains(&key) {
                columns.push(key);
                names.push(name.trim().to_string());
            }
        }
    }
    names.push(crate::sdrf::COHORT_PROJECT.to_string());
    let mut out = names.join("\t");
    out.push('\n');
    for ProjectSdrf {
        project,
        path,
        text,
    } in inputs
    {
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let keys = key_of(lines.next().unwrap_or_default());
        let at: Vec<Option<usize>> = keys
            .iter()
            .map(|k| columns.iter().position(|c| c == k))
            .collect();
        let data = keys
            .iter()
            .position(|k| k.0 == DATA_FILE_COLUMN && k.1 == 0)
            .ok_or_else(|| format!("{}: no `{DATA_FILE_COLUMN}` column", path.display()))?;
        let staged: BTreeMap<String, &str> = runs
            .iter()
            .filter(|r| r.project == *project && r.sdrf == *path)
            .filter_map(|r| {
                let name = r.file.file_name()?.to_string_lossy();
                Some((crate::sdrf::run_name(&name), r.stage_as.as_str()))
            })
            .collect();
        for (n, line) in lines.enumerate() {
            let cells: Vec<&str> = line.split('\t').collect();
            if cells.len() != keys.len() {
                return Err(format!(
                    "{}: row {} has {} fields, the header {}",
                    path.display(),
                    n + 2,
                    cells.len(),
                    keys.len()
                ));
            }
            let mut row = vec![NOT_AVAILABLE; columns.len()];
            for (k, cell) in cells.iter().enumerate() {
                if let Some(i) = at[k] {
                    row[i] = *cell;
                }
            }
            if let (Some(i), Some(s)) = (
                at[data],
                staged.get(&crate::sdrf::run_name(cells[data].trim())),
            ) {
                row[i] = *s;
            }
            row.push(project);
            out.push_str(&row.join("\t"));
            out.push('\n');
        }
    }
    Ok(out)
}

/// Write the PINs `pins` as one PIN `out`: the first one's header, then every PIN's rows in
/// order. A PIN whose header is not the first one's is an error naming it; a
/// `DefaultDirection` line is kept from the first PIN only.
fn concat_pins(pins: &[PathBuf], out: &Path) -> Result<(), String> {
    use std::io::{BufRead, Write};
    let write_err = |e: std::io::Error| format!("cannot write {}: {e}", out.display());
    let file = std::fs::File::create(out).map_err(write_err)?;
    let mut w = std::io::BufWriter::new(file);
    let mut header: Option<(Vec<u8>, &Path)> = None;
    let mut line: Vec<u8> = Vec::new();
    for (k, p) in pins.iter().enumerate() {
        let read_err = |e: std::io::Error| format!("cannot read {}: {e}", p.display());
        let mut r = std::io::BufReader::new(std::fs::File::open(p).map_err(read_err)?);
        line.clear();
        if r.read_until(b'\n', &mut line).map_err(read_err)? == 0 {
            return Err(format!("{}: an empty PIN", p.display()));
        }
        let h = trim_eol(&line).to_vec();
        match &header {
            None => {
                w.write_all(&h).map_err(write_err)?;
                w.write_all(b"\n").map_err(write_err)?;
                header = Some((h, p));
            }
            Some((first, from)) if *first != h => {
                return Err(format!(
                    "{}: its PIN columns are not those of {}; one rescoring reads PINs with the \
                     same columns",
                    p.display(),
                    from.display()
                ))
            }
            Some(_) => {}
        }
        loop {
            line.clear();
            if r.read_until(b'\n', &mut line).map_err(read_err)? == 0 {
                break;
            }
            let l = trim_eol(&line);
            if l.is_empty() || (k > 0 && l.starts_with(b"DefaultDirection")) {
                continue;
            }
            w.write_all(l).map_err(write_err)?;
            w.write_all(b"\n").map_err(write_err)?;
        }
    }
    w.flush().map_err(write_err)
}

/// A line without its `\n` or `\r\n`.
fn trim_eol(line: &[u8]) -> &[u8] {
    let line = line.strip_suffix(b"\n").unwrap_or(line);
    line.strip_suffix(b"\r").unwrap_or(line)
}

#[cfg(test)]
#[path = "tests/stage.rs"]
mod tests;
