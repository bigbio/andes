//! `andes cohort`: plan the analysis of several projects' SDRFs.

use std::error::Error;
use std::path::{Path, PathBuf};

use crate::cli::{
    CohortCommand, CohortPlanArgs, CohortRunArgs, CohortSearchArgs, CohortStageArgs,
    CohortXlFdrArgs,
};
use crate::cohort::units::{Unit, UnitKind};
use crate::cohort::walk::Outcome;
use crate::cohort::{self, Plan};
use crate::config::RunConfig;
use crate::xl::rescoring::{
    class_models, flag_ambiguous, rescore_classes, Rescorable, RescoreRun, PAIR_SOURCE,
    PERCOLATOR_SOURCE,
};
use output::statistics::thousands;

/// `cmd` with the `--config` of `cohort finalize` applied to its protein options, below the
/// flags given in `m`, the matches of the `cohort` subcommand.
pub(crate) fn with_config(
    mut cmd: CohortCommand,
    m: &clap::ArgMatches,
) -> Result<CohortCommand, String> {
    if let (CohortCommand::Finalize(a), Some(f)) = (&mut cmd, m.subcommand_matches("finalize")) {
        crate::config::apply_protein_config(&mut a.proteins, f)?;
    }
    Ok(cmd)
}

pub(crate) fn run(cmd: CohortCommand) -> Result<(), Box<dyn Error>> {
    crate::models::check_builtin_mods()?;
    match cmd {
        CohortCommand::Plan(args) => plan(args),
        CohortCommand::XlFdr(args) => xl_fdr(args),
        CohortCommand::Run(args) => run_cohort(args),
        CohortCommand::Search(args) => search(args),
        CohortCommand::Stage(args) => stage(args),
        CohortCommand::Fdr(args) => {
            let plan = read_plan(&args.plan)?;
            let root = args.root.clone().unwrap_or_else(|| plan.output_dir.clone());
            cohort::fdr::cohort_fdr(&plan, &args.group, &root, args.fdr)?;
            Ok(())
        }
        CohortCommand::Finalize(args) => {
            if let Some(n) = args.threads {
                let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
            }
            let plan = read_plan(&args.plan)?;
            let root = args.root.clone().unwrap_or_else(|| plan.output_dir.clone());
            cohort::finalize::finalize(&plan, &root, &args)?;
            Ok(())
        }
    }
}

/// The cohort's plan, or every problem logged and an error.
fn load_plan(config: &Path) -> Result<Plan, Box<dyn Error>> {
    let cfg = RunConfig::load(config)?;
    let absolute = std::fs::canonicalize(config)
        .map_err(|e| format!("cannot read {}: {e}", config.display()))?;
    let base = absolute.parent().unwrap_or_else(|| Path::new("/"));
    match cohort::plan(&cfg, base) {
        Ok(mut p) => {
            p.config = absolute;
            for w in &p.warnings {
                log::warn!(target: "cohort", "{w}");
            }
            Ok(p)
        }
        Err(problems) => {
            for w in &problems.warnings {
                log::warn!(target: "cohort", "{w}");
            }
            for e in &problems.errors {
                log::error!(target: "cohort", "{e}");
            }
            let n = problems.errors.len();
            Err(format!(
                "{n} error{} in {}; no plan written",
                if n == 1 { "" } else { "s" },
                config.display()
            )
            .into())
        }
    }
}

fn write_plan(plan: &Plan, out: &Path) -> Result<(), Box<dyn Error>> {
    if let Some(dir) = out.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    }
    let json = serde_json::to_string_pretty(plan)?;
    std::fs::write(out, json + "\n").map_err(|e| format!("cannot write {}: {e}", out.display()))?;
    log::info!(target: "cohort", "wrote {}", out.display());
    Ok(())
}

/// Give the spectrum file its run's name inside the run folder, so that the PIN `SpecId`
/// prefix is the run name. A link left by an earlier plan that points elsewhere is replaced.
pub(super) fn link(file: &Path, at: &Path) -> std::io::Result<()> {
    if at.symlink_metadata().is_ok() {
        if std::fs::read_link(at).is_ok_and(|t| t == file) {
            return Ok(());
        }
        std::fs::remove_file(at)?;
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(file, at)
    }
    #[cfg(not(unix))]
    {
        std::fs::hard_link(file, at)
    }
}

/// Marker a run's folder gets once its search has finished, so that a rerun skips it; it
/// holds the run's [`fingerprint`].
const DONE: &str = "search.done";

/// A file's size and modification time (ns since the epoch).
pub(super) fn identity(meta: &std::fs::Metadata) -> (u64, u128) {
    let mtime = meta
        .modified()
        .ok()
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map_or(0, |d| d.as_nanos());
    (meta.len(), mtime)
}

/// Every string of a config value, depth first.
fn strings<'a>(v: &'a serde_yaml::Value, out: &mut Vec<&'a str>) {
    match v {
        serde_yaml::Value::String(s) => out.push(s),
        serde_yaml::Value::Sequence(seq) => seq.iter().for_each(|x| strings(x, out)),
        serde_yaml::Value::Mapping(m) => m.values().for_each(|x| strings(x, out)),
        _ => {}
    }
}

/// What a run's search depends on: the spectrum file, the config's sections other than
/// `cohort`, the run's search flags, and every file those name (a model, the config's
/// database), each file by path, size and modification time. The database the search reads
/// (its `--database` flag, else the config's `io.database`) is recorded by its real path
/// (links resolved), size and modification time, and the path of its flag is left out, so
/// a link to the same database staged at another path does not search the run again. A finished
/// search is kept only while its fingerprint is unchanged, so editing the cohort section to
/// add a project does not search the other projects again, while replacing the database at
/// the same path does.
fn fingerprint(
    r: &cohort::PlannedRun,
    args: &[String],
    config: &Path,
) -> Result<String, Box<dyn Error>> {
    let meta = std::fs::metadata(&r.file)
        .map_err(|e| format!("{}: cannot read {}: {e}", r.run, r.file.display()))?;
    let (len, mtime) = identity(&meta);
    let text = std::fs::read_to_string(config)
        .map_err(|e| format!("cannot read {}: {e}", config.display()))?;
    let mut yaml: serde_yaml::Value = serde_yaml::from_str(&text)?;
    if let Some(m) = yaml.as_mapping_mut() {
        m.remove("cohort");
    }
    let base = config.parent().unwrap_or_else(|| Path::new("."));
    let (flag_database, args) = without_database(args);
    let database = flag_database
        .or_else(|| yaml.get("io")?.get("database")?.as_str())
        .map(|d| base.join(d));
    let database = database
        .and_then(|d| std::fs::canonicalize(d).ok())
        .and_then(|d| Some((std::fs::metadata(&d).ok().filter(|m| m.is_file())?, d)))
        .map_or_else(
            || "-".to_string(),
            |(m, d)| {
                let (l, t) = identity(&m);
                format!("{}\t{l}\t{t}", d.display())
            },
        );
    let mut named = Vec::new();
    strings(&yaml, &mut named);
    named.extend(args.iter().copied());
    let mut inputs = std::collections::BTreeSet::new();
    for s in named {
        let p = Path::new(s);
        let p = if p.is_absolute() {
            p.to_path_buf()
        } else {
            base.join(p)
        };
        if let Some(m) = std::fs::metadata(&p).ok().filter(|m| m.is_file()) {
            let (l, t) = identity(&m);
            inputs.insert(format!("input\t{}\t{l}\t{t}", p.display()));
        }
    }
    Ok(format!(
        "file\t{}\t{len}\t{mtime}\nargs\t{}\ndatabase\t{database}\n{}\nconfig\t{}",
        r.file.display(),
        args.join("\u{1f}"),
        inputs.into_iter().collect::<Vec<_>>().join("\n"),
        serde_yaml::to_string(&yaml)?
    ))
}

/// A run's search flags split into the value of their `--database` and the other flags.
fn without_database(args: &[String]) -> (Option<&str>, Vec<&str>) {
    let mut database = None;
    let mut rest = Vec::with_capacity(args.len());
    let mut k = 0;
    while k < args.len() {
        if args[k] == "--database" && k + 1 < args.len() {
            database = Some(args[k + 1].as_str());
            k += 2;
        } else {
            rest.push(args[k].as_str());
            k += 1;
        }
    }
    (database, rest)
}

/// A database or SDRF given on the command line, `flag` naming it in errors: it must be a
/// readable file, and it is made absolute (a link kept, not resolved), since the unit's
/// commands run in another folder.
fn given_file(flag: &str, file: &Path) -> Result<PathBuf, String> {
    let meta = std::fs::metadata(file)
        .map_err(|e| format!("cannot read {flag} {}: {e}", file.display()))?;
    if !meta.is_file() {
        return Err(format!("{flag} {}: not a file", file.display()));
    }
    std::path::absolute(file).map_err(|e| format!("cannot read {flag} {}: {e}", file.display()))
}

/// Make `database` the run's `--database`, in place of the one its flags name.
pub(super) fn with_database(r: &mut cohort::PlannedRun, database: &Path) {
    let (_, rest) = without_database(&r.args);
    let args: Vec<String> = rest
        .into_iter()
        .map(str::to_string)
        .chain(["--database".to_string(), database.display().to_string()])
        .collect();
    r.args = args;
}

/// Give the runs of `group` the SDRFs `sdrfs` (project, file) in place of the ones the plan
/// records. Without any, the plan is left as it is; with some, every project of the group
/// needs one, and a project given twice is an error.
pub(super) fn with_sdrfs(
    plan: &mut Plan,
    group: &str,
    sdrfs: &[(String, PathBuf)],
) -> Result<(), String> {
    if sdrfs.is_empty() {
        return Ok(());
    }
    let mut given = std::collections::BTreeMap::new();
    for (project, file) in sdrfs {
        let file = given_file("--sdrf", file)?;
        if given.insert(project.as_str(), file).is_some() {
            return Err(format!("--sdrf names project {project} twice"));
        }
    }
    let missing: std::collections::BTreeSet<&str> = plan
        .runs
        .iter()
        .filter(|r| r.group == group && !given.contains_key(r.project.as_str()))
        .map(|r| r.project.as_str())
        .collect();
    if !missing.is_empty() {
        return Err(format!(
            "group {group}: no --sdrf for project {}; once one --sdrf is given, every project \
             of the group needs one",
            missing.into_iter().collect::<Vec<_>>().join(", ")
        ));
    }
    for r in plan.runs.iter_mut().filter(|r| r.group == group) {
        if let Some(file) = given.get(r.project.as_str()) {
            r.sdrf = file.clone();
        }
    }
    Ok(())
}

/// Flags of a run whose relative path values are relative to the plan's `output_dir`.
const ROOTED_FLAGS: [&str; 2] = ["--quant-dir", "--index-cache-dir"];

/// The run with its folder, and the relative values of [`ROOTED_FLAGS`], joined to `root`.
fn rooted_run(run: &cohort::PlannedRun, root: &Path) -> cohort::PlannedRun {
    let mut r = run.clone();
    r.dir = root.join(&r.dir);
    let mut k = 0;
    while k + 1 < r.args.len() {
        if ROOTED_FLAGS.contains(&r.args[k].as_str()) {
            let v = PathBuf::from(&r.args[k + 1]);
            if v.is_relative() {
                r.args[k + 1] = root.join(v).display().to_string();
            }
            k += 2;
        } else {
            k += 1;
        }
    }
    r
}

/// The outputs the plan's groups read from a run's folder.
fn planned_outputs<'a>(plan: &'a Plan, r: &cohort::PlannedRun) -> Vec<&'a PathBuf> {
    plan.groups
        .iter()
        .flat_map(|g| g.inputs.iter())
        .filter(|p| p.starts_with(&r.dir))
        .collect()
}

/// Each run's project, by run name.
type Projects = std::collections::BTreeMap<String, String>;

/// The run -> project map of a plan written by `andes cohort plan`.
fn projects_of_plan(path: &Path) -> Result<Projects, Box<dyn Error>> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let v: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| format!("{}: not a plan: {e}", path.display()))?;
    let runs = v
        .get("runs")
        .and_then(|r| r.as_array())
        .ok_or_else(|| format!("{}: no `runs` list; not a plan", path.display()))?;
    let mut out = Projects::new();
    for r in runs {
        match (
            r.get("run").and_then(|x| x.as_str()),
            r.get("project").and_then(|x| x.as_str()),
        ) {
            (Some(run), Some(project)) => {
                out.insert(run.to_string(), project.to_string());
            }
            _ => {
                return Err(format!("{}: a run without `run` or `project`", path.display()).into())
            }
        }
    }
    Ok(out)
}

/// The group's run outputs by project, in plan order.
pub(super) fn inputs_by_project(plan: &Plan, inputs: &[PathBuf]) -> Vec<(String, Vec<PathBuf>)> {
    let mut out: Vec<(String, Vec<PathBuf>)> = Vec::new();
    for p in inputs {
        let project = plan
            .runs
            .iter()
            .find(|r| p.starts_with(&r.dir))
            .map_or_else(String::new, |r| r.project.clone());
        match out.iter_mut().find(|(q, _)| *q == project) {
            Some((_, v)) => v.push(p.clone()),
            None => out.push((project, vec![p.clone()])),
        }
    }
    out
}

/// The decoy accessions of a database the runs searched: the search's `--decoy-prefix` and
/// `--decoy-suffix`.
pub(super) struct DecoyRule {
    pub(super) prefix: String,
    pub(super) suffix: Option<String>,
}

impl DecoyRule {
    /// `prefix` and `suffix`, each the search's default when not given.
    fn new(prefix: Option<String>, suffix: Option<String>) -> Self {
        Self {
            prefix: prefix.unwrap_or_else(|| {
                crate::cli::default_value::<crate::cli::DatabaseArgs>("decoy_prefix")
            }),
            suffix,
        }
    }

    fn is_decoy(&self, accession: &str) -> bool {
        search::decoy::is_decoy_accession_affix(accession, &self.prefix, self.suffix.as_deref())
    }

    /// The target accession of a decoy accession; any other accession unchanged.
    fn target_of<'a>(&self, accession: &'a str) -> &'a str {
        search::decoy::target_accession(accession, &self.prefix, self.suffix.as_deref())
    }
}

/// The value of the flag `flag` in a run's arguments.
fn flag_of<'a>(r: &'a cohort::PlannedRun, flag: &str) -> Option<&'a String> {
    r.args
        .iter()
        .position(|a| a == flag)
        .and_then(|i| r.args.get(i + 1))
}

/// The decoys of the database a run searches: its `--decoy-prefix` and `--decoy-suffix`
/// flags, else the config's.
pub(super) fn decoys_of(r: &cohort::PlannedRun, cfg: &RunConfig) -> DecoyRule {
    DecoyRule::new(
        flag_of(r, "--decoy-prefix")
            .or(cfg.decoys.prefix.as_ref())
            .cloned(),
        flag_of(r, "--decoy-suffix")
            .or(cfg.decoys.suffix.as_ref())
            .cloned(),
    )
}

/// The database a run searches: its `--database` flag, else the config's.
pub(super) fn database_of(
    r: &cohort::PlannedRun,
    cfg: &RunConfig,
    config: &Path,
) -> Option<PathBuf> {
    let flag = flag_of(r, "--database").map(PathBuf::from);
    let p = flag.or_else(|| cfg.io.database.clone())?;
    Some(if p.is_absolute() {
        p
    } else {
        config.parent().unwrap_or_else(|| Path::new(".")).join(p)
    })
}

/// What `search_run` did with a run.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum SearchOutcome {
    Searched,
    Kept,
}

/// Search one run of a plan, as `andes cohort search`.
fn search(args: CohortSearchArgs) -> Result<(), Box<dyn Error>> {
    let plan = read_plan(&args.plan)?;
    let run = plan
        .runs
        .iter()
        .find(|r| r.run == args.run)
        .ok_or_else(|| {
            format!(
                "{}: no run {}; the plan has {} runs",
                args.plan.display(),
                args.run,
                plan.runs.len()
            )
        })?;
    let mut run = with_spectrum(run, args.spectrum.as_deref())?;
    if let Some(db) = &args.database {
        with_database(&mut run, &given_file("--database", db)?);
    }
    let config = plan_config(&plan, &args.plan, args.config)?;
    let root = absolute_root(&args.root.unwrap_or_else(|| plan.output_dir.clone()))?;
    search_run(&plan, &run, &root, &config, args.threads)?;
    Ok(())
}

/// The run with `spectrum`, made absolute, as its spectrum file when one is given.
fn with_spectrum(
    run: &cohort::PlannedRun,
    spectrum: Option<&Path>,
) -> Result<cohort::PlannedRun, Box<dyn Error>> {
    let mut r = run.clone();
    if let Some(s) = spectrum {
        std::fs::metadata(s)
            .map_err(|e| format!("{}: cannot read --spectrum {}: {e}", run.run, s.display()))?;
        r.file = std::path::absolute(s)
            .map_err(|e| format!("{}: cannot read --spectrum {}: {e}", run.run, s.display()))?;
    }
    Ok(r)
}

/// Run one group unit of a plan, as `andes cohort stage`.
fn stage(args: CohortStageArgs) -> Result<(), Box<dyn Error>> {
    let mut plan = read_plan(&args.plan)?;
    plan.config = plan_config(&plan, &args.plan, args.config)?;
    if let Some(db) = &args.database {
        let db = given_file("--database", db)?;
        plan.runs.iter_mut().for_each(|r| with_database(r, &db));
    }
    let plan_file = std::fs::canonicalize(&args.plan)
        .map_err(|e| format!("cannot read {}: {e}", args.plan.display()))?;
    let mut unit = plan
        .units
        .iter()
        .find(|u| u.id == args.unit)
        .cloned()
        .ok_or_else(|| {
            format!(
                "{}: no unit {}; the plan has {} units",
                args.plan.display(),
                args.unit,
                plan.units.len()
            )
        })?;
    with_size(&mut unit, args.threads, args.memory_gb);
    with_sdrfs(&mut plan, &unit.group, &args.sdrf)?;
    let root = absolute_root(&args.root.unwrap_or_else(|| plan.output_dir.clone()))?;
    cohort::stage::run_stage(&plan, &plan_file, &unit, &root)
}

/// The unit's size with the threads and memory the flags give, in place of the plan's.
fn with_size(unit: &mut Unit, threads: Option<u32>, memory_gb: Option<u32>) {
    if let Some(t) = threads {
        unit.size.threads = t;
    }
    if let Some(m) = memory_gb {
        unit.size.memory_gb = m;
    }
}

/// A plan written by `andes cohort plan`.
fn read_plan(path: &Path) -> Result<Plan, Box<dyn Error>> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    Ok(serde_json::from_str(&text).map_err(|e| format!("{}: not a plan: {e}", path.display()))?)
}

/// The config a plan's units read, absolute: `given`, else the one the plan records. A given
/// config keeps its own path, a link not resolved, so that the units run in the folder it
/// was given in (a pipeline task's own folder, where it was staged).
fn plan_config(
    plan: &Plan,
    plan_file: &Path,
    given: Option<PathBuf>,
) -> Result<PathBuf, Box<dyn Error>> {
    match given {
        Some(c) => {
            std::fs::metadata(&c).map_err(|e| format!("cannot read {}: {e}", c.display()))?;
            Ok(std::path::absolute(&c).map_err(|e| format!("cannot read {}: {e}", c.display()))?)
        }
        None if plan.config.as_os_str().is_empty() => Err(format!(
            "{} records no config (it was written by an older andes); write the plan again \
             with `andes cohort plan`, or give the command its --config",
            plan_file.display()
        )
        .into()),
        None => Ok(std::fs::canonicalize(&plan.config)
            .map_err(|e| format!("cannot read {}: {e}", plan.config.display()))?),
    }
}

/// The cohort root, created if missing, as an absolute path: a unit's child processes run in
/// another folder, so a relative root would point elsewhere for them.
pub(super) fn absolute_root(root: &Path) -> Result<PathBuf, Box<dyn Error>> {
    std::fs::create_dir_all(root).map_err(|e| format!("cannot create {}: {e}", root.display()))?;
    Ok(std::fs::canonicalize(root).map_err(|e| format!("cannot read {}: {e}", root.display()))?)
}

/// Search a run in its folder below `root`, unless a search with the same settings has
/// finished. Before a search runs, its marker and the markers of every unit that needs it
/// (directly or through others) are removed; the run's marker is written last, after the
/// search succeeded, so a killed or failed search leaves none and no stage is kept on its old
/// outputs.
pub(crate) fn search_run(
    plan: &Plan,
    run: &cohort::PlannedRun,
    root: &Path,
    config: &Path,
    threads: Option<usize>,
) -> Result<SearchOutcome, Box<dyn Error>> {
    search_with(&std::env::current_exe()?, plan, run, root, config, threads)
}

/// [`search_run`] with the program that does the search, so that tests can stub it.
fn search_with(
    exe: &Path,
    plan: &Plan,
    run: &cohort::PlannedRun,
    root: &Path,
    config: &Path,
    threads: Option<usize>,
) -> Result<SearchOutcome, Box<dyn Error>> {
    let r = &rooted_run(run, root);
    let print = fingerprint(r, &r.args, config)?;
    let marker = root.join(cohort::units::marker(&cohort::units::search_id(&r.run)));
    let missing = planned_outputs(plan, run)
        .into_iter()
        .map(|p| root.join(p))
        .find(|p| !p.exists());
    match std::fs::read_to_string(r.dir.join(DONE)) {
        Ok(old) if old == print && missing.is_none() => {
            if !marker.exists() {
                write_marker(&marker, "")?;
            }
            return Ok(SearchOutcome::Kept);
        }
        Ok(old) if old == print => log::info!(
            target: "cohort",
            "{}: {} is missing; searching again",
            r.run,
            missing.map_or(String::new(), |p| p.display().to_string())
        ),
        Ok(_) => log::info!(
            target: "cohort",
            "{}: its file, config or search flags changed; searching again",
            r.run
        ),
        Err(_) => {}
    }
    for stale in [r.dir.join(DONE), marker.clone()] {
        match std::fs::remove_file(&stale) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
                return Err(format!("cannot remove {}: {e}", stale.display()).into())
            }
            _ => {}
        }
    }
    let id = cohort::units::search_id(&r.run);
    cohort::walk::remove_dependents(plan, root, &id)?;
    std::fs::create_dir_all(&r.dir)
        .map_err(|e| format!("cannot create {}: {e}", r.dir.display()))?;
    let staged = r.dir.join(&r.stage_as);
    link(&r.file, &staged).map_err(|e| {
        format!(
            "cannot stage {} as {}: {e}",
            r.file.display(),
            staged.display()
        )
    })?;
    let log_path = r.dir.join("andes.log");
    let log = std::fs::File::create(&log_path)
        .map_err(|e| format!("cannot write {}: {e}", log_path.display()))?;
    let mut cmd = std::process::Command::new(exe);
    cmd.current_dir(config.parent().unwrap_or(config))
        .arg("--config")
        .arg(config)
        .arg("--spectrum")
        .arg(&staged)
        .arg("--output-pin")
        .arg(r.dir.join(format!("{}.pin", r.run)));
    if let Some(t) = threads {
        cmd.arg("--threads").arg(t.to_string());
    }
    cmd.args(&r.args).stdout(log.try_clone()?).stderr(log);
    let start = std::time::Instant::now();
    log::debug!(target: "cohort", "search {}", r.run);
    let status = cmd
        .status()
        .map_err(|e| format!("{}: cannot start {}: {e}", r.run, exe.display()))?;
    if !status.success() {
        return Err(format!(
            "{}: the search failed ({status}); see {}",
            r.run,
            log_path.display()
        )
        .into());
    }
    std::fs::write(r.dir.join(DONE), &print)?;
    write_marker(&marker, "")?;
    log::info!(
        target: "cohort",
        "search {} done in {:.0} s",
        r.run,
        start.elapsed().as_secs_f64()
    );
    Ok(SearchOutcome::Searched)
}

/// Write a unit's marker, holding `text`, by writing `<marker>.tmp` and renaming it, so that a
/// marker is never seen half written.
pub(super) fn write_marker(marker: &Path, text: &str) -> Result<(), Box<dyn Error>> {
    if let Some(dir) = marker.parent() {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    }
    let mut tmp = marker.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    std::fs::write(&tmp, text).map_err(|e| format!("cannot write {}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, marker).map_err(|e| format!("cannot write {}: {e}", marker.display()))?;
    Ok(())
}

/// Plan the cohort, write the plan, and run every unit of it in order: a search per run, then
/// each group's stages. A unit whose marker and outputs are there, and whose inputs did not
/// change, is kept.
fn run_cohort(args: CohortRunArgs) -> Result<(), Box<dyn Error>> {
    let config = std::fs::canonicalize(&args.config)
        .map_err(|e| format!("cannot read {}: {e}", args.config.display()))?;
    let plan = load_plan(&config)?;
    report(&plan);
    let plan_file = plan.output_dir.join("plan.json");
    write_plan(&plan, &plan_file)?;
    let plan_file = std::fs::canonicalize(&plan_file)
        .map_err(|e| format!("cannot read {}: {e}", plan_file.display()))?;
    let root = absolute_root(&plan.output_dir)?;
    let exe = std::env::current_exe()?;
    let summary = cohort::walk::walk(&plan, &root, |unit| {
        if unit.kind != UnitKind::Search {
            cohort::stage::run_with(&exe, &plan, &plan_file, unit, &root)?;
            return Ok(Outcome::Ran);
        }
        let run = plan
            .runs
            .iter()
            .find(|r| Some(&r.run) == unit.run.as_ref())
            .ok_or_else(|| format!("{}: the plan has no such run", unit.id))?;
        Ok(
            match search_with(&exe, &plan, run, &root, &config, args.threads)? {
                SearchOutcome::Searched => Outcome::Ran,
                SearchOutcome::Kept => Outcome::Kept,
            },
        )
    })?;
    log::info!(
        target: "cohort",
        "{} units: {} run, {} kept",
        thousands(summary.ran + summary.kept),
        thousands(summary.ran),
        thousands(summary.kept)
    );
    Ok(())
}

/// One CSM read from a run's table.
struct CsmRow {
    run: String,
    /// The index of its table among the tables read, and its `spec_id` in that table (the
    /// `SpecId` of its row in the table's sibling PIN): the key that joins rescored PIN rows
    /// back to it. Scan numbers are not unique (one search may read several spectrum files)
    /// and not always present (MGF without scans), so they are not used for the join.
    table: usize,
    spec_id: String,
    spectrum: String,
    class: xl::decoy::PairClass,
    link: xl::rollup::LinkClass,
    score: f64,
    score_source: &'static str,
    residue_pair: String,
    protein_pair: String,
    /// The two peptides (bare, I read as L) and the proteins each maps to, for the
    /// near-copy check of inter-links; empty when the table has no such columns.
    peptides: [Vec<u8>; 2],
    proteins: [Vec<String>; 2],
    /// The cross-linker of the CSM, from the table's `crosslinker` column, which a search
    /// with more than one linker writes; `None` without it.
    linker: Option<String>,
}

impl Rescorable for CsmRow {
    fn key(&self) -> (usize, &str) {
        (self.table, &self.spec_id)
    }
    fn link(&self) -> xl::rollup::LinkClass {
        self.link
    }
    fn set_link(&mut self, link: xl::rollup::LinkClass) {
        self.link = link;
    }
    fn class(&self) -> xl::decoy::PairClass {
        self.class
    }
    fn sides(&self) -> [(&[u8], &[String]); 2] {
        [
            (&self.peptides[0], &self.proteins[0]),
            (&self.peptides[1], &self.proteins[1]),
        ]
    }
    fn set(&mut self, score: f64) {
        self.score = score;
        self.score_source = PERCOLATOR_SOURCE;
    }
}

fn pair_class(s: &str) -> Option<xl::decoy::PairClass> {
    use xl::decoy::PairClass::*;
    [TT, TD, DD].into_iter().find(|c| c.name() == s)
}

/// The link class of a CSM table's `link` column, as the table writes it: `inter_ambiguous`
/// included, which a search run with `--rescore` writes for the inter-links it found to have a
/// near-copy in a protein they do not list ([`take_search_split`] decides what the cohort
/// does with it).
fn link_class(s: &str) -> Option<xl::rollup::LinkClass> {
    xl::rollup::LinkClass::ALL
        .into_iter()
        .find(|c| c.name() == s)
}

/// What the cohort does with the near-copy split of the searches run with `--rescore`, before
/// its own. With `--database` (`resplit`) the split was made against each search's own proteins,
/// so its `inter_ambiguous` rows go back to `inter` and the cohort splits every run's
/// inter-links from the database, the same however the run was searched. Without it the
/// cohort cannot check near-copies, so those rows keep the search's flag: no q-value, never
/// accepted, as in the search's own output, since no decoy estimate controls their errors.
/// Inter-links of runs searched without `--rescore` stay `inter`, unchecked. Returns the
/// number of `inter_ambiguous` rows read.
fn take_search_split(csms: &mut [CsmRow], resplit: bool) -> usize {
    use xl::rollup::LinkClass;
    let mut n = 0;
    for c in csms
        .iter_mut()
        .filter(|c| c.link == LinkClass::InterAmbiguous)
    {
        if resplit {
            c.link = LinkClass::Inter;
        }
        n += 1;
    }
    n
}

/// Read one run's CSM table into `out`. Rows with the score `NA` (spectra without a CSM)
/// are counted, not read; any other score that is not a number, or a scored row without
/// its residue pair or protein pair, is an error. The score is the search's own
/// (`search_score`), which is on one scale across runs even when the run was rescored on its
/// own; a table without that column must hold pair scores only. Returns (scored, unscored).
fn read_csms(path: &Path, table: usize, out: &mut Vec<CsmRow>) -> Result<(usize, usize), String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let run = name.strip_suffix(".xl.tsv").unwrap_or(&name).to_string();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |c: &str| {
        header.iter().position(|h| *h == c).ok_or_else(|| {
            format!(
                "{}: no `{c}` column; the table must come from an andes --xl search of this \
                 version (with the residue_pair, protein_pair and score_source columns)",
                path.display()
            )
        })
    };
    let (sp, cl, li, sc) = (col("spectrum")?, col("class")?, col("link")?, col("score")?);
    let (rp, pp) = (col("residue_pair")?, col("protein_pair")?);
    let src = col("score_source")?;
    let spec_id = col("spec_id")?;
    let opt = |c: &str| header.iter().position(|h| *h == c);
    let search_score = opt("search_score");
    let linker_col = opt("crosslinker");
    let sides = [
        (opt("alpha_peptide"), opt("alpha_proteins")),
        (opt("beta_peptide"), opt("beta_proteins")),
    ];
    let (mut n, mut unscored) = (0, 0);
    for (k, line) in lines.enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        let get = |i: usize| f.get(i).copied().unwrap_or("");
        let bad = |what: &str| format!("{}: row {}: bad {what}", path.display(), k + 2);
        if get(sc) == "NA" {
            unscored += 1;
            continue;
        }
        if search_score.is_none() && get(src) != PAIR_SOURCE {
            return Err(format!(
                "{}: row {}: score_source `{}`; the run was rescored on its own (--rescore) by an \
                 andes version that does not write search_score, so its scores are not on the \
                 scale of the other runs. Search it again to pool it",
                path.display(),
                k + 2,
                get(src)
            ));
        }
        let score = get(search_score.unwrap_or(sc))
            .parse::<f64>()
            .ok()
            .filter(|s| s.is_finite())
            .ok_or_else(|| bad("score"))?;
        let pair = |i: usize, what: &str| {
            Some(get(i))
                .filter(|v| !v.is_empty() && *v != "NA")
                .map(str::to_string)
                .ok_or_else(|| bad(what))
        };
        out.push(CsmRow {
            run: run.clone(),
            table,
            spec_id: get(spec_id).to_string(),
            spectrum: get(sp).to_string(),
            class: pair_class(get(cl)).ok_or_else(|| bad("class"))?,
            link: link_class(get(li)).ok_or_else(|| bad("link"))?,
            score,
            score_source: PAIR_SOURCE,
            residue_pair: pair(rp, "residue_pair")?,
            protein_pair: pair(pp, "protein_pair")?,
            peptides: sides
                .map(|(p, _)| p.map_or_else(Vec::new, |i| crate::xl::ambiguity::folded(get(i)))),
            proteins: sides.map(|(_, a)| {
                a.map_or_else(Vec::new, |i| {
                    get(i)
                        .split(';')
                        .filter(|x| !x.is_empty())
                        .map(str::to_string)
                        .collect()
                })
            }),
            linker: linker_col
                .map(get)
                .filter(|v| !v.is_empty() && *v != "NA")
                .map(str::to_string),
        });
        n += 1;
    }
    Ok((n, unscored))
}

fn xl_fdr(args: CohortXlFdrArgs) -> Result<(), Box<dyn Error>> {
    let projects = match &args.plan {
        Some(p) => projects_of_plan(p)?,
        None => Projects::new(),
    };
    let decoys = DecoyRule::new(args.decoy_prefix, args.decoy_suffix);
    xl_fdr_tables(
        &args.tables,
        &args.output,
        &projects,
        args.database.as_deref().map(|d| (d, &decoys)),
        args.rescore_seed,
    )
}

/// The q cuts of the per-project error report.
const PROJECT_REPORT_CUTS: [f64; 2] = [0.01, 0.05];

/// The project of a run: from the plan when one is given, else the part of the run name
/// before its first `.` (the default run name is `<project>.<file stem>`).
fn project_of<'a>(run: &'a str, projects: &'a Projects) -> &'a str {
    projects
        .get(run)
        .map(String::as_str)
        .unwrap_or_else(|| run.split_once('.').map_or(run, |(p, _)| p))
}

/// The decoy estimate of a share's false target-target CSMs, as a fraction of its TT:
/// max(TD - DD, DD) / TT, as `xl::fdr::ClassCounts::fdr` without its pseudo-count and floor,
/// and (TD + DD) / TT for homotypic links, whose decoys are only TD and DD.
fn share_fdr(c: &xl::fdr::ClassCounts, link: xl::rollup::LinkClass) -> f64 {
    if c.tt == 0 {
        return 0.0;
    }
    let false_tt = if link == xl::rollup::LinkClass::Homotypic {
        (c.td + c.dd) as f64
    } else {
        (c.td as f64 - c.dd as f64).max(c.dd as f64)
    };
    false_tt / c.tt as f64
}

/// Every project's share of the CSMs each pooled cut of `PROJECT_REPORT_CUTS` accepts, per link
/// class, for the projects with a scored CSM of that class.
fn project_error(
    csms: &[CsmRow],
    q: &[Option<f64>],
    projects: &Projects,
) -> Vec<output::crosslinks::XlProjectRow> {
    use std::collections::BTreeMap;
    let mut counts: BTreeMap<(&str, usize), [xl::fdr::ClassCounts; PROJECT_REPORT_CUTS.len()]> =
        BTreeMap::new();
    for (c, q) in csms.iter().zip(q) {
        let li = xl::rollup::LinkClass::ALL
            .iter()
            .position(|&l| l == c.link)
            .unwrap_or(0);
        let e = counts
            .entry((project_of(&c.run, projects), li))
            .or_default();
        for (k, cut) in PROJECT_REPORT_CUTS.iter().enumerate() {
            if q.is_some_and(|v| v <= *cut) {
                e[k].add(c.class);
            }
        }
    }
    let mut rows = Vec::new();
    for ((project, li), at) in counts {
        let link = xl::rollup::LinkClass::ALL[li];
        for (c, cut) in at.iter().zip(PROJECT_REPORT_CUTS) {
            rows.push(output::crosslinks::XlProjectRow {
                project: project.to_string(),
                link: link.name().to_string(),
                q_cut: cut,
                tt: c.tt,
                td: c.td,
                dd: c.dd,
                decoy_fdr: share_fdr(c, link),
            });
        }
    }
    rows
}

fn report_project_error(rows: &[output::crosslinks::XlProjectRow]) {
    let shown: Vec<&output::crosslinks::XlProjectRow> = rows.iter().filter(|r| r.tt > 0).collect();
    if shown.is_empty() {
        return;
    }
    let width = shown
        .iter()
        .map(|r| r.project.len())
        .max()
        .unwrap_or(7)
        .max(7);
    log::info!(
        target: "cohort",
        "each project's share of the pooled list (decoy estimate = max(TD - DD, DD) / TT; \
         homotypic (TD + DD) / TT):"
    );
    log::info!(
        target: "cohort",
        "{:<width$}  {:<9}  {:>5}  {:>7}  {:>5}  {:>5}  {:>8}",
        "project",
        "link",
        "q",
        "TT",
        "TD",
        "DD",
        "estimate"
    );
    for r in shown {
        log::info!(
            target: "cohort",
            "{:<width$}  {:<9}  {:>4}%  {:>7}  {:>5}  {:>5}  {:>7.1}%",
            r.project,
            r.link,
            r.q_cut * 100.0,
            thousands(r.tt),
            thousands(r.td),
            thousands(r.dd),
            r.decoy_fdr * 100.0
        );
    }
}

/// The per-linker lines of `xl::fdr::linker_lines` over the CSMs whose table names their
/// linker, when the tables name two or more; CSMs of a table without a `crosslinker` column
/// (a search with one linker) are not in them.
fn cohort_linker_lines(csms: &[CsmRow], levels: &crate::xl::fdr::Levels) -> Vec<String> {
    let named: std::collections::BTreeSet<&str> =
        csms.iter().filter_map(|c| c.linker.as_deref()).collect();
    if named.len() < 2 {
        return Vec::new();
    }
    crate::xl::fdr::linker_lines(
        levels
            .csm_items
            .iter()
            .zip(&levels.csm_rows)
            .zip(&levels.csm_q)
            .filter_map(|((it, &row), q)| {
                let linker = csms.get(row)?.linker.as_deref()?;
                Some((linker, it.class, it.link, *q))
            }),
    )
}

fn report_linkers(csms: &[CsmRow], levels: &crate::xl::fdr::Levels) {
    for line in cohort_linker_lines(csms, levels) {
        log::info!(target: "xl", "{line}");
    }
}

/// The sibling PIN of a run's CSM table: `<base>.xl.pin` beside `<base>.xl.tsv`.
fn pin_of(table: &Path) -> PathBuf {
    let name = table
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    table.with_file_name(format!(
        "{}.xl.pin",
        name.strip_suffix(".xl.tsv").unwrap_or(&name)
    ))
}

/// How the cohort's rescoring models run: with storage budget `memory`, in `dir`, with no
/// engine argument but the seeds, which start at `seed` (--rescore-seed).
fn cohort_rescore_run<'a>(
    memory: &'a output::MemLimit,
    dir: &'a Path,
    seed: u64,
) -> RescoreRun<'a> {
    RescoreRun {
        memory,
        extra: &[],
        seed,
        dir,
        target: "cohort",
        remedy: "add more runs to the cohort",
    }
}

/// Crosslink q-values over every CSM of `tables`, written to `<output>.xl.*`. With the
/// database the runs searched and its decoys, inter-links whose peptide has a near-copy in
/// another target protein get no q-value and every inter-link is rescored; without it
/// inter-links keep the pair score and the rows a `--rescore` search wrote as
/// `inter_ambiguous` keep that class and get no q-value ([`take_search_split`]).
fn xl_fdr_tables(
    tables: &[PathBuf],
    output: &Path,
    projects: &Projects,
    database: Option<(&Path, &DecoyRule)>,
    seed: u64,
) -> Result<(), Box<dyn Error>> {
    let mut csms = Vec::new();
    for (k, t) in tables.iter().enumerate() {
        let (n, unscored) = read_csms(t, k, &mut csms)?;
        log::info!(
            target: "cohort",
            "{}: {} scored CSMs, {} spectra without a CSM",
            t.display(),
            thousands(n),
            thousands(unscored)
        );
    }
    let pins: Vec<PathBuf> = tables.iter().map(|t| pin_of(t)).collect();
    let searched_ambiguous = take_search_split(&mut csms, database.is_some());
    if let Some((db, decoys)) = database {
        flag_ambiguous(
            &mut csms,
            |peptides, cap| {
                crate::xl::ambiguity::near_copies(db, peptides, cap, |a| decoys.is_decoy(a))
            },
            |a| decoys.target_of(a),
            &db.display().to_string(),
            "cohort",
        )?;
    } else {
        log::warn!(
            target: "cohort",
            "no database given; inter-links keep the pair score, {} CSMs keep the \
             inter_ambiguous flag of their --rescore search (no q-value) and the inter-links of \
             runs searched without --rescore are not checked for near-copies; give --database \
             to check every run",
            thousands(searched_ambiguous)
        );
    }
    let dir = tempfile::Builder::new()
        .prefix("andes-xl-rescore")
        .tempdir()?;
    let memory = crate::memory::rescore_memory(None, dir.path().to_path_buf());
    rescore_classes(
        &pins,
        &mut csms,
        &class_models(&pins, database.is_some())?,
        &cohort_rescore_run(&memory, dir.path(), seed),
    )?;
    let items: Vec<xl::rollup::Item> = csms
        .iter()
        .map(|c| xl::rollup::Item {
            key: c.residue_pair.clone(),
            score: c.score,
            class: c.class,
            link: c.link,
            n_csms: 1,
        })
        .collect();
    let ppi: Vec<String> = csms.iter().map(|c| c.protein_pair.clone()).collect();
    let rows: Vec<usize> = (0..csms.len()).collect();
    let levels = crate::xl::fdr::levels_of(items, ppi, rows);
    crate::xl::fdr::report_levels(&levels);
    report_linkers(&csms, &levels);
    let with = |ext: &str| {
        let mut s = output.to_path_buf().into_os_string();
        s.push(ext);
        PathBuf::from(s)
    };
    let csm_path = with(".xl.tsv");
    let mut q = vec![None; csms.len()];
    for (&row, v) in levels.csm_rows.iter().zip(&levels.csm_q) {
        q[row] = *v;
    }
    output::write_atomic(&csm_path, |tmp| {
        use std::io::Write;
        let mut w = std::io::BufWriter::new(std::fs::File::create(tmp)?);
        writeln!(
            w,
            "run\tspectrum\tclass\tlink\tscore\tscore_source\tq_value\tresidue_pair\tprotein_pair"
        )?;
        for (c, q) in csms.iter().zip(&q) {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}",
                c.run,
                c.spectrum,
                c.class.name(),
                c.link.name(),
                c.score,
                c.score_source,
                q.map_or("NA".to_string(), |v| format!("{v:.5}")),
                c.residue_pair,
                c.protein_pair
            )?;
        }
        w.flush()
    })
    .map_err(|e| format!("cannot write {}: {e}", csm_path.display()))?;
    crate::xl::fdr::write_levels(
        &with(".xl.residue_pairs.tsv"),
        &with(".xl.ppi.tsv"),
        &levels,
        &|row| format!("{}:{}", csms[row].run, csms[row].spectrum),
    )?;
    let shares = project_error(&csms, &q, projects);
    report_project_error(&shares);
    output::crosslinks::write_xl_projects(&with(".xl.projects.parquet"), &shares)?;
    log::info!(
        target: "cohort",
        "wrote {} ({} CSMs from {} runs), the residue-pair and protein-pair tables and the \
         per-project error table",
        csm_path.display(),
        thousands(csms.len()),
        thousands(tables.len())
    );
    Ok(())
}

fn plan(args: CohortPlanArgs) -> Result<(), Box<dyn Error>> {
    let plan = load_plan(&args.config)?;
    report(&plan);
    let out = args
        .output
        .unwrap_or_else(|| plan.output_dir.join("plan.json"));
    write_plan(&plan, &out)
}

fn report(plan: &Plan) {
    let projects: std::collections::BTreeSet<&str> =
        plan.runs.iter().map(|r| r.project.as_str()).collect();
    log::info!(
        target: "summary",
        "cohort {}: {} projects, {} runs, {} group{}",
        plan.cohort,
        projects.len(),
        plan.runs.len(),
        plan.groups.len(),
        if plan.groups.len() == 1 { "" } else { "s" }
    );
    let width = plan
        .groups
        .iter()
        .map(|g| g.name.len())
        .max()
        .unwrap_or(5)
        .max(5);
    log::info!(target: "summary", "{:<width$}  kind   runs  stages  projects", "group");
    for g in &plan.groups {
        log::info!(
            target: "summary",
            "{:<width$}  {:<5}  {:>4}  {}  {}",
            g.name,
            g.kind.name(),
            g.runs.len(),
            g.stages.join(" > "),
            g.projects.join(" ")
        );
    }
}

#[cfg(all(test, unix))]
#[path = "command/tests/command.rs"]
mod tests;
