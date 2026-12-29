pub(crate) mod enzyme;
mod rank;
mod results;

pub use results::read_psm_results;

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq)]
pub struct PercolatorPsm {
    pub psm_id: String,
    pub q_value: f64,
    pub pooled_q_value: Option<f64>,
    pub pep: f64,
    pub score: Option<f64>,
    pub peptide: String,
    pub proteins: String,
}

impl PercolatorPsm {
    pub fn report_cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.q_value
            .total_cmp(&other.q_value)
            .then_with(|| self.pep.total_cmp(&other.pep))
            .then_with(|| self.psm_id.cmp(&other.psm_id))
    }
}

/// The native engine with storage budget `memory`, as the log names it.
pub fn describe_engine(memory: &rescore::MemLimit) -> String {
    match memory.sizing {
        rescore::Sizing::Fixed => format!(
            "native ({:.1} GB in memory, spill to {})",
            memory.bytes as f64 / (1u64 << 30) as f64,
            memory.spill_dir.display()
        ),
        rescore::Sizing::Cap => format!(
            "native (memory capped at {:.1} GB, spill to {})",
            memory.bytes as f64 / (1u64 << 30) as f64,
            memory.spill_dir.display()
        ),
        rescore::Sizing::FitInput { cap, .. } => format!(
            "native (memory sized to the PIN, up to {:.1} GB, spill to {})",
            memory.bytes.min(cap) as f64 / (1u64 << 30) as f64,
            memory.spill_dir.display()
        ),
    }
}

struct Invocation {
    success: bool,
    status: String,
    log: String,
}

impl Invocation {
    fn of_native(args: &[String], memory: &rescore::MemLimit) -> Self {
        match rescore::run(args, memory.clone()) {
            Ok(()) => Invocation {
                success: true,
                status: "finished".to_string(),
                log: String::new(),
            },
            Err(e) => Invocation {
                success: false,
                status: "error".to_string(),
                log: e,
            },
        }
    }

    fn failure(&self, memory: &rescore::MemLimit, tail: usize) -> PercolatorError {
        PercolatorError::Run {
            backend: describe_engine(memory),
            status: self.status.clone(),
            log_tail: tail_lines(&self.log, tail),
        }
    }
}

#[derive(Debug)]
pub enum PercolatorError {
    Run {
        backend: String,
        status: String,
        log_tail: String,
    },
    Io(std::io::Error),
    MissingColumn {
        column: &'static str,
        header: String,
    },
    MalformedRow { line: String },
    NonFiniteScore { column: &'static str, value: String },
    DuplicatePsmId { psm_id: String },
}

impl std::fmt::Display for PercolatorError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            PercolatorError::Run {
                backend,
                status,
                log_tail,
            } => write!(
                f,
                "Percolator ({backend}) failed ({status}); last log lines:\n{log_tail}"
            ),
            PercolatorError::Io(e) => write!(f, "reading Percolator results: {e}"),
            PercolatorError::MissingColumn { column, header } => {
                write!(
                    f,
                    "Percolator result missing `{column}` column; header was: {header}"
                )
            }
            PercolatorError::MalformedRow { line } => {
                write!(f, "Percolator result row has too few columns: {line}")
            }
            PercolatorError::NonFiniteScore { column, value } => {
                write!(
                    f,
                    "Percolator result `{column}` is not a finite number: {value:?}"
                )
            }
            PercolatorError::DuplicatePsmId { psm_id } => {
                write!(
                    f,
                    "Percolator result has duplicate PSMId `{psm_id}` (join key must be unique)"
                )
            }
        }
    }
}

impl std::error::Error for PercolatorError {}

impl From<std::io::Error> for PercolatorError {
    fn from(e: std::io::Error) -> Self {
        PercolatorError::Io(e)
    }
}

struct ResultPaths {
    target: PathBuf,
    decoy: PathBuf,
    weights: PathBuf,
}

impl ResultPaths {
    fn new(out_dir: &Path, stem: &str) -> Self {
        ResultPaths {
            target: out_dir.join(format!("{stem}.percolator.target.psms.txt")),
            decoy: out_dir.join(format!("{stem}.percolator.decoy.psms.txt")),
            weights: out_dir.join(format!("{stem}.percolator.weights.txt")),
        }
    }

    fn clear_stale(&self) -> std::io::Result<()> {
        for p in [&self.target, &self.decoy, &self.weights] {
            match std::fs::remove_file(p) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

pub fn percolator_args_with_threads(extra: &[String], threads: usize) -> Vec<String> {
    if extra
        .iter()
        .any(|a| a == "--num-threads" || a.starts_with("--num-threads="))
    {
        return extra.to_vec();
    }
    let mut args = vec![
        "--num-threads".to_string(),
        threads.clamp(1, 128).to_string(),
    ];
    args.extend(extra.iter().cloned());
    args
}

/// Percolator's flag for target-decoy competition before q-values, short form.
const TDC_FLAG: &str = "-Y";

/// Percolator's flag for target-decoy competition before q-values, long form.
const TDC_FLAG_LONG: &str = "--post-processing-tdc";

fn is_tdc_flag(arg: &str) -> bool {
    arg == TDC_FLAG || arg == TDC_FLAG_LONG
}

fn tdc_flag(extra_args: &[String]) -> Option<String> {
    let set = extra_args.iter().any(|a| is_tdc_flag(a));
    (!set).then(|| TDC_FLAG.to_string())
}

/// `--seed 42` unless `extra_args` set the seed.
fn default_seed(extra_args: &[String]) -> Vec<String> {
    if extra_args.iter().any(|a| a == "--seed" || a == "-S") {
        Vec::new()
    } else {
        vec!["--seed".to_string(), "42".to_string()]
    }
}

fn native_args(pin: &Path, out: &ResultPaths, extra_args: &[String]) -> Vec<String> {
    let mut args = default_seed(extra_args);
    args.extend([
        "--results-psms".to_string(),
        out.target.to_string_lossy().into_owned(),
        "--decoy-results-psms".to_string(),
        out.decoy.to_string_lossy().into_owned(),
        "--weights".to_string(),
        out.weights.to_string_lossy().into_owned(),
        "--only-psms".to_string(),
    ]);
    args.extend(tdc_flag(extra_args));
    args.extend(extra_args.iter().cloned());
    args.push(pin.to_string_lossy().into_owned());
    args
}

const ACCEPTED_Q: f64 = 0.01;

pub fn pep_is_degenerate(targets: &HashMap<String, PercolatorPsm>) -> bool {
    let mut accepted = 0usize;
    for p in targets.values().filter(|p| p.q_value <= ACCEPTED_Q) {
        if p.pep < 1.0 {
            return false;
        }
        accepted += 1;
    }
    accepted > 0
}

fn static_pass_args(
    pin: String,
    target: String,
    decoy: String,
    weights: String,
    extra_args: &[String],
) -> Vec<String> {
    let mut args = default_seed(extra_args);
    args.extend([
        "--results-psms".to_string(),
        target,
        "--decoy-results-psms".to_string(),
        decoy,
        "--only-psms".to_string(),
        "--static".to_string(),
        "--init-weights".to_string(),
        weights,
    ]);
    args.extend(extra_args.iter().filter(|a| !is_tdc_flag(a)).cloned());
    args.push(pin);
    args
}

fn run_static_pass(
    memory: &rescore::MemLimit,
    pin: &Path,
    pass: &ResultPaths,
    weights: &Path,
    extra_args: &[String],
) -> Invocation {
    let args = static_pass_args(
        pin.to_string_lossy().into_owned(),
        pass.target.to_string_lossy().into_owned(),
        pass.decoy.to_string_lossy().into_owned(),
        weights.to_string_lossy().into_owned(),
        extra_args,
    );
    Invocation::of_native(&args, memory)
}
pub fn run_percolator_with_decoys(
    memory: &rescore::MemLimit,
    pin: &Path,
    extra_args: &[String],
    groups: QGroups,
) -> Result<(HashMap<String, PercolatorPsm>, HashSet<String>), PercolatorError> {
    let mut targets = run_percolator_pooled(memory, pin, extra_args)?;
    if let Some(summary) = apply_group_q(pin, &mut targets, groups)? {
        log::info!("{summary}");
    }
    let out = result_paths(pin);
    let decoys = match std::fs::File::open(&out.decoy) {
        Ok(f) => decoy_ids(f)?,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => HashSet::new(),
        Err(e) => return Err(e.into()),
    };
    Ok((targets, decoys))
}

pub fn run_percolator_pooled(
    memory: &rescore::MemLimit,
    pin: &Path,
    extra_args: &[String],
) -> Result<HashMap<String, PercolatorPsm>, PercolatorError> {
    let out = result_paths(pin);
    out.clear_stale()?;

    let ran = Invocation::of_native(&native_args(pin, &out, extra_args), memory);

    if !ran.success || !out.target.exists() {
        return Err(ran.failure(memory, 20));
    }

    let text = std::fs::read_to_string(&out.target)?;
    let mut targets = parse_psm_results(&text)?;
    if pep_is_degenerate(&targets) {
        if let Err(e) = repair_pep(memory, pin, &out, extra_args, &mut targets) {
            log::warn!("Percolator's PEP is 1 for every accepted PSM and the mix-max re-estimate failed: {e}");
        }
    }
    Ok(targets)
}

const POOLED_Q_COLUMN: &str = "pooled-q-value";
const RUN_COLUMN: &str = "FileName";

/// The result file at `path` with the q-values `q` (by PSMId), and its old text; `None` without
/// a file. `keep_pooled` adds the q-values it replaces as the [`POOLED_Q_COLUMN`] column.
fn render_q_values(
    path: &Path,
    q: &HashMap<String, f64>,
    keep_pooled: bool,
) -> Result<Option<(String, String)>, PercolatorError> {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e.into()),
    };
    let mut out = String::with_capacity(text.len() + text.len() / 16);
    let mut cols: Option<(usize, usize, usize, bool)> = None;
    for (n, line) in text.lines().enumerate() {
        if n == 0 {
            let mut header: Vec<&str> = line.split('\t').collect();
            let find = |name: &'static str| {
                header.iter().position(|c| *c == name).ok_or_else(|| {
                    PercolatorError::MissingColumn {
                        column: name,
                        header: line.to_string(),
                    }
                })
            };
            let (id_col, q_col, prot_col) = (find("PSMId")?, find("q-value")?, find("proteinIds")?);
            let add = keep_pooled && !header.contains(&POOLED_Q_COLUMN);
            if add {
                header.insert(prot_col, POOLED_Q_COLUMN);
            }
            cols = Some((id_col, q_col, prot_col, add));
            out.push_str(&header.join("\t"));
            out.push('\n');
            continue;
        }
        let (id_col, q_col, prot_col, add) = cols.expect("the header is the first line");
        let mut fields: Vec<&str> = line.split('\t').collect();
        let old = fields.get(q_col).copied();
        let new = fields
            .get(id_col)
            .and_then(|id| q.get(*id))
            .map(|v| format!("{v:e}"));
        if let Some(v) = &new {
            if let Some(f) = fields.get_mut(q_col) {
                *f = v;
            }
        }
        if add {
            fields.insert(prot_col.min(fields.len()), old.unwrap_or_default());
        }
        out.push_str(&fields.join("\t"));
        out.push('\n');
    }
    Ok(Some((text, out)))
}

fn rewrite_result_q_values(
    main: &ResultPaths,
    target_q: &HashMap<String, f64>,
    decoy_q: &HashMap<String, f64>,
    keep_pooled: bool,
) -> Result<(), PercolatorError> {
    let target = render_q_values(&main.target, target_q, keep_pooled)?;
    let decoy = render_q_values(&main.decoy, decoy_q, keep_pooled)?;
    if let Some((_, new)) = &target {
        crate::atomic::write_atomic(&main.target, |tmp| std::fs::write(tmp, new))?;
    }
    if let Some((_, new)) = &decoy {
        if let Err(e) = crate::atomic::write_atomic(&main.decoy, |tmp| std::fs::write(tmp, new)) {
            if let Some((old, _)) = &target {
                let _ = crate::atomic::write_atomic(&main.target, |tmp| std::fs::write(tmp, old));
            }
            return Err(e.into());
        }
    }
    Ok(())
}

/// Writes the q-values of `targets` and `decoys` into the result files beside `pin`; every other
/// column and the row order stay.
pub fn write_result_q_values(
    pin: &Path,
    targets: &HashMap<String, PercolatorPsm>,
    decoys: &HashMap<String, PercolatorPsm>,
) -> Result<(), PercolatorError> {
    let q = |psms: &HashMap<String, PercolatorPsm>| -> HashMap<String, f64> {
        psms.iter().map(|(id, p)| (id.clone(), p.q_value)).collect()
    };
    rewrite_result_q_values(&result_paths(pin), &q(targets), &q(decoys), false)
}

/// Each run's pooled result rows as (PSMId, score, is decoy), from the `filename` column of
/// the target and decoy result files; `None` when the results carry no run column or a file
/// is missing.
fn pooled_rows_by_run(main: &ResultPaths) -> Result<Option<RunRows>, PercolatorError> {
    let mut runs = RunRows::new();
    for (path, decoy) in [(&main.target, false), (&main.decoy, true)] {
        let file = match std::fs::File::open(path) {
            Ok(f) => f,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e.into()),
        };
        let mut missing_run = false;
        read_psm_results(
            file,
            |row| {
                (
                    row.psm_id.to_string(),
                    row.run.map(str::to_string),
                    row.score,
                )
            },
            |block| {
                for (psm_id, run, score) in block {
                    let Some(run) = run else {
                        missing_run = true;
                        continue;
                    };
                    let score = score.ok_or_else(|| PercolatorError::NonFiniteScore {
                        column: "score",
                        value: format!("no score for {psm_id}"),
                    })?;
                    runs.entry(run).or_default().push((psm_id, score, decoy));
                }
                Ok(())
            },
        )?;
        if missing_run {
            return Ok(None);
        }
    }
    Ok(Some(runs))
}

type RunRows = std::collections::BTreeMap<String, Vec<(String, f64, bool)>>;

/// The PSMs that share one target-decoy estimate of the q-value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QGroups {
    /// The PSMs of a run.
    Run,
    /// Within a run, the PSMs the search ranked first for their spectrum and precursor apart from
    /// those it ranked lower, which the rescoring preferred to the first one. The lower-ranked
    /// ones are few and more often wrong, so a common estimate hides their error
    /// [cite:efron2008_separate_classes].
    RunAndRank,
}

/// Replaces the pooled q-values with those of target-decoy competition within each group of
/// `groups`, on the scores of the pooled, cross-validated Percolator run. No row is re-scored, so
/// every score stays out-of-fold. The decoy count starts at one, as in the pooled run, so a group
/// without decoy rows gets q = 1 / (its targets) and a group of one target gets q = 1. Nothing
/// changes when all PSMs are in one group.
pub fn apply_group_q(
    pin: &Path,
    targets: &mut HashMap<String, PercolatorPsm>,
    groups: QGroups,
) -> Result<Option<String>, PercolatorError> {
    let main = result_paths(pin);
    let runs = match pooled_rows_by_run(&main) {
        Ok(Some(runs)) => runs,
        Ok(None) => return Ok(None),
        Err(e) => {
            log::warn!("per-run q-values skipped, the pooled results cannot be read ({e}); the q-values stay pooled");
            return Ok(None);
        }
    };
    let lower = match groups {
        QGroups::Run => HashSet::new(),
        QGroups::RunAndRank => {
            let kept = runs.values().flatten().map(|r| r.0.as_str()).collect();
            rank::lower_ranked(pin, &kept).unwrap_or_else(|e| {
                log::warn!("the search ranks cannot be read from the PIN ({e}); PSMs of all ranks share their run's q-values");
                HashSet::new()
            })
        }
    };
    if runs.len() < 2 && lower.is_empty() {
        return Ok(None);
    }
    let mut target_q: HashMap<String, f64> = HashMap::new();
    let mut decoy_q: HashMap<String, f64> = HashMap::new();
    for rows in runs.values() {
        let (low, first): (Vec<_>, Vec<_>) = rows.iter().partition(|r| lower.contains(&r.0));
        for group in [first, low] {
            let is_decoy: Vec<bool> = group.iter().map(|r| r.2).collect();
            let scores: Vec<f64> = group.iter().map(|r| r.1).collect();
            let q = rescore::tdc_q(&scores, &is_decoy, false);
            for ((id, _, decoy), q) in group.into_iter().zip(q) {
                let of_label = if *decoy { &mut decoy_q } else { &mut target_q };
                of_label.insert(id.clone(), q);
            }
        }
    }
    let mut note = "";
    if let Err(e) = rewrite_result_q_values(&main, &target_q, &decoy_q, true) {
        log::warn!("the per-run q-values could not be written to the result files ({e}); the q-values stay pooled");
        note = ", result files left pooled";
        target_q.clear();
    }
    let mut replaced = 0usize;
    for (id, psm) in targets.iter_mut() {
        if let Some(&q) = target_q.get(id) {
            psm.pooled_q_value.get_or_insert(psm.q_value);
            psm.q_value = q;
            replaced += 1;
        }
    }
    let ranks = if lower.is_empty() || target_q.is_empty() {
        String::new()
    } else {
        let low: Vec<f64> = targets
            .iter()
            .filter(|(id, _)| lower.contains(*id))
            .map(|(_, p)| p.q_value)
            .collect();
        format!(
            "; {} target PSMs not ranked first by the search have their own estimate, {} of them at q<={ACCEPTED_Q}",
            low.len(),
            low.iter().filter(|&&q| q <= ACCEPTED_Q).count()
        )
    };
    Ok(Some(format!(
        "Percolator: per-run q-values (target-decoy competition per run on the pooled scores, {} run{}): {replaced} of {} target PSMs re-estimated{ranks}{note}",
        runs.len(),
        if runs.len() == 1 { "" } else { "s" },
        targets.len(),
    )))
}

fn repair_pep(
    memory: &rescore::MemLimit,
    pin: &Path,
    main: &ResultPaths,
    extra_args: &[String],
    targets: &mut HashMap<String, PercolatorPsm>,
) -> Result<(), PercolatorError> {
    let pass = pass_paths(pin, ".pep");
    pass.clear_stale()?;
    let ran = run_static_pass(memory, pin, &pass, &main.weights, extra_args);
    let result = if ran.success && pass.target.exists() {
        std::fs::read_to_string(&pass.target)
            .map_err(PercolatorError::Io)
            .and_then(|t| parse_psm_results(&t))
    } else {
        Err(ran.failure(memory, 20))
    };
    pass.clear_stale()?;
    let repaired = result?;
    if pep_is_degenerate(&repaired) {
        log::warn!(
            "Percolator's PEP is 1 for every accepted PSM, also after the mix-max \
             re-estimate; the PEP column is not usable"
        );
        return Ok(());
    }
    let mut replaced = 0usize;
    for (id, psm) in targets.iter_mut() {
        if let Some(r) = repaired.get(id) {
            psm.pep = r.pep;
            replaced += 1;
        }
    }
    log::info!(
        target: "percolator",
        "the target-decoy-competition PEP was 1 for every accepted PSM; PEP of {replaced} \
         PSMs re-estimated by the mix-max method on the same model (q-values unchanged)"
    );
    Ok(())
}

pub type RowScores = (HashMap<String, f64>, HashMap<String, f64>);

pub fn score_all_rows(
    memory: &rescore::MemLimit,
    pin: &Path,
    extra_args: &[String],
) -> Result<RowScores, PercolatorError> {
    let main = result_paths(pin);
    let pass = pass_paths(pin, ".rows");
    pass.clear_stale()?;
    let ran = run_static_pass(memory, pin, &pass, &main.weights, extra_args);
    let scores = |path: &Path| -> Result<HashMap<String, f64>, PercolatorError> {
        let text = std::fs::read_to_string(path).map_err(PercolatorError::Io)?;
        Ok(parse_psm_results(&text)?
            .into_iter()
            .filter_map(|(id, p)| p.score.map(|s| (id, s)))
            .collect())
    };
    let result = if ran.success && pass.target.exists() && pass.decoy.exists() {
        scores(&pass.target).and_then(|t| Ok((t, scores(&pass.decoy)?)))
    } else {
        Err(ran.failure(memory, 20))
    };
    pass.clear_stale()?;
    result
}

fn result_paths(pin: &Path) -> ResultPaths {
    pass_paths(pin, "")
}

/// The result paths of a Percolator pass on `pin`: next to it (in `.` without a parent), named
/// after its stem (`andes` without one) followed by `pass` (empty for the main run).
fn pass_paths(pin: &Path, pass: &str) -> ResultPaths {
    let out_dir = pin.parent().unwrap_or_else(|| Path::new("."));
    let stem = pin
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "andes".to_string());
    ResultPaths::new(out_dir, &format!("{stem}{pass}"))
}

/// Removes the result files of an earlier rescoring of `pin`.
pub fn clear_results(pin: &Path) -> std::io::Result<()> {
    result_paths(pin).clear_stale()
}

pub fn target_results_path(pin: &Path) -> PathBuf {
    result_paths(pin).target
}

pub fn decoy_results_path(pin: &Path) -> PathBuf {
    result_paths(pin).decoy
}

fn tail_lines(s: &str, n: usize) -> String {
    let lines: Vec<&str> = s.lines().collect();
    let start = lines.len().saturating_sub(n);
    lines[start..].join("\n")
}

fn parse_finite(s: &str, column: &'static str) -> Result<f64, PercolatorError> {
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(PercolatorError::NonFiniteScore {
            column,
            value: s.to_string(),
        }),
    }
}

pub fn parse_psm_results(text: &str) -> Result<HashMap<String, PercolatorPsm>, PercolatorError> {
    results::parse_text(text)
}

#[derive(Debug)]
pub struct PsmResultRow<'a> {
    pub psm_id: &'a str,
    pub q_value: f64,
    pub pooled_q: Option<f64>,
    pub pep: f64,
    pub score: Option<f64>,
    pub peptide: &'a str,
    /// The run (spectrum file) column a pooled result carries, `FileName` or `filename`.
    pub run: Option<&'a str>,
    protein_fields: Vec<&'a str>,
}

impl PsmResultRow<'_> {
    pub fn proteins(&self) -> String {
        self.protein_fields.join(";")
    }
}

#[derive(Debug, Clone, Copy)]
struct ResultColumns {
    id: usize,
    q: usize,
    pooled_q: Option<usize>,
    pep: usize,
    peptide: usize,
    proteins: usize,
    score: Option<usize>,
    run: Option<usize>,
}

impl ResultColumns {
    fn from_header(header: &str) -> Result<Self, PercolatorError> {
        let cols: Vec<&str> = header.split('\t').collect();
        let find = |name: &'static str| -> Result<usize, PercolatorError> {
            cols.iter()
                .position(|c| *c == name)
                .ok_or(PercolatorError::MissingColumn {
                    column: name,
                    header: header.to_string(),
                })
        };
        let find_prefix = |prefix: &'static str| -> Result<usize, PercolatorError> {
            cols.iter()
                .position(|c| c.starts_with(prefix))
                .ok_or(PercolatorError::MissingColumn {
                    column: prefix,
                    header: header.to_string(),
                })
        };
        Ok(Self {
            id: find("PSMId")?,
            q: find("q-value")?,
            pooled_q: cols.iter().position(|c| *c == POOLED_Q_COLUMN),
            pep: find_prefix("posterior_error_prob")?,
            peptide: find("peptide")?,
            proteins: find("proteinIds")?,
            score: cols.iter().position(|c| *c == "score"),
            run: cols.iter().position(|c| c.eq_ignore_ascii_case(RUN_COLUMN)),
        })
    }

    fn row<'a>(&self, line: &'a str) -> Result<PsmResultRow<'a>, PercolatorError> {
        let fields: Vec<&str> = line.split('\t').collect();
        let max_scalar = self.id.max(self.q).max(self.pep).max(self.peptide);
        if fields.len() <= max_scalar {
            return Err(PercolatorError::MalformedRow {
                line: line.to_string(),
            });
        }
        let q_value = parse_finite(fields[self.q], "q-value")?;
        let pep = parse_finite(fields[self.pep], "posterior_error_prob")?;
        let pooled_q = self
            .pooled_q
            .and_then(|c| fields.get(c))
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite());
        let score = self
            .score
            .and_then(|c| fields.get(c))
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite());
        let protein_fields = fields.get(self.proteins..).unwrap_or(&[]).to_vec();
        Ok(PsmResultRow {
            psm_id: fields[self.id],
            q_value,
            pooled_q,
            pep,
            score,
            peptide: fields[self.peptide],
            run: self.run.and_then(|c| fields.get(c)).copied(),
            protein_fields,
        })
    }
}

fn decoy_ids(file: std::fs::File) -> Result<HashSet<String>, PercolatorError> {
    let mut ids = HashSet::new();
    read_psm_results(
        file,
        |row| row.psm_id.to_string(),
        |block| {
            for psm_id in block {
                if ids.contains(&psm_id) {
                    return Err(PercolatorError::DuplicatePsmId { psm_id });
                }
                ids.insert(psm_id);
            }
            Ok(())
        },
    )?;
    Ok(ids)
}

pub struct PsmResultReader<R> {
    reader: R,
    line: String,
    columns: ResultColumns,
}

impl<R: std::io::BufRead> PsmResultReader<R> {
    pub fn new(mut reader: R) -> Result<Self, PercolatorError> {
        let mut line = String::new();
        read_line(&mut reader, &mut line)?;
        let columns = ResultColumns::from_header(&line)?;
        Ok(Self {
            reader,
            line,
            columns,
        })
    }

    pub fn next_row(&mut self) -> Result<Option<PsmResultRow<'_>>, PercolatorError> {
        loop {
            if !read_line(&mut self.reader, &mut self.line)? {
                return Ok(None);
            }
            if !self.line.is_empty() {
                break;
            }
        }
        self.columns.row(&self.line).map(Some)
    }
}

fn read_line<R: std::io::BufRead>(
    reader: &mut R,
    line: &mut String,
) -> Result<bool, PercolatorError> {
    line.clear();
    if reader.read_line(line).map_err(PercolatorError::Io)? == 0 {
        return Ok(false);
    }
    if line.ends_with('\n') {
        line.pop();
        if line.ends_with('\r') {
            line.pop();
        }
    }
    Ok(true)
}

#[cfg(test)]
#[path = "percolator/tests/percolator.rs"]
mod tests;
