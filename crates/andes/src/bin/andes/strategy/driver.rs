//! Runs a strategy whose `widen` stages are their own searches: the main stage first (with its
//! `tune` stage, which chooses the kept widen stages on a sample), then each widen stage over the
//! same input files into its own PIN; every stage's PIN is rescored with the native rescorer and
//! the stages are combined per scan into one PSM table.

use std::collections::HashMap;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use model::tolerance::{PrecursorTolerance, Tolerance};
use output::statistics::thousands;
use output::PercolatorPsm;
use search::SearchParams;

use super::arms;
use super::combine::{self, add_stage, row_sets, Scans, StageRows};
use super::stages::Widen;
use crate::cli::{Cli, EnzymeSpecificity};
use crate::params::sources::ParamSources;

/// The search settings a stage sets over the resolved parameters of the run.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct StageOverride {
    pub(crate) num_tolerable_termini: Option<u8>,
    pub(crate) min_length: Option<u32>,
    pub(crate) precursor_tolerance: Option<PrecursorTolerance>,
    pub(crate) top_n: Option<u32>,
    pub(crate) charge_range: Option<RangeInclusive<u8>>,
    /// The main stage's precursor calibration of each input file, for a stage that is searched at
    /// a tolerance of its own and learns none; empty when calibration is off.
    pub(crate) calibration: Vec<crate::search::PrecursorCalibration>,
}

impl StageOverride {
    /// Every setting of a stage searched with `params` (an arm of the `tune` sample).
    fn of(params: &SearchParams) -> Self {
        StageOverride {
            num_tolerable_termini: Some(params.num_tolerable_termini),
            min_length: Some(params.min_length),
            precursor_tolerance: Some(params.precursor_tolerance),
            top_n: Some(params.top_n_psms_per_spectrum),
            charge_range: Some(params.charge_range.clone()),
            calibration: Vec::new(),
        }
    }

    /// The stage with the main stage's per-file `calibration` when it is searched at a tolerance of
    /// its own: its run then learns no calibration ([`stage_cli`]) and would otherwise centre that
    /// tolerance on the uncorrected precursor masses.
    fn calibrated(mut self, calibration: &[crate::search::PrecursorCalibration]) -> Self {
        if self.precursor_tolerance.is_some() {
            self.calibration = calibration.to_vec();
        }
        self
    }

    /// The stage with the mass shift of each file from the main stage's `calibration` and its own
    /// configured tolerance in every file, whatever tolerance a file learned.
    fn shifted(self, calibration: &[crate::search::PrecursorCalibration]) -> Self {
        let Some(own) = self.precursor_tolerance else {
            return self;
        };
        let shifts: Vec<_> = calibration.iter().map(|&(shift, _)| (shift, own)).collect();
        self.calibrated(&shifts)
    }

    /// Sets the stage's digestion on the command line of its run, so that the decoys, the index
    /// and the parameters of the stage are those of a run given the same flags.
    fn set_digestion(&self, cli: &mut Cli) {
        if let Some(t) = self.num_tolerable_termini {
            cli.enzyme_specificity = match t {
                2 => EnzymeSpecificity::Fully,
                1 => EnzymeSpecificity::Semi,
                _ => EnzymeSpecificity::NonSpecific,
            };
        }
        if let Some(l) = self.min_length {
            cli.min_length = l;
        }
    }

    /// Sets the stage's settings in `params`.
    pub(crate) fn apply(&self, params: &mut SearchParams) {
        if let Some(t) = self.num_tolerable_termini {
            params.num_tolerable_termini = t;
        }
        if let Some(l) = self.min_length {
            params.min_length = l;
        }
        if let Some(t) = self.precursor_tolerance {
            params.precursor_tolerance = t;
        }
        if let Some(n) = self.top_n {
            params.top_n_psms_per_spectrum = n;
        }
        if let Some(r) = &self.charge_range {
            params.charge_range = r.clone();
        }
        if let Some((shift_ppm, _)) = self.calibration.first() {
            params.precursor_mass_shift_ppm = *shift_ppm;
        }
    }
}

/// The estimated FDR the stage table counts accepted PSMs at.
const TABLE_FDR: f64 = 0.01;

/// Runs the search of `cli`, and the stages of its strategy when they are their own searches.
pub(crate) fn run(cli: Cli, sources: ParamSources) -> Result<(), Box<dyn std::error::Error>> {
    check_stage_decoys(&cli)?;
    if cli.strategy.open_after_main() && cli.add_entrapment {
        return Err(format!(
            "strategy {}: the open stage is not searched with --add-entrapment (an open search \
             estimates no entrapment FDP); leave out one of them",
            cli.strategy.source
        )
        .into());
    }
    if !cli.strategy.runs_stages() {
        let (base, pin) = (cli.clone(), cli.output_pin.clone());
        let tuned = crate::search::run(cli, sources)?.tuned;
        if let (Some(t), Some(pin)) = (&tuned, &pin) {
            write_chosen(&base, pin, t)?;
        }
        return Ok(());
    }
    let Some(main_pin) = cli.output_pin.clone() else {
        return Err(format!(
            "strategy {}: widen stages run as their own searches and need --output-pin; each \
             stage writes its PIN next to it",
            cli.strategy.source
        )
        .into());
    };
    let base = cli.clone();
    if base.strategy.open_after_main() {
        crate::search::check_open_search(&open_stage_cli(&base, &stage_pin(&main_pin, "open")))?;
    }
    let mut records: StageRecords = Vec::new();
    let crate::search::Searched {
        tuned,
        calibration,
        charges,
        records: main_records,
    } = crate::search::run(cli, sources.clone())?;
    collect(&mut records, "main", main_records);
    if let Some(t) = &tuned {
        write_chosen(&base, &main_pin, t)?;
    }
    if base.strategy.tune() && tuned.is_none() {
        log::warn!(
            target: "strategy",
            "the tune sample could not be scored; the widen stages are not searched"
        );
    }
    let planned: Vec<(String, Planned)> = match &tuned {
        Some(t) => t
            .kept
            .iter()
            .map(|(name, p)| (name.clone(), Planned::Fixed(StageOverride::of(p))))
            .collect(),
        None if base.strategy.tune() => Vec::new(),
        None => base
            .strategy
            .widens()
            .into_iter()
            .zip(base.strategy.widen_names())
            .map(|(w, name)| (name, Planned::Widen(w.clone())))
            .collect(),
    };
    if planned.is_empty() && !base.strategy.open_after_main() && base.strategy.novo().is_none() {
        log::info!(
            target: "strategy",
            "the tune sample kept no widen stage; the run is the main stage alone"
        );
        retire_combined(&combined_path(&main_pin))?;
        return Ok(());
    }
    let scratch = crate::cli::dir_or_output_dir(base.temp_dir.as_deref(), &main_pin);
    crate::cli::ensure_scratch_dir(&scratch)?;
    let novo_database = scratch.join("novo.fasta");
    let rescorer = Rescorer {
        memory: crate::memory::rescore_memory(base.rescore_memory_gb, scratch),
        args: output::percolator_args_with_threads(&[], base.threads),
    };
    let mut scans = Scans::default();
    let main = if base.rescore {
        rescored_main(&main_pin, &mut scans)?
    } else {
        rescore_stage("main", &main_pin, &rescorer, &mut scans)?
    };
    let cutoffs = (TABLE_FDR, base.psm_fdr());
    let mut stages = Vec::new();
    add_stage(&mut stages, main.with_charges(&charges), cutoffs);
    drop(charges);
    let floor_ppm = widest_ppm(&base.precursor_tol);
    let mut current = StageOverride::default();
    for (name, plan) in planned {
        let over = match plan {
            Planned::Fixed(over) => over.calibrated(&calibration),
            Planned::Widen(w) => match widen(&current, &w, floor_ppm, &stages) {
                Ok(over) => over.shifted(&calibration),
                Err(why) => {
                    log::info!(target: "strategy", "stage {name} is not searched: {why}");
                    continue;
                }
            },
        };
        let pin = stage_pin(&main_pin, &name);
        log::info!(target: "strategy", "stage {name}: searching into {}", pin.display());
        let searched = crate::search::run(stage_cli(&base, over.clone(), &pin), sources.clone())
            .map_err(|e| e.to_string())
            .and_then(|searched| {
                collect(&mut records, &name, searched.records);
                rescore_stage(&name, &pin, &rescorer, &mut scans)
                    .map(|rows| rows.with_charges(&searched.charges))
                    .map_err(|e| e.to_string())
            });
        match searched {
            Ok(rows) => {
                current = over;
                add_stage(&mut stages, rows, cutoffs);
            }
            Err(e) => log::warn!(
                target: "strategy",
                "stage {name} is left out: {e}; the run combines the stages that were rescored"
            ),
        }
    }
    if base.strategy.open_after_main() {
        let pin = stage_pin(&main_pin, "open");
        log::info!(target: "strategy", "stage open: searching into {}", pin.display());
        let searched = crate::search::run(open_stage_cli(&base, &pin), sources.clone())
            .map_err(|e| e.to_string())
            .and_then(|s| {
                collect(&mut records, "open", s.records);
                rescore_open(&pin, &rescorer, &mut scans, base.psm_fdr())
            });
        match searched {
            Ok(rows) => add_stage(&mut stages, rows, cutoffs),
            Err(e) => log::warn!(
                target: "strategy",
                "stage open is left out: {e}; the run combines the stages that were rescored"
            ),
        }
    }
    if base.strategy.novo().is_some() {
        let pin = stage_pin(&main_pin, "novo");
        match novo_stage(
            &base,
            &sources,
            (&pin, &novo_database),
            &stages,
            &rescorer,
            (&mut scans, &mut records),
        ) {
            Ok(Some(rows)) => add_stage(&mut stages, rows, cutoffs),
            Ok(None) => log::info!(
                target: "strategy",
                "stage novo: every spectrum is already explained; the stage adds nothing"
            ),
            Err(e) => log::warn!(
                target: "strategy",
                "stage novo is left out: {e}; the run combines the stages that were rescored"
            ),
        }
    }
    log_table(&stages);
    let path = combined_path(&main_pin);
    let fdr = base.psm_fdr();
    let combined = combine::write_combined(&path, &stages, fdr)?;
    log::info!(
        target: "strategy",
        "wrote the combined PSMs of {} stages: {} ({} target PSMs at q <= {fdr})",
        stages.len(),
        path.display(),
        thousands(combined.accepted)
    );
    super::finish::write_run_outputs(&base, &main_pin, &stages, &combined, records)?;
    Ok(())
}

/// The digestions the `widen` stages of `cli`'s strategy search, each with the stage name: the
/// settings of each stage on top of the previous ones. With a `tune` stage these are the stages
/// it may keep.
fn stage_digestions(cli: &Cli) -> Vec<(String, StageOverride)> {
    let mut current = StageOverride::default();
    let mut out = Vec::new();
    for (w, name) in cli
        .strategy
        .widens()
        .into_iter()
        .zip(cli.strategy.widen_names())
    {
        if w.termini.is_none() && w.min_length.is_none() {
            continue;
        }
        if let Some(t) = w.termini {
            current.num_tolerable_termini = Some(t);
        }
        if let Some(l) = w.min_length {
            current.min_length = Some(l);
        }
        out.push((name, current.clone()));
    }
    out
}

/// Fails, before any search, when a `widen` stage's digestion cannot be searched with the
/// run's decoys: `--decoy-strategy mutate` with a semi- or non-specific stage, or a database
/// written by `andes database` that was not checked for the stage's digest.
pub(super) fn check_stage_decoys(cli: &Cli) -> Result<(), String> {
    let Some(database) = cli.database.as_deref() else {
        return Ok(());
    };
    for (name, over) in stage_digestions(cli) {
        let mut c = cli.clone();
        over.set_digestion(&mut c);
        crate::search::check_decoy_digest(&c, database).map_err(|e| {
            format!(
                "strategy {}: the widen stage {name} cannot search this database: {e}",
                cli.strategy.source
            )
        })?;
    }
    Ok(())
}

/// Writes the strategy file the `tune` stage of `cli` chose next to the PIN `main_pin`
/// ([`strategy_file_path`]).
fn write_chosen(
    cli: &Cli,
    main_pin: &Path,
    tuned: &super::Tuned,
) -> Result<(), Box<dyn std::error::Error>> {
    let path = strategy_file_path(main_pin);
    let sample = cli
        .spectrum
        .first()
        .map(|p| p.display().to_string())
        .unwrap_or_default();
    super::suggest::write(&path, &cli.strategy, tuned, &sample)?;
    log::info!(
        target: "strategy",
        "wrote the strategy the tune stage chose to {}",
        path.display()
    );
    Ok(())
}

/// `<main>.strategy.yaml` next to the main PIN: the strategy file a `tune` stage chose.
pub(super) fn strategy_file_path(main_pin: &Path) -> PathBuf {
    main_pin.with_extension("strategy.yaml")
}

/// How a widen stage's settings are found.
enum Planned {
    /// Chosen on the `tune` sample.
    Fixed(StageOverride),
    /// The settings of the strategy's widen stage over the previous stage.
    Widen(Widen),
}

struct Rescorer {
    memory: output::MemLimit,
    args: Vec<String>,
}

/// The settings of the widen stage `w` on top of the previous stage's `current`: its digestion,
/// and its precursor tolerance, given or (`auto`) derived from the accepted PSMs of the stages
/// so far, never narrower than the main tolerance `floor_ppm`. An error says why the stage is
/// not searched.
fn widen(
    current: &StageOverride,
    w: &Widen,
    floor_ppm: Option<f64>,
    stages: &[StageRows],
) -> Result<StageOverride, String> {
    let mut over = current.clone();
    if let Some(t) = w.termini {
        over.num_tolerable_termini = Some(t);
    }
    if let Some(l) = w.min_length {
        over.min_length = Some(l);
    }
    match w.precursor_tol.as_deref() {
        None => {}
        Some("auto") => {
            let Some(floor) = floor_ppm else {
                return Err("precursor_tol auto needs a tolerance in ppm".to_string());
            };
            let now = over
                .precursor_tolerance
                .as_ref()
                .and_then(ppm_of)
                .unwrap_or(floor);
            let selection = arms::select(&row_sets(stages), TABLE_FDR);
            let Some(derived) = arms::derived_tolerance(&selection.errors_ppm, floor) else {
                return Err(format!(
                    "{} accepted PSMs, fewer than the {} the precursor error is measured on",
                    thousands(selection.errors_ppm.len()),
                    arms::MIN_ERROR_PSMS
                ));
            };
            let observed = format!(
                "the {:.0}th percentile of |precursor error| of {} accepted PSMs is {:.2} ppm",
                arms::ERROR_QUANTILE * 100.0,
                thousands(selection.errors_ppm.len()),
                derived.quantile_ppm
            );
            if derived.tolerance_ppm <= now {
                return Err(format!(
                    "{observed}; {:.0} ppm is not wider than the {now:.0} ppm searched",
                    derived.tolerance_ppm
                ));
            }
            log::info!(target: "strategy", "{observed}; searching {:.0} ppm", derived.tolerance_ppm);
            over.precursor_tolerance = Some(PrecursorTolerance::symmetric(Tolerance::Ppm(
                derived.tolerance_ppm,
            )));
        }
        Some(text) => {
            let t = crate::cli::parse_precursor_tol(text)?;
            over.precursor_tolerance = Some(PrecursorTolerance::symmetric(t));
        }
    }
    Ok(over)
}

fn ppm_of(t: &PrecursorTolerance) -> Option<f64> {
    match (t.left, t.right) {
        (Tolerance::Ppm(left), Tolerance::Ppm(right)) => Some(left.max(right)),
        _ => None,
    }
}

fn widest_ppm(t: &Tolerance) -> Option<f64> {
    match t {
        Tolerance::Ppm(v) => Some(*v),
        _ => None,
    }
}

/// The feature records of every stage of a run, each tagged with the stage that measured it and
/// the spectrum it was measured on. A scan several stages explain is measured by each of them, so
/// the stage is what tells the run's bundle which of those records belongs to the PSM the combined
/// selection accepted.
pub(super) type StageRecords = Vec<(String, Option<String>, output::FeatureRecord)>;

/// Adds one stage's feature records to the run's bundle under the stage's name, the name it is
/// combined under.
fn collect(
    records: &mut StageRecords,
    stage: &str,
    measured: Vec<(Option<String>, output::FeatureRecord)>,
) {
    records.extend(
        measured
            .into_iter()
            .map(|(psm_id, record)| (stage.to_string(), psm_id, record)),
    );
}

/// The run of one widen stage: the main run's settings with the stage's search settings, its own
/// PIN, no other output and no rescoring (the driver rescores every stage).
fn stage_cli(base: &Cli, over: StageOverride, pin: &Path) -> Cli {
    let mut c = base.clone();
    c.strategy = super::stages::preset("standard").unwrap_or_else(|| base.strategy.clone());
    over.set_digestion(&mut c);
    if over.precursor_tolerance.is_some() {
        c.precursor_cal = search::PrecursorCalMode::Off;
    }
    c.stage = Some(over);
    c.stage_of_strategy = true;
    c.output_pin = Some(pin.to_path_buf());
    c.output_tsv = None;
    c.output_parquet = None;
    c.rescore = false;
    c.psm_fdr = None;
    c.pep = None;
    c.localize = None;
    c.quant_dir = None;
    c.lfq = false;
    c.mbr = false;
    c
}

/// The run of the open stage: the main run's settings searched as the open search, its own PIN.
fn open_stage_cli(base: &Cli, pin: &Path) -> Cli {
    let mut c = stage_cli(base, StageOverride::default(), pin);
    c.strategy = super::stages::preset("open").unwrap_or_else(|| base.strategy.clone());
    c.open_search_fdr = crate::cli::OpenFdrMode::Global;
    c.stage = None;
    c
}

/// The rows of the open stage: rescored like every stage, each target also given the q within
/// its mass-offset group (the groups of `--open-search-fdr offset`, built from the targets
/// accepted at `fdr`) as the least q it is accepted at.
fn rescore_open(
    pin: &Path,
    rescorer: &Rescorer,
    scans: &mut Scans,
    fdr: f64,
) -> Result<StageRows, String> {
    log::info!(target: "strategy", "stage open: rescoring {}", pin.display());
    let targets = output::run_percolator_pooled(&rescorer.memory, pin, &rescorer.args)
        .map_err(|e| e.to_string())?;
    let decoy_path = output::decoy_results_path(pin);
    let text = std::fs::read_to_string(&decoy_path)
        .map_err(|e| format!("cannot read {}: {e}", decoy_path.display()))?;
    let decoys = output::parse_psm_results(&text).map_err(|e| e.to_string())?;
    let groups = output::offset_fdr::groups_from_pin(pin, &targets, &decoys, fdr)
        .map_err(|e| format!("cannot read {}: {e}", pin.display()))?;
    let mut grouped = targets.clone();
    let counts = output::offset_fdr::apply_offset_fdr(&mut grouped, &decoys, &groups);
    log::info!(
        target: "strategy",
        "stage open: {} mass-offset groups ({} peaks, precision {:.4} Da)",
        counts.len(),
        groups.peaks,
        groups.precision
    );
    let mut rows = combine::stage_rows("open", pin, (&targets, &decoys), scans)?;
    for (row, psm) in rows.rows.iter_mut().zip(&rows.ids) {
        if let Some(p) = grouped.get(&psm.id).filter(|_| row.is_target) {
            row.accept_q = p.q_value;
        }
    }
    Ok(rows)
}

/// Runs the novo stage: the decoder sequences the spectra `stages` leave unexplained, its
/// candidates are written as a database and searched like any other stage, and the stage's PIN is
/// rescored. `Ok(None)` when nothing was left to sequence or the decoder proposed nothing.
///
/// The stage searches a database built from the spectra it is searched against. Its decoys are
/// built from that database by the run's own decoy strategy, so they are the reversals (or
/// shuffles) of sequences a spectrum already selected, while no spectrum selected them. Whether
/// the q-values this leaves are honest is a question for the entrapment gate, not for the code.
fn novo_stage(
    base: &Cli,
    sources: &ParamSources,
    (pin, database): (&Path, &Path),
    stages: &[StageRows],
    rescorer: &Rescorer,
    (scans, records): (&mut Scans, &mut StageRecords),
) -> Result<Option<StageRows>, String> {
    if base.add_entrapment {
        return Err(
            "the novo stage has no entrapment construction: its candidates come from the \
                    spectra, so no entrapment entry can be hit by a wrong one and the entrapment \
                    FDP of the combined table would read lower than it is"
                .to_string(),
        );
    }
    let settings = super::novo::settings(base.strategy.novo().flatten())?;
    let model = crate::search::novo::load(base)?;
    let explained = super::novo::explained(stages, scans, base.psm_fdr());
    let sequencing = super::novo::Sequencing {
        model: &model,
        explained: &explained,
        precursor_tol: base.precursor_tol,
        settings,
        ms_level: u32::from(base.ms_level),
        track_proposals: log::log_enabled!(log::Level::Debug),
    };
    log::info!(
        target: "strategy",
        "stage novo: sequencing the spectra of {} file(s) that the other stages leave unexplained \
         ({} are explained), up to {} candidates per spectrum, on {} threads",
        base.spectrum.len(),
        thousands(explained.len()),
        sequencing.settings.beam_width,
        base.threads
    );
    let sequenced = super::novo::sequence(&base.spectrum, &sequencing)?;
    log::info!(
        target: "strategy",
        "stage novo: sequenced {} unexplained spectra, {} of them with a candidate; {} distinct \
         sequences",
        thousands(sequenced.sequenced),
        thousands(sequenced.with_candidates),
        thousands(sequenced.sequences.len())
    );
    if sequenced.sequences.is_empty() {
        return Ok(None);
    }
    super::novo::write_database(database, &sequenced.sequences)?;
    let cli = novo_stage_cli(base, database, pin);
    crate::search::check_decoy_digest(&cli, database).map_err(|e| {
        format!("the de novo candidates cannot be searched with this run's decoys: {e}")
    })?;
    log::info!(target: "strategy", "stage novo: searching into {}", pin.display());
    let searched = crate::search::run(cli, sources.clone()).map_err(|e| e.to_string())?;
    collect(records, "novo", searched.records);
    let rows = rescore_stage("novo", pin, rescorer, scans).map_err(|e| e.to_string())?;
    log_novo_provenance(&rows, scans, &sequenced, base.psm_fdr());
    Ok(Some(rows))
}

/// Counts how many accepted rows of the novo stage carry a sequence the decoder proposed for their
/// own spectrum.
///
/// The candidate database is deduplicated across the whole run, so a spectrum can match a sequence
/// that another spectrum's beam proposed. Such a row is a database hit like any other, but nothing
/// about it says the decoder read this spectrum and wrote this sequence, which is what any estimate
/// built from the decoder's own choices rests on.
fn log_novo_provenance(
    rows: &StageRows,
    scans: &Scans,
    sequenced: &super::novo::Sequenced,
    fdr: f64,
) {
    if !log::log_enabled!(log::Level::Debug) {
        return;
    }
    let spectra = scans.by_number();
    let (mut own, mut elsewhere, mut first) = (0usize, 0usize, 0usize);
    for row in rows.rows.iter().filter(|r| r.is_target && r.q <= fdr) {
        let spectrum = spectra.get(&row.scan).copied().unwrap_or_default();
        match sequenced.rank_of(spectrum, &row.peptide) {
            Some(rank) => {
                own += 1;
                first += usize::from(rank == 0);
            }
            None => elsewhere += 1,
        }
    }
    log::debug!(
        target: "strategy",
        "stage novo: of {} accepted row(s), {} carry a sequence their own spectrum proposed ({} of \
         them its first candidate) and {} one proposed for another spectrum",
        thousands(own + elsewhere),
        thousands(own),
        thousands(first),
        thousands(elsewhere)
    );
}

/// The run of the novo stage: the main run's settings searched against the candidate database,
/// digested non-specifically, and with no de novo stage of its own.
///
/// A candidate has no enzyme sites to cut at, so requiring them would leave most of the database
/// unsearched. Non-specific digestion is what lifts that requirement, and it also enumerates every
/// sub-peptide of a candidate between `--min-length` and `--max-length`: the stage therefore scores
/// the decoder's sequences and their substrings, and draws its decoys from both.
fn novo_stage_cli(base: &Cli, database: &Path, pin: &Path) -> Cli {
    let mut c = stage_cli(base, StageOverride::default(), pin);
    c.database = Some(database.to_path_buf());
    c.enzyme_specificity = EnzymeSpecificity::NonSpecific;
    c.stage = None;
    c
}

/// `<main>.<stage>.pin` next to the main PIN.
fn stage_pin(main_pin: &Path, stage: &str) -> PathBuf {
    main_pin.with_extension(format!("{stage}.pin"))
}

/// `<main>.strategy.tsv` next to the main PIN.
fn combined_path(main_pin: &Path) -> PathBuf {
    main_pin.with_extension("strategy.tsv")
}

/// Removes the combined table that an earlier run left at `path`, so that a run without widen
/// stages does not sit next to a table from a different run. Returns whether one was removed.
fn retire_combined(path: &Path) -> Result<bool, Box<dyn std::error::Error>> {
    match std::fs::remove_file(path) {
        Ok(()) => {
            log::warn!(
                target: "strategy",
                "removed {}, the combined table of an earlier run; this run has no widen stage",
                path.display()
            );
            Ok(true)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(format!(
            "cannot remove the earlier combined table {}: {e}",
            path.display()
        )
        .into()),
    }
}

/// The rows of the main stage from the result files its run wrote with `--rescore`, which stay as
/// they are: for several input files they hold per-run q-values, and the stages are combined on
/// the pooled ones next to them.
fn rescored_main(pin: &Path, scans: &mut Scans) -> Result<StageRows, String> {
    let targets = pooled_results(&output::target_results_path(pin))?;
    let decoys = pooled_results(&output::decoy_results_path(pin))?;
    combine::stage_rows("main", pin, (&targets, &decoys), scans)
}

/// The PSMs of a result file by id, each with its pooled q-value.
fn pooled_results(path: &Path) -> Result<HashMap<String, PercolatorPsm>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let mut psms =
        output::parse_psm_results(&text).map_err(|e| format!("{}: {e}", path.display()))?;
    for p in psms.values_mut() {
        p.q_value = p.pooled_q_value.unwrap_or(p.q_value);
    }
    Ok(psms)
}

fn rescore_stage(
    name: &str,
    pin: &Path,
    rescorer: &Rescorer,
    scans: &mut Scans,
) -> Result<StageRows, Box<dyn std::error::Error>> {
    log::info!(target: "strategy", "stage {name}: rescoring {}", pin.display());
    let targets = output::run_percolator_pooled(&rescorer.memory, pin, &rescorer.args)?;
    let decoy_path = output::decoy_results_path(pin);
    let text = std::fs::read_to_string(&decoy_path)
        .map_err(|e| format!("cannot read {}: {e}", decoy_path.display()))?;
    let decoys = output::parse_psm_results(&text)?;
    Ok(combine::stage_rows(name, pin, (&targets, &decoys), scans)?)
}

/// Logs, per stage, the PSMs the stages so far accept at [`TABLE_FDR`] and what the stage adds.
fn log_table(stages: &[StageRows]) {
    log::info!(
        target: "strategy",
        "  stage        PSMs    added  vs prev  vs main conflicts"
    );
    let mut previous = 0usize;
    let mut main = 0usize;
    for (k, stage) in stages.iter().enumerate() {
        let Some(selection) = &stage.reached.table else {
            continue;
        };
        if k == 0 {
            main = selection.accepted;
            log::info!(
                target: "strategy",
                "  {:<9} {:>8}        -        -        - {:>9}",
                stage.name,
                thousands(selection.accepted),
                thousands(selection.conflicts)
            );
        } else {
            let step = arms::step(previous, main, selection);
            log::info!(
                target: "strategy",
                "  {:<9} {:>8} {:>+8} {:>+7.1} % {:>+7.1} % {:>9}",
                stage.name,
                thousands(step.accepted),
                step.added,
                step.vs_previous * 100.0,
                step.vs_base * 100.0,
                thousands(step.conflicts)
            );
        }
        previous = selection.accepted;
    }
}

#[cfg(test)]
#[path = "tests/driver.rs"]
mod tests;
