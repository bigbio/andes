//! Search strategies: the `tune` stage tunes the search on a sample of the first file and, with
//! the `widen` stages of the `advanced` preset, compares extra search arms on it with
//! the multi-arm selection; the driver runs the kept stages and combines their PSMs per scan.

use std::collections::HashMap;
use std::io::Write;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};

use model::spectrum::Spectrum;
use model::tolerance::{PrecursorTolerance, Tolerance};
use output::statistics::thousands;
use output::PercolatorPsm;
use scoring_crate::RankScorer;
use search::candidates::records::index_cache_path;
use search::fragments::index::{index_chunk_len, index_order_mass};
use search::engine::OpenSpectrumShortlists;
use search::psm::TopNQueue;
use search::{PreparedSearch, SearchIndex, SearchParams};

mod arms;
mod combine;
mod driver;
mod explain;
mod finish;
mod novo;
pub(crate) mod stages;
mod suggest;

pub(crate) use driver::{run, StageOverride};
pub(crate) use suggest::suggest;

const TOLERANCES_PPM: [f64; 4] = [5.0, 10.0, 20.0, 50.0];
const TOP_NS: [u32; 4] = [1, 2, 3, 5];
const OPTIMIZE_Q: f64 = 0.01;

/// Parts per million in one.
const PPM: f64 = 1e6;

/// Minimum peptide length of the semi-specific arms.
const SEMI_MIN_LENGTH: u32 = 6;

/// Number of enzymatic termini a semi-specific peptide needs.
const SEMI_TERMINI: u8 = 1;

/// Converts a fraction to a percentage.
const PERCENT: f64 = 100.0;

pub(crate) struct SampleRescorer {
    pub(crate) memory: output::MemLimit,
    pub(crate) args: Vec<String>,
    pub(crate) dir: PathBuf,
    /// Precursor-mass span of one fragment-index chunk of the sample search, in Da.
    pub(crate) span_da: f64,
}

/// What a `tune` stage chose: the main stage's search parameters, the arms its sample kept
/// after the base, in order, each with its search parameters, and the line of every arm it
/// compared.
#[derive(Debug, Clone)]
pub(crate) struct Tuned {
    pub(crate) main: SearchParams,
    pub(crate) kept: Vec<(String, SearchParams)>,
    pub(crate) decisions: Vec<Decision>,
    /// Spectra in the sample.
    pub(crate) spectra: usize,
}

impl Tuned {
    /// Moves the choice from the precursor calibration its sample was searched with to the run's
    /// (mass shift in ppm, tolerance): every stage takes the run's shift, and a stage that kept
    /// the sample's tolerance `sampled` takes the run's.
    pub(crate) fn recalibrate(
        &mut self,
        sampled: PrecursorTolerance,
        (shift_ppm, tolerance): (f64, PrecursorTolerance),
    ) {
        let kept = self.kept.iter_mut().map(|(_, p)| p);
        let compared = self.decisions.iter_mut().filter_map(|d| d.params.as_mut());
        for p in std::iter::once(&mut self.main).chain(kept).chain(compared) {
            p.precursor_mass_shift_ppm = shift_ppm;
            if p.precursor_tolerance == sampled {
                p.precursor_tolerance = tolerance;
            }
        }
    }
}

/// One arm the `tune` sample compared after the base.
#[derive(Debug, Clone)]
pub(crate) struct Decision {
    /// The name of the `widen` stage the arm stands for.
    pub(crate) stage: String,
    /// The arm's search parameters; `None` when it was not searched.
    pub(crate) params: Option<SearchParams>,
    pub(crate) kept: bool,
    /// What the sample showed, as the arm table prints it.
    pub(crate) note: String,
}

/// Tunes `params` on `sample` and sets them to the main stage's choice; with `arms`, the names of
/// the semi-specific and the tolerance stage, compares the arms on it. Returns what was chosen, or `None` when nothing could be scored.
#[allow(clippy::too_many_arguments)]
pub(crate) fn optimize_parameters(
    idx: &SearchIndex,
    scorer: &RankScorer,
    fragment_tol_da: f64,
    decoy_prefix: &str,
    index_path: &Path,
    params: &mut SearchParams,
    sample: &[Spectrum],
    rescorer: &SampleRescorer,
    arms: Option<[String; 2]>,
) -> Option<Tuned> {
    if sample.is_empty() {
        log::warn!("the sample is empty; keeping the resolved parameters");
        return None;
    }
    let base = params.clone();
    let resolved_top_n = base.top_n_psms_per_spectrum;
    let resolved_range = base.charge_range.clone();
    let mut prepared = match PreparedSearch::prepare_mmap(
        idx,
        &base,
        scorer,
        fragment_tol_da,
        decoy_prefix,
        index_path,
    ) {
        Ok(p) => p,
        Err(e) => {
            log::warn!("cannot prepare the sample search: {e}; keeping the resolved parameters");
            return None;
        }
    };
    let mut ordered = sample.to_vec();
    ordered.sort_by(|a, b| index_order_mass(a).total_cmp(&index_order_mass(b)));
    let sample = ordered.as_slice();
    log::info!("{} spectra sampled from the run", sample.len());
    let open_cache = OpenShortlistCache::default();

    struct Row {
        stage: &'static str,
        tol: Option<f64>,
        top_n: u32,
        range: RangeInclusive<u8>,
        targets: usize,
    }
    let mut rows: Vec<Row> = Vec::new();

    struct Best {
        key: (usize, bool, bool),
        params: SearchParams,
        targets: usize,
        top_n: u32,
        range: RangeInclusive<u8>,
    }
    let spectra = sample.len();
    let mut tol_results: Vec<(f64, usize)> = Vec::new();
    if base.open_search.is_none()
        && matches!(base.precursor_tolerance.left, Tolerance::Ppm(_))
        && matches!(base.precursor_tolerance.right, Tolerance::Ppm(_))
    {
        for &tol in &TOLERANCES_PPM {
            let mut p = base.clone();
            p.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(tol));
            let Some(targets) = evaluate(&mut prepared, sample, idx, &p, rescorer, &open_cache) else {
                continue;
            };
            rows.push(Row {
                stage: "tol",
                tol: Some(tol),
                top_n: resolved_top_n,
                range: resolved_range.clone(),
                targets,
            });
            tol_results.push((tol, targets));
        }
    }
    let wide_tol = arms::widest_within_noise(&tol_results, spectra);
    let stage1_params = match wide_tol {
        Some(tol) => {
            let mut p = base.clone();
            p.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(tol));
            p
        }
        None => base.clone(),
    };
    let tol_label = match wide_tol {
        Some(_) if arms.is_some() => widest_ppm(&base.precursor_tolerance).unwrap_or(f64::NAN),
        Some(tol) => tol,
        None => f64::NAN,
    };

    let mut top_ns: Vec<u32> = TOP_NS.to_vec();
    if !top_ns.contains(&resolved_top_n) {
        top_ns.push(resolved_top_n);
    }
    let mut ranges: Vec<RangeInclusive<u8>> = vec![resolved_range.clone()];
    if *resolved_range.start() != 2 || *resolved_range.end() != 3 {
        ranges.push(2..=3);
    }
    let mut best: Option<Best> = None;
    let mut resolved_row: Option<(SearchParams, usize)> = None;
    for &top_n in &top_ns {
        for range in &ranges {
            let mut p = stage1_params.clone();
            p.top_n_psms_per_spectrum = top_n;
            p.charge_range = range.clone();
            let Some(targets) = evaluate(&mut prepared, sample, idx, &p, rescorer, &open_cache) else {
                continue;
            };
            rows.push(Row {
                stage: "topN",
                tol: None,
                top_n,
                range: range.clone(),
                targets,
            });
            let resolved = top_n == resolved_top_n
                && *range.start() == *resolved_range.start()
                && *range.end() == *resolved_range.end();
            let key = (targets, top_n == resolved_top_n, resolved);
            if resolved {
                resolved_row = Some((p.clone(), targets));
            }
            if best.as_ref().is_none_or(|b| key > b.key) {
                best = Some(Best {
                    key,
                    params: p,
                    targets,
                    top_n,
                    range: range.clone(),
                });
            }
        }
    }

    log::info!("  stage  tol(ppm) topN charge   targets");
    for row in &rows {
        log::info!(
            "  {:>5} {:>8} {:>4} {:>2}..={:<2} {:>8}",
            row.stage,
            row.tol.map_or("-".to_string(), |t| format!("{t:.0}")),
            row.top_n,
            row.range.start(),
            row.range.end(),
            row.targets
        );
    }
    let Some(Best {
        params: best_params,
        targets: best_targets,
        top_n: best_top_n,
        range: best_range,
        ..
    }) = best
    else {
        log::warn!("no combination could be scored; keeping the resolved parameters");
        return None;
    };
    let (chosen, targets, top_n, range) = match resolved_row {
        Some((p, t)) if arms::within_noise(t, best_targets, spectra) => {
            (p, t, resolved_top_n, resolved_range.clone())
        }
        _ => (best_params, best_targets, best_top_n, best_range),
    };
    let mut chosen = chosen;
    if arms.is_some() {
        chosen.precursor_tolerance = base.precursor_tolerance;
    }
    log::info!(
        "chosen --precursor-tol {}{} --top-n {top_n} --charge {}..={} \
         ({targets} targets at q <= {OPTIMIZE_Q})",
        if tol_label.is_nan() {
            "resolved".to_string()
        } else {
            format!("{tol_label:.0} ppm")
        },
        if chosen.precursor_tolerance == base.precursor_tolerance {
            " (unchanged)"
        } else {
            ""
        },
        range.start(),
        range.end()
    );
    let search = SampleSearch {
        idx,
        scorer,
        fragment_tol_da,
        decoy_prefix,
        index_path,
        sample,
        rescorer,
        open_cache: &open_cache,
        precursors: std::cell::RefCell::default(),
    };
    if arms.is_some() {
        if let Some(wide) = wide_tol {
            log::info!(
                "the widest precursor tolerance within the sampling noise of the best is {wide:.0} \
                 ppm; the tolerance stage searches at least that"
            );
        }
    }
    let (kept, decisions) = match &arms {
        Some(names) => compare_arms(&search, &mut prepared, (&chosen, wide_tol), names),
        None => (Vec::new(), Vec::new()),
    };
    *params = chosen.clone();
    Some(Tuned {
        main: chosen,
        kept,
        decisions,
        spectra,
    })
}

/// Open-search shortlists built for the sample, keyed by the searched charge range.
#[derive(Default)]
struct OpenShortlistCache {
    by_charge: std::cell::RefCell<HashMap<(u8, u8), Vec<OpenSpectrumShortlists>>>,
}

/// A search of the sample and what it needs to prepare another candidate index.
struct SampleSearch<'a> {
    idx: &'a SearchIndex,
    scorer: &'a RankScorer,
    fragment_tol_da: f64,
    decoy_prefix: &'a str,
    index_path: &'a Path,
    sample: &'a [Spectrum],
    rescorer: &'a SampleRescorer,
    open_cache: &'a OpenShortlistCache,
    /// The number of each precursor of the sample (spectrum index, precursor m/z bits, charge),
    /// shared by every arm.
    precursors: std::cell::RefCell<HashMap<(usize, u64, u8), usize>>,
}

/// The sample's queues, the PIN written from them and the rescored targets.
type Rescored = (Vec<TopNQueue>, PathBuf, HashMap<String, PercolatorPsm>);

/// Searches the sample, sorted by precursor mass, in fragment-index chunks of at most
/// `rescorer.span_da`, writes the PIN and rescores it.
fn rescore(
    prepared: &mut PreparedSearch,
    sample: &[Spectrum],
    idx: &SearchIndex,
    params: &SearchParams,
    rescorer: &SampleRescorer,
    open_cache: &OpenShortlistCache,
) -> Result<Rescored, String> {
    let mut queues = Vec::with_capacity(sample.len());
    if params.open_search.is_some() {
        let key = (*params.charge_range.start(), *params.charge_range.end());
        if !open_cache.by_charge.borrow().contains_key(&key) {
            let shortlists = prepared.open_shortlists(sample, params);
            open_cache.by_charge.borrow_mut().insert(key, shortlists);
        }
        let cache = open_cache.by_charge.borrow();
        let Some(shortlists) = cache.get(&key) else {
            return Err("open-search shortlists are missing for the charge range".to_string());
        };
        let mut start = 0;
        while start < sample.len() {
            let rest = &sample[start..];
            let take = index_chunk_len(rest, index_order_mass, rescorer.span_da);
            queues.extend(prepared.run_chunk_open(
                &rest[..take],
                start,
                &shortlists[start..start + take],
                params,
            ));
            start += take;
        }
    } else {
        let mut start = 0;
        while start < sample.len() {
            let rest = &sample[start..];
            let take = index_chunk_len(rest, index_order_mass, rescorer.span_da);
            queues.extend(prepared.run_chunk_with_params(&rest[..take], start, params));
            start += take;
        }
    }
    prepared.sync_materialized_candidates();
    let pin = rescorer.dir.join("sample.pin");
    let cannot_write = |e: std::io::Error| format!("cannot write {}: {e}", pin.display());
    let mut file = std::io::BufWriter::new(std::fs::File::create(&pin).map_err(cannot_write)?);
    output::write_pin_to(
        &mut file,
        sample,
        &queues,
        &prepared.candidates,
        params,
        idx,
    )
    .map_err(cannot_write)?;
    file.flush().map_err(cannot_write)?;
    drop(file);
    let targets = output::run_percolator_pooled(&rescorer.memory, &pin, &rescorer.args)
        .map_err(|e| e.to_string())?;
    Ok((queues, pin, targets))
}

fn evaluate(
    prepared: &mut PreparedSearch,
    sample: &[Spectrum],
    idx: &SearchIndex,
    params: &SearchParams,
    rescorer: &SampleRescorer,
    open_cache: &OpenShortlistCache,
) -> Option<usize> {
    let (_, _, targets) =
        rescore(prepared, sample, idx, params, rescorer, open_cache).ok()?;
    Some(targets.values().filter(|p| p.q_value <= OPTIMIZE_Q).count())
}

/// The rescored target and decoy rows of one arm, each tied to its precursor in the sample: the
/// spectrum, its precursor m/z and the charge, as the PIN's scan and experimental mass.
fn arm_rows(
    prepared: &mut PreparedSearch,
    search: &SampleSearch,
    params: &SearchParams,
) -> Result<Vec<arms::ArmRow>, String> {
    let (queues, pin, targets) = rescore(
        prepared,
        search.sample,
        search.idx,
        params,
        search.rescorer,
        search.open_cache,
    )?;
    let decoy_path = output::decoy_results_path(&pin);
    let text = std::fs::read_to_string(&decoy_path)
        .map_err(|e| format!("cannot read {}: {e}", decoy_path.display()))?;
    let decoys = output::parse_psm_results(&text).map_err(|e| e.to_string())?;
    let mut emitted: HashMap<String, (usize, f64)> = HashMap::new();
    let mut precursors = search.precursors.borrow_mut();
    for (i, (spec, queue)) in search.sample.iter().zip(&queues).enumerate() {
        let psms = queue.clone().into_rank_sorted_vec();
        for (id, psm) in output::pin::emitted_spec_ids(spec, &psms, &prepared.candidates) {
            let calc_mass = prepared.candidates[psm.primary_candidate_idx() as usize]
                .peptide
                .mass();
            let precursor_mz = psm.precursor_mz_override.unwrap_or(spec.precursor_mz);
            let (dm, theo_mz) = output::pin::precursor_error(
                precursor_mz,
                f64::from(psm.charge_used),
                i32::from(psm.isotope_offset),
                calc_mass,
            );
            let next = precursors.len();
            let precursor = *precursors
                .entry((i, precursor_mz.to_bits(), psm.charge_used))
                .or_insert(next);
            emitted.insert(id, (precursor, dm / theo_mz * PPM));
        }
    }
    let mut rows = Vec::with_capacity(targets.len() + decoys.len());
    let mut unmatched = 0usize;
    for (psms, is_target) in [(&targets, true), (&decoys, false)] {
        for p in psms.values() {
            match emitted.get(&p.psm_id) {
                Some(&(scan, error_ppm)) => rows.push(arms::ArmRow {
                    scan,
                    q: p.q_value,
                    is_target,
                    peptide: p.peptide.clone(),
                    error_ppm,
                    accept_q: 0.0,
                }),
                None => unmatched += 1,
            }
        }
    }
    if unmatched > 0 {
        return Err(format!(
            "{} rescored rows name no spectrum of the sample",
            thousands(unmatched)
        ));
    }
    Ok(rows)
}

/// The widest side of a precursor tolerance in ppm; `None` when a side is not in ppm.
fn widest_ppm(tolerance: &PrecursorTolerance) -> Option<f64> {
    match (tolerance.left, tolerance.right) {
        (Tolerance::Ppm(left), Tolerance::Ppm(right)) => Some(left.max(right)),
        _ => None,
    }
}

/// The semi-specific arm: at most [`SEMI_TERMINI`] enzymatic termini and a minimum length of at
/// most [`SEMI_MIN_LENGTH`]; the reason it is not searched when that is the base's space already.
fn semi_arm(chosen: &SearchParams) -> (SearchParams, Option<&'static str>) {
    let mut semi = chosen.clone();
    semi.num_tolerable_termini = semi.num_tolerable_termini.min(SEMI_TERMINI);
    semi.min_length = semi.min_length.min(SEMI_MIN_LENGTH);
    let skip = (semi.num_tolerable_termini == chosen.num_tolerable_termini
        && semi.min_length == chosen.min_length)
        .then_some("the base already searches this space");
    (semi, skip)
}

/// The tolerance arm: `current` with the wider of the precursor tolerance the accepted PSMs of
/// `selection` ask for ([`arms::derived_tolerance`], never narrower than the base `chosen`) and
/// `wide_ppm`, the widest tolerance within the sampling noise of the best on the sample; the
/// reason it is not searched when that is not wider than `current`'s tolerance.
fn tolerance_arm(
    current: &SearchParams,
    chosen: &SearchParams,
    selection: &arms::Selection,
    wide_ppm: Option<f64>,
) -> Result<(SearchParams, f64), String> {
    let (Some(now), Some(floor)) = (
        widest_ppm(&current.precursor_tolerance),
        widest_ppm(&chosen.precursor_tolerance),
    ) else {
        return Err("the tolerance is not in ppm".to_string());
    };
    let derived = arms::derived_tolerance(&selection.errors_ppm, floor);
    let observed = match &derived {
        Some(d) => format!(
            "the {:.0}th percentile of |precursor error| of {} accepted PSMs is {:.2} ppm",
            arms::ERROR_QUANTILE * PERCENT,
            thousands(selection.errors_ppm.len()),
            d.quantile_ppm
        ),
        None => format!(
            "{} accepted PSMs, fewer than the {} the precursor error is measured on",
            thousands(selection.errors_ppm.len()),
            arms::MIN_ERROR_PSMS
        ),
    };
    let Some(tolerance_ppm) = derived
        .map(|d| d.tolerance_ppm)
        .into_iter()
        .chain(wide_ppm)
        .max_by(f64::total_cmp)
    else {
        return Err(observed);
    };
    if tolerance_ppm <= now {
        return Err(format!(
            "{observed}; {tolerance_ppm:.0} ppm is not wider than the {now:.0} ppm searched"
        ));
    }
    log::info!("{observed}; the tolerance arm searches {tolerance_ppm:.0} ppm");
    let mut wide = current.clone();
    wide.precursor_tolerance = PrecursorTolerance::symmetric(Tolerance::Ppm(tolerance_ppm));
    Ok((wide, tolerance_ppm))
}

fn log_step(name: &str, setup: &str, step: &arms::Step, base: bool) {
    let pct = |f: f64| format!("{:+.1} %", f * PERCENT);
    log::info!(
        "  {name:<3} {setup:<28} {:>8} {:>8} {:>8} {:>8} {:>9} {:>4}",
        thousands(step.accepted),
        if base {
            "-".to_string()
        } else {
            format!("{:+}", step.added)
        },
        if base {
            "-".to_string()
        } else {
            pct(step.vs_previous)
        },
        if base {
            "-".to_string()
        } else {
            pct(step.vs_base)
        },
        thousands(step.conflicts),
        if base || step.kept { "yes" } else { "no" }
    );
}

fn log_skip(name: &str, setup: &str, why: &str) {
    log::info!("  {name:<3} {setup:<28} not searched: {why}");
}

/// The sample line of a searched arm, as the strategy file records it.
fn step_note(step: &arms::Step) -> String {
    format!(
        "{} PSMs on the sample, {:+} ({:+.1} %) over the kept set",
        thousands(step.accepted),
        step.added,
        step.vs_previous * PERCENT
    )
}

/// The arms kept so far, merged by the multi-arm selection.
struct Cascade {
    kept: Vec<Vec<arms::ArmRow>>,
    names: Vec<&'static str>,
    /// The stage name and search parameters of each kept arm after the base.
    params: Vec<(String, SearchParams)>,
    base: usize,
    /// The selection over the kept arms.
    last: arms::Selection,
    decisions: Vec<Decision>,
}

impl Cascade {
    /// Adds the arm when it adds at least [`arms::MIN_ARM_GAIN`] of the kept set, or always with
    /// `always`, logs its line and returns whether it was kept.
    fn add(
        &mut self,
        name: &'static str,
        setup: &str,
        rows: Vec<arms::ArmRow>,
        (stage, params, always): (&str, &SearchParams, bool),
    ) -> bool {
        self.kept.push(rows);
        let sets: Vec<&[arms::ArmRow]> = self.kept.iter().map(Vec::as_slice).collect();
        let selection = arms::select(&sets, OPTIMIZE_Q);
        let mut step = arms::step(self.last.accepted, self.base, &selection);
        step.kept = step.kept || always;
        log_step(name, setup, &step, false);
        let why = if step.kept && step.vs_previous < arms::MIN_ARM_GAIN {
            "kept: the combiner decides per scan"
        } else if step.kept {
            "kept"
        } else {
            "not kept: adds less than 0.5 %"
        };
        self.decisions.push(Decision {
            stage: stage.to_string(),
            params: Some(params.clone()),
            kept: step.kept,
            note: format!("{}; {why}", step_note(&step)),
        });
        if step.kept {
            self.names.push(name);
            self.params.push((stage.to_string(), params.clone()));
            self.last = selection;
        } else {
            self.kept.pop();
        }
        step.kept
    }

    /// Logs an arm that is not searched and records it.
    fn skip(&mut self, name: &str, stage: &str, setup: &str, why: &str) {
        log_skip(name, setup, why);
        self.decisions.push(Decision {
            stage: stage.to_string(),
            params: None,
            kept: false,
            note: format!("not searched: {why}"),
        });
    }

    /// Logs the kept arms and returns them after the base, with the line of every arm.
    fn finish(self) -> (Vec<(String, SearchParams)>, Vec<Decision>) {
        let how = if self.params.is_empty() {
            "the run searches with the base configuration A1"
        } else {
            "the run searches each kept arm and combines them per scan"
        };
        log::info!(
            "arms kept: {} ({} PSMs at an estimated FDR of {OPTIMIZE_Q}); {how}",
            self.names.join(", "),
            thousands(self.last.accepted)
        );
        (self.params, self.decisions)
    }
}

/// Searches and adds the tolerance arm A3, the widen stage `stage`, on top of `current` (the last
/// kept arm, searched with `prepared`), or logs why it is not searched. The arm is kept whenever it is searched: the run's
/// combiner decides per scan.
fn tolerance_step(
    cascade: &mut Cascade,
    search: &SampleSearch,
    prepared: &mut PreparedSearch,
    (current, current_name): (&SearchParams, &str),
    (chosen, wide_ppm): (&SearchParams, Option<f64>),
    stage: &str,
) {
    match tolerance_arm(current, chosen, &cascade.last, wide_ppm) {
        Err(why) => cascade.skip("A3", stage, &format!("{current_name} + tolerance"), &why),
        Ok((wide, ppm)) => {
            let setup = format!("{current_name} + {ppm:.0} ppm");
            match arm_rows(prepared, search, &wide) {
                Ok(rows) => {
                    cascade.add("A3", &setup, rows, (stage, &wide, true));
                }
                Err(e) => {
                    log::warn!("cannot rescore arm A3: {e}; the arm is not compared");
                    cascade.skip("A3", stage, &setup, "the sample could not be rescored");
                }
            }
        }
    }
}

/// Searches the extra arms on the sample after the base configuration `chosen`, merges them with
/// the multi-arm selection and logs, per arm, the PSMs it adds at the estimated FDR of
/// [`OPTIMIZE_Q`]: A2 is semi-specific ([`semi_arm`]), kept when it adds at least
/// [`arms::MIN_ARM_GAIN`] of A1; A3 widens the precursor tolerance of the last kept arm to what
/// the accepted PSMs ask for or `wide_ppm` ([`tolerance_arm`]), and is kept whenever it is
/// searched. The arms stand for the strategy's widen stages `semi_stage` and `tolerance_stage`. The
/// run's search parameters do not change.
fn compare_arms(
    search: &SampleSearch,
    prepared: &mut PreparedSearch,
    (chosen, wide_ppm): (&SearchParams, Option<f64>),
    [semi_stage, tolerance_stage]: &[String; 2],
) -> (Vec<(String, SearchParams)>, Vec<Decision>) {
    if chosen.open_search.is_some() || chosen.dia {
        return (Vec::new(), Vec::new());
    }
    let base_rows = match arm_rows(prepared, search, chosen) {
        Ok(rows) => rows,
        Err(e) => {
            log::warn!("cannot rescore the base arm: {e}; the arms are not compared");
            return (Vec::new(), Vec::new());
        }
    };
    let base = arms::select(&[&base_rows], OPTIMIZE_Q);
    log::info!(
        "  arm setup                           PSMs    added  vs prev  vs base conflicts kept"
    );
    log_step("A1", "base", &arms::step(0, base.accepted, &base), true);
    let mut cascade = Cascade {
        kept: vec![base_rows],
        names: vec!["A1"],
        params: Vec::new(),
        base: base.accepted,
        last: base,
        decisions: Vec::new(),
    };
    let (semi, semi_skip) = semi_arm(chosen);
    let semi_setup = format!("semi-specific, min length {}", semi.min_length);
    let mut semi_index: Option<PreparedSearch> = None;
    if let Some(why) = semi_skip {
        cascade.skip("A2", semi_stage, &semi_setup, why);
    } else {
        'semi: {
            let path = index_cache_path(
                search.idx,
                &semi,
                search.index_path.parent().unwrap_or_else(|| Path::new(".")),
            );
            let mut semi_prepared = match PreparedSearch::prepare_mmap(
                search.idx,
                &semi,
                search.scorer,
                search.fragment_tol_da,
                search.decoy_prefix,
                &path,
            ) {
                Ok(p) => p,
                Err(e) => {
                    log::warn!("cannot prepare arm A2: {e}; the arm is not compared");
                    cascade.skip(
                        "A2",
                        semi_stage,
                        &semi_setup,
                        "its index could not be prepared",
                    );
                    break 'semi;
                }
            };
            let rows = match arm_rows(&mut semi_prepared, search, &semi) {
                Ok(rows) => rows,
                Err(e) => {
                    log::warn!("cannot rescore arm A2: {e}; the arm is not compared");
                    cascade.skip(
                        "A2",
                        semi_stage,
                        &semi_setup,
                        "the sample could not be rescored",
                    );
                    break 'semi;
                }
            };
            if cascade.add("A2", &semi_setup, rows, (semi_stage, &semi, false)) {
                semi_index = Some(semi_prepared);
            }
        }
    }
    match semi_index.as_mut() {
        Some(p) => tolerance_step(
            &mut cascade,
            search,
            p,
            (&semi, "A2"),
            (chosen, wide_ppm),
            tolerance_stage,
        ),
        None => tolerance_step(
            &mut cascade,
            search,
            prepared,
            (chosen, "A1"),
            (chosen, wide_ppm),
            tolerance_stage,
        ),
    }
    cascade.finish()
}

/// `andes strategy`: `show` logs the stages of a preset or a strategy file as written,
/// `explain` what each stage of a past run won, and `suggest` (run by `suggest`, which reads
/// the search options) writes the strategy a tune stage chooses.
pub(crate) fn run_command(
    cmd: crate::cli::StrategyCommand,
    suggest: impl FnOnce(crate::cli::StrategySuggestArgs) -> Result<(), Box<dyn std::error::Error>>,
) -> Result<(), Box<dyn std::error::Error>> {
    match cmd {
        crate::cli::StrategyCommand::Suggest(args) => suggest(args),
        crate::cli::StrategyCommand::Explain(args) => {
            for line in explain::explain(&args.table, args.psm_fdr)? {
                log::info!(target: "strategy", "{line}");
            }
            Ok(())
        }
        crate::cli::StrategyCommand::Show(args) => {
            let strategy = match stages::preset(args.strategy.trim()) {
                Some(p) => p,
                None => stages::read(Path::new(&args.strategy))?,
            };
            for line in strategy.describe() {
                log::info!(target: "strategy", "{line}");
            }
            if let Err(e) = strategy.check_runnable() {
                log::warn!(target: "strategy", "{e}");
            }
            if let Some(w) = strategy.warning() {
                log::warn!(target: "strategy", "{w}");
            }
            Ok(())
        }
    }
}

#[cfg(test)]
#[path = "strategy/tests/tuned.rs"]
mod tuned_tests;
