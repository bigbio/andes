//! Percolator models of cross-link spectrum matches, one per group of link classes, shared by
//! `andes --xl --rescore` (one search) and `andes cohort xl-fdr` (the runs of a project). Every
//! model is the mean of `RESCORE_ENSEMBLE_SIZE` seeded Percolator runs, each trained on all
//! rows of the pooled PINs, and replaces the score of its own classes only; the q-values stay
//! the class-wise TT/TD/DD estimates of `xl::fdr`.

use std::collections::HashMap;
use std::error::Error;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use output::statistics::thousands;
use search::crosslinks::{XlPeptide, XlSpectrumResult};
use search::PreparedSearch;
use xl::decoy::PairClass;
use xl::rollup::LinkClass;

use crate::cli::Cli;
use crate::xl::fdr::XlRun;

/// Decoy rows (TD and DD) the pooled PIN needs before a model is trained on it: the engine
/// rescales each of its `RESCORE_FOLDS` cross-validation folds by that fold's own decoys and
/// fails with fewer than `MIN_FOLD_DECOYS` in one. Every model trains on all rows, whatever
/// their link class, so the count is over the whole pool. Folds are assigned by spectrum, so a
/// pool at this count can still fail; the engine's error then keeps the pair score too.
pub(crate) const MIN_POOL_DECOYS: usize = output::RESCORE_FOLDS * output::MIN_FOLD_DECOYS;

/// Seeded Percolator runs (ensemble members) whose scores are averaged into the score of one
/// cross-link rescoring model: member `i` trains with the base seed plus `i`, on the same
/// pooled PIN, and a row's score is the mean of the members' scores for it.
pub(crate) const RESCORE_ENSEMBLE_SIZE: usize = 10;

/// Proteins a peptide's near-copies are collected for, at most, unless a CSM lists as many
/// for one of its peptides: `flag_ambiguous` then raises the cap above the most any CSM lists,
/// so that the listed proteins alone cannot fill it and hide an unlisted copy.
pub(crate) const NEAR_COPY_CAP: usize = 64;

/// The `score_source` of a row scored by a rescoring model.
pub(crate) const PERCOLATOR_SOURCE: &str = "percolator";

/// The `score_source` of a row that keeps the search's pair score.
pub(crate) const PAIR_SOURCE: &str = "pair";

/// A CSM as rescoring sees it, from a search or from a CSM table.
pub(crate) trait Rescorable {
    /// The index of the PIN its row is in and its `SpecId` there.
    fn key(&self) -> (usize, &str);
    fn link(&self) -> LinkClass;
    fn set_link(&mut self, link: LinkClass);
    fn class(&self) -> PairClass;
    /// Its two peptides (bare, I read as L) and the accessions each lists, for the near-copy
    /// check; empty when unknown.
    fn sides(&self) -> [(&[u8], &[String]); 2];
    /// Replace its score with a model's: `-inf` for a row the model left without a score,
    /// which then gets no q-value and is not counted in its class (`crate::xl::fdr::levels_of`).
    fn set(&mut self, score: f64);
}

/// One rescoring model (an ensemble of `RESCORE_ENSEMBLE_SIZE` Percolator runs): the link
/// classes it scores, the PIN features it leaves out and what the log calls its classes.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ClassModel {
    pub(crate) classes: Vec<LinkClass>,
    pub(crate) dropped: Vec<&'static str>,
    pub(crate) what: &'static str,
}

/// The models of `pins`: intra-protein links with every feature, then, with `inter`, the
/// inter-links without the gap to the next candidate pair. Every model trains on the
/// fragment-evidence columns (`xl::fragments::FEATURES`). When a PIN carries fragment-intensity
/// features (`--predict ms2`), `InterAmbiguous` gets a model of its own without them too: a
/// peptide's fragment intensities confirm the peptide but not which of its near-identical
/// proteins it came from, which is what the class is uncertain about. Homotypic links are in
/// no model and keep the pair score.
pub(crate) fn class_models(
    pins: &[PathBuf],
    inter: bool,
) -> Result<Vec<ClassModel>, Box<dyn Error>> {
    use LinkClass::{Inter, InterAmbiguous, Intra};
    let mut models = vec![ClassModel {
        classes: vec![Intra],
        dropped: Vec::new(),
        what: "intra-protein links",
    }];
    if !inter {
        return Ok(models);
    }
    let gap = crate::xl::fdr::GAP_FEATURES.to_vec();
    let mut any_ms2 = false;
    for pin in pins.iter().filter(|p| p.exists()) {
        any_ms2 |= has_ms2(&pin_header(pin)?);
    }
    if !any_ms2 {
        models.push(ClassModel {
            classes: vec![Inter, InterAmbiguous],
            dropped: gap,
            what: "inter-links",
        });
        return Ok(models);
    }
    let mut without = gap.clone();
    without.extend(crate::xl::ms2::FEATURES);
    models.push(ClassModel {
        classes: vec![Inter],
        dropped: gap,
        what: "inter-links",
    });
    models.push(ClassModel {
        classes: vec![InterAmbiguous],
        dropped: without,
        what: "ambiguous inter-links",
    });
    Ok(models)
}

/// Where a column of the pooled PIN comes from in one run's PIN: one of its own columns, or a
/// fill value for a column that run's PIN does not have.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum PinColumn {
    At(usize),
    Fill(f64),
}

pub(crate) fn pin_header(pin: &Path) -> Result<Vec<String>, Box<dyn Error>> {
    let mut line = String::new();
    BufReader::new(
        std::fs::File::open(pin).map_err(|e| format!("cannot read {}: {e}", pin.display()))?,
    )
    .read_line(&mut line)?;
    Ok(line
        .trim_end_matches(['\n', '\r'])
        .split('\t')
        .map(str::to_string)
        .collect())
}

fn has_ms2(header: &[String]) -> bool {
    header
        .iter()
        .any(|c| crate::xl::ms2::FEATURES.contains(&c.as_str()))
}

/// The columns of the pooled PIN: those of a run whose PIN has the fragment-intensity features
/// (the runs of an MS-cleavable linker searched with `--predict ms2`), else those of the first.
pub(crate) fn pin_reference(headers: &[Vec<String>]) -> Vec<String> {
    headers
        .iter()
        .find(|h| has_ms2(h))
        .or(headers.first())
        .cloned()
        .unwrap_or_default()
}

/// For each column of `reference`, where the PIN with `header` holds it. A PIN that lacks
/// exactly the fragment-intensity columns (a non-cleavable linker's run, which never has them)
/// gets them as missing; any other difference is `None`.
pub(crate) fn pin_columns(reference: &[String], header: &[String]) -> Option<Vec<PinColumn>> {
    if header == reference {
        return Some((0..header.len()).map(PinColumn::At).collect());
    }
    let feature = |c: &str| crate::xl::ms2::FEATURES.iter().position(|f| *f == c);
    let rest: Vec<&String> = reference.iter().filter(|c| feature(c).is_none()).collect();
    if has_ms2(header)
        || rest.len() != header.len()
        || rest.iter().zip(header).any(|(a, b)| *a != b)
    {
        return None;
    }
    let mut j = 0;
    Some(
        reference
            .iter()
            .map(|c| match feature(c) {
                Some(k) => PinColumn::Fill(crate::xl::ms2::MISSING[k]),
                None => {
                    j += 1;
                    PinColumn::At(j - 1)
                }
            })
            .collect(),
    )
}

fn has_fragment_evidence(header: &[String]) -> bool {
    header
        .iter()
        .any(|c| crate::xl::fragments::FEATURES.contains(&c.as_str()))
}

/// Why `pin`, with the columns `header`, cannot join a pool whose columns are those of
/// `reference_pin`. A PIN without the fragment-evidence columns, when the other has them, was
/// written by an andes version before them; its rows have no such evidence to fill in, so the
/// remedy is to search that run again.
fn column_mismatch(
    pin: &Path,
    header: &[String],
    reference_pin: &Path,
    reference: &[String],
) -> String {
    let older = match (
        has_fragment_evidence(header),
        has_fragment_evidence(reference),
    ) {
        (false, true) => Some(pin),
        (true, false) => Some(reference_pin),
        _ => None,
    };
    match older {
        Some(older) => format!(
            "{}: the cross-link PIN has no fragment-evidence columns ({} and the others), which \
             the other runs' PINs have; it was written by an earlier andes version, so search \
             that run again with this version to pool it",
            older.display(),
            crate::xl::fragments::FEATURES[0]
        ),
        None => format!(
            "{}: its PIN columns differ from {}; search all runs with the same andes version",
            pin.display(),
            reference_pin.display()
        ),
    }
}

/// How the PINs of a pool line up: the pooled columns, where each PIN holds each of them, and
/// how many PINs fill the fragment-intensity columns as missing.
struct PoolLayout {
    reference: Vec<String>,
    maps: Vec<Vec<PinColumn>>,
    filled: usize,
}

fn pool_layout(pins: &[PathBuf]) -> Result<PoolLayout, Box<dyn Error>> {
    let headers: Vec<Vec<String>> = pins
        .iter()
        .map(|p| pin_header(p))
        .collect::<Result<_, _>>()?;
    let reference = pin_reference(&headers);
    let reference_pin = headers
        .iter()
        .position(|h| *h == reference)
        .map_or(&pins[0], |i| &pins[i]);
    let mut maps = Vec::with_capacity(pins.len());
    for (pin, header) in pins.iter().zip(&headers) {
        maps.push(
            pin_columns(&reference, header)
                .ok_or_else(|| column_mismatch(pin, header, reference_pin, &reference))?,
        );
    }
    let filled = maps
        .iter()
        .filter(|m| m.iter().any(|c| matches!(c, PinColumn::Fill(_))))
        .count();
    Ok(PoolLayout {
        reference,
        maps,
        filled,
    })
}

/// The pooled PIN as written: each pooled `SpecId` with its PIN's index and own `SpecId`, and
/// the number of rows and of decoy rows.
struct Pooled {
    key_of: HashMap<String, (usize, String)>,
    rows: usize,
    decoys: usize,
}

/// Write the rows of every PIN of `pins` to `out`, without the `dropped` features. A row of
/// PIN k gets the `SpecId` `{k}|{SpecId}` and the `FileName` `{k}|{FileName}`, keeps its
/// `ExpMass`, and gets a running `ScanNr`: each row of a cross-link PIN is one spectrum, and
/// the engine competes targets with decoys and assigns folds by (file, scan, mass), with the
/// scan read as a 32-bit number, so the running number keeps every spectrum apart even when
/// one search read several files with the same scan numbers.
fn pool_pins(
    pins: &[PathBuf],
    layout: &PoolLayout,
    dropped: &[&str],
    out: &Path,
) -> Result<Pooled, Box<dyn Error>> {
    let reference = &layout.reference;
    let pos = |c: &str| reference.iter().position(|x| x == c);
    let need = |c: &str| pos(c).ok_or_else(|| format!("{}: no `{c}` column", pins[0].display()));
    let (si, sc, la) = (need("SpecId")?, need("ScanNr")?, need("Label")?);
    let file = pos("FileName");
    let keep: Vec<usize> = (0..reference.len())
        .filter(|&i| !dropped.contains(&reference[i].as_str()))
        .collect();
    let mut w = std::io::BufWriter::new(
        std::fs::File::create(out).map_err(|e| format!("cannot write {}: {e}", out.display()))?,
    );
    let cols: Vec<&str> = keep.iter().map(|&i| reference[i].as_str()).collect();
    writeln!(w, "{}", cols.join("\t"))?;
    let mut pooled = Pooled {
        key_of: HashMap::new(),
        rows: 0,
        decoys: 0,
    };
    for (k, pin) in pins.iter().enumerate() {
        let map = &layout.maps[k];
        let own = |i: usize| match map[i] {
            PinColumn::At(j) => Ok(j),
            PinColumn::Fill(_) => Err(format!("{}: `{}` is missing", pin.display(), reference[i])),
        };
        let (psi, psc, pla) = (own(si)?, own(sc)?, own(la)?);
        let pfile = file.map(own).transpose()?;
        let mut lines = BufReader::new(
            std::fs::File::open(pin).map_err(|e| format!("cannot read {}: {e}", pin.display()))?,
        )
        .lines();
        lines.next().transpose()?;
        for line in lines {
            let line = line?;
            let mut f: Vec<String> = line.split('\t').map(str::to_string).collect();
            if f.len() <= psi.max(psc).max(pla) {
                return Err(
                    format!("{}: a row has fewer columns than the header", pin.display()).into(),
                );
            }
            pooled.rows += 1;
            let scan = u32::try_from(pooled.rows)
                .map_err(|_| "more pooled PIN rows than a 32-bit scan number can count")?;
            if f[pla].trim() == "-1" {
                pooled.decoys += 1;
            }
            let id = format!("{k}|{}", f[psi]);
            let spec_id = std::mem::replace(&mut f[psi], id.clone());
            f[psc] = scan.to_string();
            if let Some(j) = pfile.filter(|&j| j < f.len()) {
                f[j] = format!("{k}|{}", f[j]);
            }
            pooled.key_of.insert(id, (k, spec_id));
            let cols: Vec<String> = keep
                .iter()
                .filter_map(|&i| match map[i] {
                    PinColumn::At(j) => f.get(j).cloned(),
                    PinColumn::Fill(v) => Some(format!("{v:.5}")),
                })
                .collect();
            writeln!(w, "{}", cols.join("\t"))?;
        }
    }
    w.flush()?;
    Ok(pooled)
}

/// Where and how the models run.
pub(crate) struct RescoreRun<'a> {
    pub(crate) backend: &'a output::PercolatorBackend,
    /// Arguments passed to every Percolator run, without a seed: each ensemble member gets
    /// its own.
    pub(crate) extra: &'a [String],
    /// Seed of the first ensemble member; member `i` uses this seed plus `i` ([`member_seeds`]).
    pub(crate) seed: u64,
    /// A directory for the pooled PINs and Percolator's result files.
    pub(crate) dir: &'a Path,
    /// The log target of the lines written.
    pub(crate) target: &'static str,
    /// What to try when the engine cannot train a model, for the warning that says so.
    pub(crate) remedy: &'static str,
}

/// The seeds of the ensemble members whose first seed is `base`, itself a seed the engine
/// accepts (1 to `output::PERCOLATOR_MAX_SEED`; `--rescore-seed` and [`search_seed`] check
/// it): `base`, `base + 1`, ..., continuing at 1 after `output::PERCOLATOR_MAX_SEED`.
pub(crate) fn member_seeds(base: u64) -> impl Iterator<Item = u64> {
    let max = output::PERCOLATOR_MAX_SEED;
    debug_assert!(
        (1..=max).contains(&base),
        "base seed {base} outside 1..={max}"
    );
    (0..RESCORE_ENSEMBLE_SIZE as u64).map(move |i| (base - 1 + i) % max + 1)
}

/// The seeds `seeds` for the log, as runs of consecutive seeds: `42..51`, or
/// `19995..20000, 1..4` where they continue at 1.
fn seed_runs(seeds: &[u64]) -> String {
    let mut runs: Vec<(u64, u64)> = Vec::new();
    for &s in seeds {
        match runs.last_mut() {
            Some((_, last)) if *last + 1 == s => *last = s,
            _ => runs.push((s, s)),
        }
    }
    runs.iter()
        .map(|&(a, b)| {
            if a == b {
                a.to_string()
            } else {
                format!("{a}..{b}")
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// The engine arguments of the ensemble member with `seed`: `extra` with any seed it holds
/// replaced by `--seed <seed>`.
fn member_args(extra: &[String], seed: u64) -> Vec<String> {
    let mut args = extra.to_vec();
    crate::dia::study::set_seed(&mut args, seed);
    args
}

/// The score of every row that the Percolator run with `seed` scored in the pooled PIN `pin`,
/// targets and decoys, by pooled `SpecId`. Both result files are read before it returns, so the
/// next member's run can write over them.
fn run_model(run: &RescoreRun<'_>, pin: &Path, seed: u64) -> Result<HashMap<String, f64>, String> {
    let args = member_args(run.extra, seed);
    let mut scored =
        output::run_percolator_pooled(run.backend, pin, &args).map_err(|e| format!("{e}"))?;
    let decoys = output::decoy_results_path(pin);
    let text = std::fs::read_to_string(&decoys)
        .map_err(|e| format!("cannot read {}: {e}", decoys.display()))?;
    scored.extend(output::parse_psm_results(&text).map_err(|e| format!("{e}"))?);
    Ok(scored
        .into_iter()
        .filter_map(|(id, psm)| psm.score.map(|s| (id, s)))
        .collect())
}

/// The ensemble score of every row of the pooled PIN `pin`: `member(pin, seed)` runs once for
/// each seed of [`member_seeds`]`(base)`, one after the other, and a row gets the mean of the
/// members' scores when every member scored it, no score otherwise. The first member that fails
/// fails the ensemble, with its seed in the error: a mean of fewer members is never used.
fn ensemble_scores<F>(pin: &Path, base: u64, member: &mut F) -> Result<HashMap<String, f64>, String>
where
    F: FnMut(&Path, u64) -> Result<HashMap<String, f64>, String>,
{
    let mut sums: HashMap<String, (f64, usize)> = HashMap::new();
    for seed in member_seeds(base) {
        let scored = member(pin, seed).map_err(|e| format!("seed {seed}: {e}"))?;
        for (id, s) in scored {
            let e = sums.entry(id).or_insert((0.0, 0));
            e.0 += s;
            e.1 += 1;
        }
    }
    Ok(sums
        .into_iter()
        .filter(|(_, (_, n))| *n == RESCORE_ENSEMBLE_SIZE)
        .map(|(id, (sum, _))| (id, sum / RESCORE_ENSEMBLE_SIZE as f64))
        .collect())
}

/// The classes of `model` that have a target-target row among `rows`: a class without one has
/// nothing to accept and keeps the pair score, with one line in the log when it has rows.
fn classes_with_targets<R: Rescorable>(
    rows: &[R],
    model: &ClassModel,
    target: &'static str,
) -> Vec<LinkClass> {
    let mut with = Vec::new();
    for &l in &model.classes {
        let n = rows.iter().filter(|r| r.link() == l).count();
        if rows
            .iter()
            .any(|r| r.link() == l && r.class() == PairClass::TT)
        {
            with.push(l);
        } else if n > 0 {
            log::info!(
                target: target,
                "no target-target {} CSMs; their {} CSMs keep the pair score",
                l.name(),
                thousands(n)
            );
        }
    }
    with
}

/// Replace the pair score of the rows of each model's classes with the score of that model:
/// the mean of `RESCORE_ENSEMBLE_SIZE` Percolator runs with the seeds of
/// [`member_seeds`]`(run.seed)`, each trained on every row of `pins` (pooled, its `dropped`
/// features left out), so that their q-values use the evidence of every CSM. A row that not
/// every member scored gets `-inf`, no q-value, and is not counted in its class's FDR
/// (`crate::xl::fdr::levels_of`). Every row keeps the pair score, with one
/// line in the log, when a PIN is missing or the pool has fewer than `MIN_POOL_DECOYS` decoys;
/// a model's classes keep it, with a warning, when Percolator cannot train one of its members.
pub(crate) fn rescore_classes<R: Rescorable>(
    pins: &[PathBuf],
    rows: &mut [R],
    models: &[ClassModel],
    run: &RescoreRun<'_>,
) -> Result<(), Box<dyn Error>> {
    rescore_classes_with(pins, rows, models, run, &mut |pin, seed| {
        run_model(run, pin, seed)
    })
}

/// [`rescore_classes`] with `member(pin, seed)` as the Percolator run of one ensemble member.
fn rescore_classes_with<R, F>(
    pins: &[PathBuf],
    rows: &mut [R],
    models: &[ClassModel],
    run: &RescoreRun<'_>,
    member: &mut F,
) -> Result<(), Box<dyn Error>>
where
    R: Rescorable,
    F: FnMut(&Path, u64) -> Result<HashMap<String, f64>, String>,
{
    let target = run.target;
    let wanted: Vec<(&ClassModel, Vec<LinkClass>)> = models
        .iter()
        .map(|m| (m, classes_with_targets(rows, m, target)))
        .filter(|(_, c)| !c.is_empty())
        .collect();
    if wanted.is_empty() {
        return Ok(());
    }
    if let Some(missing) = pins.iter().find(|p| !p.exists()) {
        log::warn!(
            target: target,
            "{} not found; every link class keeps the pair score (rescoring pools the PIN of \
             every table)",
            missing.display()
        );
        return Ok(());
    }
    let layout = pool_layout(pins)?;
    if layout.filled > 0 {
        log::info!(
            target: target,
            "{} of {} runs have no fragment-intensity features (a non-cleavable linker); their \
             CSMs enter the pooled models with the features marked missing",
            layout.filled,
            pins.len()
        );
    }
    let pin = run.dir.join("rescore.pin");
    let trained_on = if pins.len() == 1 {
        "the search".to_string()
    } else {
        format!("{} runs", thousands(pins.len()))
    };
    let seeds = seed_runs(&member_seeds(run.seed).collect::<Vec<_>>());
    for (model, classes) in wanted {
        let pooled = pool_pins(pins, &layout, &model.dropped, &pin)?;
        if pooled.decoys < MIN_POOL_DECOYS {
            log::info!(
                target: target,
                "{} decoy CSMs among the {} of {trained_on}, fewer than the {MIN_POOL_DECOYS} a \
                 Percolator model needs ({} per cross-validation fold); every link class keeps \
                 the pair score",
                pooled.decoys,
                thousands(pooled.rows),
                output::MIN_FOLD_DECOYS
            );
            return Ok(());
        }
        let t = std::time::Instant::now();
        let scored = match ensemble_scores(&pin, run.seed, member) {
            Ok(s) => s,
            Err(e) => {
                log::warn!(
                    target: target,
                    "{} keep the pair score: Percolator could not rescore them ({e}), so their \
                     q-values rank by the pair score; {}",
                    model.what,
                    run.remedy
                );
                continue;
            }
        };
        let mut score: HashMap<(usize, &str), f64> = HashMap::new();
        for (id, s) in &scored {
            if let Some((k, spec_id)) = pooled.key_of.get(id) {
                score.insert((*k, spec_id.as_str()), *s);
            }
        }
        let (mut n, mut unscored) = (0usize, 0usize);
        for r in rows.iter_mut().filter(|r| classes.contains(&r.link())) {
            match score.get(&r.key()).copied() {
                Some(s) => {
                    r.set(s);
                    n += 1;
                }
                None => {
                    r.set(f64::NEG_INFINITY);
                    unscored += 1;
                }
            }
        }
        log::info!(
            target: target,
            "{} rescored by the mean of {RESCORE_ENSEMBLE_SIZE} Percolator models (seeds \
             {seeds}) trained on the {} CSMs of {trained_on}: {} CSMs ({} without a \
             score: no q-value, not counted) [{:.1}s]",
            model.what,
            thousands(pooled.rows),
            thousands(n),
            thousands(unscored),
            t.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// Move to `LinkClass::InterAmbiguous` every inter-link row with a peptide that has a
/// near-identical copy (`xl::ambiguity`) in a protein the row does not list for it.
/// `copies_of(peptides, cap)` gives each peptide's near-copies, at most `cap` of them: the
/// larger of `NEAR_COPY_CAP` and one more than the most proteins a row lists for a peptide, so
/// a full list holds a protein every row leaves out. `source` names the proteins it searched
/// in the log. Returns the number moved.
pub(crate) fn flag_ambiguous<R: Rescorable>(
    rows: &mut [R],
    copies_of: impl FnOnce(&[Vec<u8>], usize) -> Result<Vec<Vec<String>>, String>,
    source: &str,
    target: &'static str,
) -> Result<usize, String> {
    let t = std::time::Instant::now();
    let mut ids: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut peptides: Vec<Vec<u8>> = Vec::new();
    let mut cap = NEAR_COPY_CAP;
    for r in rows.iter().filter(|r| r.link() == LinkClass::Inter) {
        for (p, listed) in r.sides() {
            cap = cap.max(listed.len() + 1);
            if !p.is_empty() && !ids.contains_key(p) {
                ids.insert(p.to_vec(), peptides.len());
                peptides.push(p.to_vec());
            }
        }
    }
    if peptides.is_empty() {
        return Ok(0);
    }
    let copies = copies_of(&peptides, cap)?;
    let mut n = 0;
    for r in rows.iter_mut().filter(|r| r.link() == LinkClass::Inter) {
        let ambiguous = r.sides().iter().any(|(p, listed)| {
            ids.get(*p).is_some_and(|&i| {
                copies
                    .get(i)
                    .is_some_and(|c| c.iter().any(|a| !listed.contains(a)))
            })
        });
        if ambiguous {
            r.set_link(LinkClass::InterAmbiguous);
            n += 1;
        }
    }
    log::info!(
        target: target,
        "{} of the inter-link CSMs have a peptide with a near-identical copy in another protein \
         of {source}; they are written as inter_ambiguous without a q-value and not accepted, as \
         decoys cannot estimate their error [{:.1}s]",
        thousands(n),
        t.elapsed().as_secs_f64()
    );
    Ok(n)
}

/// One CSM of a search, as rescoring sees it: its result row, PIN `SpecId`, classes, the
/// near-copy check's sides, and the model's score once rescored.
struct SearchRow {
    row: usize,
    spec_id: String,
    class: PairClass,
    link: LinkClass,
    peptides: [Vec<u8>; 2],
    proteins: [Vec<String>; 2],
    rescored: Option<f64>,
}

impl Rescorable for SearchRow {
    fn key(&self) -> (usize, &str) {
        (0, &self.spec_id)
    }
    fn link(&self) -> LinkClass {
        self.link
    }
    fn set_link(&mut self, link: LinkClass) {
        self.link = link;
    }
    fn class(&self) -> PairClass {
        self.class
    }
    fn sides(&self) -> [(&[u8], &[String]); 2] {
        [
            (&self.peptides[0], &self.proteins[0]),
            (&self.peptides[1], &self.proteins[1]),
        ]
    }
    fn set(&mut self, score: f64) {
        self.rescored = Some(score);
    }
}

/// The scores of a search's CSMs, one entry per result row.
pub(crate) struct CsmScores {
    /// The score the q-values rank by: the pair score, or a rescoring model's; `None` for a
    /// spectrum without a CSM.
    pub(crate) score: Vec<Option<f64>>,
    /// The link class, `InterAmbiguous` included once rescoring has split it off.
    pub(crate) link: Vec<LinkClass>,
    /// The `score_source` column: `pair` or `percolator`.
    pub(crate) source: Vec<&'static str>,
    /// The search's own score, the pair score, whatever `score` holds: `andes cohort xl-fdr`
    /// pools on it and `--xl --lfq` picks a peptide pair's best match by it, so neither
    /// depends on the scale a model gives a link class.
    pub(crate) search_score: Vec<Option<f64>>,
}

impl CsmScores {
    /// Every row on its pair score, in the link class of its CSM.
    fn of_pairs(results: &[XlSpectrumResult]) -> Self {
        let pair: Vec<Option<f64>> = results
            .iter()
            .map(|r| r.csm.as_ref().map(|c| c.score() as f64))
            .collect();
        Self {
            score: pair.clone(),
            link: results
                .iter()
                .map(|r| {
                    r.csm
                        .as_ref()
                        .map_or(LinkClass::Intra, |c| LinkClass::of(c.intra, c.homotypic))
                })
                .collect(),
            source: vec![PAIR_SOURCE; results.len()],
            search_score: pair,
        }
    }

    /// Take each rescored row's link class, and its model score where it has one, back to
    /// its result row.
    fn merge(&mut self, rows: Vec<SearchRow>) {
        for r in rows {
            self.link[r.row] = r.link;
            if let Some(s) = r.rescored {
                self.score[r.row] = Some(s);
                self.source[r.row] = PERCOLATOR_SOURCE;
            }
        }
    }

    /// The `score`, `score_source` and `search_score` columns of result row `i`.
    pub(crate) fn columns(&self, i: usize) -> [String; 3] {
        let num = |v: Option<f64>| v.map_or("NA".to_string(), |v| v.to_string());
        [
            num(self.score[i]),
            self.source[i].to_string(),
            num(self.search_score[i]),
        ]
    }
}

/// A peptide's bare sequence with I read as L and the accessions of its proteins, as the CSM
/// table lists them (`alpha_proteins`, `beta_proteins`).
fn side_of(p: &XlPeptide, prepared: &PreparedSearch) -> (Vec<u8>, Vec<String>) {
    let bare = p
        .bare()
        .iter()
        .map(|&b| if b == b'I' { b'L' } else { b })
        .collect();
    let proteins = p
        .proteins
        .iter()
        .filter_map(|&i| prepared.idx.db.proteins.get(i as usize))
        .map(|pr| pr.accession.clone())
        .collect();
    (bare, proteins)
}

/// The seed of the first ensemble member of a search's cross-link rescoring: the seed in the
/// user's Percolator arguments `percolator_args` (`--percolator-args`; `--seed N`, `--seed=N`
/// or `-S N`; the first when there are several), else andes' default Percolator seed. Any seed
/// that is not an integer from 1 to `output::PERCOLATOR_MAX_SEED` is an error, as the engine
/// would reject it, and so is a seed flag followed by another option instead of its value.
pub(crate) fn search_seed(percolator_args: &str) -> Result<u64, String> {
    let user: Vec<String> = percolator_args
        .split_whitespace()
        .map(str::to_string)
        .collect();
    let max = output::PERCOLATOR_MAX_SEED;
    let mut first = None;
    for value in crate::dia::score::seed_values(&user) {
        let seed = value
            .parse::<u64>()
            .ok()
            .filter(|s| (1..=max).contains(s))
            .ok_or_else(|| {
                format!(
                    "--percolator-args: --seed must be an integer from 1 to {max}, got \
                     '{value}' (cross-link rescoring starts its {RESCORE_ENSEMBLE_SIZE} \
                     Percolator runs at it)"
                )
            })?;
        first.get_or_insert(seed);
    }
    Ok(first.unwrap_or_else(|| crate::dia::score::percolator_seed(&user)))
}

/// The engine arguments of a search's cross-link rescoring and the seed of its first ensemble
/// member ([`search_seed`]), from the user's Percolator arguments `percolator_args`
/// (`--percolator-args`): those arguments without a seed, with `--num-threads` set to
/// `threads` unless they set it.
fn search_engine_args(percolator_args: &str, threads: usize) -> Result<(Vec<String>, u64), String> {
    let seed = search_seed(percolator_args)?;
    let mut user: Vec<String> = percolator_args
        .split_whitespace()
        .map(str::to_string)
        .collect();
    crate::dia::study::remove_seed(&mut user);
    Ok((output::percolator_args_with_threads(&user, threads), seed))
}

/// The scores of a search's CSMs: the pair score, or with `--rescore` the class models of
/// [`class_models`] run on the search's PIN `pin`. Inter-links with a near-copy in another
/// target protein of the search are moved to `InterAmbiguous` first. The engine is the one
/// linear PSMs use (`percolator_backend`), with --threads threads; the ensemble members' seeds
/// start at andes' default Percolator seed (42), or at the `--seed` of `--percolator-args`. As
/// for PSMs, the scores can differ slightly between thread counts.
pub(crate) fn rescore_search(
    cli: &Cli,
    pin: &Path,
    results: &[XlSpectrumResult],
    runs: &[XlRun],
    prepared: &PreparedSearch,
) -> Result<CsmScores, Box<dyn Error>> {
    let mut out = CsmScores::of_pairs(results);
    if !cli.rescore {
        return Ok(out);
    }
    let mut rows: Vec<SearchRow> = Vec::new();
    for (row, r) in results.iter().enumerate() {
        let Some(c) = &r.csm else { continue };
        let table = &runs[r.linker].table;
        let (pa, a) = side_of(&table.peptides()[c.alpha.pep as usize], prepared);
        let (pb, b) = side_of(&table.peptides()[c.beta.pep as usize], prepared);
        rows.push(SearchRow {
            row,
            spec_id: crate::xl::fdr::spec_id(r),
            class: c.class,
            link: out.link[row],
            peptides: [pa, pb],
            proteins: [a, b],
            rescored: None,
        });
    }
    if !rows.iter().any(|r| r.class == PairClass::TT) {
        log::info!(
            target: "xl",
            "no target-target CSMs; every link class keeps the pair score (--rescore)"
        );
        return Ok(out);
    }
    let idx = prepared.idx;
    let targets = idx
        .db
        .proteins
        .iter()
        .filter(|p| !idx.is_decoy_accession(&p.accession))
        .map(|p| (p.accession.as_str(), p.sequence.as_slice()));
    flag_ambiguous(
        &mut rows,
        |peptides, cap| Ok(crate::xl::ambiguity::near_copies_in(targets, peptides, cap)),
        "the searched database",
        "xl",
    )?;
    let scratch = crate::cli::dir_or_output_dir(cli.temp_dir.as_deref(), pin);
    let backend = crate::search::percolator_backend(cli, &scratch)?;
    log::info!(target: "xl", "Percolator backend = {}", backend.describe());
    let (extra, seed) = search_engine_args(&cli.percolator_args, cli.threads)?;
    let dir = tempfile::Builder::new()
        .prefix("andes-xl-rescore-")
        .tempdir_in(&scratch)
        .map_err(|e| crate::cli::scratch_dir_error(&scratch, &e))?;
    let pins = [pin.to_path_buf()];
    rescore_classes(
        &pins,
        &mut rows,
        &class_models(&pins, true)?,
        &RescoreRun {
            backend: &backend,
            extra: &extra,
            seed,
            dir: dir.path(),
            target: "xl",
            remedy: match backend {
                output::PercolatorBackend::Native { .. } => {
                    "pool more runs with `andes cohort xl-fdr`, or rescore with an external \
                     Percolator (--percolator-bin)"
                }
                _ => "pool more runs with `andes cohort xl-fdr`",
            },
        },
    )?;
    out.merge(rows);
    Ok(out)
}

#[cfg(test)]
#[path = "rescoring/tests/rescoring.rs"]
mod tests;
