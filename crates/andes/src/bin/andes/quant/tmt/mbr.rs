use std::collections::{HashMap, HashSet};
use std::path::Path;

use learn::folds::HashedFolds;
use model::hash::fnv1a64;
use model::isomers::bundled_unimod_mass;
use model::IsomerClass;
use model::Tolerance;
use output::library::StoredLibrary;
use output::ms2::read_ms2_table;
use output::quantities::runs::{open_run_quant_table, read_run_quant_mods};
use output::TransferInfo;
use quant::isobaric::{CorrectionMatrix, Plex};
use quant::ms2::{
    fragment_ladder, residue_masses, score_scan, Fragment, LibrarySpectrum, Ms2RunIndex, ScanMatch,
};
use quant::transfer::{
    fragment_evidence, learn_rt_multiplier, log2_deviation, quant_q, scan_features, PpmWindow,
    PricedTransfer, RiskError, RunProfile, Training, TransferRisk, N_SCAN,
};
use rayon::prelude::*;

use crate::quant::extract::BestDonor;
use crate::quant::{
    artifact, build_and_write_library, library_runs, scan_of, split_key, ScoreLoader, ScoreSet,
    MBR_SEED, MS2_SUFFIX, TABLE_SUFFIX,
};
use crate::transfers::transfer_folds;

pub(crate) struct Params<'a> {
    pub plex: Plex,
    pub correction: Option<&'a CorrectionMatrix>,
    pub library_fdr: f64,
    pub donor_q: f64,
    pub donor_pep: Option<f64>,
    pub accept_q: f64,
    pub wrong_log2: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct TransferRow {
    pub run: String,
    pub native_id: String,
    pub spec_key: String,
    pub scan: i32,
    pub rt: f64,
    pub precursor_mz: f64,
    pub peptidoform: String,
    pub charge: u8,
    pub calc_mz: f64,
    pub proteins: Vec<String>,
    pub raw: Vec<f32>,
    pub corrected: Vec<f32>,
    pub info: TransferInfo,
    scan_features: [f64; N_SCAN],
    donors: Vec<u16>,
    run_index: u16,
    donor_pep: f64,
    identity_decoy: bool,
    unit: u64,
}

#[derive(Debug, Default)]
pub(crate) struct Summary {
    pub candidates: usize,
    pub accepted: usize,
    pub model_fitted: bool,
}

struct TrainRow {
    x: Vec<f64>,
    y: f64,
    unit: u64,
}

/// The spectral angle of a scan to its precursor's library spectrum.
struct AngleRow {
    angle: f64,
    unit: u64,
}

struct DonorRow {
    pep: f64,
    decoy: bool,
    unit: u64,
}

/// The cross-validation unit of a precursor: every row of one key is in one fold.
fn unit_of(key: &str) -> u64 {
    fnv1a64(key.bytes())
}

/// The training rows of the risk model, over all runs.
#[derive(Default)]
struct RiskRows {
    floor: Vec<TrainRow>,
    identified: Vec<AngleRow>,
    candidates: Vec<AngleRow>,
    donors: Vec<DonorRow>,
}

impl RiskRows {
    /// The rows whose unit `keep` takes, as the model reads them.
    fn training(&self, keep: impl Fn(u64) -> bool) -> Training {
        let angles = |rows: &[AngleRow]| -> Vec<f64> {
            rows.iter()
                .filter(|r| keep(r.unit))
                .map(|r| r.angle)
                .collect()
        };
        let (floor_x, floor_y) = self
            .floor
            .iter()
            .filter(|r| keep(r.unit))
            .map(|r| (r.x.clone(), r.y))
            .unzip();
        let (donor_pep, donor_y) = self
            .donors
            .iter()
            .filter(|r| keep(r.unit))
            .map(|r| (r.pep, f64::from(u8::from(r.decoy))))
            .unzip();
        Training {
            floor_x,
            floor_y,
            identified: angles(&self.identified),
            candidates: angles(&self.candidates),
            donor_pep,
            donor_y,
        }
    }
}

/// One risk model per fold, trained on the rows of the other folds.
struct HeldOutRisk {
    folds: HashedFolds,
    models: Vec<TransferRisk>,
}

impl HeldOutRisk {
    fn fit(rows: &RiskRows, seed: u64) -> Result<Self, RiskError> {
        let folds = transfer_folds(seed);
        let models = (0..folds.k)
            .map(|held| TransferRisk::fit(&rows.training(|u| folds.fold_of(u) != held)))
            .collect::<Result<_, _>>()?;
        Ok(Self { folds, models })
    }

    /// The model that no row of `unit` trained.
    fn of(&self, unit: u64) -> &TransferRisk {
        &self.models[self.folds.fold_of(unit)]
    }

    fn donor_fitted(&self) -> bool {
        self.models.iter().all(TransferRisk::donor_fitted)
    }

    /// The mean over the folds of the share of clean scans among the candidates.
    fn clean_share(&self) -> f64 {
        self.models
            .iter()
            .map(TransferRisk::clean_share)
            .sum::<f64>()
            / self.models.len() as f64
    }
}

/// The share of rows labelled wrong, 0 without rows.
fn wrong_share(rows: &[TrainRow]) -> f64 {
    rows.iter().map(|r| r.y).sum::<f64>() / rows.len().max(1) as f64
}

#[derive(Default)]
struct Counts {
    identity_decoys: usize,
}

struct RunOut {
    profile: RunProfile,
    floor: Vec<TrainRow>,
    identified: Vec<AngleRow>,
    cands: Vec<TransferRow>,
    counts: Counts,
}

struct IdRow {
    key: String,
    peptidoform: String,
    charge: u8,
    mz: f64,
    rt: f64,
    spec_id: String,
    score: f64,
}

/// The PSMs of a run that pass the library's donor gate and agree with their score on the peptide,
/// as the library requires. `mods`: the masses of the modification names the runs declare.
fn read_ident(
    dir: &Path,
    stem: &str,
    scores: &ScoreSet,
    p: &Params<'_>,
    mods: &HashMap<String, f64>,
) -> Result<Vec<IdRow>, String> {
    let path = artifact(dir, stem, TABLE_SUFFIX);
    let mut out = Vec::new();
    let mut class = IsomerClass::default();
    let mass_of = |tag: &str| mods.get(tag).copied().or_else(|| bundled_unimod_mass(tag));
    let columns = [
        "spec_id",
        "rt_s",
        "precursor_key",
        "peptidoform",
        "charge",
        "mz",
        "is_decoy",
    ];
    for batch in open_run_quant_table(&path, &columns)? {
        for row in batch? {
            if row.is_decoy {
                continue;
            }
            let Some(s) = scores.get(&row.spec_id) else {
                continue;
            };
            if s.is_decoy() || s.q > p.donor_q || p.donor_pep.is_some_and(|c| s.pep > c) {
                continue;
            }
            class
                .parse_into(&row.peptidoform, mass_of)
                .map_err(|e| format!("{}: {e}", path.display()))?;
            if !scores.agrees(s, row.is_decoy, &class) {
                continue;
            }
            out.push(IdRow {
                key: row.precursor_key,
                peptidoform: row.peptidoform,
                charge: row.charge,
                mz: row.mz,
                rt: row.rt_s,
                spec_id: row.spec_id,
                score: s.score,
            });
        }
    }
    Ok(out)
}

/// Keeps in `best` the PSM of each precursor that the library takes its spectrum from.
fn keep_best(
    best: &mut HashMap<String, BestDonor>,
    run: u16,
    rows: impl IntoIterator<Item = IdRow>,
) {
    for row in rows {
        let new = BestDonor {
            score: row.score,
            rt: row.rt,
            run,
        };
        best.entry(row.key)
            .and_modify(|b| {
                if new.beats(b) {
                    *b = new;
                }
            })
            .or_insert(new);
    }
}

fn corrected_of(p: &Params<'_>, raw: &[f32]) -> Vec<f32> {
    match p.correction {
        Some(m) if !raw.is_empty() => m.correct(raw),
        _ => raw.to_vec(),
    }
}

fn scan_number(native_id: &str) -> i32 {
    native_id
        .rsplit_once("scan=")
        .map(|(_, tail)| {
            tail.chars()
                .take_while(char::is_ascii_digit)
                .collect::<String>()
        })
        .and_then(|d| d.parse().ok())
        .unwrap_or(0)
}

struct Found {
    pos: usize,
    m: ScanMatch,
    rt_z: f64,
    ppm: f64,
}

#[allow(clippy::too_many_arguments)]
fn best_candidate(
    index: &Ms2RunIndex,
    spec: &LibrarySpectrum,
    mz: f64,
    charge: u8,
    faims: Option<f32>,
    window: (f64, f64),
    t_hat: f64,
    s: f64,
    ppm: &PpmWindow,
    free: &[bool],
    tol: Tolerance,
) -> Option<Found> {
    let scans = index.scans();
    let start = scans.partition_point(|x| x.rt < window.0);
    let mut best: Option<Found> = None;
    for (pos, sc) in scans.iter().enumerate().skip(start) {
        if sc.rt > window.1 {
            break;
        }
        if !free[pos] || (sc.charge != 0 && sc.charge != charge) {
            continue;
        }
        if faims.is_some_and(|cv| sc.faims_cv.is_some_and(|v| v != cv)) {
            continue;
        }
        let err = (sc.precursor_mz - mz) / mz * 1e6;
        if !ppm.contains(err) {
            continue;
        }
        let m = score_scan(spec, &sc.peaks, tol);
        let rt_z = (sc.rt - t_hat) / s;
        let better = match &best {
            None => true,
            Some(b) => {
                m.angle > b.m.angle
                    || (m.angle == b.m.angle
                        && (m.n_matched > b.m.n_matched
                            || (m.n_matched == b.m.n_matched && rt_z.abs() < b.rt_z.abs())))
            }
        };
        if better {
            best = Some(Found {
                pos,
                m,
                rt_z,
                ppm: err,
            });
        }
    }
    best
}

struct Ctx<'a> {
    dir: &'a Path,
    stems: &'a [String],
    stored: &'a StoredLibrary,
    scores: &'a ScoreSet,
    p: &'a Params<'a>,
    mods: HashMap<String, f64>,
    best_run: HashMap<String, BestDonor>,
    key_entry: HashMap<&'a str, usize>,
    min_mz: f64,
}

impl Ctx<'_> {
    fn ladder(&self, peptidoform: &str, charge: u8) -> Vec<Fragment> {
        match residue_masses(peptidoform, &self.mods) {
            Ok(m) => fragment_ladder(&m, charge.max(1)),
            Err(_) => Vec::new(),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn covariates(
    ctx: &Ctx<'_>,
    scan: &quant::ms2::Ms2Scan,
    corrected: &[f32],
    profile: &RunProfile,
    ladder: &[Fragment],
    tol: Tolerance,
    charge: u8,
) -> [f64; N_SCAN] {
    let (current, top10) = fragment_evidence(ladder, &scan.peaks, tol, ctx.min_mz);
    let total: f64 = scan
        .peaks
        .iter()
        .filter(|p| p.0 as f64 >= ctx.min_mz)
        .map(|p| f64::from(p.1))
        .sum();
    let rep = scan.reporters.as_ref();
    scan_features(
        corrected,
        rep.and_then(|r| r.purity),
        rep.and_then(|r| r.sn_sum),
        profile,
        current,
        top10,
        charge,
        total,
    )
}

fn process_run(ctx: &Ctx<'_>, r: usize) -> Result<RunOut, String> {
    let stem = &ctx.stems[r];
    let r16 = r as u16;
    let lib = &ctx.stored.library;
    let ms2_path = artifact(ctx.dir, stem, MS2_SUFFIX);
    let table = read_ms2_table(&ms2_path)?;
    if table.run != *stem {
        return Err(format!(
            "{}: the table is of run {:?}, not {stem:?}",
            ms2_path.display(),
            table.run
        ));
    }
    let tol = table.fragment_tol;
    let index = Ms2RunIndex::new(table.scans);
    let scans = index.scans();
    if scans.iter().any(|s| s.reporters.is_none()) {
        return Err(format!(
            "{}: the MS2 table holds no reporter ions; --tmt --mbr needs a table written by `andes search --tmt --mbr`",
            ms2_path.display()
        ));
    }
    let by_key = index.key_positions();
    let ids = read_ident(ctx.dir, stem, ctx.scores, ctx.p, &ctx.mods)?;
    let id_pos: Vec<Option<usize>> = ids.iter().map(|i| scan_of(&by_key, &i.spec_id)).collect();
    let corrected: Vec<Vec<f32>> = scans
        .par_iter()
        .map(|s| corrected_of(ctx.p, s.reporters.as_ref().map_or(&[][..], |r| &r.raw)))
        .collect();
    let mut free: Vec<bool> = corrected
        .iter()
        .map(|c| c.iter().any(|&v| v > 0.0))
        .collect();
    let without_values = free.iter().filter(|f| !**f).count();
    for &p in id_pos.iter().flatten() {
        free[p] = false;
    }
    let mut seen: Vec<usize> = id_pos.iter().flatten().copied().collect();
    seen.sort_unstable();
    seen.dedup();
    let ident_vectors: Vec<Vec<f32>> = seen
        .iter()
        .map(|&p| corrected[p].clone())
        .filter(|c| !c.is_empty())
        .collect();
    let profile = RunProfile::from_identified(&ident_vectors);
    drop(ident_vectors);

    let ppm_errors: Vec<f64> = ids
        .iter()
        .zip(&id_pos)
        .filter_map(|(i, p)| p.map(|p| (scans[p].precursor_mz - i.mz) / i.mz * 1e6))
        .collect();
    let ppm = PpmWindow::learn(&ppm_errors).unwrap_or_else(PpmWindow::fallback);
    let z = rt_z_scores(ctx, &ids, &id_pos, r16);
    let (k, k_learned) = learn_rt_multiplier(&z);

    let by_ident = positions_by_ident(&ids, &id_pos, &corrected);
    let tau = ctx.p.wrong_log2 * std::f64::consts::SQRT_2;
    let view = RunScans {
        ctx,
        r16,
        scans,
        corrected: &corrected,
        tol,
        tau,
    };

    let mut out = RunOut {
        profile,
        floor: Vec::new(),
        identified: Vec::new(),
        cands: Vec::new(),
        counts: Counts::default(),
    };
    out.floor = view.floor_rows(&ids, &by_ident, &out.profile);

    let mut cands: Vec<TransferRow> = Vec::new();
    let mut half_windows: Vec<f64> = Vec::new();
    for e in &lib.entries {
        let pid = e.precursor;
        let m = &lib.meta[pid as usize];
        let Some(spec) = ctx.stored.spectra[pid as usize].as_ref() else {
            continue;
        };
        if e.donors.binary_search(&r16).is_ok() {
            if !e.identity_decoy && matches!(ctx.best_run.get(&m.key), Some(b) if b.run != r16) {
                let unit = unit_of(&m.key);
                for &pos in by_ident.get(m.key.as_str()).into_iter().flatten() {
                    out.identified.push(AngleRow {
                        angle: f64::from(score_scan(spec, &scans[pos].peaks, tol).angle),
                        unit,
                    });
                }
            }
            continue;
        }
        let Some((t_hat, s)) = lib.alignment.predict(pid, r16) else {
            continue;
        };
        if !(s > 0.0 && s.is_finite() && t_hat.is_finite()) {
            continue;
        }
        let window = (t_hat - k * s, t_hat + k * s);
        half_windows.push(k * s);
        let Some(f) = best_candidate(
            &index, spec, m.mz, m.charge, e.faims_cv, window, t_hat, s, &ppm, &free, tol,
        ) else {
            continue;
        };
        let sx = covariates(
            ctx,
            &scans[f.pos],
            &corrected[f.pos],
            &out.profile,
            &ctx.ladder(split_key(&m.key), m.charge),
            tol,
            m.charge,
        );
        let donors: Vec<u16> = e.donors.iter().copied().filter(|&d| d != r16).collect();
        cands.push(view.transfer_row(e, &f, sx, &donors));
    }

    out.cands = best_per_scan(cands);
    out.counts.identity_decoys = out.cands.iter().filter(|c| c.identity_decoy).count();
    log::info!(
        target: "tmt-mbr",
        "{stem}: {} identified PSMs on {} scans; {without_values} of {} scans have no reporter values and take no transfer; precursor window {:+.2} +- {:.2} ppm{}, RT window {:.1} predicted widths (median half-window {:.1} s){}; {} empty channel(s) detected; {} noise-floor rows and {} library matches of identified scans; {} transfer candidates and {} of decoy donors",
        ids.len(),
        seen.len(),
        scans.len(),
        ppm.centre,
        ppm.half_width,
        if ppm_errors.len() < quant::transfer::MIN_CALIBRATION { " (fallback)" } else { "" },
        k,
        quant::transfer::median_finite(&half_windows),
        if k_learned { "" } else { " (fallback)" },
        out.profile.empty.len(),
        out.floor.len(),
        out.identified.len(),
        out.cands.len() - out.counts.identity_decoys,
        out.counts.identity_decoys
    );
    Ok(out)
}

/// One run's MS2 scans and their corrected reporter vectors, as `process_run` reads them.
struct RunScans<'a, 'c> {
    ctx: &'a Ctx<'c>,
    r16: u16,
    scans: &'a [quant::ms2::Ms2Scan],
    corrected: &'a [Vec<f32>],
    tol: Tolerance,
    tau: f64,
}

impl RunScans<'_, '_> {
    /// The noise-floor training rows: each identified scan of a precursor identified on two or
    /// more scans, labelled wrong when its reporters deviate from its nearest-RT sibling's by
    /// more than `tau` or leak into empty channels. Precursors come in the order of `ids`: the
    /// last digits of a fitted model depend on the order of its rows.
    fn floor_rows(
        &self,
        ids: &[IdRow],
        by_ident: &HashMap<&str, Vec<usize>>,
        profile: &RunProfile,
    ) -> Vec<TrainRow> {
        let mut floor = Vec::new();
        let mut done: HashSet<&str> = HashSet::new();
        for first in ids {
            let key = first.key.as_str();
            let Some(positions) = by_ident.get(key).filter(|p| p.len() > 1) else {
                continue;
            };
            if !done.insert(key) {
                continue;
            }
            let ladder = self.ctx.ladder(&first.peptidoform, first.charge);
            for &b in positions {
                let a = positions
                    .iter()
                    .copied()
                    .filter(|&a| a != b)
                    .min_by(|&x, &y| {
                        (self.scans[x].rt - self.scans[b].rt)
                            .abs()
                            .total_cmp(&(self.scans[y].rt - self.scans[b].rt).abs())
                    })
                    .expect("two or more positions");
                let Some(dev) = log2_deviation(&self.corrected[b], &self.corrected[a]) else {
                    continue;
                };
                let wrong = dev > self.tau || profile.leak(&self.corrected[b]);
                let x = covariates(
                    self.ctx,
                    &self.scans[b],
                    &self.corrected[b],
                    profile,
                    &ladder,
                    self.tol,
                    first.charge,
                );
                floor.push(TrainRow {
                    x: x.to_vec(),
                    y: f64::from(u8::from(wrong)),
                    unit: unit_of(key),
                });
            }
        }
        floor
    }

    /// The transfer candidate of library entry `e` on scan `f`, not yet scored.
    fn transfer_row(
        &self,
        e: &quant::library::LibraryEntry,
        f: &Found,
        sx: [f64; N_SCAN],
        donors: &[u16],
    ) -> TransferRow {
        let pid = e.precursor;
        let m = &self.ctx.stored.library.meta[pid as usize];
        let peptidoform = split_key(&m.key);
        let donor_q = e.donor_psm.q;
        let sc = &self.scans[f.pos];
        let rep = sc.reporters.as_ref().expect("checked above");
        let donor_run = self
            .ctx
            .best_run
            .get(&m.key)
            .map(|b| self.ctx.stems[b.run as usize].clone())
            .unwrap_or_default();
        TransferRow {
            run: self.ctx.stems[self.r16 as usize].clone(),
            native_id: sc.native_id.clone(),
            spec_key: sc.spec_key.clone(),
            scan: scan_number(&sc.native_id),
            rt: sc.rt,
            precursor_mz: sc.precursor_mz,
            peptidoform: peptidoform.to_string(),
            charge: m.charge,
            calc_mz: m.mz,
            proteins: self.ctx.stored.proteins[pid as usize]
                .split(';')
                .filter(|a| !a.is_empty())
                .map(str::to_string)
                .collect(),
            raw: rep.raw.clone(),
            corrected: self.corrected[f.pos].clone(),
            info: TransferInfo {
                quant_q: 1.0,
                accepted: false,
                p_wrong: 1.0,
                noise_floor: 0.0,
                p_identity: 1.0,
                p_clean: 0.0,
                angle: f.m.angle,
                n_matched: f.m.n_matched,
                explained: f.m.explained,
                rt_z: f.rt_z as f32,
                ppm: f.ppm as f32,
                donor_q,
                n_donors: e.donors.len().min(u16::MAX as usize) as u16,
                donor_run,
                batch_cos: f32::NAN,
            },
            scan_features: sx,
            donors: donors.to_vec(),
            run_index: self.r16,
            donor_pep: if e.donor_psm.pep.is_finite() {
                e.donor_psm.pep.clamp(0.0, 1.0)
            } else {
                1.0
            },
            identity_decoy: e.identity_decoy,
            unit: unit_of(&m.key),
        }
    }
}

/// The RT z-scores of the run's identified PSMs: (observed - predicted) / predicted spread, with
/// the prediction made from the other runs' alignment.
fn rt_z_scores(ctx: &Ctx<'_>, ids: &[IdRow], id_pos: &[Option<usize>], r16: u16) -> Vec<f64> {
    let lib = &ctx.stored.library;
    let mut z = Vec::new();
    for (i, p) in ids.iter().zip(id_pos) {
        if p.is_none() {
            continue;
        }
        let Some(&e) = ctx.key_entry.get(i.key.as_str()) else {
            continue;
        };
        let pid = lib.entries[e].precursor;
        if let Some((t, s)) = lib.alignment.predict_excluding(pid, r16) {
            if s > 0.0 && s.is_finite() {
                z.push((i.rt - t) / s);
            }
        }
    }
    z
}

/// The distinct positions of each identified peptidoform key's scans that have a reporter signal
/// in `corrected`.
fn positions_by_ident<'i>(
    ids: &'i [IdRow],
    id_pos: &[Option<usize>],
    corrected: &[Vec<f32>],
) -> HashMap<&'i str, Vec<usize>> {
    let mut by_ident: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, p) in ids.iter().zip(id_pos) {
        if let Some(p) = p
            .as_ref()
            .filter(|&&p| corrected[p].iter().any(|&x| x > 0.0))
        {
            let v = by_ident.entry(i.key.as_str()).or_default();
            if !v.contains(p) {
                v.push(*p);
            }
        }
    }
    by_ident
}

/// One transfer candidate per scan: the one with the largest spectral angle, then the most
/// matched reporters; on a tie the first.
fn best_per_scan(cands: Vec<TransferRow>) -> Vec<TransferRow> {
    let mut winner: HashMap<&str, usize> = HashMap::new();
    let key_of = |c: &TransferRow| (c.info.angle, c.info.n_matched);
    for (i, c) in cands.iter().enumerate() {
        match winner.get(c.spec_key.as_str()) {
            Some(&w) if key_of(&cands[w]) >= key_of(c) => {}
            _ => {
                winner.insert(c.spec_key.as_str(), i);
            }
        }
    }
    let keep: HashSet<usize> = winner.values().copied().collect();
    drop(winner);
    cands
        .into_iter()
        .enumerate()
        .filter(|(i, _)| keep.contains(i))
        .map(|(_, c)| c)
        .collect()
}

/// Prices every candidate with the model of its held-out fold and sets its `quant_q` and its
/// acceptance at `accept_q`.
/// Candidates of decoy donors take the same steps as those of target donors and count as the
/// wrong donor identities in `quant_q`.
fn price(risk: &HeldOutRisk, cands: &mut [TransferRow], accept_q: f64) {
    let priced: Vec<PricedTransfer> = cands
        .iter_mut()
        .map(|c| {
            let r = risk
                .of(c.unit)
                .parts(&c.scan_features, f64::from(c.info.angle), c.donor_pep);
            let p_identity = 1.0 - r.clean * (1.0 - r.donor);
            c.info.p_wrong = (p_identity + (1.0 - p_identity) * r.floor) as f32;
            c.info.noise_floor = r.floor as f32;
            c.info.p_identity = p_identity as f32;
            c.info.p_clean = r.clean as f32;
            PricedTransfer {
                risk: p_identity,
                scan_excess: 1.0 - r.clean,
                donor_excess: r.clean * r.donor,
                identity_decoy: c.identity_decoy,
            }
        })
        .collect();
    for (c, q) in cands.iter_mut().zip(quant_q(&priced)) {
        c.info.quant_q = q;
        c.info.accepted = q <= accept_q;
    }
}

pub(crate) fn run(
    dir: &Path,
    stems: &[String],
    make_scores: &dyn Fn() -> Result<ScoreSet, String>,
    p: &Params<'_>,
) -> Result<(Vec<TransferRow>, Summary), String> {
    let t0 = std::time::Instant::now();
    let stems = library_runs(dir, stems)?;
    let stored = build_and_write_library(
        dir,
        &stems,
        ScoreLoader::Merged(Box::new(|_| make_scores())),
        p.library_fdr,
        p.donor_q,
        p.donor_pep,
    )?;
    let scores = make_scores()?;
    let mut mods: HashMap<String, f64> = HashMap::new();
    for s in &stems {
        mods.extend(read_run_quant_mods(&artifact(dir, s, TABLE_SUFFIX))?);
    }
    let mut best_run: HashMap<String, BestDonor> = HashMap::new();
    for (r, s) in stems.iter().enumerate() {
        let ids = read_ident(dir, s, &scores, p, &mods)?;
        keep_best(&mut best_run, r as u16, ids);
    }
    let key_entry: HashMap<&str, usize> = stored
        .library
        .entries
        .iter()
        .enumerate()
        .filter(|(_, e)| !e.identity_decoy)
        .map(|(i, e)| (stored.library.meta[e.precursor as usize].key.as_str(), i))
        .collect();
    let reporter_top = p
        .plex
        .channels()
        .iter()
        .fold(f64::NEG_INFINITY, |a, c| a.max(c.mz));
    let ctx = Ctx {
        dir,
        stems: &stems,
        stored: &stored,
        scores: &scores,
        p,
        mods,
        best_run,
        key_entry,
        min_mz: reporter_top + 1.0,
    };
    let mut outs = Vec::with_capacity(stems.len());
    for r in 0..stems.len() {
        outs.push(process_run(&ctx, r)?);
    }

    let profiles: Vec<RunProfile> = outs.iter().map(|o| o.profile.clone()).collect();
    let batch_cos = |run: u16, donors: &[u16]| -> f64 {
        donors
            .iter()
            .map(|&d| profiles[run as usize].loading_cosine(&profiles[d as usize]))
            .filter(|c| c.is_finite())
            .fold(f64::NAN, f64::max)
    };
    let mut rows = RiskRows::default();
    let mut cands: Vec<TransferRow> = Vec::new();
    let mut counts = Counts::default();
    for mut o in outs {
        rows.floor.append(&mut o.floor);
        rows.identified.append(&mut o.identified);
        counts.identity_decoys += o.counts.identity_decoys;
        cands.extend(o.cands);
    }
    for c in &mut cands {
        c.info.batch_cos = batch_cos(c.run_index, &c.donors) as f32;
        rows.candidates.push(AngleRow {
            angle: f64::from(c.info.angle),
            unit: c.unit,
        });
        rows.donors.push(DonorRow {
            pep: c.donor_pep,
            decoy: c.identity_decoy,
            unit: c.unit,
        });
    }
    let mut summary = Summary {
        candidates: cands.len() - counts.identity_decoys,
        ..Summary::default()
    };
    match HeldOutRisk::fit(&rows, MBR_SEED) {
        Ok(risk) => {
            summary.model_fitted = true;
            if !risk.donor_fitted() && counts.identity_decoys > 0 {
                log::warn!(
                    target: "tmt-mbr",
                    "too few transfers of decoy donors ({}) to learn the wrong-donor risk in every fold: the donors' PEPs stand in for it",
                    counts.identity_decoys
                );
            }
            price(&risk, &mut cands, p.accept_q);
            let accepted_decoys = cands
                .iter()
                .filter(|c| c.info.accepted && c.identity_decoy)
                .count();
            cands.retain(|c| !c.identity_decoy);
            if counts.identity_decoys == 0 && !cands.is_empty() {
                log::warn!(
                    target: "tmt-mbr",
                    "no decoy donor gave a transfer candidate: wrong donor identities are priced by the donors' PEPs alone, so quant_q may be too low"
                );
            }
            summary.accepted = cands.iter().filter(|c| c.info.accepted).count();
            log::info!(
                target: "tmt-mbr",
                "risk model: {} identified scan pairs (deviating {:.4}); {} library matches of identified scans against {} candidate scans: {:.3} of the candidates match like identified scans; mean predicted over the transfers: clean scan {:.4}, noise floor {:.4}; {} of {} transfers at quant_q<={}, with {accepted_decoys} of {} decoy-donor transfers standing for wrong donor identities",
                rows.floor.len(),
                wrong_share(&rows.floor),
                rows.identified.len(),
                rows.candidates.len(),
                risk.clean_share(),
                cands.iter().map(|c| f64::from(c.info.p_clean)).sum::<f64>() / cands.len().max(1) as f64,
                cands.iter().map(|c| f64::from(c.info.noise_floor)).sum::<f64>() / cands.len().max(1) as f64,
                summary.accepted,
                cands.len(),
                p.accept_q,
                counts.identity_decoys
            );
        }
        Err(e) => {
            cands.retain(|c| !c.identity_decoy);
            log::warn!(
                target: "tmt-mbr",
                "with one fold of {} held out, {e}; the {} transfer candidates are reported with quant_q 1 and are not accepted",
                crate::transfers::N_FOLDS,
                cands.len()
            );
        }
    }
    log::info!(target: "tmt-mbr", "done in {:.2} s", t0.elapsed().as_secs_f64());
    Ok((cands, summary))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    #[test]
    fn scan_numbers_are_read_from_native_ids() {
        assert_eq!(
            scan_number("controllerType=0 controllerNumber=1 scan=1234"),
            1234
        );
        assert_eq!(scan_number("scan=7"), 7);
        assert_eq!(scan_number("index=5"), 0);
    }

    /// Rows of 1,200 precursors: weak scans deviate more, and one donor in six is a decoy.
    fn risk_rows() -> RiskRows {
        let mut rows = RiskRows::default();
        for i in 0..1200u32 {
            let level = f64::from(i % 10);
            let unit = unit_of(&format!("P{i}/2"));
            let mut x = vec![0.0; N_SCAN];
            x[0] = level;
            rows.floor.push(TrainRow {
                x,
                y: f64::from(u8::from(i % 7 < i % 10 / 3)),
                unit,
            });
            let angle = 0.5 + level / 20.0;
            rows.identified.push(AngleRow { angle, unit });
            rows.candidates.push(AngleRow {
                angle: angle - f64::from(i % 3) / 5.0,
                unit,
            });
            rows.donors.push(DonorRow {
                pep: f64::from(1 + i % 11) / 1000.0,
                decoy: i % 6 == 0,
                unit,
            });
        }
        rows
    }

    #[test]
    fn a_candidate_is_priced_by_a_model_its_precursor_did_not_train() {
        let mut rows = risk_rows();
        let before = HeldOutRisk::fit(&rows, MBR_SEED).unwrap();
        assert!(before.donor_fitted());
        let unit = unit_of("P5/2");
        for r in rows.floor.iter_mut().filter(|r| r.unit == unit) {
            r.y = 1.0 - r.y;
            r.x[0] = 9.0;
        }
        for r in rows.donors.iter_mut().filter(|r| r.unit == unit) {
            r.decoy = !r.decoy;
        }
        for r in rows.candidates.iter_mut().filter(|r| r.unit == unit) {
            r.angle = 1.0;
        }
        let after = HeldOutRisk::fit(&rows, MBR_SEED).unwrap();
        let mut scan = [0.0; N_SCAN];
        scan[0] = 5.0;
        let own = before.folds.fold_of(unit);
        assert_eq!(before.models.len(), crate::transfers::N_FOLDS);
        for (fold, (b, a)) in before.models.iter().zip(&after.models).enumerate() {
            let (b, a) = (b.parts(&scan, 0.7, 0.004), a.parts(&scan, 0.7, 0.004));
            assert_eq!(b.floor == a.floor, fold == own, "fold {fold}");
            assert_eq!(b.donor == a.donor, fold == own, "fold {fold}");
            assert_eq!(b.clean == a.clean, fold == own, "fold {fold}");
        }
    }

    type Peaks = Vec<(f32, f32)>;

    fn spectrum_and_peaks() -> (LibrarySpectrum, Peaks, Peaks) {
        let ladder = fragment_ladder(
            &residue_masses("LGEYGFQNALIVR", &HashMap::new()).unwrap(),
            2,
        );
        let peaks: Vec<(f32, f32)> = ladder
            .iter()
            .enumerate()
            .map(|(k, f)| (f.mz as f32, 100.0 + k as f32))
            .collect();
        let spec = quant::ms2::library_spectrum(&ladder, &peaks, Tolerance::Ppm(20.0)).unwrap();
        (spec, peaks, vec![(321.1, 10.0), (654.3, 20.0)])
    }

    fn scan(rt: f64, mz: f64, charge: u8, peaks: &[(f32, f32)]) -> quant::ms2::Ms2Scan {
        quant::ms2::Ms2Scan {
            native_id: format!("scan={}", (rt * 10.0) as i64),
            spec_key: format!("k{rt}"),
            rt,
            precursor_mz: mz,
            charge,
            isolation: Some((mz, 0.7, 0.7)),
            faims_cv: None,
            peaks: peaks.to_vec(),
            reporters: Some(quant::ms2::ScanReporters {
                raw: vec![1.0; 11],
                purity: Some(0.9),
                sn_sum: None,
            }),
        }
    }

    #[test]
    fn candidate_rule_is_mz_charge_rt_and_free_scan_and_picks_the_best_match() {
        let (spec, donor_like, noise) = spectrum_and_peaks();
        let mz = 700.0;
        let index = Ms2RunIndex::new(vec![
            scan(100.0, mz, 2, &donor_like),
            scan(101.0, mz * (1.0 + 4e-6), 2, &noise),
            scan(102.0, mz * (1.0 + 40e-6), 2, &donor_like),
            scan(103.0, mz, 3, &donor_like),
            scan(104.0, mz, 0, &donor_like),
            scan(160.0, mz, 2, &donor_like),
            scan(105.0, mz, 2, &donor_like),
        ]);
        let ppm = PpmWindow {
            centre: 0.0,
            half_width: 10.0,
        };
        let tol = Tolerance::Ppm(20.0);
        let mut free = vec![true; index.len()];
        let found = best_candidate(
            &index,
            &spec,
            mz,
            2,
            None,
            (90.0, 120.0),
            105.0,
            5.0,
            &ppm,
            &free,
            tol,
        )
        .unwrap();
        assert_eq!(index.scans()[found.pos].rt, 105.0);
        assert!(found.m.angle > 0.9 && found.rt_z.abs() < 1e-9);
        let taken = index.scans().iter().position(|s| s.rt == 105.0).unwrap();
        free[taken] = false;
        let next = best_candidate(
            &index,
            &spec,
            mz,
            2,
            None,
            (90.0, 120.0),
            105.0,
            5.0,
            &ppm,
            &free,
            tol,
        )
        .unwrap();
        assert_eq!(index.scans()[next.pos].rt, 104.0);
        assert!(best_candidate(
            &index,
            &spec,
            mz,
            2,
            None,
            (200.0, 210.0),
            205.0,
            5.0,
            &ppm,
            &free,
            tol
        )
        .is_none());
        assert!(best_candidate(
            &index,
            &spec,
            900.0,
            2,
            None,
            (90.0, 120.0),
            105.0,
            5.0,
            &ppm,
            &free,
            tol
        )
        .is_none());
        let only_noise = Ms2RunIndex::new(vec![scan(100.0, mz, 2, &noise)]);
        let weak = best_candidate(
            &only_noise,
            &spec,
            mz,
            2,
            None,
            (90.0, 110.0),
            100.0,
            5.0,
            &ppm,
            &[true],
            tol,
        )
        .unwrap();
        assert!(weak.m.angle < found.m.angle);
    }

    /// The kind of simulated precursor `i`: identified in both runs, or in run `a` alone with a
    /// right identity, a wrong one, or a decoy one.
    fn kind(i: usize) -> &'static str {
        match i % 24 {
            k if k % 4 == 0 => "SHARED",
            1 => "WRONG",
            13 => "DECOY",
            _ => "RIGHT",
        }
    }

    const SIMULATED: usize = 1344;

    /// Writes runs `a` and `b` of `SIMULATED` precursors. Every precursor of run `a` alone has a
    /// free scan with its fragments in run `b`, whether its identity is right, wrong or a decoy,
    /// and scans without its fragments at each mass-shifted decoy m/z.
    pub(crate) fn simulated_runs(dir: &Path) -> [HashMap<String, output::PercolatorPsm>; 2] {
        use output::quantities::runs::RunPsmRow;
        let tol = Tolerance::Ppm(20.0);
        let up: Vec<f32> = (0..11u8).map(|c| 100.0 + 20.0 * f32::from(c)).collect();
        let down: Vec<f32> = up.iter().rev().copied().collect();
        let mut scores = [HashMap::new(), HashMap::new()];
        for stem in ["a", "b"] {
            let mut rows: Vec<RunPsmRow> = Vec::new();
            let mut scans: Vec<quant::ms2::Ms2Scan> = Vec::new();
            let mut add = |rt: f64, mz: f64, peaks: &[(f32, f32)], raw: &[f32]| -> String {
                let n = scans.len();
                scans.push(quant::ms2::Ms2Scan {
                    native_id: format!("scan={n}"),
                    spec_key: format!("{stem}{n}_{n}"),
                    rt,
                    precursor_mz: mz,
                    charge: 2,
                    isolation: Some((mz, 0.7, 0.7)),
                    faims_cv: None,
                    peaks: peaks.to_vec(),
                    reporters: Some(quant::ms2::ScanReporters {
                        raw: raw.to_vec(),
                        purity: Some(0.9),
                        sn_sum: None,
                    }),
                });
                format!("{stem}{n}_{n}_1")
            };
            for i in 0..SIMULATED {
                let aa = b"ADEFHLMNPQSTVWY";
                let tail: String = [aa[i % 15], aa[(i / 15) % 15], aa[(i / 225) % 15]]
                    .iter()
                    .map(|&c| c as char)
                    .collect();
                let peptide = format!("LPEPTVDE{tail}K");
                let ladder =
                    fragment_ladder(&residue_masses(&peptide, &HashMap::new()).unwrap(), 2);
                let peaks: Peaks = ladder
                    .iter()
                    .enumerate()
                    .map(|(k, f)| (f.mz as f32, 100.0 + k as f32))
                    .collect();
                let (rt, mz) = (100.0 + 2.0 * i as f64, 400.0 + 0.37 * i as f64);
                let kind = kind(i);
                let mut ids = Vec::new();
                if kind == "SHARED" {
                    let second = if i.is_multiple_of(80) { &down } else { &up };
                    ids.push(add(rt, mz, &peaks, &up));
                    ids.push(add(rt + 0.2, mz, &peaks, second));
                } else if stem == "a" {
                    ids.push(add(rt, mz, &peaks, &up));
                } else {
                    add(rt, mz, &peaks, &up);
                    for n in quant::decoys::MASS_SHIFT_UNITS {
                        let shifted = mz + f64::from(n) * quant::decoys::PEPTIDE_MASS_SLOPE / 2.0;
                        add(rt, shifted, &[(200.05, 10.0), (350.5, 20.0)], &up);
                    }
                }
                let weak = matches!(kind, "WRONG" | "DECOY");
                for (k, spec_id) in ids.into_iter().enumerate() {
                    let base = if weak { 100.0 } else { 500.0 };
                    scores[usize::from(kind == "DECOY")].insert(
                        spec_id.clone(),
                        output::PercolatorPsm {
                            pooled_q_value: None,
                            psm_id: spec_id.clone(),
                            q_value: 0.001,
                            pep: if weak { 0.08 } else { 1e-4 },
                            score: Some(base - k as f64),
                            peptide: format!("K.{peptide}.A"),
                            proteins: kind.into(),
                        },
                    );
                    rows.push(RunPsmRow {
                        spec_id,
                        rt_s: rt + 0.2 * k as f64,
                        precursor_key: format!("{peptide}/2"),
                        peptidoform: peptide.clone(),
                        charge: 2,
                        mz,
                        is_decoy: kind == "DECOY",
                        search_score: 10.0,
                        faims_cv: None,
                        envelope: vec![0.55, 0.3, 0.1, 0.05],
                        isotope_share: 1.0,
                        proteins: kind.into(),
                        ion_mobility: None,
                    });
                }
            }
            scans.sort_by(|a, b| a.rt.total_cmp(&b.rt).then(a.spec_key.cmp(&b.spec_key)));
            output::quantities::runs::write_run_quant_table(
                &artifact(dir, stem, TABLE_SUFFIX),
                stem,
                &rows,
                &[],
            )
            .unwrap();
            output::ms1::write_ms1_table(
                &artifact(dir, stem, crate::quant::MS1_SUFFIX),
                stem,
                &quant::ms1::Ms1RunIndex::default(),
            )
            .unwrap();
            output::ms2::write_ms2_table(
                &artifact(dir, stem, MS2_SUFFIX),
                &output::ms2::Ms2Table {
                    run: stem.to_string(),
                    fragment_tol: tol,
                    top_peaks: 100,
                    scans,
                },
            )
            .unwrap();
        }
        scores
    }

    /// 5.9 % of the donors have a wrong identity that their PEP does not price fully, and as many
    /// decoy donors stand for them. All of them are found again in the other run.
    #[test]
    fn wrong_donor_identities_are_held_to_the_accepted_share() {
        let dir = tempfile::tempdir().unwrap();
        let [targets, decoys] = simulated_runs(dir.path());
        let make = || crate::quant::rescore_scores(&targets, &decoys, "simulated");
        let params = Params {
            plex: Plex::Tmt11,
            correction: None,
            library_fdr: 0.5,
            donor_q: 0.01,
            donor_pep: None,
            accept_q: 0.01,
            wrong_log2: 0.5,
        };
        let stems = ["a".to_string(), "b".to_string()];
        let (rows, summary) = run(dir.path(), &stems, &make, &params).unwrap();
        assert!(summary.model_fitted);
        let count = |kind: &str, accepted: bool| {
            rows.iter()
                .filter(|r| r.proteins == [kind] && (r.info.accepted || !accepted))
                .count()
        };
        assert_eq!((count("RIGHT", false), count("WRONG", false)), (896, 56));
        assert_eq!(count("DECOY", false), 0, "a decoy donor is never reported");
        assert_eq!(summary.candidates, rows.len());
        let (right, wrong) = (count("RIGHT", true), count("WRONG", true));
        assert_eq!(summary.accepted, right + wrong);
        assert!(right >= 800, "{right} right transfers accepted");
        assert!(
            wrong * 100 <= 3 * (right + wrong),
            "{wrong} of {} accepted transfers have a wrong donor identity",
            right + wrong
        );
    }

    fn params() -> Params<'static> {
        Params {
            plex: Plex::Tmt11,
            correction: None,
            library_fdr: 0.5,
            donor_q: 0.01,
            donor_pep: None,
            accept_q: 0.01,
            wrong_log2: 0.5,
        }
    }

    /// A tenth of run `b`'s scans have a scan range that misses reporters (no values), and a
    /// tenth have only zeros.
    #[test]
    fn a_scan_without_reporter_values_takes_no_transfer() {
        let dir = tempfile::tempdir().unwrap();
        let [targets, decoys] = simulated_runs(dir.path());
        let path = artifact(dir.path(), "b", MS2_SUFFIX);
        let mut table = read_ms2_table(&path).unwrap();
        let mut without = HashSet::new();
        for (i, s) in table.scans.iter_mut().enumerate() {
            let raw = &mut s.reporters.as_mut().unwrap().raw;
            match i % 10 {
                0 => raw.clear(),
                1 => raw.fill(0.0),
                _ => continue,
            }
            without.insert(s.spec_key.clone());
        }
        output::ms2::write_ms2_table(&path, &table).unwrap();
        let make = || crate::quant::rescore_scores(&targets, &decoys, "simulated");
        let stems = ["a".to_string(), "b".to_string()];
        let (rows, _) = run(dir.path(), &stems, &make, &params()).unwrap();
        assert!(!rows.is_empty());
        let taken = rows.iter().filter(|r| without.contains(&r.spec_key));
        assert_eq!(taken.count(), 0, "of {} transfers", rows.len());
    }

    /// Every third free scan of run `b` holds another peptide besides the donor's: most of its
    /// fragment current is foreign and its reporters are flat.
    #[test]
    fn scans_that_another_peptide_dominates_are_not_accepted() {
        let dir = tempfile::tempdir().unwrap();
        let [targets, decoys] = simulated_runs(dir.path());
        let path = artifact(dir.path(), "b", MS2_SUFFIX);
        let mut table = read_ms2_table(&path).unwrap();
        let mut shared = HashSet::new();
        for (i, s) in table.scans.iter_mut().enumerate() {
            let identified = targets.contains_key(&format!("{}_1", s.spec_key));
            if identified || s.peaks.len() < 5 || i % 3 != 0 {
                continue;
            }
            s.peaks.truncate(4);
            s.peaks
                .extend((0..20u8).map(|k| (900.0 + 7.3 * f32::from(k), 400.0)));
            s.reporters.as_mut().unwrap().raw.fill(200.0);
            shared.insert(s.spec_key.clone());
        }
        output::ms2::write_ms2_table(&path, &table).unwrap();
        let make = || crate::quant::rescore_scores(&targets, &decoys, "simulated");
        let stems = ["a".to_string(), "b".to_string()];
        let (rows, summary) = run(dir.path(), &stems, &make, &params()).unwrap();
        let of = |accepted: bool| {
            rows.iter()
                .filter(|r| shared.contains(&r.spec_key) && (r.info.accepted || !accepted))
                .count()
        };
        assert!(of(false) > 100, "{} transfers", of(false));
        assert_eq!(of(true), 0, "of {} accepted", summary.accepted);
        assert!(summary.accepted > 400, "{} accepted", summary.accepted);
    }

    #[test]
    fn a_scan_without_reporters_is_no_reference_for_its_siblings() {
        let ids: Vec<IdRow> = (0..4)
            .map(|i| IdRow {
                key: "PEPTIDEK/2".into(),
                peptidoform: "PEPTIDEK".into(),
                charge: 2,
                mz: 500.0,
                rt: 100.0 + f64::from(i),
                spec_id: i.to_string(),
                score: 1.0,
            })
            .collect();
        let corrected = [vec![1.0; 11], vec![], vec![0.0; 11], vec![2.0; 11]];
        let positions = positions_by_ident(&ids, &[Some(0), Some(1), Some(2), Some(3)], &corrected);
        assert_eq!(positions["PEPTIDEK/2"], [0, 3]);
    }

    fn id_row(key: &str, score: f64, rt: f64) -> IdRow {
        IdRow {
            key: key.into(),
            peptidoform: split_key(key).into(),
            charge: 2,
            mz: 500.0,
            rt,
            spec_id: String::new(),
            score,
        }
    }

    #[test]
    fn the_best_run_is_the_donor_run_of_the_library_on_tied_scores() {
        let mut best = HashMap::new();
        keep_best(
            &mut best,
            0,
            [id_row("A/2", 100.0, 200.0), id_row("B/2", 5.0, 10.0)],
        );
        keep_best(
            &mut best,
            1,
            [id_row("A/2", 100.0, 100.0), id_row("B/2", 5.0, 10.0)],
        );
        keep_best(
            &mut best,
            2,
            [id_row("A/2", 99.0, 50.0), id_row("B/2", 6.0, 90.0)],
        );
        assert_eq!((best["A/2"].run, best["B/2"].run), (1, 2));
        let mut tied = HashMap::new();
        keep_best(&mut tied, 1, [id_row("C/2", 5.0, 10.0)]);
        keep_best(&mut tied, 0, [id_row("C/2", 5.0, 10.0)]);
        assert_eq!(tied["C/2"].run, 0);
    }

    /// A PSM whose score is of another peptide is no donor for the library, however good it is.
    #[test]
    fn a_psm_that_disagrees_with_its_score_on_the_peptide_is_no_identification() {
        let dir = tempfile::tempdir().unwrap();
        let [mut targets, decoys] = simulated_runs(dir.path());
        let ids = |targets: &HashMap<String, output::PercolatorPsm>| {
            let scores = crate::quant::rescore_scores(targets, &decoys, "simulated").unwrap();
            let rows = read_ident(dir.path(), "a", &scores, &params(), &HashMap::new()).unwrap();
            rows.into_iter().map(|r| r.spec_id).collect::<HashSet<_>>()
        };
        let all = ids(&targets);
        let wrong = all.iter().min().unwrap().clone();
        let psm = targets.get_mut(&wrong).unwrap();
        psm.peptide = "K.ANTHERPEPTIDEK.A".into();
        psm.score = Some(1000.0);
        let left = ids(&targets);
        assert!(!left.contains(&wrong));
        assert_eq!(left.len() + 1, all.len());
    }

    #[test]
    fn the_training_rows_of_a_run_come_in_one_order() {
        let dir = tempfile::tempdir().unwrap();
        let [targets, decoys] = simulated_runs(dir.path());
        let make = || crate::quant::rescore_scores(&targets, &decoys, "simulated");
        let stems = ["a".to_string(), "b".to_string()];
        let loader = ScoreLoader::Merged(Box::new(|_| make()));
        let stored = build_and_write_library(dir.path(), &stems, loader, 0.5, 0.01, None).unwrap();
        let scores = make().unwrap();
        let p = params();
        let ctx = Ctx {
            dir: dir.path(),
            stems: &stems,
            stored: &stored,
            scores: &scores,
            p: &p,
            mods: HashMap::new(),
            best_run: HashMap::new(),
            key_entry: HashMap::new(),
            min_mz: 132.0,
        };
        let units = || -> Vec<u64> {
            let floor = process_run(&ctx, 0).unwrap().floor;
            floor.iter().map(|r| r.unit).collect()
        };
        let first = units();
        assert!(first.len() > 100);
        assert!(first == units(), "the order differs between two readings");
    }
}
