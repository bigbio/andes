pub(crate) mod blocks;
pub(crate) mod interference;
pub(crate) mod joint;
pub(crate) mod llr;
pub(crate) mod pass2;
pub(crate) mod pin;
pub(crate) mod qvalue;
pub(crate) mod rt;
pub(crate) mod score;
pub(crate) mod study;
pub(crate) mod transfer;

pub(crate) use qvalue::{precursor_q, precursor_q_by_class};
#[cfg(test)]
use qvalue::{classwise_q_values, curve_at, precursor_q_values, q_curve};

use std::collections::HashMap;
use std::path::Path;
use std::time::Instant;

use model::isotope::averagine_isotope_envelope;
use model::mass::ISOTOPE;
use model::scan::Ms1Scan;
use model::stats::MAD_TO_SD;
use model::Spectrum;
use onnx_infer::predictors::form::{Mass, H2O, PROTON};
use onnx_infer::predictors::spectral::FragmentTolerance;
use quant::Ms1RunIndex;
use rayon::prelude::*;

use crate::dia::interference::removed_keys;
use crate::dia::rt::{read_pin, write_pin, NONE};

pub(crate) const COLUMNS: [&str; 16] = [
    "dia_frag_corr",
    "dia_frag_coelute",
    "dia_apex_offset",
    "dia_apex_frac",
    "dia_ms1_corr",
    "dia_ms1_found",
    "dia_ms1_abs_ppm",
    "dia_ms1_log_int",
    "dia_ms1_iso_cos",
    "dia_frag_log_int",
    "dia_n_frag",
    "dia_support",
    "dia_support_top1",
    "dia_sum_n2",
    "dia_sum_frac2",
    "dia_sum_gain",
];

/// Half-window (cycles) of the same isolation window around a pass-1 spectrum in which its
/// fragment ions are traced for co-elution, before the run's peak width is known.
pub(crate) const HALF_CYCLES: usize = 5;
const TOP_FRAGMENTS: usize = 6;
const MIN_ION_LEN: usize = 3;
const COELUTE_MIN_CORR: f64 = 0.6;
/// Fragment matching tolerance (ppm) of the co-elution columns for a run whose fragment
/// mass-error spread was not measured; a measured run uses its PIN feature tolerance instead.
const FRAG_PPM: f64 = 20.0;
/// Fragment matching tolerance (ppm) of the apex-sum columns for a run whose fragment mass-error
/// spread was not measured; a measured run uses its PIN feature tolerance instead.
const SUM_PPM: f64 = 10.0;
const MS1_PPM: f64 = 10.0;
pub(crate) const FRAGMENT_TOL_PPM: f64 = 7.0;
/// Rows kept per scan in the search, before the pool scores re-rank them down to `--top-n`.
pub(crate) const RERANK_POOL: u32 = 100;
const RERANK_FEATURE: &str = "andesms2_spectral_angle";
/// |scan RT - calibrated andes-rt RT| (minutes) of a PIN row, and its missing flag.
const RERANK_RT_DIFF: &str = "andesrt_rt_diff";
const RERANK_RT_MISSING: &str = "andesrt_missing";
/// Rounds of 3-sigma trimming of the per-file RT spread in the re-rank.
const RERANK_RT_TRIM_ROUNDS: usize = 5;
const RERANK_RT_TRIM_SIGMAS: f64 = 3.0;

fn spectrum_key<'a>(spec_id: &'a str, scan: &str) -> &'a str {
    let p: Vec<&str> = spec_id.rsplitn(4, '_').collect();
    if p.len() == 4 && p[2] == scan {
        p[3]
    } else {
        spec_id.rsplitn(3, '_').nth(2).unwrap_or(spec_id)
    }
}

/// Keeps the best `keep` rows of every scan of the PIN (by RawScore, the MS2 spectral angle and
/// the RT term) and returns the SpecIds of the dropped rows when `want_dropped`; an empty set
/// otherwise, which saves holding every dropped id when no output needs them.
pub(crate) fn rerank_pin(
    pin: &Path,
    keep: usize,
    want_dropped: bool,
) -> Result<std::collections::HashSet<String>, String> {
    use std::io::{BufRead, BufReader, BufWriter, Write};
    let t0 = Instant::now();
    let err = |e: std::io::Error| format!("{}: {e}", pin.display());
    let header = {
        let mut lines = BufReader::new(std::fs::File::open(pin).map_err(err)?).lines();
        lines.next().transpose().map_err(err)?.unwrap_or_default()
    };
    let h: Vec<&str> = header.split('\t').collect();
    let at = |n: &str| h.iter().position(|c| *c == n);
    let (Some(c_scan), Some(c_raw), Some(c_ms2)) =
        (at("ScanNr"), at("RawScore"), at(RERANK_FEATURE))
    else {
        return Ok(Default::default());
    };
    let c_rt = at(RERANK_RT_DIFF).zip(at(RERANK_RT_MISSING));
    let c_label = at("Label");
    let c_run = at("FileName");
    let need = c_scan
        .max(c_raw)
        .max(c_ms2)
        .max(c_rt.map_or(0, |(a, b)| a.max(b)))
        .max(c_label.unwrap_or(0))
        .max(c_run.unwrap_or(0))
        + 1;
    let mut group_of: rustc_hash::FxHashMap<String, u32> = rustc_hash::FxHashMap::default();
    let mut key = String::new();
    let mut run_of: rustc_hash::FxHashMap<String, u32> = rustc_hash::FxHashMap::default();
    let mut group = Vec::new();
    let mut raw = Vec::new();
    let mut ms2 = Vec::new();
    let mut rt_diff = Vec::new();
    let mut target = Vec::new();
    let mut run = Vec::new();
    struct Row<'a> {
        spectrum: &'a str,
        scan: &'a str,
        raw: f64,
        ms2: f64,
        rt_diff: f64,
        target: bool,
        run: &'a str,
    }
    crate::dia::blocks::read_blocks(
        pin,
        |_| Ok(()),
        |_, lines| {
            let parsed: Vec<Option<Row<'_>>> = lines
                .par_iter()
                .map(|l| {
                    let x: Vec<&str> = l.splitn(need + 1, '\t').collect();
                    if x.len() < need {
                        return None;
                    }
                    let (r, m) = (x[c_raw].parse::<f64>(), x[c_ms2].parse::<f64>());
                    let (rt_diff, target, run) = match c_rt {
                        Some((cd, cm)) => {
                            let missing = x[cm].parse::<f64>() != Ok(0.0);
                            (
                                if missing {
                                    f64::NAN
                                } else {
                                    x[cd].parse::<f64>().unwrap_or(f64::NAN)
                                },
                                c_label.is_some_and(|c| x[c] == "1"),
                                c_run.map_or("", |c| x[c]),
                            )
                        }
                        None => (f64::NAN, false, ""),
                    };
                    Some(Row {
                        spectrum: spectrum_key(x[0], x[c_scan]),
                        scan: x[c_scan],
                        raw: r.unwrap_or(f64::NAN),
                        ms2: m.unwrap_or(f64::NAN),
                        rt_diff,
                        target,
                        run,
                    })
                })
                .collect();
            for r in parsed {
                let Some(r) = r else {
                    return Err(format!("{}: short row while re-ranking", pin.display()));
                };
                key.clear();
                key.push_str(r.spectrum);
                key.push('\t');
                key.push_str(r.scan);
                let g = match group_of.get(&key) {
                    Some(&g) => g,
                    None => {
                        let g = group_of.len() as u32;
                        group_of.insert(key.clone(), g);
                        g
                    }
                };
                group.push(g);
                raw.push(r.raw);
                ms2.push(r.ms2);
                if c_rt.is_some() {
                    rt_diff.push(r.rt_diff);
                    target.push(r.target);
                    let id = match run_of.get(r.run) {
                        Some(&id) => id,
                        None => {
                            let id = run_of.len() as u32;
                            run_of.insert(r.run.to_string(), id);
                            id
                        }
                    };
                    run.push(id);
                }
            }
            Ok(())
        },
    )?;
    drop(group_of);
    let n_rows = group.len();
    let z = |v: &[f64]| -> Vec<f64> {
        let f: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
        let n = f.len().max(1) as f64;
        let mean = f.iter().sum::<f64>() / n;
        let sd = (f.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n).sqrt();
        v.iter()
            .map(|x| {
                if x.is_finite() && sd > 0.0 {
                    (x - mean) / sd
                } else {
                    0.0
                }
            })
            .collect()
    };
    let (zr, zm) = (z(&raw), z(&ms2));
    drop((raw, ms2));
    let mut score: Vec<f64> = zr.iter().zip(&zm).map(|(a, b)| a + b).collect();
    drop((zr, zm));
    if !rt_diff.is_empty() {
        let mut names: Vec<(String, u32)> = run_of.into_iter().collect();
        names.sort_unstable();
        add_rt_term(&mut score, &rt_diff, &target, &run, &group, &names);
    }
    drop((rt_diff, target, run));
    let mut order: Vec<usize> = (0..n_rows).collect();
    order.par_sort_unstable_by(|&a, &b| {
        group[a]
            .cmp(&group[b])
            .then(score[b].total_cmp(&score[a]))
            .then(a.cmp(&b))
    });
    let mut keep_row = vec![false; n_rows];
    let mut i = 0;
    while i < order.len() {
        let mut j = i;
        while j < order.len() && group[order[j]] == group[order[i]] {
            if j - i < keep {
                keep_row[order[j]] = true;
            }
            j += 1;
        }
        i = j;
    }
    drop((order, score, group));
    let kept = keep_row.iter().filter(|k| **k).count();
    let mut dropped =
        std::collections::HashSet::with_capacity(if want_dropped { n_rows - kept } else { 0 });
    let tmp = pin.with_file_name(format!(
        "{}.rerank.tmp",
        pin.file_name()
            .map_or_else(|| "pin".into(), |n| n.to_string_lossy())
    ));
    let io = |e: std::io::Error| format!("{}: {e}", tmp.display());
    let mut write_kept = || -> Result<(), String> {
        let mut w = BufWriter::new(std::fs::File::create(&tmp).map_err(io)?);
        w.write_all(header.as_bytes()).map_err(io)?;
        w.write_all(b"\n").map_err(io)?;
        let mut rows = 0usize;
        crate::dia::blocks::read_blocks(
            pin,
            |_| Ok(()),
            |first, lines| {
                if first + lines.len() > n_rows {
                    return Err(format!("{}: changed while re-ranking", pin.display()));
                }
                let parts: Vec<(String, Vec<String>)> = lines
                    .par_chunks(crate::dia::blocks::LINES_PER_TASK)
                    .enumerate()
                    .map(|(c, chunk)| {
                        let mut buf = String::new();
                        let mut gone = Vec::new();
                        for (j, l) in chunk.iter().enumerate() {
                            if keep_row[first + c * crate::dia::blocks::LINES_PER_TASK + j] {
                                buf.push_str(l);
                                buf.push('\n');
                            } else if want_dropped {
                                gone.push(l.split('\t').next().unwrap_or_default().to_string());
                            }
                        }
                        (buf, gone)
                    })
                    .collect();
                for (buf, gone) in parts {
                    w.write_all(buf.as_bytes()).map_err(io)?;
                    dropped.extend(gone);
                }
                rows = first + lines.len();
                Ok(())
            },
        )?;
        if rows != n_rows {
            return Err(format!("{}: changed while re-ranking", pin.display()));
        }
        w.flush().map_err(io)?;
        drop(w);
        std::fs::rename(&tmp, pin)
            .map_err(|e| format!("{} -> {}: {e}", tmp.display(), pin.display()))
    };
    if let Err(e) = write_kept() {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    log::info!(
        "kept {kept} of {n_rows} PIN rows, {keep} per scan by RawScore + {RERANK_FEATURE} [{:.2}s]",
        t0.elapsed().as_secs_f64()
    );
    Ok(dropped)
}

/// Adds the RT term of [`search::dia`] to the re-rank score of every row, with the
/// spread fitted per run (`run`, the id of the PIN's FileName in `names`, sorted by name; one
/// run without it): the target winners (best row of a scan `group` by the re-rank score) in the
/// better half of their run by that score give `MAD_TO_SD * median |RT difference|`,
/// re-estimated on the winners within `RERANK_RT_TRIM_SIGMAS` sigmas for
/// `RERANK_RT_TRIM_ROUNDS` rounds. A run with fewer than
/// [`search::dia::MIN_ANCHORS`] winners keeps the score without the term.
fn add_rt_term(
    score: &mut [f64],
    rt_diff: &[f64],
    target: &[bool],
    run: &[u32],
    group: &[u32],
    names: &[(String, u32)],
) {
    let n_groups = group.iter().max().map_or(0, |g| *g as usize + 1);
    let mut best = vec![usize::MAX; n_groups];
    for (i, &g) in group.iter().enumerate() {
        let b = &mut best[g as usize];
        if *b == usize::MAX || score[i].total_cmp(&score[*b]).is_gt() {
            *b = i;
        }
    }
    let mut winners: Vec<Vec<usize>> = vec![Vec::new(); names.len()];
    for &i in &best {
        if i != usize::MAX && target[i] && rt_diff[i].is_finite() {
            winners[run[i] as usize].push(i);
        }
    }
    drop(best);
    let mut sigma = vec![f64::NAN; names.len()];
    for (f, id) in names {
        let w = &mut winners[*id as usize];
        if w.is_empty() {
            continue;
        }
        w.sort_by(|&a, &b| score[b].total_cmp(&score[a]).then(a.cmp(&b)));
        w.truncate(w.len().div_ceil(2));
        let d: Vec<f64> = w.iter().map(|&i| rt_diff[i].abs()).collect();
        let mut s = f64::INFINITY;
        for _ in 0..RERANK_RT_TRIM_ROUNDS {
            let mut kept: Vec<f64> = d
                .iter()
                .copied()
                .filter(|v| *v < RERANK_RT_TRIM_SIGMAS * s)
                .collect();
            if kept.len() < search::dia::MIN_ANCHORS {
                break;
            }
            s = MAD_TO_SD * median_mut(&mut kept);
        }
        if s.is_finite() && s > 0.0 {
            log::info!(
                target: "dia",
                "re-rank RT term: run {f:?}: sigma {s:.3} min from {} target winners",
                w.len()
            );
            sigma[*id as usize] = s;
        }
    }
    for i in 0..score.len() {
        let s = sigma[run[i] as usize];
        if s.is_finite() {
            score[i] += search::dia::rt_penalty(rt_diff[i], s);
        }
    }
}

fn median_mut(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

type WindowKey = (usize, i64, i64, Option<(u32, u32)>);

/// The m/z at which a fragment of theoretical m/z `mz` is looked up in a run whose fragment peaks
/// sit `shift_ppm` off (observed − theoretical, relative to the theoretical m/z).
pub(crate) fn centre(mz: f64, shift_ppm: f64) -> f64 {
    mz * (1.0 + shift_ppm * 1e-6)
}

/// The runs of a search: `ends` is each run's end index in the spectra, `shift_ppm` each run's
/// fragment m/z offset (ppm) by which the first pass recentred its peaks. A run without an
/// entry, or with 0, was not recentred (fixed fragment tolerance, low-resolution acquisition, or
/// a measurement that did not run); its fragments are looked up at their theoretical m/z.
/// `ms1_shift_ppm` is each run's MS1 m/z offset (ppm) by which its survey peaks were recentred
/// (0 or no entry: not recentred); it is stored with a study run's nominees so the transfer
/// re-read recentres the same way. `frag_tol_ppm` is each run's fragment matching tolerance
/// (ppm) learned from its measured fragment mass-error spread (`None` or no entry: not measured).
#[derive(Clone, Copy)]
pub(crate) struct Runs<'a> {
    pub(crate) ends: &'a [usize],
    pub(crate) shift_ppm: &'a [f64],
    pub(crate) ms1_shift_ppm: &'a [f64],
    pub(crate) frag_tol_ppm: &'a [Option<f64>],
    /// Each run's DIA scan 1/K0 tables (one per run, or empty without ion mobility).
    pub(crate) scan_k0: &'a [input::DiaScanMobility],
}

impl<'a> Runs<'a> {
    /// The runs ending at `ends` with first-pass offsets `shift_ppm` (one per run, or empty)
    /// and no MS1 recentring.
    pub(crate) fn new(ends: &'a [usize], shift_ppm: &'a [f64]) -> Self {
        Self {
            ends,
            shift_ppm,
            ms1_shift_ppm: &[],
            frag_tol_ppm: &[],
            scan_k0: &[],
        }
    }

    /// The same runs with each run's DIA scan 1/K0 tables `scan_k0` (one per run, or empty).
    pub(crate) fn with_scan_k0(self, scan_k0: &'a [input::DiaScanMobility]) -> Self {
        Self { scan_k0, ..self }
    }

    /// The same runs with learned fragment tolerances `frag_tol_ppm` (one per run, or empty).
    pub(crate) fn with_fragment_tolerance_ppm(self, frag_tol_ppm: &'a [Option<f64>]) -> Self {
        Self {
            frag_tol_ppm,
            ..self
        }
    }

    /// The fragment matching tolerance (ppm) learned for run `run`, if its spread was measured.
    pub(crate) fn run_fragment_tol_ppm(&self, run: usize) -> Option<f64> {
        self.frag_tol_ppm
            .get(run)
            .copied()
            .flatten()
            .filter(|t| t.is_finite() && *t > 0.0)
    }

    /// The same runs with MS1 offsets `ms1_shift_ppm` (one per run, or empty).
    pub(crate) fn with_ms1_shift_ppm(self, ms1_shift_ppm: &'a [f64]) -> Self {
        Self {
            ms1_shift_ppm,
            ..self
        }
    }

    /// The MS1 m/z offset (ppm) by which run `run`'s survey peaks were recentred.
    pub(crate) fn run_ms1_shift_ppm(&self, run: usize) -> f64 {
        self.ms1_shift_ppm.get(run).copied().unwrap_or(0.0)
    }

    /// The first-pass fragment m/z offset (ppm) of run `run`.
    pub(crate) fn run_shift_ppm(&self, run: usize) -> f64 {
        self.shift_ppm.get(run).copied().unwrap_or(0.0)
    }

    /// The first-pass fragment m/z offset (ppm) of the run holding spectrum `spec`.
    pub(crate) fn spectrum_shift_ppm(&self, spec: usize) -> f64 {
        self.run_shift_ppm(self.ends.partition_point(|&e| e <= spec))
    }
}

pub(crate) fn windows(
    spectra: &[Spectrum],
    run_ends: &[usize],
) -> (Vec<(u32, u32)>, Vec<Vec<u32>>) {
    let run_of = |i: usize| run_ends.partition_point(|&e| e <= i);
    let mut by_window: std::collections::BTreeMap<WindowKey, Vec<u32>> =
        std::collections::BTreeMap::new();
    for (i, s) in spectra.iter().enumerate() {
        let t = s.isolation_target_mz.unwrap_or(s.precursor_mz);
        let width =
            s.isolation_lower_offset.unwrap_or(0.0) + s.isolation_upper_offset.unwrap_or(0.0);
        let centi = |x: f64| (x * 100.0).round() as i64;
        by_window
            .entry((run_of(i), centi(t), centi(width), s.mobility_window))
            .or_default()
            .push(i as u32);
    }
    let rt = |i: u32| spectra[i as usize].rt_seconds.unwrap_or(0.0);
    let mut slot = vec![(0u32, 0u32); spectra.len()];
    let mut windows: Vec<Vec<u32>> = Vec::with_capacity(by_window.len());
    for (_, mut v) in by_window {
        v.sort_by(|&a, &b| rt(a).total_cmp(&rt(b)));
        for (p, &i) in v.iter().enumerate() {
            slot[i as usize] = (windows.len() as u32, p as u32);
        }
        windows.push(v);
    }
    (slot, windows)
}

/// The scans of `spec`'s isolation window within [`HALF_CYCLES`] of it, as spectrum indices in
/// retention-time order, and the position of `spec` among them.
pub(crate) fn neighbours<'a>(
    slot: &[(u32, u32)],
    windows: &'a [Vec<u32>],
    spec: usize,
) -> (&'a [u32], usize) {
    let (w, p) = slot[spec];
    let win = &windows[w as usize];
    let (p, lo) = (p as usize, (p as usize).saturating_sub(HALF_CYCLES));
    let hi = (p + HALF_CYCLES + 1).min(win.len());
    (&win[lo..hi], p - lo)
}

/// Adds the co-elution `COLUMNS` to every row of the PIN; `ms1` is [`ms1_indexes`] of the run's
/// MS1 scans, `n_ms1` their number before indexing (for the log). Fragments are looked up at
/// their [`centre`] under each run's first-pass offset in `runs`.
pub(crate) fn add_to_pin(
    pin: &Path,
    spectra: &[Spectrum],
    runs: Runs,
    ms1: &[Option<Ms1RunIndex>],
    n_ms1: usize,
) -> Result<(), String> {
    let run_ends = runs.ends;
    let t0 = Instant::now();
    let cols: Vec<String> = COLUMNS.iter().map(|c| c.to_string()).collect();
    let table = read_pin(pin, spectra, &cols)?;
    let run_of = |i: usize| run_ends.partition_point(|&e| e <= i);
    let rt = |i: u32| spectra[i as usize].rt_seconds.unwrap_or(0.0);
    let (slot, windows) = windows(spectra, run_ends);
    for run in 0..run_ends.len() {
        match runs.run_fragment_tol_ppm(run) {
            Some(t) => log::info!(
                target: "dia",
                "co-elution columns, run {run}: fragments matched within {t:.1} ppm, learned from \
                 the run's fragment mass-error spread"
            ),
            None => log::info!(
                target: "dia",
                "co-elution columns, run {run}: fragment spread not measured, fragments matched \
                 within the default {FRAG_PPM:.1} ppm (apex sums {SUM_PPM:.1} ppm)"
            ),
        }
    }

    let mut best_of_spec: rustc_hash::FxHashMap<u32, f64> = rustc_hash::FxHashMap::default();
    for r in &table.rows {
        if r.spec != NONE {
            let b = best_of_spec.entry(r.spec).or_insert(f64::NEG_INFINITY);
            *b = b.max(r.score);
        }
    }
    let mut by_precursor: rustc_hash::FxHashMap<(u32, u8, u32), Vec<(u32, bool)>> =
        rustc_hash::FxHashMap::default();
    for r in &table.rows {
        if r.spec == NONE || r.form == NONE {
            continue;
        }
        let (w, p) = slot[r.spec as usize];
        by_precursor
            .entry((r.form, r.charge, w))
            .or_default()
            .push((p, r.score >= best_of_spec[&r.spec]));
    }
    let support = |form: u32, charge: u8, w: u32, p: u32| -> (f64, f64) {
        let mut seen: Vec<(u32, bool)> = by_precursor
            .get(&(form, charge, w))
            .map(|v| {
                v.iter()
                    .copied()
                    .filter(|&(q, _)| q != p && q.abs_diff(p) as usize <= HALF_CYCLES)
                    .collect()
            })
            .unwrap_or_default();
        seen.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
        seen.dedup_by_key(|s| s.0);
        (
            seen.len() as f64,
            seen.iter().filter(|s| s.1).count() as f64,
        )
    };

    let feats: Vec<[f64; COLUMNS.len()]> = table
        .rows
        .par_iter()
        .map(|r| {
            if r.spec == NONE || r.form == NONE || r.charge == 0 {
                return [0.0; COLUMNS.len()];
            }
            let (w, p) = slot[r.spec as usize];
            let win = &windows[w as usize];
            let (p, lo) = (p as usize, (p as usize).saturating_sub(HALF_CYCLES));
            let hi = (p + HALF_CYCLES + 1).min(win.len());
            let scans: Vec<&[(f64, f32)]> = win[lo..hi]
                .iter()
                .map(|&i| spectra[i as usize].peaks.as_slice())
                .collect();
            let rts: Vec<f64> = win[lo..hi].iter().map(|&i| rt(i)).collect();
            let run = run_of(r.spec as usize);
            let shift_ppm = runs.run_shift_ppm(run);
            let tol_ppm = runs.run_fragment_tol_ppm(run);
            let mut f = row_features(
                &scans,
                p - lo,
                &rts,
                &table.forms[r.form as usize].1,
                r.charge,
                ms1.get(run).and_then(Option::as_ref),
                (shift_ppm, tol_ppm),
            );
            let (s_any, s_top) = support(r.form, r.charge, w, p as u32);
            f[11] = s_any;
            f[12] = s_top;
            let nb = |k: Option<usize>| k.map(|k| spectra[win[k] as usize].peaks.as_slice());
            let (n2, frac2, gain) = apex_sum(
                spectra[r.spec as usize].peaks.as_slice(),
                nb(p.checked_sub(1)),
                nb((p + 1 < win.len()).then_some(p + 1)),
                &table.forms[r.form as usize].1,
                r.charge,
                (shift_ppm, tol_ppm),
            );
            f[13] = n2;
            f[14] = frac2;
            f[15] = gain;
            f
        })
        .collect();
    let values: Vec<Vec<f64>> = (0..COLUMNS.len())
        .into_par_iter()
        .map(|c| feats.iter().map(|f| f[c]).collect())
        .collect();
    write_pin(pin, &table, &cols, &values)?;
    log::info!(
        "added {} co-elution columns to {} PIN rows ({} isolation windows, {n_ms1} MS1 scans) in {:.2} s",
        COLUMNS.len(),
        table.rows.len(),
        windows.len(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

/// The MS1 index of each run's scans, `None` for a run without MS1 scans; built once and shared
/// by the pool scores, pass 2 and the co-elution columns.
pub(crate) fn ms1_indexes(ms1: Vec<Vec<Ms1Scan>>) -> Vec<Option<Ms1RunIndex>> {
    ms1.into_iter()
        .map(|s| (!s.is_empty()).then(|| Ms1RunIndex::new(s)))
        .collect()
}

pub(crate) const EVIDENCE_COLUMNS: [&str; 5] = [
    "dia_sum3_angle",
    "dia_sum3_explained",
    "dia_pf_corr",
    "dia_pf_clean",
    "dia_proj_angle",
];
const EVIDENCE_TOP: usize = 8;

fn angle(p: &[f64], o: &[f64]) -> f64 {
    let dot: f64 = p.iter().zip(o).map(|(a, b)| a * b).sum();
    let (np, no) = (
        p.iter().map(|v| v * v).sum::<f64>().sqrt(),
        o.iter().map(|v| v * v).sum::<f64>().sqrt(),
    );
    if np > 0.0 && no > 0.0 {
        1.0 - 2.0 * (dot / (np * no)).clamp(-1.0, 1.0).acos() / std::f64::consts::PI
    } else {
        0.0
    }
}

#[cfg(test)]
pub(crate) fn evidence(
    pred: &[f32],
    ions: &[(bool, u8)],
    mass: &Mass,
    charge: u8,
    scans: &[&[(f64, f32)]],
    center: usize,
    tol: FragmentTolerance,
) -> [f64; EVIDENCE_COLUMNS.len()] {
    let (frags, traces) = fragment_evidence(pred, ions, mass, charge, scans, tol);
    let mut e = EvidenceScratch::default();
    evidence_of(&frags, &traces, scans.len(), center, &mut e)
}

/// The predicted fragments of a row and their [`fragment_traces`] over `scans`.
#[cfg(test)]
pub(crate) fn fragment_evidence(
    pred: &[f32],
    ions: &[(bool, u8)],
    mass: &Mass,
    charge: u8,
    scans: &[&[(f64, f32)]],
    tol: FragmentTolerance,
) -> (Vec<(f64, f64)>, Vec<f64>) {
    let mut frags = Vec::new();
    fragments(pred, ions, mass, charge, &mut frags);
    let traces = fragment_traces(&frags, scans, tol);
    (frags, traces)
}

/// Fills `frags` with the predicted fragments of a row (`(m/z, predicted intensity)`, in the
/// order of [`onnx_infer::predictors::spectral::ms2_features_with`]).
fn fragments(
    pred: &[f32],
    ions: &[(bool, u8)],
    mass: &Mass,
    charge: u8,
    frags: &mut Vec<(f64, f64)>,
) {
    frags.clear();
    let n = mass.res.len();
    let total: f64 = mass.res.iter().sum::<f64>() + mass.nterm;
    let mut prefix = mass.nterm;
    for i in 0..n.saturating_sub(1) {
        prefix += mass.res[i];
        for (k, &(b, z)) in ions.iter().enumerate() {
            if z > charge {
                continue;
            }
            let neutral = if b { prefix } else { total - prefix + H2O };
            let p = pred.get(i * ions.len() + k).copied().unwrap_or(0.0) as f64;
            frags.push(((neutral + z as f64 * PROTON) / z as f64, p.max(0.0)));
        }
    }
}

/// The fragments of one prediction (a peptidoform at a charge) and their trace values in each
/// scan that one of its rows has used so far. Rows of the same prediction whose neighbour scans
/// overlap search each shared scan once: a scan's values depend only on the fragments and that
/// scan's peaks, so every row gets the `fragment_traces` of its own [`neighbours`]. One value
/// is reused across predictions, which keeps its buffers.
#[derive(Default)]
pub(crate) struct SharedTraces {
    frags: Vec<(f64, f64)>,
    order: Vec<usize>,
    scan_of: rustc_hash::FxHashMap<u32, usize>,
    values: Vec<f64>,
    row: Vec<f64>,
    evidence: EvidenceScratch,
}

impl SharedTraces {
    /// Starts the prediction `pred` of a peptidoform of `mass` at `charge`.
    pub(crate) fn reset(&mut self, pred: &[f32], ions: &[(bool, u8)], mass: &Mass, charge: u8) {
        fragments(pred, ions, mass, charge, &mut self.frags);
        mz_order(&self.frags, &mut self.order);
        self.scan_of.clear();
        self.values.clear();
    }

    /// The prediction's fragments, in the order of its traces.
    #[cfg(test)]
    pub(crate) fn frags(&self) -> &[(f64, f64)] {
        &self.frags
    }

    /// Makes the row on spectrum `spec` the current row: [`Self::traces`] become its
    /// `fragment_traces` over its [`neighbours`]. Returns their number and the row's own position
    /// among them. Fragments are looked up at their [`centre`] under `shift_ppm`, the first-pass
    /// offset of the run holding `spec` (all its neighbours are in the same run).
    pub(crate) fn row(
        &mut self,
        spectra: &[Spectrum],
        slot: &[(u32, u32)],
        windows: &[Vec<u32>],
        spec: usize,
        tol: FragmentTolerance,
        shift_ppm: f64,
    ) -> (usize, usize) {
        let (ids, center) = neighbours(slot, windows, spec);
        let (nf, ns) = (self.frags.len(), ids.len());
        let out = &mut self.row;
        out.clear();
        out.resize(nf * ns, 0.0);
        for (s, &id) in ids.iter().enumerate() {
            let next = self.scan_of.len();
            let at = *self.scan_of.entry(id).or_insert(next);
            if at == next {
                self.values.resize((at + 1) * nf, 0.0);
                scan_trace(
                    &self.frags,
                    &self.order,
                    spectra[id as usize].peaks.as_slice(),
                    tol,
                    shift_ppm,
                    &mut self.values[at * nf..],
                    1,
                );
            }
            for (k, &v) in self.values[at * nf..(at + 1) * nf].iter().enumerate() {
                out[k * ns + s] = v;
            }
        }
        (ns, center)
    }

    /// The traces of the current row, fragment-major.
    pub(crate) fn traces(&self) -> &[f64] {
        &self.row
    }

    /// The [`evidence_of`] of the current row, of `ns` scans with its own at `center`.
    pub(crate) fn evidence(&mut self, ns: usize, center: usize) -> [f64; EVIDENCE_COLUMNS.len()] {
        evidence_of(&self.frags, &self.row, ns, center, &mut self.evidence)
    }
}

/// The buffers of [`evidence_of`], kept across rows.
#[derive(Default)]
pub(crate) struct EvidenceScratch {
    p: Vec<f64>,
    sum3: Vec<f64>,
    top: Vec<usize>,
    norm: Vec<f64>,
    v: Vec<f64>,
    profile: Vec<f64>,
    corrs: Vec<f64>,
    proj: Vec<f64>,
    ptop: Vec<f64>,
}

/// The `EVIDENCE_COLUMNS` of a row from its fragments and their traces: `ns` scans per fragment
/// trace, the row's own scan at `center`.
pub(crate) fn evidence_of(
    frags: &[(f64, f64)],
    traces: &[f64],
    ns: usize,
    center: usize,
    e: &mut EvidenceScratch,
) -> [f64; EVIDENCE_COLUMNS.len()] {
    let trace = |k: usize| &traces[k * ns..(k + 1) * ns];
    let p = &mut e.p;
    p.clear();
    p.extend(frags.iter().map(|f| f.1));
    let p = &*p;
    let lo = center.saturating_sub(1);
    let hi = (center + 2).min(ns);
    let apex = (lo..hi)
        .max_by(|&x, &y| {
            let at = |s: usize| (0..frags.len()).map(|k| trace(k)[s] * p[k]).sum::<f64>();
            at(x)
                .total_cmp(&at(y))
                .then(y.abs_diff(center).cmp(&x.abs_diff(center)))
        })
        .unwrap_or(center);
    let (a, b) = (apex.saturating_sub(1), (apex + 2).min(ns));
    e.sum3.clear();
    e.sum3
        .extend((0..frags.len()).map(|k| trace(k)[a..b].iter().sum::<f64>()));
    let sum3 = &e.sum3;
    let sp: f64 = p.iter().sum();
    let sum3_angle = angle(p, sum3);
    let sum3_explained = if sp > 0.0 {
        p.iter()
            .zip(sum3)
            .filter(|(_, o)| **o > 0.0)
            .map(|(v, _)| v)
            .sum::<f64>()
            / sp
    } else {
        0.0
    };

    let top = &mut e.top;
    top.clear();
    top.extend(0..frags.len());
    top.sort_by(|&x, &y| p[y].total_cmp(&p[x]));
    top.truncate(EVIDENCE_TOP);
    let top = &*top;
    e.norm.clear();
    for &k in top {
        let m = trace(k).iter().cloned().fold(0.0, f64::max);
        e.norm
            .extend(trace(k).iter().map(|v| if m > 0.0 { v / m } else { 0.0 }));
    }
    let norm = &e.norm;
    let v = &mut e.v;
    e.profile.clear();
    e.profile.extend((0..ns).map(|s| {
        v.clear();
        v.extend((0..top.len()).map(|t| norm[t * ns + s]));
        v.sort_by(f64::total_cmp);
        match v.len() {
            0 => 0.0,
            n if n % 2 == 1 => v[n / 2],
            n => (v[n / 2 - 1] + v[n / 2]) / 2.0,
        }
    }));
    let profile = &e.profile;
    let pn = profile.len().max(1) as f64;
    let pm = profile.iter().sum::<f64>() / pn;
    let pvar: f64 = profile.iter().map(|v| (v - pm) * (v - pm)).sum();
    e.corrs.clear();
    e.corrs
        .extend(top.iter().map(|&k| pearson(trace(k), profile)));
    let corrs = &e.corrs;
    let pf_corr = corrs.iter().sum::<f64>() / corrs.len().max(1) as f64;
    let pf_clean =
        corrs.iter().filter(|&&c| c >= COELUTE_MIN_CORR).count() as f64 / top.len().max(1) as f64;
    e.proj.clear();
    e.proj.extend(top.iter().map(|&k| {
        let tm = trace(k).iter().sum::<f64>() / pn;
        let cov: f64 = trace(k)
            .iter()
            .zip(profile)
            .map(|(x, y)| (x - tm) * (y - pm))
            .sum();
        if pvar > 0.0 {
            (cov / pvar).max(0.0)
        } else {
            0.0
        }
    }));
    e.ptop.clear();
    e.ptop.extend(top.iter().map(|&k| p[k]));
    [
        sum3_angle,
        sum3_explained,
        pf_corr,
        pf_clean,
        angle(&e.ptop, &e.proj),
    ]
}

/// The highest peak intensity within `tol` of each fragment's m/z in each scan, fragment-major
/// (`frags.len()` rows of `scans.len()` values; 0 without a peak). Each scan's peaks are walked
/// once, in the fragments' m/z order, instead of a binary search per fragment; a window whose
/// lower edge falls below the previous one is searched afresh, so every fragment sees the peaks
/// a binary search would give it.
#[cfg(test)]
fn fragment_traces(
    frags: &[(f64, f64)],
    scans: &[&[(f64, f32)]],
    tol: FragmentTolerance,
) -> Vec<f64> {
    let ns = scans.len();
    let mut order = Vec::new();
    mz_order(frags, &mut order);
    let mut out = vec![0.0f64; frags.len() * ns];
    for (s, peaks) in scans.iter().enumerate() {
        scan_trace(frags, &order, peaks, tol, 0.0, &mut out[s..], ns);
    }
    out
}

/// Fills `order` with the fragment indices in m/z order.
fn mz_order(frags: &[(f64, f64)], order: &mut Vec<usize>) {
    order.clear();
    order.extend(0..frags.len());
    order.sort_by(|&a, &b| frags[a].0.total_cmp(&frags[b].0));
}

/// The `fragment_traces` values of one scan: fragment `k`'s highest peak within `tol` goes
/// to `out[k * stride]`. `order` is [`mz_order`] of `frags`; each fragment is looked up at its
/// [`centre`] under `shift_ppm`, which keeps that order.
fn scan_trace(
    frags: &[(f64, f64)],
    order: &[usize],
    peaks: &[(f64, f32)],
    tol: FragmentTolerance,
    shift_ppm: f64,
    out: &mut [f64],
    stride: usize,
) {
    let mut lo = 0usize;
    let mut prev = f64::NEG_INFINITY;
    for &k in order {
        let mz = centre(frags[k].0, shift_ppm);
        let w = tol.window(mz);
        let edge = mz - w;
        if edge >= prev {
            while lo < peaks.len() && peaks[lo].0 < edge {
                lo += 1;
            }
        } else {
            lo = peaks.partition_point(|p| p.0 < edge);
        }
        prev = edge;
        out[k * stride] = peaks[lo..]
            .iter()
            .take_while(|p| p.0 <= mz + w)
            .fold(0.0, |m, p| f64::max(m, p.1 as f64));
    }
}

fn best_peak(peaks: &[(f64, f32)], mz: f64, tol_ppm: f64) -> Option<(f64, f32)> {
    let tol = mz * tol_ppm * 1e-6;
    let lo = peaks.partition_point(|p| p.0 < mz - tol);
    peaks[lo..]
        .iter()
        .take_while(|p| p.0 <= mz + tol)
        .copied()
        .max_by(|a, b| a.1.total_cmp(&b.1))
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    if a.len() < 3 {
        return 0.0;
    }
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        sab += (x - ma) * (y - mb);
        saa += (x - ma) * (x - ma);
        sbb += (y - mb) * (y - mb);
    }
    if saa <= 0.0 || sbb <= 0.0 {
        0.0
    } else {
        sab / (saa * sbb).sqrt()
    }
}

/// The co-elution columns of a row from its window's `scans` (its own at `center`); fragments are
/// looked up at their [`centre`] under the run's first-pass offset `shift_ppm`, within the run's
/// learned fragment tolerance `tol_ppm` ([`FRAG_PPM`] when `None`).
fn row_features(
    scans: &[&[(f64, f32)]],
    center: usize,
    rts: &[f64],
    mass: &Mass,
    charge: u8,
    ms1: Option<&Ms1RunIndex>,
    (shift_ppm, tol_ppm): (f64, Option<f64>),
) -> [f64; COLUMNS.len()] {
    let frag_ppm = tol_ppm.unwrap_or(FRAG_PPM);
    let n = mass.res.len();
    let total: f64 = mass.res.iter().sum::<f64>() + mass.nterm;
    let mut ions: Vec<f64> = Vec::new();
    let mut prefix = mass.nterm;
    for i in 0..n.saturating_sub(1) {
        prefix += mass.res[i];
        let (b_len, y_len) = (i + 1, n - i - 1);
        for z in 1..=(if charge >= 3 { 2 } else { 1 }) {
            let zf = z as f64;
            if b_len >= MIN_ION_LEN {
                ions.push(centre((prefix + zf * PROTON) / zf, shift_ppm));
            }
            if y_len >= MIN_ION_LEN {
                ions.push(centre((total - prefix + H2O + zf * PROTON) / zf, shift_ppm));
            }
        }
    }
    let here = scans[center];
    let mut matched: Vec<(f64, f32)> = ions
        .iter()
        .filter_map(|&mz| best_peak(here, mz, frag_ppm).map(|(_, i)| (mz, i)))
        .collect();
    let n_frag = matched.len() as f64;
    matched.sort_by(|a, b| b.1.total_cmp(&a.1));
    matched.truncate(TOP_FRAGMENTS);
    let traces: Vec<Vec<f64>> = matched
        .iter()
        .map(|&(mz, _)| {
            scans
                .iter()
                .map(|s| best_peak(s, mz, frag_ppm).map_or(0.0, |p| p.1 as f64))
                .collect()
        })
        .collect();
    let summed: Vec<f64> = (0..scans.len())
        .map(|k| traces.iter().map(|t| t[k]).sum())
        .collect();
    let corrs: Vec<f64> = traces
        .iter()
        .map(|t| {
            let rest: Vec<f64> = summed.iter().zip(t).map(|(s, x)| s - x).collect();
            pearson(t, &rest)
        })
        .collect();
    let frag_corr = if corrs.len() >= 2 {
        corrs.iter().sum::<f64>() / corrs.len() as f64
    } else {
        0.0
    };
    let coelute = corrs.iter().filter(|&&c| c >= COELUTE_MIN_CORR).count() as f64;
    let (apex, apex_v) =
        summed
            .iter()
            .enumerate()
            .fold((center, 0.0), |b, (k, &v)| if v > b.1 { (k, v) } else { b });
    let apex_offset = apex.abs_diff(center) as f64;
    let apex_frac = if apex_v > 0.0 {
        summed[center] / apex_v
    } else {
        0.0
    };

    let z = charge as f64;
    let mono = (total + H2O) / z + PROTON;
    let (mut ms1_corr, mut found, mut abs_ppm, mut log_int, mut iso_cos) =
        (0.0, 0.0, MS1_PPM, 0.0, 0.0);
    if let Some(ms1) = ms1 {
        let trace: Vec<f64> = rts
            .iter()
            .map(|&t| {
                ms1.nearest_scan(t)
                    .and_then(|i| best_peak(&ms1.scan(i).peaks, mono, MS1_PPM))
                    .map_or(0.0, |p| p.1 as f64)
            })
            .collect();
        ms1_corr = pearson(&trace, &summed);
        if let Some(i) = ms1.nearest_scan(rts[center]) {
            let peaks = &ms1.scan(i).peaks;
            if let Some((mz, int)) = best_peak(peaks, mono, MS1_PPM) {
                found = 1.0;
                abs_ppm = ((mz - mono) / mono * 1e6).abs();
                log_int = (int as f64).max(1.0).log10();
                let obs: Vec<f64> = (0..3)
                    .map(|k| {
                        best_peak(peaks, mono + k as f64 * ISOTOPE / z, MS1_PPM)
                            .map_or(0.0, |p| p.1 as f64)
                    })
                    .collect();
                let theo = averagine_isotope_envelope(total + H2O, 3);
                let dot: f64 = obs.iter().zip(&theo).map(|(a, b)| a * b).sum();
                let (na, nb) = (
                    obs.iter().map(|v| v * v).sum::<f64>().sqrt(),
                    theo.iter().map(|v| v * v).sum::<f64>().sqrt(),
                );
                iso_cos = if na > 0.0 && nb > 0.0 {
                    dot / (na * nb)
                } else {
                    0.0
                };
            }
        }
    }
    let frag_log_int = traces
        .iter()
        .map(|t| t[center])
        .sum::<f64>()
        .max(1.0)
        .log10();
    [
        frag_corr,
        coelute,
        apex_offset,
        apex_frac,
        ms1_corr,
        found,
        abs_ppm,
        log_int,
        iso_cos,
        frag_log_int,
        n_frag,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    ]
}

/// The ions of a row present in at least two of its scan and the previous and next cycle, their
/// share, and the ions absent here but present next to it; fragments are looked up at their
/// [`centre`] under the run's first-pass offset `shift_ppm`, within the run's learned fragment
/// tolerance `tol_ppm` ([`SUM_PPM`] when `None`).
fn apex_sum(
    here: &[(f64, f32)],
    prev: Option<&[(f64, f32)]>,
    next: Option<&[(f64, f32)]>,
    mass: &Mass,
    charge: u8,
    (shift_ppm, tol_ppm): (f64, Option<f64>),
) -> (f64, f64, f64) {
    let sum_ppm = tol_ppm.unwrap_or(SUM_PPM);
    let n = mass.res.len();
    let total: f64 = mass.res.iter().sum::<f64>() + mass.nterm;
    let mut prefix = mass.nterm;
    let (mut ions, mut n2, mut gain) = (0usize, 0usize, 0usize);
    let has =
        |s: Option<&[(f64, f32)]>, mz: f64| s.is_some_and(|s| best_peak(s, mz, sum_ppm).is_some());
    for i in 0..n.saturating_sub(1) {
        prefix += mass.res[i];
        let (b_len, y_len) = (i + 1, n - i - 1);
        for z in 1..=charge.min(2) {
            let zf = z as f64;
            let b = (b_len >= MIN_ION_LEN).then(|| (prefix + zf * PROTON) / zf);
            let y = (y_len >= MIN_ION_LEN).then(|| (total - prefix + H2O + zf * PROTON) / zf);
            for mz in [b, y].into_iter().flatten().map(|mz| centre(mz, shift_ppm)) {
                ions += 1;
                let (a, b, c) = (has(Some(here), mz), has(prev, mz), has(next, mz));
                if a as u8 + b as u8 + c as u8 >= 2 {
                    n2 += 1;
                }
                if !a && (b || c) {
                    gain += 1;
                }
            }
        }
    }
    let frac = if ions > 0 {
        n2 as f64 / ions as f64
    } else {
        0.0
    };
    (n2 as f64, frac, gain as f64)
}

pub(crate) const RT_REFINED: &str = "dia_rt_refined_err";
const RT_MIN_ANCHORS: usize = 300;

pub(crate) fn refine_rt(
    pin: &Path,
    spectra: &[Spectrum],
    accepted: &(dyn Fn(&str) -> bool + Sync),
) -> Result<bool, String> {
    use model_train::gbdt::train::{train_gbdt_regression, RegressionDataset, TrainParams};

    let t0 = Instant::now();
    let table = read_pin(pin, spectra, &[RT_REFINED.to_string()])?;
    let cols: std::cell::OnceCell<Option<(usize, usize, usize)>> = std::cell::OnceCell::new();
    let mut files: Vec<String> = Vec::new();
    let mut run = Vec::with_capacity(table.rows.len());
    let mut anchor = Vec::with_capacity(table.rows.len());
    let mut pred = Vec::with_capacity(table.rows.len());
    crate::dia::blocks::read_blocks(
        pin,
        |header| {
            let h: Vec<&str> = header.split('\t').collect();
            let at = |n: &str| h.iter().position(|c| *c == n);
            let _ = cols.set(
                match (at("SpecId"), at("FileName"), at("andesrt_predicted_rt")) {
                    (Some(a), Some(b), Some(c)) => Some((a, b, c)),
                    _ => None,
                },
            );
            Ok(())
        },
        |_, lines| {
            let Some(&Some((c_id, c_file, c_pred))) = cols.get() else {
                return Ok(());
            };
            let parsed: Vec<(&str, bool, f64)> = lines
                .par_iter()
                .map(|line| {
                    let x: Vec<&str> = line.split('\t').collect();
                    (
                        x[c_file],
                        accepted(x[c_id]),
                        x[c_pred].parse::<f64>().unwrap_or(f64::NAN),
                    )
                })
                .collect();
            for (f, a, p) in parsed {
                run.push(files.iter().position(|g| g == f).unwrap_or_else(|| {
                    files.push(f.to_string());
                    files.len() - 1
                }));
                anchor.push(a);
                pred.push(p);
            }
            Ok(())
        },
    )?;
    if !matches!(cols.get(), Some(Some(_))) {
        return Ok(false);
    }
    if run.len() != table.rows.len() {
        return Err(format!("{}: rows changed while refining RT", pin.display()));
    }
    let obs: Vec<f64> = table
        .rows
        .iter()
        .map(|r| {
            (r.spec != NONE)
                .then(|| spectra[r.spec as usize].rt_seconds)
                .flatten()
                .map_or(f64::NAN, |t| t / 60.0)
        })
        .collect();
    const AA: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let form_x: Vec<Vec<f32>> = table
        .forms
        .iter()
        .map(|(f, _)| {
            let mut v = vec![0f32; AA.len() + 2];
            for b in f.seq.bytes() {
                if let Some(i) = AA.iter().position(|&a| a == b) {
                    v[i] += 1.0;
                }
            }
            v[AA.len()] = f.seq.len() as f32;
            v[AA.len() + 1] = f
                .mods
                .iter()
                .filter(|(_, m)| *m == onnx_infer::predictors::form::Mod::OXIDATION)
                .count() as f32;
            v
        })
        .collect();
    let nf = AA.len() + 3;
    let names: Vec<String> = (0..nf).map(|i| format!("f{i}")).collect();
    let row_x = |i: usize| {
        let mut v = form_x[table.rows[i].form as usize].clone();
        v.push(pred[i] as f32);
        v
    };
    let usable = |i: usize| {
        let r = &table.rows[i];
        r.form != NONE && pred[i].is_finite() && obs[i].is_finite()
    };
    let fold = |i: usize| (table.rows[i].form as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 40;

    let mut err = vec![f64::NAN; table.rows.len()];
    let mut report = Vec::new();
    let mut skipped = Vec::new();
    let mut by_run: Vec<Vec<usize>> = vec![Vec::new(); files.len()];
    for i in (0..table.rows.len()).filter(|&i| usable(i)) {
        by_run[run[i]].push(i);
    }
    for (r, rows) in by_run.into_iter().enumerate() {
        let anchors: Vec<usize> = rows
            .iter()
            .copied()
            .filter(|&i| anchor[i] && !table.rows[i].decoy)
            .collect();
        if anchors.len() < RT_MIN_ANCHORS {
            report.push(format!("{}: {} anchors, skipped", files[r], anchors.len()));
            skipped.push(files[r].to_string());
            continue;
        }
        let models: Vec<_> = (0..3u64)
            .into_par_iter()
            .map(|k| {
                let train: Vec<usize> = anchors
                    .iter()
                    .copied()
                    .filter(|&i| fold(i) % 3 != k)
                    .collect();
                let ds = RegressionDataset {
                    x: train.iter().flat_map(|&i| row_x(i)).collect(),
                    y: train.iter().map(|&i| (obs[i] - pred[i]) as f32).collect(),
                    groups: train.iter().map(|&i| table.rows[i].form).collect(),
                    n_features: nf,
                    feature_names: names.clone(),
                };
                let params = TrainParams {
                    n_rounds: 200,
                    max_depth: 3,
                    min_hessian: 20.0,
                    ..TrainParams::default()
                };
                train_gbdt_regression(&ds, &params, 42).ok()
            })
            .collect();
        let errs: Vec<f64> = rows
            .par_iter()
            .map(|&i| {
                let shift = models[(fold(i) % 3) as usize]
                    .as_ref()
                    .map_or(0.0, |m| m.predict_value(&row_x(i)) as f64);
                (obs[i] - pred[i] - shift).abs()
            })
            .collect();
        for (&i, e) in rows.iter().zip(errs) {
            err[i] = e;
        }
        let mut a: Vec<f64> = anchors.iter().map(|&i| err[i]).collect();
        let mut b: Vec<f64> = anchors.iter().map(|&i| (obs[i] - pred[i]).abs()).collect();
        a.sort_by(f64::total_cmp);
        b.sort_by(f64::total_cmp);
        report.push(format!(
            "{}: {} anchors, median |error| {:.2} -> {:.2} min",
            files[r],
            anchors.len(),
            b[b.len() / 2],
            a[a.len() / 2]
        ));
    }
    if err.iter().all(|e| !e.is_finite()) {
        log::warn!(
            target: "dia-rt",
            "RT refinement skipped, no dia_rt_refined_err column: {}",
            report.join("; ")
        );
        return Ok(false);
    }
    let mut fin: Vec<f64> = err.iter().copied().filter(|e| e.is_finite()).collect();
    fin.par_sort_unstable_by(f64::total_cmp);
    let med = fin[fin.len() / 2];
    for e in &mut err {
        if !e.is_finite() {
            *e = med;
        }
    }
    write_pin(pin, &table, &[RT_REFINED.to_string()], &[err])?;
    if !skipped.is_empty() {
        log::warn!(
            target: "dia-rt",
            "RT refinement skipped for {} of {} runs (fewer than {} anchors); their dia_rt_refined_err is the median: {}",
            skipped.len(),
            files.len(),
            RT_MIN_ANCHORS,
            skipped.join(", ")
        );
    }
    log::info!(
        target: "dia-rt",
        "{} [{:.2}s]",
        report.join("; "),
        t0.elapsed().as_secs_f64()
    );
    Ok(true)
}

pub(crate) fn default_train_fdr(args: &mut Vec<String>) {
    if !args
        .iter()
        .any(|a| a == "-F" || a == "--trainFDR" || a.starts_with("--trainFDR="))
    {
        args.extend(["--trainFDR".to_string(), "0.05".to_string()]);
    }
}

/// Precursor counts of [`precursor_q`], the best `(score, is decoy)` of every precursor, the
/// `(FileName, Peptide, charge)` of the precursors, of both labels, that interference removal
/// dropped, and the `(Peptide, charge, is decoy)` of the precursors that passed the run's search
/// ([`crate::dia::qvalue::passed_keys`]).
pub(crate) type PrecursorQ = (
    (usize, usize, usize),
    Vec<(f64, bool)>,
    std::collections::HashSet<(String, String, u8)>,
    std::collections::HashSet<(String, u8, bool)>,
);

#[cfg(test)]
#[path = "dia/tests/dia.rs"]
mod tests;
