//! DIA pass 2: precursor-centric evidence for the nominated precursors of each run.
//!
//! A nominee is the best pool row of a (peptidoform, charge) in a run by `dia_llr`, targets and
//! decoys alike. Each nominee is traced over the cycles of its isolation window around its
//! calibrated predicted RT; the presence of its top predicted fragments per cycle is scored
//! against chance with per-run rates, and the best cycle gives the pass-2 columns.
//!
//! Each row also gets its quantities in the run, over the elution window: the apex ± the run's
//! learned peak half-width, derived from the joint-model pilot's median peak width. The apex is
//! the local maximum of the row's summed fragment trace reached from its best cycle, then moved
//! within one learned width to the largest summed trace above background of the
//! [`CO_ELUTING_IONS`] fragments that co-elute best there, so
//! that interference on the other fragments does not pull the window. The fragment quantity is
//! the summed intensity over that window of the [`QUANT_TOP_FRAGMENTS`] most intense predicted
//! fragments, each above its
//! background: the median of its trace over the cycles beyond one more learned width on each
//! side of the window, out to [`QUANT_BACKGROUND_REACH_HALF_WIDTHS`] learned widths from the
//! apex. The same fragments are summed in every run, whatever their per-run interference, so a
//! ratio between runs compares like with like; the MS1 quantity is the summed intensity of the
//! monoisotopic and M+1 MS1 traces over the same retention-time span. A row whose window does
//! not lie inside its traced cycles (the peak is cut by the run's first or last spectrum or by
//! the trace) or that has no signal has no quantity; a quantity is never 0. Each ion of a target
//! row with a quantity window also gets its own share in a joint mixture of the window's rows
//! ([`mixture`]).

use std::collections::{BTreeMap, HashMap};
use std::ops::Range;
use std::path::Path;

use model::Spectrum;
use quant::Ms1RunIndex;
use rayon::prelude::*;

use crate::dia::joint::{DEFAULT_PRESENT_PPM, PRESENT_PER_SPREAD};
use crate::dia::rt::{PredictedMs2, Predictors};

mod anchor;
mod apex;
mod geometry;
mod mixture;
mod mobility;
mod ms1;
mod nominate;
mod peak;
mod quantity;
mod rt;
mod siblings;
use geometry::Geometry;
pub(crate) use mobility::add_mobility;
pub(crate) use nominate::nominate;
pub(crate) use quantity::ms1_quantity;
use quantity::row_quantity;
#[cfg(test)]
use quantity::{fragment_quantity, fragment_sum, ion_areas, ion_correlations, recentred};
use rt::{calibrate_rt, robust_sigma};

pub(crate) const TOP_IONS: usize = 12;
/// `dia_llr` above which a target is confident in a run with too few targets for its own cutoff
/// ([`mark_confident_by`]).
pub(crate) const CONFIDENT_LLR: f64 = 15.0;
/// Minimum confident targets for a run's data-derived cutoff, enough for a stable 1 % target-decoy
/// cut; below it the run keeps [`CONFIDENT_LLR`].
const MIN_CONFIDENT: usize = 500;
/// Target-decoy q-value under which a run's own target nominees are confident.
pub(crate) const CONFIDENT_Q: f64 = 0.01;
/// `dia_llr` of a nominee transferred from another run of a study (no pool row in this run).
pub(crate) const TRANSFER_DIA_LLR: f64 = -50.0;
/// Name of the pass-2 column that marks transferred nominees (1) against the run's own (0).
pub(crate) const XFER_COLUMN: &str = "xfer";
/// Half-length (cycles) of a nominee's pass-2 trace around its centre (its pass-1 apex, its
/// anchor when transferred, else its calibrated RT): the trace holds [`CYCLES`] cycles of its
/// isolation window.
pub(crate) const HALF_CYCLES: usize = 36;
pub(crate) const CYCLES: usize = 2 * HALF_CYCLES + 1;
/// Full width at half maximum of a Gaussian in units of its standard deviation (`2 sqrt(2 ln 2)`).
pub(super) const FWHM_PER_SD: f64 = 2.354_820_045_030_949_3;
/// Sentinel peak index in [`Trace::peak`] when an ion has no matched peak in a cycle.
pub(super) const NO_PEAK: u32 = u32::MAX;
/// Parts per million in one.
pub(super) const PPM_SCALE: f64 = 1e6;
/// Seconds per minute: spectra carry RT in seconds, pass 2 works in minutes.
pub(super) const SECS_PER_MIN: f64 = 60.0;
/// Isotope peaks (monoisotopic first) looked up for `p2_ms1_iso`.
const MS1_ISOTOPES: u8 = 4;
/// Ions, most intense first, that `p2_n6` and `p2_any6` count.
const TOP_SUBSET: usize = 6;
/// Floor of a per-cycle log-likelihood ratio where a cycle has no value: the second-best cycle of
/// `p2_gap` and `p2_llr2`, and a neighbour of the best cycle outside the trace or the run in
/// `p2_lsum3`.
const LLR_FLOOR: f64 = -50.0;
/// Bounds of the per-run presence rates at the apex (`q`) and by chance (`p0`).
const Q_MIN: f64 = 1e-3;
const P0_MIN: f64 = 1e-4;
const RATE_MAX: f64 = 0.999;
/// Added to the spread of the per-cycle log-likelihood ratios in `p2_z`.
const Z_SD_EPS: f64 = 1e-3;
/// Added to denominators of correlations and fractions.
const DIV_EPS: f64 = 1e-9;
const COELUTE_MIN_CORR: f64 = 0.6;
/// Fragments summed into the fragment quantity: the most intense predicted.
const QUANT_TOP_FRAGMENTS: usize = 6;
/// Fragments whose summed trace above background centres the quantity window: those with the
/// highest co-elution correlation, as many as a study sums per precursor.
pub(crate) const CO_ELUTING_IONS: usize = 8;
/// Reach (learned half-widths from the apex) of the cycles over which an ion's trace is
/// correlated with the other ions' summed trace.
const ION_CORR_HALF_WIDTHS: usize = 2;
/// Valid cycles an ion correlation needs.
const ION_CORR_MIN_CYCLES: usize = 4;
/// Reach (learned half-widths from the apex) of the cycles that give a fragment's background.
const QUANT_BACKGROUND_REACH_HALF_WIDTHS: usize = 6;
/// Background cycles a fragment's background needs; with fewer it is 0.
const QUANT_BACKGROUND_MIN_CYCLES: usize = 4;
/// Smallest half-width (cycles) of the quantity window.
const QUANT_MIN_HALF_CYCLES: usize = 2;

pub(crate) const COLUMNS: [&str; 37] = [
    "p2_llr",
    "p2_llr2",
    "p2_z",
    "p2_gap",
    "p2_n6",
    "p2_nall",
    "p2_any6",
    "p2_expl",
    "p2_angle",
    "p2_cor",
    "p2_cor6",
    "p2_apex",
    "p2_lsum3",
    "p2_logI",
    "p2_width",
    "p2_rterr",
    "p2_rtstar",
    "p2_ms1_log",
    "p2_ms1_iso",
    "p2_ms1_off",
    "p2_ms1_corr",
    "p2_shared",
    "p2_lone",
    "p2_lone_gap",
    "p2_dia_llr",
    "p2_rt_pred_err",
    "p2_ok",
    "p2_ref_cor",
    "p2_pair_med",
    "p2_cos_sum",
    "p2_cos_clip",
    "p2_ppm_rms",
    "p2_ppm_mean",
    "p2_ppm_cyc",
    "p2_ms1_cos",
    "p2_ms1_ppm",
    "p2_llr_max",
];

/// One nominated precursor of one run.
#[derive(Clone, Debug)]
pub(crate) struct Nominee {
    pub(crate) run: u32,
    pub(crate) charge: u8,
    pub(crate) decoy: bool,
    pub(crate) prec_mz: f64,
    /// Predicted RT (min) of the peptidoform.
    pub(crate) pred_rt: f64,
    /// The PIN row had no andes-rt prediction (`andesrt_missing`): `pred_rt` is an imputed value,
    /// so the row stays out of the RT ridge and its spread.
    pub(crate) rt_missing: bool,
    /// The raw (uncalibrated) andes-rt prediction of the peptidoform; NaN without one. Stored
    /// for study mode, where a transferred nominee is calibrated with the receiving run's map.
    pub(crate) raw_rt: f64,
    /// RT (min) of the scan whose pool row nominated it.
    pub(crate) apex_rt: f64,
    pub(crate) dia_llr: f64,
    /// Centre (scan index) of the nominating scan's mobility window; NaN without one.
    pub(crate) mobility: f64,
    /// Predicted 1/K0 (Vs/cm2) of the peptidoform at its charge, from its own sequence (decoys
    /// too); NaN without a CCS source or for a form the source does not support.
    pub(crate) pred_k0: f64,
    /// Top predicted fragments, (m/z, predicted intensity), most intense first.
    pub(crate) ions: Vec<(f64, f32)>,
    /// Residue letters without modifications.
    pub(crate) seq: Box<str>,
    pub(crate) peptide: Box<str>,
    pub(crate) proteins: Box<str>,
    pub(crate) spec_id: Box<str>,
    /// Nominated in another run of the study and scored here: never in a fit set.
    pub(crate) xfer: bool,
    /// A confident target of its run (see [`mark_confident_by`]): the RT ridge, the presence rates
    /// at the apex, the joint model's fits and the mixture's members use these.
    pub(crate) confident: bool,
    /// Expected RT (min) of the precursor in this run from the study's other runs
    /// ([`anchor`]); NaN without one.
    pub(crate) anchor_rt: f64,
}

/// A confident target of its run (marked by [`mark_confident_by`]): the RT ridge, the presence
/// rates at the apex, the joint model's fits and the mixture's members use these. Transferred
/// nominees never count.
pub(crate) fn confident(n: &Nominee) -> bool {
    !n.xfer && n.confident
}

/// Marks the confident targets of each run in `noms` using `score` (logged as `name`).
///
/// Within each run, non-transferred nominees are sorted by `score` descending (decoys first
/// among equal scores) and given a monotone target-decoy q-value, one per group of equal scores;
/// the run's cutoff is the smallest `score` among target rows
/// with `q <= CONFIDENT_Q`. Runs with fewer than [`MIN_CONFIDENT`]
/// target rows at `q <= CONFIDENT_Q` keep `dia_llr > CONFIDENT_LLR`. Transferred rows, decoys
/// and rows without a finite `score` (not scored) are never confident and do not compete.
pub(crate) fn mark_confident_by(noms: &mut [Nominee], score: &[f64], name: &str) {
    let mut by_run: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (i, n) in noms.iter().enumerate() {
        by_run.entry(n.run).or_default().push(i);
    }
    for (run, rows) in by_run {
        let mut own: Vec<usize> = rows
            .iter()
            .copied()
            .filter(|&i| !noms[i].xfer && score[i].is_finite())
            .collect();
        own.sort_by(|&a, &b| {
            score[b]
                .total_cmp(&score[a])
                .then(noms[b].decoy.cmp(&noms[a].decoy))
        });
        let mut q = vec![0.0f64; own.len()];
        let (mut t, mut d) = (0usize, 0usize);
        let mut k = 0;
        while k < own.len() {
            let mut j = k;
            while j < own.len() && score[own[j]].total_cmp(&score[own[k]]).is_eq() {
                if noms[own[j]].decoy {
                    d += 1;
                } else {
                    t += 1;
                }
                j += 1;
            }
            q[k..j].fill(d as f64 / t.max(1) as f64);
            k = j;
        }
        for k in (0..own.len().saturating_sub(1)).rev() {
            q[k] = q[k].min(q[k + 1]);
        }
        let mut q_targets = 0usize;
        let mut min_score: Option<f64> = None;
        for (&i, &qi) in own.iter().zip(&q) {
            if !noms[i].decoy && qi <= CONFIDENT_Q {
                q_targets += 1;
                let s = score[i];
                min_score = Some(min_score.map_or(s, |m| m.min(s)));
            }
        }
        let cutoff = min_score.filter(|_| q_targets >= MIN_CONFIDENT);
        let mut n = 0usize;
        for &i in &rows {
            let row = &mut noms[i];
            let ok = !row.xfer
                && !row.decoy
                && score[i].is_finite()
                && match cutoff {
                    Some(c) => score[i] >= c,
                    None => row.dia_llr > CONFIDENT_LLR,
                };
            row.confident = ok;
            n += usize::from(ok);
        }
        match cutoff {
            Some(c) => log::info!(
                target: "dia",
                "pass 2 confident targets, run {run}: {n} at {name} q <= {CONFIDENT_Q} \
                 ({name} >= {c:.2})"
            ),
            None => log::info!(
                target: "dia",
                "pass 2 confident targets, run {run}: {n} at dia_llr > {CONFIDENT_LLR} \
                 (too few at {name} q <= {CONFIDENT_Q})"
            ),
        }
    }
}

/// A decoy of the run's chance model (presence rates, joint-model decoy sample); transferred
/// decoys never count.
pub(crate) fn null_member(n: &Nominee) -> bool {
    n.decoy && !n.xfer
}

/// Pass-2 columns of the nominees, in `COLUMNS` order; rows outside every isolation window
/// carry `p2_ok` = 0 and are left out downstream.
pub(crate) struct Pass2 {
    pub(crate) cols: Vec<Vec<f32>>,
    pub(crate) joint: Vec<Vec<f32>>,
    pub(crate) quant: Vec<RowQuant>,
    /// Fragment m/z tolerance (ppm) each run was traced with, by run index.
    pub(crate) frag_ppm: Vec<f64>,
    /// MS1 m/z tolerance (ppm) and MS1 scan half-window of each run's MS1 columns, by run index.
    pub(crate) ms1_window: Vec<(f64, usize)>,
    /// The [`mobility::COLUMNS`] (`p2_im_err`, `p2_im_missing`); `None` without a CCS source,
    /// and then the table has no such columns.
    pub(crate) mobility: Option<[Vec<f32>; 2]>,
}

/// Quantities of one row in its run (module doc).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct RowQuant {
    pub(crate) frag: Option<f64>,
    pub(crate) n_frag: u8,
    pub(crate) ms1: Option<f64>,
    /// Per-ion quantities of a target row with a contained peak; `None` otherwise.
    pub(crate) ions: Option<IonQuant>,
    /// The run's isolation window and the retention-time range of the quantity window; `None`
    /// without a contained peak.
    pub(crate) place: Option<output::dia::pass2::QuantPlace>,
    /// Own share of each ion in its window's mixture ([`mixture`]); `None` without a fit.
    pub(crate) ion_own: Option<[f32; TOP_IONS]>,
}

/// Per-ion quantities of a row over its quantity window, for the row's `n` ions in predicted
/// intensity order (the nominee's ions): the summed intensity above background
/// ([`ion_areas`]), the background per cycle, and the Pearson correlation of the ion's trace
/// with the summed trace of the other ions over the apex ± [`ION_CORR_HALF_WIDTHS`] × the
/// window's half-width (0 with fewer than [`ION_CORR_MIN_CYCLES`] valid cycles there).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct IonQuant {
    pub(crate) n: u8,
    pub(crate) area: [f32; TOP_IONS],
    pub(crate) background: [f32; TOP_IONS],
    pub(crate) corr: [f32; TOP_IONS],
}

impl Pass2 {
    pub(crate) fn col(&self, name: &str) -> &[f32] {
        let i = COLUMNS.iter().position(|c| *c == name).unwrap_or(0);
        &self.cols[i]
    }
}

/// One isolation window of one run: its cycles in RT order.
pub(crate) struct Window<'a> {
    centre: f64,
    /// Isolation range (Th), lower and upper bound.
    iso: (f64, f64),
    mobility: Option<(u32, u32)>,
    /// Fragment peak matching tolerance (ppm) for [`Window::peak`].
    frag_ppm: f64,
    pub(crate) rt: Vec<f64>,
    pub(crate) scans: Vec<&'a [(f64, f32)]>,
}

impl Window<'_> {
    /// Most intense peak within `self.frag_ppm` of `mz` in cycle `c`: (intensity, peak id).
    fn peak(&self, c: usize, mz: f64) -> Option<(f32, u32)> {
        let peaks = self.scans[c];
        let tol = mz * self.frag_ppm * 1e-6;
        let lo = peaks.partition_point(|p| p.0 < mz - tol);
        peaks[lo..]
            .iter()
            .enumerate()
            .take_while(|(_, p)| p.0 <= mz + tol)
            .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1))
            .map(|(k, p)| (p.1, (lo + k) as u32))
    }
}

#[cfg(test)]
impl<'a> Window<'a> {
    /// A window without isolation or mobility bounds, for tests of the per-window models.
    pub(crate) fn for_test(rt: Vec<f64>, scans: Vec<&'a [(f64, f32)]>) -> Self {
        Window {
            centre: 0.0,
            iso: (0.0, f64::INFINITY),
            mobility: None,
            frag_ppm: DEFAULT_PRESENT_PPM,
            rt,
            scans,
        }
    }
}

/// Intensities of a nominee's ions over its cycles, and the cycle range used.
struct Trace {
    c0: isize,
    valid: [bool; CYCLES],
    x: Vec<[f32; TOP_IONS]>,
    peak: Vec<[u32; TOP_IONS]>,
}

fn trace(w: &Window, n: &Nominee, rt_cal: f64, shift: f64) -> Trace {
    let c_first = w.rt.partition_point(|&t| t < rt_cal) as isize;
    let c0 = c_first - HALF_CYCLES as isize;
    let mut valid = [false; CYCLES];
    let mut x = vec![[0f32; TOP_IONS]; CYCLES];
    let mut peak = vec![[NO_PEAK; TOP_IONS]; CYCLES];
    for (k, v) in valid.iter_mut().enumerate() {
        let c = c0 + k as isize;
        if c < 0 || c as usize >= w.rt.len() {
            continue;
        }
        *v = true;
        for (j, &(mz, _)) in n.ions.iter().enumerate() {
            if let Some((i, id)) = w.peak(c as usize, mz * shift) {
                x[k][j] = i;
                peak[k][j] = id;
            }
        }
    }
    Trace { c0, valid, x, peak }
}

/// Traces `n` in `win` around `centre`; when `rt_cal` is finite and lies outside the peak-bearing
/// interior of that trace ([`apex::far_from_trace`]), also traces around `rt_cal` and keeps the
/// second trace when its best apex score over cycles whose quantity window fits inside the trace
/// and that hold an ion ([`apex::candidates`]) is strictly higher. Returns the kept trace, its
/// centre retention time (min), and whether the second trace was kept.
fn pick_trace(
    win: &Window,
    n: &Nominee,
    centre: f64,
    rt_cal: f64,
    shift: f64,
    geo: &Geometry,
) -> (Trace, f64, bool) {
    let t1 = trace(win, n, centre, shift);
    if !centre.is_finite() || !rt_cal.is_finite() {
        return (t1, centre, false);
    }
    let c_first = win.rt.partition_point(|&t| t < centre);
    let c_cal = win.rt.partition_point(|&t| t < rt_cal);
    if !apex::far_from_trace(c_first, c_cal, geo.half) {
        return (t1, centre, false);
    }
    let t2 = trace(win, n, rt_cal, shift);
    let nj = n.ions.len();
    let lib: Vec<f32> = n.ions.iter().map(|i| i.1).collect();
    let best = |t: &Trace| {
        let s = apex::apex_scores(&t.x, &t.valid, nj, &lib, geo.width);
        apex::max_score(&s, &apex::candidates(&t.x, &t.valid, nj, geo.half))
    };
    let (s1, s2) = (best(&t1), best(&t2));
    if s2 > s1 {
        (t2, rt_cal, true)
    } else {
        (t1, centre, false)
    }
}

impl Trace {
    fn rt(&self, w: &Window, k: usize) -> f64 {
        let c = (self.c0 + k as isize).clamp(0, w.rt.len() as isize - 1);
        w.rt[c as usize]
    }
}

/// Per-run presence rates by ion rank: at the apex of confident targets (`q`) and over every
/// traced cycle of decoys (`p0`).
#[derive(Default, Clone)]
struct Rates {
    qn: [f64; TOP_IONS],
    qh: [f64; TOP_IONS],
    pn: [f64; TOP_IONS],
    ph: [f64; TOP_IONS],
}

impl Rates {
    fn add(&mut self, o: &Rates) {
        for j in 0..TOP_IONS {
            self.qn[j] += o.qn[j];
            self.qh[j] += o.qh[j];
            self.pn[j] += o.pn[j];
            self.ph[j] += o.ph[j];
        }
    }

    /// Per-ion log terms (present, absent).
    fn terms(&self) -> [(f64, f64); TOP_IONS] {
        let mut t = [(0.0, 0.0); TOP_IONS];
        for (j, tj) in t.iter_mut().enumerate() {
            let q = ((self.qh[j] + 1.0) / (self.qn[j] + 2.0)).clamp(Q_MIN, RATE_MAX);
            let p0 = ((self.ph[j] + 1.0) / (self.pn[j] + 2.0)).clamp(P0_MIN, RATE_MAX);
            *tj = ((q / p0).ln(), ((1.0 - q) / (1.0 - p0)).ln());
        }
        t
    }
}

fn collect_rates(w: &Window, n: &Nominee, t: &Trace) -> Rates {
    let mut r = Rates::default();
    let nj = n.ions.len();
    if confident(n) {
        let apex = (0..CYCLES)
            .filter(|&k| t.valid[k])
            .min_by(|&a, &b| {
                (t.rt(w, a) - n.apex_rt)
                    .abs()
                    .total_cmp(&(t.rt(w, b) - n.apex_rt).abs())
            });
        if let Some(a) = apex {
            for j in 0..nj {
                r.qn[j] += 1.0;
                r.qh[j] += f64::from(u8::from(t.x[a][j] > 0.0));
            }
        }
    }
    if null_member(n) {
        for k in (0..CYCLES).filter(|&k| t.valid[k]) {
            for j in 0..nj {
                r.pn[j] += 1.0;
                r.ph[j] += f64::from(u8::from(t.x[k][j] > 0.0));
            }
        }
    }
    r
}

/// A peak claimed by a nominee at its best cycle: (cycle spectrum, peak id) -> claimants.
type PeakKey = (u32, u32);
/// One window's rows with their features, the rows in its mixture, the mixture's sweeps, the
/// rows moved to their anchor and to their identification, the rows whose apex moved from the
/// first highest-presence cycle, and the rows traced again at the calibrated RT.
type WindowRows = (
    Vec<(usize, RowFeatures)>,
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
);

struct RowFeatures {
    vals: [f32; COLUMNS.len()],
    tr_full: [f32; CYCLES],
    tt: [f64; CYCLES],
    claims: Vec<(PeakKey, f64)>,
    /// Best cycle (index into the traced cycles).
    apex: usize,
    /// Whether the chosen apex differs from the earliest highest-presence cycle.
    moved_apex: bool,
    quant: RowQuant,
    /// Traced cycles of the quantity window; `None` without a contained peak.
    quant_window: Option<Range<usize>>,
    /// Retention times (min) of the quantity window's first and last cycle, on the trace the
    /// quantity was taken from; `None` without a contained peak.
    quant_rt: Option<(f64, f64)>,
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut s, mut sa, mut sb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        s += (x - ma) * (y - mb);
        sa += (x - ma) * (x - ma);
        sb += (y - mb) * (y - mb);
    }
    s / ((sa * sb).sqrt() + DIV_EPS)
}

#[allow(clippy::too_many_arguments)]
fn row_features(
    w: &Window,
    win_scans: &[u32],
    n: &Nominee,
    t: &Trace,
    terms: &[(f64, f64); TOP_IONS],
    geo: &Geometry,
    rt_cal: f64,
    centre: f64,
) -> RowFeatures {
    let nj = n.ions.len();
    let lib: Vec<f32> = n.ions.iter().map(|i| i.1).collect();
    let wt: Vec<f64> = lib.iter().map(|&v| f64::from(v)).collect();
    let pres = |k: usize, j: usize| t.x[k][j] > 0.0;
    let mut lc = [f64::NEG_INFINITY; CYCLES];
    for (k, l) in lc.iter_mut().enumerate() {
        if t.valid[k] {
            *l = (0..nj)
                .map(|j| if pres(k, j) { terms[j].0 } else { terms[j].1 })
                .sum();
        }
    }
    let mut cs_old = 0usize;
    for k in 1..CYCLES {
        if lc[k] > lc[cs_old] {
            cs_old = k;
        }
    }
    let scores = apex::apex_scores(&t.x, &t.valid, nj, &lib, geo.width);
    let cs = apex::best_cycle(
        &scores,
        &apex::candidates(&t.x, &t.valid, nj, geo.half),
        HALF_CYCLES,
    )
    .or_else(|| apex::best_cycle(&scores, &t.valid, HALF_CYCLES))
    .unwrap_or_else(|| {
        (0..CYCLES)
            .filter(|&k| t.valid[k])
            .max_by(|&a, &b| {
                lc[a]
                    .total_cmp(&lc[b])
                    .then_with(|| b.abs_diff(HALF_CYCLES).cmp(&a.abs_diff(HALF_CYCLES)))
                    .then_with(|| b.cmp(&a))
            })
            .unwrap_or(0)
    });
    let moved_apex = cs != cs_old;
    let best = lc[cs];
    let llr_max = (0..CYCLES)
        .filter(|&k| t.valid[k])
        .map(|k| lc[k])
        .reduce(f64::max)
        .unwrap_or(LLR_FLOOR);
    let vk: Vec<usize> = (0..CYCLES).filter(|&k| t.valid[k]).collect();
    let vm = vk.len().max(1) as f64;
    let mean = vk.iter().map(|&k| lc[k]).sum::<f64>() / vm;
    let sd = (vk.iter().map(|&k| (lc[k] - mean).powi(2)).sum::<f64>() / vm).sqrt() + Z_SD_EPS;
    let second = vk
        .iter()
        .filter(|&&k| k.abs_diff(cs) > geo.far_cycles)
        .map(|&k| lc[k])
        .reduce(f64::max)
        .unwrap_or(LLR_FLOOR);
    let lo1 = cs.saturating_sub(1);
    let hi1 = (cs + 1).min(CYCLES - 1);
    let beside = |k: usize| if k != cs && t.valid[k] { lc[k] } else { LLR_FLOOR };
    let n6 = nj.min(TOP_SUBSET);
    let n_top6 = (0..n6).filter(|&j| pres(cs, j)).count();
    let n_all = (0..nj).filter(|&j| pres(cs, j)).count();
    let any6 = (0..n6)
        .filter(|&j| pres(lo1, j) || pres(cs, j) || pres(hi1, j))
        .count() as f64
        / n6.max(1) as f64;
    let wsum: f64 = wt.iter().sum();
    let expl = (0..nj).filter(|&j| pres(cs, j)).map(|j| wt[j]).sum::<f64>() / wsum.max(DIV_EPS);
    let xc: Vec<f64> = (0..nj).map(|j| f64::from(t.x[cs][j])).collect();
    let num: f64 = xc.iter().zip(&wt).map(|(a, b)| a * b).sum();
    let den = (xc.iter().map(|a| a * a).sum::<f64>() * wt.iter().map(|b| b * b).sum::<f64>())
        .sqrt()
        + DIV_EPS;
    let ang = num / den;
    let span: Vec<usize> = (0..=2 * geo.coelute_half)
        .map(|d| (cs + d).saturating_sub(geo.coelute_half).min(CYCLES - 1))
        .collect();
    let tr: Vec<f64> = span
        .iter()
        .map(|&k| (0..nj).map(|j| f64::from(t.x[k][j])).sum())
        .collect();
    let mut cor_sum = 0.0;
    let mut cor6 = 0usize;
    let mut apex_here = 0usize;
    for j in (0..nj).filter(|&j| pres(cs, j)) {
        let ion: Vec<f64> = span.iter().map(|&k| f64::from(t.x[k][j])).collect();
        let c = pearson(&ion, &tr);
        cor_sum += c;
        cor6 += usize::from(c > COELUTE_MIN_CORR);
        apex_here += usize::from(t.x[cs][j] >= t.x[lo1][j] && t.x[cs][j] >= t.x[hi1][j]);
    }
    let np = n_all.max(1) as f64;
    let tmax = tr.iter().copied().fold(0.0, f64::max);
    let width = tr.iter().filter(|&&v| v > 0.5 * tmax).count();
    let mut tt = [0f64; CYCLES];
    let mut tr_full = [0f32; CYCLES];
    for k in 0..CYCLES {
        tt[k] = t.rt(w, k);
        tr_full[k] = (0..nj).map(|j| t.x[k][j]).sum();
    }
    let claims = if t.valid[cs] {
        let spec = win_scans[(t.c0 + cs as isize) as usize];
        (0..nj)
            .filter(|&j| pres(cs, j))
            .map(|j| ((spec, t.peak[cs][j]), terms[j].0))
            .collect()
    } else {
        Vec::new()
    };
    let mut vals = [0f32; COLUMNS.len()];
    let set = |vals: &mut [f32; COLUMNS.len()], name: &str, v: f64| {
        if let Some(i) = COLUMNS.iter().position(|c| *c == name) {
            vals[i] = v as f32;
        }
    };
    set(&mut vals, "p2_llr", best);
    set(&mut vals, "p2_llr2", second);
    set(&mut vals, "p2_z", (best - mean) / sd);
    set(&mut vals, "p2_gap", best - second.max(LLR_FLOOR));
    set(&mut vals, "p2_n6", n_top6 as f64);
    set(&mut vals, "p2_nall", n_all as f64);
    set(&mut vals, "p2_any6", any6);
    set(&mut vals, "p2_expl", expl);
    set(&mut vals, "p2_angle", ang);
    set(&mut vals, "p2_cor", cor_sum / np);
    set(&mut vals, "p2_cor6", cor6 as f64 / np);
    set(&mut vals, "p2_apex", apex_here as f64 / np);
    set(&mut vals, "p2_lsum3", beside(lo1) + best + beside(hi1));
    set(&mut vals, "p2_logI", (tr.iter().sum::<f64>() + 1.0).log10());
    set(&mut vals, "p2_width", width as f64);
    set(&mut vals, "p2_rterr", (tt[cs] - centre).abs());
    set(&mut vals, "p2_rtstar", tt[cs]);
    set(&mut vals, "p2_dia_llr", n.dia_llr);
    set(
        &mut vals,
        "p2_rt_pred_err",
        if n.xfer {
            0.0
        } else {
            (rt_cal - n.apex_rt).abs()
        },
    );
    set(&mut vals, "p2_ok", 1.0);
    set(&mut vals, "p2_llr_max", llr_max);
    RowFeatures {
        vals,
        tr_full,
        tt,
        claims,
        apex: cs,
        moved_apex,
        quant: RowQuant::default(),
        quant_window: None,
        quant_rt: None,
    }
}

/// Mass-error standard deviation (ppm) from confident-target errors, with optional calibration
/// and tolerance fallbacks and a source label for the run log.
fn mass_spread(errs: &mut [f64], cal: Option<f64>, tol_ppm: f64) -> (f64, String) {
    let valid = |s: f64| s.is_finite() && s > 0.0;
    if let Some(s) = robust_sigma(errs).filter(|&s| valid(s)) {
        (s, format!("from {} confident ions", errs.len()))
    } else if let Some(s) = cal.filter(|&s| valid(s)) {
        (s, "pool calibration".to_string())
    } else {
        (tol_ppm / PRESENT_PER_SPREAD, "fallback".to_string())
    }
}

/// Centre (scan index) of a mobility window; NaN without one.
pub(crate) fn mobility_centre(w: Option<(u32, u32)>) -> f64 {
    w.map_or(f64::NAN, |(lo, hi)| 0.5 * (f64::from(lo) + f64::from(hi)))
}

/// Where a window sits.
#[derive(Clone, Copy, Debug)]
struct Place {
    /// Isolation target (Th).
    centre: f64,
    /// Isolation range (Th), lower and upper bound.
    iso: (f64, f64),
    mobility: Option<(u32, u32)>,
    /// 1/K0 range (Vs/cm2) of the mobility window, low to high; `None` without a scan table.
    k0: Option<(f64, f64)>,
    /// Index of the window's first spectrum.
    first: u32,
}

/// Isolation target (Th) of a window's spectrum: its isolation target, else its precursor m/z.
fn isolation_target(s: &Spectrum) -> f64 {
    s.isolation_target_mz.unwrap_or(s.precursor_mz)
}

/// Isolation range of a window's spectrum: target minus its lower offset to target plus its
/// upper offset; `None` when the offsets are missing.
fn isolation_range(s: &Spectrum) -> Option<(f64, f64)> {
    let t = isolation_target(s);
    let off = |o: Option<f64>| o.filter(|v| v.is_finite() && *v >= 0.0);
    match (off(s.isolation_lower_offset), off(s.isolation_upper_offset)) {
        (Some(lo), Some(hi)) if lo + hi > 0.0 => Some((t - lo, t + hi)),
        _ => None,
    }
}

/// Isolation reach (Th) either side of the target of a window whose spectrum gives no isolation
/// offsets: half the median spacing of the run's distinct finite window targets `centres`, so
/// adjacent windows meet halfway. `None` with fewer than two distinct targets.
fn layout_reach(centres: &[f64]) -> Option<f64> {
    let mut c: Vec<f64> = centres.iter().copied().filter(|v| v.is_finite()).collect();
    c.sort_by(f64::total_cmp);
    c.dedup();
    let mut gaps: Vec<f64> = c.windows(2).map(|w| w[1] - w[0]).collect();
    if gaps.is_empty() {
        return None;
    }
    gaps.sort_by(f64::total_cmp);
    let n = gaps.len();
    let median = if n % 2 == 1 {
        gaps[n / 2]
    } else {
        0.5 * (gaps[n / 2 - 1] + gaps[n / 2])
    };
    Some(0.5 * median)
}

/// Isolation range of a window with target `t` and offsets `iso` (from [`isolation_range`]):
/// the offsets when present, else [`layout_reach`] `reach` either side of the target, else (a
/// run with a single window and no offsets) the whole m/z axis.
fn window_range(t: f64, iso: Option<(f64, f64)>, reach: Option<f64>) -> (f64, f64) {
    match (iso, reach) {
        (Some(r), _) => r,
        (None, Some(h)) => (t - h, t + h),
        (None, None) => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// The window of a nominee at precursor `mz` and `mobility` (NaN without one) among `places`,
/// one [`Place`] per window: of the windows whose isolation range holds `mz` (within the
/// default presence window [`DEFAULT_PRESENT_PPM`], as the search widens a window by its precursor
/// tolerance; adjacent windows may leave sub-mTh gaps), the first by
/// (mobility outside the window, m/z distance to the centre, distance to the window's mobility
/// centre, first spectrum index). Without mobility on either side the mobility keys are equal,
/// so the nearest centre wins.
fn window_of(places: &[Place], mz: f64, mobility: f64) -> Option<usize> {
    window_by(places, mz, mobility, |p| {
        p.mobility.map(|(lo, hi)| (f64::from(lo), f64::from(hi)))
    })
}

/// [`window_of`] with the mobility `at` on the axis of `range` (each window's mobility range on
/// that axis, low to high; `None` without one).
fn window_by(
    places: &[Place],
    mz: f64,
    at: f64,
    range: impl Fn(&Place) -> Option<(f64, f64)>,
) -> Option<usize> {
    let key = |p: &Place| {
        let (outside, dmob) = match range(p) {
            Some((lo, hi)) if at.is_finite() => (at < lo || at > hi, (0.5 * (lo + hi) - at).abs()),
            _ => (false, 0.0),
        };
        (outside, (p.centre - mz).abs(), dmob, p.first)
    };
    places
        .iter()
        .enumerate()
        .filter(|(_, p)| {
            let tol = mz * DEFAULT_PRESENT_PPM * 1e-6;
            mz >= p.iso.0 - tol && mz <= p.iso.1 + tol
        })
        .min_by(|(_, a), (_, b)| {
            let (ka, kb) = (key(a), key(b));
            ka.0.cmp(&kb.0)
                .then(ka.1.total_cmp(&kb.1))
                .then(ka.2.total_cmp(&kb.2))
                .then(ka.3.cmp(&kb.3))
        })
        .map(|(w, _)| w)
}

/// The rows of each of `n` windows, `at[k]` being row `k`'s window, in row order.
fn rows_by_window(at: &[Option<usize>], n: usize) -> Vec<Vec<usize>> {
    let mut by_win = vec![Vec::new(); n];
    for (k, w) in at.iter().enumerate() {
        if let Some(w) = *w {
            by_win[w].push(k);
        }
    }
    by_win
}

/// The 1/K0 range (Vs/cm2) of spectrum `s`'s mobility window in the run's scan tables `table`.
fn slice_k0(table: Option<&input::DiaScanMobility>, s: &Spectrum) -> Option<(f64, f64)> {
    let (lo, hi) = table?.k0_range(usize::try_from(s.scan?).ok()?, s.mobility_window?)?;
    Some((f64::from(lo), f64::from(hi)))
}

/// Isolation windows of one run with their spectra and fragment matching tolerance `frag_ppm`.
fn run_windows<'a>(
    windows: &'a [Vec<u32>],
    spectra: &'a [Spectrum],
    run: usize,
    run_of: &impl Fn(usize) -> usize,
    frag_ppm: f64,
) -> Vec<(&'a Vec<u32>, Window<'a>)> {
    let mine: Vec<&Vec<u32>> = windows
        .iter()
        .filter(|v| !v.is_empty() && run_of(v[0] as usize) == run)
        .collect();
    let centres: Vec<f64> = mine
        .iter()
        .map(|v| isolation_target(&spectra[v[0] as usize]))
        .collect();
    let reach = mine
        .iter()
        .any(|v| isolation_range(&spectra[v[0] as usize]).is_none())
        .then(|| layout_reach(&centres))
        .flatten();
    mine.into_iter()
        .map(|v| {
            let s0 = &spectra[v[0] as usize];
            let centre = isolation_target(s0);
            (
                v,
                Window {
                    centre,
                    iso: window_range(centre, isolation_range(s0), reach),
                    mobility: s0.mobility_window,
                    frag_ppm,
                    rt: v
                        .iter()
                        .map(|&i| spectra[i as usize].rt_seconds.unwrap_or(0.0) / SECS_PER_MIN)
                        .collect(),
                    scans: v
                        .iter()
                        .map(|&i| spectra[i as usize].peaks.as_slice())
                        .collect(),
                },
            )
        })
        .collect()
}

/// Logs how many of a run's confident targets have their pass-1 apex more than [`HALF_CYCLES`]
/// cycles of their isolation window (`wins`, `by_win`: nominee positions per window) from their
/// calibrated RT (`rt_cal`), the share pass 2 can only reach by tracing again.
fn log_rt_reach(
    run: usize,
    wins: &[(&Vec<u32>, Window)],
    by_win: &[Vec<usize>],
    refs: &[&Nominee],
    rt_cal: &[f64],
) {
    let (far, n_conf) = by_win
        .iter()
        .enumerate()
        .flat_map(|(w, ks)| ks.iter().map(move |&k| (w, k)))
        .filter(|&(_, k)| confident(refs[k]) && refs[k].apex_rt.is_finite())
        .fold((0usize, 0usize), |(f, c), (w, k)| {
            let rt = &wins[w].1.rt;
            let apex = rt.partition_point(|&t| t < refs[k].apex_rt);
            let cal = rt.partition_point(|&t| t < rt_cal[k]);
            (f + usize::from(apex.abs_diff(cal) > HALF_CYCLES), c + 1)
        });
    log::info!(
        target: "dia",
        "pass 2 RT reach, run {run}: {far} of {n_conf} confident targets have their pass-1 \
         apex more than {HALF_CYCLES} cycles from their calibrated RT"
    );
}

/// One run's fragment rate terms and mass-error spreads (ppm), from its confident targets and
/// null members traced around `centre`: returns `(terms, fragment spread, MS1 spread)`. Sets
/// `geo.ms1_ppm` from the MS1 spread, or its fallback, and logs both spreads; `pilot_n` is the
/// number of confident targets of the joint pilot, for the geometry log.
fn mass_model(
    run: usize,
    inp: &crate::dia::joint::RunInput,
    centre: &[f64],
    run_ms1: Option<&Ms1RunIndex>,
    geo: &mut Geometry,
    pilot_n: usize,
) -> ([(f64, f64); TOP_IONS], f64, f64) {
    let refs = inp.noms;
    let run_spread = inp.spread_ppm;
    let per_win_rates: Vec<_> = inp
        .by_win
        .par_iter()
        .enumerate()
        .map(|(w, ks)| {
            let win = inp.wins[w];
            let mut r = Rates::default();
            let mut f_errs = Vec::new();
            let mut m_errs = Vec::new();
            for &k in ks
                .iter()
                .filter(|&&k| confident(refs[k]) || null_member(refs[k]))
            {
                let t = trace(win, refs[k], centre[k], inp.shift);
                r.add(&collect_rates(win, refs[k], &t));
                if confident(refs[k]) {
                    f_errs.extend(peak::apex_errors(win, refs[k], &t, inp.shift));
                    if let Some(m1) = run_ms1 {
                        m_errs.extend(ms1::mono_error(
                            m1,
                            refs[k],
                            refs[k].apex_rt,
                            geometry::MS1_PILOT_PPM,
                        ));
                    }
                }
            }
            (r, f_errs, m_errs)
        })
        .collect();
    let mut frag_errs: Vec<f64> = Vec::new();
    let mut ms1_errs: Vec<f64> = Vec::new();
    let rates = per_win_rates
        .iter()
        .fold(Rates::default(), |mut a, (b, fe, me)| {
            a.add(b);
            frag_errs.extend(fe);
            ms1_errs.extend(me);
            a
        });
    let (frag_sd, frag_src) = mass_spread(&mut frag_errs, run_spread, geo.frag_ppm);
    let measured_ms1 = robust_sigma(&mut ms1_errs);
    let raw_ms1_sd = measured_ms1.filter(|s| s.is_finite() && *s > 0.0);
    let ms1_offset = measured_ms1.map_or(0.0, |_| ms1_errs[ms1_errs.len() / 2]);
    geo.ms1_ppm = geometry::ms1_tolerance(raw_ms1_sd, ms1_offset);
    let (ms1_sd, ms1_src) = match raw_ms1_sd {
        Some(s) => (
            s,
            format!("from {} confident ions, offset {ms1_offset:+.2} ppm", ms1_errs.len()),
        ),
        None => (geo.ms1_ppm / PRESENT_PER_SPREAD, "fallback".to_string()),
    };
    geometry::log(run, geo, pilot_n, run_spread, raw_ms1_sd);
    log::info!(
        target: "dia",
        "pass 2 mass errors, run {run}: fragment spread {frag_sd:.2} ppm ({frag_src}), \
         MS1 spread {ms1_sd:.2} ppm ({ms1_src})"
    );
    (rates.terms(), frag_sd, ms1_sd)
}

/// MS1 columns and MS1 quantity of one window's rows (`out`, indexed into `refs`), at each
/// row's `p2_rtstar` and quantity RT range, with MS1 spread `ms1_sd` (ppm).
fn ms1_into(
    out: &mut [(usize, RowFeatures)],
    refs: &[&Nominee],
    m1: &Ms1RunIndex,
    ms1_sd: f64,
    geo: &Geometry,
) {
    for (k, f) in out.iter_mut() {
        let rt_star = f.vals[col_ix("p2_rtstar")] as f64;
        let m = ms1::ms1_columns(
            m1,
            refs[*k],
            rt_star,
            &f.tt,
            &f.tr_full,
            ms1_sd,
            geo.ms1_ppm,
            geo.ms1_half,
        );
        for (name, v) in [
            "p2_ms1_log",
            "p2_ms1_iso",
            "p2_ms1_off",
            "p2_ms1_corr",
            "p2_ms1_cos",
            "p2_ms1_ppm",
        ]
        .iter()
        .zip(m)
        {
            f.vals[col_ix(name)] = v as f32;
        }
        if let Some((lo, hi)) = f.quant_rt {
            f.quant.ms1 = ms1::ms1_row_quantity(m1, refs[*k], lo, hi, geo.ms1_ppm);
        }
    }
}

/// Pass-2 columns of every nominee. `ms1` is indexed by run; `shift_ppm` and `spread_ppm` are
/// each run's learned fragment m/z shift and measured mass-error spread.
pub(crate) fn extract(
    noms: &[Nominee],
    spectra: &[Spectrum],
    run_ends: &[usize],
    ms1: &[Option<Ms1RunIndex>],
    shift_ppm: &[f64],
    spread_ppm: &[Option<f64>],
    scan_k0: &[input::DiaScanMobility],
) -> Pass2 {
    let n = noms.len();
    let mut cols = vec![vec![0f32; n]; COLUMNS.len()];
    let mut joint = vec![vec![0f32; n]; crate::dia::joint::COLUMNS.len()];
    let mut quant = vec![RowQuant::default(); n];
    let (_, windows) = crate::dia::windows(spectra, run_ends);
    let run_of = |s: usize| run_ends.partition_point(|&e| e <= s);
    let n_runs = run_ends.len().max(1);
    let mut run_frag_ppm = Vec::with_capacity(n_runs);
    let mut ms1_window = Vec::with_capacity(n_runs);
    for run in 0..n_runs {
        let run_spread = spread_ppm.get(run).copied().flatten();
        let frag_ppm = crate::dia::joint::tolerances_from_spread(run_spread).0;
        run_frag_ppm.push(frag_ppm);
        let wins = run_windows(&windows, spectra, run, &run_of, frag_ppm);
        let idx: Vec<usize> = (0..n).filter(|&i| noms[i].run as usize == run).collect();
        let refs: Vec<&Nominee> = idx.iter().map(|&i| &noms[i]).collect();
        let (rt_cal, rt_sigma) = calibrate_rt(&refs);
        let centre: Vec<f64> = refs
            .iter()
            .zip(&rt_cal)
            .map(|(n, &c)| {
                if !n.xfer && n.apex_rt.is_finite() && n.apex_rt > 0.0 {
                    n.apex_rt
                } else if n.xfer && n.anchor_rt.is_finite() {
                    n.anchor_rt
                } else {
                    c
                }
            })
            .collect();
        let places: Vec<Place> = wins
            .iter()
            .map(|(v, w)| Place {
                centre: w.centre,
                iso: w.iso,
                mobility: w.mobility,
                k0: slice_k0(scan_k0.get(run), &spectra[v[0] as usize]),
                first: v[0],
            })
            .collect();
        let mut at: Vec<Option<usize>> = refs
            .iter()
            .map(|n| window_of(&places, n.prec_mz, n.mobility))
            .collect();
        let mut by_win = rows_by_window(&at, wins.len());
        log_rt_reach(run, &wins, &by_win, &refs, &rt_cal);
        let shift = 1.0 + shift_ppm.get(run).copied().unwrap_or(0.0) * 1e-6;
        let run_ms1 = ms1.get(run).and_then(Option::as_ref);
        let win_refs: Vec<&Window> = wins.iter().map(|(_, w)| w).collect();
        let inp = crate::dia::joint::RunInput {
            wins: &win_refs,
            by_win: &by_win,
            noms: &refs,
            rt_cal: &rt_cal,
            shift,
            rt_sigma_min: rt_sigma,
            spread_ppm: run_spread,
        };
        let p = crate::dia::joint::pilot(&inp);
        let ms1_per_cycle = run_ms1.and_then(|m1| {
            let ms1_rt: Vec<f64> = (0..m1.len())
                .map(|i| m1.rt(i) / SECS_PER_MIN)
                .collect();
            let window_rt: Vec<&[f64]> = wins.iter().map(|(_, w)| w.rt.as_slice()).collect();
            geometry::ms1_scans_per_cycle(&window_rt, &ms1_rt)
        });
        let mut geo = geometry::from_width(p.width, p.present_ppm, ms1_per_cycle);
        let (terms, frag_sd, ms1_sd) = mass_model(run, &inp, &centre, run_ms1, &mut geo, p.n);
        ms1_window.push((geo.ms1_ppm, geo.ms1_half));
        let apex = run_ms1.map(|m| (m, geo.ms1_ppm, geo.ms1_half));
        if mobility::place_siblings(run, &places, (&refs, &centre), apex, &mut at) {
            by_win = rows_by_window(&at, wins.len());
        }
        let half = geo.half;
        let per_win: Vec<WindowRows> = by_win
            .par_iter()
            .enumerate()
            .map(|(w, ks)| {
                let (scans, win) = &wins[w];
                let (mut mix_at, mut mix_rows) = (Vec::new(), Vec::new());
                let (mut moved, mut moved_id, mut moved_apex, mut second) =
                    (0usize, 0usize, 0usize, 0usize);
                let mut out: Vec<(usize, RowFeatures)> = ks
                    .iter()
                    .enumerate()
                    .map(|(pos, &k)| {
                        let (t, used_centre, took_second) =
                            pick_trace(win, refs[k], centre[k], rt_cal[k], shift, &geo);
                        second += usize::from(took_second);
                        let mut f = row_features(
                            win,
                            scans,
                            refs[k],
                            &t,
                            &terms,
                            &geo,
                            rt_cal[k],
                            used_centre,
                        );
                        moved_apex += usize::from(f.moved_apex);
                        (f.quant, f.quant_window) =
                            row_quantity(&t, refs[k].ions.len(), f.apex, half);
                        let pk =
                            peak::fragment_columns(win, refs[k], &t, f.apex, half, shift, frag_sd);
                        for (name, v) in [
                            "p2_ref_cor",
                            "p2_pair_med",
                            "p2_cos_sum",
                            "p2_cos_clip",
                            "p2_ppm_rms",
                            "p2_ppm_mean",
                            "p2_ppm_cyc",
                        ]
                        .iter()
                        .zip(pk)
                        {
                            f.vals[col_ix(name)] = v as f32;
                        }
                        let mut at_id: Option<Trace> = None;
                        if !refs[k].decoy {
                            let (own, own_window) = (&f.quant, f.quant_window.as_ref());
                            let nj = refs[k].ions.len();
                            if let Some(m) = anchor::moved_to_identification(
                                win, refs[k], &f.tt, shift, half, own, own_window,
                            ) {
                                (f.quant, f.quant_window, at_id) = (m.0, Some(m.1), Some(m.2));
                                moved_id += 1;
                            } else if let Some(m) = anchor::moved_to_anchor(
                                &t,
                                nj,
                                &f.tt,
                                refs[k].anchor_rt,
                                half,
                                own,
                                own_window,
                            ) {
                                (f.quant, f.quant_window) = (m.0, Some(m.1));
                                moved += 1;
                            }
                        }
                        let qt = at_id.as_ref().unwrap_or(&t);
                        f.quant_rt = f
                            .quant_window
                            .as_ref()
                            .map(|q| (qt.rt(win, q.start), qt.rt(win, q.end - 1)));
                        f.quant.place = f.quant_rt.map(|(lo, hi)| output::dia::pass2::QuantPlace {
                            window: w as u32,
                            rt_min: [lo as f32, hi as f32],
                        });
                        if let (Some(q), Some(ions), false) =
                            (&f.quant_window, &f.quant.ions, refs[k].decoy)
                        {
                            mix_at.push(pos);
                            mix_rows.push(mixture::mix_row(refs[k], qt, q, &ions.background));
                        }
                        (k, f)
                    })
                    .collect();
                let (fits, sweeps) = mixture::fit_window(&mix_rows, half);
                for (&pos, mixed) in mix_at.iter().zip(&fits) {
                    let k = out[pos].0;
                    let pred: Vec<f32> = refs[k].ions.iter().map(|&(_, p)| p).collect();
                    let q = &mut out[pos].1.quant;
                    q.ion_own = q
                        .ions
                        .map(|ions| mixture::own_shares(&ions.area, mixed, &pred));
                }
                share_peaks(&mut out);
                if let Some(m1) = run_ms1 {
                    ms1_into(&mut out, &refs, m1, ms1_sd, &geo);
                }
                (
                    out,
                    mix_rows.len(),
                    sweeps,
                    moved,
                    moved_id,
                    moved_apex,
                    second,
                )
            })
            .collect();
        let (mut mixed_rows, mut sweeps, mut moved, mut moved_id) =
            (0usize, 0usize, 0usize, 0usize);
        let (mut moved_apex, mut second, mut rows) = (0usize, 0usize, 0usize);
        for (out, m, s, a, b, ma, sc) in &per_win {
            (mixed_rows, sweeps, moved, moved_id) =
                (mixed_rows + m, sweeps + s, moved + a, moved_id + b);
            (moved_apex, second, rows) = (moved_apex + ma, second + sc, rows + out.len());
            for (k, f) in out {
                let row = idx[*k];
                for (c, v) in cols.iter_mut().zip(&f.vals) {
                    c[row] = *v;
                }
                quant[row] = f.quant;
            }
        }
        drop(per_win);
        log::info!(
            target: "dia",
            "pass 2 mixture, run {run}: {mixed_rows} target rows with a quantity window in {} \
             windows ({moved_id} moved to their identification, {moved} to their anchor), {:.1} \
             sweeps per window",
            by_win.len(),
            sweeps as f64 / by_win.len().max(1) as f64
        );
        log::info!(
            target: "dia",
            "pass 2 apex, run {run}: {moved_apex} of {rows} rows moved from the first \
             highest-presence cycle, {second} traced again at the calibrated RT"
        );
        let jf = crate::dia::joint::run(&inp, &p);
        for (k, vals) in jf {
            for (c, v) in joint.iter_mut().zip(vals) {
                c[idx[k]] = v;
            }
        }
    }
    Pass2 {
        cols,
        joint,
        quant,
        frag_ppm: run_frag_ppm,
        ms1_window,
        mobility: None,
    }
}

/// Marks each run's confident targets from `dia_llr`, runs [`extract`], then re-marks them from
/// `p2_llr`. Runs [`extract`] a second time
/// only when any nominee's confident flag changed; otherwise returns the first extraction.
pub(crate) fn extract_twice(
    noms: &mut [Nominee],
    spectra: &[Spectrum],
    run_ends: &[usize],
    ms1: &[Option<Ms1RunIndex>],
    shift_ppm: &[f64],
    spread_ppm: &[Option<f64>],
    scan_k0: &[input::DiaScanMobility],
) -> Pass2 {
    let dia_llr: Vec<f64> = noms.iter().map(|n| n.dia_llr).collect();
    mark_confident_by(noms, &dia_llr, "dia_llr");
    drop(dia_llr);
    let first = extract(noms, spectra, run_ends, ms1, shift_ppm, spread_ppm, scan_k0);
    let before: Vec<bool> = noms.iter().map(|n| n.confident).collect();
    let p2: Vec<f64> = first
        .col("p2_llr")
        .iter()
        .zip(first.col("p2_ok"))
        .map(|(&v, &ok)| {
            if ok > 0.0 && v.is_finite() {
                f64::from(v)
            } else {
                f64::NEG_INFINITY
            }
        })
        .collect();
    mark_confident_by(noms, &p2, "p2_llr");
    if noms.iter().zip(&before).all(|(n, &b)| n.confident == b) {
        return first;
    }
    drop((p2, before, first));
    extract(noms, spectra, run_ends, ms1, shift_ppm, spread_ppm, scan_k0)
}

/// Nominates, extracts and writes `<pin>.dia_pass2.parquet` beside the PIN. With
/// `nominees_out` (study mode), the nominees are also stored for the study's candidate
/// transfer (`dia_xfer`). The pool table and the kept predictions are only needed to
/// nominate, so they are taken by value and freed before the extraction; `predictions` pairs
/// them with the predictors that made them, which predict the charge siblings.
pub(crate) fn run(
    pin: &Path,
    spectra: &[Spectrum],
    runs: crate::dia::Runs,
    ms1: &[Option<Ms1RunIndex>],
    pool: crate::dia::llr::PoolScores,
    predictions: (PredictedMs2, &Predictors),
    nominees_out: Option<crate::dia::transfer::NomineesOut>,
) -> Result<output::dia::pass2::Pass2Table, String> {
    let t0 = std::time::Instant::now();
    let (mut predicted, predictors) = predictions;
    let run_ends = runs.ends;
    let mut noms = nominate(
        pin,
        spectra,
        run_ends,
        &pool.table,
        &pool.llr,
        &mut predicted,
        predictors,
    )?;
    let (shift_ppm, spread_ppm) = (pool.shift_ppm.clone(), pool.spread_ppm.clone());
    let rt_cal = predicted.rt_cal.first().cloned().flatten();
    drop((pool, predicted));
    crate::memory::release_free_memory();
    log::info!(
        target: "dia",
        "pass 2: nominated {} precursors [{:.2}s]",
        noms.len(),
        t0.elapsed().as_secs_f64()
    );
    let shift = shift_ppm.first().copied().unwrap_or(0.0);
    let spread = spread_ppm.first().copied().flatten();
    let rt_cal = rt_cal.as_ref();
    let mut p2 = extract_twice(
        &mut noms,
        spectra,
        run_ends,
        ms1,
        &shift_ppm,
        &spread_ppm,
        runs.scan_k0,
    );
    let ccs = predictors.has_ccs();
    if ccs {
        add_mobility(&noms, &mut p2, ms1);
    }
    if let Some(out) = nominees_out {
        let t = std::time::Instant::now();
        crate::dia::transfer::write_nominees_table(&out, &noms, shift, spread, rt_cal, ccs)?;
        log::info!(
            target: "dia",
            "pass 2: stored the nominees for the study [{:.2}s]",
            t.elapsed().as_secs_f64()
        );
    }
    let table = to_table(&noms, &p2);
    let path = pin.with_extension("dia_pass2.parquet");
    output::dia::pass2::write_pass2(&path, &table)?;
    let targets = noms.iter().filter(|n| !n.decoy).count();
    log::info!(
        target: "dia",
        "pass 2: {} nominees ({targets} targets), {} inside a window, {} [{:.2}s]",
        noms.len(),
        table.len(),
        path.display(),
        t0.elapsed().as_secs_f64()
    );
    Ok(table)
}

/// The rows inside an isolation window as the versioned pass-2 table.
pub(crate) fn to_table(noms: &[Nominee], p2: &Pass2) -> output::dia::pass2::Pass2Table {
    let ok = p2.col("p2_ok");
    let keep: Vec<usize> = (0..noms.len()).filter(|&i| ok[i] > 0.0).collect();
    let pick = |f: &dyn Fn(&Nominee) -> String| keep.iter().map(|&i| f(&noms[i])).collect();
    output::dia::pass2::Pass2Table {
        spec_id: pick(&|n| n.spec_id.to_string()),
        run: keep.iter().map(|&i| noms[i].run).collect(),
        decoy: keep.iter().map(|&i| noms[i].decoy).collect(),
        charge: keep.iter().map(|&i| noms[i].charge).collect(),
        peptide: pick(&|n| n.peptide.to_string()),
        proteins: pick(&|n| n.proteins.to_string()),
        seq: pick(&|n| n.seq.to_string()),
        prec_mz: keep.iter().map(|&i| noms[i].prec_mz).collect(),
        features: COLUMNS
            .iter()
            .zip(&p2.cols)
            .chain(crate::dia::joint::COLUMNS.iter().zip(&p2.joint))
            .chain(p2.mobility.iter().flat_map(|c| mobility::COLUMNS.iter().zip(c.iter())))
            .map(|(n, v)| (n.to_string(), keep.iter().map(|&i| v[i]).collect()))
            .chain(noms.iter().any(|n| n.xfer).then(|| {
                (
                    XFER_COLUMN.to_string(),
                    keep.iter().map(|&i| f32::from(u8::from(noms[i].xfer))).collect(),
                )
            }))
            .collect(),
        quant_frag: keep.iter().map(|&i| p2.quant[i].frag).collect(),
        quant_ms1: keep.iter().map(|&i| p2.quant[i].ms1).collect(),
        quant_n_frag: keep.iter().map(|&i| p2.quant[i].n_frag).collect(),
        quant_ions: {
            let mut q = output::dia::pass2::IonQuantities::default();
            for &i in &keep {
                match p2.quant[i].ions.filter(|_| !noms[i].decoy) {
                    Some(ions) => q.push_row((0..usize::from(ions.n)).map(|j| {
                        let (mz, pred) = noms[i].ions.get(j).copied().unwrap_or((f64::NAN, f32::NAN));
                        let own = p2.quant[i].ion_own.map_or(f32::NAN, |o| o[j]);
                        (ions.area[j], ions.background[j], ions.corr[j], mz, pred, own)
                    })),
                    None => q.push_row(std::iter::empty()),
                }
            }
            q
        },
        quant_place: keep.iter().map(|&i| p2.quant[i].place).collect(),
        frag_ppm: {
            let mut runs = keep.iter().map(|&i| noms[i].run);
            match runs.next() {
                Some(r) if runs.all(|x| x == r) => p2.frag_ppm.get(r as usize).copied(),
                _ => None,
            }
        },
    }
}

fn col_ix(name: &str) -> usize {
    COLUMNS.iter().position(|c| *c == name).unwrap_or(0)
}

/// Peaks claimed at their best cycle by several nominees of a window go to the claimant with
/// the highest `p2_llr`; the others count them as shared and lose their log term.
fn share_peaks(rows: &mut [(usize, RowFeatures)]) {
    let mut owner: HashMap<PeakKey, (f64, usize)> = HashMap::new();
    for (r, (_, f)) in rows.iter().enumerate() {
        let llr = f.vals[col_ix("p2_llr")] as f64;
        for (key, _) in &f.claims {
            let e = owner.entry(*key).or_insert((llr, r));
            if llr > e.0 {
                *e = (llr, r);
            }
        }
    }
    for (r, (_, f)) in rows.iter_mut().enumerate() {
        let (mut n_shared, mut lost) = (0usize, 0f64);
        for (key, term) in &f.claims {
            if owner.get(key).is_some_and(|o| o.1 != r) {
                n_shared += 1;
                lost += term;
            }
        }
        let llr = f.vals[col_ix("p2_llr")] as f64;
        f.vals[col_ix("p2_shared")] = (n_shared as f64 / f.claims.len().max(1) as f64) as f32;
        f.vals[col_ix("p2_lone")] = (llr - lost) as f32;
        f.vals[col_ix("p2_lone_gap")] = (-lost) as f32;
    }
}

#[cfg(test)]
#[path = "pass2/tests/pass2.rs"]
mod tests;
