//! DIA joint model: a generative likelihood of a nominee's fragment traces around its
//! calibrated RT, marginalised over the elution offset, the peak shape and the amplitude.
//!
//! Per run the model learns, from confident targets and a sample of decoys: three elution
//! shapes (width terciles), the detection probability by expected log intensity, the intensity
//! residual, the mass error by intensity, the chance rate of a fragment by ion rank and m/z,
//! the intensity distribution of chance peaks and the amplitude prior. A nominee's score is
//! log P(traces | peptide) / P(traces | chance), summed over the offsets within the RT prior.

use model::stats::MAD_TO_SD;
use rayon::prelude::*;

use crate::dia::pass2::{Nominee, Window, CYCLES, HALF_CYCLES, TOP_IONS};

/// Run-level inputs of the joint model.
pub(crate) struct RunInput<'a> {
    pub(crate) wins: &'a [&'a Window<'a>],
    pub(crate) by_win: &'a [Vec<usize>],
    pub(crate) noms: &'a [&'a Nominee],
    pub(crate) rt_cal: &'a [f64],
    pub(crate) shift: f64,
    pub(crate) rt_sigma_min: f64,
    pub(crate) spread_ppm: Option<f64>,
}

pub(crate) const COLUMNS: [&str; 10] = [
    "dia_jf_llr",
    "dia_jf_llr_apex",
    "dia_jf_llr_max",
    "dia_jf_t_off",
    "dia_jf_log_a",
    "dia_jf_det",
    "dia_jf_int",
    "dia_jf_mass",
    "dia_jf_pcorr",
    "dia_jf_cor",
];

/// Default peak search window (ppm) when a run has no measured fragment mass-error spread: about
/// twice the presence window, so a peak shifted by up to one window is still found.
const DEFAULT_SEARCH_PPM: f64 = 15.0;
/// Default presence window (ppm) of fragment and precursor peaks when a run has no measured
/// mass-error spread: the DIA fragment tolerance ([`crate::dia::FRAGMENT_TOL_PPM`]).
pub(super) const DEFAULT_PRESENT_PPM: f64 = crate::dia::FRAGMENT_TOL_PPM;
const MIN_PRESENT: usize = 6;
const DECOY_SAMPLE_EVERY: usize = 5;
/// Upper bound on the elution profile half-window (cycles), also used in the pilot pass: half
/// the trace half-length, so the other half is left for the RT offsets searched.
const PROFILE_HALF_MAX: usize = HALF_CYCLES / 2;
/// Ratio of the profile half-window, and of the far-cycle exclusion distance, to the run's peak
/// width: 8 cycles at the Astral width of 2.65 cycles.
const PROFILE_PER_WIDTH: f64 = 3.0;
/// Ratio of fit half-window to the run's peak width: 5 cycles at the Astral width of 2.65 cycles.
const FIT_PER_WIDTH: f64 = 1.9;
/// Ratio of co-elution half-window to the run's peak width: 3 cycles at the Astral width of 2.65 cycles.
pub(super) const COELUTE_PER_WIDTH: f64 = 1.1;
/// Ratio of fragment presence tolerance to the run's fragment mass-error spread (robust SD):
/// ~7 ppm at the Astral spread of 1.43 ppm.
pub(super) const PRESENT_PER_SPREAD: f64 = 5.0;
/// Ratio of peak search window to presence tolerance, that of the defaults.
const SEARCH_PER_PRESENT: f64 = DEFAULT_SEARCH_PPM / DEFAULT_PRESENT_PPM;
/// RT-prior standard deviations searched either side of the calibrated RT.
const OFFSET_SIGMAS: f64 = 3.0;
/// Lower bound on the fit half-window (cycles).
const FIT_HALF_MIN: usize = 2;
/// Upper bound on the fit half-window (cycles).
const FIT_HALF_MAX: usize = 12;
/// Lower bound on the co-elution half-window (cycles).
const COELUTE_HALF_MIN: usize = 1;
/// Lower bound on the fragment presence tolerance (ppm): below the m/z accuracy that any
/// instrument's calibration holds across a run.
pub(super) const PRESENT_PPM_MIN: f64 = 2.0;
/// Upper bound on the fragment presence tolerance (ppm): wider windows collect more chance
/// peaks than they recover on low-resolution TOF spectra.
const PRESENT_PPM_MAX: f64 = 50.0;
/// Astral anchor peak width (cycles), fallback when a run has fewer than [`SCALE_MIN_TARGETS`]
/// confident profiles.
pub(super) const DEFAULT_PEAK_WIDTH: f64 = 2.65;
const SHAPES: usize = 3;
/// Width of the expected-log10-intensity bins of the detection, residual and bias tables.
const LM_STEP: f64 = 0.25;
const LM_BINS: usize = 31;
/// Log10 amplitudes of the marginalised peak height, `AMP_STEP` apart.
const AMP_GRID: [f64; 10] = [2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0];
const AMP_STEP: f64 = 0.5;
/// Log10 amplitude to which a run's confident targets are scaled before the log-intensity grids
/// ([`AMP_GRID`], chance-intensity, mass-error and expected-intensity bins) apply: the median
/// amplitude of confident targets on an Orbitrap Astral run, where the grids were set.
const LOG_AMP_REF: f64 = 4.5;
/// Confident targets a run needs to set its intensity scale; below it the scale is 1.
const SCALE_MIN_TARGETS: usize = 50;
const MZ_BINS: usize = 8;
/// Default fragment m/z bin edges (Th), used with fewer than [`SCALE_MIN_TARGETS`] confident
/// targets or when the octiles are not strictly increasing.
const DEFAULT_MZ_EDGES: [f64; MZ_BINS - 1] = [300.0, 400.0, 500.0, 650.0, 800.0, 1000.0, 1300.0];
/// Bins of the log10 intensity of chance peaks, `INT_STEP` wide from 0 up to `INT_MAX_LOG`.
const INT_BINS: usize = 40;
const INT_STEP: f64 = 0.25;
const INT_MAX_LOG: f64 = 10.0;
/// Bins of the mass-error spread by log10 intensity, `DEV_STEP` wide from `DEV_LOG_MIN`.
const DEV_BINS: usize = 10;
const DEV_LOG_MIN: f64 = 2.0;
const DEV_STEP: f64 = 0.5;
/// Ions of a bin below which its mass-error spread takes the smallest measured one.
const DEV_MIN_IONS: usize = 200;
/// Floor of a bin's mass-error spread, and its value when no bin is measured (ppm).
const DEV_SD_MIN_PPM: f64 = 0.5;
const DEV_SD_FALLBACK_PPM: f64 = 2.0;
/// Share of a present fragment's mass error from a uniform outlier density.
const MASS_EPS: f64 = 0.02;
const HALF_LOG_2PI: f64 = 0.918_938_533_204_672_7;
const SQRT_2PI: f64 = 2.506_628_274_631_000_5;
/// Pseudo-counts of the chance rate of a fragment (hits, trials), and numeric-safety bounds per
/// run and per (ion rank, m/z bin) cell keeping `ln(p0)` and `ln(1 - p0)` finite.
const P0_PRIOR_HITS: f64 = 0.5;
const P0_PRIOR_TRIALS: f64 = 50.0;
const P0_RUN_MIN: f64 = 1e-3;
const P0_CELL_MIN: f64 = 1e-4;
const P0_MAX: f64 = 0.95;
/// Trials of an expected-intensity bin below which its detection probability is the chance rate.
const DET_MIN_TRIALS: f64 = 30.0;
/// Upper bound of a detection probability.
const DET_MAX: f64 = 0.995;
/// Detections of a bin below which its intensity residual takes the default spread and no bias.
const RES_MIN_HITS: f64 = 20.0;
const RES_VAR_MIN: f64 = 0.01;
const RES_SD_DEFAULT: f64 = 0.5;
/// Percentiles of the central width that split the confident profiles into the three shapes.
const SHAPE_SPLIT_PCT: [f64; 2] = [33.3, 66.7];
/// Floors of a relative predicted intensity and of a shape's relative height before their log.
const REL_INT_MIN: f64 = 1e-4;
const SHAPE_MIN: f64 = 1e-6;
/// Added to denominators and maxima that may be zero.
const DIV_EPS: f64 = 1e-9;
/// Floors of the cycle time (min) and of the RT prior's spread in cycles.
const CYCLE_MIN_FLOOR: f64 = 1e-6;
const PRIOR_SD_MIN_CYCLES: f64 = 1e-3;

/// One run's data-derived scan windows (cycles), mass tolerances (ppm) and m/z bins.
#[derive(Clone, Debug, PartialEq)]
struct Geometry {
    profile_half: usize,
    fit_half: usize,
    coelute_half: usize,
    far_cycles: usize,
    offsets: usize,
    present_ppm: f64,
    search_ppm: f64,
    mz_edges: [f64; MZ_BINS - 1],
}

impl Geometry {
    /// Number of cycles in an elution profile (`2 * profile_half + 1`).
    fn profile_len(&self) -> usize {
        2 * self.profile_half + 1
    }

    /// Width (ppm) of the uniform outlier mass-error density: the presence window either side.
    fn mass_uniform_ppm(&self) -> f64 {
        2.0 * self.present_ppm
    }
}

/// Scan windows `(profile_half, fit_half, coelute_half, far_cycles)` from the run's median
/// central peak width `w` (cycles), see [`central_width`]. `far_cycles` stays below
/// [`HALF_CYCLES`] so a trace always keeps cycles far enough from its apex to sample the null.
fn windows_from_width(w: f64) -> (usize, usize, usize, usize) {
    if !w.is_finite() || w <= 0.0 {
        return windows_from_width(DEFAULT_PEAK_WIDTH);
    }
    let fit_half = ((FIT_PER_WIDTH * w).round() as usize).clamp(FIT_HALF_MIN, FIT_HALF_MAX);
    let span = (PROFILE_PER_WIDTH * w).round() as usize;
    let profile_half = span.clamp(fit_half + 1, PROFILE_HALF_MAX);
    let coelute_half = ((COELUTE_PER_WIDTH * w).round() as usize).clamp(COELUTE_HALF_MIN, fit_half);
    let far_cycles = span.max(profile_half).min(HALF_CYCLES - 1);
    (profile_half, fit_half, coelute_half, far_cycles)
}

/// Presence and search windows (ppm) from the run's fragment mass-error spread (robust SD, ppm).
pub(crate) fn tolerances_from_spread(spread_ppm: Option<f64>) -> (f64, f64) {
    let Some(s) = spread_ppm.filter(|s| s.is_finite() && *s > 0.0) else {
        return (DEFAULT_PRESENT_PPM, DEFAULT_SEARCH_PPM);
    };
    let present = (PRESENT_PER_SPREAD * s).clamp(PRESENT_PPM_MIN, PRESENT_PPM_MAX);
    (present, SEARCH_PER_PRESENT * present)
}

/// Elution offsets searched either side of the calibrated RT: [`OFFSET_SIGMAS`] RT-prior SDs in
/// cycles, at least 1, at most the traced cycles beyond the profile. Returns `(offsets, capped)`.
fn offsets_for(sigma_min: f64, cycle_min: f64, profile_half: usize) -> (usize, bool) {
    let cap = HALF_CYCLES.saturating_sub(profile_half).max(1);
    let want =
        ((OFFSET_SIGMAS * sigma_min / cycle_min.max(CYCLE_MIN_FLOOR)).ceil() as usize).max(1);
    (want.min(cap), want > cap)
}

/// Median cycle time (minutes) of a run: median over windows of the median RT step of `w.rt`,
/// skipping windows with fewer than 2 scans and falling back to [`CYCLE_MIN_FLOOR`].
fn median_cycle_min(wins: &[&Window]) -> f64 {
    let mut steps: Vec<f64> = wins
        .iter()
        .filter(|w| w.rt.len() >= 2)
        .map(|w| {
            let mut d: Vec<f64> = w.rt.windows(2).map(|p| p[1] - p[0]).collect();
            median(&mut d)
        })
        .filter(|m| m.is_finite() && *m > 0.0)
        .collect();
    if steps.is_empty() {
        CYCLE_MIN_FLOOR
    } else {
        median(&mut steps).max(CYCLE_MIN_FLOOR)
    }
}

/// m/z bin edges at the octiles of the confident targets' fragment m/z; the defaults with fewer
/// than [`SCALE_MIN_TARGETS`] targets' ions or when the octiles are not strictly increasing.
fn mz_edges_from(mz: &mut [f64], n_targets: usize) -> [f64; MZ_BINS - 1] {
    if n_targets < SCALE_MIN_TARGETS || mz.is_empty() {
        return DEFAULT_MZ_EDGES;
    }
    let mut edges = [0.0; MZ_BINS - 1];
    for (k, slot) in edges.iter_mut().enumerate() {
        *slot = percentile(mz, 100.0 * (k + 1) as f64 / MZ_BINS as f64);
    }
    if edges.iter().all(|e| e.is_finite()) && edges.windows(2).all(|p| p[0] < p[1]) {
        edges
    } else {
        DEFAULT_MZ_EDGES
    }
}

/// One nominee's traces: intensity and ppm error of the nearest peak per cycle and ion.
struct Traces {
    v: Vec<[f32; TOP_IONS]>,
    d: Vec<[f32; TOP_IONS]>,
    valid_ion: [bool; TOP_IONS],
    logr: [f64; TOP_IONS],
    mzb: [usize; TOP_IONS],
    wn: [f64; TOP_IONS],
    present_ppm: f64,
}

impl Traces {
    fn present(&self, k: usize, j: usize) -> bool {
        self.valid_ion[j] && self.v[k][j] > 0.0 && f64::from(self.d[k][j]).abs() <= self.present_ppm
    }
}

fn traces(w: &Window, n: &Nominee, rt_cal: f64, shift: f64, scale: f32, g: &Geometry) -> Traces {
    let c0 = w.rt.partition_point(|&t| t < rt_cal) as isize - HALF_CYCLES as isize;
    let mut v = vec![[0f32; TOP_IONS]; CYCLES];
    let mut d = vec![[f32::NAN; TOP_IONS]; CYCLES];
    let mut valid_ion = [false; TOP_IONS];
    let mut logr = [0f64; TOP_IONS];
    let mut mzb = [0usize; TOP_IONS];
    let mut wn = [0f64; TOP_IONS];
    let wmax = n.ions.iter().map(|i| f64::from(i.1)).fold(0.0, f64::max).max(DIV_EPS);
    for (j, &(mz, p)) in n.ions.iter().enumerate().take(TOP_IONS) {
        valid_ion[j] = mz > 0.0;
        wn[j] = f64::from(p) / wmax;
        logr[j] = wn[j].max(REL_INT_MIN).log10();
        mzb[j] = g.mz_edges.iter().filter(|&&e| mz >= e).count();
    }
    for k in 0..CYCLES {
        let c = c0 + k as isize;
        if c < 0 || c as usize >= w.rt.len() {
            continue;
        }
        let peaks = w.scans[c as usize];
        for (j, &ok) in valid_ion.iter().enumerate() {
            if !ok {
                continue;
            }
            let target = n.ions[j].0 * shift;
            let i = peaks.partition_point(|p| p.0 < target);
            let near = [i.checked_sub(1), (i < peaks.len()).then_some(i)]
                .into_iter()
                .flatten()
                .min_by(|&a, &b| {
                    (peaks[a].0 - target)
                        .abs()
                        .total_cmp(&(peaks[b].0 - target).abs())
                });
            if let Some(p) = near {
                let ppm = (peaks[p].0 - target) / target * 1e6;
                if ppm.abs() <= g.search_ppm {
                    v[k][j] = peaks[p].1 * scale;
                    d[k][j] = ppm as f32;
                }
            }
        }
    }
    Traces {
        v,
        d,
        valid_ion,
        logr,
        mzb,
        wn,
        present_ppm: g.present_ppm,
    }
}

/// Apex cycle (weighted presence), co-elution with the other fragments, and the summed
/// profile over ±`profile_half` cycles of the apex.
struct Summary {
    cs: usize,
    npres: usize,
    cor: f64,
    prof: Vec<f64>,
}

fn clampc(c: isize) -> usize {
    c.clamp(0, CYCLES as isize - 1) as usize
}

fn summarise(t: &Traces, g: &Geometry) -> Summary {
    let vp = |k: usize, j: usize| {
        if t.present(k, j) {
            f64::from(t.v[k][j])
        } else {
            0.0
        }
    };
    let mut cs = 0usize;
    let mut best = f64::NEG_INFINITY;
    for k in 0..CYCLES {
        let s: f64 = (0..TOP_IONS)
            .map(|j| vp(k, j).sqrt() * t.wn[j].sqrt())
            .sum();
        if s > best {
            best = s;
            cs = k;
        }
    }
    let coelute = g.coelute_half as isize;
    let span: Vec<usize> = (-coelute..=coelute)
        .map(|d| clampc(cs as isize + d))
        .collect();
    let mut npres = 0usize;
    let mut cor_sum = 0.0;
    for j in (0..TOP_IONS).filter(|&j| t.present(cs, j)) {
        npres += 1;
        let a: Vec<f64> = span.iter().map(|&k| vp(k, j)).collect();
        let b: Vec<f64> = span
            .iter()
            .map(|&k| (0..TOP_IONS).filter(|&i| i != j).map(|i| vp(k, i)).sum())
            .collect();
        cor_sum += pearson(&a, &b);
    }
    let mut prof = vec![0f64; g.profile_len()];
    for (p, slot) in prof.iter_mut().enumerate() {
        let k = clampc(cs as isize + p as isize - g.profile_half as isize);
        *slot = (0..TOP_IONS).map(|j| vp(k, j)).sum();
    }
    Summary {
        cs,
        npres,
        cor: cor_sum / npres.max(1) as f64,
        prof,
    }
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

fn normalised(p: &[f64]) -> Vec<f64> {
    let m = p.iter().copied().fold(0.0, f64::max).max(DIV_EPS);
    p.iter().map(|&b| b / m).collect()
}

/// Area of a max-normalised profile `p` (centre at `p.len() / 2`) over `centre ± fit_half` cycles.
fn central_width(p: &[f64], fit_half: usize) -> f64 {
    if p.is_empty() {
        return 0.0;
    }
    let centre = p.len() / 2;
    let lo = centre.saturating_sub(fit_half);
    let hi = (centre + fit_half).min(p.len() - 1);
    p[lo..=hi].iter().sum()
}

fn percentile(v: &mut [f64], q: f64) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let pos = q / 100.0 * (v.len() - 1) as f64;
    let (i, f) = (pos.floor() as usize, pos - pos.floor());
    v[i] + f * (v[(i + 1).min(v.len() - 1)] - v[i])
}

fn median(v: &mut [f64]) -> f64 {
    percentile(v, 50.0)
}

/// The run's intensity scale: `10^(LOG_AMP_REF - median(amps))` over the confident targets'
/// raw log10 amplitudes `amps`; 1 with fewer than [`SCALE_MIN_TARGETS`].
fn intensity_scale(amps: &mut [f64]) -> f64 {
    if amps.len() < SCALE_MIN_TARGETS {
        return 1.0;
    }
    let med = median(amps);
    if !med.is_finite() {
        return 1.0;
    }
    10.0_f64.powf(LOG_AMP_REF - med)
}

/// Per-run fitted model.
struct Model {
    log_shape: [Vec<f64>; SHAPES],
    width_edges: [f64; 2],
    e_prof: Vec<f64>,
    lpd: [f64; LM_BINS],
    l1mpd: [f64; LM_BINS],
    ls: [f64; LM_BINS],
    /// `ls` exponentiated: the intensity-residual spread of each bin.
    sd_res: [f64; LM_BINS],
    bias: [f64; LM_BINS],
    sd_dev: [f64; DEV_BINS],
    p0: [[f64; MZ_BINS]; TOP_IONS],
    f0: [f64; INT_BINS],
    log_pa: [f64; AMP_GRID.len()],
}

fn lm_bin(lm: f64) -> usize {
    if !lm.is_finite() || lm < 0.0 {
        return 0;
    }
    ((lm / LM_STEP) as usize).min(LM_BINS - 1)
}

/// Bin of a chance peak's log10 intensity.
fn int_bin(l: f64) -> usize {
    ((l / INT_STEP) as usize).min(INT_BINS - 1)
}

/// Mass-error bin of a present peak's log10 intensity.
fn dev_bin(l: f64) -> usize {
    (((l - DEV_LOG_MIN) / DEV_STEP).max(0.0) as usize).min(DEV_BINS - 1)
}

fn l10(v: f32) -> f64 {
    f64::from(v).max(1.0).log10()
}

/// Fit sufficient statistics, merged over windows.
#[derive(Clone)]
struct Stats {
    n: [f64; LM_BINS],
    k: [f64; LM_BINS],
    r1: [f64; LM_BINS],
    r2: [f64; LM_BINS],
    prof: Vec<f64>,
    nprof: f64,
    la: Vec<f64>,
    dev: Vec<Vec<f64>>,
    p0n: [[f64; MZ_BINS]; TOP_IONS],
    p0k: [[f64; MZ_BINS]; TOP_IONS],
    f0: [f64; INT_BINS],
}

impl Stats {
    fn new(g: &Geometry) -> Self {
        Self {
            n: [0.0; LM_BINS],
            k: [0.0; LM_BINS],
            r1: [0.0; LM_BINS],
            r2: [0.0; LM_BINS],
            prof: vec![0.0; g.profile_len()],
            nprof: 0.0,
            la: Vec::new(),
            dev: vec![Vec::new(); DEV_BINS],
            p0n: [[0.0; MZ_BINS]; TOP_IONS],
            p0k: [[0.0; MZ_BINS]; TOP_IONS],
            f0: [0.0; INT_BINS],
        }
    }

    fn add(mut self, o: Stats) -> Stats {
        for b in 0..LM_BINS {
            self.n[b] += o.n[b];
            self.k[b] += o.k[b];
            self.r1[b] += o.r1[b];
            self.r2[b] += o.r2[b];
        }
        for (a, b) in self.prof.iter_mut().zip(&o.prof) {
            *a += *b;
        }
        self.nprof += o.nprof;
        self.la.extend(o.la);
        for (a, b) in self.dev.iter_mut().zip(o.dev) {
            a.extend(b);
        }
        for j in 0..TOP_IONS {
            for b in 0..MZ_BINS {
                self.p0n[j][b] += o.p0n[j][b];
                self.p0k[j][b] += o.p0k[j][b];
            }
        }
        for b in 0..INT_BINS {
            self.f0[b] += o.f0[b];
        }
        self
    }
}

fn shapes(confident: &[Vec<f64>], g: &Geometry) -> ([Vec<f64>; SHAPES], [f64; 2]) {
    let plen = g.profile_len();
    let mut widths: Vec<f64> = confident
        .iter()
        .map(|p| central_width(p, g.fit_half))
        .collect();
    let edges = [
        percentile(&mut widths, SHAPE_SPLIT_PCT[0]),
        percentile(&mut widths, SHAPE_SPLIT_PCT[1]),
    ];
    let mut sum: [Vec<f64>; SHAPES] = std::array::from_fn(|_| vec![0f64; plen]);
    let mut cnt = [0f64; SHAPES];
    for p in confident {
        let w = central_width(p, g.fit_half);
        let s = edges.iter().filter(|&&e| w >= e).count();
        for (a, b) in sum[s].iter_mut().zip(p) {
            *a += b;
        }
        cnt[s] += 1.0;
    }
    let mut log_shape: [Vec<f64>; SHAPES] = std::array::from_fn(|_| vec![0f64; plen]);
    for s in 0..SHAPES {
        let mean: Vec<f64> = sum[s].iter().map(|v| v / cnt[s].max(1.0)).collect();
        let m = mean.iter().copied().fold(0.0, f64::max).max(DIV_EPS);
        for (ls, &mp) in log_shape[s].iter_mut().zip(&mean) {
            *ls = (mp / m).max(SHAPE_MIN).log10();
        }
    }
    (log_shape, edges)
}

fn shape_of(edges: &[f64; 2], prof: &[f64], g: &Geometry) -> usize {
    let w = central_width(&normalised(prof), g.fit_half);
    edges.iter().filter(|&&e| w >= e).count()
}

#[allow(clippy::too_many_arguments)]
fn fit_row(
    st: &mut Stats,
    t: &Traces,
    s: &Summary,
    confident: bool,
    decoy: bool,
    log_shape: &[Vec<f64>; SHAPES],
    edges: &[f64; 2],
    g: &Geometry,
) {
    if confident && s.npres >= MIN_PRESENT {
        let mut diffs: Vec<f64> = (0..TOP_IONS)
            .filter(|&j| t.present(s.cs, j))
            .map(|j| l10(t.v[s.cs][j]) - t.logr[j])
            .collect();
        let la = median(&mut diffs);
        let sh = shape_of(edges, &s.prof, g);
        let fit_half = g.fit_half.min(g.profile_half) as isize;
        for d in -fit_half..=fit_half {
            let k = clampc(s.cs as isize + d);
            let pi = (g.profile_half as isize + d) as usize;
            for j in (0..TOP_IONS).filter(|&j| t.valid_ion[j]) {
                let lm = la + t.logr[j] + log_shape[sh][pi];
                let b = lm_bin(lm);
                st.n[b] += 1.0;
                if t.present(k, j) {
                    let r = l10(t.v[k][j]) - lm;
                    st.k[b] += 1.0;
                    st.r1[b] += r;
                    st.r2[b] += r * r;
                }
            }
        }
        let p = normalised(&s.prof);
        for (a, b) in st.prof.iter_mut().zip(p) {
            *a += b;
        }
        st.nprof += 1.0;
        st.la.push(la);
        for j in (0..TOP_IONS).filter(|&j| t.present(s.cs, j)) {
            let lv = l10(t.v[s.cs][j]);
            let q = dev_bin(lv);
            st.dev[q].push(f64::from(t.d[s.cs][j]));
        }
    }
    if decoy {
        for k in (0..CYCLES).filter(|&k| k.abs_diff(s.cs) > g.far_cycles) {
            for j in (0..TOP_IONS).filter(|&j| t.valid_ion[j]) {
                st.p0n[j][t.mzb[j]] += 1.0;
                if t.present(k, j) {
                    st.p0k[j][t.mzb[j]] += 1.0;
                    let lv = l10(t.v[k][j]);
                    if lv <= INT_MAX_LOG {
                        st.f0[int_bin(lv)] += 1.0;
                    }
                }
            }
        }
    }
}

fn model(st: Stats, log_shape: [Vec<f64>; SHAPES], edges: [f64; 2], g: &Geometry) -> Model {
    let p0k: f64 = st.p0k.iter().flatten().sum();
    let p0n: f64 = st.p0n.iter().flatten().sum();
    let p0_raw = (p0k + P0_PRIOR_HITS) / (p0n + P0_PRIOR_TRIALS);
    let p0m = p0_raw.clamp(P0_RUN_MIN, P0_MAX);
    let mut pdet = [0f64; LM_BINS];
    let mut run = 0f64;
    for (b, pd) in pdet.iter_mut().enumerate() {
        let v = if st.n[b] < DET_MIN_TRIALS {
            p0m
        } else {
            ((st.k[b] + 0.5) / (st.n[b] + 1.0)).clamp(p0m, DET_MAX)
        };
        run = run.max(v);
        *pd = run;
    }
    let mut m = Model {
        log_shape,
        width_edges: edges,
        e_prof: vec![0.0; g.profile_len()],
        lpd: [0.0; LM_BINS],
        l1mpd: [0.0; LM_BINS],
        ls: [0.0; LM_BINS],
        sd_res: [0.0; LM_BINS],
        bias: [0.0; LM_BINS],
        sd_dev: [0.0; DEV_BINS],
        p0: [[0.0; MZ_BINS]; TOP_IONS],
        f0: [0.0; INT_BINS],
        log_pa: [0.0; AMP_GRID.len()],
    };
    for (b, &pd) in pdet.iter().enumerate() {
        let cnt = st.k[b].max(1.0);
        let (bias, sres) = if st.k[b] > RES_MIN_HITS {
            let bias = st.r1[b] / cnt;
            (bias, (st.r2[b] / cnt - bias * bias).max(RES_VAR_MIN).sqrt())
        } else {
            (0.0, RES_SD_DEFAULT)
        };
        m.lpd[b] = pd.ln();
        m.l1mpd[b] = (1.0 - pd).ln();
        m.ls[b] = sres.ln();
        m.sd_res[b] = m.ls[b].exp();
        m.bias[b] = bias;
    }
    let pm = st
        .prof
        .iter()
        .map(|p| p / st.nprof.max(1.0))
        .fold(0.0, f64::max)
        .max(DIV_EPS);
    for (ep, &sp) in m.e_prof.iter_mut().zip(&st.prof) {
        *ep = sp / st.nprof.max(1.0) / pm;
    }
    let mut sd: Vec<Option<f64>> = Vec::with_capacity(DEV_BINS);
    for mut v in st.dev {
        if v.len() > DEV_MIN_IONS {
            let med = median(&mut v);
            let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
            sd.push(Some((MAD_TO_SD * median(&mut dev)).max(DEV_SD_MIN_PPM)));
        } else {
            sd.push(None);
        }
    }
    let floor = sd.iter().flatten().copied().fold(f64::INFINITY, f64::min);
    let floor = if floor.is_finite() { floor } else { DEV_SD_FALLBACK_PPM };
    for (q, s) in sd.into_iter().enumerate() {
        m.sd_dev[q] = s.unwrap_or(floor);
    }
    let mut p0_at_bound = 0usize;
    for j in 0..TOP_IONS {
        for b in 0..MZ_BINS {
            let raw = (st.p0k[j][b] + P0_PRIOR_HITS) / (st.p0n[j][b] + P0_PRIOR_TRIALS);
            if raw <= P0_CELL_MIN || raw >= P0_MAX {
                p0_at_bound += 1;
            }
            m.p0[j][b] = raw.clamp(P0_CELL_MIN, P0_MAX);
        }
    }
    let p0_cells = TOP_IONS * MZ_BINS;
    log::debug!(
        target: "dia",
        "joint model: chance rate raw {p0_raw:.4} (clamped {p0m:.4}), {p0_at_bound}/{p0_cells} \
         ({:.1}%) (rank, m/z) cells at bound",
        100.0 * p0_at_bound as f64 / p0_cells as f64
    );
    let ftot: f64 = st.f0.iter().map(|c| c + 1.0).sum();
    for b in 0..INT_BINS {
        m.f0[b] = (st.f0[b] + 1.0) / ftot / INT_STEP;
    }
    let mut pa = [1f64; AMP_GRID.len()];
    let lo = AMP_GRID[0] - 0.5 * AMP_STEP;
    let hi = AMP_GRID[AMP_GRID.len() - 1] + 0.5 * AMP_STEP;
    for &la in st.la.iter().filter(|&&la| la >= lo && la <= hi) {
        pa[(((la - lo) / AMP_STEP) as usize).min(AMP_GRID.len() - 1)] += 1.0;
    }
    let tot: f64 = pa.iter().sum();
    for (lp, &c) in m.log_pa.iter_mut().zip(&pa) {
        *lp = (c / tot).ln();
    }
    m
}

/// The ten joint-model columns of one nominee.
fn score(
    m: &Model,
    t: &Traces,
    s: &Summary,
    log_prior: &[f64],
    g: &Geometry,
) -> [f32; COLUMNS.len()] {
    let mass_uniform_ppm = g.mass_uniform_ppm();
    let mut base = vec![[0f64; TOP_IONS]; CYCLES];
    let mut ly = vec![[0f64; TOP_IONS]; CYCLES];
    for k in 0..CYCLES {
        for j in (0..TOP_IONS).filter(|&j| t.valid_ion[j]) {
            let lp0 = m.p0[j][t.mzb[j]];
            if t.present(k, j) {
                let l = l10(t.v[k][j]);
                ly[k][j] = l;
                let cint = -m.f0[int_bin(l)].ln();
                let q = dev_bin(l);
                let sdd = m.sd_dev[q];
                let dn = f64::from(t.d[k][j]);
                let cmass = ((1.0 - MASS_EPS) * (-0.5 * (dn / sdd).powi(2)).exp()
                    / (sdd * SQRT_2PI)
                    + MASS_EPS / mass_uniform_ppm)
                    .ln()
                    + mass_uniform_ppm.ln();
                base[k][j] = -lp0.ln() + cint + cmass - HALF_LOG_2PI;
            } else {
                base[k][j] = -(1.0 - lp0).ln();
            }
        }
    }
    let ln_shapes = (SHAPES as f64).ln();
    let ions: Vec<usize> = (0..TOP_IONS).filter(|&j| t.valid_ion[j]).collect();
    let mut present = [[false; TOP_IONS]; CYCLES];
    for (k, row) in present.iter_mut().enumerate() {
        for &j in &ions {
            row[j] = t.present(k, j);
        }
    }
    let fit_half_u = g.fit_half.min(g.profile_half);
    let fit_half = fit_half_u as isize;
    let fit = 2 * fit_half_u + 1;
    let cell =
        |sh: usize, a: usize, d: isize| (sh * AMP_GRID.len() + a) * fit + (d + fit_half) as usize;
    let mut expect = vec![[(0f64, 0usize); TOP_IONS]; SHAPES * AMP_GRID.len() * fit];
    for sh in 0..SHAPES {
        for (a, &ga) in AMP_GRID.iter().enumerate() {
            for d in -fit_half..=fit_half {
                let lef = m.log_shape[sh][(g.profile_half as isize + d) as usize];
                let e = &mut expect[cell(sh, a, d)];
                for &j in &ions {
                    let lm = ga + t.logr[j] + lef;
                    e[j] = (lm, lm_bin(lm));
                }
            }
        }
    }
    let offsets = g.offsets as isize;
    let eval = |wd: isize| -> (f64, f64, usize, usize, usize) {
        let mut best = f64::NEG_INFINITY;
        let (mut bt, mut ba, mut bs) = (0usize, 0usize, 0usize);
        let mut acc = f64::NEG_INFINITY;
        for (ti, lpi) in log_prior.iter().enumerate() {
            let c0 = HALF_CYCLES as isize - offsets + ti as isize;
            for sh in 0..SHAPES {
                for (a, &lpa) in m.log_pa.iter().enumerate() {
                    let mut tot = 0.0;
                    for d in -wd..=wd {
                        let c = c0 + d;
                        if c < 0 || c >= CYCLES as isize {
                            continue;
                        }
                        let c = c as usize;
                        let e = &expect[cell(sh, a, d)];
                        for &j in &ions {
                            let (lm, b) = e[j];
                            if present[c][j] {
                                let z = (ly[c][j] - lm - m.bias[b]) / m.sd_res[b];
                                tot += base[c][j] + m.lpd[b] - m.ls[b] - 0.5 * z * z;
                            } else {
                                tot += base[c][j] + m.l1mpd[b];
                            }
                        }
                    }
                    let s = tot + lpi + lpa - ln_shapes;
                    if s > best {
                        best = s;
                        bt = ti;
                        ba = a;
                        bs = sh;
                    }
                    let hi = s.max(acc);
                    acc = hi + ((acc - hi).exp() + (s - hi).exp()).ln();
                }
            }
        }
        (acc, best, bt, ba, bs)
    };
    let (llr, llr_max, bt, ba, bs) = eval(fit_half);
    let (llr_apex, _, _, _, _) = eval(0);
    let c0 = HALF_CYCLES as isize - offsets + bt as isize;
    let (mut det, mut int, mut mass) = (0.0, 0.0, 0.0);
    for d in -fit_half..=fit_half {
        let c = c0 + d;
        if c < 0 || c >= CYCLES as isize {
            continue;
        }
        let c = c as usize;
        let lef = m.log_shape[bs][(g.profile_half as isize + d) as usize];
        for j in (0..TOP_IONS).filter(|&j| t.valid_ion[j]) {
            let lm = AMP_GRID[ba] + t.logr[j] + lef;
            let b = lm_bin(lm);
            let lp0 = m.p0[j][t.mzb[j]];
            if t.present(c, j) {
                let z = (ly[c][j] - lm - m.bias[b]) / m.ls[b].exp();
                let l = ly[c][j];
                let cint = -m.f0[int_bin(l)].ln();
                det += -lp0.ln() + m.lpd[b];
                int += cint - m.ls[b] - 0.5 * z * z - HALF_LOG_2PI;
                mass += base[c][j] - (-lp0.ln() + cint - HALF_LOG_2PI);
            } else {
                det += -(1.0 - lp0).ln() + m.l1mpd[b];
            }
        }
    }
    let pcorr = pearson(&s.prof, &m.e_prof);
    [
        llr as f32,
        llr_apex as f32,
        llr_max as f32,
        (bt as isize - offsets) as f32,
        AMP_GRID[ba] as f32,
        det as f32,
        int as f32,
        mass as f32,
        pcorr as f32,
        s.cor as f32,
    ]
}

/// RT prior over the elution offsets: Gaussian with the run's RT calibration spread.
fn log_prior(sigma_min: f64, cycle_min: f64, g: &Geometry) -> Vec<f64> {
    let sg = (sigma_min / cycle_min.max(CYCLE_MIN_FLOOR)).max(PRIOR_SD_MIN_CYCLES);
    let offsets = g.offsets as isize;
    let lp: Vec<f64> = (-offsets..=offsets)
        .map(|o| -0.5 * (o as f64 / sg).powi(2))
        .collect();
    let hi = lp.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lse = hi + lp.iter().map(|v| (v - hi).exp()).sum::<f64>().ln();
    lp.into_iter().map(|v| v - lse).collect()
}

/// Per-run pilot measurements shared between pass 2 and the joint model: median peak width,
/// intensity scale, fragment m/z bin edges and fragment mass tolerances.
pub(crate) struct Pilot {
    /// Median central peak width (cycles) of the run's confident profiles, or
    /// [`DEFAULT_PEAK_WIDTH`] when fewer than [`SCALE_MIN_TARGETS`] profiles are available.
    pub(crate) width: f64,
    /// Intensity scale mapping the run's median confident amplitude to [`LOG_AMP_REF`].
    pub(crate) scale: f32,
    /// Confident profiles used to measure `width`; 0 when `width` fell back to
    /// [`DEFAULT_PEAK_WIDTH`].
    pub(crate) n: usize,
    /// Total confident profiles collected in the pilot pass (sample size of `scale`).
    pub(crate) amps_n: usize,
    /// Octile fragment m/z bin edges (Th), or [`DEFAULT_MZ_EDGES`].
    mz_edges: [f64; MZ_BINS - 1],
    /// Fragment presence tolerance (ppm) derived from the run's fragment spread.
    pub(crate) present_ppm: f64,
    /// Peak search window (ppm) derived from the run's fragment spread.
    search_ppm: f64,
}

/// Measures a run's peak width, intensity scale, fragment m/z bin edges and mass tolerances in
/// one pilot pass over its confident targets.
pub(crate) fn pilot(inp: &RunInput) -> Pilot {
    let (wins, by_win, noms, rt_cal, shift) =
        (inp.wins, inp.by_win, inp.noms, inp.rt_cal, inp.shift);
    let confident = |n: &Nominee| crate::dia::pass2::confident(n);
    let (present_ppm, search_ppm) = tolerances_from_spread(inp.spread_ppm);
    let (_, pilot_fit, pilot_coelute, _) = windows_from_width(DEFAULT_PEAK_WIDTH);
    let pilot = Geometry {
        profile_half: PROFILE_HALF_MAX,
        fit_half: pilot_fit,
        coelute_half: pilot_coelute,
        far_cycles: PROFILE_HALF_MAX,
        offsets: 1,
        present_ppm,
        search_ppm,
        mz_edges: DEFAULT_MZ_EDGES,
    };
    let pilot_rows: Vec<(f64, Vec<f64>, Vec<f64>)> = by_win
        .par_iter()
        .enumerate()
        .flat_map_iter(|(w, ks)| {
            ks.iter()
                .filter(|&&k| confident(noms[k]))
                .filter_map(|&k| {
                    let t = traces(wins[w], noms[k], rt_cal[k], shift, 1.0, &pilot);
                    let s = summarise(&t, &pilot);
                    (s.npres >= MIN_PRESENT).then(|| {
                        let mut diffs: Vec<f64> = (0..TOP_IONS)
                            .filter(|&j| t.present(s.cs, j))
                            .map(|j| f64::from(t.v[s.cs][j]).log10() - t.logr[j])
                            .collect();
                        let amp = median(&mut diffs);
                        let row_mzs: Vec<f64> = noms[k]
                            .ions
                            .iter()
                            .take(TOP_IONS)
                            .map(|&(mz, _)| mz)
                            .filter(|&mz| mz > 0.0)
                            .collect();
                        (amp, normalised(&s.prof), row_mzs)
                    })
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let n_pilot = pilot_rows.len();
    let mut amps = Vec::with_capacity(n_pilot);
    let mut pilot_profiles = Vec::with_capacity(n_pilot);
    let mut mzs = Vec::with_capacity(n_pilot * TOP_IONS);
    for (amp, prof, row_mzs) in pilot_rows {
        amps.push(amp);
        pilot_profiles.push(prof);
        mzs.extend(row_mzs);
    }
    let amps_n = amps.len();
    let scale = intensity_scale(&mut amps) as f32;
    let (width, n) = if n_pilot >= SCALE_MIN_TARGETS {
        let mut w0s: Vec<f64> = pilot_profiles
            .iter()
            .map(|p| central_width(p, pilot_fit))
            .collect();
        let w0 = median(&mut w0s);
        let fit1 = windows_from_width(w0).1;
        let mut ws: Vec<f64> = pilot_profiles
            .iter()
            .map(|p| central_width(p, fit1))
            .collect();
        (median(&mut ws), n_pilot)
    } else {
        (DEFAULT_PEAK_WIDTH, 0)
    };
    drop(pilot_profiles);
    let mz_edges = mz_edges_from(&mut mzs, n_pilot);
    Pilot {
        width,
        scale,
        n,
        amps_n,
        mz_edges,
        present_ppm,
        search_ppm,
    }
}

/// Joint-model columns of one run's nominees, grouped by window (`by_win[w]` = indices into
/// `noms` and `rt_cal`), using the pilot measurements `p` from [`pilot`]. Returns one row of
/// `COLUMNS` per nominee index.
pub(crate) fn run(inp: &RunInput, p: &Pilot) -> Vec<(usize, [f32; COLUMNS.len()])> {
    let (wins, by_win, noms, rt_cal, shift, rt_sigma_min) = (
        inp.wins,
        inp.by_win,
        inp.noms,
        inp.rt_cal,
        inp.shift,
        inp.rt_sigma_min,
    );
    let confident = |n: &Nominee| crate::dia::pass2::confident(n);
    let mut decoy_rank = vec![usize::MAX; noms.len()];
    let mut nd = 0usize;
    for (k, n) in noms.iter().enumerate() {
        if crate::dia::pass2::null_member(n) {
            decoy_rank[k] = nd;
            nd += 1;
        }
    }
    let sampled = |k: usize| decoy_rank[k] != usize::MAX && decoy_rank[k] % DECOY_SAMPLE_EVERY == 0;
    let w = p.width;
    let scale = p.scale;
    let (profile_half, fit_half, coelute_half, far_cycles) = if p.n >= SCALE_MIN_TARGETS {
        windows_from_width(w)
    } else {
        windows_from_width(DEFAULT_PEAK_WIDTH)
    };
    let cycle_min = median_cycle_min(wins);
    let (offsets, capped) = offsets_for(rt_sigma_min, cycle_min, profile_half);
    let g = Geometry {
        profile_half,
        fit_half,
        coelute_half,
        far_cycles,
        offsets,
        present_ppm: p.present_ppm,
        search_ppm: p.search_ppm,
        mz_edges: p.mz_edges,
    };
    let profiles: Vec<Vec<f64>> = by_win
        .par_iter()
        .enumerate()
        .flat_map_iter(|(w, ks)| {
            ks.iter()
                .filter(|&&k| confident(noms[k]))
                .filter_map(|&k| {
                    let t = traces(wins[w], noms[k], rt_cal[k], shift, scale, &g);
                    let s = summarise(&t, &g);
                    (s.npres >= MIN_PRESENT).then(|| normalised(&s.prof))
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let (log_shape, edges) = shapes(&profiles, &g);
    let per_win: Vec<Stats> = by_win
        .par_iter()
        .enumerate()
        .map(|(w, ks)| {
            let mut st = Stats::new(&g);
            for &k in ks.iter().filter(|&&k| confident(noms[k]) || sampled(k)) {
                let t = traces(wins[w], noms[k], rt_cal[k], shift, scale, &g);
                let s = summarise(&t, &g);
                fit_row(
                    &mut st,
                    &t,
                    &s,
                    confident(noms[k]),
                    noms[k].decoy,
                    &log_shape,
                    &edges,
                    &g,
                );
            }
            st
        })
        .collect();
    let stats = per_win.into_iter().fold(Stats::new(&g), Stats::add);
    let n_conf = stats.la.len();
    let m = model(stats, log_shape, edges, &g);
    let spread_src = match inp.spread_ppm {
        Some(s) if s.is_finite() && s > 0.0 => format!("from spread {s:.2} ppm"),
        _ => "default".to_string(),
    };
    let cap_label = if capped { "capped" } else { "not capped" };
    let edges_str = g
        .mz_edges
        .iter()
        .map(|e| format!("{e:.1}"))
        .collect::<Vec<_>>()
        .join(", ");
    log::info!(
        target: "dia",
        "joint model: {n_conf} confident targets with >= {MIN_PRESENT} fragments, shape width edges \
         {:.2} / {:.2}, RT prior sigma {rt_sigma_min:.3} min, intensity scale 10^{:.2} from {} \
         confident targets, peak width {w:.2} cycles, profile ±{}, fit ±{}, co-elution ±{}, \
         far > {}, offsets ±{} ({cap_label} by the traced cycles), presence {:.1} ppm, \
         search {:.1} ppm ({spread_src}), m/z edges [{edges_str}]",
        m.width_edges[0],
        m.width_edges[1],
        f64::from(scale).log10(),
        p.amps_n,
        g.profile_half,
        g.fit_half,
        g.coelute_half,
        g.far_cycles,
        g.offsets,
        g.present_ppm,
        g.search_ppm,
    );
    by_win
        .par_iter()
        .enumerate()
        .flat_map_iter(|(w, ks)| {
            let dt = {
                let mut d: Vec<f64> = wins[w].rt.windows(2).map(|p| p[1] - p[0]).collect();
                median(&mut d)
            };
            let prior = log_prior(rt_sigma_min, dt, &g);
            ks.iter()
                .map(|&k| {
                    let t = traces(wins[w], noms[k], rt_cal[k], shift, scale, &g);
                    let s = summarise(&t, &g);
                    (k, score(&m, &t, &s, &prior, &g))
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Geometry {
        fn astral_default() -> Self {
            let (profile_half, fit_half, coelute_half, far_cycles) =
                windows_from_width(DEFAULT_PEAK_WIDTH);
            Self {
                profile_half,
                fit_half,
                coelute_half,
                far_cycles,
                offsets: HALF_CYCLES - profile_half,
                present_ppm: DEFAULT_PRESENT_PPM,
                search_ppm: DEFAULT_SEARCH_PPM,
                mz_edges: DEFAULT_MZ_EDGES,
            }
        }
    }

    fn nominee(decoy: bool, apex_rt: f64, ions: Vec<(f64, f32)>) -> Nominee {
        let dia_llr = if decoy { 0.0 } else { 20.0 };
        Nominee {
            run: 0,
            charge: 2,
            decoy,
            prec_mz: 500.0,
            pred_rt: apex_rt,
            rt_missing: false,
            raw_rt: f64::NAN,
            apex_rt,
            dia_llr,
            mobility: f64::NAN,
            pred_k0: f64::NAN,
            ions,
            seq: "PEPTIDEK".into(),
            peptide: "-.PEPTIDEK.-".into(),
            proteins: "P1".into(),
            spec_id: "s".into(),
            xfer: false,
            confident: !decoy && dia_llr > crate::dia::pass2::CONFIDENT_LLR,
            anchor_rt: f64::NAN,
        }
    }

    /// Windows of 160 cycles with co-eluting targets of non-integer intensities and decoys
    /// without signal: (scans per window, RT per window, nominees, window of each nominee).
    #[allow(clippy::type_complexity)]
    fn study() -> (Vec<Vec<Vec<(f64, f32)>>>, Vec<f64>, Vec<Nominee>, Vec<Vec<usize>>) {
        let n_win = 9;
        let n_cyc = 160;
        let rt: Vec<f64> = (0..n_cyc).map(|c| c as f64 * 0.021).collect();
        let mut scans = vec![vec![Vec::new(); n_cyc]; n_win];
        let mut noms = Vec::new();
        let mut by_win = vec![Vec::new(); n_win];
        for w in 0..n_win {
            for i in 0..24 {
                let decoy = i % 4 == 3;
                let apex = 30 + (i * 37 + w * 11) % 100;
                let ions: Vec<(f64, f32)> = (0..TOP_IONS)
                    .map(|j| {
                        let mz = 200.0 + 3.17 * i as f64 + 61.3 * j as f64 + 0.37 * w as f64;
                        (mz, 1.0 / (1.0 + 0.71 * j as f32))
                    })
                    .collect();
                if !decoy {
                    let lo = apex.saturating_sub(9);
                    let hi = (apex + 10).min(n_cyc);
                    for (c, scan) in scans[w].iter_mut().enumerate().take(hi).skip(lo) {
                        let d = c as f64 - apex as f64;
                        let h = 1.0e5 * (1.0 + 0.13 * i as f64) * (-0.5 * (d / 2.7).powi(2)).exp();
                        for (j, &(mz, p)) in ions.iter().enumerate() {
                            let ppm = 1.3 * ((i + j + c) % 5) as f64 - 2.6;
                            scan.push((mz * (1.0 + ppm * 1e-6), (h * f64::from(p)) as f32 + 17.3));
                        }
                    }
                }
                by_win[w].push(noms.len());
                noms.push(nominee(decoy, rt[apex], ions));
            }
            for (c, sc) in scans[w].iter_mut().enumerate() {
                for k in 0..40 {
                    sc.push((150.0 + 23.71 * k as f64 + 0.011 * c as f64, 50.0 + 7.3 * k as f32));
                }
                sc.sort_by(|a, b| a.0.total_cmp(&b.0));
            }
        }
        (scans, rt, noms, by_win)
    }

    #[test]
    fn joint_columns_do_not_depend_on_the_thread_count() {
        let (scans, rt, noms, by_win) = study();
        let wins: Vec<Window> = scans
            .iter()
            .map(|w| Window::for_test(rt.clone(), w.iter().map(|s| s.as_slice()).collect()))
            .collect();
        let win_refs: Vec<&Window> = wins.iter().collect();
        let refs: Vec<&Nominee> = noms.iter().collect();
        let rt_cal: Vec<f64> = noms.iter().map(|n| n.pred_rt).collect();
        let inp = RunInput {
            wins: &win_refs,
            by_win: &by_win,
            noms: &refs,
            rt_cal: &rt_cal,
            shift: 1.0,
            rt_sigma_min: 0.2,
            spread_ppm: None,
        };
        let bits = |threads: usize| -> Vec<(usize, Vec<u32>)> {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let mut out = pool.install(|| run(&inp, &pilot(&inp)));
            out.sort_by_key(|r| r.0);
            out.into_iter()
                .map(|(k, v)| (k, v.iter().map(|x| x.to_bits()).collect()))
                .collect()
        };
        let one = bits(1);
        assert_eq!(one.len(), noms.len());
        assert!(one.iter().any(|(_, v)| f32::from_bits(v[0]) > 0.0), "targets score");
        for threads in [2, 5, 8] {
            assert_eq!(bits(threads), one, "{threads} threads");
        }
    }

    #[test]
    fn log_prior_is_normalised_and_centred() {
        let g = Geometry::astral_default();
        let lp = log_prior(0.27, 0.02, &g);
        let total: f64 = lp.iter().map(|v| v.exp()).sum();
        assert!((total - 1.0).abs() < 1e-9);
        let best = lp
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        assert_eq!(best, g.offsets);
    }

    #[test]
    fn central_width_counts_the_middle_cycles() {
        let g = Geometry::astral_default();
        let mut p = vec![0f64; g.profile_len()];
        p[g.profile_half] = 1.0;
        p[0] = 1.0;
        assert_eq!(central_width(&p, g.fit_half), 1.0);
    }

    #[test]
    fn central_width_reads_the_centre_of_any_length() {
        let mut p = vec![0f64; 37];
        p[18] = 1.0;
        p[17] = 0.5;
        p[19] = 0.5;
        assert_eq!(central_width(&p, 1), 2.0);
        assert_eq!(central_width(&p, 5), 2.0);
    }

    #[test]
    fn windows_from_width_reproduces_the_astral_constants() {
        assert_eq!(windows_from_width(2.65), (8, 5, 3, 8));
        assert_eq!(windows_from_width(4.0), (12, 8, 4, 12));
        assert_eq!(windows_from_width(10.0), (18, 12, 11, 30));
        assert_eq!(windows_from_width(f64::NAN), (8, 5, 3, 8));
        assert_eq!(windows_from_width(0.0), (8, 5, 3, 8));
        assert_eq!(windows_from_width(0.5), (3, 2, 1, 3));
        assert_eq!(windows_from_width(40.0).3, HALF_CYCLES - 1);
    }

    #[test]
    fn tolerances_follow_the_spread() {
        let (p, s) = tolerances_from_spread(Some(1.43));
        assert!((p - 7.15).abs() < 1e-12, "present {p}");
        assert!((s - 7.15 * 15.0 / 7.0).abs() < 1e-12, "search {s}");
        let (p, s) = tolerances_from_spread(Some(4.24));
        assert!((p - 21.2).abs() < 1e-12, "present {p}");
        assert!((s - 21.2 * 15.0 / 7.0).abs() < 1e-12, "search {s}");
        let (p, s) = tolerances_from_spread(Some(0.1));
        assert!((p - 2.0).abs() < 1e-12, "floor {p}");
        assert!((s - 2.0 * 15.0 / 7.0).abs() < 1e-12, "search {s}");
        let (p, s) = tolerances_from_spread(Some(20.0));
        assert!((p - 50.0).abs() < 1e-12, "cap {p}");
        assert!((s - 50.0 * 15.0 / 7.0).abs() < 1e-12, "search {s}");
        assert_eq!(tolerances_from_spread(None), (7.0, 15.0));
        assert_eq!(tolerances_from_spread(Some(f64::NAN)), (7.0, 15.0));
        assert_eq!(tolerances_from_spread(Some(0.0)), (7.0, 15.0));
    }

    #[test]
    fn offsets_cover_three_sigmas_within_the_traced_cycles() {
        assert_eq!(offsets_for(0.274, 0.0051, 8), (28, true));
        assert_eq!(offsets_for(0.01, 0.0051, 8), (6, false));
        assert_eq!(offsets_for(1.1, 0.043, 12), (24, true));
        assert_eq!(offsets_for(0.0, 0.01, 8), (1, false));
    }

    #[test]
    fn mz_edges_are_octiles() {
        let mut mz: Vec<f64> = (100..900).map(|i| i as f64).collect();
        let mut ref_mz = mz.clone();
        let edges = mz_edges_from(&mut mz, 100);
        assert!(
            edges.windows(2).all(|p| p[0] < p[1]),
            "not strictly increasing: {edges:?}"
        );
        assert!((edges[0] - 199.875).abs() < 1.0, "first edge {}", edges[0]);
        for (i, &e) in edges.iter().enumerate() {
            let want = percentile(&mut ref_mz, 100.0 * (i + 1) as f64 / 8.0);
            assert!((e - want).abs() < 1e-12, "edge {i}: {e} vs {want}");
        }
        assert_eq!(mz_edges_from(&mut mz, 10), DEFAULT_MZ_EDGES);
        let mut flat = vec![500.0; 800];
        assert_eq!(mz_edges_from(&mut flat, 100), DEFAULT_MZ_EDGES);
    }

    #[test]
    fn lm_bins_clip_at_both_ends() {
        assert_eq!(lm_bin(-3.0), 0);
        assert_eq!(lm_bin(f64::NEG_INFINITY), 0);
        assert_eq!(lm_bin(0.3), 1);
        assert_eq!(lm_bin(99.0), LM_BINS - 1);
    }

    #[test]
    fn intensity_scale_maps_the_median_to_the_reference() {
        let mut amps = [2.0; 60];
        let got = intensity_scale(&mut amps);
        let want = 10.0_f64.powf(2.5);
        assert!((got - want).abs() / want < 1e-9, "got {got}, want {want}");
        let mut short = [2.0; 10];
        assert_eq!(intensity_scale(&mut short), 1.0);
    }

    #[test]
    fn scores_do_not_depend_on_the_intensity_unit() {
        let (scans, rt, noms, by_win) = study();
        let n_conf = noms
            .iter()
            .filter(|n| crate::dia::pass2::confident(n))
            .count();
        assert!(
            n_conf >= SCALE_MIN_TARGETS,
            "need >= {SCALE_MIN_TARGETS} confident targets"
        );
        let scaled_scans: Vec<Vec<Vec<(f64, f32)>>> = scans
            .iter()
            .map(|w| {
                w.iter()
                    .map(|sc| sc.iter().map(|&(mz, v)| (mz, v * 1e-3)).collect())
                    .collect()
            })
            .collect();
        let eval = |sc: &[Vec<Vec<(f64, f32)>>]| -> Vec<(usize, [f32; COLUMNS.len()])> {
            let wins: Vec<Window> = sc
                .iter()
                .map(|w| Window::for_test(rt.clone(), w.iter().map(|s| s.as_slice()).collect()))
                .collect();
            let win_refs: Vec<&Window> = wins.iter().collect();
            let refs: Vec<&Nominee> = noms.iter().collect();
            let rt_cal: Vec<f64> = noms.iter().map(|n| n.pred_rt).collect();
            let inp = RunInput {
                wins: &win_refs,
                by_win: &by_win,
                noms: &refs,
                rt_cal: &rt_cal,
                shift: 1.0,
                rt_sigma_min: 0.2,
                spread_ppm: None,
            };
            let mut out = run(&inp, &pilot(&inp));
            out.sort_by_key(|r| r.0);
            out
        };
        let a = eval(&scans);
        let b = eval(&scaled_scans);
        assert_eq!(a.len(), b.len());
        for ((ka, va), (kb, vb)) in a.iter().zip(&b) {
            assert_eq!(ka, kb);
            for (c, (&x, &y)) in va.iter().zip(vb).enumerate() {
                let diff = (x - y).abs();
                let mag = x.abs().max(y.abs());
                let tol = if mag > 10.0 { 1e-4 * mag } else { 1e-3 };
                assert!(
                    diff <= tol,
                    "nominee {ka} col {c} ({}): {x} vs {y} (diff {diff} > {tol})",
                    COLUMNS[c]
                );
            }
        }
    }
}
