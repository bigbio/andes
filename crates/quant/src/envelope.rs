//! MS1 feature of a precursor with a wide isotope envelope, such as a cross-linked peptide
//! pair: the elution peak is found on the isotope traces taken together, weighted by the
//! theoretical envelope, and the quantity is a robust fit of the isotope areas to that
//! envelope, which an isotope that another ion adds signal to does not move. The area of an
//! isotope is a censored fit, in which a scan without a centroid is a value below the run's
//! detection curve rather than a zero. The width of a typical elution peak is estimated from
//! the autocorrelation of those traces, and the detection curve from the isotopes of strong
//! features, each predicted from the strongest isotope of its scan.

use model::mass::ISOTOPE;

use crate::lfq::{FeatureQuant, LfqParams, LfqTarget};
use crate::ms1::Ms1RunIndex;
use crate::xic::{cosine, find_peak, gaussian_smooth, integrate, savitzky_golay5, PeakBounds};

/// A feature is integrated this many elution-peak standard deviations to either side of its
/// apex: the full width at half maximum, which holds 98 % of a Gaussian peak.
const BOUND_PEAK_SDS: f64 = 2.354_820_045_030_949;

/// A valley ends a peak when the signal has fallen below this share of the apex and then
/// rises above `VALLEY_RISE` times its lowest value.
const VALLEY_DEPTH: f32 = 0.5;
const VALLEY_RISE: f32 = 1.5;

/// The elution width is read where the autocorrelation of a pattern trace falls to this
/// share of its value at a lag of one grid step.
const ACF_HALF: f64 = 0.5;

/// The fewest grid steps of a pattern trace that an elution width is estimated from.
const MIN_ACF_POINTS: usize = 8;

/// The most grid steps of a pattern trace that an elution width is estimated from. A trace of
/// a few minutes at the scan spacing of a run has a few hundred; the autocorrelation takes
/// time quadratic in the steps, so a grid far finer than any run's scans is refused.
const MAX_ACF_POINTS: usize = 1 << 14;

/// The detection curve of a run is read from scans where the strongest isotope of an
/// identified feature is at least this many detection limits high: its own noise then moves
/// the intensity it predicts for a weak isotope of the same scan little.
const REFERENCE_MIN_LIMITS: f64 = 10.0;
/// The predicted intensities of the detection curve span this many detection limits. On
/// Orbitrap runs the share of predicted isotopes that a scan records rises from a quarter
/// near one detection limit to nearly all at ten.
const DETECTION_REACH_LIMITS: f64 = 16.0;
/// The grid step, in detection limits, on which predicted intensities are counted.
const DETECTION_STEP_LIMITS: f64 = 0.25;
/// The fewest recorded and the fewest missed predictions that a detection curve is fitted on.
const MIN_DETECTION_COUNTS: u32 = 100;
/// The rounds of the grid searches (the detection curve, the amplitude of a censored fit) and
/// the points per side of each.
const FIT_ROUNDS: usize = 5;
const DETECTION_FIT_POINTS: usize = 12;
const AMPLITUDE_FIT_POINTS: usize = 24;

/// The pattern signal of one scan: the least-squares amplitude of the envelope in the
/// isotope intensities, scaled by the squared cosine between them, so that a scan where one
/// isotope trace alone carries signal counts for little.
fn pattern_signal(traces: &[Vec<f32>], envelope: &[f64], scan: usize) -> f32 {
    let (mut dot, mut obs2, mut env2) = (0.0f64, 0.0f64, 0.0f64);
    for (trace, &e) in traces.iter().zip(envelope) {
        let v = f64::from(trace[scan]);
        dot += v * e;
        obs2 += v * v;
        env2 += e * e;
    }
    if obs2 <= 0.0 || env2 <= 0.0 {
        return 0.0;
    }
    let amplitude = dot / env2;
    let cos2 = dot * dot / (obs2 * env2);
    (amplitude * cos2) as f32
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/// The weighted median of `values`; `None` when the weights sum to nothing.
fn weighted_median(values: &mut [(f64, f64)]) -> Option<f64> {
    let total: f64 = values.iter().map(|v| v.1).sum();
    if !positive(total) {
        return None;
    }
    values.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cum = 0.0;
    for &(v, w) in values.iter() {
        cum += w;
        if cum >= 0.5 * total {
            return Some(v);
        }
    }
    values.last().map(|v| v.0)
}

/// The amplitude of `envelope` in the isotope `areas`: the median of the area-to-envelope
/// ratios of the isotopes, each weighted by its share of the envelope. With an envelope that
/// sums to one, the amplitude is the summed area of a clean feature.
///
/// The median is not moved by the isotopes another ion adds signal to, nor by the weak ones
/// that are below the detection limit and read zero, as long as either kind holds less than
/// half of the envelope. A least-squares fit that leaves out isotopes in excess was tried
/// first: it trims on one side only, so noise pulls it down, and the more the weaker the
/// feature.
pub fn envelope_amplitude(areas: &[f64], envelope: &[f64]) -> f64 {
    let mut ratios: Vec<(f64, f64)> = areas
        .iter()
        .zip(envelope)
        .filter(|(_, &e)| e > 0.0)
        .map(|(&a, &e)| (a / e, e))
        .collect();
    weighted_median(&mut ratios).unwrap_or(0.0)
}

struct Extraction {
    first: usize,
    rt: Vec<f64>,
    traces: Vec<Vec<f32>>,
    signal: Vec<f32>,
}

/// The isotope traces of `target` at `mono_mz` over its extraction window and their pattern
/// signal; `None` when the window holds no scan.
fn extract(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    mono_mz: f64,
    params: &LfqParams,
) -> Option<Extraction> {
    let envelope = &target.envelope;
    if envelope.is_empty() {
        return None;
    }
    let z = f64::from(target.charge.max(1));
    let window = index.scan_window(
        target.anchor_rt - params.rt_window_s,
        target.anchor_rt + params.rt_window_s,
    );
    if window.is_empty() {
        return None;
    }
    let rt: Vec<f64> = window.clone().map(|i| index.rt(i)).collect();
    let traces: Vec<Vec<f32>> = (0..envelope.len())
        .map(|k| {
            let mz = mono_mz + k as f64 * ISOTOPE / z;
            index.xic(mz, params.tol.as_da(mz), window.clone())
        })
        .collect();
    let signal = (0..rt.len())
        .map(|i| pattern_signal(&traces, envelope, i))
        .collect();
    Some(Extraction {
        first: window.start,
        rt,
        traces,
        signal,
    })
}

/// The retention times, in seconds, and the pattern signal of `target` over its extraction
/// window.
pub fn pattern_trace(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    params: &LfqParams,
) -> Option<(Vec<f64>, Vec<f32>)> {
    extract(index, target, target.mono_mz, params).map(|e| (e.rt, e.signal))
}

/// The standard deviation, in seconds, of the elution peak in a pattern trace, from its
/// autocorrelation on a grid of `step_s` seconds.
///
/// The autocorrelation of a Gaussian peak of standard deviation `s` at lag `t` is
/// `exp(-t^2 / (4 s^2))`. Noise that is independent between scans adds to lag zero only, so
/// the lags are taken relative to lag one: with `k` the lag, in grid steps, at which the
/// autocorrelation is half of that at one step, `s = step * sqrt((k^2 - 1) / (4 ln 2))`.
/// `None` when the trace is shorter than `MIN_ACF_POINTS` or longer than `MAX_ACF_POINTS`
/// grid steps, holds no signal, or its autocorrelation does not fall to half within half of
/// the trace.
pub fn elution_sd_s(rt: &[f64], signal: &[f32], step_s: f64) -> Option<f64> {
    let (&first, &last) = (rt.first()?, rt.last()?);
    if rt.len() != signal.len() || !positive(step_s) || !positive(last - first) {
        return None;
    }
    let steps = ((last - first) / step_s).floor();
    if steps >= MAX_ACF_POINTS as f64 {
        return None;
    }
    let n = steps as usize + 1;
    if n < MIN_ACF_POINTS {
        return None;
    }
    let mut y = Vec::with_capacity(n);
    let mut j = 0;
    for i in 0..n {
        let t = first + i as f64 * step_s;
        while j + 2 < rt.len() && rt[j + 1] < t {
            j += 1;
        }
        let (t0, t1) = (rt[j], rt[j + 1]);
        let w = if t1 > t0 {
            ((t - t0) / (t1 - t0)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        y.push(f64::from(signal[j]) * (1.0 - w) + f64::from(signal[j + 1]) * w);
    }
    let at = |k: usize| -> f64 { y[..n - k].iter().zip(&y[k..]).map(|(a, b)| a * b).sum() };
    let one = at(1);
    if !positive(one) {
        return None;
    }
    let mut previous = 1.0;
    for k in 2..=n / 2 {
        let r = at(k) / one;
        if r <= ACF_HALF {
            let crossing = (k - 1) as f64 + (previous - ACF_HALF) / (previous - r);
            let sd = step_s * ((crossing * crossing - 1.0) / (4.0 * std::f64::consts::LN_2)).sqrt();
            return positive(sd).then_some(sd);
        }
        previous = r;
    }
    None
}

/// How the elution peak of a feature is looked for and bounded.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PeakSearch {
    /// The standard deviation, in seconds, of the Gaussian prior on the apex around the anchor.
    pub prior_sd_s: f64,
    /// The standard deviation, in seconds, of an elution peak of the run.
    pub peak_sd_s: f64,
    /// How the run records a signal near the detection limit of a scan.
    pub detection: Detection,
}

/// The peak around `apex`: to either side as far as `reach_s` seconds, or to a valley before
/// that: the scan after which the smoothed signal, having fallen below `VALLEY_DEPTH` of
/// the apex, rises above `VALLEY_RISE` times its lowest value since the apex.
///
/// The reach is the same for every feature of a run. Bounds read from the feature's own
/// profile, as half-widths of its smoothed signal, are narrower for a weak feature, whose
/// flanks are lost in noise first, and its area then falls faster than its amount.
fn bounds(rt: &[f64], smooth: &[f32], apex: usize, reach_s: f64) -> PeakBounds {
    let apex_height = smooth[apex];
    let extend = |dir: isize| -> usize {
        let mut i = apex;
        let mut lowest = apex_height;
        loop {
            let next = i as isize + dir;
            if next < 0 || next >= rt.len() as isize {
                return i;
            }
            let next = next as usize;
            if (rt[next] - rt[apex]).abs() > reach_s {
                return i;
            }
            let v = smooth[next];
            if lowest < VALLEY_DEPTH * apex_height && v > VALLEY_RISE * lowest {
                return i;
            }
            lowest = lowest.min(v);
            i = next;
        }
    };
    PeakBounds {
        apex,
        left: extend(-1),
        right: extend(1),
    }
}

/// The complementary error function of Numerical Recipes (fractional error below 1.2e-7) at
/// `x >= 0`, as `t` and the exponent beside `-x^2`: `erfc(x) = t * exp(-x^2 + poly)`.
fn erfc_parts(x: f64) -> (f64, f64) {
    let t = 1.0 / (1.0 + 0.5 * x);
    let poly = -1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87 + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    (t, poly)
}

/// The logarithm of the standard normal distribution function at `z`, finite far into the
/// lower tail.
fn log_normal_cdf(z: f64) -> f64 {
    let x = z.abs() / std::f64::consts::SQRT_2;
    let (t, poly) = erfc_parts(x);
    if z < 0.0 {
        (0.5 * t).ln() - x * x + poly
    } else {
        (-0.5 * t * (-x * x + poly).exp()).ln_1p()
    }
}

/// How a run records a signal near the detection limit of a scan (`Ms1RunIndex::detection_limit`):
/// a centroid whose mean intensity is `x` detection limits is recorded with probability
/// `floor + (1 - floor - dropout) * Phi((ln x - ln threshold) / noise)`. The intensity an ion
/// gives is log-normal around its mean with standard deviation `noise`, and is recorded above
/// `threshold` detection limits; `floor` is the share recorded whatever the ion gives,
/// because another ion has a centroid within the tolerance, and `dropout` the share missed
/// however strong the ion is, as when its centroid falls outside the tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Detection {
    pub floor: f64,
    pub threshold: f64,
    pub noise: f64,
    pub dropout: f64,
}

impl Detection {
    fn recorded(&self, x: f64) -> f64 {
        let z = (x.ln() - self.threshold.ln()) / self.noise;
        self.floor + (1.0 - self.floor - self.dropout) * log_normal_cdf(z).exp()
    }

    /// The logarithm of the probability that a centroid of mean intensity `x` detection
    /// limits is missed, finite however strong it is when `dropout` is above zero.
    fn log_missed(&self, x: f64) -> f64 {
        let keep = (1.0 - self.floor - self.dropout).max(f64::MIN_POSITIVE);
        let below = log_normal_cdf(-(x.ln() - self.threshold.ln()) / self.noise);
        if self.dropout > 0.0 {
            self.dropout.ln() + (keep / self.dropout * below.exp()).ln_1p()
        } else {
            keep.ln() + below
        }
    }
}

/// Isotope intensities predicted near the detection limit, recorded or missed, counted on a
/// grid of `DETECTION_STEP_LIMITS` over the predicted intensity in detection limits.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectionCounts {
    recorded: Vec<u32>,
    missed: Vec<u32>,
}

impl Default for DetectionCounts {
    fn default() -> Self {
        let n = (DETECTION_REACH_LIMITS / DETECTION_STEP_LIMITS).round() as usize;
        Self {
            recorded: vec![0; n],
            missed: vec![0; n],
        }
    }
}

impl DetectionCounts {
    /// Counts the isotopes of `target` around its anchor: in every scan where the strongest
    /// isotope of the envelope is at least `REFERENCE_MIN_LIMITS` detection limits high, it
    /// predicts each other isotope through the envelope, which needs no model of the elution
    /// peak, and the scan has recorded that isotope or not.
    pub fn count(&mut self, index: &Ms1RunIndex, target: &LfqTarget, params: &LfqParams) {
        let Some(Extraction { first, traces, .. }) = extract(index, target, target.mono_mz, params)
        else {
            return;
        };
        let envelope = &target.envelope;
        let Some((top, &top_share)) = envelope
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
        else {
            return;
        };
        if !positive(top_share) {
            return;
        }
        for i in 0..traces[top].len() {
            let limit = f64::from(index.detection_limit(first + i));
            let reference = f64::from(traces[top][i]);
            if !positive(limit) || reference < REFERENCE_MIN_LIMITS * limit {
                continue;
            }
            for (k, &share) in envelope.iter().enumerate() {
                let x = reference * share / top_share / limit;
                if k == top || !(0.0..DETECTION_REACH_LIMITS).contains(&x) {
                    continue;
                }
                let bin = ((x / DETECTION_STEP_LIMITS) as usize).min(self.recorded.len() - 1);
                if traces[k][i] > 0.0 {
                    self.recorded[bin] += 1;
                } else {
                    self.missed[bin] += 1;
                }
            }
        }
    }

    pub fn merge(&mut self, other: &Self) {
        for (a, b) in self.recorded.iter_mut().zip(&other.recorded) {
            *a += b;
        }
        for (a, b) in self.missed.iter_mut().zip(&other.missed) {
            *a += b;
        }
    }

    /// The detection curve of greatest likelihood on the grid; `None` with fewer than
    /// `MIN_DETECTION_COUNTS` recorded or missed predictions.
    pub fn fit(&self) -> Option<Detection> {
        let total = |v: &[u32]| v.iter().sum::<u32>();
        if total(&self.recorded) < MIN_DETECTION_COUNTS
            || total(&self.missed) < MIN_DETECTION_COUNTS
        {
            return None;
        }
        let likelihood = |d: &Detection| -> f64 {
            (0..self.recorded.len())
                .map(|b| {
                    let p = d.recorded((b as f64 + 0.5) * DETECTION_STEP_LIMITS);
                    f64::from(self.recorded[b]) * p.max(f64::MIN_POSITIVE).ln()
                        + f64::from(self.missed[b]) * (1.0 - p).max(f64::MIN_POSITIVE).ln()
                })
                .sum()
        };
        let lowest = DETECTION_STEP_LIMITS.ln();
        let highest = DETECTION_REACH_LIMITS.ln();
        let mut centre = [0.5, 0.5 * (lowest + highest), 1.5, 0.25];
        let mut half = [0.5, 0.5 * (highest - lowest), 1.5, 0.25];
        let mut best = (f64::NEG_INFINITY, centre);
        let n = DETECTION_FIT_POINTS;
        let at = |c: f64, h: f64, s: f64, i: usize| c - h + i as f64 * s;
        for _ in 0..FIT_ROUNDS {
            let step = half.map(|h| 2.0 * h / n as f64);
            for i in 0..=n {
                for j in 0..=n {
                    for k in 0..=n {
                        for l in 0..=n {
                            let v = [
                                at(centre[0], half[0], step[0], i),
                                at(centre[1], half[1], step[1], j),
                                at(centre[2], half[2], step[2], k),
                                at(centre[3], half[3], step[3], l),
                            ];
                            if v[0] < 0.0 || v[3] < 0.0 || v[0] + v[3] >= 1.0 || v[2] <= 0.0 {
                                continue;
                            }
                            let d = Detection {
                                floor: v[0],
                                threshold: v[1].exp(),
                                noise: v[2],
                                dropout: v[3],
                            };
                            let value = likelihood(&d);
                            if value > best.0 {
                                best = (value, v);
                            }
                        }
                    }
                }
            }
            centre = best.1;
            half = step.map(|s| 2.0 * s);
        }
        let [floor, log_threshold, noise, dropout] = best.1;
        (best.0.is_finite() && positive(noise)).then_some(Detection {
            floor,
            threshold: log_threshold.exp(),
            noise,
            dropout,
        })
    }
}

/// The area of one isotope trace over `peak`: the amplitude of a Gaussian of standard
/// deviation `sd_s` at the apex, times its area within the bounds, fitted so that a scan
/// without a centroid counts as a value that `detection` would not have recorded rather than
/// as zero (a censored, or Tobit, fit). A recorded scan counts by its deviation from the
/// Gaussian, with the noise of an intensity at the detection threshold of the scan.
fn censored_area(
    rt: &[f64],
    trace: &[f32],
    limits: &[f64],
    peak: PeakBounds,
    sd_s: f64,
    detection: Detection,
) -> f64 {
    if !positive(sd_s)
        || !positive(detection.noise)
        || !positive(detection.threshold)
        || peak.right >= trace.len()
        || peak.left > peak.right
    {
        return 0.0;
    }
    let apex_rt = rt[peak.apex];
    let shape: Vec<(f64, f64, f64)> = (peak.left..=peak.right)
        .filter(|&i| positive(limits[i]))
        .map(|i| {
            let dz = (rt[i] - apex_rt) / sd_s;
            ((-0.5 * dz * dz).exp(), f64::from(trace[i]), limits[i])
        })
        .collect();
    let recorded: Vec<f64> = shape
        .iter()
        .filter(|&&(g, y, _)| y > 0.0 && g > 0.0)
        .map(|&(g, y, _)| y / g)
        .collect();
    let (Some(lo), Some(hi)) = (
        recorded.iter().copied().reduce(f64::min),
        recorded.iter().copied().reduce(f64::max),
    ) else {
        return 0.0;
    };
    let likelihood = |u: f64| -> f64 {
        let a = u.exp();
        shape
            .iter()
            .map(|&(g, y, limit)| {
                let cut = detection.threshold * limit;
                if y > 0.0 {
                    let s = detection.noise * cut;
                    -0.5 * ((y - a * g) / s).powi(2)
                } else {
                    detection.log_missed(a * g / limit)
                }
            })
            .sum()
    };
    let n = AMPLITUDE_FIT_POINTS;
    let mut centre = 0.5 * (lo.ln() + hi.ln());
    let mut half = 0.5 * (hi.ln() - lo.ln()) + 4.0 * detection.noise;
    let mut best = (f64::NEG_INFINITY, centre);
    for _ in 0..FIT_ROUNDS {
        let step = 2.0 * half / n as f64;
        for i in 0..=n {
            let u = centre - half + i as f64 * step;
            let l = likelihood(u);
            if l > best.0 {
                best = (l, u);
            }
        }
        centre = best.1;
        half = 2.0 * step;
    }
    let gauss: Vec<f32> = rt
        .iter()
        .map(|&t| {
            let dz = (t - apex_rt) / sd_s;
            (-0.5 * dz * dz).exp() as f32
        })
        .collect();
    best.1.exp() * integrate(rt, &gauss, peak.left, peak.right)
}

/// The feature of `target` at `mono_mz` (the target's own m/z, or a shifted one for a decoy).
///
/// The apex is the local maximum of the smoothed pattern signal next to the scan where that
/// signal times a Gaussian prior around the anchor, of standard deviation
/// `search.prior_sd_s` seconds, is largest. The peak is integrated `BOUND_PEAK_SDS` times
/// `search.peak_sd_s` to either side of it, or to a valley before that; a peak of one scan has
/// no duration to integrate and gives no feature. Every isotope of
/// `target.envelope` is traced; `params.n_isotopes` and
/// `params.min_mono_share` are not read. `area` is the envelope amplitude, over
/// `target.isotope_share`, in the censored isotope areas (`censored_area` with
/// `search.detection`); `isotope_areas` are the recorded ones (the trace integrated over the
/// bounds), which `cosine` compares with the envelope, so that the check of the isotope
/// pattern is of what was recorded and not of the model; `apex_intensity` is the smoothed
/// pattern signal at the apex.
pub fn quantify_envelope(
    index: &Ms1RunIndex,
    target: &LfqTarget,
    mono_mz: f64,
    params: &LfqParams,
    search: PeakSearch,
) -> Option<FeatureQuant> {
    let prior_sd_s = search.prior_sd_s;
    let envelope = &target.envelope;
    let Extraction {
        first,
        rt,
        traces,
        signal,
    } = extract(index, target, mono_mz, params)?;
    let smooth = match params.gaussian_width_s {
        Some(width) => gaussian_smooth(&rt, &signal, width),
        None => savitzky_golay5(&signal),
    };
    let sd = prior_sd_s.max(f64::MIN_POSITIVE);
    let weighted = |i: usize| {
        let dz = (rt[i] - target.anchor_rt) / sd;
        f64::from(smooth[i].max(0.0)) * (-0.5 * dz * dz).exp()
    };
    let start = (0..rt.len())
        .max_by(|&a, &b| weighted(a).total_cmp(&weighted(b)).then(b.cmp(&a)))
        .filter(|&i| weighted(i) > 0.0)?;
    let apex = find_peak(&smooth, start, params.max_apex_climb)?.apex;
    let peak = bounds(&rt, &smooth, apex, BOUND_PEAK_SDS * search.peak_sd_s);
    let apex_intensity = smooth[peak.apex];
    if apex_intensity <= 0.0 || peak.left == peak.right {
        return None;
    }
    let limits: Vec<f64> = (0..rt.len())
        .map(|i| f64::from(index.detection_limit(first + i)))
        .collect();
    let censored: Vec<f64> = traces
        .iter()
        .map(|t| censored_area(&rt, t, &limits, peak, search.peak_sd_s, search.detection))
        .collect();
    let amplitude = envelope_amplitude(&censored, envelope);
    let isotope_areas: Vec<f64> = traces
        .iter()
        .map(|t| integrate(&rt, t, peak.left, peak.right))
        .collect();
    if !positive(amplitude) || !positive(target.isotope_share) {
        return None;
    }
    let n_found = isotope_areas.iter().filter(|a| **a > 0.0).count();
    Some(FeatureQuant {
        apex_rt: rt[peak.apex],
        rt_start: rt[peak.left],
        rt_stop: rt[peak.right],
        area: amplitude / target.isotope_share,
        apex_intensity,
        cosine: cosine(&isotope_areas, envelope) as f32,
        isotope_areas,
        n_isotopes_found: n_found as u32,
        rt_delta_s: rt[peak.apex] - target.anchor_rt,
        n_scans: (peak.right - peak.left + 1) as u32,
    })
}

#[cfg(test)]
#[path = "envelope/tests/envelope.rs"]
mod tests;
