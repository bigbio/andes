//! MS1 measurement of glycopeptide targets: the extracted isotope envelope, identified and
//! transferred measurements, and the monoisotopic area.

use std::collections::{BTreeSet, HashMap};

use quant::lfq::{quantify, quantify_decoy, FeatureQuant, LfqParams, LfqTarget};
use quant::ms1::Ms1RunIndex;
use rayon::prelude::*;

use super::{FeatureRow, Settings, Target, ISOTOPE_COVERAGE, MAX_ISOTOPES, MIN_ISOTOPES};
use crate::glyco::matching;
use crate::quant::run::RunMs1;

/// The isotopes to trace: from the monoisotopic one up to `ISOTOPE_COVERAGE` of the `full`
/// envelope, scaled to sum to 1.
pub(super) fn extracted_envelope(full: &[f64]) -> Vec<f64> {
    if full.is_empty() {
        return vec![1.0];
    }
    let total: f64 = full.iter().sum();
    let mut k = full.len();
    let mut cum = 0.0;
    for (i, &v) in full.iter().enumerate() {
        cum += v;
        if i + 1 >= MIN_ISOTOPES && cum >= ISOTOPE_COVERAGE * total {
            k = i + 1;
            break;
        }
    }
    let k = k.clamp(MIN_ISOTOPES, MAX_ISOTOPES).min(full.len());
    let mut env: Vec<f64> = full[..k].to_vec();
    let sum: f64 = env.iter().sum();
    if sum > 0.0 {
        for v in &mut env {
            *v /= sum;
        }
    }
    env
}

#[derive(Debug, Clone, Default)]
pub(super) struct Measurement {
    pub(super) feature: Option<FeatureQuant>,
    pub(super) decoy: Option<FeatureQuant>,
    pub(super) match_score: Option<f32>,
    pub(super) decoy_match: Option<f32>,
}

pub(super) fn measure(
    targets: &[Target],
    runs: &[RunMs1<'_>],
    settings: &Settings,
    phase: &str,
) -> Result<(usize, Vec<Measurement>), String> {
    measure_with(targets, runs, settings, phase, measure_identified)
}

pub(super) fn measure_identified(ms1: &Ms1RunIndex, t: &Target, params: &LfqParams) -> Measurement {
    let lfq = t.lfq_target();
    let params = LfqParams {
        n_isotopes: t.envelope.len(),
        rt_window_s: t.window_s,
        ..params.clone()
    };
    let mut feature = quantify(ms1, &lfq, &params);
    if let Some(f) = feature.as_mut() {
        f.area = mono_area(f, &lfq.envelope);
    }
    Measurement {
        feature,
        decoy: quantify_decoy(ms1, &lfq, &params),
        match_score: None,
        decoy_match: None,
    }
}

/// The MS1 scans of a run, one series per FAIMS voltage.
pub(super) struct Series(Vec<(Option<f32>, Ms1RunIndex)>);

impl Series {
    pub(super) fn load(run: &RunMs1<'_>) -> Result<Self, String> {
        run.load_series().map(Self::new)
    }

    fn new(mut series: Vec<(Option<f32>, Ms1RunIndex)>) -> Self {
        if let [(cv, whole)] = series.as_mut_slice() {
            *cv = whole.faims_voltages().first().copied();
        }
        Self(series)
    }

    /// The scans that hold an ion seen at FAIMS voltage `cv`: the series of that voltage, or
    /// the only one of the run unless its voltage is another. `None` when the run has several
    /// and none is `cv`.
    pub(super) fn at(&self, cv: Option<f32>) -> Option<&Ms1RunIndex> {
        match self.0.as_slice() {
            [(own, whole)] => (own.is_none() || cv.is_none() || *own == cv).then_some(whole),
            several => several
                .iter()
                .find(|(own, _)| cv.is_some() && *own == cv)
                .map(|(_, scans)| scans),
        }
    }
}

/// Measures every target in its run with `f`. The counts, returned and logged, leave out the
/// decoy peptides.
fn measure_with(
    targets: &[Target],
    runs: &[RunMs1<'_>],
    settings: &Settings,
    phase: &str,
    f: impl Fn(&Ms1RunIndex, &Target, &LfqParams) -> Measurement + Sync,
) -> Result<(usize, Vec<Measurement>), String> {
    let mut by_run: Vec<Vec<usize>> = vec![Vec::new(); runs.len()];
    for (i, t) in targets.iter().enumerate() {
        by_run[t.run_idx].push(i);
    }
    let mut slot: Vec<Option<Measurement>> = vec![None; targets.len()];
    let mut found = 0usize;
    for (ri, run) in runs.iter().enumerate() {
        if by_run[ri].is_empty() {
            continue;
        }
        let t0 = std::time::Instant::now();
        let series = Series::load(run).map_err(|e| format!("--glyco --lfq: {e}"))?;
        let part: Vec<(usize, Measurement)> = by_run[ri]
            .par_iter()
            .map(|&i| {
                let t = &targets[i];
                let measured = series.at(t.faims_cv).map(|ms1| f(ms1, t, &settings.params));
                (i, measured.unwrap_or_default())
            })
            .collect();
        let no_series = by_run[ri]
            .iter()
            .filter(|&&i| !targets[i].identity_decoy && series.at(targets[i].faims_cv).is_none())
            .count();
        let run_found = part
            .iter()
            .filter(|(i, m)| m.feature.is_some() && !targets[*i].identity_decoy)
            .count();
        found += run_found;
        log::info!(
            target: "glyco-quant",
            "{phase} {}: {} features in {} targets{}, {:.2}s",
            run.stem,
            run_found,
            by_run[ri]
                .iter()
                .filter(|&&i| !targets[i].identity_decoy)
                .count(),
            if no_series > 0 {
                format!(
                    " ({no_series} not quantified: the run has no MS1 scans at their FAIMS voltage)"
                )
            } else {
                String::new()
            },
            t0.elapsed().as_secs_f64()
        );
        for (i, m) in part {
            slot[i] = Some(m);
        }
    }
    Ok((
        found,
        slot.into_iter().map(Option::unwrap_or_default).collect(),
    ))
}

/// A donor's traces, to be looked for at the m/z of its glycopeptide and of the decoy twin.
pub(super) struct MatchReferences {
    pub(super) target: matching::Reference,
    pub(super) decoy: matching::Reference,
}

pub(super) fn build_match_references(
    rows: &[FeatureRow],
    transfers: &[Target],
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<HashMap<usize, MatchReferences>, String> {
    let mut by_run: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); runs.len()];
    for t in transfers {
        if let Some(d) = t.donor {
            by_run[rows[d].target.run_idx].insert(d);
        }
    }
    let mut refs: HashMap<usize, MatchReferences> = HashMap::new();
    for (ri, ids) in by_run.iter().enumerate() {
        if ids.is_empty() {
            continue;
        }
        let series =
            Series::load(&runs[ri]).map_err(|e| format!("--glyco --mbr match reference: {e}"))?;
        for &id in ids {
            let row = &rows[id];
            let Some(f) = &row.feature else {
                continue;
            };
            let t = &row.target;
            let Some(ms1) = series.at(t.faims_cv) else {
                continue;
            };
            let Some(target) = matching::Reference::build(
                ms1,
                t.mono_mz,
                t.charge,
                t.envelope.len(),
                f.apex_rt,
                t.window_s,
                f.rt_start,
                f.rt_stop,
                settings.params.tol,
            ) else {
                continue;
            };
            let decoy = target.at(t.mono_mz + settings.params.decoy_mz_shift);
            refs.insert(id, MatchReferences { target, decoy });
        }
    }
    Ok(refs)
}

pub(super) fn measure_transfers(
    targets: &[Target],
    refs: &HashMap<usize, MatchReferences>,
    runs: &[RunMs1<'_>],
    settings: &Settings,
) -> Result<(usize, Vec<Measurement>), String> {
    measure_with(targets, runs, settings, "transferred", |ms1, t, params| {
        let reference = t.donor.and_then(|d| refs.get(&d));
        let best = |r: &matching::Reference| {
            matching::best_match(ms1, r, r.window_start(t.anchor_rt), t.search_s, params.tol)
        };
        let matched = reference.and_then(|r| best(&r.target).zip(best(&r.decoy)));
        let (anchor, window) = matched
            .as_ref()
            .map_or((t.anchor_rt, t.window_s), |(m, _)| peak_window(m));
        let lfq = LfqTarget {
            anchor_rt: anchor,
            ..t.lfq_target()
        };
        let p = LfqParams {
            n_isotopes: t.envelope.len(),
            rt_window_s: window,
            ..params.clone()
        };
        let mut feature = quantify(ms1, &lfq, &p);
        if let Some(f) = feature.as_mut() {
            f.area = mono_area(f, &t.envelope);
        }
        let decoy = match &matched {
            Some((_, twin)) => {
                let (anchor_rt, rt_window_s) = peak_window(twin);
                quantify(
                    ms1,
                    &LfqTarget {
                        mono_mz: t.mono_mz + params.decoy_mz_shift,
                        anchor_rt,
                        ..t.lfq_target()
                    },
                    &LfqParams { rt_window_s, ..p },
                )
            }
            None => quantify_decoy(ms1, &lfq, &p),
        };
        Measurement {
            feature,
            decoy,
            match_score: matched.as_ref().map(|(m, _)| m.score),
            decoy_match: matched.as_ref().map(|(_, m)| m.score),
        }
    })
}

/// The centre and half-width of the extraction window of a match.
fn peak_window(m: &matching::Match) -> (f64, f64) {
    (0.5 * (m.start_rt + m.stop_rt), m.window_s)
}

fn mono_area(f: &FeatureQuant, envelope: &[f64]) -> f64 {
    match (f.isotope_areas.first(), envelope.first()) {
        (Some(&mono), Some(&share)) if share > 0.0 => mono / share,
        _ => 0.0,
    }
}
