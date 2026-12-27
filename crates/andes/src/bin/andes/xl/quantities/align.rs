//! Retention-time alignment of the runs of a cross-link experiment and the transfers it
//! allows. The anchors are the linear peptides identified in the same spectra and the
//! elution groups of the cross-links: cross-links alone are too few to align a run, and the
//! linear peptides of the same injection elute on the same gradient. Every anchor enters
//! with the apex of its MS1 feature, not the time of its MS2 spectrum, which is taken
//! anywhere along the elution. `quant::align` fits the runs jointly.
//!
//! The runs are aligned twice. The first fit, on the linear peptides alone, gives the common
//! time scale on which the cross-link features are grouped; the second adds the groups as
//! anchors and predicts where each is found in the runs that lack it. Where the linear
//! peptides are too few to align every run, as for a small protein, the first fit also takes
//! the cross-link features by the sites and charge their matches name.

use std::collections::{BTreeMap, BTreeSet};

use model::mass::PROTON;
use model::peptide::Peptide;
use model::spectrum::Spectrum;
use model::stats::{median_mut, Even, MAD_TO_SD};
use quant::align::{align, AlignParams, Alignment, Observation, RunMap};
use search::fragments::index::index_order_mass;
use search::tdc::{qvalues, ScoredLabel};
use search::PreparedSearch;

use super::groups::{Group, Peak};
use super::library::{peptide_formula, traced_envelope, Library};
use super::measure::Transfer;
use super::{Search, ENVELOPE_ISOTOPES};
use crate::quant::run::RunMs1;

/// A linear peptide is an anchor when its best match in a run is a target at or below this
/// q-value of the run's target-decoy competition.
const LINEAR_ANCHOR_Q: f64 = 0.01;
/// Spectra searched for linear anchors at a time, in order of precursor mass. The candidates
/// of a chunk's precursor windows are expanded once and kept while the chunk is searched, so a
/// chunk over a narrow mass range keeps them few.
const LINEAR_CHUNK: usize = 1024;

/// The anchors a run needs to be aligned, as `quant::align` sets it.
pub(super) const MIN_ANCHORS: usize = 50;
/// The anchors with a consensus time that a run left out of the joint fit needs to be placed
/// by a straight line. The median of the pairwise slopes withstands up to 29 % wrong anchors,
/// so ten anchors leave room for two.
pub(super) const MIN_LINE_ANCHORS: usize = 10;

fn params() -> AlignParams {
    AlignParams {
        min_anchors: MIN_ANCHORS,
        ..AlignParams::default()
    }
}

/// A linear peptide ion: its peptidoform (with the target or decoy bit) and charge.
pub(super) type LinearKey = (u64, u8);

/// A confident linear peptide ion of one run.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct LinearAnchor {
    pub(super) key: LinearKey,
    /// The retention times of its confident matches, in seconds, each with the FAIMS voltage of
    /// its spectrum (`None` without FAIMS), the best match first. An
    /// abundant peptide is fragmented again and again along a tail of minutes, so its
    /// anchor is the largest feature at any of them, not the feature at the best match.
    pub(super) rts: Vec<(f64, Option<f32>)>,
    pub(super) mono_mz: f64,
    pub(super) charge: u8,
    /// The traced isotopes, summing to one.
    pub(super) envelope: Vec<f64>,
}

/// Whether a peptide has no variable modification. A variable modification, such as the
/// mono-link of the cross-linker, can sit on another residue of the peptide: the positional
/// isomers have one mass and elute apart, so a match of one can be the feature of another,
/// and the peptide is no anchor.
fn has_one_form(peptide: &Peptide) -> bool {
    peptide
        .residues
        .iter()
        .all(|aa| aa.mod_.is_none_or(|m| m.fixed))
}

/// The top match of one spectrum in the search for linear anchors: its ion, score, whether
/// it is a decoy, and its candidate.
struct LinearTop {
    key: LinearKey,
    score: f32,
    is_decoy: bool,
    candidate: u32,
}

/// The top linear match of each of `spectra` with a finite retention time, in their order;
/// `None` for a spectrum without a match or a retention time. The spectra are searched in
/// order of precursor mass, so the precursor windows of a chunk are close together and their
/// candidates are expanded once per chunk; a spectrum's matches do not depend on the other
/// spectra of its chunk. The spectrum indices the queues record are positions in the chunk;
/// nothing here reads them.
fn linear_tops(prepared: &PreparedSearch<'_>, spectra: &[Spectrum]) -> Vec<Option<LinearTop>> {
    let mut order: Vec<usize> = (0..spectra.len())
        .filter(|&i| spectra[i].rt_seconds.is_some_and(f64::is_finite))
        .collect();
    let mass = |i: usize| index_order_mass(&spectra[i]);
    order.sort_by(|&a, &b| mass(a).total_cmp(&mass(b)).then(a.cmp(&b)));
    let mut tops: Vec<Option<LinearTop>> = (0..spectra.len()).map(|_| None).collect();
    for chunk in order.chunks(LINEAR_CHUNK) {
        let batch: Vec<Spectrum> = chunk.iter().map(|&i| spectra[i].clone()).collect();
        let queues = prepared.run_chunk_for_top(&batch, 0, prepared.params);
        for (&i, queue) in chunk.iter().zip(queues) {
            tops[i] = queue.peek_top().map(|top| LinearTop {
                key: (top.tie_key, top.charge_used),
                score: top.score,
                is_decoy: prepared.candidate_is_decoy(top.primary_candidate_idx()),
                candidate: top.primary_candidate_idx(),
            });
        }
    }
    tops
}

/// The confident linear peptides of one run that have no variable modification, with the
/// retention times of their matches, and the number of spectra searched for them.
pub(super) fn linear_peptides(search: &Search<'_>, run: &RunMs1<'_>) -> (Vec<LinearAnchor>, usize) {
    let prepared = search.prepared;
    let spectra = search.spectra.get(run.span.clone()).unwrap_or(&[]);
    let materialized = prepared.materialized_len();
    let found = linear_tops(prepared, spectra);
    let searched = spectra
        .iter()
        .filter(|s| s.rt_seconds.is_some_and(f64::is_finite))
        .count();
    let mut tops: Vec<(LinearKey, (f64, Option<f32>), u32)> = Vec::new();
    let mut labels: Vec<ScoredLabel> = Vec::new();
    for (spec, top) in spectra.iter().zip(found) {
        let (Some(top), Some(rt)) = (top, spec.rt_seconds) else {
            continue;
        };
        tops.push((top.key, (rt, run.faims_cv(&spec.title)), top.candidate));
        labels.push(ScoredLabel {
            score: top.score,
            is_decoy: top.is_decoy,
        });
    }
    let q = qvalues(&labels);
    type Found = (f32, (f64, Option<f32>), u32);
    let mut matches: BTreeMap<LinearKey, Vec<Found>> = BTreeMap::new();
    for (((key, rt, candidate), label), q) in tops.into_iter().zip(&labels).zip(q) {
        if !label.is_decoy && q <= LINEAR_ANCHOR_Q {
            matches
                .entry(key)
                .or_default()
                .push((label.score, rt, candidate));
        }
    }
    let anchors = matches
        .into_iter()
        .filter_map(|(key, mut found)| {
            found.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1 .0.total_cmp(&b.1 .0)));
            let peptide = prepared.candidate_peptide(found[0].2);
            if !has_one_form(&peptide) {
                return None;
            }
            let charge = key.1.max(1);
            let (envelope, _) =
                traced_envelope(&peptide_formula(&peptide).envelope(ENVELOPE_ISOTOPES));
            Some(LinearAnchor {
                key,
                rts: found.iter().map(|f| f.1).collect(),
                mono_mz: peptide.mass() / f64::from(charge) + PROTON,
                charge,
                envelope,
            })
        })
        .collect();
    prepared.truncate_materialized(materialized);
    (anchors, searched)
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(super) struct Counts {
    pub(super) aligned_runs: usize,
    /// Of the aligned runs, those placed by a straight line through fewer than `MIN_ANCHORS`
    /// anchors.
    pub(super) line_runs: usize,
    /// Linear peptides with a feature in two or more runs.
    pub(super) linear_anchors: usize,
    /// Elution groups with a feature in two or more runs.
    pub(super) xl_anchors: usize,
}

pub(super) struct Aligned {
    pub(super) alignment: Alignment,
    pub(super) counts: Counts,
}

impl Aligned {
    /// The component of the alignment that `run` is on; `None` when it is not aligned.
    pub(super) fn component(&self, run: usize) -> Option<u32> {
        u16::try_from(run)
            .ok()
            .and_then(|r| self.alignment.component(r))
    }

    /// The apex `rt` of `run` on the common time scale; `None` when the run is not aligned.
    pub(super) fn time(&self, run: usize, rt: f64) -> Option<f64> {
        let t = self.alignment.maps.get(run)?.as_ref()?.invert(rt);
        t.is_finite().then_some(t)
    }

    /// The standard deviation, in seconds, of an anchor around the fit of its run: the
    /// median over the aligned runs; zero when no run is aligned.
    pub(super) fn residual_sd_s(&self) -> f64 {
        let mut per_run: Vec<f64> = self
            .alignment
            .residual_sd
            .iter()
            .flatten()
            .filter_map(|knots| {
                let mut sds: Vec<f64> = knots.iter().map(|k| k.1).collect();
                median_mut(&mut sds, Even::Upper)
            })
            .filter(|sd| sd.is_finite())
            .collect();
        median_mut(&mut per_run, Even::Upper).unwrap_or(0.0)
    }
}

/// The run and apex of the largest of `members`, per run.
fn largest_per_run(members: impl Iterator<Item = usize>, peaks: &[Peak]) -> BTreeMap<usize, f64> {
    let mut largest: BTreeMap<usize, usize> = BTreeMap::new();
    for i in members {
        largest
            .entry(peaks[i].run)
            .and_modify(|kept| {
                if peaks[i].area > peaks[*kept].area {
                    *kept = i;
                }
            })
            .or_insert(i);
    }
    largest
        .into_iter()
        .map(|(run, i)| (run, peaks[i].rt))
        .collect()
}

/// The apex of each elution group in each run that has it: of the largest member.
pub(super) fn group_apexes(groups: &[Group], peaks: &[Peak]) -> Vec<BTreeMap<usize, f64>> {
    groups
        .iter()
        .map(|group| largest_per_run(group.members.iter().copied(), peaks))
        .collect()
}

/// The apexes of the cross-link features by what their matches name: per link sites and ion,
/// the largest feature of each run. Such an anchor can stand for two site isomers that
/// elute apart, which the robust fit of the runs has to absorb; it is used only where the
/// linear peptides do not align the runs.
pub(super) fn identity_apexes(peaks: &[Peak], lib: &Library) -> Vec<BTreeMap<usize, f64>> {
    let mut by_identity: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (i, p) in peaks.iter().enumerate() {
        by_identity
            .entry((lib.matches[p.matched].sites, p.ion))
            .or_default()
            .push(i);
    }
    by_identity
        .into_values()
        .map(|members| largest_per_run(members.into_iter(), peaks))
        .collect()
}

/// Aligns the runs on the features of the linear peptides (`linear`, per run) that at least
/// two runs share and on cross-link anchors (`xl`: per anchor, its apex in each run that has
/// it), which may be none. The cross-link anchors are the first precursors of the alignment,
/// in their order.
pub(super) fn fit(
    xl: &[BTreeMap<usize, f64>],
    linear: &[BTreeMap<LinearKey, f64>],
    n_runs: usize,
) -> Aligned {
    let n_xl = xl.len();
    let mut obs: Vec<Observation> = Vec::new();
    let mut xl_anchors = 0;
    for (g, apexes) in xl.iter().enumerate() {
        xl_anchors += usize::from(apexes.len() >= 2);
        obs.extend(apexes.iter().map(|(&run, &rt)| Observation {
            precursor: g as u32,
            run: run as u16,
            rt,
        }));
    }
    let mut seen: BTreeMap<LinearKey, usize> = BTreeMap::new();
    for peptides in linear {
        for key in peptides.keys() {
            *seen.entry(*key).or_insert(0) += 1;
        }
    }
    let shared: BTreeMap<LinearKey, u32> = seen
        .into_iter()
        .filter(|(_, n)| *n >= 2)
        .enumerate()
        .map(|(i, (key, _))| (key, (n_xl + i) as u32))
        .collect();
    for (run, peptides) in linear.iter().enumerate() {
        for (key, &rt) in peptides {
            if let Some(&id) = shared.get(key) {
                obs.push(Observation {
                    precursor: id,
                    run: run as u16,
                    rt,
                });
            }
        }
    }
    let joint = align(&obs, n_xl + shared.len(), n_runs, &params());
    let jointly = joint.maps.iter().flatten().count();
    let alignment = place_thin_runs(joint, &obs, n_xl + shared.len());
    let aligned_runs = alignment.maps.iter().flatten().count();
    let counts = Counts {
        aligned_runs,
        line_runs: aligned_runs - jointly,
        linear_anchors: shared.len(),
        xl_anchors,
    };
    Aligned { alignment, counts }
}

/// The line through `pairs` that a few wrong pairs do not move: the median of the slopes
/// between all pairs of points (Theil-Sen), and the median intercept at that slope.
fn robust_line(pairs: &[(f64, f64)]) -> Option<(f64, f64)> {
    let mut slopes: Vec<f64> = pairs
        .iter()
        .enumerate()
        .flat_map(|(i, a)| {
            pairs[i + 1..]
                .iter()
                .map(move |b| (b.1 - a.1) / (b.0 - a.0))
        })
        .filter(|slope| slope.is_finite())
        .collect();
    let slope = median_mut(&mut slopes, Even::Mean)?;
    let mut intercepts: Vec<f64> = pairs.iter().map(|&(t, rt)| rt - slope * t).collect();
    Some((median_mut(&mut intercepts, Even::Mean)?, slope))
}

/// Per component of the aligned runs, the time of each anchor on that component's own scale:
/// the median of its apexes in the component's runs mapped back through their maps, as
/// `quant::align` estimates a consensus within a component. Two components can share anchors
/// without being joined, and the consensus of `Alignment` is that of one of them, so a run
/// placed in a component is fitted on that component's times alone.
fn component_times(runs: &[quant::align::RunAlignment]) -> BTreeMap<u32, BTreeMap<u32, f64>> {
    let mut mapped: BTreeMap<u32, BTreeMap<u32, Vec<f64>>> = BTreeMap::new();
    for run in runs {
        let (Some(c), Some(map)) = (run.component, run.map.as_ref()) else {
            continue;
        };
        for &(p, rt) in &run.observations {
            let t = map.invert(rt);
            if t.is_finite() {
                mapped.entry(c).or_default().entry(p).or_default().push(t);
            }
        }
    }
    mapped
        .into_iter()
        .map(|(c, anchors)| {
            let times = anchors
                .into_iter()
                .filter_map(|(p, mut ts)| Some((p, median_mut(&mut ts, Even::Mean)?)))
                .collect();
            (c, times)
        })
        .collect()
}

/// Places each run that the joint fit left out for having fewer than `MIN_ANCHORS` anchors
/// on the common time scale by a straight line (`line_on`) through its anchors whose time a
/// component of aligned runs gives (`component_times`), as `placement` chooses the component.
/// A run of few identifications, such as the lowest load of a dilution, is then grouped and
/// transferred into like the others.
fn place_thin_runs(alignment: Alignment, obs: &[Observation], n_precursors: usize) -> Alignment {
    let mut runs = alignment.runs();
    let scales = component_times(&runs);
    let mut size: BTreeMap<u32, usize> = BTreeMap::new();
    for c in runs.iter().filter_map(|run| run.component) {
        *size.entry(c).or_insert(0) += 1;
    }
    let mut by_run: BTreeMap<usize, Vec<(u32, f64)>> = BTreeMap::new();
    for o in obs.iter().filter(|o| o.rt.is_finite()) {
        by_run
            .entry(usize::from(o.run))
            .or_default()
            .push((o.precursor, o.rt));
    }
    let fit = params();
    let mut placed = false;
    for (r, run) in runs.iter_mut().enumerate() {
        if run.map.is_some() {
            continue;
        }
        let Some(own) = by_run.remove(&r) else {
            continue;
        };
        let Some((component, line)) = placement(&own, &scales, &size, fit.floor_s(r)) else {
            continue;
        };
        run.map = Some(line.map);
        run.residual_sd = Some(line.residual_sd);
        run.component = Some(component);
        run.anchors = line.anchors;
        run.observations = own;
        placed = true;
    }
    if !placed {
        return alignment;
    }
    Alignment::from_runs(runs, n_precursors).unwrap_or(alignment)
}

/// The component of `scales` that a run of anchors `own` (precursor, apex) joins, and its line
/// there: the component it shares the most anchors with (on a tie, the one of more runs in
/// `size`, then the lower id), or the next of them when no line fits that one's times.
fn placement(
    own: &[(u32, f64)],
    scales: &BTreeMap<u32, BTreeMap<u32, f64>>,
    size: &BTreeMap<u32, usize>,
    floor_s: f64,
) -> Option<(u32, Line)> {
    let shared = |c: &u32| {
        own.iter()
            .filter(|(p, _)| scales.get(c).is_some_and(|t| t.contains_key(p)))
            .count()
    };
    let mut ranked: Vec<u32> = scales.keys().copied().collect();
    ranked.sort_by(|a, b| {
        shared(b)
            .cmp(&shared(a))
            .then(size.get(b).cmp(&size.get(a)))
            .then(a.cmp(b))
    });
    ranked
        .into_iter()
        .find_map(|c| Some((c, line_on(own, scales.get(&c)?, floor_s)?)))
}

/// The map of a run placed by a straight line.
struct Line {
    map: RunMap,
    residual_sd: Vec<(f64, f64)>,
    anchors: usize,
}

/// The straight line (`robust_line`) from the times `times` of a component to the apexes of
/// the anchors of `own` that it gives a time; `None` with fewer than `MIN_LINE_ANCHORS` of
/// them, or when no line with a positive slope fits. Its residual width is the scaled median
/// absolute residual of the line, at least `floor_s`, the floor of the joint fit.
fn line_on(own: &[(u32, f64)], times: &BTreeMap<u32, f64>, floor_s: f64) -> Option<Line> {
    let pairs: Vec<(f64, f64)> = own
        .iter()
        .filter_map(|&(p, rt)| Some((*times.get(&p)?, rt)))
        .collect();
    if pairs.len() < MIN_LINE_ANCHORS {
        return None;
    }
    let (intercept, slope) = robust_line(&pairs)?;
    let lo = pairs.iter().map(|p| p.0).fold(f64::INFINITY, f64::min);
    let hi = pairs.iter().map(|p| p.0).fold(f64::NEG_INFINITY, f64::max);
    if hi <= lo {
        return None;
    }
    let map = RunMap::from_parts(
        vec![lo, hi],
        vec![intercept + slope * lo, intercept + slope * hi],
        slope,
        slope,
    )
    .ok()?;
    let mut residuals: Vec<f64> = pairs
        .iter()
        .map(|&(t, rt)| (rt - intercept - slope * t).abs())
        .collect();
    let sd =
        median_mut(&mut residuals, Even::Mean).map_or(floor_s, |m| (MAD_TO_SD * m).max(floor_s));
    Some(Line {
        map,
        residual_sd: vec![(lo, sd), (hi, sd)],
        anchors: pairs.len(),
    })
}

/// Every ion of every elution group in every run where the group has no feature of that ion.
/// In a run where the group has a feature of another charge, the ion is looked for at that
/// apex; elsewhere at the retention time the alignment predicts for the group. The donor of an
/// ion is its largest feature in the group.
pub(super) fn transfers(
    groups: &[Group],
    peaks: &[Peak],
    aligned: &Aligned,
    n_runs: usize,
) -> Vec<Transfer> {
    let apexes = group_apexes(groups, peaks);
    let mut out = Vec::new();
    for (g, group) in groups.iter().enumerate() {
        let have: BTreeSet<(usize, usize)> = group
            .members
            .iter()
            .map(|&i| (peaks[i].ion, peaks[i].run))
            .collect();
        let mut donors: BTreeMap<usize, &Peak> = BTreeMap::new();
        for p in group.members.iter().map(|&i| &peaks[i]) {
            let donor = donors.entry(p.ion).or_insert(p);
            if p.area > donor.area {
                *donor = p;
            }
        }
        for run in 0..n_runs {
            let at = match apexes[g].get(&run) {
                Some(&rt) => Some((rt, 0.0)),
                None => aligned.alignment.predict(g as u32, run as u16),
            };
            let Some((rt, sd_s)) = at.filter(|(rt, sd)| rt.is_finite() && sd.is_finite()) else {
                continue;
            };
            for (&ion, donor) in &donors {
                if !have.contains(&(ion, run)) {
                    out.push(Transfer {
                        group: g,
                        ion,
                        run,
                        rt,
                        sd_s,
                        donor: donor.matched,
                    });
                }
            }
        }
    }
    out
}

#[cfg(test)]
#[path = "tests/align.rs"]
mod tests;
