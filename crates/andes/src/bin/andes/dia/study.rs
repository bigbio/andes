//! Study mode of `andes --dia`: cross-run columns over the pass-2 tables of every run.
//!
//! With `--quant-dir`, each per-run `andes --dia` process stores its pass-1 PIN and its pass-2
//! table in `<quant-dir>/dia_pass2/` (`<stem>.pin` and `<stem>.parquet`, the run's rescoring
//! settings in the table's metadata) instead of writing the precursor PIN, and reports its
//! pass-1 results. `andes quant finalize` on that directory gives every run's precursors the
//! cross-run columns of the other runs, then per run writes the precursor PIN (learned score,
//! cross-run and pass-2 columns, best pass-1 row), runs the native Percolator engine (with the
//! runs' storage budget when they were rescored natively) and the precursor-level q, and infers
//! the protein groups of all runs.
//!
//! With cross-run candidate transfer (`andes quant extract --run <stem>` for every run first,
//! see `dia_xfer`), each run's table is the one over its own and its transferred nominees,
//! the cross-run columns are computed over those tables, and the reported q is class-wise: one
//! precursor-level target-decoy competition among the run's own nominees and one among its
//! transferred nominees, so the q holds for each class a user filters (the counts under one
//! pooled competition are logged for comparison).
//!
//! Cross-run columns of a precursor (peptide string, charge, target or decoy) of run r, from
//! every other run o that nominated the same key (first row of the key in o's table):
//! - `xr_max`: the largest `p2_llr` of the other runs (the study's lowest `p2_llr`,
//!   [`absent_llr`], when none has the key);
//! - `xr_n`: the number of other runs where the key passed that run's search: its pass-1
//!   Percolator score at least the run's target score at q <= [`crate::dia::pass2::CONFIDENT_Q`]
//!   (targets and decoys by the same rule; [`store_run`] stores the passed keys);
//! - `xr_rtd`: |anchor - `p2_rtstar` of the row|, the anchor being the precursor's retention
//!   time in r expected from the other runs after alignment
//!   ([`crate::dia::transfer::anchors::study_anchors`]), capped at the run's [`rtd_cap`] (also
//!   the value when the precursor has no anchor).
//!
//! A decoy is keyed by its own (shuffled) peptide string, so it only ever meets the same decoy
//! in other runs, never its source target, and targets and decoys get the columns by the same
//! rule.
//!
//! Finalize also writes `<base>.dia_quant.parquet` (`output::dia::quantities`): every target
//! precursor of a run at reported q <= `--quant-fdr` with its pass-2 quantities, own and
//! transferred rows alike (one row per peptide and charge, the lowest q), nothing below it.
//! The fragment quantity is chosen across the study ([`study_fragment_quantities`]): of a
//! precursor's top predicted ions, the [`STUDY_QUANT_IONS`] with the highest median co-elution
//! correlation over its reported runs are summed (areas above background), the same ions in
//! every run; ions that are mostly another reported precursor's signal ([`shared_ions`]) are
//! ranked after the others. `quantity` is the [`DEFAULT_QUANTITY`] arm; `quantity_normalized` divides it by
//! the run's factor at the row's apex retention time. Over the precursors quantified in every
//! normalised run, a run's deviation is its log2 quantity minus the precursor's mean over those
//! runs; the run's log2 factor is the median deviation in each of B equal-count retention-time
//! bins, linearly interpolated between bin centres (B = 1: one median-level factor). B is
//! chosen from the data by two-fold cross-validation. The factors are then refitted over the
//! more stable half of those precursors, so precursors that change between conditions do not
//! pull them ([`normalisation`]). A
//! run that shares too few quantified precursors with the others (fewer than
//! [`normalisation::MIN_SHARED_PRECURSORS`] in every remaining run) is dropped from the shared set one at a
//! time, fewest shared first, and left unscaled.

use std::collections::{BTreeSet, HashMap, HashSet};
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher, Hash, Hasher};
use std::path::{Path, PathBuf};

use output::dia::pass2::{
    read_pass2, read_pass2_keys, read_pass2_meta, write_pass2_with, Pass2Keys, Pass2Table,
};
use output::dia::quantities::{write_dia_quant, DiaQuantRow};
use output::MemLimit;
use rayon::prelude::*;

mod normalisation;
mod shared_ions;
pub(crate) use normalisation::normalise;

/// Subdirectory of the quant directory with every DIA run's pass-1 PIN and pass-2 table.
pub(crate) const PASS2_DIR: &str = "dia_pass2";
/// Metadata key of the pass-2 table that holds the run's Percolator storage budget and
/// arguments.
pub(crate) const RESCORE_KEY: &str = "andes.dia.rescore";
/// Metadata key of the pass-2 table that holds the precursors that passed the run's search
/// ([`crate::dia::qvalue::passed_keys`]), one `Peptide, charge, decoy (0 or 1)` per line,
/// tab-separated and sorted.
pub(crate) const PASSED_KEY: &str = "andes.dia.passed";
/// Metadata key of the pass-2 table that holds the precursors interference removal took out of
/// pass 1, targets and decoys, one `FileName, Peptide, charge` per line, tab-separated and
/// sorted; empty when none were removed.
const REMOVED_KEY: &str = "andes.dia.removed";
/// Pass-2 parquet metadata key: the fragment m/z tolerance (ppm) the run's quantities were
/// traced with, for the study's shared-ion test ([`shared_ions::own_shares`]).
const FRAG_PPM_KEY: &str = "andes.dia.frag_ppm";
/// Names of the cross-run columns, in the order they enter the precursor PIN.
pub(crate) const XR_COLUMNS: [&str; 3] = ["xr_max", "xr_n", "xr_rtd"];
const LLR: &str = "p2_llr";
const RTSTAR: &str = "p2_rtstar";
/// Quantity arms of the DIA quantity table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum QuantArm {
    /// Summed area of the best co-eluting fragments (`quant_frag` of pass 2).
    Fragment,
    /// Area of the monoisotopic and M+1 MS1 traces (`quant_ms1` of pass 2).
    Ms1,
}
impl QuantArm {
    /// The arm's column in the DIA quantity table.
    pub(crate) fn column(self) -> &'static str {
        match self {
            QuantArm::Fragment => "quantity_frag",
            QuantArm::Ms1 => "quantity_ms1",
        }
    }
}
/// Every quantity arm, in table column order.
const QUANT_ARMS: [QuantArm; 2] = [QuantArm::Fragment, QuantArm::Ms1];
/// The arm reported as `quantity` (and normalised).
pub(crate) const DEFAULT_QUANTITY: QuantArm = QuantArm::Fragment;
/// Ions summed into a precursor's study fragment quantity: those with the highest median
/// co-elution correlation over its reported runs.
const STUDY_QUANT_IONS: usize = crate::dia::pass2::CO_ELUTING_IONS;
/// An ion whose median own share is below this is mostly another precursor's signal: the
/// majority of its expected area is not the precursor's.
const OWN_MAJORITY: f64 = 0.5;
/// Metadata key of the DIA quantity table naming the default arm.
const DEFAULT_ARM_KEY: &str = "andes.dia_quant.default";

/// A target row of a run's pass-2 table, kept for the quantity table until its q is known.
pub(crate) struct QuantCandidate {
    spec_id: String,
    peptide: String,
    charge: u8,
    proteins: String,
    transfer: bool,
    frag: Option<f64>,
    ms1: Option<f64>,
    /// Per-ion (area above background, co-elution correlation), predicted intensity order.
    ions: Vec<(f32, f32)>,
    /// Per-ion m/z and predicted intensity (NaN below pass-2 schema 1.4).
    ion_mz: Vec<f64>,
    ion_pred: Vec<f32>,
    /// Per-ion own share in the run's window mixture (NaN without one, and below schema 1.5).
    ion_own: Vec<f32>,
    place: Option<output::dia::pass2::QuantPlace>,
    /// Apex retention time in the run (`p2_rtstar`, minutes; NaN without one).
    rt_min: f32,
}

/// A reported row of the quantity table with its candidate's per-ion quantities.
pub(crate) struct Reported {
    pub(crate) row: DiaQuantRow,
    pub(crate) ions: Vec<(f32, f32)>,
    /// Own share of each ion in the run ([`shared_ions`]); empty means every ion is unshared.
    pub(crate) own: Vec<f32>,
    /// Own share of each ion in the run's window mixture; NaN or missing counts as 1.
    pub(crate) mix: Vec<f32>,
    /// m/z of each ion (NaN below pass-2 schema 1.4), the identity [`check_ion_identity`] checks.
    pub(crate) mz: Vec<f64>,
    pub(crate) rt_min: f32,
}

/// The target rows of a pass-2 table with their quantities.
pub(crate) fn quant_candidates(t: &Pass2Table) -> Vec<QuantCandidate> {
    let xfer = t.feature(crate::dia::pass2::XFER_COLUMN);
    let rt = t.feature(RTSTAR);
    let q = &t.quant_ions;
    (0..t.len())
        .filter(|&i| !t.decoy[i])
        .map(|i| QuantCandidate {
            spec_id: t.spec_id[i].clone(),
            peptide: t.peptide[i].clone(),
            charge: t.charge[i],
            proteins: t.proteins[i].clone(),
            transfer: xfer.is_some_and(|x| x[i] > 0.5),
            frag: t.quant_frag.get(i).copied().flatten(),
            ms1: t.quant_ms1.get(i).copied().flatten(),
            ions: q.row(i).map(|k| (q.area[k], q.corr[k])).collect(),
            ion_mz: q.row(i).map(|k| q.mz[k]).collect(),
            ion_pred: q.row(i).map(|k| q.pred[k]).collect(),
            ion_own: q.row(i).map(|k| q.own[k]).collect(),
            place: t.quant_place.get(i).copied().flatten(),
            rt_min: rt.map_or(f32::NAN, |v| v[i]),
        })
        .collect()
}

/// The rows of run `stem` at reported q <= `max_q` (`q` by PIN SpecId), one per peptide and
/// charge (lowest q, then the run's own row, then SpecId), sorted by peptide and charge; ion own
/// shares use the run's fragment extraction tolerance `frag_ppm`.
pub(crate) fn reported_rows(
    stem: &str,
    cands: &[QuantCandidate],
    q: &std::collections::HashMap<String, output::PercolatorPsm>,
    max_q: f64,
    frag_ppm: f64,
) -> Vec<Reported> {
    let mut best: std::collections::BTreeMap<(&str, u8), (f64, &QuantCandidate)> =
        std::collections::BTreeMap::new();
    for c in cands {
        let Some(p) = q.get(&c.spec_id) else {
            continue;
        };
        if p.q_value.is_nan() || p.q_value > max_q {
            continue;
        }
        let e = best.entry((c.peptide.as_str(), c.charge)).or_insert((p.q_value, c));
        let better = p
            .q_value
            .total_cmp(&e.0)
            .then(c.transfer.cmp(&e.1.transfer))
            .then(c.spec_id.cmp(&e.1.spec_id))
            .is_lt();
        if better {
            *e = (p.q_value, c);
        }
    }
    let chosen: Vec<(f64, &QuantCandidate)> = best.into_values().collect();
    let areas: Vec<Vec<f32>> = chosen.iter().map(|(_, c)| c.ions.iter().map(|&(a, _)| a).collect()).collect();
    let rows: Vec<shared_ions::RowIons> = chosen
        .iter()
        .zip(&areas)
        .map(|((_, c), area)| shared_ions::RowIons {
            place: c.place,
            area,
            mz: &c.ion_mz,
            pred: &c.ion_pred,
        })
        .collect();
    let own = shared_ions::own_shares(&rows, frag_ppm);
    drop(rows);
    drop(areas);
    chosen
        .into_iter()
        .zip(own)
        .map(|((q_value, c), own)| Reported {
            row: DiaQuantRow {
                filename: stem.to_string(),
                peptide: c.peptide.clone(),
                charge: c.charge,
                proteins: c.proteins.clone(),
                transfer: c.transfer,
                q_value,
                quantity: match DEFAULT_QUANTITY {
                    QuantArm::Fragment => c.frag,
                    QuantArm::Ms1 => c.ms1,
                },
                quantity_frag: c.frag,
                quantity_ms1: c.ms1,
                quantity_normalized: None,
            },
            ions: c.ions.clone(),
            own,
            mix: c.ion_own.clone(),
            mz: c.ion_mz.clone(),
            rt_min: c.rt_min,
        })
        .collect()
}

/// Checks that every row of a precursor (peptide, charge) lists the same ions in the same
/// order, by m/z, so that [`study_fragment_quantities`] can combine the runs by ion position.
/// The ions are a run's top predicted fragments; runs searched with different fragment
/// predictors (`--model`) can rank them differently. Rows without finite m/z (pass-2
/// schema below 1.4) are not checked.
pub(crate) fn check_ion_identity(rows: &[Reported]) -> Result<(), String> {
    let mut first: std::collections::HashMap<(&str, u8), &Reported> = std::collections::HashMap::new();
    for r in rows {
        if r.mz.is_empty() || r.mz.iter().any(|m| !m.is_finite()) {
            continue;
        }
        let e = first.entry((r.row.peptide.as_str(), r.row.charge)).or_insert(r);
        if e.mz != r.mz {
            return Err(format!(
                "precursor {}/{}: runs {} and {} quantify different predicted fragments (m/z {:?} \
                 and {:?}); finalize only runs searched with the same fragment predictor \
                 (--model) and andes version",
                r.row.peptide, r.row.charge, e.row.filename, r.row.filename, e.mz, r.mz
            ));
        }
    }
    Ok(())
}

/// Sets every row's fragment quantity (and `quantity` when it is the fragment arm) from its
/// per-ion areas (module doc): per precursor (peptide, charge), its ions ranked by the median
/// of their co-elution correlations over the rows that have them (predicted intensity order on
/// ties), ions that are mostly another precursor's signal last, and the first
/// [`STUDY_QUANT_IONS`] summed where their area is above 0 in the row. An ion is mostly another
/// precursor's when the median of its own share over the rows that have it is below
/// [`OWN_MAJORITY`] ([`shared_ions`]; a share without an estimate counts as 0). Each summed
/// area is scaled by the median over the same rows of the ion's own share in its run's window
/// mixture (pass 2; a share without a fit counts as 1). In a
/// study with per-ion quantities, a row without them has no fragment quantity, so every
/// quantity is a sum over the study's ions; in a study without any (pass-2 schema below 1.2)
/// every row keeps its pass-2 quantity. A row whose selected ions have no area has none.
/// Returns the rows whose quantity came from the selection and the precursors whose selected
/// ions differ from the [`STUDY_QUANT_IONS`] best by correlation alone.
pub(crate) fn study_fragment_quantities(rows: &mut [Reported]) -> (usize, usize) {
    let with_ions = rows.iter().any(|r| !r.ions.is_empty());
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by(|&a, &b| {
        let (x, y) = (&rows[a].row, &rows[b].row);
        (x.peptide.as_str(), x.charge).cmp(&(y.peptide.as_str(), y.charge))
    });
    let mut changed = 0;
    let mut moved = 0;
    let mut start = 0;
    while start < order.len() {
        let key = |i: usize| (rows[i].row.peptide.as_str(), rows[i].row.charge);
        let end = start + order[start..].partition_point(|&i| key(i) == key(order[start]));
        let group = &order[start..end];
        start = end;
        let n_ions = group.iter().map(|&i| rows[i].ions.len()).max().unwrap_or(0);
        if n_ions == 0 && !with_ions {
            continue;
        }
        let rank: Vec<f64> = (0..n_ions)
            .map(|j| {
                let mut c: Vec<f64> = group
                    .iter()
                    .filter_map(|&i| rows[i].ions.get(j).map(|&(_, c)| f64::from(c)))
                    .filter(|c| c.is_finite())
                    .collect();
                model::stats::median_mut(&mut c, model::stats::Even::Mean).unwrap_or(f64::NEG_INFINITY)
            })
            .collect();
        let mut ions: Vec<usize> = (0..n_ions).collect();
        let foreign: Vec<bool> = (0..n_ions)
            .map(|j| {
                let mut s: Vec<f64> = group
                    .iter()
                    .filter(|&&i| j < rows[i].ions.len())
                    .map(|&i| {
                        let own = rows[i].own.get(j).map_or(1.0, |&s| f64::from(s));
                        if own.is_nan() {
                            0.0
                        } else {
                            own
                        }
                    })
                    .collect();
                model::stats::median_mut(&mut s, model::stats::Even::Mean).is_some_and(|m| m < OWN_MAJORITY)
            })
            .collect();
        let scale: Vec<f64> = (0..n_ions)
            .map(|j| {
                let mut s: Vec<f64> = group
                    .iter()
                    .filter(|&&i| j < rows[i].ions.len())
                    .map(|&i| rows[i].mix.get(j).map_or(1.0, |&s| f64::from(s)))
                    .map(|s| if s.is_nan() { 1.0 } else { s })
                    .collect();
                model::stats::median_mut(&mut s, model::stats::Even::Mean).map_or(1.0, |m| m.clamp(0.0, 1.0))
            })
            .collect();
        let by_corr = |a: usize, b: usize| rank[b].total_cmp(&rank[a]).then(a.cmp(&b));
        let mut plain = Vec::new();
        if foreign.iter().any(|&f| f) {
            plain = ions.clone();
            plain.sort_by(|&a, &b| by_corr(a, b));
            plain.truncate(STUDY_QUANT_IONS);
            plain.sort_unstable();
        }
        ions.sort_by(|&a, &b| {
            let unranked = |j: usize| rank[j] == f64::NEG_INFINITY;
            unranked(a)
                .cmp(&unranked(b))
                .then(foreign[a].cmp(&foreign[b]))
                .then(by_corr(a, b))
        });
        ions.truncate(STUDY_QUANT_IONS);
        if !plain.is_empty() {
            let mut chosen = ions.clone();
            chosen.sort_unstable();
            moved += usize::from(chosen != plain);
        }
        for &i in group {
            let r = &mut rows[i];
            if r.ions.is_empty() {
                r.row.quantity_frag = None;
                if DEFAULT_QUANTITY == QuantArm::Fragment {
                    r.row.quantity = None;
                }
                continue;
            }
            let total: f64 = ions
                .iter()
                .filter_map(|&j| r.ions.get(j).map(|&(a, _)| f64::from(a) * scale[j]))
                .filter(|a| *a > 0.0 && a.is_finite())
                .sum();
            let frag = (total > 0.0).then_some(total);
            r.row.quantity_frag = frag;
            if DEFAULT_QUANTITY == QuantArm::Fragment {
                r.row.quantity = frag;
            }
            changed += 1;
        }
    }
    (changed, moved)
}

/// Join key of a precursor across runs: a 128-bit hash of (peptide string, charge, decoy), the
/// peptide read with I as L so I/L twins are one precursor
/// ([`model::isomers::fold_isoleucine`]).
pub(crate) fn precursor_key(peptide: &str, charge: u8, decoy: bool) -> u128 {
    let peptide = model::isomers::fold_isoleucine_text(peptide);
    let half = |salt: u8| {
        let mut h = BuildHasherDefault::<DefaultHasher>::default().build_hasher();
        salt.hash(&mut h);
        peptide.hash(&mut h);
        charge.hash(&mut h);
        decoy.hash(&mut h);
        h.finish()
    };
    (u128::from(half(0)) << 64) | u128::from(half(1))
}

/// One run's precursors for the join: `p2_llr` of the first row of every key (in table order),
/// sorted by key, and the keys that passed the run's search ([`read_passed`]). About 20 bytes
/// per precursor.
pub(crate) struct RunKeys {
    key: Vec<u128>,
    llr: Vec<f32>,
    passed: HashSet<u128>,
}

impl RunKeys {
    pub(crate) fn new(t: &Pass2Keys, passed: HashSet<u128>) -> Self {
        let keys: Vec<u128> = (0..t.peptide.len())
            .into_par_iter()
            .map(|i| precursor_key(&t.peptide[i], t.charge[i], t.decoy[i]))
            .collect();
        let mut order: Vec<u32> = (0..keys.len() as u32).collect();
        order.sort_by_key(|&i| (keys[i as usize], i));
        order.dedup_by_key(|i| keys[*i as usize]);
        RunKeys {
            llr: order.iter().map(|&i| t.features[0][i as usize]).collect(),
            key: order.iter().map(|&i| keys[i as usize]).collect(),
            passed,
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.key.len()
    }

    /// Keys that passed the run's search.
    pub(crate) fn n_passed(&self) -> usize {
        self.passed.len()
    }

    fn get(&self, k: u128) -> Option<f32> {
        self.key.binary_search(&k).ok().map(|i| self.llr[i])
    }
}

/// The `xr_max` of a precursor no other run holds: the lowest finite `p2_llr` over the study's
/// runs, so that absence never scores above a weak observation; 0 when no run has a finite one.
pub(crate) fn absent_llr(runs: &[RunKeys]) -> f32 {
    runs.iter()
        .flat_map(|r| r.llr.iter().copied())
        .filter(|v| v.is_finite())
        .reduce(f32::min)
        .unwrap_or(0.0)
}

/// |anchor - `p2_rtstar`| (min) of row `i` of a table with `p2_rtstar` column `rt`, when the
/// row's precursor `k` has an anchor and the distance is finite.
fn anchor_distance(anchor: &HashMap<u128, f64>, k: u128, rt: &[f32], i: usize) -> Option<f32> {
    anchor
        .get(&k)
        .map(|&a| (a as f32 - rt[i]).abs())
        .filter(|d| d.is_finite())
}

/// The cap of `xr_rtd` in a run (min), also its value for a precursor without an anchor: the
/// `1 - CONFIDENT_Q` quantile (nearest rank, `ceil((1 - CONFIDENT_Q) * n)`) of the anchor
/// distances of the `n` run targets that passed its search (`passed`). From `1 / CONFIDENT_Q`
/// such targets on, the largest distances, about `CONFIDENT_Q * n` of them (the expected false
/// share of the set), cannot set the cap. With fewer, the rank is `n`: the cap is their largest
/// distance, and one false match can set it. Without such a target, the largest finite anchor
/// distance of any row; 0 without one.
pub(crate) fn rtd_cap(
    this: &Pass2Table,
    anchor: &HashMap<u128, f64>,
    passed: &HashSet<u128>,
) -> Result<f32, String> {
    let rt = this
        .feature(RTSTAR)
        .ok_or_else(|| format!("pass-2 table has no {RTSTAR} column"))?;
    let (mut good, mut any) = (Vec::new(), None::<f32>);
    for i in 0..this.len() {
        let k = precursor_key(&this.peptide[i], this.charge[i], this.decoy[i]);
        if let Some(d) = anchor_distance(anchor, k, rt, i) {
            any = Some(any.map_or(d, |m| m.max(d)));
            if !this.decoy[i] && passed.contains(&k) {
                good.push(d);
            }
        }
    }
    if good.is_empty() {
        return Ok(any.unwrap_or(0.0));
    }
    good.sort_by(f32::total_cmp);
    let rank = ((1.0 - crate::dia::pass2::CONFIDENT_Q) * good.len() as f64).ceil() as usize;
    Ok(good[rank.clamp(1, good.len()) - 1])
}

/// The cross-run columns of every row of `this` from the other runs and the row's anchors in
/// this run (`anchor`: precursor key -> RT, min; module doc). A non-finite `p2_llr` of another
/// run counts as absent, and `absent` ([`absent_llr`]) is the `xr_max` of a precursor no other
/// run holds; `xr_rtd` is capped at `rtd_max` ([`rtd_cap`]), also its value without an anchor or
/// with a non-finite `p2_rtstar`.
pub(crate) fn cross_run_columns(
    this: &Pass2Table,
    others: &[&RunKeys],
    anchor: &HashMap<u128, f64>,
    absent: f32,
    rtd_max: f32,
) -> Result<Vec<(String, Vec<f32>)>, String> {
    let rt = this
        .feature(RTSTAR)
        .ok_or_else(|| format!("pass-2 table has no {RTSTAR} column"))?;
    let cols: Vec<[f32; 3]> = (0..this.len())
        .into_par_iter()
        .map(|i| {
            let k = precursor_key(&this.peptide[i], this.charge[i], this.decoy[i]);
            let (mut best, mut n) = (None::<f32>, 0u32);
            for o in others {
                n += u32::from(o.passed.contains(&k));
                if let Some(llr) = o.get(k).filter(|l| l.is_finite()) {
                    best = Some(best.map_or(llr, |b| b.max(llr)));
                }
            }
            let best = best.unwrap_or(absent);
            let rtd = anchor_distance(anchor, k, rt, i).map_or(rtd_max, |d| d.min(rtd_max));
            [best, n as f32, rtd]
        })
        .collect();
    Ok(XR_COLUMNS
        .iter()
        .enumerate()
        .map(|(j, name)| (name.to_string(), cols.iter().map(|c| c[j]).collect()))
        .collect())
}

/// The run's Percolator storage budget and arguments as stored in its pass-2 table.
fn encode_rescore(memory: &MemLimit, args: &[String]) -> String {
    format!(
        "native\n{}\n{}\n{}",
        match memory.sizing {
            output::Sizing::Fixed | output::Sizing::Cap => memory.bytes.to_string(),
            output::Sizing::FitInput { .. } => "auto".to_string(),
        },
        memory.spill_dir.display(),
        args.join(" ")
    )
}

fn decode_rescore(s: &str) -> Result<(MemLimit, Vec<String>), String> {
    let f: Vec<&str> = s.split('\n').collect();
    let bad = || format!("unreadable {RESCORE_KEY} metadata {s:?}");
    let args = |a: &str| a.split_whitespace().map(str::to_string).collect::<Vec<_>>();
    match f.as_slice() {
        ["native", "auto", spill, a] => Ok((
            crate::memory::rescore_memory(None, PathBuf::from(spill)),
            args(a),
        )),
        ["native", bytes, spill, a] => Ok((
            MemLimit {
                bytes: bytes.parse().map_err(|_| bad())?,
                spill_dir: PathBuf::from(spill),
                sizing: output::Sizing::Cap,
            },
            args(a),
        )),
        _ => Err(bad()),
    }
}

/// The scoring part of stored rescoring settings: the engine's arguments. The storage budget
/// and spill directory only bound memory, so runs searched with per-job budgets or temporary
/// directories still compare equal.
fn scoring_settings(stored: &str) -> Result<String, String> {
    let (_, args) = decode_rescore(stored)?;
    Ok(format!("native; {}", args.join(" ")))
}

/// The study's rescoring budget and arguments from the settings stored by each run (`(stem,
/// stored)`, study order, at least one): an error when two runs differ in their scoring
/// settings. The study is always rescored by the native engine, with the first run's fixed
/// storage budget, else a budget sized to the study's PIN within the memory free now, spilling
/// to `scratch`.
fn study_rescore(
    stored: &[(&str, String)],
    scratch: &Path,
) -> Result<(MemLimit, Vec<String>), String> {
    let (s0, r0) = &stored[0];
    let k0 = scoring_settings(r0)?;
    for (s, r) in &stored[1..] {
        if scoring_settings(r)? != k0 {
            return Err(format!(
                "runs {s0} and {s} were searched with different Percolator settings \
                 ({r0:?} and {r:?}); search every run of a study with the same ones"
            ));
        }
    }
    let (searched, searched_args) = decode_rescore(r0)?;
    let memory = match searched.sizing {
        output::Sizing::Fixed | output::Sizing::Cap => MemLimit {
            bytes: searched.bytes,
            spill_dir: scratch.to_path_buf(),
            sizing: searched.sizing,
        },
        output::Sizing::FitInput { .. } => {
            crate::memory::rescore_memory(None, scratch.to_path_buf())
        }
    };
    Ok((memory, searched_args))
}

/// Stores a run of a DIA study: its pass-1 PIN as `<stem>.pin` and its pass-2 table as
/// `<stem>.parquet` in `<quant_dir>/dia_pass2/`, the table last (its presence marks a complete
/// run). `rescore` is the run's Percolator storage budget and arguments; `None` without
/// rescoring. `removed` holds the `(FileName, Peptide, charge)` precursors, targets and decoys,
/// that interference removal took out of pass 1, stored in the pass-2 table's [`REMOVED_KEY`]
/// metadata for [`finalize`] ([`read_removed`]). `passed` holds the `(Peptide, charge, is
/// decoy)` precursors that passed the run's search ([`crate::dia::qvalue::passed_keys`]), stored in the pass-2 table's
/// [`PASSED_KEY`] metadata ([`read_passed`]).
pub(crate) fn store_run(
    quant_dir: &Path,
    spectrum: &Path,
    pin: &Path,
    table: &Pass2Table,
    rescore: Option<(&MemLimit, &[String])>,
    removed: &HashSet<(String, String, u8)>,
    passed: &HashSet<(String, u8, bool)>,
) -> Result<(), String> {
    let runs: BTreeSet<u32> = table.run.iter().copied().collect();
    if runs.len() > 1 {
        return Err(format!(
            "--dia --quant-dir stores one run per process; this pass-2 table has {} runs",
            runs.len()
        ));
    }
    let dir = quant_dir.join(PASS2_DIR);
    std::fs::create_dir_all(&dir).map_err(|e| format!("create {}: {e}", dir.display()))?;
    let stem = crate::quant::run::run_stem(spectrum);
    let pin_out = dir.join(format!("{stem}.pin"));
    let partial = dir.join(format!("{stem}.pin.partial"));
    std::fs::copy(pin, &partial)
        .map_err(|e| format!("copy {} to {}: {e}", pin.display(), partial.display()))?;
    std::fs::rename(&partial, &pin_out)
        .map_err(|e| format!("rename {}: {e}", partial.display()))?;
    let meta: Vec<(&str, String)> = rescore
        .map(|(b, a)| (RESCORE_KEY, encode_rescore(b, a)))
        .into_iter()
        .chain([(PASSED_KEY, encode_passed(passed))])
        .chain([(REMOVED_KEY, encode_removed(removed))])
        .chain(table.frag_ppm.map(|v| (FRAG_PPM_KEY, format!("{v}"))))
        .chain([(crate::dia::transfer::STAMP_KEY, crate::dia::transfer::pass2_stamp(table))])
        .collect();
    let table_out = dir.join(format!("{stem}.parquet"));
    write_pass2_with(&table_out, table, &meta)?;
    log::info!(
        target: "dia",
        "study mode: stored {} and {} ({} pass-2 precursors); `andes quant finalize --quant-dir \
         {}` adds the cross-run columns and rescores every run",
        pin_out.display(),
        table_out.display(),
        table.len(),
        quant_dir.display()
    );
    Ok(())
}

/// The [`PASSED_KEY`] metadata value of `passed`: one tab-separated `Peptide, charge, decoy (0 or
/// 1)` per line, sorted.
pub(crate) fn encode_passed(passed: &HashSet<(String, u8, bool)>) -> String {
    let mut v: Vec<&(String, u8, bool)> = passed.iter().collect();
    v.sort_unstable();
    v.iter()
        .map(|(p, z, d)| format!("{p}\t{z}\t{}\n", u8::from(*d)))
        .collect()
}

/// The precursor keys ([`precursor_key`]) of an [`encode_passed`] value; `origin` names its
/// source in errors.
pub(crate) fn decode_passed(text: &str, origin: &str) -> Result<HashSet<u128>, String> {
    text.lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let mut x = l.split('\t');
            match (
                x.next(),
                x.next().and_then(|z| z.parse::<u8>().ok()),
                x.next(),
            ) {
                (Some(p), Some(z), Some(d @ ("0" | "1"))) => Ok(precursor_key(p, z, d == "1")),
                _ => Err(format!("{origin}: unreadable {PASSED_KEY} line {l:?}")),
            }
        })
        .collect()
}

/// The precursor keys ([`precursor_key`]) that passed run `stem`'s search, from the
/// [`PASSED_KEY`] metadata of its pass-2 table in `dir`.
pub(crate) fn read_passed(dir: &Path, stem: &str) -> Result<HashSet<u128>, String> {
    let (text, origin) = stored_meta(dir, stem, PASSED_KEY)?;
    decode_passed(&text, &origin)
}

/// The fragment m/z tolerance (ppm) run `stem` was traced with, from the [`FRAG_PPM_KEY`]
/// metadata of its pass-2 table in `dir`.
fn read_frag_ppm(dir: &Path, stem: &str) -> Result<f64, String> {
    let (text, origin) = stored_meta(dir, stem, FRAG_PPM_KEY)?;
    text.trim()
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or_else(|| format!("{origin}: bad {FRAG_PPM_KEY} value `{text}`"))
}

/// The precursors interference removal took out of run `stem`, from the [`REMOVED_KEY`]
/// metadata of its pass-2 table in `dir`.
fn read_removed(dir: &Path, stem: &str) -> Result<HashSet<(String, String, u8)>, String> {
    let (text, origin) = stored_meta(dir, stem, REMOVED_KEY)?;
    decode_removed(&text, &origin)
}

/// The `key` metadata value of run `stem`'s pass-2 table in `dir`, with the table's path for
/// errors; an error when the table lacks it.
fn stored_meta(dir: &Path, stem: &str, key: &str) -> Result<(String, String), String> {
    let path = dir.join(format!("{stem}.parquet"));
    let origin = path.display().to_string();
    let text = read_pass2_meta(&path)?
        .into_iter()
        .find(|(k, _)| k == key)
        .map(|(_, v)| v)
        .ok_or_else(|| {
            format!("{origin}: no {key} metadata; search run {stem} again with --dia --quant-dir")
        })?;
    Ok((text, origin))
}

/// The [`REMOVED_KEY`] metadata value of `removed`: one tab-separated `FileName, Peptide,
/// charge` per line, sorted.
fn encode_removed(removed: &HashSet<(String, String, u8)>) -> String {
    let mut v: Vec<&(String, String, u8)> = removed.iter().collect();
    v.sort_unstable();
    v.iter().map(|(f, p, z)| format!("{f}\t{p}\t{z}\n")).collect()
}

/// The precursors of an [`encode_removed`] value; `origin` names its source in errors.
fn decode_removed(
    text: &str,
    origin: &str,
) -> Result<HashSet<(String, String, u8)>, String> {
    text.lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let mut x = l.split('\t');
            let (f, p, z) = (x.next(), x.next(), x.next().and_then(|z| z.parse().ok()));
            match (f, p, z) {
                (Some(f), Some(p), Some(z)) => Ok((f.to_string(), p.to_string(), z)),
                _ => Err(format!("{origin}: unreadable {REMOVED_KEY} line {l:?}")),
            }
        })
        .collect()
}

/// Whether `stem` is a DIA run stored in the quant directory (its pass-2 table exists).
pub(crate) fn is_study_run(quant_dir: &Path, stem: &str) -> bool {
    quant_dir
        .join(PASS2_DIR)
        .join(format!("{stem}.parquet"))
        .is_file()
}

/// Stems of the DIA runs stored in a quant directory, sorted; empty when it holds none.
pub(crate) fn study_runs(quant_dir: &Path) -> Result<Vec<String>, String> {
    let dir = quant_dir.join(PASS2_DIR);
    if !dir.is_dir() {
        return Ok(Vec::new());
    }
    let mut stems: Vec<String> = std::fs::read_dir(&dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            name.strip_suffix(".parquet").map(str::to_string)
        })
        .collect();
    stems.sort();
    Ok(stems)
}

/// Removes any seed (`--seed N`, `--seed=N`, `-S N`) from the rescoring arguments.
pub(crate) fn remove_seed(args: &mut Vec<String>) {
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--seed" || args[i] == "-S" {
            args.drain(i..(i + 2).min(args.len()));
        } else if args[i].starts_with("--seed=") {
            args.remove(i);
        } else {
            i += 1;
        }
    }
}

/// Replaces any seed in the rescoring arguments by `--seed <seed>`.
pub(crate) fn set_seed(args: &mut Vec<String>, seed: u64) {
    remove_seed(args);
    args.extend(["--seed".to_string(), seed.to_string()]);
}

fn with_suffix(base: &Path, suffix: &str) -> PathBuf {
    let mut p = base.as_os_str().to_owned();
    p.push(suffix);
    PathBuf::from(p)
}

/// Median of the finite values; `None` when there are none.
fn median(mut v: Vec<f32>) -> Option<f32> {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return None;
    }
    let m = v.len() / 2;
    v.select_nth_unstable_by(m, f32::total_cmp);
    Some(v[m])
}

/// `andes quant finalize` on a DIA study (module doc). Writes, per run, `<base>.<stem>.pin`
/// and its Percolator results beside it, and with `--database` `<base>.pg.parquet`.
pub(crate) fn finalize(
    a: &crate::cli::QuantFinalizeArgs,
    stems: &[String],
) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    if a.output_parquet.is_some() {
        return Err(
            "--output-parquet is not available for a DIA study; give --database for the \
             protein groups (<base>.pg.parquet)"
                .into(),
        );
    }
    let dir = a.quant_dir.join(PASS2_DIR);
    let with_xfer: Vec<&String> = stems
        .iter()
        .filter(|s| crate::dia::transfer::xfer_path(&a.quant_dir, s).is_file())
        .collect();
    let transfer = !with_xfer.is_empty();
    if transfer && with_xfer.len() != stems.len() {
        let missing: Vec<&str> = stems
            .iter()
            .filter(|s| !with_xfer.contains(s))
            .map(String::as_str)
            .collect();
        return Err(format!(
            "{}: {} of {} runs have a candidate-transfer table; run `andes quant extract \
             --quant-dir {} --run <stem>` for {}",
            dir.display(),
            with_xfer.len(),
            stems.len(),
            a.quant_dir.display(),
            missing.join(", ")
        ));
    }
    let table_path = |s: &str| {
        if transfer {
            crate::dia::transfer::xfer_path(&a.quant_dir, s)
        } else {
            dir.join(format!("{s}.parquet"))
        }
    };
    if transfer {
        check_transfer_tables(a, stems, &table_path)?;
    }
    check_schema_versions(stems, &table_path, &a.quant_dir, transfer)?;
    let stored = rescore_settings(stems, &table_path)?;
    if stored.is_empty() {
        return Err(format!("{}: no DIA runs", dir.display()));
    }
    let scratch = a
        .temp_dir
        .clone()
        .or_else(|| {
            a.output
                .parent()
                .filter(|d| !d.as_os_str().is_empty())
                .map(Path::to_path_buf)
        })
        .unwrap_or_else(|| PathBuf::from("."));
    let (memory, mut args) = study_rescore(&stored, &scratch)?;
    drop(stored);
    let seed = a.seed;
    crate::dia::default_train_fdr(&mut args);
    set_seed(&mut args, seed);
    std::fs::create_dir_all(&memory.spill_dir)
        .map_err(|e| format!("create {}: {e}", memory.spill_dir.display()))?;
    let threads = a.threads.unwrap_or_else(rayon::current_num_threads);
    let extra = output::percolator_args_with_threads(&args, threads);
    log::info!(
        target: "dia",
        "DIA study: {} runs, Percolator {} with {:?}, learned-score seed {seed}",
        stems.len(),
        output::describe_engine(&memory),
        args
    );

    let passed: Vec<HashSet<u128>> = stems
        .iter()
        .map(|s| read_passed(&dir, s))
        .collect::<Result<_, _>>()?;
    let apexes: Vec<crate::dia::transfer::anchors::RunApexes> = stems
        .iter()
        .zip(&passed)
        .map(|(s, p)| {
            crate::dia::transfer::anchors::RunApexes::read(&dir.join(format!("{s}.parquet")), p)
        })
        .collect::<Result<_, _>>()?;
    let alignment = crate::dia::transfer::anchors::study_alignment(&apexes);
    let mut keys: Vec<RunKeys> = Vec::with_capacity(stems.len());
    for (s, p) in stems.iter().zip(passed) {
        let k = read_pass2_keys(&table_path(s), [LLR, RTSTAR])?;
        keys.push(RunKeys::new(&k, p));
    }
    let absent = absent_llr(&keys);
    log::info!(
        target: "dia",
        "cross-run keys: {} precursors over {} runs [{:.2}s]",
        keys.iter().map(RunKeys::len).sum::<usize>(),
        stems.len(),
        t0.elapsed().as_secs_f64()
    );

    let mut all_targets = std::collections::HashMap::new();
    let mut all_decoys = std::collections::HashMap::new();
    let mut reported: Vec<Reported> = Vec::new();
    for (r, s) in stems.iter().enumerate() {
        let t_run = std::time::Instant::now();
        let t = read_pass2(&table_path(s), None)?;
        let others: Vec<&RunKeys> = keys
            .iter()
            .enumerate()
            .filter(|(o, _)| *o != r)
            .map(|(_, k)| k)
            .collect();
        let wanted: HashSet<u128> = (0..t.len())
            .map(|i| precursor_key(&t.peptide[i], t.charge[i], t.decoy[i]))
            .collect();
        let anchor =
            crate::dia::transfer::anchors::study_anchors(&apexes, &alignment, r, &wanted);
        drop(wanted);
        let rtd_max = rtd_cap(&t, &anchor, &keys[r].passed)?;
        let xr = cross_run_columns(&t, &others, &anchor, absent, rtd_max)?;
        drop(anchor);
        let n_seen = xr[1].1.iter().filter(|&&v| v > 0.0).count();
        let rtd_detected = median(
            (0..t.len())
                .filter(|&i| !t.decoy[i] && xr[1].1[i] > 0.0)
                .map(|i| xr[2].1[i])
                .collect(),
        );
        log::info!(
            target: "dia",
            "run {s}: {} precursors, {n_seen} passed in another run's search (passed keys {}), median \
             aligned xr_rtd of those targets {}, xr_rtd cap {rtd_max:.3} min (also the value \
             without an anchor)",
            t.len(),
            others.iter().map(|o| o.n_passed().to_string()).collect::<Vec<_>>().join(", "),
            rtd_detected.map_or("n/a".to_string(), |m| format!("{m:.3} min"))
        );
        let pin_in = dir.join(format!("{s}.pin"));
        let pin = with_suffix(&a.output, &format!(".{s}.pin"));
        if let Some(parent) = pin.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("create {}: {e}", parent.display()))?;
        }
        let removed = read_removed(&dir, s)?;
        let frag_ppm = read_frag_ppm(&dir, s)?;
        crate::dia::score::write_precursor_pin(&pin_in, &pin, &t, &xr, seed, &removed)?;
        let has_xfer = t.feature(crate::dia::pass2::XFER_COLUMN).is_some();
        let cands = quant_candidates(&t);
        drop(t);
        drop(xr);
        let (map, decoys) = rescore_run(s, &pin, &memory, &extra, has_xfer, t_run)?;
        let rows = reported_rows(s, &cands, &map, a.quant_fdr, frag_ppm);
        drop(cands);
        log::info!(
            target: "dia",
            "run {s}: {} target precursors at q <= {}, {} with a fragment and {} with an MS1 \
             quantity",
            rows.len(),
            a.quant_fdr,
            rows.iter().filter(|r| r.row.quantity_frag.is_some()).count(),
            rows.iter().filter(|r| r.row.quantity_ms1.is_some()).count()
        );
        reported.extend(rows);
        if a.database.is_some() {
            all_targets.extend(map.into_iter().map(|(id, p)| (format!("{s}\t{id}"), p)));
            all_decoys.extend(decoys.into_iter().map(|(id, p)| (format!("{s}\t{id}"), p)));
        }
    }
    drop(keys);
    check_ion_identity(&reported)?;
    let (selected, moved) = study_fragment_quantities(&mut reported);
    log::info!(
        target: "dia",
        "quantities: {selected} of {} run-precursor rows summed from the {STUDY_QUANT_IONS} ions \
         with the highest median co-elution correlation over the study; for {moved} precursors \
         ions mostly another reported precursor's signal were ranked last",
        reported.len()
    );
    let rt_min: Vec<f32> = reported.iter().map(|r| r.rt_min).collect();
    let mut quant_rows: Vec<DiaQuantRow> = reported.into_iter().map(|r| r.row).collect();
    normalise(&mut quant_rows, &rt_min, stems);
    drop(rt_min);
    let quant_path = with_suffix(&a.output, ".dia_quant.parquet");
    write_dia_quant(
        &quant_path,
        &quant_rows,
        &[(DEFAULT_ARM_KEY, DEFAULT_QUANTITY.column().to_string())],
    )?;
    log::info!(
        target: "dia",
        "wrote {} ({} run-precursor rows; quantity = {}, arms {})",
        quant_path.display(),
        quant_rows.len(),
        DEFAULT_QUANTITY.column(),
        QUANT_ARMS.map(QuantArm::column).join(", ")
    );
    drop(quant_rows);
    if let Some(database) = &a.database {
        write_protein_groups(a, database, stems, all_targets, &all_decoys)?;
    }
    log::info!(
        target: "total",
        "DIA study finalized in {:.2} s",
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

type PsmMap = std::collections::HashMap<String, output::PercolatorPsm>;

/// Every run's pass-2 table must have one schema version: the versions measure the quantities
/// differently (`output::dia::pass2`), so a study mixing them would compare unlike quantities
/// across runs. The error names the runs below the newest version and how to rebuild them.
fn check_schema_versions(
    stems: &[String],
    table_path: &dyn Fn(&str) -> PathBuf,
    quant_dir: &Path,
    transfer: bool,
) -> Result<(), String> {
    let mut versions: Vec<(&str, String)> = Vec::with_capacity(stems.len());
    for s in stems {
        let p = table_path(s);
        let v = read_pass2_meta(&p)?
            .into_iter()
            .find(|(k, _)| k == output::dia::pass2::DIA_PASS2_SCHEMA_KEY)
            .map(|(_, v)| v)
            .unwrap_or_default();
        versions.push((s.as_str(), v));
    }
    mixed_schema_error(&versions, quant_dir, transfer).map_or(Ok(()), Err)
}

/// The error for runs (`(stem, schema version)`) that do not share one version, `None` when
/// they do.
fn mixed_schema_error(
    versions: &[(&str, String)],
    quant_dir: &Path,
    transfer: bool,
) -> Option<String> {
    let parse = |v: &str| -> (u32, u32) {
        let mut it = v.split('.').map(|x| x.parse().unwrap_or(0));
        (it.next().unwrap_or(0), it.next().unwrap_or(0))
    };
    let newest = versions.iter().map(|(_, v)| v.as_str()).max_by_key(|v| parse(v))?;
    let old: Vec<(&str, &str)> = versions
        .iter()
        .filter(|(_, v)| v != newest)
        .map(|(s, v)| (*s, v.as_str()))
        .collect();
    if old.is_empty() {
        return None;
    }
    let how = if transfer {
        format!(
            "run `andes quant extract --quant-dir {} --run <stem>` again with this andes for",
            quant_dir.display()
        )
    } else {
        "search again with this andes and --quant-dir".to_string()
    };
    Some(format!(
        "{}: the runs' pass-2 tables have different schema versions, which measure the \
         quantities differently ({} of {} runs below {newest}: {}); {how} {}",
        quant_dir.join(PASS2_DIR).display(),
        old.len(),
        versions.len(),
        old.iter().map(|(s, v)| format!("{s} {v}")).collect::<Vec<_>>().join(", "),
        old.iter().map(|(s, _)| *s).collect::<Vec<_>>().join(", ")
    ))
}

/// With cross-run transfer: every run's pass-2 table must be built from the study's runs and
/// from its current inputs.
fn check_transfer_tables(
    a: &crate::cli::QuantFinalizeArgs,
    stems: &[String],
    table_path: &dyn Fn(&str) -> PathBuf,
) -> Result<(), String> {
    let want = stems.join("\n");
    let current: Vec<String> = stems
        .iter()
        .map(|s| crate::dia::transfer::run_inputs(&a.quant_dir, s))
        .collect::<Result<_, _>>()?;
    for s in stems {
        let p = table_path(s);
        let built = read_pass2_meta(&p)?
            .into_iter()
            .find(|(k, _)| k == crate::dia::transfer::RUNS_KEY)
            .map(|(_, v)| v);
        if built.as_deref() != Some(want.as_str()) {
            return Err(format!(
                "{}: built from other runs than the study's {} (stale transfer); run \
                 `andes quant extract --quant-dir {} --run {s}` again",
                p.display(),
                stems.join(", "),
                a.quant_dir.display()
            ));
        }
        let built = read_pass2_meta(&p)?
            .into_iter()
            .find(|(k, _)| k == crate::dia::transfer::INPUTS_KEY)
            .map(|(_, v)| v);
        crate::dia::transfer::check_inputs(&a.quant_dir, &p, s, built.as_deref(), &current)?;
    }
    log::info!(
        target: "dia",
        "DIA study with cross-run candidate transfer: every run's pass-2 table holds its own \
         and its transferred nominees (column {})",
        crate::dia::pass2::XFER_COLUMN
    );
    Ok(())
}

/// Each run's stored rescoring settings, from its pass-2 table; an error for a run searched
/// without --rescore.
pub(crate) fn rescore_settings<'s>(
    stems: &'s [String],
    table_path: &dyn Fn(&str) -> PathBuf,
) -> Result<Vec<(&'s str, String)>, String> {
    let mut stored: Vec<(&str, String)> = Vec::with_capacity(stems.len());
    for s in stems {
        let p = table_path(s);
        let meta = read_pass2_meta(&p)?;
        let r = meta
            .into_iter()
            .find(|(k, _)| k == RESCORE_KEY)
            .map(|(_, v)| v)
            .ok_or_else(|| {
                format!(
                    "{}: run {s} was searched without --rescore; a DIA study \
                     is rescored with the settings of its runs",
                    p.display()
                )
            })?;
        stored.push((s.as_str(), r));
    }
    Ok(stored)
}

/// Percolator on run `s`'s precursor PIN, then precursor-level q-values (per transfer class
/// too when `has_xfer`). Returns the target and decoy results.
fn rescore_run(
    s: &str,
    pin: &Path,
    memory: &MemLimit,
    extra: &[String],
    has_xfer: bool,
    t_run: std::time::Instant,
) -> Result<(PsmMap, PsmMap), String> {
    let (mut map, _) = output::run_percolator_with_decoys(memory, pin, extra, output::QGroups::Run)
        .map_err(|e| format!("Percolator on {}: {e}", pin.display()))?;
    let dpath = output::decoy_results_path(pin);
    let text = std::fs::read_to_string(&dpath).map_err(|e| format!("{}: {e}", dpath.display()))?;
    let mut decoys =
        output::parse_psm_results(&text).map_err(|e| format!("{}: {e}", dpath.display()))?;
    drop(text);
    let ((nt, nd, n01), _, _, _) = crate::dia::precursor_q(pin, &[], &mut map, &mut decoys)?;
    log::info!(
        target: "rescore",
        "run {s}: precursor-level q (DIA): {nt} target and {nd} decoy precursors, {n01} at \
         q <= 0.01 [{:.2}s]",
        t_run.elapsed().as_secs_f64()
    );
    if has_xfer {
        let c = crate::dia::precursor_q_by_class(
            pin,
            crate::dia::pass2::XFER_COLUMN,
            &mut map,
            &mut decoys,
        )?;
        log::info!(
            target: "rescore",
            "run {s}: target precursors at q <= 0.01 own / transferred: class-wise q {} / {} \
             (reported), one pooled competition would give {} / {}",
            c[1][0],
            c[1][1],
            c[0][0],
            c[0][1]
        );
    }
    output::write_result_q_values(pin, &map, &decoys).map_err(|e| {
        format!(
            "writing the precursor-level q-values beside {}: {e}",
            pin.display()
        )
    })?;
    Ok((map, decoys))
}

/// Protein inference over every run's PSMs; writes `<base>.pg.parquet`.
fn write_protein_groups(
    a: &crate::cli::QuantFinalizeArgs,
    database: &Path,
    stems: &[String],
    all_targets: PsmMap,
    all_decoys: &PsmMap,
) -> Result<(), String> {
    let inf = crate::inference::infer_from_maps(database, &a.proteins, all_targets, all_decoys)
        .map_err(|e| e.to_string())?;
    let path = with_suffix(&a.output, ".pg.parquet");
    output::write_pg_parquet(
        &path,
        &inf,
        stems,
        stems.len() == 1,
        a.proteins.protein_fdr,
        None,
        None,
    )
    .map_err(|e| format!("{}: {e}", path.display()))?;
    let at = |q: f64| inf.groups.iter().filter(|g| g.q_value <= q).count();
    log::info!(
        target: "inference",
        "wrote {} ({} of {} target groups at protein q<={} over {} runs)",
        path.display(),
        at(a.proteins.protein_fdr),
        inf.groups.len(),
        a.proteins.protein_fdr,
        stems.len()
    );
    Ok(())
}

#[cfg(test)]
#[path = "study/tests/study.rs"]
mod tests;
