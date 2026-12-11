//! Nomination: the pass-1 pool rows that pass 2 traces. Each run keeps the best row of every
//! (peptidoform, charge) above a `dia_llr` floor, adds the charge siblings of the nominated
//! peptidoforms, and reads the rows' predicted RT, peptide and proteins from the PIN.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;

use model::Spectrum;
use onnx_infer::predictors::form::{H2O, PROTON};
use rayon::prelude::*;

use super::siblings::{
    at_supported_charges, charge_siblings, charge_support_summary, isolation_ranges, sibling_pairs,
    supported_charges,
};
use super::{mobility_centre, Nominee, SECS_PER_MIN, TOP_IONS, TRANSFER_DIA_LLR};
use crate::dia::rt::{PinTable, PredictedMs2, Predictors, NONE};

/// Floor of a pass-1 nominee's `dia_llr` (natural-log likelihood ratio of its spectrum-centric
/// match, dimensionless): rows at or below it are not traced in pass 2. It bounds pass-2 work and
/// applies to targets and decoys alike; the nomination log reports the decoy share above it.
const NOMINATE_MIN_LLR: f64 = -15.0;
/// The row of the highest pool LLR per (peptidoform, charge, run) among the rows above
/// `NOMINATE_MIN_LLR`, the first such row on ties, as sorted row indices. Without a NaN LLR the
/// rows are ranked by one parallel sort; with one, they are walked in order (a NaN never
/// replaces the best row and is replaced by none).
fn best_rows(
    table: &PinTable,
    llr: &[f64],
    run_of: &(impl Fn(usize) -> usize + Sync),
) -> Vec<usize> {
    let eligible = |i: usize| {
        let r = &table.rows[i];
        !(r.spec == NONE || r.form == NONE || r.charge == 0 || llr[i] <= NOMINATE_MIN_LLR)
    };
    let key = |i: usize| {
        let r = &table.rows[i];
        (r.form, r.charge, run_of(r.spec as usize))
    };
    let mut want: Vec<usize> = if llr.par_iter().any(|v| v.is_nan()) {
        let mut best: HashMap<(u32, u8, usize), usize> = HashMap::new();
        for i in (0..table.rows.len()).filter(|&i| eligible(i)) {
            let e = best.entry(key(i)).or_insert(i);
            if llr[i] > llr[*e] {
                *e = i;
            }
        }
        best.into_values().collect()
    } else {
        let mut rows: Vec<(u32, u8, usize, usize)> = (0..table.rows.len())
            .into_par_iter()
            .filter(|&i| eligible(i))
            .map(|i| {
                let (form, charge, run) = key(i);
                (form, charge, run, i)
            })
            .collect();
        rows.par_sort_unstable_by(|a, b| {
            (a.0, a.1, a.2)
                .cmp(&(b.0, b.1, b.2))
                .then(
                    llr[b.3]
                        .partial_cmp(&llr[a.3])
                        .unwrap_or(std::cmp::Ordering::Equal),
                )
                .then(a.3.cmp(&b.3))
        });
        rows.chunk_by(|a, b| (a.0, a.1, a.2) == (b.0, b.1, b.2))
            .map(|g| g[0].3)
            .collect()
    };
    want.par_sort_unstable();
    want
}

/// The best pool row of every (run, peptidoform, charge) with `llr` above the nomination
/// threshold, then the charge siblings of the nominated peptidoforms ([`charge_siblings`]) at
/// the charges each run's confident targets support ([`supported_charges`]), each predicted by
/// `predictors` only once nomination has chosen them. `llr` is the pool `dia_llr` of each PIN
/// row of `table`.
pub(crate) fn nominate(
    pin: &Path,
    spectra: &[Spectrum],
    run_ends: &[usize],
    table: &PinTable,
    llr: &[f64],
    predicted: &mut PredictedMs2,
    predictors: &Predictors,
) -> Result<Vec<Nominee>, String> {
    let run_of = |s: usize| run_ends.partition_point(|&e| e <= s);
    if !predicted.rt_raw.is_empty() && predicted.rt_raw.len() != table.forms.len() {
        return Err(format!(
            "{}: {} peptidoforms with an andes-rt prediction, {} in the pool table",
            pin.display(),
            predicted.rt_raw.len(),
            table.forms.len()
        ));
    }
    let want = best_rows(table, llr, &run_of);
    predicted.keep_only(
        want.iter()
            .map(|&i| (table.rows[i].form, table.rows[i].charge)),
    );
    crate::memory::release_free_memory();
    let fields = pin_fields(pin, &want)?;
    let own_k0 = predicted_k0(
        table,
        want.iter().map(|&i| (table.rows[i].form, table.rows[i].charge)),
        predictors,
    )?;
    let build = |by: (&PredictedMs2, &PairK0), i: usize, charge: u8, sibling: bool, f: &PinFields| {
        let (predicted, k0) = by;
        let layout = &predicted.ions;
        let (pred_rt, rt_missing, peptide, proteins, spec_id) = f;
        let r = &table.rows[i];
        let (form, mass) = &table.forms[r.form as usize];
        let total: f64 = mass.res.iter().sum::<f64>() + mass.nterm;
        let mut ions: Vec<(f64, f32)> = Vec::new();
        if let Some(pred) = predicted.get(r.form, charge) {
            let mut prefix = mass.nterm;
            for site in 0..mass.res.len().saturating_sub(1) {
                prefix += mass.res[site];
                for (k, &(is_b, z)) in layout.iter().enumerate() {
                    if z > charge {
                        continue;
                    }
                    let neutral = if is_b { prefix } else { total - prefix + H2O };
                    let mz = (neutral + f64::from(z) * PROTON) / f64::from(z);
                    let p = pred.get(site * layout.len() + k).copied().unwrap_or(0.0);
                    ions.push((mz, if p > 0.0 { p } else { 0.0 }));
                }
            }
            ions.sort_by(|a, b| b.1.total_cmp(&a.1));
            ions.truncate(TOP_IONS);
            ions.shrink_to_fit();
        }
        let sp = &spectra[r.spec as usize];
        Nominee {
            run: run_of(r.spec as usize) as u32,
            charge,
            decoy: r.decoy,
            prec_mz: (total + H2O) / f64::from(charge) + PROTON,
            pred_rt: *pred_rt,
            rt_missing: *rt_missing,
            raw_rt: predicted
                .rt_raw
                .get(r.form as usize)
                .map_or(f64::NAN, |&v| f64::from(v)),
            apex_rt: if sibling {
                f64::NAN
            } else {
                sp.rt_seconds.unwrap_or(0.0) / SECS_PER_MIN
            },
            dia_llr: if sibling { TRANSFER_DIA_LLR } else { llr[i] },
            mobility: if sibling { f64::NAN } else { mobility_centre(sp.mobility_window) },
            pred_k0: k0.get(r.form, charge),
            ions,
            seq: form.seq.as_str().into(),
            peptide: peptide.as_str().into(),
            proteins: proteins.as_str().into(),
            spec_id: if sibling {
                format!("zsib{charge}_{spec_id}").into()
            } else {
                spec_id.as_str().into()
            },
            xfer: sibling,
            confident: false,
            anchor_rt: f64::NAN,
        }
    };
    let mut out: Vec<Nominee> = {
        let predicted = &*predicted;
        want.par_iter()
            .zip(fields.par_iter())
            .map(|(&i, f)| build((predicted, &own_k0), i, table.rows[i].charge, false, f))
            .filter(|n| !n.ions.is_empty())
            .collect()
    };
    let first_pass: Vec<f64> = out.iter().map(|n| n.dia_llr).collect();
    super::mark_confident(&mut out, &first_pass);
    drop(first_pass);
    let support = supported_charges(&out);
    let siblings = charge_siblings(table, &want, &run_of, &isolation_ranges(spectra, run_ends));
    let siblings = at_supported_charges(table, &want, &run_of, &support, siblings);
    let pairs = sibling_pairs(table, &want, &siblings, |f, z| predicted.get(f, z).is_some());
    let values = predictors.predict_ms2(&table.forms, &pairs)?;
    predicted.extend(&pairs, values);
    log::info!(
        target: "dia",
        "pass 2: {} charge siblings in a window at a supported charge ({}), {} predicted",
        siblings.len(),
        charge_support_summary(&support),
        pairs.len()
    );
    let sib_k0 = predicted_k0(
        table,
        siblings.iter().map(|&(k, z)| (table.rows[want[k]].form, z)),
        predictors,
    )?;
    let predicted = &*predicted;
    let sibs: Vec<Nominee> = siblings
        .par_iter()
        .map(|&(k, z)| build((predicted, &sib_k0), want[k], z, true, &fields[k]))
        .filter(|n| !n.ions.is_empty())
        .collect();
    let mut by_run: BTreeMap<u32, (usize, usize)> = BTreeMap::new();
    for n in &out {
        let e = by_run.entry(n.run).or_default();
        e.0 += 1;
        e.1 += usize::from(n.decoy);
    }
    for (run, (rows, decoys)) in by_run {
        let pct = if rows == 0 {
            0.0
        } else {
            100.0 * decoys as f64 / rows as f64
        };
        log::info!(
            target: "dia",
            "nomination, run {run}: {rows} rows ({pct:.1} % decoys) at dia_llr > {NOMINATE_MIN_LLR}"
        );
    }
    out.extend(sibs);
    Ok(out)
}

/// Predicted 1/K0 (Vs/cm2) of the nominated (peptidoform, charge) pairs, sorted by pair.
struct PairK0 {
    pairs: Vec<(u32, u8)>,
    k0: Vec<f32>,
}

impl PairK0 {
    /// The prediction of `form` at `charge`; NaN when it has none.
    fn get(&self, form: u32, charge: u8) -> f64 {
        self.pairs
            .binary_search(&(form, charge))
            .map_or(f64::NAN, |k| f64::from(self.k0[k]))
    }
}

/// Predicted 1/K0 of the (peptidoform, charge) `pairs`, targets and decoys alike, each from its
/// own sequence. Empty without a CCS source.
fn predicted_k0(
    table: &PinTable,
    pairs: impl Iterator<Item = (u32, u8)>,
    predictors: &Predictors,
) -> Result<PairK0, String> {
    if !predictors.has_ccs() {
        return Ok(PairK0 {
            pairs: Vec::new(),
            k0: Vec::new(),
        });
    }
    let mut pairs: Vec<(u32, u8)> = pairs.collect();
    pairs.par_sort_unstable();
    pairs.dedup();
    let k0 = predictors.predict_k0(&table.forms, &pairs)?;
    Ok(PairK0 { pairs, k0 })
}

/// Predicted RT, its missing flag, Peptide, Proteins and SpecId of a PIN row.
type PinFields = (f64, bool, String, String, String);

/// Predicted RT, its missing flag, Peptide, Proteins and SpecId of the wanted PIN rows (sorted
/// row indices).
fn pin_fields(pin: &Path, want: &[usize]) -> Result<Vec<PinFields>, String> {
    let cols: std::cell::OnceCell<[usize; 5]> = std::cell::OnceCell::new();
    let mut out = Vec::with_capacity(want.len());
    crate::dia::blocks::read_blocks(
        pin,
        |header| {
            let h: Vec<&str> = header.split('\t').collect();
            let at = |n: &str| {
                h.iter()
                    .position(|c| *c == n)
                    .ok_or_else(|| format!("{}: PIN has no {n} column", pin.display()))
            };
            let _ = cols.set([
                at("SpecId")?,
                at("andesrt_predicted_rt")?,
                at("andesrt_missing")?,
                at("Peptide")?,
                at("Proteins")?,
            ]);
            Ok(())
        },
        |first, lines| {
            let Some(&[c_id, c_rt, c_miss, c_pep, c_prot]) = cols.get() else {
                return Err(format!("{}: empty PIN", pin.display()));
            };
            let lo = want.partition_point(|&i| i < first);
            let hi = want.partition_point(|&i| i < first + lines.len());
            let rows: Vec<Result<PinFields, String>> = want[lo..hi]
                .par_iter()
                .map(|&idx| {
                    let x: Vec<&str> = lines[idx - first].split('\t').collect();
                    if x.len() <= c_prot.max(c_pep).max(c_rt).max(c_miss) {
                        return Err(format!("{}: PIN row {} is short", pin.display(), idx + 2));
                    }
                    Ok((
                        x[c_rt].trim().parse().unwrap_or(f64::NAN),
                        x[c_miss].trim().parse::<f64>() != Ok(0.0),
                        x[c_pep].to_string(),
                        x[c_prot..].join(";"),
                        x[c_id].to_string(),
                    ))
                })
                .collect();
            for r in rows {
                out.push(r?);
            }
            Ok(())
        },
    )?;
    if out.len() != want.len() {
        return Err(format!(
            "{}: {} of {} nominee rows found",
            pin.display(),
            out.len(),
            want.len()
        ));
    }
    Ok(out)
}
