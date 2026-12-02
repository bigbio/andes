//! Isotope-peak overlaps of every extract row with the other known ions of its run.

use super::{probe_mz, ExtractRow, Role};
use quant::decoys::Hypothesis;
use quant::library::Library;
use quant::overlap;

/// Fills `claim.overlap_n` and `claim.overlap_share` of every row with a fit (targets and every
/// decoy hypothesis): the identified targets of the run (identity decoys left out) whose isotope
/// peaks sit on the row's used traces (`quant::overlap`).
/// `series[p]` is the scan series of library entry `p` (FAIMS compensation voltage group).
pub(super) fn assign_overlaps(
    rows: &mut [ExtractRow],
    lib: &Library,
    series: &[u32],
    tol_ppm: f64,
) {
    let mut identity_decoy = vec![false; lib.meta.len()];
    for e in lib.entries.iter().filter(|e| e.identity_decoy) {
        if let Some(d) = identity_decoy.get_mut(e.precursor as usize) {
            *d = true;
        }
    }
    let known: Vec<overlap::Known> = rows
        .iter()
        .filter(|r| {
            r.kind == Hypothesis::Target
                && r.role == Role::Identified
                && !identity_decoy
                    .get(r.precursor as usize)
                    .copied()
                    .unwrap_or(false)
        })
        .filter_map(|r| {
            let e = r.evidence.as_ref()?;
            let meta = &lib.meta[r.precursor as usize];
            Some(overlap::Known {
                precursor: r.precursor,
                series: series.get(r.precursor as usize).copied().unwrap_or(0),
                mz: meta.mz,
                charge: meta.charge,
                t0: e.t0,
                w: e.w,
                used: e.isotopes_used,
                heights: e.iso_heights,
            })
        })
        .collect();
    let (at, queries): (Vec<usize>, Vec<overlap::Query>) = rows
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let e = r.evidence.as_ref()?;
            let meta = &lib.meta[r.precursor as usize];
            Some((
                i,
                overlap::Query {
                    precursor: r.precursor,
                    series: series.get(r.precursor as usize).copied().unwrap_or(0),
                    mz: probe_mz(meta, r.kind),
                    charge: meta.charge,
                    t0: e.t0,
                    w: e.w,
                    used: e.isotopes_used,
                    heights: e.iso_heights,
                },
            ))
        })
        .unzip();
    for (i, o) in at.into_iter().zip(overlap::overlaps(&known, &queries, tol_ppm)) {
        rows[i].claim.overlap_n = o.n;
        rows[i].claim.overlap_share = o.share;
    }
}
