//! Multi-arm selection for the `widen` stages of a `tune` sample: the rescored rows of several search setups ("arms") on
//! one spectrum sample are merged per precursor (lowest q wins, targets and decoys together), and
//! the FDR is estimated on the winners. A winner that another arm explains with a different
//! peptide sequence is kept and counted as a sequence conflict.

use std::collections::HashMap;

/// q-value at or below which a row of another arm counts as a competing explanation of its scan.
pub(crate) const CONFLICT_Q: f64 = 0.05;

/// Smallest fraction of the previous set's accepted PSMs an arm must add to be kept.
pub(crate) const MIN_ARM_GAIN: f64 = 0.005;

/// Quantile of the accepted PSMs' |precursor error| that the derived tolerance must cover.
pub(crate) const ERROR_QUANTILE: f64 = 0.99;

/// Precursor tolerances, in ppm, the derived tolerance is rounded up to.
pub(crate) const TOLERANCE_LADDER_PPM: [f64; 4] = [5.0, 10.0, 20.0, 50.0];

/// Fewest accepted PSMs the error quantile is estimated from.
pub(crate) const MIN_ERROR_PSMS: usize = 100;

/// The binomial standard deviation of `targets` accepted out of `spectra` sampled spectra,
/// sqrt(n (1 - n / N)).
pub(crate) fn count_sd(targets: usize, spectra: usize) -> f64 {
    if spectra == 0 {
        return 0.0;
    }
    let n = targets as f64;
    let p = (n / spectra as f64).min(1.0);
    (n * (1.0 - p)).sqrt()
}

/// Whether `targets` is within the sampling noise of `best` on a sample of `spectra` spectra: the
/// difference is at most the standard deviation of the difference of two binomial counts.
pub(crate) fn within_noise(targets: usize, best: usize, spectra: usize) -> bool {
    let band = (count_sd(best, spectra).powi(2) + count_sd(targets, spectra).powi(2)).sqrt();
    best.saturating_sub(targets) as f64 <= band
}

/// The widest of the `(tolerance, targets)` results whose target count is within the sampling
/// noise ([`within_noise`]) of the best on a sample of `spectra` spectra; `None` without results.
pub(crate) fn widest_within_noise(results: &[(f64, usize)], spectra: usize) -> Option<f64> {
    let best = results.iter().map(|r| r.1).max()?;
    results
        .iter()
        .filter(|r| within_noise(r.1, best, spectra))
        .map(|r| r.0)
        .max_by(f64::total_cmp)
}

/// One rescored row (target or decoy) of an arm.
#[derive(Debug, Clone)]
pub(crate) struct ArmRow {
    /// Index of the precursor (a spectrum and its experimental mass); a precursor has the same
    /// index in every arm.
    pub(crate) scan: usize,
    pub(crate) q: f64,
    pub(crate) is_target: bool,
    /// The rescorer's peptide, flanking residues and modifications included.
    pub(crate) peptide: String,
    /// Precursor mass error of the match, in ppm, after its isotope offset.
    pub(crate) error_ppm: f64,
    /// The least q-value the row is accepted at when it wins: the q of an open-stage target
    /// within its mass-offset group; 0 for the other rows.
    pub(crate) accept_q: f64,
}

/// The best row of a scan over all arms.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Winner {
    pub(crate) scan: usize,
    /// Index of the arm the winning row came from.
    pub(crate) arm: usize,
    /// Index of the winning row in its arm's rows.
    pub(crate) row: usize,
    pub(crate) q: f64,
    pub(crate) is_target: bool,
    /// Another arm explains the scan with a different peptide sequence at q <= [`CONFLICT_Q`].
    pub(crate) conflict: bool,
    pub(crate) error_ppm: f64,
    /// The winning row's [`ArmRow::accept_q`].
    pub(crate) accept_q: f64,
}

/// The outcome of selecting over a set of arms.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Selection {
    /// Target winners accepted at the estimated FDR.
    pub(crate) accepted: usize,
    /// Winners (targets and decoys) that another arm explains with a different sequence; they
    /// are kept.
    pub(crate) conflicts: usize,
    /// |Precursor error| of the accepted targets, in ppm.
    pub(crate) errors_ppm: Vec<f64>,
}

/// One arm's line in the arm table of a `tune` sample: what it adds over the previous kept set.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Step {
    pub(crate) accepted: usize,
    /// Accepted PSMs gained over the previous kept set (negative when the arm loses PSMs).
    pub(crate) added: i64,
    /// `added` as a fraction of the previous kept set.
    pub(crate) vs_previous: f64,
    /// Accepted PSMs gained over the base arm alone, as a fraction of the base arm.
    pub(crate) vs_base: f64,
    pub(crate) conflicts: usize,
    /// The arm adds at least [`MIN_ARM_GAIN`] of the previous set.
    pub(crate) kept: bool,
}

/// The peptide sequence of a rescorer peptide: flanking residues, modification masses and
/// bracketed annotations removed, I written as L (I and L have the same mass).
pub(crate) fn sequence(peptide: &str) -> String {
    let b = peptide.as_bytes();
    let core = if b.len() >= 4 && b[1] == b'.' && b[b.len() - 2] == b'.' {
        &peptide[2..peptide.len() - 2]
    } else {
        peptide
    };
    let mut depth = 0usize;
    let mut out = String::with_capacity(core.len());
    for c in core.chars() {
        match c {
            '[' | '(' => depth += 1,
            ']' | ')' => depth = depth.saturating_sub(1),
            'I' if depth == 0 => out.push('L'),
            'A'..='Z' if depth == 0 => out.push(c),
            _ => {}
        }
    }
    out
}

fn wins(a: (usize, &ArmRow), b: (usize, &ArmRow)) -> bool {
    a.1.q
        .total_cmp(&b.1.q)
        .then(a.1.is_target.cmp(&b.1.is_target))
        .then(a.0.cmp(&b.0))
        .then(a.1.peptide.cmp(&b.1.peptide))
        .is_lt()
}

/// The lowest-q row of every scan over all arms, targets and decoys together. A tie in q goes to
/// the decoy, then to the earlier arm. Each winner carries its sequence-conflict flag: another
/// arm has a row (target or decoy) at q <= [`CONFLICT_Q`] whose sequence differs from the
/// winner's. Rows that differ only in modifications do not conflict. Sorted by scan.
pub(crate) fn winners(arms: &[&[ArmRow]]) -> Vec<Winner> {
    let mut best: HashMap<usize, (usize, usize, &ArmRow)> = HashMap::new();
    let mut near: HashMap<usize, Vec<(usize, String)>> = HashMap::new();
    for (arm, rows) in arms.iter().enumerate() {
        for (index, row) in rows.iter().enumerate() {
            best.entry(row.scan)
                .and_modify(|b| {
                    if wins((arm, row), (b.0, b.2)) {
                        *b = (arm, index, row);
                    }
                })
                .or_insert((arm, index, row));
            if row.q <= CONFLICT_Q {
                near.entry(row.scan)
                    .or_default()
                    .push((arm, sequence(&row.peptide)));
            }
        }
    }
    let mut out: Vec<Winner> = best
        .into_iter()
        .map(|(scan, (arm, index, row))| {
            let own = sequence(&row.peptide);
            let conflict = near
                .get(&scan)
                .is_some_and(|rows| rows.iter().any(|(a, s)| *a != arm && *s != own));
            Winner {
                scan,
                arm,
                row: index,
                q: row.q,
                is_target: row.is_target,
                conflict,
                error_ppm: row.error_ppm,
                accept_q: row.accept_q,
            }
        })
        .collect();
    out.sort_by_key(|w| w.scan);
    out
}

/// Which rows of `arms` a selection still reads once other arms are added: the winner of each
/// precursor, and every row at q <= [`CONFLICT_Q`] with another sequence than the winner's. A row
/// that lost never wins later, and a dropped row at q <= [`CONFLICT_Q`] has the sequence of a
/// winner that is at least as good, so the winners, their conflicts and the estimates over the
/// kept rows and any later arm are those over all rows.
pub(crate) fn needed(arms: &[&[ArmRow]]) -> Vec<Vec<bool>> {
    let best: HashMap<usize, (usize, usize)> = winners(arms)
        .into_iter()
        .map(|w| (w.scan, (w.arm, w.row)))
        .collect();
    arms.iter()
        .enumerate()
        .map(|(arm, rows)| {
            rows.iter()
                .enumerate()
                .map(|(index, row)| {
                    best.get(&row.scan).is_some_and(|&(a, r)| {
                        (a, r) == (arm, index)
                            || (row.q <= CONFLICT_Q
                                && sequence(&row.peptide) != sequence(&arms[a][r].peptide))
                    })
                })
                .collect()
        })
        .collect()
}

/// The estimated FDR at each position of a list sorted from best to worst, given whether each
/// entry is a target: (decoys + 1) / targets up to that position, made monotone from the end.
pub(crate) fn fdr_hat(is_target: &[bool]) -> Vec<f64> {
    let mut targets = 0usize;
    let mut decoys = 0usize;
    let mut out: Vec<f64> = is_target
        .iter()
        .map(|&t| {
            if t {
                targets += 1;
            } else {
                decoys += 1;
            }
            (decoys + 1) as f64 / targets.max(1) as f64
        })
        .collect();
    let mut lowest = f64::INFINITY;
    for v in out.iter_mut().rev() {
        lowest = lowest.min(*v);
        *v = lowest;
    }
    out
}

/// Selects over `arms`: per-precursor winners sorted by q (decoys first on ties), and the
/// targets with estimated FDR <= `fdr` accepted.
pub(crate) fn select(arms: &[&[ArmRow]], fdr: f64) -> Selection {
    let (kept, conflicts) = combine(arms, fdr);
    let errors_ppm: Vec<f64> = kept
        .iter()
        .filter(|(w, f)| w.is_target && *f <= fdr)
        .map(|(w, _)| w.error_ppm.abs())
        .collect();
    Selection {
        accepted: errors_ppm.len(),
        conflicts,
        errors_ppm,
    }
}

/// The per-precursor winners over `arms`, sorted by q (decoys first on ties), each with its
/// estimated FDR ([`fdr_hat`], raised to the winner's [`Winner::accept_q`]), and the number of
/// winners with a sequence conflict. A target whose [`Winner::accept_q`] is above `fdr` is not
/// accepted and is not counted among the targets that support the estimate of the others.
pub(crate) fn combine(arms: &[&[ArmRow]], fdr: f64) -> (Vec<(Winner, f64)>, usize) {
    let mut kept = winners(arms);
    let conflicts = kept.iter().filter(|w| w.conflict).count();
    kept.sort_by(|a, b| {
        a.q.total_cmp(&b.q)
            .then(a.is_target.cmp(&b.is_target))
            .then(a.scan.cmp(&b.scan))
    });
    let counted = |w: &Winner| !(w.is_target && w.accept_q > fdr);
    let labels: Vec<bool> = kept
        .iter()
        .filter(|w| counted(w))
        .map(|w| w.is_target)
        .collect();
    let mut estimates = fdr_hat(&labels).into_iter();
    let out = kept
        .into_iter()
        .map(|w| {
            let f = if counted(&w) {
                estimates.next().unwrap_or(f64::INFINITY)
            } else {
                w.accept_q
            };
            let f = f.max(w.accept_q);
            (w, f)
        })
        .collect();
    (out, conflicts)
}

/// The precursor tolerance the accepted PSMs ask for.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct DerivedTolerance {
    /// The [`ERROR_QUANTILE`] of the |precursor error|, in ppm.
    pub(crate) quantile_ppm: f64,
    /// The quantile rounded up to [`TOLERANCE_LADDER_PPM`] (its last value when the quantile is
    /// beyond it), never narrower than `floor_ppm`.
    pub(crate) tolerance_ppm: f64,
}

/// The tolerance derived from `abs_errors_ppm`, the |precursor error| of accepted PSMs, never
/// narrower than `floor_ppm`; `None` with fewer than [`MIN_ERROR_PSMS`] errors.
pub(crate) fn derived_tolerance(
    abs_errors_ppm: &[f64],
    floor_ppm: f64,
) -> Option<DerivedTolerance> {
    if abs_errors_ppm.len() < MIN_ERROR_PSMS {
        return None;
    }
    let mut sorted = abs_errors_ppm.to_vec();
    sorted.sort_by(f64::total_cmp);
    let n = sorted.len();
    let rank = ((ERROR_QUANTILE * n as f64).ceil() as usize).clamp(1, n);
    let quantile_ppm = sorted[rank - 1];
    let widest = TOLERANCE_LADDER_PPM[TOLERANCE_LADDER_PPM.len() - 1];
    let rung = TOLERANCE_LADDER_PPM
        .iter()
        .copied()
        .find(|&t| t >= quantile_ppm)
        .unwrap_or(widest);
    Some(DerivedTolerance {
        quantile_ppm,
        tolerance_ppm: rung.max(floor_ppm),
    })
}

fn fraction(added: i64, of: usize) -> f64 {
    if of > 0 {
        added as f64 / of as f64
    } else if added > 0 {
        f64::INFINITY
    } else {
        0.0
    }
}

/// The table line of an arm whose cumulative selection is `selection`, given the accepted PSMs of
/// the previous kept set and of the base arm alone.
pub(crate) fn step(previous: usize, base: usize, selection: &Selection) -> Step {
    let accepted = selection.accepted;
    let added = accepted as i64 - previous as i64;
    let vs_previous = fraction(added, previous);
    Step {
        accepted,
        added,
        vs_previous,
        vs_base: fraction(accepted as i64 - base as i64, base),
        conflicts: selection.conflicts,
        kept: added > 0 && vs_previous >= MIN_ARM_GAIN,
    }
}

#[cfg(test)]
#[path = "tests/arms.rs"]
mod tests;
