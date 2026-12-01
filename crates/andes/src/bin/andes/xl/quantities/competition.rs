//! What each transfer competition holds: one debug line per competition, and one warning that
//! names the competitions where no transfer reaches the transfer q-value threshold, with the
//! counts that show why.

use std::collections::BTreeMap;

use output::statistics::thousands;
use quant::tdc::{fewest_targets_for, Competition};

use super::{Row, Settings};

/// Most competitions the warning names; it counts the others.
const MAX_LISTED: usize = 5;

/// One transfer competition: a run, or the runs of one sample of the SDRF.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Stratum {
    /// The run's file stem, or the sample's `source name`.
    pub(super) name: String,
    pub(super) runs: usize,
    pub(super) attempted: usize,
    pub(super) measured: usize,
    /// The transfers at or below the transfer q-value threshold.
    pub(super) accepted: usize,
    pub(super) competition: Competition,
}

/// The transfer competitions of `rows` (the transfers, scored by `score_rows`) with the summary
/// of each from `competitions`, in stratum order. A competition is named after its sample in
/// `sample_names` (empty without an SDRF) or else after its run in `run_names`.
pub(super) fn strata(
    rows: &[Row],
    competitions: &BTreeMap<usize, Competition>,
    settings: &Settings,
    run_names: &[&str],
    sample_names: &[String],
) -> Vec<Stratum> {
    let mut counts: BTreeMap<usize, (usize, usize, usize)> = BTreeMap::new();
    for row in rows {
        let c = counts.entry(settings.stratum(row.spot.run)).or_default();
        c.0 += 1;
        c.1 += usize::from(row.feature.is_some());
        c.2 += usize::from(row.q.is_some_and(|q| q <= settings.transfer_fdr));
    }
    competitions
        .iter()
        .map(|(&key, competition)| {
            let (attempted, measured, accepted) = counts.get(&key).copied().unwrap_or_default();
            let name = if sample_names.is_empty() {
                run_names.get(key).map(|r| (*r).to_string())
            } else {
                sample_names.get(key).cloned()
            };
            Stratum {
                name: name.unwrap_or_else(|| format!("sample {key}")),
                runs: (0..run_names.len())
                    .filter(|&r| settings.stratum(r) == key)
                    .count(),
                attempted,
                measured,
                accepted,
                competition: *competition,
            }
        })
        .collect()
}

/// Logs one debug line per competition, and one warning for the competitions with a scored
/// transfer or decoy and no transfer at or below the threshold.
pub(super) fn report(strata: &[Stratum], settings: &Settings, sdrf: bool) {
    let alpha = settings.transfer_fdr;
    for s in strata {
        log::debug!(
            target: "xl-mbr",
            "transfer competition {} ({}): {} transfers and {} decoys won, smallest q {}, {} at \
             q <= {alpha}",
            s.name,
            runs(s.runs),
            thousands(s.competition.targets as usize),
            thousands(s.competition.decoys as usize),
            s.competition
                .best
                .map_or_else(|| "none".to_string(), |b| format!("{:.3}", b.q)),
            thousands(s.accepted)
        );
    }
    if let Some(message) = unreached_warning(strata, alpha, sdrf) {
        log::warn!(target: "xl-mbr", "{message}");
    }
}

/// The warning for the competitions where transfers or decoys won and no transfer reaches
/// `alpha`; `None` when there is none.
pub(super) fn unreached_warning(strata: &[Stratum], alpha: f64, sdrf: bool) -> Option<String> {
    let unreached: Vec<&Stratum> = strata
        .iter()
        .filter(|s| s.competition.targets + s.competition.decoys > 0 && s.accepted == 0)
        .collect();
    if unreached.is_empty() {
        return None;
    }
    let mut listed: Vec<String> = unreached
        .iter()
        .take(MAX_LISTED)
        .map(|s| describe(s, alpha))
        .collect();
    if unreached.len() > MAX_LISTED {
        listed.push(format!(
            "and {} more",
            thousands(unreached.len() - MAX_LISTED)
        ));
    }
    let needed = fewest_targets_for(alpha).map_or_else(
        || "more transfers than any competition holds".to_string(),
        |n| {
            format!(
                "at least {} transfers above its first decoy win, and about {} more for each \
                 further decoy win",
                thousands(n as usize),
                thousands(n as usize)
            )
        },
    );
    let grouping = if sdrf {
        "With --sdrf the runs of one source name compete together, so replicate injections of \
         one sample should share their source name"
    } else {
        "Without --sdrf each run is its own competition; runs of one sample compete together \
         when an SDRF (--sdrf) gives them one source name"
    };
    Some(format!(
        "no transfer reaches q <= {alpha} in {} of {} transfer competitions, so their runs get \
         no transferred values: {}. A competition reaches q <= {alpha} only with {needed}. \
         {grouping}. Transfers into a run of another sample or fraction are mostly ions that \
         are absent there and are expected to fail. --quant-transfer-fdr sets the threshold",
        thousands(unreached.len()),
        thousands(strata.len()),
        listed.join("; ")
    ))
}

/// One competition of the warning: its counts, its smallest q-value and what ranks above its
/// first decoy win.
fn describe(s: &Stratum, alpha: f64) -> String {
    let c = &s.competition;
    let mut out = format!(
        "{} ({}): {} attempted, {} measured, {} transfers and {} decoys won",
        s.name,
        runs(s.runs),
        thousands(s.attempted),
        thousands(s.measured),
        thousands(c.targets as usize),
        thousands(c.decoys as usize)
    );
    if let Some(best) = c.best {
        out.push_str(&format!(
            ", smallest q {:.3} ({} transfers, {} decoys)",
            best.q,
            thousands(best.targets as usize),
            thousands(best.decoys as usize)
        ));
    }
    if c.decoys == 0 {
        out.push_str(", no decoy won");
    } else if c.above_first_decoy == 0 {
        out.push_str(", a decoy has the highest score");
    } else {
        out.push_str(&format!(
            ", {} transfers above the first decoy win",
            thousands(c.above_first_decoy as usize)
        ));
    }
    if c.unreachable(alpha) {
        out.push_str(&match fewest_targets_for(alpha) {
            Some(n) => format!(
                ", fewer transfers won than the {} that q <= {alpha} needs even with no decoy win",
                thousands(n as usize)
            ),
            None => format!(", no number of transfers reaches q <= {alpha}"),
        });
    }
    out
}

/// `n` runs, as "1 run" or "n runs".
fn runs(n: usize) -> String {
    if n == 1 {
        "1 run".to_string()
    } else {
        format!("{} runs", thousands(n))
    }
}

#[cfg(test)]
#[path = "tests/competition.rs"]
mod tests;
