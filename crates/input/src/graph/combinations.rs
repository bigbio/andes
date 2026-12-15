//! Phased multi-alteration combination enumeration for graph entries.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::annotations::Row;
use md5::{Digest, Md5};
use model::PriorTier;

use super::tables::{GraphAlteration, GraphTables};
use super::GraphError;

struct Combination {
    protein_id: String,
    edits: Vec<(u32, u32, String, String)>,
    samples: BTreeSet<String>,
}

pub(super) fn phased_rows(
    tables: &GraphTables,
    md5s: &HashMap<String, String>,
    max_alterations: usize,
) -> Result<Vec<Row>, GraphError> {
    let max_alterations = max_alterations.min(8);
    if max_alterations < 2 {
        return Ok(Vec::new());
    }
    let alterations: HashMap<&str, &GraphAlteration> = tables
        .alterations
        .iter()
        .map(|a| (a.alteration_id.as_str(), a))
        .collect();
    let mut groups: BTreeMap<(String, Option<String>, u8), Vec<&GraphAlteration>> = BTreeMap::new();
    for carrier in &tables.carriers {
        let Some(haplotype) = carrier.haplotype else {
            continue;
        };
        let Some(alteration) = alterations.get(carrier.alteration_id.as_str()) else {
            continue;
        };
        if alteration.kind == "identity" {
            continue;
        }
        groups
            .entry((
                carrier.sample_id.clone(),
                carrier.phase_set.clone(),
                haplotype,
            ))
            .or_default()
            .push(*alteration);
    }

    let mut combinations: BTreeMap<Vec<String>, Combination> = BTreeMap::new();
    for ((sample_id, _phase_set, _haplotype), carriers) in groups {
        let mut by_protein: BTreeMap<String, Vec<&GraphAlteration>> = BTreeMap::new();
        for alteration in carriers {
            by_protein
                .entry(alteration.protein_id.clone())
                .or_default()
                .push(alteration);
        }
        for (_protein_id, mut alterations) in by_protein {
            alterations.sort_by(|a, b| {
                (a.start, a.end, a.alteration_id.as_str()).cmp(&(
                    b.start,
                    b.end,
                    b.alteration_id.as_str(),
                ))
            });
            alterations.dedup_by(|a, b| a.alteration_id == b.alteration_id);
            if alterations.len() < 2 {
                continue;
            }
            let mut chosen = Vec::new();
            enumerate(
                &alterations,
                0,
                max_alterations,
                &mut chosen,
                &sample_id,
                &mut combinations,
            );
        }
    }

    let mut rows = Vec::new();
    for (ids, combination) in combinations {
        let Some(md5) = md5s.get(&combination.protein_id) else {
            continue;
        };
        let key = ids.join("+");
        let digest = Md5::digest(key.as_bytes());
        let id = digest
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect::<String>();
        rows.push(Row {
            id,
            reference: combination.protein_id,
            md5: md5.clone(),
            edits: combination.edits,
            mods: Vec::new(),
            processing: None,
            source: format!(
                "pgatk-graph:combination:samples={}",
                combination
                    .samples
                    .into_iter()
                    .collect::<Vec<_>>()
                    .join(",")
            ),
            tier: PriorTier::Sample,
        });
    }
    Ok(rows)
}

fn enumerate(
    alterations: &[&GraphAlteration],
    start_idx: usize,
    max_alterations: usize,
    chosen: &mut Vec<usize>,
    sample_id: &str,
    combinations: &mut BTreeMap<Vec<String>, Combination>,
) {
    if chosen.len() >= 2 {
        let edits: Vec<&GraphAlteration> = chosen.iter().map(|&i| alterations[i]).collect();
        let ids: Vec<String> = edits.iter().map(|a| a.alteration_id.clone()).collect();
        let entry = combinations.entry(ids).or_insert_with(|| Combination {
            protein_id: edits[0].protein_id.clone(),
            edits: edits
                .iter()
                .map(|a| (a.start, a.end, a.ref_aa.clone(), a.alt_aa.clone()))
                .collect(),
            samples: BTreeSet::new(),
        });
        entry.samples.insert(sample_id.to_string());
    }
    if chosen.len() == max_alterations {
        return;
    }
    for i in start_idx..alterations.len() {
        if let Some(&last) = chosen.last() {
            let last = alterations[last];
            if is_terminal(last) {
                break;
            }
            if last.end > alterations[i].start {
                continue;
            }
            if last.start == last.end
                && alterations[i].start == alterations[i].end
                && last.start == alterations[i].start
            {
                continue;
            }
        }
        chosen.push(i);
        enumerate(
            alterations,
            i + 1,
            max_alterations,
            chosen,
            sample_id,
            combinations,
        );
        chosen.pop();
    }
}

fn is_terminal(alteration: &GraphAlteration) -> bool {
    if matches!(alteration.kind.as_str(), "stop_gained" | "stop_lost") {
        return true;
    }
    alteration
        .consequence
        .as_deref()
        .is_some_and(|consequence| {
            let consequence = consequence.to_ascii_lowercase();
            consequence.contains("frameshift")
                || consequence.contains("stop_gained")
                || consequence.contains("stop_lost")
        })
}
