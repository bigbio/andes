//! Phased multi-alteration combination enumeration for graph entries.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use crate::annotations::Row;
use md5::{Digest, Md5};
use model::PriorTier;

use super::normalize_graph_edit;
use super::tables::{is_carrier, GraphAlteration, GraphTables};
use super::GraphError;

const MAX_COMBINATIONS_PER_HAPLOTYPE: usize = 100_000;
/// A combination is only kept when its reference span can be covered by one peptide of the
/// default maximum peptide length. Combining distant alterations would digest a long span and
/// attach combination accessions to peptides that observe only one edit.
const MAX_COMBINATION_SPAN_AA: u32 = 50;

struct Combination {
    protein_id: String,
    edits: Vec<(u32, u32, String, String)>,
    samples: BTreeSet<String>,
}

pub(super) fn phased_rows(
    tables: &GraphTables,
    md5s: &HashMap<String, String>,
    canonical: &HashMap<&str, &[u8]>,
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
    let raw_by_id: HashMap<&str, &str> = tables
        .proteins
        .iter()
        .map(|p| (p.protein_id.as_str(), p.sequence.as_str()))
        .collect();

    // Normalize only the alterations some carrier references, once per alteration.
    let mut normalized: HashMap<&str, GraphAlteration> = HashMap::new();
    for carrier in &tables.carriers {
        if !is_carrier(carrier.genotype.as_deref()) {
            continue;
        }
        let Some(&alteration) = alterations.get(carrier.alteration_id.as_str()) else {
            continue;
        };
        if alteration.kind == "identity" {
            continue;
        }
        if normalized.contains_key(alteration.alteration_id.as_str()) {
            continue;
        }
        let terminal = terminal_kind(alteration);
        let mut norm = alteration.clone();
        if let (Some(raw), Some(canon)) = (
            raw_by_id.get(alteration.protein_id.as_str()),
            canonical.get(alteration.protein_id.as_str()),
        ) {
            let (start, end, ref_aa, alt_aa) = normalize_graph_edit(
                raw,
                canon,
                alteration.start,
                alteration.end,
                &alteration.ref_aa,
                &alteration.alt_aa,
            );
            norm.start = start;
            norm.end = end;
            norm.ref_aa = ref_aa;
            norm.alt_aa = alt_aa;
        } else {
            norm.ref_aa = norm.ref_aa.to_ascii_uppercase();
            norm.alt_aa = norm.alt_aa.to_ascii_uppercase();
        }
        // Keep the terminal signal after truncation removed the literal `*` from alt_aa.
        if let Some(kind) = terminal {
            norm.kind = kind.to_string();
        }
        normalized.insert(alteration.alteration_id.as_str(), norm);
    }

    let mut groups: BTreeMap<(String, Option<String>, u8), Vec<&GraphAlteration>> = BTreeMap::new();
    for carrier in &tables.carriers {
        if !is_carrier(carrier.genotype.as_deref()) {
            continue;
        }
        let Some(haplotype) = carrier.haplotype else {
            continue;
        };
        let Some(alteration) = normalized.get(carrier.alteration_id.as_str()) else {
            continue;
        };
        groups
            .entry((
                carrier.sample_id.clone(),
                carrier.phase_set.clone(),
                haplotype,
            ))
            .or_default()
            .push(alteration);
    }

    let mut combinations: BTreeMap<Vec<String>, Combination> = BTreeMap::new();
    for ((sample_id, phase_set, haplotype), carriers) in groups {
        let mut by_protein: BTreeMap<String, Vec<&GraphAlteration>> = BTreeMap::new();
        for alteration in carriers {
            by_protein
                .entry(alteration.protein_id.clone())
                .or_default()
                .push(alteration);
        }
        let mut generated = 0usize;
        let mut truncated = false;
        for (protein_id, mut alterations) in by_protein {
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
            let completed = enumerate(
                &alterations,
                0,
                max_alterations,
                MAX_COMBINATIONS_PER_HAPLOTYPE,
                &mut chosen,
                &sample_id,
                &mut combinations,
                &mut generated,
                &mut truncated,
            );
            if !completed {
                log::warn!(
                    target: "database",
                    "graph combinations for sample {sample_id} phase_set {phase_set:?} \
                     haplotype {haplotype} protein {protein_id} truncated at \
                     {MAX_COMBINATIONS_PER_HAPLOTYPE} combinations; lower --graph-max-alterations \
                     or split the graph by sample"
                );
                break;
            }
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

#[allow(clippy::too_many_arguments)]
fn enumerate(
    alterations: &[&GraphAlteration],
    start_idx: usize,
    max_alterations: usize,
    cap: usize,
    chosen: &mut Vec<usize>,
    sample_id: &str,
    combinations: &mut BTreeMap<Vec<String>, Combination>,
    generated: &mut usize,
    truncated: &mut bool,
) -> bool {
    if chosen.len() >= 2 {
        if *generated >= cap {
            *truncated = true;
            return false;
        }
        *generated += 1;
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
        return true;
    }
    let first_start = chosen.first().map(|&i| alterations[i].start);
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
        if let Some(first_start) = first_start {
            if alterations[i].start.saturating_sub(first_start) > MAX_COMBINATION_SPAN_AA {
                break;
            }
            if alterations[i].end.saturating_sub(first_start) > MAX_COMBINATION_SPAN_AA {
                continue;
            }
        }
        chosen.push(i);
        let completed = enumerate(
            alterations,
            i + 1,
            max_alterations,
            cap,
            chosen,
            sample_id,
            combinations,
            generated,
            truncated,
        );
        chosen.pop();
        if !completed {
            return false;
        }
    }
    true
}

fn terminal_kind(alteration: &GraphAlteration) -> Option<&'static str> {
    let consequence = alteration
        .consequence
        .as_deref()
        .map(str::to_ascii_lowercase)
        .unwrap_or_default();
    let kind = alteration.kind.as_str();
    if kind == "frameshift" || consequence.contains("frameshift") {
        Some("frameshift")
    } else if kind == "stop_lost"
        || alteration.ref_aa.contains('*')
        || consequence.contains("stop_lost")
    {
        Some("stop_lost")
    } else if kind == "stop_gained"
        || alteration.alt_aa.contains('*')
        || consequence.contains("stop_gained")
    {
        Some("stop_gained")
    } else {
        None
    }
}

fn is_terminal(alteration: &GraphAlteration) -> bool {
    terminal_kind(alteration).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn alteration(id: &str, start: u32) -> GraphAlteration {
        GraphAlteration {
            alteration_id: id.to_string(),
            protein_id: "P1".to_string(),
            start,
            end: start + 1,
            ref_aa: "A".to_string(),
            alt_aa: "G".to_string(),
            kind: "substitution".to_string(),
            consequence: None,
        }
    }

    #[test]
    fn enumerate_stops_at_the_per_haplotype_cap() {
        let alterations: Vec<GraphAlteration> = (0..8)
            .map(|i| alteration(&format!("a{i}"), i * 2))
            .collect();
        let refs: Vec<&GraphAlteration> = alterations.iter().collect();
        let mut chosen = Vec::new();
        let mut combinations = BTreeMap::new();
        let mut generated = 0usize;
        let mut truncated = false;
        let completed = enumerate(
            &refs,
            0,
            3,
            5,
            &mut chosen,
            "S1",
            &mut combinations,
            &mut generated,
            &mut truncated,
        );
        assert!(!completed);
        assert!(truncated);
        assert_eq!(generated, 5);
        assert_eq!(combinations.len(), 5);
    }

    #[test]
    fn terminal_edits_are_detected_from_kind_alt_and_consequence() {
        let mut nonsense = alteration("n", 0);
        nonsense.kind = "substitution".to_string();
        nonsense.ref_aa = "Q".to_string();
        nonsense.alt_aa = "*".to_string();
        assert_eq!(terminal_kind(&nonsense), Some("stop_gained"));
        assert!(is_terminal(&nonsense));

        let mut frameshift = alteration("f", 0);
        frameshift.kind = "frameshift".to_string();
        assert_eq!(terminal_kind(&frameshift), Some("frameshift"));

        let mut consequence = alteration("c", 0);
        consequence.consequence = Some("frameshift_variant".to_string());
        assert_eq!(terminal_kind(&consequence), Some("frameshift"));

        let mut stop_lost = alteration("l", 0);
        stop_lost.kind = "substitution".to_string();
        stop_lost.ref_aa = "*".to_string();
        stop_lost.alt_aa = "Q".to_string();
        assert_eq!(terminal_kind(&stop_lost), Some("stop_lost"));

        let mut stop_lost_with_stop = alteration("ls", 0);
        stop_lost_with_stop.kind = "stop_lost".to_string();
        stop_lost_with_stop.ref_aa = "*".to_string();
        stop_lost_with_stop.alt_aa = "Q*".to_string();
        assert_eq!(terminal_kind(&stop_lost_with_stop), Some("stop_lost"));

        assert_eq!(terminal_kind(&alteration("plain", 0)), None);
        assert!(!is_terminal(&alteration("plain", 0)));
    }
}
