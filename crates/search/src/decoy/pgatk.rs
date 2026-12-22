//! The four protein-level decoy generators of `pgatk generate-decoy`.
//!
//! These are kept separate from the search's native peptide-level strategies: they are
//! byte-compatible ports of `protein-reverse`, `protein-shuffle`, `decoypyrat` and
//! `pgdbdeep`, and are applied to the target proteins of the search database before the
//! search index is built.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use fancy_regex::Regex;
use indexmap::IndexSet;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::SeedableRng;

use model::protein::{Protein, ProteinDb};

use super::DecoyStrategy;
use super::Proteases;

const DEFAULT_MAX_ITERATIONS: usize = 100;

pub(super) struct Built {
    pub(super) proteins: Vec<Protein>,
    pub(super) no_alternative: Vec<String>,
}

/// Build the decoy proteins of one of the pgatk strategies.
pub(super) fn build(
    target: &ProteinDb,
    prefix: &str,
    strategy: DecoyStrategy,
    seed: u64,
    proteases: &Proteases,
) -> Built {
    let mut rng = StdRng::seed_from_u64(seed);
    let enzyme_name = enzyme_name(proteases);
    let (_, sites) = enzyme_rule(enzyme_name).unwrap_or(("", ""));
    let min_length = proteases.min_length as usize;
    /* pgatk pgdbdeep uses the target digest with zero missed cleavages */
    let max_missed = 0usize;
    match strategy {
        DecoyStrategy::ProteinReverse => Built {
            proteins: target
                .proteins
                .iter()
                .map(|p| decoy_protein(p, prefix, p.sequence.iter().rev().copied().collect()))
                .collect(),
            no_alternative: Vec::new(),
        },
        DecoyStrategy::ProteinShuffle => Built {
            proteins: target
                .proteins
                .iter()
                .map(|p| {
                    let mut sequence = p.sequence.clone();
                    sequence.shuffle(&mut rng);
                    decoy_protein(p, prefix, sequence)
                })
                .collect(),
            no_alternative: Vec::new(),
        },
        DecoyStrategy::DecoyPyrat => {
            decoypyrat(target, prefix, enzyme_name, sites, min_length, &mut rng)
        }
        DecoyStrategy::Pgdbdeep => pgdbdeep(
            target,
            prefix,
            enzyme_name,
            sites,
            min_length,
            max_missed,
            &mut rng,
        ),
        _ => unreachable!("not a pgatk strategy"),
    }
}

fn decoy_protein(target: &Protein, prefix: &str, sequence: Vec<u8>) -> Protein {
    Protein {
        accession: format!("{prefix}_{}", target.accession),
        description: target.description.clone(),
        sequence,
        annotation: None,
    }
}

fn enzyme_name(proteases: &Proteases) -> &'static str {
    match proteases.primary {
        model::enzyme::Enzyme::Trypsin => "Trypsin",
        model::enzyme::Enzyme::Chymotrypsin => "Chymotrypsin",
        model::enzyme::Enzyme::LysC => "Lys-C",
        model::enzyme::Enzyme::AspN => "Asp-N",
        model::enzyme::Enzyme::GluC => "Glu-C",
        model::enzyme::Enzyme::LysN => "Lys-N",
        model::enzyme::Enzyme::ArgC => "Arg-C",
        model::enzyme::Enzyme::AlphaLP => "alphaLP",
        model::enzyme::Enzyme::NoCleavage | model::enzyme::Enzyme::NonSpecific => {
            "unspecific cleavage"
        }
    }
}

fn decoypyrat(
    target: &ProteinDb,
    prefix: &str,
    enzyme_name: &'static str,
    sites: &'static str,
    min_length: usize,
    rng: &mut StdRng,
) -> Built {
    let mut upeps: IndexSet<String> = IndexSet::new();
    let mut dpeps: IndexSet<String> = IndexSet::new();
    let mut sequences = Vec::with_capacity(target.proteins.len());
    for protein in &target.proteins {
        let mut seq = String::from_utf8_lossy(&protein.sequence).into_owned();
        seq = seq.replace('I', "L");
        for peptide in cleave(&seq, enzyme_name, 0, min_length) {
            upeps.insert(peptide);
        }
        let decoy = revswitch(&seq, false, sites);
        for peptide in cleave(&decoy, enzyme_name, 0, min_length) {
            dpeps.insert(peptide);
        }
        sequences.push(decoy);
    }

    let non_decoys: IndexSet<String> = upeps.intersection(&dpeps).cloned().collect();
    if non_decoys.is_empty() {
        return Built {
            proteins: target
                .proteins
                .iter()
                .zip(sequences)
                .map(|(p, seq)| decoy_protein(p, prefix, seq.into_bytes()))
                .collect(),
            no_alternative: Vec::new(),
        };
    }

    let mut alternatives: HashMap<String, String> = HashMap::new();
    let mut no_alternative = Vec::new();
    for peptide in &non_decoys {
        let mut candidate = peptide.clone();
        let mut i = 0usize;
        while upeps.contains(&candidate) && i < DEFAULT_MAX_ITERATIONS {
            i += 1;
            candidate = shuffle_peptide(peptide, rng);
            if &candidate == peptide {
                i = DEFAULT_MAX_ITERATIONS;
            }
        }
        if i == DEFAULT_MAX_ITERATIONS {
            no_alternative.push(peptide.clone());
        } else {
            alternatives.insert(peptide.clone(), candidate);
        }
    }

    Built {
        proteins: target
            .proteins
            .iter()
            .zip(sequences)
            .map(|(p, mut seq)| {
                for peptide in cleave(&seq, enzyme_name, 0, min_length) {
                    if let Some(alternative) = alternatives.get(&peptide) {
                        seq = seq.replace(&peptide, alternative);
                    }
                }
                decoy_protein(p, prefix, seq.into_bytes())
            })
            .collect(),
        no_alternative,
    }
}

fn pgdbdeep(
    target: &ProteinDb,
    prefix: &str,
    enzyme_name: &'static str,
    sites: &'static str,
    min_length: usize,
    max_missed: usize,
    rng: &mut StdRng,
) -> Built {
    let mut upeps: IndexSet<String> = IndexSet::new();
    for protein in &target.proteins {
        let seq = String::from_utf8_lossy(&protein.sequence).replace('I', "L");
        for peptide in cleave(&seq, enzyme_name, max_missed, min_length) {
            upeps.insert(peptide);
        }
    }

    let mut no_alternative: IndexSet<String> = IndexSet::new();
    let mut proteins = Vec::with_capacity(target.proteins.len());
    for protein in &target.proteins {
        let mut segments = Vec::new();
        for segment in String::from_utf8_lossy(&protein.sequence).split('*') {
            if segment.is_empty() {
                continue;
            }
            let segment = segment.replace('I', "L");
            let decoy = revswitch(&segment, false, sites);
            let mut checked = Vec::new();
            for peptide in cleave(&decoy, enzyme_name, 0, 0) {
                if peptide.len() < min_length || !upeps.contains(&peptide) {
                    checked.push(peptide);
                    continue;
                }
                let mut candidate = String::new();
                if !no_alternative.contains(&peptide) {
                    candidate = peptide.clone();
                    let mut i = 0usize;
                    while upeps.contains(&candidate) && i < DEFAULT_MAX_ITERATIONS {
                        i += 1;
                        candidate = shuffle_peptide(&candidate, rng);
                        if candidate == peptide {
                            i = DEFAULT_MAX_ITERATIONS;
                        }
                        if i == DEFAULT_MAX_ITERATIONS {
                            no_alternative.insert(peptide.clone());
                            candidate.clear();
                        }
                    }
                }
                if !candidate.is_empty() {
                    checked.push(candidate);
                }
            }
            if !checked.is_empty() {
                segments.push(checked.concat());
            }
        }
        proteins.push(decoy_protein(
            protein,
            prefix,
            segments.join("*").into_bytes(),
        ));
    }

    Built {
        proteins,
        no_alternative: no_alternative.into_iter().collect(),
    }
}

fn shuffle_peptide(peptide: &str, rng: &mut StdRng) -> String {
    let mut chars: Vec<char> = peptide.chars().collect();
    let Some(last) = chars.pop() else {
        return String::new();
    };
    chars.shuffle(rng);
    chars.push(last);
    chars.into_iter().collect()
}

fn enzyme_rule(name: &str) -> Option<(&'static str, &'static str)> {
    Some(match name {
        "Trypsin" => ("(?<=[KRX])(?!P)", "KR"),
        "Trypsin/P" => ("(?<=[KRX])", "KR"),
        "Chymotrypsin" => ("(?<=[FYWLJX])(?!P)", "FYWLJ"),
        "Chymotrypsin/P" => ("(?<=[FYWLJX])", "FYWLJ"),
        "Lys-C" => ("(?<=[KX])(?!P)", "K"),
        "Lys-N" => ("(?=[KX])", "K"),
        "Asp-N" => ("(?=[DBX])", "DB"),
        "Glu-C" => ("(?<=[DBEZX])(?!P)", "DBEZX"),
        "Arg-C" => ("(?<=[RX])(?!P)", "R"),
        "alphaLP" => ("(?<=[TASVX])", "TASVX"),
        "unspecific cleavage" => ("(?<=[A-Z])", ""),
        _ => return None,
    })
}

type CleavageRegexCache = Mutex<HashMap<&'static str, Option<Arc<Regex>>>>;

fn cached_regex(rule: &'static str) -> Option<Arc<Regex>> {
    static CACHE: OnceLock<CleavageRegexCache> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    {
        let guard = cache
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some(regex) = guard.get(rule) {
            return regex.clone();
        }
    }
    let regex = Regex::new(rule).ok().map(Arc::new);
    cache
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .insert(rule, regex.clone());
    regex
}

fn cleave(
    sequence: &str,
    enzyme_name: &'static str,
    missed_cleavages: usize,
    min_length: usize,
) -> Vec<String> {
    let Some((rule, _)) = enzyme_rule(enzyme_name) else {
        return Vec::new();
    };
    let Some(regex) = cached_regex(rule) else {
        return Vec::new();
    };
    let ml = missed_cleavages + 2;
    let mut cleavage_sites: std::collections::VecDeque<Option<usize>> =
        std::collections::VecDeque::with_capacity(ml);
    cleavage_sites.push_back(Some(0));
    let mut cl = 1usize;
    let mut out: IndexSet<String> = IndexSet::new();
    let mut ends: Vec<Option<usize>> = regex
        .find_iter(sequence)
        .map(|m| m.map(|m| Some(m.end())).unwrap_or(None))
        .collect();
    ends.push(None);
    for end in ends {
        if cleavage_sites.len() == ml {
            cleavage_sites.pop_front();
        }
        cleavage_sites.push_back(end);
        if cl < ml {
            cl += 1;
        }
        for j in 0..cl.saturating_sub(1) {
            let start = cleavage_sites[j].unwrap_or(0);
            let stop = cleavage_sites
                .back()
                .copied()
                .flatten()
                .unwrap_or(sequence.len());
            let peptide = &sequence[start..stop];
            if !peptide.is_empty() && peptide.len() >= min_length {
                out.insert(peptide.to_string());
            }
        }
    }
    out.into_iter().collect()
}

fn revswitch(protein: &str, no_switch: bool, sites: &str) -> String {
    let mut revseq: Vec<char> = protein.chars().rev().collect();
    if !no_switch {
        for i in 1..revseq.len() {
            if sites.contains(revseq[i]) {
                revseq.swap(i - 1, i);
            }
        }
    }
    revseq.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::protein::Protein;

    fn db() -> ProteinDb {
        ProteinDb {
            proteins: vec![Protein {
                accession: "P1".into(),
                description: "P1".into(),
                sequence: b"PEPTIDEK".to_vec(),
                annotation: None,
            }],
        }
    }

    #[test]
    fn reverse_is_whole_sequence() {
        let built = build(
            &db(),
            "DECOY",
            DecoyStrategy::ProteinReverse,
            42,
            &Proteases::default(),
        );
        assert_eq!(built.proteins[0].sequence, b"KEDITPEP");
        assert_eq!(built.proteins[0].accession, "DECOY_P1");
    }

    #[test]
    fn decoypyrat_uses_revswitch() {
        let built = build(
            &db(),
            "DECOY",
            DecoyStrategy::DecoyPyrat,
            42,
            &Proteases::default(),
        );
        assert_eq!(built.proteins[0].sequence, b"KEDLTPEP");
    }
}

#[cfg(test)]
mod golden {
    use super::*;
    use crate::decoy::{decoy_db, Proteases};

    fn target() -> ProteinDb {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/pgatk_decoy/test_db.fa");
        input::load_protein_database(&path, &input::UniProtOptions::default())
            .expect("load target")
            .db
    }

    fn expected(name: &str) -> Vec<(String, String)> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/pgatk_decoy")
            .join(name);
        let text = std::fs::read_to_string(path).expect("read golden");
        let mut out = Vec::new();
        let mut header = String::new();
        let mut sequence = String::new();
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix('>') {
                if !header.is_empty() {
                    out.push((header.clone(), sequence.clone()));
                }
                header = rest.to_string();
                sequence.clear();
            } else if !line.trim().is_empty() {
                sequence.push_str(line.trim());
            }
        }
        if !header.is_empty() {
            out.push((header.clone(), sequence.clone()));
        }
        out
    }

    fn check(strategy: DecoyStrategy, file: &str) {
        let proteases = Proteases {
            max_missed_cleavages: 0,
            ..Proteases::default()
        };
        let db = target();
        let decoys = decoy_db(&db, "DECOY", strategy, 42, &proteases);
        let want: Vec<(String, String)> = expected(file)
            .into_iter()
            .filter(|(header, _)| header.starts_with("DECOY_"))
            .map(|(header, sequence)| {
                (
                    header.split_whitespace().next().unwrap_or("").to_string(),
                    sequence,
                )
            })
            .collect();
        let got: Vec<(String, String)> = decoys
            .proteins
            .iter()
            .map(|p| {
                (
                    p.accession.clone(),
                    String::from_utf8_lossy(&p.sequence).into_owned(),
                )
            })
            .collect();
        assert_eq!(got, want, "{strategy:?}");
    }

    #[test]
    fn byte_parity_with_pgatk() {
        check(DecoyStrategy::ProteinReverse, "protein-reverse.fa");
        check(DecoyStrategy::ProteinShuffle, "protein-shuffle.fa");
        check(DecoyStrategy::DecoyPyrat, "decoypyrat.fa");
        check(DecoyStrategy::Pgdbdeep, "pgdbdeep.fa");
    }
}
