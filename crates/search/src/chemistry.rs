pub mod config;
pub(crate) mod mods;
pub mod places;

use std::collections::HashSet;

use model::modification::ModLocation;
use model::protein::ProteinDb;
use rustc_hash::{FxHashMap, FxHashSet};
use scoring_crate::RankScorer;

use crate::candidates::Candidate;
use crate::chemistry::config::RefineConfig;
pub use crate::chemistry::mods::{mod_count_and_class, refinement_aa_set};
use crate::chemistry::places::{protein_places, ProteinPlace};
use crate::decoy::{decoy_accession, whole_sequence_decoy_db, DecoyStrategy};
use crate::engine::PreparedSearch;
use crate::index::SearchIndex;
use crate::params::SearchParams;
use crate::psm::TopNQueue;
use crate::tdc::{confident_target_indices, ScoredLabel};

/// The best PSM of each non-empty queue as a target/decoy label, in queue order, with the
/// spectrum (queue) index and the primary candidate index of each label.
fn best_psm_labels(
    queues: &[TopNQueue],
    candidates: &[Candidate],
) -> (Vec<ScoredLabel>, Vec<(usize, usize)>) {
    let mut labels: Vec<ScoredLabel> = Vec::new();
    let mut best: Vec<(usize, usize)> = Vec::new();
    for (s, queue) in queues.iter().enumerate() {
        if let Some(top) = queue.peek_top() {
            let cand_idx = top.primary_candidate_idx() as usize;
            labels.push(ScoredLabel {
                score: top.rank_score,
                is_decoy: candidates[cand_idx].is_decoy,
            });
            best.push((s, cand_idx));
        }
    }
    (labels, best)
}

pub fn confident_base_peptides_with_source(
    queues: &[TopNQueue],
    candidates: &[Candidate],
    select_q: f64,
) -> Vec<(Vec<u8>, usize)> {
    let (labels, best) = best_psm_labels(queues, candidates);
    let mut seqs: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    for li in confident_target_indices(&labels, select_q) {
        let cand = &candidates[best[li].1];
        let backbone: Vec<u8> = cand.peptide.residues.iter().map(|aa| aa.residue).collect();
        let pi = cand.protein_index;
        seqs.entry(backbone)
            .and_modify(|e| *e = (*e).min(pi))
            .or_insert(pi);
    }

    let mut out: Vec<(Vec<u8>, usize)> = seqs.into_iter().collect();
    out.sort();
    out
}

pub fn unidentified_spectrum_indices(
    queues: &[TopNQueue],
    candidates: &[Candidate],
    report_q: f64,
) -> Vec<usize> {
    let (labels, best) = best_psm_labels(queues, candidates);
    let confident = confident_target_indices(&labels, report_q);
    let identified: HashSet<usize> = confident.iter().map(|&i| best[i].0).collect();

    (0..queues.len())
        .filter(|s| !identified.contains(s))
        .collect()
}

pub fn build_peptide_anchored_index(
    base_seqs: &[Vec<u8>],
    base_accessions: &[Option<String>],
    base_origins: &[Option<model::EntryOrigin>],
    decoy_prefix: &str,
    decoy_strategy: DecoyStrategy,
    seed: u64,
) -> SearchIndex {
    let minidb = ProteinDb {
        proteins: base_seqs
            .iter()
            .enumerate()
            .map(|(i, seq)| model::protein::Protein {
                accession: base_accessions
                    .get(i)
                    .and_then(|a| a.as_ref())
                    .filter(|acc| !acc.is_empty())
                    .cloned()
                    .unwrap_or_else(|| format!("BASEPEP_{i}")),
                description: String::new(),
                sequence: seq.clone(),
                annotation: base_origins.get(i).cloned().flatten().map(|o| {
                    std::sync::Arc::new(
                        model::ProteinAnnotation::new(Vec::new(), None).with_origin(Some(o)),
                    )
                }),
            })
            .collect(),
    };
    let combined = anchored_target_plus_decoy(&minidb, decoy_prefix, decoy_strategy, seed);
    SearchIndex::from_prebuilt(combined, decoy_prefix, None)
}

fn anchored_target_plus_decoy(
    minidb: &ProteinDb,
    decoy_prefix: &str,
    decoy_strategy: DecoyStrategy,
    seed: u64,
) -> ProteinDb {
    let interiors = ProteinDb {
        proteins: minidb
            .proteins
            .iter()
            .map(|p| model::protein::Protein {
                accession: p.accession.clone(),
                description: p.description.clone(),
                sequence: interior(&p.sequence).to_vec(),
                annotation: None,
            })
            .collect(),
    };
    let built = whole_sequence_decoy_db(&interiors, decoy_prefix, decoy_strategy, seed);
    let mut proteins = minidb.proteins.clone();
    proteins.extend(
        built
            .proteins
            .into_iter()
            .zip(minidb.proteins.iter())
            .map(|(mut d, t)| {
                let seq = &t.sequence;
                if seq.len() >= 2 {
                    let mut full = Vec::with_capacity(seq.len());
                    full.push(seq[0]);
                    full.extend_from_slice(&d.sequence);
                    full.push(seq[seq.len() - 1]);
                    d.sequence = full;
                }
                d.annotation = t.annotation.clone();
                d
            }),
    );
    ProteinDb { proteins }
}

fn anchors_at_protein_nterm(base_seqs: &[Vec<u8>], db: &ProteinDb) -> Vec<bool> {
    let starts: std::collections::HashSet<&[u8]> = db
        .proteins
        .iter()
        .flat_map(|p| {
            let s = p.sequence.as_slice();
            let met_cleaved = (s.first() == Some(&b'M') && s.len() > 1).then(|| &s[1..]);
            std::iter::once(s).chain(met_cleaved)
        })
        .collect();
    let lens: std::collections::BTreeSet<usize> = base_seqs.iter().map(|s| s.len()).collect();
    let prefixes: std::collections::HashSet<&[u8]> = lens
        .iter()
        .flat_map(|&l| {
            starts
                .iter()
                .filter(move |s| s.len() >= l)
                .map(move |s| &s[..l])
        })
        .collect();
    base_seqs
        .iter()
        .map(|a| prefixes.contains(a.as_slice()))
        .collect()
}

fn uses_protein_nterm(c: &Candidate, starts_with_met: bool) -> bool {
    (starts_with_met && c.start_offset_in_protein == 1)
        || c.peptide.residues.iter().any(|aa| {
            aa.mod_
                .as_ref()
                .is_some_and(|m| m.location == ModLocation::ProtNTerm)
        })
}

pub const ENTRAPMENT_PREFIX: &str = "ENT_";

fn entrapment_anchors(
    base_seqs: &[Vec<u8>],
    base_accs: &[Option<String>],
    seed: u64,
) -> (Vec<Vec<u8>>, Vec<Option<String>>, Vec<usize>) {
    let real: std::collections::HashSet<&[u8]> = base_seqs.iter().map(|s| s.as_slice()).collect();
    let mut seqs = Vec::new();
    let mut accs = Vec::new();
    let mut sources = Vec::new();
    for (i, seq) in base_seqs.iter().enumerate() {
        if seq.len() < 4 {
            continue;
        }
        let mut inner = interior(seq).to_vec();
        crate::decoy::shuffle_in_place(
            &mut inner,
            (seed ^ 0xE47A_9C1D_5B3F_2E61) ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15),
        );
        let mut ent = Vec::with_capacity(seq.len());
        ent.push(seq[0]);
        ent.extend_from_slice(&inner);
        ent.push(seq[seq.len() - 1]);
        if real.contains(ent.as_slice()) {
            continue;
        }
        let acc = base_accs
            .get(i)
            .and_then(|a| a.as_ref())
            .map_or_else(|| format!("BASEPEP_{i}"), |a| a.clone());
        seqs.push(ent);
        accs.push(Some(format!("{ENTRAPMENT_PREFIX}{acc}")));
        sources.push(i);
    }
    (seqs, accs, sources)
}

fn interior(seq: &[u8]) -> &[u8] {
    if seq.len() >= 2 {
        &seq[1..seq.len() - 1]
    } else {
        seq
    }
}

fn refinement_supported(decoy_strategy: DecoyStrategy) -> bool {
    !matches!(decoy_strategy, DecoyStrategy::None)
}

pub struct RefinementOutput {
    pub index: SearchIndex,
    pub candidates: Vec<Candidate>,
    /// The places of each candidate among the target proteins of the first pass; a candidate
    /// without one keeps the one-peptide entry it was searched as.
    pub places: Vec<Vec<ProteinPlace>>,
    pub queues: Vec<TopNQueue>,
    pub global_spectrum_indices: Vec<usize>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_refinement(
    pass1_queues: &[TopNQueue],
    all_spectra: &[model::spectrum::Spectrum],
    pass1_candidates: &[Candidate],
    full_target_db: &ProteinDb,
    base_params: &SearchParams,
    scorer: &RankScorer,
    cfg: &RefineConfig,
    report_q: f64,
    high_res: bool,
    fragment_tol_da: f64,
    decoy_prefix: &str,
    decoy_strategy: DecoyStrategy,
    seed: u64,
    files: &[crate::precursor::prepass::FileCalibration],
) -> Option<RefinementOutput> {
    if !refinement_supported(decoy_strategy) {
        log::warn!(
            target: "chemistry",
            "skipped: the chemistry stage needs generated decoys for valid Pass-2 FDR, but \
             --decoy-strategy none was set (a target-only Pass-2 index would bias FDR). \
             Re-run with --decoy-strategy reverse|shuffle to enable refinement."
        );
        return None;
    }
    if decoy_strategy == DecoyStrategy::Mutate {
        log::info!(
            target: "chemistry",
            "Pass-2 decoys are reversed: a refinement entry is one peptide, and a one-residue \
             mutant of a short peptide can keep its target sequence"
        );
    }

    let base_with_src = confident_base_peptides_with_source(
        pass1_queues,
        pass1_candidates,
        base_params.refine_select_psm_fdr,
    );
    let mut base_seqs: Vec<Vec<u8>> = base_with_src.iter().map(|(seq, _)| seq.clone()).collect();
    if base_seqs.is_empty() {
        return None;
    }
    let mut base_accs: Vec<Option<String>> = base_with_src
        .iter()
        .map(|&(_, pi)| full_target_db.proteins.get(pi).map(|p| p.accession.clone()))
        .collect();
    let base_origins: Vec<Option<model::EntryOrigin>> = base_with_src
        .iter()
        .map(|&(_, pi)| {
            full_target_db
                .proteins
                .get(pi)
                .and_then(|p| p.origin())
                .filter(|o| o.kind != model::EntryKind::Reference)
                .cloned()
        })
        .collect();
    let mut anchor_nterm = anchors_at_protein_nterm(&base_seqs, full_target_db);
    if cfg.entrapment {
        let (ent_seqs, ent_accs, ent_sources) = entrapment_anchors(&base_seqs, &base_accs, seed);
        let ent_nterm: Vec<bool> = ent_sources.iter().map(|&i| anchor_nterm[i]).collect();
        anchor_nterm.extend(ent_nterm);
        log::info!(
            target: "chemistry",
            "entrapment: {} shuffled anchors added ({} anchors had no distinct shuffle)",
            ent_seqs.len(),
            base_seqs.len() - ent_seqs.len()
        );
        base_seqs.extend(ent_seqs);
        base_accs.extend(ent_accs);
    }

    let unident = unidentified_spectrum_indices(pass1_queues, pass1_candidates, report_q);
    if unident.is_empty() {
        return None;
    }

    let fmt_mod = |m: &crate::chemistry::config::RefineMod| {
        format!("{} ({} {:+.3})", m.name, m.residues.join(","), m.delta)
    };
    let active: Vec<String> = cfg
        .mods
        .iter()
        .filter(|m| high_res || m.class != "deamidation")
        .map(&fmt_mod)
        .collect();
    let skipped: Vec<String> = cfg
        .mods
        .iter()
        .filter(|m| !high_res && m.class == "deamidation")
        .map(&fmt_mod)
        .collect();
    log::info!(
        target: "chemistry",
        "Starting PTM-refinement search over {} confident-protein anchor peptides \
         ({} unidentified spectra, max {} mods/peptide)",
        base_seqs.len(),
        unident.len(),
        cfg.max_mods,
    );
    log::info!(target: "chemistry", "discovery mods: {}", active.join(", "));
    if !skipped.is_empty() {
        log::info!(target: "chemistry", "skipped (low-res): {}", skipped.join(", "));
    }

    let refine_idx = build_peptide_anchored_index(
        &base_seqs,
        &base_accs,
        &base_origins,
        decoy_prefix,
        decoy_strategy,
        seed,
    );

    const MAX_REFINE_MODS_PER_PEPTIDE: u32 = 5;
    let capped_max_mods = if cfg.max_mods > MAX_REFINE_MODS_PER_PEPTIDE {
        log::warn!(
            target: "chemistry",
            "the chemistry tier max_mods {} exceeds the safe ceiling {}; clamping (combinatorial blowup guard).",
            cfg.max_mods, MAX_REFINE_MODS_PER_PEPTIDE
        );
        MAX_REFINE_MODS_PER_PEPTIDE
    } else {
        cfg.max_mods
    };
    let mut refine_params = base_params.clone();
    refine_params.aa_set = match refinement_aa_set(&base_params.aa_set, cfg, high_res) {
        Ok(set) => set,
        Err(e) => {
            log::warn!(target: "chemistry", "the chemistry stage could not build the Pass-2 modification set ({e}); skipping it for this run.");
            return None;
        }
    };
    refine_params.max_variable_mods_per_peptide = capped_max_mods;
    refine_params.fragment_index_top_k = 0;

    let (pass2_queues, refine_candidates, pass2_base_peptides) = {
        let n_anchors = base_seqs.len();
        let starts_with_met: Vec<bool> =
            base_seqs.iter().map(|s| s.first() == Some(&b'M')).collect();
        let mut refine_prepared = match PreparedSearch::prepare_in_memory(
            &refine_idx,
            &refine_params,
            scorer,
            fragment_tol_da,
            decoy_prefix,
        ) {
            Ok(p) => p,
            Err(e) => {
                log::warn!(
                    target: "chemistry",
                    "the chemistry stage could not build the Pass-2 candidate index ({e}); \
                     skipping it for this run."
                );
                return None;
            }
        }
        .with_candidate_filter(Box::new(move |c: &Candidate| {
            let a = c.protein_index % n_anchors;
            anchor_nterm[a] || !uses_protein_nterm(c, starts_with_met[a])
        }));
        let queues = crate::precursor::prepass::run_by_file(
            &refine_prepared,
            all_spectra,
            &unident,
            &refine_params,
            files,
        );
        refine_prepared.sync_materialized_candidates();
        let base_peptides = refine_prepared.mmap_index.len();
        (
            queues,
            std::mem::take(&mut refine_prepared.candidates),
            base_peptides,
        )
    };

    let pass2_total = refine_candidates.len();
    let pass2_decoys = refine_candidates.iter().filter(|c| c.is_decoy).count();
    let mut isotope_mimics = 0usize;
    let mut compact: Vec<Candidate> = Vec::new();
    let mut remap: Vec<u32> = vec![u32::MAX; refine_candidates.len()];
    let mut out_queues: Vec<TopNQueue> = Vec::with_capacity(unident.len());
    for (local_idx, pass2_queue) in pass2_queues.into_iter().enumerate() {
        let global_idx = unident[local_idx];
        let mut tagged = TopNQueue::new(refine_params.top_n_psms_per_spectrum);
        for mut psm in pass2_queue.into_rank_sorted_vec() {
            let (num_mods, class) = mod_count_and_class(
                &refine_candidates[psm.primary_candidate_idx() as usize].peptide,
                cfg,
                &refine_params.aa_set,
            );
            if num_mods == 0 {
                continue;
            }
            let pep = &refine_candidates[psm.primary_candidate_idx() as usize].peptide;
            if crate::mimics::fits_better(pep, crate::mimics::mod_shift_da(pep), psm.mass_error_ppm)
            {
                isotope_mimics += 1;
                continue;
            }
            psm.features.is_refinement = 1;
            psm.features.num_mods = num_mods;
            psm.features.refine_mod_class = class;
            psm.spectrum_idx = global_idx;
            for idx in &mut psm.candidate_idxs {
                let old = *idx;
                let slot = &mut remap[old as usize];
                if *slot == u32::MAX {
                    *slot = compact.len() as u32;
                    compact.push(refine_candidates[old as usize].clone());
                }
                *idx = *slot;
            }
            tagged.force_push(psm);
        }
        out_queues.push(tagged);
    }
    drop(refine_candidates);
    let places = protein_places(&compact, &base_seqs, full_target_db, &refine_params);

    log::debug!(
        target: "chemistry",
        "anchors={} unident={}/{} pass2_base_peptides={} pass2_candidates_retained={} (targets={} decoys={}) (pruned to {} winners; {} dropped as isotope mimics)",
        base_seqs.len(),
        unident.len(),
        all_spectra.len(),
        pass2_base_peptides,
        pass2_total,
        pass2_total - pass2_decoys,
        pass2_decoys,
        compact.len(),
        isotope_mimics,
    );

    Some(RefinementOutput {
        index: refine_idx,
        candidates: compact,
        places,
        queues: out_queues,
        global_spectrum_indices: unident,
    })
}

pub struct MergedSearch {
    pub candidates: Vec<Candidate>,
    pub index: SearchIndex,
}

/// The merged candidates of each refinement candidate, appended to `combined`: one per place in
/// the first pass's proteins, a decoy's in the decoys of those proteins, or the candidate in its
/// own one-peptide entry, which follows the first pass's proteins, when it has no place.
fn place_candidates(
    refine_cands: Vec<Candidate>,
    places: &[Vec<ProteinPlace>],
    pass1_index: &SearchIndex,
    combined: &mut Vec<Candidate>,
) -> Vec<std::ops::Range<usize>> {
    let mut targets: Vec<usize> = Vec::new();
    let mut decoys: FxHashMap<&str, usize> = FxHashMap::default();
    for (i, p) in pass1_index.db.proteins.iter().enumerate() {
        if pass1_index.is_decoy_accession(&p.accession) {
            decoys.insert(&p.accession, i);
        } else {
            targets.push(i);
        }
    }
    let in_pass1 = |place: &ProteinPlace, is_decoy: bool| -> Option<usize> {
        let target = *targets.get(place.protein)?;
        if !is_decoy {
            return Some(target);
        }
        let accession = &pass1_index.db.proteins[target].accession;
        decoys
            .get(decoy_accession(&pass1_index.decoy_prefix, accession).as_str())
            .copied()
    };
    let mut placed = Vec::with_capacity(refine_cands.len());
    for (i, mut c) in refine_cands.into_iter().enumerate() {
        let first = combined.len();
        for place in places.get(i).into_iter().flatten() {
            if let Some(protein_index) = in_pass1(place, c.is_decoy) {
                combined.push(Candidate {
                    protein_index,
                    start_offset_in_protein: place.start,
                    ..c.clone()
                });
            }
        }
        if combined.len() == first {
            c.protein_index += pass1_index.db.len();
            combined.push(c);
        }
        placed.push(first..combined.len());
    }
    placed
}

pub fn merge_into_pass1(
    pass1_queues: &mut [TopNQueue],
    pass1_candidates: Vec<Candidate>,
    pass1_index: &SearchIndex,
    refine: RefinementOutput,
) -> MergedSearch {
    let mut combined: Vec<Candidate> = pass1_candidates;
    let RefinementOutput {
        index: refine_index,
        candidates: refine_cands,
        places,
        queues,
        global_spectrum_indices,
    } = refine;

    let placed = place_candidates(refine_cands, &places, pass1_index, &mut combined);

    for (local_i, mut q) in queues.into_iter().enumerate() {
        let global = global_spectrum_indices[local_i];
        for mut psm in q.drain_into_vec() {
            let mut seen: FxHashSet<(usize, usize)> = FxHashSet::default();
            psm.candidate_idxs = psm
                .candidate_idxs
                .iter()
                .flat_map(|&idx| placed[idx as usize].clone())
                .filter(|&i| {
                    let c = &combined[i];
                    seen.insert((c.protein_index, c.start_offset_in_protein))
                })
                .map(|i| i as u32)
                .collect();
            pass1_queues[global].force_push(psm);
        }
    }

    MergedSearch {
        candidates: combined,
        index: pass1_index.concat(&refine_index),
    }
}

#[cfg(test)]
#[path = "chemistry/tests/chemistry.rs"]
mod tests;
