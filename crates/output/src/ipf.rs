use std::collections::HashMap;
use std::io::Write;

use search::ipf::{localize, model_fdr, IonPepModel, IpfEvidence};

use crate::percolator::PercolatorPsm;

pub const TRAIN_Q: f64 = 0.01;

#[derive(Debug, Clone)]
pub struct IpfRow {
    pub psm_id: String,
    pub peptide: String,
    pub psm_q: f64,
    pub psm_pep: f64,
    pub reported_sites: Vec<(u16, String)>,
    pub best_sites: Vec<(u16, String)>,
    pub best_prob: f64,
    pub pep: f64,
    pub q: f64,
    pub n_forms: usize,
    pub site_ions: usize,
    pub matched_ions: usize,
    pub truncated: bool,
    pub site_probs: Vec<(u16, String, f64)>,
    pub forms_debug: String,
    pub ions_debug: String,
}

/// Where a DIA PSM's scan sits: its run, its isolation window, the PSM's precursor charge, and
/// its cycle (the scan's position among the scans of its isolation window).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScanCycle {
    pub run: u32,
    pub window: u32,
    pub charge: u8,
    pub cycle: u32,
}

/// The DIA peak groups of `--localize ipf`: the PSMs of one precursor (run, isolation window,
/// charge, peptide sequence and modification composition), split where consecutive scans are
/// more than `gap_cycles` cycles apart.
#[derive(Debug, Clone, Default)]
pub struct PeakGroups {
    pub of: HashMap<String, ScanCycle>,
    pub gap_cycles: u32,
}

/// Localizes each PSM of `map` that has `evidence`. With `peak_groups` (DIA), the PSMs of one
/// peak group share one placement: its distribution is the normalized geometric mean of the
/// placement posteriors of the scans within one cycle of the group's best-scoring scan, and
/// only the best-scoring peak group of each precursor is reported (the others get PEP 1), as
/// PyProphet's IPF assesses only the top peak group of a precursor.
pub fn localize_psms(
    map: &HashMap<String, PercolatorPsm>,
    evidence: &HashMap<String, IpfEvidence>,
    peak_groups: Option<&PeakGroups>,
    debug: bool,
) -> (Vec<IpfRow>, IonPepModel) {
    let train: Vec<&IpfEvidence> = map
        .iter()
        .filter(|(_, p)| p.q_value <= TRAIN_Q)
        .filter_map(|(id, _)| evidence.get(id))
        .collect();
    let first = IonPepModel::fit(train.iter().copied());
    let model =
        IonPepModel::fit_labelled(train.iter().map(|&e| (e, localize(0.0, e, &first).best)));
    let mut ids: Vec<&String> = map.keys().filter(|id| evidence.contains_key(*id)).collect();
    ids.sort();
    let mut calls: Vec<Call> = ids
        .iter()
        .map(|&id| {
            let loc = localize(map[id].pep, &evidence[id], &model);
            let total: f64 = loc.forms.iter().sum();
            let weights = loc
                .forms
                .iter()
                .map(|p| if total > 0.0 { p / total } else { 0.0 })
                .collect();
            Call {
                best: loc.best,
                best_prob: loc.best_prob,
                pep: loc.pep,
                weights,
            }
        })
        .collect();
    if let Some(groups) = peak_groups {
        pool_peak_groups(&ids, map, evidence, groups, &mut calls);
    }
    let mut rows: Vec<IpfRow> = ids
        .into_iter()
        .zip(calls)
        .map(|(id, call)| {
            let psm = &map[id];
            let e = &evidence[id];
            let mut site_prob: std::collections::BTreeMap<(u16, &str), f64> = Default::default();
            for (k, sites) in e.forms.iter().enumerate() {
                for (&s, m) in sites.iter().zip(&e.mods[k]) {
                    *site_prob.entry((s + 1, m.name.as_str())).or_default() += call.weights[k];
                }
            }
            let one_based = |k: usize| {
                e.forms[k]
                    .iter()
                    .zip(&e.mods[k])
                    .map(|(s, m)| (s + 1, m.name.clone()))
                    .collect::<Vec<_>>()
            };
            IpfRow {
                psm_id: id.clone(),
                peptide: psm.peptide.clone(),
                psm_q: psm.q_value,
                psm_pep: psm.pep,
                reported_sites: one_based(e.observed as usize),
                best_sites: one_based(call.best as usize),
                best_prob: call.best_prob,
                pep: call.pep,
                q: 0.0,
                n_forms: e.forms.len(),
                site_ions: e.ions.len(),
                matched_ions: e.ions.iter().filter(|i| i.matched()).count(),
                truncated: e.truncated,
                site_probs: site_prob
                    .into_iter()
                    .map(|((s, m), p)| (s, m.to_string(), p))
                    .collect(),
                forms_debug: if debug {
                    let ll = search::ipf::evidence_posterior(e, &model);
                    e.forms
                        .iter()
                        .enumerate()
                        .map(|(k, s)| {
                            format!(
                                "{}|{:.3}|{:.4}",
                                s.iter()
                                    .map(|x| (x + 1).to_string())
                                    .collect::<Vec<_>>()
                                    .join(","),
                                e.form_scores.get(k).copied().unwrap_or(f32::NAN),
                                ll.forms[k].max(1e-300).ln()
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(";")
                } else {
                    String::new()
                },
                ions_debug: if debug { ions_debug(e) } else { String::new() },
            }
        })
        .collect();
    let q = model_fdr(&rows.iter().map(|r| r.pep).collect::<Vec<_>>());
    for (r, q) in rows.iter_mut().zip(q) {
        r.q = q;
    }
    (rows, model)
}

/// One PSM's placement call: the chosen placement, its probability given the PSM is right, the
/// PEP of the call and the probability of every placement given the PSM is right.
struct Call {
    best: u32,
    best_prob: f64,
    pep: f64,
    weights: Vec<f64>,
}

/// The floor of a placement probability in a peak group's geometric mean, so one scan that
/// rules a placement out does not veto the others.
const POOL_FLOOR: f64 = 1e-12;

fn pool_peak_groups(
    ids: &[&String],
    map: &HashMap<String, PercolatorPsm>,
    evidence: &HashMap<String, IpfEvidence>,
    groups: &PeakGroups,
    calls: &mut [Call],
) {
    let mut by_precursor: HashMap<(u32, u32, u8, String), Vec<usize>> = HashMap::new();
    for (r, &id) in ids.iter().enumerate() {
        if let Some(at) = groups.of.get(id) {
            by_precursor
                .entry((at.run, at.window, at.charge, composition(&map[id].peptide)))
                .or_default()
                .push(r);
        }
    }
    let cycle = |r: usize| groups.of[ids[r]].cycle;
    let score = |r: usize| {
        let p = &map[ids[r]];
        p.score.unwrap_or(-p.pep)
    };
    let form_key = |r: usize, k: usize| {
        let e = &evidence[ids[r]];
        e.forms[k]
            .iter()
            .zip(&e.mods[k])
            .map(|(&s, m)| (s, m.name.as_str()))
            .collect::<Vec<_>>()
    };
    for mut m in by_precursor.into_values() {
        m.sort_by_key(|&r| (cycle(r), ids[r]));
        let mut clusters: Vec<Vec<usize>> = Vec::new();
        let mut last: Option<u32> = None;
        for r in m {
            match clusters.last_mut() {
                Some(c) if last.is_some_and(|l| cycle(r) - l <= groups.gap_cycles) => c.push(r),
                _ => clusters.push(vec![r]),
            }
            last = Some(cycle(r));
        }
        let better = |a: usize, b: usize| {
            score(a).total_cmp(&score(b)).then(ids[b].cmp(ids[a])).is_gt()
        };
        let best_of = |rs: &mut dyn Iterator<Item = usize>| {
            rs.reduce(|a, b| if better(b, a) { b } else { a })
        };
        let apex = |c: &[usize]| best_of(&mut c.iter().copied());
        let Some(top) = best_of(&mut clusters.iter().filter_map(|c| apex(c))) else {
            continue;
        };
        for c in &clusters {
            let Some(a) = apex(c) else { continue };
            let core: Vec<usize> = c
                .iter()
                .copied()
                .filter(|&r| cycle(r).abs_diff(cycle(a)) <= 1)
                .collect();
            let mut mean: std::collections::BTreeMap<Vec<(u16, &str)>, f64> = Default::default();
            for &r in &core {
                for k in 0..calls[r].weights.len() {
                    mean.entry(form_key(r, k)).or_insert(0.0);
                }
            }
            for (key, v) in mean.iter_mut() {
                for &r in &core {
                    let w = (0..calls[r].weights.len())
                        .find(|&k| &form_key(r, k) == key)
                        .map_or(0.0, |k| calls[r].weights[k]);
                    *v += w.max(POOL_FLOOR).ln() / core.len() as f64;
                }
            }
            let mx = mean.values().copied().fold(f64::NEG_INFINITY, f64::max);
            let z: f64 = mean.values().map(|v| (v - mx).exp()).sum();
            let pooled: std::collections::BTreeMap<&Vec<(u16, &str)>, f64> =
                mean.iter().map(|(k, v)| (k, (v - mx).exp() / z)).collect();
            let reported = c.contains(&top);
            for &r in c.iter() {
                let n = calls[r].weights.len();
                let weights: Vec<f64> = (0..n)
                    .map(|k| pooled.get(&form_key(r, k)).copied().unwrap_or(0.0))
                    .collect();
                let best = (0..n)
                    .max_by(|&x, &y| {
                        weights[x]
                            .total_cmp(&weights[y])
                            .then_with(|| form_key(r, y).cmp(&form_key(r, x)))
                    })
                    .unwrap_or(0);
                let psm_pep = map[ids[r]].pep.clamp(0.0, 1.0);
                calls[r] = Call {
                    best: best as u32,
                    best_prob: weights[best],
                    pep: if reported {
                        1.0 - (1.0 - psm_pep) * weights[best]
                    } else {
                        1.0
                    },
                    weights,
                };
            }
        }
    }
}

/// A peptide's sequence and its modifications regardless of position, from the PIN's
/// `_.SEQ+mass.-` notation.
fn composition(peptide: &str) -> String {
    let b = peptide.as_bytes();
    let core = if b.len() > 4 && b[1] == b'.' && b[b.len() - 2] == b'.' {
        &peptide[2..peptide.len() - 2]
    } else {
        peptide
    };
    let (mut seq, mut mods, mut start) = (String::new(), Vec::new(), None);
    for (i, ch) in core.char_indices() {
        if ch.is_ascii_uppercase() {
            if let Some(s) = start.take() {
                mods.push(&core[s..i]);
            }
            seq.push(ch);
        } else if start.is_none() {
            start = Some(i);
        }
    }
    if let Some(s) = start {
        mods.push(&core[s..]);
    }
    mods.sort_unstable();
    format!("{seq}/{}", mods.join(","))
}

/// Each site ion of `e` as `forms|coelution|height|tier` (form indices in `forms_debug`
/// order, empty fields for values the evidence does not have), `;`-separated.
fn ions_debug(e: &IpfEvidence) -> String {
    let opt = |v: Option<f32>| v.map_or(String::new(), |x| format!("{x:.3}"));
    e.ions
        .iter()
        .map(|ion| {
            let forms: Vec<String> = (0..e.forms.len() as u32)
                .filter(|&k| ion.forms.contains(k))
                .map(|k| k.to_string())
                .collect();
            format!(
                "{}|{}|{}|{}",
                forms.join(","),
                opt(ion.coelution),
                opt(ion.height),
                ion.tier.map_or(String::new(), |t| t.to_string())
            )
        })
        .collect::<Vec<_>>()
        .join(";")
}

#[derive(Debug, Clone, PartialEq)]
pub struct IpfQpx {
    pub site_probs: HashMap<(i32, String), f64>,
    pub best_prob: f64,
    pub pep: f64,
    pub q: f64,
    pub best_sites: String,
    pub site_probs_label: String,
    pub truncated: bool,
}

pub fn qpx_map(rows: &[IpfRow]) -> HashMap<String, IpfQpx> {
    rows.iter()
        .map(|r| {
            let qpx = IpfQpx {
                site_probs: r
                    .site_probs
                    .iter()
                    .map(|(s, m, p)| ((*s as i32, m.clone()), *p))
                    .collect(),
                best_prob: r.best_prob,
                pep: r.pep,
                q: r.q,
                best_sites: sites_label(&r.best_sites, r),
                site_probs_label: site_probs_label(r),
                truncated: r.truncated,
            };
            (r.psm_id.clone(), qpx)
        })
        .collect()
}

fn mixed_mods(r: &IpfRow) -> bool {
    let first = r.site_probs.first().map(|x| &x.1);
    r.site_probs.iter().any(|x| Some(&x.1) != first)
}

pub fn sites_label(sites: &[(u16, String)], r: &IpfRow) -> String {
    let named = mixed_mods(r);
    sites
        .iter()
        .map(|(s, m)| if named { format!("{s}[{m}]") } else { s.to_string() })
        .collect::<Vec<_>>()
        .join(";")
}

pub fn site_probs_label(r: &IpfRow) -> String {
    let named = mixed_mods(r);
    r.site_probs
        .iter()
        .filter(|x| x.2 >= 0.01)
        .map(|(s, m, p)| {
            if named {
                format!("{s}[{m}]:{p:.3}")
            } else {
                format!("{s}:{p:.3}")
            }
        })
        .collect::<Vec<_>>()
        .join(";")
}

pub fn write_ipf_tsv(path: &std::path::Path, rows: &[IpfRow]) -> std::io::Result<()> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    let debug = rows.iter().any(|r| !r.forms_debug.is_empty());
    writeln!(
        w,
        "psm_id\tpeptide\tpsm_q\tpsm_pep\treported_sites\tbest_sites\tbest_prob\tipf_pep\tipf_q\tn_forms\tsite_ions\tmatched_ions\ttruncated\tsite_probs{}",
        if debug { "\tforms_debug\tions_debug" } else { "" }
    )?;
    for r in rows {
        write!(
            w,
            "{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}",
            r.psm_id,
            r.peptide,
            r.psm_q,
            r.psm_pep,
            sites_label(&r.reported_sites, r),
            sites_label(&r.best_sites, r),
            r.best_prob,
            r.pep,
            r.q,
            r.n_forms,
            r.site_ions,
            r.matched_ions,
            r.truncated as u8,
            site_probs_label(r)
        )?;
        if debug {
            write!(w, "\t{}\t{}", r.forms_debug, r.ions_debug)?;
        }
        writeln!(w)?;
    }
    w.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::modification::{ModLocation, Modification, ResidueSpec};
    use search::ipf::{FormSet, IonMatch};

    fn mod_(name: &str, mass: f64) -> &'static Modification {
        Box::leak(Box::new(Modification {
            name: name.into(),
            mass_delta: mass,
            residue: ResidueSpec::Specific(b'K'),
            location: ModLocation::Anywhere,
            fixed: false,
            accession: None,
            neutral_losses: vec![],
            loss_class: 0,
            annotated_site_mass: None,
            blocks_cleavage: false,
            diagnostic_ions: vec![],
            parts: Vec::new(),
        }))
    }

    #[test]
    fn placements_that_swap_mods_on_the_same_residues_stay_apart() {
        let (me, di) = (mod_("Methyl", 14.01565), mod_("Dimethyl", 28.0313));
        let e = IpfEvidence {
            forms: vec![vec![1, 4], vec![1, 4]],
            mods: vec![vec![me, di], vec![di, me]],
            observed: 0,
            truncated: false,
            ions: (0..6)
                .map(|_| IonMatch {
                    forms: FormSet::from_indices(2, &[1]),
                    tier: Some(0),
                    coelution: None,
                    height: None,
                })
                .chain((0..6).map(|_| IonMatch {
                    forms: FormSet::from_indices(2, &[0]),
                    tier: None,
                    coelution: None,
                    height: None,
                }))
                .collect(),
            form_scores: vec![],
        };
        let mut map = HashMap::new();
        let mut evidence = HashMap::new();
        for i in 0..20 {
            let id = format!("r_{i}");
            map.insert(
                id.clone(),
                PercolatorPsm {
                    psm_id: id.clone(),
                    q_value: 0.001,
                    pooled_q_value: None,
                    pep: 0.001,
                    score: None,
                    peptide: "K.AKAAKA.A".into(),
                    proteins: "P".into(),
                },
            );
            let mut ei = e.clone();
            if i > 0 {
                ei.observed = 1;
            }
            evidence.insert(id, ei);
        }
        let (rows, _) = localize_psms(&map, &evidence, None, false);
        let r = rows.iter().find(|r| r.psm_id == "r_0").unwrap();
        assert_eq!(r.reported_sites, vec![(2, "Methyl".into()), (5, "Dimethyl".into())]);
        assert_eq!(r.best_sites, vec![(2, "Dimethyl".into()), (5, "Methyl".into())]);
        let prob = |s: u16, m: &str| {
            r.site_probs.iter().find(|x| x.0 == s && x.1 == m).map(|x| x.2).unwrap()
        };
        assert!(prob(2, "Dimethyl") > 0.9 && prob(2, "Methyl") < 0.1, "{:?}", r.site_probs);
        assert!((prob(2, "Dimethyl") + prob(2, "Methyl") - 1.0).abs() < 1e-9);
        assert_eq!(sites_label(&r.best_sites, r), "2[Dimethyl];5[Methyl]");
        let q = qpx_map(&rows);
        assert!(q["r_0"].site_probs[&(2, "Dimethyl".to_string())] > 0.9);
    }

    #[test]
    fn composition_ignores_where_the_mods_sit() {
        assert_eq!(
            composition("_.S+79.96633AK+8.01420.-"),
            composition("_.SA+79.96633K+8.01420.-")
        );
        assert_ne!(composition("_.SAK.-"), composition("_.S+79.96633AK.-"));
    }

    #[test]
    fn a_peak_group_shares_one_call_and_only_the_best_group_of_a_precursor_is_reported() {
        let ph = mod_("Phospho", 79.96633);
        let ion = |form: u32, matched: bool| IonMatch {
            forms: FormSet::from_indices(2, &[form]),
            tier: None,
            coelution: matched.then_some(0.95),
            height: None,
        };
        let evidence_for = |own: u32, n: usize| IpfEvidence {
            forms: vec![vec![0], vec![2]],
            mods: vec![vec![ph], vec![ph]],
            observed: own,
            truncated: false,
            ions: (0..n)
                .map(|_| ion(own, true))
                .chain((0..n).map(|_| ion(1 - own, false)))
                .collect(),
            form_scores: vec![],
        };
        let mut map = HashMap::new();
        let mut evidence = HashMap::new();
        let mut groups = PeakGroups {
            gap_cycles: 5,
            ..Default::default()
        };
        let mut add = |id: &str, charge: u8, cycle: u32, score: f64, e: IpfEvidence| {
            map.insert(
                id.to_string(),
                PercolatorPsm {
                    psm_id: id.into(),
                    q_value: 0.001,
                    pooled_q_value: None,
                    pep: 0.001,
                    score: Some(score),
                    peptide: "_.S+79.96633KS.-".into(),
                    proteins: "P".into(),
                },
            );
            evidence.insert(id.to_string(), e);
            let at = ScanCycle {
                run: 0,
                window: u32::from(charge),
                charge,
                cycle,
            };
            groups.of.insert(id.to_string(), at);
        };
        add("a_apex", 2, 10, 5.0, evidence_for(1, 4));
        add("a_next", 2, 11, 4.0, evidence_for(1, 4));
        add("a_edge", 2, 13, 1.0, evidence_for(0, 1));
        add("b_apex", 2, 40, 2.0, evidence_for(0, 4));
        add("c_charge3", 3, 10, 3.0, evidence_for(0, 4));
        let (rows, _) = localize_psms(&map, &evidence, Some(&groups), false);
        let row = |id: &str| rows.iter().find(|r| r.psm_id == id).unwrap();
        for id in ["a_apex", "a_next", "a_edge"] {
            assert_eq!(row(id).best_sites, vec![(3, "Phospho".into())], "{id}");
            assert!(row(id).pep < 0.5, "{id}: {:?}", row(id));
        }
        assert_eq!(row("b_apex").best_sites, vec![(1, "Phospho".into())]);
        assert_eq!(row("b_apex").pep, 1.0);
        assert_eq!(row("c_charge3").best_sites, vec![(1, "Phospho".into())]);
        assert!(row("c_charge3").pep < 0.5, "{:?}", row("c_charge3"));
    }
}
