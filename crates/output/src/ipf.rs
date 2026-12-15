use std::collections::HashMap;
use std::io::Write;

use search::ipf::{localize, model_fdr, GroupMember, IonPepModel, IpfEvidence};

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
            let e = &evidence[id];
            let loc = localize(map[id].pep, e, &model);
            let total: f64 = loc.forms.iter().sum();
            let weights: Vec<f64> = loc
                .forms
                .iter()
                .map(|p| if total > 0.0 { p / total } else { 0.0 })
                .collect();
            Call {
                best_sites: placement(e, loc.best as usize),
                best_prob: loc.best_prob,
                pep: loc.pep,
                site_probs: site_probs(
                    (0..e.forms.len()).map(|k| placement(e, k)).zip(weights.iter().copied()),
                ),
                reported: true,
                weights,
            }
        })
        .collect();
    if let Some(groups) = peak_groups {
        pool_peak_groups(&ids, map, evidence, groups, &mut calls);
    }
    let mut rows: Vec<IpfRow> = ids
        .into_iter()
        .zip(&calls)
        .map(|(id, call)| {
            let psm = &map[id];
            let e = &evidence[id];
            IpfRow {
                psm_id: id.clone(),
                peptide: psm.peptide.clone(),
                psm_q: psm.q_value,
                psm_pep: psm.pep,
                reported_sites: placement(e, e.observed as usize),
                best_sites: call.best_sites.clone(),
                best_prob: call.best_prob,
                pep: call.pep,
                q: 1.0,
                n_forms: e.forms.len(),
                site_ions: e.ions.len(),
                matched_ions: e.ions.iter().filter(|i| i.matched()).count(),
                truncated: e.truncated,
                site_probs: call.site_probs.clone(),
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
                                ll.as_ref().map_or(0.0, |p| p.forms[k]).max(1e-300).ln()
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
    let eligible: Vec<usize> = (0..rows.len()).filter(|&r| calls[r].reported).collect();
    let q = model_fdr(&eligible.iter().map(|&r| rows[r].pep).collect::<Vec<_>>());
    for (&r, q) in eligible.iter().zip(q) {
        rows[r].q = q;
    }
    (rows, model)
}

/// One PSM's placement call: the chosen placement (one-based sites), its probability given the
/// PSM is right, the PEP of the call, the probability of each site, whether the call is
/// reported (a PSM of a precursor's non-top peak group is not, and gets q 1), and the PSM's own
/// probability of each of its evidence's placements.
struct Call {
    best_sites: Vec<(u16, String)>,
    best_prob: f64,
    pep: f64,
    site_probs: Vec<(u16, String, f64)>,
    reported: bool,
    weights: Vec<f64>,
}

/// Placement `k` of `e` as one-based sites with their modification names.
fn placement(e: &IpfEvidence, k: usize) -> Vec<(u16, String)> {
    e.forms[k]
        .iter()
        .zip(&e.mods[k])
        .map(|(s, m)| (s + 1, m.name.clone()))
        .collect()
}

/// The probability of each (site, modification): the summed probability of the placements
/// that hold it.
fn site_probs(
    placements: impl IntoIterator<Item = (Vec<(u16, String)>, f64)>,
) -> Vec<(u16, String, f64)> {
    let mut by_site: std::collections::BTreeMap<(u16, String), f64> = Default::default();
    for (sites, p) in placements {
        for site in sites {
            *by_site.entry(site).or_default() += p;
        }
    }
    by_site.into_iter().map(|((s, m), p)| (s, m, p)).collect()
}

/// Replaces the calls of the PSMs in `groups` by their peak group's call
/// ([`search::ipf::pool_peak_groups`]).
fn pool_peak_groups(
    ids: &[&String],
    map: &HashMap<String, PercolatorPsm>,
    evidence: &HashMap<String, IpfEvidence>,
    groups: &PeakGroups,
    calls: &mut [Call],
) {
    let mut precursors: HashMap<(u32, u32, u8, String), usize> = HashMap::new();
    let mut rows: Vec<usize> = Vec::new();
    let mut members: Vec<GroupMember<Vec<(u16, String)>>> = Vec::new();
    for (r, &id) in ids.iter().enumerate() {
        let Some(at) = groups.of.get(id) else { continue };
        let psm = &map[id];
        let key = (at.run, at.window, at.charge, composition(&psm.peptide));
        let n = precursors.len();
        let precursor = *precursors.entry(key).or_insert(n);
        let e = &evidence[id];
        members.push(GroupMember {
            precursor,
            cycle: at.cycle,
            score: psm.score.unwrap_or(-psm.pep),
            placements: (0..e.forms.len())
                .map(|k| (placement(e, k), calls[r].weights[k]))
                .collect(),
        });
        rows.push(r);
    }
    let (group_calls, call_of) = search::ipf::pool_peak_groups(&members, groups.gap_cycles);
    for (m, &r) in rows.iter().enumerate() {
        let g = &group_calls[call_of[m]];
        let psm_pep = map[ids[r]].pep;
        calls[r] = Call {
            best_sites: g.placements.get(g.best).map(|p| p.0.clone()).unwrap_or_default(),
            best_prob: g.best_prob(),
            pep: if g.reported { g.pep(psm_pep) } else { 1.0 },
            site_probs: site_probs(g.placements.iter().cloned()),
            reported: g.reported,
            weights: Vec::new(),
        };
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
                    tier: search::ipf::Tier::new(0),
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
                window: 0,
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
        assert_eq!(row("b_apex").q, 1.0);
    }

    #[test]
    fn a_non_top_peak_group_never_passes_the_q_cutoff() {
        let ph = mod_("Phospho", 79.96633);
        let e = IpfEvidence {
            forms: vec![vec![0], vec![2]],
            mods: vec![vec![ph], vec![ph]],
            observed: 0,
            truncated: false,
            ions: (0..4)
                .map(|_| IonMatch {
                    forms: FormSet::from_indices(2, &[0]),
                    tier: None,
                    coelution: Some(0.95),
                    height: None,
                })
                .collect(),
            form_scores: vec![],
        };
        let mut map = HashMap::new();
        let mut evidence = HashMap::new();
        let mut groups = PeakGroups {
            gap_cycles: 5,
            ..Default::default()
        };
        let runs = (0..200u32).map(|run| (format!("top_{run:03}"), run, 10, 9.0));
        for (id, run, cycle, score) in runs.chain([("off_peak".to_string(), 0, 60, 1.0)]) {
            map.insert(
                id.clone(),
                PercolatorPsm {
                    psm_id: id.clone(),
                    q_value: 0.001,
                    pooled_q_value: None,
                    pep: 0.001,
                    score: Some(score),
                    peptide: "_.S+79.96633KS.-".into(),
                    proteins: "P".into(),
                },
            );
            evidence.insert(id.clone(), e.clone());
            let at = ScanCycle {
                run,
                window: 0,
                charge: 2,
                cycle,
            };
            groups.of.insert(id, at);
        }
        let (rows, _) = localize_psms(&map, &evidence, Some(&groups), false);
        let off = rows.iter().find(|r| r.psm_id == "off_peak").unwrap();
        assert_eq!((off.pep, off.q), (1.0, 1.0));
        assert!(rows.iter().filter(|r| r.psm_id != "off_peak").all(|r| r.q < 0.01));
    }
}
