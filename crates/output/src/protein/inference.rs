use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use model::fdr::{ranked_q, Counts, Eval};
use model::{EntryKind, Protein};
use rayon::prelude::*;
use search::SearchIndex;

use crate::percolator::PercolatorPsm;
use crate::protein::proteoforms::bare_sequence;
use model::isomers::fold_isoleucine_text;

/// The identity of a peptide in inference: its bare sequence with I read as L, so I/L twins are
/// one peptide whose proteins are the union of both (`Inference::peptide_group` and
/// `Inference::shared_peptides` hold these keys).
pub fn peptide_key(peptide: &str) -> String {
    fold_isoleucine_text(&bare_sequence(peptide))
}

#[derive(Debug, Clone, PartialEq)]
pub struct ProteinGroup {
    pub id: usize,
    pub lead: String,
    pub families: Vec<String>,
    pub accessions: Vec<String>,
    pub peptides: usize,
    pub unique: usize,
    pub razor: usize,
    pub psms: usize,
    pub score: f64,
    pub q_value: f64,
    pub subsumed: Vec<String>,
    pub peptides_per_accession: Vec<(String, usize)>,
    pub is_decoy: bool,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Inference {
    pub groups: Vec<ProteinGroup>,
    pub peptide_group: HashMap<String, usize>,
    pub shared_peptides: HashSet<String>,
    pub decoy_groups: Vec<ProteinGroup>,
}

impl Inference {
    pub fn family_q(&self) -> HashMap<&str, f64> {
        self.groups
            .iter()
            .flat_map(|g| g.families.iter().map(move |f| (f.as_str(), g.q_value)))
            .collect()
    }

    pub fn group_of(&self, psm: &PercolatorPsm) -> Option<&ProteinGroup> {
        self.peptide_group
            .get(&peptide_key(&psm.peptide))
            .map(|&g| &self.groups[g])
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GroupAt<'a> {
    Group {
        group: &'a ProteinGroup,
        unique: bool,
    },
    NoGroup,
    AboveCut,
}

impl Inference {
    pub fn group_at(&self, sequence: &str, max_q: f64) -> GroupAt<'_> {
        let sequence = fold_isoleucine_text(sequence);
        let sequence = sequence.as_str();
        let Some(&i) = self.peptide_group.get(sequence) else {
            return GroupAt::NoGroup;
        };
        let group = &self.groups[i];
        if group.q_value > max_q {
            return GroupAt::AboveCut;
        }
        GroupAt::Group {
            group,
            unique: !self.shared_peptides.contains(sequence),
        }
    }
}

struct SideGroup {
    families: Vec<String>,
    peptides: BTreeSet<usize>,
    shared: BTreeSet<usize>,
    score: f64,
    subsumed: Vec<String>,
}

struct Side {
    peptides: Vec<String>,
    groups: Vec<SideGroup>,
    family_group: HashMap<String, usize>,
}

/// Groups the families of `rows` by parsimony. `rows` holds each peptide once, in ascending
/// order, with its best score and all its families, as `infer_protein_groups` merges them.
fn parsimony(rows: Vec<(String, f64, BTreeSet<String>)>) -> Side {
    debug_assert!(rows.windows(2).all(|w| w[0].0 < w[1].0));
    let mut peptides: Vec<String> = Vec::with_capacity(rows.len());
    let mut scores: Vec<f64> = Vec::with_capacity(rows.len());
    let mut fam_peps: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
    for (i, (pep, score, fams)) in rows.into_iter().enumerate() {
        for f in fams {
            fam_peps.entry(f).or_default().insert(i);
        }
        peptides.push(pep);
        scores.push(score);
    }
    let mut by_set: BTreeMap<BTreeSet<usize>, Vec<String>> = BTreeMap::new();
    for (f, s) in fam_peps {
        by_set.entry(s).or_default().push(f);
    }
    let sets: Vec<(BTreeSet<usize>, Vec<String>)> = by_set.into_iter().collect();
    let mut groups_of_pep: HashMap<usize, Vec<usize>> = HashMap::new();
    for (g, (s, _)) in sets.iter().enumerate() {
        for &p in s {
            groups_of_pep.entry(p).or_default().push(g);
        }
    }
    let mut subsumed_by: Vec<Option<usize>> = vec![None; sets.len()];
    for (g, (s, _)) in sets.iter().enumerate() {
        let first = *s.iter().next().expect("a family names a peptide");
        subsumed_by[g] = groups_of_pep[&first]
            .iter()
            .copied()
            .filter(|&h| h != g && sets[h].0.len() > s.len() && s.is_subset(&sets[h].0))
            .max_by(|&a, &b| {
                sets[a]
                    .0
                    .len()
                    .cmp(&sets[b].0.len())
                    .then_with(|| sets[b].1.cmp(&sets[a].1))
            });
    }
    let root = |mut g: usize| {
        while let Some(h) = subsumed_by[g] {
            g = h;
        }
        g
    };
    let kept: Vec<usize> = (0..sets.len())
        .filter(|&g| subsumed_by[g].is_none())
        .collect();
    let owner = claim_by_score(&sets, &kept, &scores);
    let mut shared: HashMap<usize, bool> = HashMap::new();
    for (p, gs) in &groups_of_pep {
        let n = gs.iter().filter(|&&g| subsumed_by[g].is_none()).count();
        if n > 0 {
            shared.insert(*p, n > 1);
        }
    }
    let mut index_of: HashMap<usize, usize> = HashMap::new();
    let mut groups: Vec<SideGroup> = Vec::new();
    for &g in &kept {
        let assigned: BTreeSet<usize> = sets[g]
            .0
            .iter()
            .copied()
            .filter(|p| owner.get(p) == Some(&g))
            .collect();
        if assigned.is_empty() {
            continue;
        }
        index_of.insert(g, groups.len());
        groups.push(SideGroup {
            families: sets[g].1.clone(),
            shared: assigned.iter().copied().filter(|p| shared[p]).collect(),
            score: assigned
                .iter()
                .map(|&p| scores[p])
                .fold(f64::NEG_INFINITY, f64::max),
            peptides: assigned,
            subsumed: Vec::new(),
        });
    }
    for (g, (set, fams)) in sets.iter().enumerate() {
        if index_of.contains_key(&g) {
            continue;
        }
        let best = *set
            .iter()
            .max_by(|&&x, &&y| scores[x].total_cmp(&scores[y]).then(y.cmp(&x)))
            .expect("non-empty");
        let host = owner.get(&best).copied().unwrap_or_else(|| root(g));
        if let Some(&i) = index_of.get(&host) {
            groups[i].subsumed.extend(fams.iter().cloned());
        }
    }
    let mut family_group = HashMap::new();
    for (i, g) in groups.iter().enumerate() {
        for f in &g.families {
            family_group.insert(f.clone(), i);
        }
    }
    Side {
        peptides,
        groups,
        family_group,
    }
}

/// One peptide set in [`claim_by_score`]: the scores of its peptides no set has claimed yet,
/// best first, and its families for ties.
struct Claim<'a> {
    open: Vec<f64>,
    group: usize,
    names: &'a [String],
}

impl Ord for Claim<'_> {
    /// Higher for better unclaimed evidence: the best unclaimed score, then the next best and
    /// so on, then more unclaimed peptides; ties go to the smaller family names.
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        for (a, b) in self.open.iter().zip(&other.open) {
            match a.total_cmp(b) {
                std::cmp::Ordering::Equal => continue,
                o => return o,
            }
        }
        self.open
            .len()
            .cmp(&other.open.len())
            .then_with(|| other.names.cmp(self.names))
            .then_with(|| other.group.cmp(&self.group))
    }
}

impl PartialOrd for Claim<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Claim<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == std::cmp::Ordering::Equal
    }
}

impl Eq for Claim<'_> {}

/// Score-ordered set cover over the `kept` peptide sets [cite:zhang2007_idpicker_parsimony]:
/// repeatedly takes the set whose unclaimed peptides score highest ([`Claim`]) and gives it
/// those peptides. A set whose peptides were all claimed by better sets claims none; the
/// caller folds it into the set that claimed its best peptide. Returns each peptide's owner.
fn claim_by_score(
    sets: &[(BTreeSet<usize>, Vec<String>)],
    kept: &[usize],
    scores: &[f64],
) -> HashMap<usize, usize> {
    let mut owner: HashMap<usize, usize> = HashMap::new();
    let open = |g: usize, owner: &HashMap<usize, usize>| -> Vec<f64> {
        let mut v: Vec<f64> = sets[g]
            .0
            .iter()
            .filter(|p| !owner.contains_key(p))
            .map(|&p| scores[p])
            .collect();
        v.sort_by(|a, b| b.total_cmp(a));
        v
    };
    let mut heap: std::collections::BinaryHeap<Claim> = kept
        .iter()
        .map(|&g| Claim {
            open: open(g, &owner),
            group: g,
            names: &sets[g].1,
        })
        .collect();
    while let Some(c) = heap.pop() {
        let now = open(c.group, &owner);
        if now.is_empty() {
            continue;
        }
        if now.len() != c.open.len() {
            heap.push(Claim { open: now, ..c });
            continue;
        }
        for &p in &sets[c.group].0 {
            owner.entry(p).or_insert(c.group);
        }
    }
    owner
}

/// What the accepted target PSMs say about each target group: its PSM count, the accepted
/// peptides, the accessions its PSMs name and the accepted peptides of each accession.
struct GroupEvidence {
    psms: Vec<usize>,
    accepted_peps: BTreeSet<usize>,
    named: Vec<BTreeSet<String>>,
    per_accession: Vec<BTreeMap<String, BTreeSet<usize>>>,
}

/// A PSM's group, peptide, whether it is accepted, and the accessions it names there.
type Evidence<'a> = (usize, usize, bool, Vec<&'a str>);

/// [`GroupEvidence`] of `n_groups` groups: each PSM is mapped to its peptide (`peptides.0`),
/// that peptide's group (`peptides.1`) and the accessions `names(accession, group)` keeps, in
/// parallel passes; the counts and set unions do not depend on the order PSMs are added in.
fn group_evidence(
    targets: &HashMap<String, PercolatorPsm>,
    n_groups: usize,
    peptides: (&HashMap<&str, usize>, &HashMap<usize, usize>),
    accepted: &(impl Fn(&str) -> bool + Sync),
    names: &(impl Fn(&str, usize) -> bool + Sync),
) -> GroupEvidence {
    let (pep_index, pep_owner) = peptides;
    let mut ev = GroupEvidence {
        psms: vec![0usize; n_groups],
        accepted_peps: BTreeSet::new(),
        named: vec![BTreeSet::new(); n_groups],
        per_accession: vec![BTreeMap::new(); n_groups],
    };
    let mut rows = targets.iter();
    loop {
        let chunk: Vec<(&String, &PercolatorPsm)> = rows.by_ref().take(PSMS_PER_PASS).collect();
        if chunk.is_empty() {
            break;
        }
        let found: Vec<Option<Evidence<'_>>> = chunk
            .par_iter()
            .with_min_len(1024)
            .map(|&(id, p)| {
                let &pep = pep_index.get(peptide_key(&p.peptide).as_str())?;
                let &g = pep_owner.get(&pep)?;
                let kept: Vec<&str> = p
                    .proteins
                    .split(';')
                    .filter(|a| !a.is_empty() && names(a, g))
                    .collect();
                Some((g, pep, accepted(id), kept))
            })
            .collect();
        for (g, pep, ok, kept) in found.into_iter().flatten() {
            if ok {
                ev.psms[g] += 1;
                ev.accepted_peps.insert(pep);
            }
            for a in kept {
                if !ev.named[g].contains(a) {
                    ev.named[g].insert(a.to_string());
                }
                if ok {
                    match ev.per_accession[g].get_mut(a) {
                        Some(peps) => {
                            peps.insert(pep);
                        }
                        None => {
                            ev.per_accession[g].insert(a.to_string(), BTreeSet::from([pep]));
                        }
                    }
                }
            }
        }
    }
    ev
}

/// Target PSMs [`group_evidence`] maps in one parallel pass.
const PSMS_PER_PASS: usize = 1 << 20;

/// PSMs mapped to (peptide, score, families) in one parallel pass before they are merged into
/// the per-peptide map; a row holds a few hundred bytes, so a pass stays far below one row per
/// PSM of a study (tens of millions on a 669-run TMT study).
const ROWS_PER_PASS: usize = 1 << 16;

/// The family of accession `acc`: the family of its entry's origin, else the entry's accession,
/// else `acc` itself when the index has no such entry.
fn family_of<'a>(proteins: &HashMap<&str, &'a Protein>, acc: &'a str) -> &'a str {
    proteins.get(acc).map_or(acc, |p| {
        p.origin()
            .map_or(p.accession.as_str(), |o| o.family.as_ref())
    })
}

/// The target accession of decoy accession `acc`: `acc` without the decoy `prefix`, else without
/// the decoy `suffix`, else `acc` unchanged.
fn target_accession<'a>(acc: &'a str, prefix: &str, suffix: Option<&str>) -> &'a str {
    if let Some(t) = acc.strip_prefix(prefix) {
        return t;
    }
    match suffix {
        Some(s) => acc.strip_suffix(s).unwrap_or(acc),
        None => acc,
    }
}

/// Infers protein groups and their q-values by picked target-decoy competition
/// [cite:savitski2015_picked_fdr].
pub fn infer_protein_groups(
    targets: &HashMap<String, PercolatorPsm>,
    decoys: &HashMap<String, PercolatorPsm>,
    idx: &SearchIndex,
    accepted: impl Fn(&str) -> bool + Sync,
) -> Inference {
    let proteins: HashMap<&str, &Protein> = idx
        .db
        .proteins
        .iter()
        .map(|p| (p.accession.as_str(), p))
        .collect();
    let prefix = format!("{}_", idx.decoy_prefix);
    let decoy_suffix = idx.decoy_suffix.as_deref();
    let knockoff = |acc: &str| proteins.get(acc).is_some_and(|p| p.is_knockoff());
    let rows = |map: &HashMap<String, PercolatorPsm>, decoy: bool| {
        let mut best: HashMap<String, (f64, BTreeSet<String>)> = HashMap::new();
        let mut psms = map.values();
        loop {
            let chunk: Vec<&PercolatorPsm> = psms.by_ref().take(ROWS_PER_PASS).collect();
            if chunk.is_empty() {
                break;
            }
            let found: Vec<Option<(String, f64, BTreeSet<String>)>> = chunk
                .par_iter()
                .map(|p| {
                    let score = p.score?;
                    let fams: BTreeSet<String> = p
                        .proteins
                        .split(';')
                        .filter(|a| !a.is_empty())
                        .filter(|a| decoy || !idx.is_decoy_accession(a))
                        .map(|a| {
                            if decoy {
                                target_accession(a, &prefix, decoy_suffix)
                            } else {
                                a
                            }
                        })
                        .filter(|a| !knockoff(a))
                        .map(|a| family_of(&proteins, a).to_string())
                        .collect();
                    (!fams.is_empty()).then(|| (peptide_key(&p.peptide), score, fams))
                })
                .collect();
            for (pep, score, fams) in found.into_iter().flatten() {
                let e = best
                    .entry(pep)
                    .or_insert_with(|| (f64::NEG_INFINITY, BTreeSet::new()));
                e.0 = e.0.max(score);
                e.1.extend(fams);
            }
        }
        let mut out: Vec<(String, f64, BTreeSet<String>)> =
            best.into_iter().map(|(pep, (s, f))| (pep, s, f)).collect();
        out.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)));
        out
    };
    let target = parsimony(rows(targets, false));
    let decoy = parsimony(rows(decoys, true));
    log::debug!(
        target: "inference",
        "parsimony: {} target, {} decoy groups",
        target.groups.len(),
        decoy.groups.len()
    );

    let (q_of, decoy_q) = picked_group_q(&target, &decoy);

    let pep_index: HashMap<&str, usize> = target
        .peptides
        .iter()
        .enumerate()
        .map(|(i, p)| (p.as_str(), i))
        .collect();
    let mut pep_owner: HashMap<usize, usize> = HashMap::new();
    for (g, grp) in target.groups.iter().enumerate() {
        for &p in &grp.peptides {
            pep_owner.insert(p, g);
        }
    }
    let GroupEvidence {
        psms,
        accepted_peps,
        named,
        per_accession,
    } = group_evidence(
        targets,
        target.groups.len(),
        (&pep_index, &pep_owner),
        &accepted,
        &|a: &str, g: usize| {
            !knockoff(a) && !idx.is_decoy_accession(a) && {
                let family = family_of(&proteins, a);
                target.groups[g].families.iter().any(|f| f == family)
            }
        },
    );

    log::debug!(target: "inference", "PSMs counted per group");
    let lead_of = |g: usize| -> String {
        let candidates: Vec<&String> = if named[g].is_empty() {
            target.groups[g].families.iter().collect()
        } else {
            named[g].iter().collect()
        };
        choose_lead(&candidates, &per_accession[g], |a| {
            proteins
                .get(a)
                .is_some_and(|p| p.entry_kind() == EntryKind::Reference)
        })
    };
    let mut order: Vec<usize> = (0..target.groups.len()).collect();
    order.sort_by(|&a, &b| {
        target.groups[b]
            .score
            .total_cmp(&target.groups[a].score)
            .then_with(|| target.groups[a].families.cmp(&target.groups[b].families))
    });
    let mut new_index = vec![0usize; target.groups.len()];
    let groups: Vec<ProteinGroup> = order
        .iter()
        .enumerate()
        .map(|(i, &g)| {
            new_index[g] = i;
            let s = &target.groups[g];
            ProteinGroup {
                id: i + 1,
                lead: lead_of(g),
                families: s.families.clone(),
                accessions: named[g].iter().cloned().collect(),
                peptides: s.peptides.intersection(&accepted_peps).count(),
                unique: s
                    .peptides
                    .iter()
                    .filter(|p| accepted_peps.contains(p) && !s.shared.contains(p))
                    .count(),
                razor: s.shared.intersection(&accepted_peps).count(),
                psms: psms[g],
                score: s.score,
                q_value: q_of.get(&g).copied().unwrap_or(1.0),
                subsumed: {
                    let mut v = s.subsumed.clone();
                    v.sort();
                    v.dedup();
                    v
                },
                peptides_per_accession: per_accession[g]
                    .iter()
                    .map(|(a, peps)| (a.clone(), peps.len()))
                    .collect(),
                is_decoy: false,
            }
        })
        .collect();
    let shared_peptides = target
        .groups
        .iter()
        .flat_map(|g| g.shared.iter().map(|&p| target.peptides[p].clone()))
        .collect();
    let peptide_group = pep_owner
        .into_iter()
        .map(|(p, g)| (target.peptides[p].clone(), new_index[g]))
        .collect();
    let decoy_groups = decoy_groups(&decoy, decoy_q, &prefix, groups.len() + 1);
    Inference {
        groups,
        peptide_group,
        shared_peptides,
        decoy_groups,
    }
}

/// Accession prefixes that mark a contaminant entry, compared without case: `CONTAMINANT_`,
/// `CONTAM_` (FragPipe and Philosopher), `CON__` (MaxQuant) and `Cont_` (ProteoBench).
const CONTAMINANT_PREFIXES: [&str; 4] = ["CONTAMINANT_", "CONTAM_", "CON__", "CONT_"];

/// Whether `accession` names a contaminant entry: the accession, or the accession field of a
/// UniProt-style `db|ACCESSION|ENTRY_NAME` identifier, starts with one of
/// [`CONTAMINANT_PREFIXES`].
pub fn is_contaminant(accession: &str) -> bool {
    let field = accession.split('|').nth(1).unwrap_or(accession);
    [accession, field].iter().any(|a| {
        CONTAMINANT_PREFIXES.iter().any(|p| {
            a.get(..p.len())
                .is_some_and(|head| head.eq_ignore_ascii_case(p))
        })
    })
}

/// The lead of a group among its `candidates` (the accessions its PSMs name, else its families):
/// a non-contaminant entry before a contaminant one, then a reference entry (`reference`) before
/// an isoform, variant or chain, then the accession with the most accepted peptides
/// (`accepted_peptides`), then the first accession in sort order. Families in one group explain
/// the same peptides, so between them only the first two rules and the final tie-break decide.
fn choose_lead(
    candidates: &[&String],
    accepted_peptides: &BTreeMap<String, BTreeSet<usize>>,
    reference: impl Fn(&str) -> bool,
) -> String {
    let rank = |a: &str| {
        (
            !is_contaminant(a),
            reference(a),
            accepted_peptides.get(a).map_or(0, BTreeSet::len),
        )
    };
    candidates
        .iter()
        .max_by(|a, b| rank(a).cmp(&rank(b)).then_with(|| b.cmp(a)))
        .map(|a| a.to_string())
        .unwrap_or_default()
}

/// Picked competition [cite:savitski2015_picked_fdr] between the target and decoy group of each
/// protein family: the better-scoring side wins the family, then the winners are ranked and given
/// q-values. Returns the target groups' q-values and the decoy winners with theirs.
fn picked_group_q(target: &Side, decoy: &Side) -> (HashMap<usize, f64>, Vec<(usize, f64)>) {
    let member = |s: &Side| -> HashMap<String, usize> {
        let mut m = s.family_group.clone();
        for (i, g) in s.groups.iter().enumerate() {
            for f in &g.subsumed {
                m.entry(f.clone()).or_insert(i);
            }
        }
        m
    };
    let (t_member, d_member) = (member(target), member(decoy));
    let families: BTreeSet<&String> = t_member.keys().chain(d_member.keys()).collect();
    let mut t_win: BTreeSet<usize> = BTreeSet::new();
    let mut d_win: BTreeSet<usize> = BTreeSet::new();
    for f in families {
        let t = t_member.get(f).map(|&g| (g, target.groups[g].score));
        let d = d_member.get(f).map(|&g| (g, decoy.groups[g].score));
        match (t, d) {
            (Some((g, ts)), Some((_, ds))) if ts > ds => {
                t_win.insert(g);
            }
            (Some(_), Some((g, _))) | (None, Some((g, _))) => {
                d_win.insert(g);
            }
            (Some((g, _)), None) => {
                t_win.insert(g);
            }
            (None, None) => {}
        }
    }
    let mut ranked: Vec<(f64, bool, usize)> = t_win
        .iter()
        .map(|&g| (target.groups[g].score, false, g))
        .chain(d_win.iter().map(|&g| (decoy.groups[g].score, true, g)))
        .collect();
    ranked.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)).then(a.2.cmp(&b.2)));
    let fdp = ranked_q::<Counts>(
        ranked.len(),
        |c, rank| c.add(ranked[rank].1),
        |_, _| false,
        Eval::PerRow,
        Counts::ratio,
        1.0,
    );
    let mut q_of: HashMap<usize, f64> = HashMap::new();
    let mut decoy_q: Vec<(usize, f64)> = Vec::new();
    for (&(_, is_decoy, g), &q) in ranked.iter().zip(&fdp) {
        if is_decoy {
            decoy_q.push((g, q));
        } else {
            q_of.insert(g, q);
        }
    }
    (q_of, decoy_q)
}

/// The decoy groups that won their family, as `ProteinGroup`s with decoy accessions (`prefix`
/// and the family), sorted by score and numbered from `first_id`.
fn decoy_groups(
    decoy: &Side,
    decoy_q: Vec<(usize, f64)>,
    prefix: &str,
    first_id: usize,
) -> Vec<ProteinGroup> {
    let decoy_accession = |f: &str| format!("{prefix}{f}");
    let mut decoy_groups: Vec<ProteinGroup> = decoy_q
        .into_iter()
        .map(|(g, q)| {
            let s = &decoy.groups[g];
            let accessions: Vec<String> = s.families.iter().map(|f| decoy_accession(f)).collect();
            ProteinGroup {
                id: 0,
                lead: choose_lead(
                    &accessions.iter().collect::<Vec<_>>(),
                    &BTreeMap::new(),
                    |_| true,
                ),
                families: s.families.clone(),
                peptides_per_accession: accessions
                    .iter()
                    .map(|a| (a.clone(), s.peptides.len()))
                    .collect(),
                accessions,
                peptides: s.peptides.len(),
                unique: s.peptides.len() - s.shared.len(),
                razor: s.shared.len(),
                psms: 0,
                score: s.score,
                q_value: q,
                subsumed: Vec::new(),
                is_decoy: true,
            }
        })
        .collect();
    decoy_groups.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.lead.cmp(&b.lead))
    });
    for (i, g) in decoy_groups.iter_mut().enumerate() {
        g.id = first_id + i;
    }
    decoy_groups
}

pub fn write_protein_groups_tsv(path: &std::path::Path, inf: &Inference) -> std::io::Result<()> {
    use std::io::Write;
    crate::atomic::write_atomic(path, |path| {
        let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
        writeln!(
            w,
            "protein_group\tlead\taccessions\tfamilies\tpeptides\tunique_peptides\trazor_peptides\tpsms\tbest_score\tprotein_q\tsubsumed"
        )?;
        for g in &inf.groups {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{}\t{}",
                g.id,
                g.lead,
                g.accessions.join(";"),
                g.families.join(";"),
                g.peptides,
                g.unique,
                g.razor,
                g.psms,
                g.score,
                g.q_value,
                g.subsumed.join(";")
            )?;
        }
        w.flush()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::protein::ProteinDb;

    fn psm(id: &str, score: f64, peptide: &str, proteins: &str) -> (String, PercolatorPsm) {
        (
            id.into(),
            PercolatorPsm {
                pooled_q_value: None,
                psm_id: id.into(),
                q_value: 0.001,
                pep: 0.0,
                score: Some(score),
                peptide: peptide.into(),
                proteins: proteins.into(),
            },
        )
    }

    fn index() -> SearchIndex {
        let p = |acc: &str| model::Protein {
            accession: acc.into(),
            description: String::new(),
            sequence: b"PEPTIDEK".to_vec(),
            annotation: None,
        };
        SearchIndex::from_target_db(
            &ProteinDb {
                proteins: vec![p("A"), p("B"), p("C"), p("D"), p("E")],
            },
            "XXX",
        )
    }

    #[test]
    fn i_l_twins_are_one_peptide_with_the_proteins_of_both() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.LDLK.R", "A"),
            psm("2", 4.0, "K.IDLK.R", "B"),
            psm("3", 3.0, "K.AAAK.R", "A"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |_| true);
        assert_eq!(inf.groups.len(), 1, "B adds no peptide A lacks: subsumed");
        let a = &inf.groups[0];
        assert_eq!(a.families, vec!["A"]);
        assert_eq!(a.subsumed, vec!["B"]);
        assert_eq!((a.peptides, a.psms), (2, 3), "the twin pair counts once");
        assert_eq!(inf.group_of(&targets["2"]), inf.group_of(&targets["1"]));
        assert!(matches!(
            inf.group_at("IDLK", 0.01),
            GroupAt::Group { unique: true, .. }
        ));
    }

    #[test]
    fn parsimony_merges_subsumes_and_assigns_razor_peptides() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.AAAK.R", "A;B"),
            psm("2", 4.0, "K.CCCK.R", "A;B"),
            psm("3", 3.0, "K.DDDK.R", "C;D"),
            psm("4", 2.0, "K.EEEK.R", "D"),
            psm("5", 1.0, "K.FFFK.R", "D;E"),
            psm("6", 0.5, "K.GGGK.R", "E"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |_| true);
        assert_eq!(inf.groups.len(), 3);
        let ab = &inf.groups[0];
        assert_eq!(ab.families, vec!["A", "B"]);
        assert_eq!((ab.peptides, ab.unique, ab.razor), (2, 2, 0));
        let d = &inf.groups[1];
        assert_eq!(d.families, vec!["D"]);
        assert_eq!(d.subsumed, vec!["C"]);
        assert_eq!((d.peptides, d.unique, d.razor), (3, 2, 1));
        let e = &inf.groups[2];
        assert_eq!((e.peptides, e.unique, e.razor, e.score), (1, 1, 0, 0.5));
        assert_eq!(inf.group_of(&targets["5"]).unwrap().families, vec!["D"]);
        assert_eq!(inf.shared_peptides, ["FFFK".to_string()].into());
        match inf.group_at("FFFK", 0.01) {
            GroupAt::Group { group, unique } => {
                assert_eq!(
                    (group.families.as_slice(), unique),
                    (&["D".to_string()][..], false)
                );
            }
            other => panic!("{other:?}"),
        }
        assert!(matches!(
            inf.group_at("EEEK", 0.01),
            GroupAt::Group { unique: true, .. }
        ));
        assert_eq!(inf.group_at("WWWK", 0.01), GroupAt::NoGroup);
        assert!(inf.groups.iter().all(|g| g.q_value == 0.0));
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |id| id != "6");
        let e = &inf.groups[2];
        assert_eq!((e.peptides, e.unique, e.psms, e.score), (0, 0, 0, 0.5));
    }

    #[test]
    fn parsimony_folds_a_group_whose_peptides_better_groups_explain() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.AAAK.R", "A;H1"),
            psm("2", 4.0, "K.CCCK.R", "A;H2"),
            psm("3", 4.5, "K.DDDK.R", "H1"),
            psm("4", 4.8, "K.EEEK.R", "H2"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |_| true);
        let fams: Vec<&[String]> = inf.groups.iter().map(|g| g.families.as_slice()).collect();
        assert_eq!(fams, [&["H1".to_string()][..], &["H2".to_string()][..]]);
        assert_eq!(inf.groups[0].subsumed, vec!["A"]);
        assert_eq!((inf.groups[0].score, inf.groups[1].score), (5.0, 4.8));
        let targets: HashMap<String, PercolatorPsm> = targets
            .into_iter()
            .chain([psm("5", 0.1, "K.FFFK.R", "A")])
            .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |_| true);
        let a = inf.groups.iter().find(|g| g.families == ["A"]).expect("A keeps FFFK");
        assert_eq!((a.peptides, a.score), (1, 0.1));
    }

    #[test]
    fn knockoff_entries_are_evidence_for_no_protein() {
        use model::protein::{EntryOrigin, ProteinAnnotation};
        use std::sync::Arc;
        let mut db = ProteinDb {
            proteins: vec![model::Protein {
                accession: "A".into(),
                description: String::new(),
                sequence: b"PEPTIDEK".to_vec(),
                annotation: None,
            }],
        };
        let origin = EntryOrigin {
            kind: EntryKind::Variant,
            family: Arc::from("A"),
            feature: Arc::from("VAR_KO"),
            variant_delta_da: 0.0,
            knockoff_of: Some(Arc::from("VAR_1")),
            source: None,
            tier: Default::default(),
        };
        db.proteins.push(model::Protein {
            accession: "A-KO".into(),
            description: String::new(),
            sequence: b"PEPTLDEK".to_vec(),
            annotation: Some(Arc::new(
                ProteinAnnotation::new(Vec::new(), None).with_origin(Some(origin)),
            )),
        });
        let idx = SearchIndex::from_target_db(&db, "XXX");
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 2.0, "K.AAAK.R", "A"),
            psm("2", 9.0, "K.KKKK.R", "A-KO"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &idx, |_| true);
        assert_eq!(inf.groups.len(), 1);
        let g = &inf.groups[0];
        assert_eq!((g.peptides, g.score), (1, 2.0));
        assert_eq!(g.accessions, vec!["A"]);
        assert!(inf.group_of(&targets["2"]).is_none());
    }

    #[test]
    fn decoy_accessions_on_target_rows_are_no_target_families() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.AAAK.R", "A"),
            psm("2", 4.0, "K.CCCK.R", "A;XXX_B"),
            psm("3", 9.0, "K.DDDK.R", "XXX_C"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &index(), |_| true);
        assert_eq!(inf.groups.len(), 1);
        let g = &inf.groups[0];
        assert_eq!(g.accessions, vec!["A"]);
        assert_eq!((g.peptides, g.unique, g.score), (2, 2, 5.0));
        assert!(inf.group_of(&targets["3"]).is_none());
        assert!(inf.decoy_groups.is_empty());
    }

    #[test]
    fn a_decoy_of_an_annotated_entry_is_no_accession_of_its_target_group() {
        use model::protein::{EntryOrigin, ProteinAnnotation};
        use std::sync::Arc;
        let variant = EntryOrigin {
            kind: EntryKind::Variant,
            family: Arc::from("A"),
            feature: Arc::from("VAR_1"),
            variant_delta_da: 0.0,
            knockoff_of: None,
            source: None,
            tier: Default::default(),
        };
        let db = ProteinDb {
            proteins: vec![
                model::Protein {
                    accession: "A".into(),
                    description: String::new(),
                    sequence: b"PEPTIDEK".to_vec(),
                    annotation: None,
                },
                model::Protein {
                    accession: "A-1".into(),
                    description: String::new(),
                    sequence: b"PEPTLDEK".to_vec(),
                    annotation: Some(Arc::new(
                        ProteinAnnotation::new(Vec::new(), None).with_origin(Some(variant)),
                    )),
                },
            ],
        };
        let idx = SearchIndex::from_target_db(&db, "XXX");
        assert!(idx.is_decoy_accession("XXX_A-1"));
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.AAAK.R", "A;XXX_A-1"),
            psm("2", 4.0, "K.CCCK.R", "A"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &HashMap::new(), &idx, |_| true);
        assert_eq!(inf.groups.len(), 1);
        assert_eq!(inf.groups[0].accessions, vec!["A"]);
    }

    #[test]
    fn picked_competition_pairs_a_family_with_its_own_decoy() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("a", 5.0, "K.AAAK.R", "A"),
            psm("b", 4.0, "K.BBBK.R", "B"),
            psm("c", 1.0, "K.CCCK.R", "C"),
            psm("d", 0.5, "K.DDDK.R", "D"),
        ]
        .into_iter()
        .collect();
        let decoys: HashMap<String, PercolatorPsm> = [
            psm("x", 3.0, "K.XBXK.R", "XXX_B"),
            psm("y", 2.0, "K.XCXK.R", "XXX_C"),
        ]
        .into_iter()
        .collect();
        let inf = infer_protein_groups(&targets, &decoys, &index(), |_| true);
        let q: HashMap<&str, f64> = inf
            .groups
            .iter()
            .map(|g| (g.lead.as_str(), g.q_value))
            .collect();
        assert_eq!(q["A"], 0.0);
        assert_eq!(q["B"], 0.0);
        assert_eq!(q["C"], 1.0, "a target that lost to its decoy");
        assert!((q["D"] - 1.0 / 3.0).abs() < 1e-12);
        assert_eq!(inf.decoy_groups.len(), 1);
        let d = &inf.decoy_groups[0];
        assert_eq!((d.lead.as_str(), d.is_decoy, d.id), ("XXX_C", true, 5));
        assert!((d.q_value - 1.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn a_decoy_suffix_pairs_a_family_with_its_decoy_with_or_without_its_separator() {
        let entry = |acc: &str| model::Protein {
            accession: acc.into(),
            description: String::new(),
            sequence: b"PEPTIDEK".to_vec(),
            annotation: None,
        };
        let db = ProteinDb {
            proteins: ["A", "B", "C", "A_rev", "B_rev", "C_rev"]
                .map(entry)
                .to_vec(),
        };
        let targets: HashMap<String, PercolatorPsm> = [
            psm("a", 5.0, "K.AAAK.R", "A"),
            psm("b", 4.0, "K.BBBK.R", "B"),
            psm("c", 1.0, "K.CCCK.R", "C"),
        ]
        .into_iter()
        .collect();
        let decoys: HashMap<String, PercolatorPsm> = [
            psm("x", 3.0, "K.XBXK.R", "B_rev"),
            psm("y", 2.0, "K.XCXK.R", "C_rev"),
        ]
        .into_iter()
        .collect();
        for suffix in ["_rev", "rev"] {
            let idx = SearchIndex::from_target_db_with_strategy(
                &db,
                "XXX",
                Some(suffix),
                search::decoy::DecoyStrategy::None,
                search::decoy::DEFAULT_DECOY_SEED,
            );
            let inf = infer_protein_groups(&targets, &decoys, &idx, |_| true);
            let q: HashMap<&str, f64> = inf
                .groups
                .iter()
                .map(|g| (g.lead.as_str(), g.q_value))
                .collect();
            assert_eq!(q["B"], 0.0, "{suffix}: B wins against B_rev");
            assert_eq!(q["C"], 1.0, "{suffix}: C loses to C_rev");
            let won: Vec<&[String]> = inf
                .decoy_groups
                .iter()
                .map(|g| g.families.as_slice())
                .collect();
            assert_eq!(won, [["C".to_string()]], "{suffix}");
        }
    }

    #[test]
    fn a_target_entry_leads_the_group_it_shares_with_its_contaminant_copy() {
        let p = |acc: &str| model::Protein {
            accession: acc.into(),
            description: String::new(),
            sequence: b"PEPTIDEK".to_vec(),
            annotation: None,
        };
        let con = "sp|CONTAM_P08727|CONTAM_K1C19_HUMAN";
        let human = "sp|P08727|K1C19_HUMAN";
        let other = "sp|CONTAM_P00761|CONTAM_TRYP_PIG";
        let idx = SearchIndex::from_target_db(
            &ProteinDb {
                proteins: vec![p(con), p(human), p(other)],
            },
            "XXX",
        );
        let both = format!("{con};{human}");
        let targets: HashMap<String, PercolatorPsm> = [
            psm("1", 5.0, "K.AAAK.R", &both),
            psm("2", 4.0, "K.CCCK.R", &both),
            psm("3", 3.0, "K.DDDK.R", other),
        ]
        .into_iter()
        .collect();
        let decoys: HashMap<String, PercolatorPsm> =
            [psm("x", 9.0, "K.XAXK.R", &format!("XXX_{con};XXX_{human}"))]
                .into_iter()
                .collect();
        let inf = infer_protein_groups(&targets, &decoys, &idx, |_| true);
        let lead_of = |acc: &str| {
            inf.groups
                .iter()
                .find(|g| g.accessions.iter().any(|a| a == acc))
                .map(|g| g.lead.clone())
        };
        assert_eq!(lead_of(human).as_deref(), Some(human));
        assert_eq!(
            inf.groups[0].accessions,
            vec![con.to_string(), human.to_string()],
            "the accession list stays sorted"
        );
        assert_eq!(
            lead_of(other).as_deref(),
            Some(other),
            "a contaminant-only group"
        );
        assert_eq!(inf.decoy_groups.len(), 1);
        assert_eq!(inf.decoy_groups[0].lead, format!("XXX_{human}"));
    }

    #[test]
    fn contaminants_are_recognised_by_the_common_prefixes() {
        for acc in [
            "CONTAMINANT_P02768",
            "sp|CONTAM_P02768|CONTAM_ALBU_BOVIN",
            "contam_sp|P02768|ALBU_BOVIN",
            "CON__P02768",
            "Cont_P02768",
            "XXX_sp|CONTAM_P02768|CONTAM_ALBU_BOVIN",
        ] {
            assert!(is_contaminant(acc), "{acc}");
        }
        for acc in [
            "sp|P02768|ALBU_HUMAN",
            "P02768",
            "CON",
            "tr|A0A0|CONT_HUMAN",
        ] {
            assert!(!is_contaminant(acc), "{acc}");
        }
    }

    #[test]
    fn the_lead_is_the_entry_with_the_most_accepted_peptides_before_the_name() {
        let (a1, a2, a3) = ("A-1".to_string(), "A-2".to_string(), "A-3".to_string());
        let peptides: BTreeMap<String, BTreeSet<usize>> = [
            (a1.clone(), BTreeSet::from([0])),
            (a2.clone(), BTreeSet::from([0, 1])),
            (a3.clone(), BTreeSet::from([0, 1])),
        ]
        .into();
        assert_eq!(choose_lead(&[&a1, &a2, &a3], &peptides, |_| false), "A-2");
        assert_eq!(
            choose_lead(&[&a1, &a2, &a3], &peptides, |a| a == "A-1"),
            "A-1"
        );
        assert_eq!(choose_lead(&[], &peptides, |_| true), "");
    }

    #[test]
    fn a_subsumed_family_competes_through_its_host_group() {
        let targets: HashMap<String, PercolatorPsm> = [
            psm("c1", 5.0, "K.EEEK.R", "C"),
            psm("c2", 3.0, "K.CCCK.R", "C;D"),
        ]
        .into_iter()
        .collect();
        let decoys: HashMap<String, PercolatorPsm> =
            [psm("x", 1.5, "K.XDXK.R", "XXX_D")].into_iter().collect();
        let inf = infer_protein_groups(&targets, &decoys, &index(), |_| true);
        assert_eq!(inf.groups.len(), 1);
        assert_eq!(inf.groups[0].subsumed, vec!["D"]);
        assert_eq!(inf.groups[0].q_value, 0.0);
        assert!(inf.decoy_groups.is_empty(), "{:?}", inf.decoy_groups);
        let decoys: HashMap<String, PercolatorPsm> =
            [psm("x", 9.0, "K.XDXK.R", "XXX_D")].into_iter().collect();
        let inf = infer_protein_groups(&targets, &decoys, &index(), |_| true);
        assert_eq!(inf.decoy_groups.len(), 1);
    }
}
