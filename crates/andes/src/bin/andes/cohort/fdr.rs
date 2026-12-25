//! `andes cohort fdr`: the peptide-level FDR of a `dataset` FDR group across its separately
//! rescored projects. Each project's PSMs at its own q <= `candidate_fdr` are candidates;
//! peptidoforms (isobaric labels left out) are ranked by their best PEP within one subgroup
//! (fraction class, carrying the class modification or not), and target-decoy competition
//! gives each its q. Each project's rows are then written again with that q.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use super::class::FractionClass;
use super::peptidoform::{decompose, ProjectMods};
use super::units::{project_prefix, COHORT_FDR_SUFFIX, COHORT_PSM_SUFFIXES};
use super::{Mods, Plan, PlannedGroup};
use crate::spectra::title_run;

/// The decoy peptidoforms below which a subgroup's q is reported as coarse: q below 1/n is
/// not resolved.
const FEW_DECOYS: usize = 100;
/// The PEP floor of rescoring, below which -log10(PEP) does not rank.
const PEP_FLOOR: f64 = 1e-10;
/// Weight of the project's own score in the cohort score, which only breaks PEP ties.
const SCORE_TIE_WEIGHT: f64 = 1e-6;

/// Every fraction class, in subgroup order.
const CLASSES: [FractionClass; 5] = [
    FractionClass::Global,
    FractionClass::Phospho,
    FractionClass::PhosphoTyr,
    FractionClass::Acetyl,
    FractionClass::Ubiquityl,
];

/// A subgroup: one fraction class, its peptidoforms carrying the class modification or not.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Subgroup {
    pub class: FractionClass,
    pub modified: bool,
}

impl Subgroup {
    fn index(&self) -> u8 {
        let c = CLASSES.iter().position(|c| *c == self.class).unwrap_or(0) as u8;
        c * 2 + self.modified as u8
    }

    fn of(index: u8) -> Subgroup {
        Subgroup {
            class: CLASSES[(index / 2) as usize % CLASSES.len()],
            modified: index % 2 == 1,
        }
    }
}

/// One candidate PSM: its subgroup, its peptidoform's key index, target or decoy, its PEP.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Candidate {
    pub subgroup: u8,
    pub key: u32,
    pub decoy: bool,
    pub pep: f64,
}

/// The q of each (subgroup, key, decoy) peptidoform: target-decoy competition of the best
/// PEP per peptidoform within each subgroup, q = (decoys + 1) / targets made monotone, the
/// convention of rescoring.
pub(crate) fn peptide_q(cands: &[Candidate]) -> HashMap<(u8, u32, bool), f64> {
    let mut best: BTreeMap<u8, HashMap<(u32, bool), f64>> = BTreeMap::new();
    for c in cands {
        let e = best
            .entry(c.subgroup)
            .or_default()
            .entry((c.key, c.decoy))
            .or_insert(f64::INFINITY);
        if c.pep < *e {
            *e = c.pep;
        }
    }
    let mut out = HashMap::new();
    for (sub, forms) in best {
        let mut entries: Vec<((u32, bool), f64)> = forms.into_iter().collect();
        entries.sort_by_key(|((k, d), _)| (*k, *d));
        let scores: Vec<f64> = entries.iter().map(|(_, p)| -p).collect();
        let decoys: Vec<bool> = entries.iter().map(|((_, d), _)| *d).collect();
        let q = learn::tdc::tdc_q(&scores, &decoys, false);
        for (((k, d), _), q) in entries.into_iter().zip(q) {
            out.insert((sub, k, d), q);
        }
    }
    out
}

/// One line of the group's cohort FDR summary.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SummaryRow {
    pub class: String,
    pub subgroup: String,
    pub projects: usize,
    pub target_peptidoforms: usize,
    pub decoy_peptidoforms: usize,
    pub accepted_targets: usize,
    pub accepted_decoys: usize,
}

/// The columns of a result file this step reads, and how many fields a line splits into
/// (the protein columns after the last header name stay one field).
struct Columns {
    psm_id: usize,
    score: usize,
    q: usize,
    pep: usize,
    peptide: usize,
    fields: usize,
}

impl Columns {
    fn of(header: &str, path: &Path) -> Result<Columns, String> {
        let names: Vec<&str> = header.trim_end_matches(['\r', '\n']).split('\t').collect();
        let at = |n: &str| {
            names
                .iter()
                .position(|x| *x == n)
                .ok_or_else(|| format!("{}: no `{n}` column in the header", path.display()))
        };
        Ok(Columns {
            psm_id: at("PSMId")?,
            score: at("score")?,
            q: at("q-value")?,
            pep: at("posterior_error_prob")?,
            peptide: at("peptide")?,
            fields: names.len(),
        })
    }
}

/// A parsed line: its fields, the protein columns kept in the last one.
struct Line<'a> {
    fields: Vec<&'a str>,
}

impl<'a> Line<'a> {
    fn parse(text: &'a str, c: &Columns, path: &Path, n: usize) -> Result<Line<'a>, String> {
        let fields: Vec<&str> = text.splitn(c.fields, '\t').collect();
        let need = [c.psm_id, c.score, c.q, c.pep, c.peptide]
            .into_iter()
            .max()
            .unwrap_or(0);
        if fields.len() <= need {
            return Err(format!("{}:{n}: {} fields", path.display(), fields.len()));
        }
        Ok(Line { fields })
    }

    fn num(&self, i: usize, path: &Path, n: usize) -> Result<f64, String> {
        self.fields[i]
            .parse()
            .map_err(|_| format!("{}:{n}: `{}` is not a number", path.display(), self.fields[i]))
    }
}

/// One project of the group: its name, the mods of each of its runs, its class.
struct Project {
    name: String,
    prefix: PathBuf,
    class: FractionClass,
    run_mods: HashMap<String, usize>,
    mods: Vec<ProjectMods>,
}

impl Project {
    fn mods_of(&self, psm_id: &str, path: &Path) -> Result<&ProjectMods, String> {
        let run = output::spec_id_run(psm_id);
        match self.run_mods.get(run) {
            Some(&i) => Ok(&self.mods[i]),
            None if self.mods.len() == 1 => Ok(&self.mods[0]),
            None => Err(format!(
                "{}: PSMId `{psm_id}` names no run of project {}",
                path.display(),
                self.name
            )),
        }
    }
}

fn projects(plan: &Plan, g: &PlannedGroup, root: &Path) -> Result<Vec<Project>, String> {
    let mut out = Vec::new();
    for p in &g.projects {
        let mut seen: Vec<Mods> = Vec::new();
        let mut mods = Vec::new();
        let mut run_mods = HashMap::new();
        let mut class = FractionClass::Global;
        for r in plan.runs.iter().filter(|r| r.group == g.name && r.project == *p) {
            class = r.class;
            let i = match seen.iter().position(|m| *m == r.mods) {
                Some(i) => i,
                None => {
                    mods.push(ProjectMods::new(&r.mods).map_err(|e| format!("{p}: {e}"))?);
                    seen.push(r.mods.clone());
                    seen.len() - 1
                }
            };
            run_mods.insert(title_run(Path::new(&r.stage_as)).to_string(), i);
        }
        if mods.is_empty() {
            return Err(format!("group {}: project {p} has no runs", g.name));
        }
        out.push(Project {
            name: p.clone(),
            prefix: root.join(project_prefix(g, p)),
            class,
            run_mods,
            mods,
        });
    }
    Ok(out)
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    PathBuf::from(format!("{}{suffix}", prefix.display()))
}

fn open_lines(path: &Path) -> Result<std::io::Lines<BufReader<std::fs::File>>, String> {
    let f = std::fs::File::open(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    Ok(BufReader::new(f).lines())
}

/// Keys of the group's peptidoforms, interned.
#[derive(Default)]
struct Keys {
    index: HashMap<String, u32>,
}

impl Keys {
    fn get(&mut self, key: String) -> u32 {
        let n = self.index.len() as u32;
        *self.index.entry(key).or_insert(n)
    }
}

/// The subgroup and key of a row's peptide in `project`.
fn form_of(
    project: &Project,
    line: &Line,
    c: &Columns,
    keys: &mut Keys,
    path: &Path,
) -> Result<(u8, u32, bool), String> {
    let mods = project.mods_of(line.fields[c.psm_id], path)?;
    let form = decompose(line.fields[c.peptide], mods).map_err(|e| format!("{}: {e}", path.display()))?;
    let sub = Subgroup {
        class: project.class,
        modified: project.class.carries(&form),
    };
    Ok((sub.index(), keys.get(form.key()), form.ambiguous))
}

/// Calls `on_header` with the header of `path`, then `f` on every line at own q <= `max_q`
/// with its line number.
fn each_candidate(
    path: &Path,
    max_q: f64,
    on_header: impl FnOnce(&str) -> Result<(), String>,
    mut f: impl FnMut(&str, &Columns, usize) -> Result<(), String>,
) -> Result<(), String> {
    let mut lines = open_lines(path)?;
    let header = match lines.next() {
        Some(h) => h.map_err(|e| format!("cannot read {}: {e}", path.display()))?,
        None => return Err(format!("{}: empty file, no header", path.display())),
    };
    let c = Columns::of(&header, path)?;
    on_header(&header)?;
    for (k, l) in lines.enumerate() {
        let l = l.map_err(|e| format!("cannot read {}: {e}", path.display()))?;
        if l.is_empty() {
            continue;
        }
        let line = Line::parse(&l, &c, path, k + 2)?;
        if line.num(c.q, path, k + 2)? > max_q {
            continue;
        }
        f(&l, &c, k + 2)?;
    }
    Ok(())
}

/// Runs the cohort FDR of `group` in `plan` with the files below `root`, writes each
/// project's cohort files and the summary, and returns the summary.
pub(crate) fn cohort_fdr(
    plan: &Plan,
    group: &str,
    root: &Path,
    fdr: f64,
) -> Result<Vec<SummaryRow>, String> {
    let g = plan
        .groups
        .iter()
        .find(|g| g.name == group)
        .ok_or_else(|| format!("the plan has no group {group}"))?;
    let projects = projects(plan, g, root)?;
    let mut keys = Keys::default();
    let mut cands: Vec<Candidate> = Vec::new();
    let mut seen_in: HashMap<u8, BTreeSet<usize>> = HashMap::new();
    for (pi, p) in projects.iter().enumerate() {
        let mut ambiguous = 0usize;
        for (decoy, suffix) in [(false, ".target.psms.txt"), (true, ".decoy.psms.txt")] {
            let path = with_suffix(&p.prefix, suffix);
            each_candidate(&path, plan.candidate_fdr, |_| Ok(()), |l, c, n| {
                let line = Line::parse(l, c, &path, n)?;
                let pep = line.num(c.pep, &path, n)?;
                let (subgroup, key, amb) = form_of(p, &line, c, &mut keys, &path)?;
                ambiguous += usize::from(amb);
                seen_in.entry(subgroup).or_default().insert(pi);
                cands.push(Candidate { subgroup, key, decoy, pep });
                Ok(())
            })?;
        }
        if ambiguous > 0 {
            log::warn!(
                target: "cohort",
                "project {}: {ambiguous} candidate PSMs carry a mass with two placements of the \
                 same modifications (e.g. a residue and an N-terminal one); each is keyed with \
                 the non-label modification on the residue",
                p.name
            );
        }
    }
    let q = peptide_q(&cands);
    drop(cands);
    let summary = summarize(&q, &seen_in, fdr);
    for s in &summary {
        if s.decoy_peptidoforms < FEW_DECOYS {
            log::warn!(
                target: "cohort",
                "class {} {}: {} decoy peptidoforms in the candidate pool (fewer than {FEW_DECOYS}); \
                 q near the cut is coarse",
                s.class,
                s.subgroup,
                s.decoy_peptidoforms
            );
        }
    }
    for p in &projects {
        for ((decoy, suffix), out) in [(false, ".target.psms.txt"), (true, ".decoy.psms.txt")]
            .into_iter()
            .zip(COHORT_PSM_SUFFIXES)
        {
            let path = with_suffix(&p.prefix, suffix);
            rewrite(p, &path, &with_suffix(&p.prefix, out), decoy, plan.candidate_fdr, &q, &mut keys)?;
        }
    }
    write_summary(&root.join(g.dir.join(format!("{}{COHORT_FDR_SUFFIX}", g.name))), &summary)?;
    for s in &summary {
        log::info!(
            target: "cohort",
            "cohort FDR {group} {} {}: {} target and {} decoy peptidoforms from {} project(s); \
             {} targets at q <= {fdr}",
            s.class,
            s.subgroup,
            s.target_peptidoforms,
            s.decoy_peptidoforms,
            s.projects,
            s.accepted_targets
        );
    }
    Ok(summary)
}

fn summarize(
    q: &HashMap<(u8, u32, bool), f64>,
    seen_in: &HashMap<u8, BTreeSet<usize>>,
    fdr: f64,
) -> Vec<SummaryRow> {
    let mut by: BTreeMap<u8, [usize; 4]> = BTreeMap::new();
    for (&(sub, _, decoy), &v) in q {
        let e = by.entry(sub).or_default();
        e[decoy as usize] += 1;
        if v <= fdr {
            e[2 + decoy as usize] += 1;
        }
    }
    by.into_iter()
        .map(|(sub, [t, d, at, ad])| {
            let s = Subgroup::of(sub);
            SummaryRow {
                class: s.class.name().to_string(),
                subgroup: if s.modified { "modified" } else { "unmodified" }.to_string(),
                projects: seen_in.get(&sub).map_or(0, BTreeSet::len),
                target_peptidoforms: t,
                decoy_peptidoforms: d,
                accepted_targets: at,
                accepted_decoys: ad,
            }
        })
        .collect()
}

/// Writes `out` (through a temporary name) from the candidate rows of `path`: every byte
/// kept but `score` (the cohort score) and `q-value` (the larger of the row's own q and its
/// peptidoform's).
fn rewrite(
    p: &Project,
    path: &Path,
    out: &Path,
    decoy: bool,
    max_q: f64,
    q: &HashMap<(u8, u32, bool), f64>,
    keys: &mut Keys,
) -> Result<(), String> {
    let tmp = with_suffix(out, ".tmp");
    let file =
        std::fs::File::create(&tmp).map_err(|e| format!("cannot write {}: {e}", tmp.display()))?;
    let err = |e: std::io::Error| format!("cannot write {}: {e}", tmp.display());
    let w = std::cell::RefCell::new(BufWriter::new(file));
    each_candidate(
        path,
        max_q,
        |h| writeln!(w.borrow_mut(), "{h}").map_err(err),
        |l, c, n| {
            let line = Line::parse(l, c, path, n)?;
            let own_q = line.num(c.q, path, n)?;
            let pep = line.num(c.pep, path, n)?;
            let score = line.num(c.score, path, n)?;
            let (sub, key, _) = form_of(p, &line, c, keys, path)?;
            let pq = q.get(&(sub, key, decoy)).copied().unwrap_or(1.0);
            let cohort_score = -pep.max(PEP_FLOOR).log10() + SCORE_TIE_WEIGHT * score;
            let (score_s, q_s) = (cohort_score.to_string(), own_q.max(pq).to_string());
            let mut fields: Vec<&str> = line.fields.clone();
            fields[c.score] = &score_s;
            fields[c.q] = &q_s;
            writeln!(w.borrow_mut(), "{}", fields.join("\t")).map_err(err)
        },
    )?;
    w.into_inner().flush().map_err(err)?;
    std::fs::rename(&tmp, out).map_err(|e| format!("cannot write {}: {e}", out.display()))
}

fn write_summary(path: &Path, rows: &[SummaryRow]) -> Result<(), String> {
    let mut s = String::from(
        "class\tsubgroup\tprojects\ttarget_peptidoforms\tdecoy_peptidoforms\taccepted_targets\taccepted_decoys\n",
    );
    for r in rows {
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.class,
            r.subgroup,
            r.projects,
            r.target_peptidoforms,
            r.decoy_peptidoforms,
            r.accepted_targets,
            r.accepted_decoys
        ));
    }
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).map_err(|e| format!("cannot create {}: {e}", d.display()))?;
    }
    std::fs::write(path, s).map_err(|e| format!("cannot write {}: {e}", path.display()))
}

#[cfg(test)]
#[path = "tests/fdr.rs"]
mod tests;
