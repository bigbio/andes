//! Cross-link FDR: the PIN of a search's CSMs, and q-values at the CSM, residue-pair and
//! protein-pair levels, split by link class. Each class's decoy estimate of its false
//! target-target fraction is `xl::fdr::ClassCounts::fdr`, or `ClassCounts::fdr_homotypic` for
//! homotypic links ([`xl::rollup::class_fdr`]); the per-linker report applies it to each
//! linker's share of the pooled CSM list.

use std::io::Write;
use std::path::Path;

use model::Spectrum;
use output::statistics::thousands;
use search::crosslinks::{Csm, PeptideHit, XlCandidates, XlPeptide, XlSpectrumResult};
use std::collections::BTreeMap;
use xl::crosslinker::Crosslinker;
use xl::crosslinker::{LinkForm, MAX_STUBS};
use xl::decoy::PairClass;
use xl::fdr::ClassCounts;
use xl::rollup::{as_items, class_fdr, split_q_values, Group, Item, LinkClass};
use xl::sites::LinkSite;

pub(crate) struct XlRun {
    pub linker: Crosslinker,
    pub table: XlCandidates,
}
use search::PreparedSearch;

const FEATURES: [&str; 46] = [
    "pair_score",
    "alpha_score",
    "beta_score",
    "score_sum",
    "score_diff",
    "pair_gap",
    "pair_gap_missing",
    "alpha_gap",
    "alpha_gap_missing",
    "beta_gap",
    "beta_gap_missing",
    "alpha_stub",
    "alpha_intact",
    "beta_stub",
    "beta_intact",
    "alpha_sites",
    "beta_sites",
    "alpha_len",
    "beta_len",
    "min_len",
    "abs_precursor_ppm",
    "alpha_abs_ppm",
    "beta_abs_ppm",
    "abs_ppm_diff",
    "isotope",
    "full_pair",
    "complement_stub_ions",
    "log_mass_pairs",
    "n_doublet_masses",
    "alpha_doublet_tic",
    "beta_doublet_tic",
    "doublet_tic_product",
    "alpha_doublet_iso",
    "beta_doublet_iso",
    "alpha_doublet_charges",
    "beta_doublet_charges",
    "charge3",
    "charge4",
    "charge5",
    "charge6plus",
    "alpha_no_stubs",
    "beta_no_stubs",
    "min_no_stubs",
    "alpha_decoupled",
    "beta_decoupled",
    "min_decoupled",
];

/// The PIN features that compare a CSM with the next-best candidate of its spectrum. With
/// them a rescorer separates target-decoy from false target-target inter-links, so the
/// inter-link model leaves them out.
pub(crate) const GAP_FEATURES: [&str; 6] = [
    "pair_gap",
    "pair_gap_missing",
    "alpha_gap",
    "alpha_gap_missing",
    "beta_gap",
    "beta_gap_missing",
];

/// The PIN `SpecId` of a spectrum's crosslink row; the CSM table repeats it in `spec_id`, so a
/// rescored PIN joins back to the table by it.
pub(crate) fn spec_id(r: &XlSpectrumResult) -> String {
    format!("xl{}", r.spec_idx)
}

fn best_stub(h: &PeptideHit) -> f64 {
    h.form_scores[..MAX_STUBS]
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(f32::NEG_INFINITY, f32::max)
        .max(-1000.0) as f64
}

fn features(r: &XlSpectrumResult, c: &Csm, table: &XlCandidates) -> Vec<f64> {
    let pa = &table.peptides()[c.alpha.pep as usize];
    let pb = &table.peptides()[c.beta.pep as usize];
    let la = pa.peptide.length() as f64;
    let lb = pb.peptide.length() as f64;
    let gap = |g: Option<f32>| (g.map_or(0.0, |v| v as f64), u8::from(g.is_none()) as f64);
    let (pg, pgm) = gap(c.second_pair_score.map(|s| c.pair_score - s));
    let (ag, agm) = gap(c.alpha.gap_next);
    let (bg, bgm) = gap(c.beta.gap_next);
    let tic = r.doublets.tic.max(1.0);
    let dbl = |d: &Option<xl::doublet::DoubletMass>| match d {
        Some(d) => (
            d.intensity / tic,
            d.isotope_confirmed as u8 as f64,
            d.n_charges as f64,
        ),
        None => (0.0, 0.0, 0.0),
    };
    let (ad, ai, ac) = dbl(&c.alpha_doublet);
    let (bd, bi, bc) = dbl(&c.beta_doublet);
    let z = r.charge;
    let rs = &c.rescores;
    vec![
        c.pair_score as f64,
        c.alpha.score as f64,
        c.beta.score as f64,
        (c.alpha.score + c.beta.score) as f64,
        (c.alpha.score - c.beta.score) as f64,
        pg,
        pgm,
        ag,
        agm,
        bg,
        bgm,
        best_stub(&c.alpha),
        c.alpha.form_scores[LinkForm::Intact.index()].max(-1000.0) as f64,
        best_stub(&c.beta),
        c.beta.form_scores[LinkForm::Intact.index()].max(-1000.0) as f64,
        c.alpha.n_sites as f64,
        c.beta.n_sites as f64,
        la,
        lb,
        la.min(lb),
        c.precursor_err_ppm.abs(),
        c.alpha.mass_err_ppm.abs(),
        c.beta.mass_err_ppm.abs(),
        (c.alpha.mass_err_ppm - c.beta.mass_err_ppm).abs(),
        c.iso as f64,
        u8::from(c.kind == search::crosslinks::PairKind::Full) as f64,
        c.b_stub_ions as f64,
        (c.n_mass_pairs as f64).ln_1p(),
        r.doublets.masses.len() as f64,
        ad,
        bd,
        ad * bd,
        ai,
        bi,
        ac,
        bc,
        u8::from(z == 3) as f64,
        u8::from(z == 4) as f64,
        u8::from(z == 5) as f64,
        u8::from(z >= 6) as f64,
        rs.alpha_no_stubs as f64,
        rs.beta_no_stubs as f64,
        rs.alpha_no_stubs.min(rs.beta_no_stubs) as f64,
        rs.alpha_decoupled as f64,
        rs.beta_decoupled as f64,
        rs.alpha_decoupled.min(rs.beta_decoupled) as f64,
    ]
}

/// The accessions a match of `p` linked as `h` names among `occurrences` (`accessions_of`).
fn accessions<'a>(
    h: &PeptideHit,
    p: &XlPeptide,
    prepared: &'a PreparedSearch,
) -> Vec<(u32, &'a str)> {
    site_accessions(
        p,
        &h.site,
        |pi| {
            prepared
                .idx
                .db
                .proteins
                .get(pi as usize)
                .map(|pr| pr.accession.as_str())
        },
        |acc| prepared.idx.is_decoy_accession(acc),
    )
}

/// The `(start, accession)` that a match of `p` linked at `site` names in the PIN `Proteins`
/// column and the residue-pair and protein-pair keys: the occurrences that can carry the link
/// (`XlPeptide::occurrences_at`), of the site's own kind ([`accessions_of`]). `accession` maps
/// a protein index to its accession.
fn site_accessions<'a>(
    p: &XlPeptide,
    site: &LinkSite,
    accession: impl Fn(u32) -> Option<&'a str>,
    is_decoy_accession: impl Fn(&str) -> bool,
) -> Vec<(u32, &'a str)> {
    accessions_of(
        p.occurrences_at(site)
            .iter()
            .filter_map(|&(pi, start)| Some((start, accession(pi)?))),
        p.is_decoy_at(site),
        is_decoy_accession,
    )
}

/// The `(start, accession)` of `occurrences` that a match of the peptide names: the target
/// proteins for a target hypothesis, the decoy proteins for a decoy one (`decoy`). When none is
/// of that kind (a target hypothesis held only by decoy proteins, from the I/L twin of a target:
/// `XlPeptide::is_decoy_at`), it names them all, so no side of a pair key is empty.
fn accessions_of<'a>(
    occurrences: impl Iterator<Item = (u32, &'a str)>,
    decoy: bool,
    is_decoy_accession: impl Fn(&str) -> bool,
) -> Vec<(u32, &'a str)> {
    let all: Vec<(u32, &str)> = occurrences.collect();
    let named: Vec<(u32, &str)> = all
        .iter()
        .copied()
        .filter(|&(_, acc)| is_decoy_accession(acc) == decoy)
        .collect();
    if named.is_empty() {
        all
    } else {
        named
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn write_xl_pin(
    path: &Path,
    spectra: &[Spectrum],
    results: &[XlSpectrumResult],
    runs: &[XlRun],
    prepared: &PreparedSearch,
    run_of: &dyn Fn(usize) -> String,
    ms2: Option<&[Option<crate::xl::ms2::Ms2Row>]>,
) -> std::io::Result<usize> {
    let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
    let mut head: Vec<&str> = vec![
        "SpecId", "Label", "ScanNr", "ExpMass", "CalcMass", "FileName",
    ];
    head.extend(FEATURES);
    head.extend(crate::xl::fragments::FEATURES);
    if ms2.is_some() {
        head.extend(crate::xl::ms2::FEATURES);
    }
    head.extend(["Peptide", "Proteins"]);
    writeln!(w, "{}", head.join("\t"))?;
    let mut n = 0;
    for (ri, r) in results.iter().enumerate() {
        let Some(c) = &r.csm else { continue };
        let spec = &spectra[r.spec_idx];
        let run = &runs[r.linker];
        let table = &run.table;
        let pa = &table.peptides()[c.alpha.pep as usize];
        let pb = &table.peptides()[c.beta.pep as usize];
        let label = if c.class == PairClass::TT { 1 } else { -1 };
        let calc = pa.peptide.mass() + pb.peptide.mass() + run.linker.intact;
        let f = features(r, c, table);
        debug_assert_eq!(f.len(), FEATURES.len());
        let bare = |p: &XlPeptide| String::from_utf8_lossy(&p.bare()).into_owned();
        let mut row: Vec<String> = vec![
            spec_id(r),
            label.to_string(),
            spec.scan.unwrap_or(r.spec_idx as i32).to_string(),
            format!("{:.5}", r.precursor_mass),
            format!("{calc:.5}"),
            run_of(r.spec_idx),
        ];
        row.extend(f.iter().map(|v| format!("{v:.5}")));
        row.extend(
            crate::xl::fragments::row(&c.frag)
                .iter()
                .map(|v| format!("{v:.5}")),
        );
        if let Some(rows) = ms2 {
            let m = rows
                .get(ri)
                .copied()
                .flatten()
                .unwrap_or(crate::xl::ms2::MISSING);
            row.extend(m.iter().map(|v| format!("{v:.5}")));
        }
        row.push(format!(
            "-.{}{}-{}{}.-",
            bare(pa),
            c.alpha.site.pos + 1,
            bare(pb),
            c.beta.site.pos + 1
        ));
        let prots: Vec<&str> = accessions(&c.alpha, pa, prepared)
            .into_iter()
            .chain(accessions(&c.beta, pb, prepared))
            .map(|(_, a)| a)
            .collect();
        row.push(prots.join("\t"));
        writeln!(w, "{}", row.join("\t"))?;
        n += 1;
    }
    w.flush()?;
    Ok(n)
}

fn rp_side(h: &PeptideHit, table: &XlCandidates, prepared: &PreparedSearch) -> String {
    let p = &table.peptides()[h.pep as usize];
    let mut v: Vec<String> = accessions(h, p, prepared)
        .into_iter()
        .map(|(start, acc)| format!("{acc}:{}", start as usize + h.site.pos + 1))
        .collect();
    v.sort();
    v.dedup();
    v.join(";")
}

fn ppi_side(h: &PeptideHit, table: &XlCandidates, prepared: &PreparedSearch) -> String {
    let p = &table.peptides()[h.pep as usize];
    let mut v: Vec<&str> = accessions(h, p, prepared)
        .into_iter()
        .map(|(_, a)| a)
        .collect();
    v.sort_unstable();
    v.dedup();
    v.join(";")
}

fn pair_key(a: String, b: String) -> String {
    if a <= b {
        format!("{a} -- {b}")
    } else {
        format!("{b} -- {a}")
    }
}

/// The residue-pair and protein-pair keys of a CSM: each side's accessions with the linked
/// residue's position (`P12345:120`), or the accessions alone, the two sides in sorted order.
pub(crate) fn pair_keys(
    c: &Csm,
    table: &XlCandidates,
    prepared: &PreparedSearch,
) -> (String, String) {
    (
        pair_key(
            rp_side(&c.alpha, table, prepared),
            rp_side(&c.beta, table, prepared),
        ),
        pair_key(
            ppi_side(&c.alpha, table, prepared),
            ppi_side(&c.beta, table, prepared),
        ),
    )
}

pub(crate) struct Levels {
    pub csm_items: Vec<Item>,
    pub csm_rows: Vec<usize>,
    pub csm_q: Vec<Option<f64>>,
    pub rp: Vec<Group>,
    /// The number of each residue pair's CSMs that have a CSM q-value; a pair needs two for
    /// `rp_q2`, while `Group::n_csms` counts every CSM.
    pub rp_n_q: Vec<usize>,
    pub rp_q: Vec<Option<f64>>,
    pub rp_q2: Vec<Option<f64>>,
    pub ppi: Vec<Group>,
    pub ppi_q: Vec<Option<f64>>,
}

/// The levels of a search's CSMs: `score` and `link` are each result row's score and link
/// class (`InterAmbiguous` once rescoring has split it off).
pub(crate) fn roll_up(
    results: &[XlSpectrumResult],
    score: &[Option<f64>],
    link: &[LinkClass],
    runs: &[XlRun],
    prepared: &PreparedSearch,
) -> Levels {
    let mut csm_items = Vec::new();
    let mut csm_rows = Vec::new();
    let mut ppi_of_csm = Vec::new();
    for (i, ((r, s), link)) in results.iter().zip(score).zip(link).enumerate() {
        let (Some(c), Some(s)) = (&r.csm, s) else {
            continue;
        };
        let (rp_key, ppi_key) = pair_keys(c, &runs[r.linker].table, prepared);
        csm_items.push(Item {
            key: rp_key,
            score: *s,
            class: c.class,
            link: *link,
            n_csms: 1,
        });
        ppi_of_csm.push(ppi_key);
        csm_rows.push(i);
    }
    levels_of(csm_items, ppi_of_csm, csm_rows)
}

/// The CSM, residue-pair and protein-pair levels with their q-values, from scored CSMs:
/// `csm_items` keyed by residue pair, `ppi_of_csm` the protein-pair key of each, and
/// `csm_rows` each CSM's row in the caller's own table. An `InterAmbiguous` CSM, or a residue
/// pair it leads, gets no q-value and so is never accepted: its errors are near-copies of the
/// true partner, which no decoy resembles (`xl::ambiguity`), so no decoy count estimates them.
/// It ranks last when a residue pair takes its best member, so a pair that also holds an
/// inter-link is led by that one. A CSM without a score (`-inf`, a row a rescoring model left
/// unscored) is treated the same way: it gets no q-value and is not counted in its class, so
/// it cannot move the q-values of the scored CSMs. Neither kind counts towards the two CSMs a
/// residue pair needs for its two-CSM q-value (`rp_q2`).
pub(crate) fn levels_of(
    csm_items: Vec<Item>,
    ppi_of_csm: Vec<String>,
    csm_rows: Vec<usize>,
) -> Levels {
    let csm_groups: Vec<Group> = csm_items
        .iter()
        .enumerate()
        .map(|(i, it)| Group {
            key: it.key.clone(),
            score: it.score,
            class: it.class,
            link: it.link,
            n_members: 1,
            n_csms: 1,
            best: i,
        })
        .collect();
    let has_q = |g: &Group| g.link != LinkClass::InterAmbiguous && g.score.is_finite();
    let csm_q = split_q_values(&csm_groups, has_q);
    let rp = group_by_q(&csm_items, &csm_q);
    let mut n_q: BTreeMap<&str, usize> = BTreeMap::new();
    for (it, q) in csm_items.iter().zip(&csm_q) {
        *n_q.entry(it.key.as_str()).or_default() += usize::from(q.is_some());
    }
    let n_q_of = |g: &Group| n_q.get(g.key.as_str()).copied().unwrap_or(0);
    let rp_n_q: Vec<usize> = rp.iter().map(n_q_of).collect();
    let rp_q = split_q_values(&rp, has_q);
    let rp_q2 = split_q_values(&rp, |g| has_q(g) && n_q_of(g) >= 2);
    let rp_items = as_items(&rp, |g| ppi_of_csm[g.best].clone());
    let ppi = group_by_q(&rp_items, &rp_q);
    let ppi_q = split_q_values(&ppi, |g| g.link == LinkClass::Inter && g.score.is_finite());
    Levels {
        csm_items,
        csm_rows,
        csm_q,
        rp,
        rp_n_q,
        rp_q,
        rp_q2,
        ppi,
        ppi_q,
    }
}

/// Group `items` by key, as `xl::rollup::group_by`, but take each group's best member, and
/// with it the group's score and link class, by the members' own class-wise q-values `q`
/// (lowest first, a higher score breaking a tie). One residue pair or protein pair can hold
/// members of more than one link class (an intra-link and the homotypic link of the same two
/// sites, an inter-link and a near-copy one), and with `--rescore` each class is on its own
/// model's scale or keeps the pair score, so raw scores cannot be compared across them.
fn group_by_q(items: &[Item], q: &[Option<f64>]) -> Vec<Group> {
    let rank = |i: usize| q.get(i).copied().flatten().unwrap_or(f64::INFINITY);
    let mut groups: BTreeMap<&str, Group> = BTreeMap::new();
    for (i, it) in items.iter().enumerate() {
        let g = groups.entry(it.key.as_str()).or_insert_with(|| Group {
            key: it.key.clone(),
            score: it.score,
            class: it.class,
            link: it.link,
            n_members: 0,
            n_csms: 0,
            best: i,
        });
        g.n_members += 1;
        g.n_csms += it.n_csms;
        let (r, best) = (rank(i), rank(g.best));
        if r < best || (r == best && it.score > g.score) {
            g.score = it.score;
            g.class = it.class;
            g.link = it.link;
            g.best = i;
        }
    }
    groups.into_values().collect()
}

/// The cuts of the level and per-linker reports: every CSM, then the q-value cuts.
const REPORT_CUTS: [(&str, f64); 3] = [("all", f64::INFINITY), ("q<=5%", 0.05), ("q<=1%", 0.01)];

fn counts_line(classes: impl Iterator<Item = (PairClass, LinkClass, Option<f64>)>) -> String {
    let rows: Vec<(PairClass, LinkClass, Option<f64>)> = classes.collect();
    let mut parts = Vec::new();
    for link in LinkClass::ALL {
        if !rows.iter().any(|r| r.1 == link) {
            continue;
        }
        let label = link.name();
        for (cut_label, cut) in REPORT_CUTS {
            let mut c = ClassCounts::default();
            for (class, l, q) in &rows {
                if *l == link && (cut.is_infinite() || q.is_some_and(|v| v <= cut)) {
                    c.add(*class);
                }
            }
            parts.push(format!(
                "{label} {cut_label}: TT {} TD {} DD {}",
                c.tt, c.td, c.dd
            ));
        }
    }
    parts.join("; ")
}

/// The target-decoy counts of each level, one line per level, as the log shows them.
pub(crate) fn levels_lines(l: &Levels) -> Vec<String> {
    vec![
        format!(
            "CSM: {}",
            counts_line(
                l.csm_items
                    .iter()
                    .zip(&l.csm_q)
                    .map(|(it, q)| (it.class, it.link, *q))
            )
        ),
        format!(
            "residue pair: {}",
            counts_line(l.rp.iter().zip(&l.rp_q).map(|(g, q)| (g.class, g.link, *q)))
        ),
        format!(
            "residue pair (>=2 CSMs with a q-value): {}",
            counts_line(
                l.rp.iter()
                    .zip(l.rp_q2.iter().zip(&l.rp_n_q))
                    .filter(|(_, (_, n))| **n >= 2)
                    .map(|(g, (q, _))| (g.class, g.link, *q))
            )
        ),
        format!(
            "protein pair (inter only): {}",
            counts_line(
                l.ppi
                    .iter()
                    .zip(&l.ppi_q)
                    .filter(|(g, _)| g.link == LinkClass::Inter)
                    .map(|(g, q)| (g.class, g.link, *q))
            )
        ),
    ]
}

pub(crate) fn report_levels(l: &Levels) {
    for line in levels_lines(l) {
        log::info!(target: "xl", "{line}");
    }
}

/// A CSM's pair class, link class and q-value.
type ClassRow = (PairClass, LinkClass, Option<f64>);

/// One line per linker, by name: each link class's share of the pooled CSM list at the q-value
/// cuts of `REPORT_CUTS`, with that share's own decoy estimate ([`class_fdr`]) when it holds a
/// target-target CSM. `rows` are each CSM's (linker, pair class, link class, pooled q-value).
/// The q-values stay pooled over the linkers; the lines show how the error of the pooled list
/// falls on each one. Classes that get no q-value (`InterAmbiguous`) are left out.
pub(crate) fn linker_lines<'a>(
    rows: impl Iterator<Item = (&'a str, PairClass, LinkClass, Option<f64>)>,
) -> Vec<String> {
    let mut by_linker: BTreeMap<&str, Vec<ClassRow>> = BTreeMap::new();
    for (linker, class, link, q) in rows {
        by_linker.entry(linker).or_default().push((class, link, q));
    }
    let mut lines = Vec::new();
    for (linker, rows) in by_linker {
        let mut parts = Vec::new();
        for link in LinkClass::ALL {
            if link == LinkClass::InterAmbiguous || !rows.iter().any(|r| r.1 == link) {
                continue;
            }
            for (cut_label, cut) in REPORT_CUTS.into_iter().filter(|(_, c)| c.is_finite()) {
                let mut c = ClassCounts::default();
                for (class, l, q) in &rows {
                    if *l == link && q.is_some_and(|v| v <= cut) {
                        c.add(*class);
                    }
                }
                parts.push(linker_part(link, cut_label, &c));
            }
        }
        if !parts.is_empty() {
            lines.push(format!("CSM {linker}: {}", parts.join("; ")));
        }
    }
    lines
}

fn linker_part(link: LinkClass, cut_label: &str, c: &ClassCounts) -> String {
    let counts = format!(
        "{} {cut_label}: TT {} TD {} DD {}",
        link.name(),
        thousands(c.tt),
        thousands(c.td),
        thousands(c.dd)
    );
    if c.tt == 0 {
        return counts;
    }
    let fdr = class_fdr(link, c);
    let false_tt = (fdr * c.tt as f64).round() as usize;
    format!(
        "{counts} (est. FDR {:.1}%, {} of {})",
        fdr * 100.0,
        thousands(false_tt),
        thousands(c.tt)
    )
}

/// The `Cross-link FDR` section of `<stem>.statistics.log`: the level lines, then the
/// per-linker lines of a search with more than one linker.
pub(crate) fn fdr_section(l: &Levels, linker_lines: &[String]) -> String {
    let mut s = String::from("──────── Cross-link FDR ────────\n");
    for line in levels_lines(l).iter().chain(linker_lines) {
        s.push_str(&format!("  {line}\n"));
    }
    if !linker_lines.is_empty() {
        s.push_str(&format!(
            "  per-linker estimate: (max(TD - DD, DD) + 1) / TT, homotypic (TD + DD + 1) / TT, \
             the false count at least {}; q-values are pooled over the linkers\n",
            xl::fdr::MIN_FALSE
        ));
    }
    s
}

/// Write [`fdr_section`] to `path` and log where it went; a failed write is a warning, as the
/// statistics of a search are.
pub(crate) fn write_fdr_statistics(path: &Path, l: &Levels, linker_lines: &[String]) {
    let text = fdr_section(l, linker_lines);
    match output::write_atomic(path, |tmp| std::fs::write(tmp, text.as_bytes())) {
        Ok(()) => log::info!(target: "output", "Wrote statistics: {}", path.display()),
        Err(e) => log::warn!(target: "output", "could not write {}: {e}", path.display()),
    }
}

fn fmt_q(q: Option<f64>) -> String {
    q.map_or("NA".to_string(), |v| format!("{v:.5}"))
}

/// Write the residue-pair and protein-pair tables; `title_of` names the spectrum of the CSM
/// at a `csm_rows` value.
pub(crate) fn write_levels(
    rp_path: &Path,
    ppi_path: &Path,
    l: &Levels,
    title_of: &dyn Fn(usize) -> String,
) -> std::io::Result<()> {
    output::write_atomic(rp_path, |tmp| {
        let mut w = std::io::BufWriter::new(std::fs::File::create(tmp)?);
        writeln!(
            w,
            "residue_pair\tclass\tlink\tscore\tq_value\tq_value_min2\tn_csms\tbest_spectrum"
        )?;
        for (g, (q, q2)) in l.rp.iter().zip(l.rp_q.iter().zip(&l.rp_q2)) {
            writeln!(
                w,
                "{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}",
                g.key,
                g.class.name(),
                g.link.name(),
                g.score,
                fmt_q(*q),
                fmt_q(*q2),
                g.n_csms,
                title_of(l.csm_rows[g.best])
            )?;
        }
        w.flush()
    })
    .map_err(|e| in_file(rp_path, e))?;
    output::write_atomic(ppi_path, |tmp| {
        let mut w = std::io::BufWriter::new(std::fs::File::create(tmp)?);
        writeln!(
            w,
            "protein_pair\tclass\tlink\tscore\tq_value\tn_residue_pairs\tn_csms\tbest_spectrum"
        )?;
        for (g, q) in l.ppi.iter().zip(&l.ppi_q) {
            writeln!(
                w,
                "{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}",
                g.key,
                g.class.name(),
                g.link.name(),
                g.score,
                fmt_q(*q),
                g.n_members,
                g.n_csms,
                title_of(l.csm_rows[l.rp[g.best].best])
            )?;
        }
        w.flush()
    })
    .map_err(|e| in_file(ppi_path, e))
}

fn in_file(path: &Path, e: std::io::Error) -> std::io::Error {
    std::io::Error::new(e.kind(), format!("cannot write {}: {e}", path.display()))
}

#[cfg(test)]
#[path = "fdr/tests/fdr.rs"]
mod tests;
