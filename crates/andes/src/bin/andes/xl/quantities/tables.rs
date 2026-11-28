//! The cross-link quantification tables: the feature table (one row per ion of an elution
//! group and run) and the residue-pair matrix over the runs.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use output::crosslinks::features::{write_xl_features, XlFeatureRow};

use super::groups::Group;
use super::library::Library;
use super::{accepted, Row, Settings};

/// Between the residue pairs that the matches of one elution group name.
const CANDIDATE_SEPARATOR: &str = " | ";

pub(super) struct Written {
    pub(super) features: PathBuf,
    pub(super) residue_pairs: usize,
}

fn sibling(report_base: &Path, suffix: &str) -> PathBuf {
    let mut s = if report_base
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("pin"))
    {
        report_base.with_extension("").into_os_string()
    } else {
        report_base.to_path_buf().into_os_string()
    };
    s.push(suffix);
    PathBuf::from(s)
}

/// The number of elution groups of each peptide pair.
fn groups_per_pair(groups: &[Group]) -> BTreeMap<usize, usize> {
    let mut n = BTreeMap::new();
    for group in groups {
        *n.entry(group.pair).or_insert(0) += 1;
    }
    n
}

/// The precursor key of an ion of an elution group: the sites the group is reported with and
/// the charge, and the position of the group when its peptide pair has several.
fn precursor_key(lib: &Library, group: &Group, charge: u8, several: bool) -> String {
    let sites = &lib.sites[group.sites()].key;
    if several {
        format!("{sites}/{charge}#{}", group.index)
    } else {
        format!("{sites}/{charge}")
    }
}

fn feature_row(
    row: &Row,
    lib: &Library,
    groups: &[Group],
    several: bool,
    run: &str,
    settings: &Settings,
) -> XlFeatureRow {
    let group = &groups[row.group];
    let ion = &lib.ions[row.spot.ion];
    let sites = &lib.sites[group.sites()];
    let f = row.feature.as_ref();
    let [a, b] = &sites.sides;
    let candidates: Vec<&str> = group
        .support
        .iter()
        .map(|s| lib.sites[s.sites].residue_pair.as_str())
        .collect();
    XlFeatureRow {
        run: run.to_string(),
        precursor: precursor_key(lib, group, ion.charge, several),
        residue_pair: sites.residue_pair.clone(),
        protein_pair: sites.protein_pair.clone(),
        link: sites.link.to_string(),
        crosslinker: lib.pairs[group.pair].linker.clone(),
        elution_group: group.index,
        site_resolved: group.resolved,
        site_candidates: candidates.join(CANDIDATE_SEPARATOR),
        alpha_peptide: a.bare.clone(),
        alpha_peptidoform: a.peptide.clone(),
        alpha_site: u32::try_from(a.site).unwrap_or(u32::MAX),
        alpha_site_kind: a.site_kind.clone(),
        beta_peptide: b.bare.clone(),
        beta_peptidoform: b.peptide.clone(),
        beta_site: u32::try_from(b.site).unwrap_or(u32::MAX),
        beta_site_kind: b.site_kind.clone(),
        charge: u32::from(ion.charge),
        mono_mz: ion.mono_mz,
        evidence: row.spot.evidence.as_str().to_string(),
        accepted: accepted(row, settings),
        claimed_by: row.lost_to.map(|g| groups[g].index),
        quantity: f.map(|f| f.area),
        quant_q: row.q,
        feature_score: row.score.map(f64::from),
        anchor_rt_s: row.spot.rt,
        anchor_sd_s: row.spot.sd_s,
        apex_rt_s: f.map(|f| f.apex_rt),
        rt_start_s: f.map(|f| f.rt_start),
        rt_stop_s: f.map(|f| f.rt_stop),
        apex_intensity: f.map(|f| f64::from(f.apex_intensity)),
        cosine: f.map(|f| f64::from(f.cosine)),
        n_isotopes: u32::try_from(ion.envelope.len()).unwrap_or(u32::MAX),
        n_isotopes_found: f.map_or(0, |f| f.n_isotopes_found),
        scan: row.scan,
        csm_score: row.csm_score.is_finite().then_some(row.csm_score),
        n_csms: row.n_csms,
        residue_pair_q: sites.q,
    }
}

struct ResiduePair<'a> {
    protein_pair: &'a str,
    link: &'a str,
    q: f64,
    precursors: BTreeSet<(usize, usize)>,
    per_run: Vec<f64>,
}

/// The residue-pair matrix: for each residue pair and run, the sum of the accepted quantities
/// of the ions of its site-resolved elution group; an empty cell where none is accepted. A
/// residue pair that only groups with unresolved sites name has no row.
fn write_residue_pairs(
    path: &Path,
    lib: &Library,
    groups: &[Group],
    rows: &[Row],
    runs: &[&str],
    settings: &Settings,
) -> Result<usize, String> {
    let mut pairs: BTreeMap<&str, ResiduePair<'_>> = BTreeMap::new();
    for row in rows {
        let group = &groups[row.group];
        if !group.resolved {
            continue;
        }
        let sites = &lib.sites[group.sites()];
        let entry = pairs
            .entry(sites.residue_pair.as_str())
            .or_insert_with(|| ResiduePair {
                protein_pair: &sites.protein_pair,
                link: sites.link,
                q: sites.q,
                precursors: BTreeSet::new(),
                per_run: vec![0.0; runs.len()],
            });
        if let (true, Some(f)) = (accepted(row, settings), &row.feature) {
            entry.precursors.insert((row.group, row.spot.ion));
            entry.per_run[row.spot.run] += f.area;
        }
    }
    let err = |e: std::io::Error| format!("{}: {e}", path.display());
    let mut out = std::io::BufWriter::new(std::fs::File::create(path).map_err(err)?);
    write!(
        out,
        "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors"
    )
    .map_err(err)?;
    for run in runs {
        write!(out, "\t{run}").map_err(err)?;
    }
    writeln!(out).map_err(err)?;
    for (key, pair) in &pairs {
        write!(
            out,
            "{key}\t{}\t{}\t{:.6}\t{}",
            pair.protein_pair,
            pair.link,
            pair.q,
            pair.precursors.len()
        )
        .map_err(err)?;
        for v in &pair.per_run {
            if *v > 0.0 {
                write!(out, "\t{v:.1}").map_err(err)?;
            } else {
                write!(out, "\t").map_err(err)?;
            }
        }
        writeln!(out).map_err(err)?;
    }
    out.flush().map_err(err)?;
    Ok(pairs.len())
}

pub(super) fn write(
    report_base: &Path,
    lib: &Library,
    groups: &[Group],
    rows: &[Row],
    runs: &[&str],
    settings: &Settings,
) -> Result<Written, String> {
    let features = sibling(report_base, ".xl.features.parquet");
    let per_pair = groups_per_pair(groups);
    let mut table: Vec<XlFeatureRow> = rows
        .iter()
        .map(|row| {
            let several = per_pair.get(&groups[row.group].pair).copied().unwrap_or(0) > 1;
            feature_row(row, lib, groups, several, runs[row.spot.run], settings)
        })
        .collect();
    table.sort_by(|a, b| {
        (&a.precursor, &a.run, &a.evidence).cmp(&(&b.precursor, &b.run, &b.evidence))
    });
    write_xl_features(&features, &table)?;
    let residue_pairs = write_residue_pairs(
        &sibling(report_base, ".xl.residue_pairs.quant.tsv"),
        lib,
        groups,
        rows,
        runs,
        settings,
    )?;
    Ok(Written {
        features,
        residue_pairs,
    })
}

#[cfg(test)]
#[path = "tests/tables.rs"]
mod tests;
