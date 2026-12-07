//! The cross-link quantification tables: the feature table (one row per ion of an elution
//! group and run), the residue-pair table (one row per residue pair and run) and the same
//! quantities as a matrix over the runs.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use output::crosslinks::features::{write_xl_features, XlFeatureRow};
use output::crosslinks::residue_pairs::{write_xl_residue_pair_quant, XlResiduePairQuantRow};

use xl::rollup::LinkClass;

use super::groups::Group;
use super::library::Library;
use super::{accepted, Evidence, Row, Settings};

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

/// The key of an elution group, unique in the feature table: the sites the group is reported
/// with, and the position of the group when its peptide pair has several. The precursor keys
/// of its ions are this key with their charge.
fn elution_group_key(lib: &Library, group: &Group, several: bool) -> String {
    let sites = &lib.sites[group.sites()].key;
    if several {
        format!("{sites}#{}", group.index)
    } else {
        sites.clone()
    }
}

/// Whether the quantities of an elution group count toward its protein pair: the sites the
/// group stands for (its first, when it is site-resolved; else every site its matches name)
/// all link the same two proteins, and that protein pair's q-value is at or below `xl_fdr`.
/// A group whose candidate sites name different protein pairs counts toward none of them.
fn counts_toward_protein_pair(lib: &Library, group: &Group, xl_fdr: f64) -> bool {
    let reported = &lib.sites[group.sites()];
    let named = if group.resolved {
        &group.support[..1]
    } else {
        &group.support[..]
    };
    named.iter().all(|s| {
        let sites = &lib.sites[s.sites];
        sites.link == LinkClass::Inter.name() && sites.protein_pair == reported.protein_pair
    }) && reported.protein_pair_q.is_some_and(|q| q <= xl_fdr)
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
        apex_to_limit: row.apex_to_limit,
        apex_to_threshold: row.apex_to_threshold,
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
        elution_group_key: elution_group_key(lib, group, several),
        protein_pair_q: sites.protein_pair_q,
        protein_pair_member: counts_toward_protein_pair(lib, group, settings.xl_fdr),
        channel: None,
        label: None,
        channel_status: None,
        channel_q: None,
        quantity_se: None,
        log2_ratio: None,
        log2_ratio_se: None,
    }
}

/// The quantity of a residue pair in one run and the values behind it.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
struct Cell {
    quantity: f64,
    identified: u32,
    transferred: u32,
}

struct ResiduePair<'a> {
    protein_pair: &'a str,
    link: &'a str,
    q: f64,
    precursors: BTreeSet<(usize, usize)>,
    per_run: Vec<Cell>,
}

/// For each residue pair and run, the sum of the accepted quantities of the ions of its
/// site-resolved elution group. A residue pair that only groups with unresolved sites name
/// is not among them.
fn residue_pairs<'a>(
    lib: &'a Library,
    groups: &[Group],
    rows: &[Row],
    n_runs: usize,
    settings: &Settings,
) -> BTreeMap<&'a str, ResiduePair<'a>> {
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
                per_run: vec![Cell::default(); n_runs],
            });
        if let (true, Some(f)) = (accepted(row, settings), &row.feature) {
            entry.precursors.insert((row.group, row.spot.ion));
            let cell = &mut entry.per_run[row.spot.run];
            cell.quantity += f.area;
            match row.spot.evidence {
                Evidence::Identified => cell.identified += 1,
                Evidence::Transferred => cell.transferred += 1,
            }
        }
    }
    pairs
}

/// The residue-pair table: one row per residue pair and run, a null quantity where the run
/// has no accepted value.
fn residue_pair_rows(
    pairs: &BTreeMap<&str, ResiduePair<'_>>,
    runs: &[&str],
) -> Vec<XlResiduePairQuantRow> {
    pairs
        .iter()
        .flat_map(|(key, pair)| {
            pair.per_run
                .iter()
                .zip(runs)
                .map(move |(cell, run)| XlResiduePairQuantRow {
                    residue_pair: (*key).to_string(),
                    protein_pair: pair.protein_pair.to_string(),
                    link: pair.link.to_string(),
                    run: (*run).to_string(),
                    label: None,
                    quantity: (cell.quantity > 0.0).then_some(cell.quantity),
                    n_values: cell.identified + cell.transferred,
                    n_identified: cell.identified,
                    n_transferred: cell.transferred,
                    residue_pair_q: pair.q,
                })
        })
        .collect()
}

/// The residue-pair matrix: the quantities of the residue-pair table with one column per run
/// and an empty cell where a run has none. It is written beside `path` and renamed into place,
/// so a run that stops leaves the previous matrix whole.
fn write_matrix(
    path: &Path,
    pairs: &BTreeMap<&str, ResiduePair<'_>>,
    runs: &[&str],
) -> Result<(), String> {
    output::write_atomic(path, |tmp| {
        let mut out = std::io::BufWriter::new(std::fs::File::create(tmp)?);
        write!(
            out,
            "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors"
        )?;
        for run in runs {
            write!(out, "\t{run}")?;
        }
        writeln!(out)?;
        for (key, pair) in pairs {
            write!(
                out,
                "{key}\t{}\t{}\t{:.6}\t{}",
                pair.protein_pair,
                pair.link,
                pair.q,
                pair.precursors.len()
            )?;
            for cell in &pair.per_run {
                if cell.quantity > 0.0 {
                    write!(out, "\t{:.1}", cell.quantity)?;
                } else {
                    write!(out, "\t")?;
                }
            }
            writeln!(out)?;
        }
        out.flush()
    })
    .map_err(|e| format!("{}: {e}", path.display()))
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
        (&a.precursor, &a.run, a.channel, &a.evidence).cmp(&(
            &b.precursor,
            &b.run,
            b.channel,
            &b.evidence,
        ))
    });
    write_xl_features(&features, &table, &[])?;
    let pairs = residue_pairs(lib, groups, rows, runs.len(), settings);
    write_xl_residue_pair_quant(
        &sibling(report_base, ".xl.residue_pairs.quant.parquet"),
        &residue_pair_rows(&pairs, runs),
    )?;
    write_matrix(
        &sibling(report_base, ".xl.residue_pairs.quant.tsv"),
        &pairs,
        runs,
    )?;
    Ok(Written {
        features,
        residue_pairs: pairs.len(),
    })
}

#[cfg(test)]
#[path = "tests/tables.rs"]
mod tests;
