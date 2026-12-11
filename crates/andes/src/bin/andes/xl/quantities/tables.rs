//! The cross-link quantification tables: the feature table (one row per ion of an elution
//! group, run and channel), the residue-pair table (one row per residue pair, run and channel)
//! and the same quantities as a matrix over the runs and channels.
//!
//! Label-free, each ion of a group and run is one row of channel null. With a labelled reagent
//! family each is one row per channel, valued from the joint fit of its channels
//! (`labelled::channel_values`), and the feature table carries the channels, the channel shifts
//! of each run and the enrichment as metadata.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use output::crosslinks::features::{write_xl_features, XlFeatureRow};
use output::crosslinks::residue_pairs::{write_xl_residue_pair_quant, XlResiduePairQuantRow};

use xl::rollup::LinkClass;

use super::groups::Group;
use super::labelled::{channel_values, ChannelValue, RowFit, ShiftLevel};
use super::library::Library;
use super::measure::Matched;
use super::{accepted, Evidence, Row, Settings};

/// Between the residue pairs that the matches of one elution group name.
const CANDIDATE_SEPARATOR: &str = " | ";
/// Feature-table metadata with a labelled reagent family: the label of each channel.
const CHANNELS_KEY: &str = "andes.xl_features.channels";
/// Feature-table metadata: the RT shift of each channel in each run.
const CHANNEL_SHIFTS_KEY: &str = "andes.xl_features.channel_shifts";
/// Feature-table metadata: the 2H and the 13C/15N enrichment the channel envelopes assume.
const ENRICHMENT_KEY: &str = "andes.xl_features.enrichment";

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
/// of its ions are this key with their charge. Groups are formed among runs on one time
/// scale, so the groups of a peptide pair in runs that are not aligned together always have
/// different keys.
fn elution_group_key(lib: &Library, group: &Group, several: bool) -> String {
    let sites = &lib.sites[group.sites()].key;
    if several {
        format!("{sites}#{}", group.index)
    } else {
        sites.clone()
    }
}

/// Whether the sites an elution group stands for (its first, when it is site-resolved; else
/// every site its matches name) are all inter-protein links of the same two proteins. A group
/// whose candidate sites name different protein pairs, or an intra-protein link, does not
/// name one protein pair. The q-value of the protein pair does not enter.
fn names_one_protein_pair(lib: &Library, group: &Group) -> bool {
    let reported = &lib.sites[group.sites()];
    let named = if group.resolved {
        &group.support[..1]
    } else {
        &group.support[..]
    };
    named.iter().all(|s| {
        let sites = &lib.sites[s.sites];
        sites.link == LinkClass::Inter.name() && sites.protein_pair == reported.protein_pair
    })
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
        protein_pair_unambiguous: names_one_protein_pair(lib, group),
        channel: None,
        label: None,
        channel_status: None,
        channel_q: None,
        quantity_se: None,
        log2_ratio: None,
        log2_ratio_se: None,
        rt_shift_s: None,
        rt_shift_level: None,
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

/// One value of a row toward its residue pair: the row, its channel (`None` label-free), its
/// quantity and whether it is accepted.
#[derive(Debug, Clone, Copy)]
struct Value<'r> {
    row: &'r Row,
    channel: Option<usize>,
    quantity: Option<f64>,
    accepted: bool,
}

/// The values of `rows` toward their residue pairs: label-free one per row with the area of its
/// feature, else one per row and channel from `values` (by row).
fn values_of<'r>(
    rows: &'r [Row],
    values: Option<&[Vec<ChannelValue>]>,
    settings: &Settings,
) -> Vec<Value<'r>> {
    match values {
        None => rows
            .iter()
            .map(|row| Value {
                row,
                channel: None,
                quantity: row.feature.as_ref().map(|f| f.area),
                accepted: accepted(row, settings),
            })
            .collect(),
        Some(values) => rows
            .iter()
            .zip(values)
            .flat_map(|(row, channels)| {
                channels.iter().enumerate().map(move |(c, v)| Value {
                    row,
                    channel: Some(c),
                    quantity: v.quantity,
                    accepted: v.accepted,
                })
            })
            .collect(),
    }
}

/// For each residue pair, run and channel (`n_ch` of them, one label-free), the sum of the
/// accepted quantities of the ions of its site-resolved elution group, in cells indexed
/// `run * n_ch + channel`. A residue pair that only groups with unresolved sites name is not
/// among them.
fn residue_pairs<'a>(
    lib: &'a Library,
    groups: &[Group],
    values: &[Value<'_>],
    n_runs: usize,
    n_ch: usize,
) -> BTreeMap<&'a str, ResiduePair<'a>> {
    let mut pairs: BTreeMap<&str, ResiduePair<'_>> = BTreeMap::new();
    for value in values {
        let row = value.row;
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
                per_run: vec![Cell::default(); n_runs * n_ch],
            });
        let index = row.spot.run * n_ch + value.channel.unwrap_or(0);
        if let (true, Some(quantity), Some(cell)) =
            (value.accepted, value.quantity, entry.per_run.get_mut(index))
        {
            entry.precursors.insert((row.group, row.spot.ion));
            cell.quantity += quantity;
            match row.spot.evidence {
                Evidence::Identified => cell.identified += 1,
                Evidence::Transferred => cell.transferred += 1,
            }
        }
    }
    pairs
}

/// The columns of the residue-pair table and matrix, run-major: each run, and with `labels`
/// each of its channels, as (run, label).
fn columns<'a>(runs: &[&'a str], labels: &'a [String]) -> Vec<(&'a str, Option<&'a str>)> {
    if labels.is_empty() {
        return runs.iter().map(|&run| (run, None)).collect();
    }
    runs.iter()
        .flat_map(|&run| labels.iter().map(move |l| (run, Some(l.as_str()))))
        .collect()
}

/// The residue-pair table: one row per residue pair, run and label (`columns`), a null
/// quantity where it has no accepted value.
fn residue_pair_rows(
    pairs: &BTreeMap<&str, ResiduePair<'_>>,
    columns: &[(&str, Option<&str>)],
) -> Vec<XlResiduePairQuantRow> {
    pairs
        .iter()
        .flat_map(|(key, pair)| {
            pair.per_run
                .iter()
                .zip(columns)
                .map(move |(cell, (run, label))| XlResiduePairQuantRow {
                    residue_pair: (*key).to_string(),
                    protein_pair: pair.protein_pair.to_string(),
                    link: pair.link.to_string(),
                    run: (*run).to_string(),
                    label: label.map(str::to_string),
                    quantity: (cell.quantity > 0.0).then_some(cell.quantity),
                    n_values: cell.identified + cell.transferred,
                    n_identified: cell.identified,
                    n_transferred: cell.transferred,
                    residue_pair_q: pair.q,
                })
        })
        .collect()
}

/// The residue-pair matrix: the quantities of the residue-pair table with one column per run,
/// or per run and label (`{run}:{label}`, run-major), and an empty cell where it has none. It
/// is written beside `path` and renamed into place, so a run that stops leaves the previous
/// matrix whole.
fn write_matrix(
    path: &Path,
    pairs: &BTreeMap<&str, ResiduePair<'_>>,
    columns: &[(&str, Option<&str>)],
) -> Result<(), String> {
    output::write_atomic(path, |tmp| {
        let mut out = std::io::BufWriter::new(std::fs::File::create(tmp)?);
        write!(
            out,
            "residue_pair\tprotein_pair\tlink\tq_value\tn_precursors"
        )?;
        for (run, label) in columns {
            match label {
                Some(label) => write!(out, "\t{run}:{label}")?,
                None => write!(out, "\t{run}")?,
            }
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

/// What the tables are written from.
pub(super) struct Tables<'a> {
    pub(super) report_base: &'a Path,
    pub(super) lib: &'a Library,
    pub(super) groups: &'a [Group],
    pub(super) rows: &'a [Row],
    pub(super) runs: &'a [&'a str],
    pub(super) settings: &'a Settings,
    /// With a labelled reagent family: the joint fit of each row (by row) and the measured
    /// matches, whose features and channel shifts the channel rows report. A family without
    /// them writes each row's channels without an identification.
    pub(super) labelled: Option<(&'a [RowFit], &'a Matched)>,
}

/// The rows of the feature table of one row of the quantification with a labelled reagent
/// family: one per channel, from the label-free row `base`. An identified channel reports the
/// scan, score and count of its matches and the feature of its best match; a channel without an
/// identification reports none. The status, quantity and ratio are the channel's `values`, and
/// the RT shift each channel after the first was fitted at is the fit's. Every channel row
/// shares the row's anchor on the first channel's time: the time of its match less the shift
/// of the channel that match was measured in (`Row::shift_s`).
fn channel_rows(
    base: &XlFeatureRow,
    row: &Row,
    (fit, values): (&RowFit, &[ChannelValue]),
    lib: &Library,
    matched: Option<&Matched>,
    labels: &[String],
) -> Vec<XlFeatureRow> {
    values
        .iter()
        .enumerate()
        .map(|(c, v)| {
            let traced = lib.traced(row.spot.ion, c);
            let id = fit.ids.get(c).copied().flatten();
            let best = id.and_then(|id| Some((id.best, matched?)));
            let f = best.and_then(|(b, m)| m.features.get(b)?.0.as_ref());
            let best_match = id.and_then(|id| lib.matches.get(id.best));
            let shift = fit.shifts.get(c).copied().flatten();
            XlFeatureRow {
                channel: u32::try_from(c + 1).ok(),
                label: labels.get(c).cloned(),
                channel_status: v.status.map(|s| s.as_str().to_string()),
                channel_q: None,
                quantity: v.quantity,
                quantity_se: v.quantity_se,
                log2_ratio: v.log2_ratio.map(|r| r.0),
                log2_ratio_se: v.log2_ratio.map(|r| r.1),
                rt_shift_s: shift.map(|s| s.shift_s),
                rt_shift_level: shift.map(|s| s.level.as_str().to_string()),
                accepted: v.accepted,
                mono_mz: traced.mono_mz,
                n_isotopes: u32::try_from(traced.envelope.len()).unwrap_or(u32::MAX),
                scan: best_match.map_or(0, |m| m.scan),
                csm_score: best_match.map(|m| m.score).filter(|s| s.is_finite()),
                n_csms: id.map_or(0, |id| id.n_csms),
                apex_rt_s: f.map(|f| f.apex_rt),
                rt_start_s: f.map(|f| f.rt_start),
                rt_stop_s: f.map(|f| f.rt_stop),
                apex_intensity: f.map(|f| f64::from(f.apex_intensity)),
                cosine: f.map(|f| f64::from(f.cosine)),
                n_isotopes_found: f.map_or(0, |f| f.n_isotopes_found),
                apex_to_limit: best.and_then(|(b, m)| m.apex_to_limit.get(b).copied()?),
                apex_to_threshold: best.and_then(|(b, m)| m.apex_to_threshold.get(b).copied()?),
                anchor_rt_s: base.anchor_rt_s - row.shift_s,
                ..base.clone()
            }
        })
        .collect()
}

/// The metadata of the feature table with a labelled reagent family: its channels
/// (`1: DSS`), the channel shifts of each measured run (`run`, label, shift in seconds, the
/// links behind it and where it was learnt, `run`, `pooled` or `none`, one line per run and
/// channel after the first) and the enrichment of its labelled forms.
fn channel_metadata(
    settings: &Settings,
    matched: Option<&Matched>,
    runs: &[&str],
) -> Vec<(&'static str, String)> {
    let Some(family) = settings.family.as_ref() else {
        return Vec::new();
    };
    let channels: Vec<String> = family
        .labels
        .iter()
        .enumerate()
        .map(|(c, l)| format!("{}: {l}", c + 1))
        .collect();
    let mut shifts: Vec<String> = Vec::new();
    for (run, s) in matched
        .map_or(&[][..], |m| m.shifts.as_slice())
        .iter()
        .enumerate()
    {
        let (Some(s), Some(name)) = (s, runs.get(run)) else {
            continue;
        };
        for (c, label) in family.labels.iter().enumerate().skip(1) {
            let shift = s.shift_s.get(c).copied().unwrap_or(0.0);
            let links = s.links(c);
            let level = s.level.get(c).copied().unwrap_or(ShiftLevel::None).as_str();
            shifts.push(format!("{name}\t{label}\t{shift:.3}\t{links}\t{level}"));
        }
    }
    vec![
        (CHANNELS_KEY, channels.join("\n")),
        (CHANNEL_SHIFTS_KEY, shifts.join("\n")),
        (
            ENRICHMENT_KEY,
            format!("2H: {}\n13C/15N: {}", family.p_2h, family.p_heavy),
        ),
    ]
}

pub(super) fn write(t: &Tables<'_>) -> Result<Written, String> {
    let (lib, groups, rows, runs, settings) = (t.lib, t.groups, t.rows, t.runs, t.settings);
    let features = sibling(t.report_base, ".xl.features.parquet");
    let per_pair = groups_per_pair(groups);
    let labels: &[String] = settings.family.as_ref().map_or(&[], |f| &f.labels);
    let (fits, matched) = match t.labelled {
        Some((fits, matched)) => (fits, Some(matched)),
        None => (&[][..], None),
    };
    let unfitted = RowFit::none(labels.len());
    let fit_of = |k: usize| fits.get(k).unwrap_or(&unfitted);
    let values: Option<Vec<Vec<ChannelValue>>> = settings.family.as_ref().map(|_| {
        rows.iter()
            .enumerate()
            .map(|(k, row)| channel_values(row, fit_of(k), settings))
            .collect()
    });
    let mut table: Vec<XlFeatureRow> = Vec::new();
    for (k, row) in rows.iter().enumerate() {
        let several = per_pair.get(&groups[row.group].pair).copied().unwrap_or(0) > 1;
        let base = feature_row(row, lib, groups, several, runs[row.spot.run], settings);
        match values.as_ref().and_then(|v| v.get(k)) {
            Some(v) => {
                let fit = fit_of(k);
                table.extend(channel_rows(&base, row, (fit, v), lib, matched, labels));
            }
            None => table.push(base),
        }
    }
    table.sort_by(|a, b| {
        (&a.precursor, &a.run, a.channel, &a.evidence).cmp(&(
            &b.precursor,
            &b.run,
            b.channel,
            &b.evidence,
        ))
    });
    let metadata = channel_metadata(settings, matched, runs);
    write_xl_features(&features, &table, &metadata)?;
    let n_ch = labels.len().max(1);
    let pairs = residue_pairs(
        lib,
        groups,
        &values_of(rows, values.as_deref(), settings),
        runs.len(),
        n_ch,
    );
    let columns = columns(runs, labels);
    write_xl_residue_pair_quant(
        &sibling(t.report_base, ".xl.residue_pairs.quant.parquet"),
        &residue_pair_rows(&pairs, &columns),
    )?;
    write_matrix(
        &sibling(t.report_base, ".xl.residue_pairs.quant.tsv"),
        &pairs,
        &columns,
    )?;
    Ok(Written {
        features,
        residue_pairs: pairs.len(),
    })
}

#[cfg(test)]
#[path = "tests/tables.rs"]
mod tests;
