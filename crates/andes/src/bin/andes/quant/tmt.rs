//! Study mode of `andes quant finalize` for isobaric (TMT/iTRAQ) runs.
//!
//! Each run is searched on its own with `--tmt` and without rescoring, so its
//! `<stem>.tmt.parquet` holds every rank-1 target PSM with its reporter ions and what was
//! measured of the scan (purity, explained ion current, summed S/N, interference).
//! The runs' PINs are rescored together (one Percolator run over every run gives one score
//! scale and one FDR), and `andes quant finalize --quant-dir <dir>` on the directory of the
//! per-run tables then:
//! 1. joins the pooled q, PEP and score onto every run's rows on (run, SpecId) and keeps the
//!    rows at pooled q <= `--psm-fdr` (and PEP <= `--pep` when given), as every quantification;
//! 2. links each row's peptide to the study's protein group at `--protein-fdr` (the inference
//!    of `andes inference` over the same pooled results);
//! 3. adds the run's plex, fraction, instrument and the sample and role (sample, reference or
//!    blank) of every channel from `--sdrf`;
//! 4. writes `<base>.tmt.parquet` (`output::tmt`) and with `--output-parquet` the
//!    QPX views `quantms.feature.parquet` (the rows in a group) and `quantms.pg.parquet`.
//!
//! The reporter values are those of the run tables (raw or impurity-corrected, as the runs
//! were searched); nothing is filtered on their quality or normalised here.

mod join;
pub(crate) mod mbr;

use std::collections::HashMap;
use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher, Hash, Hasher};
use std::path::{Path, PathBuf};

use arrow::array::{Array, Float32Array, Float64Array, Int32Array, StringArray, UInt8Array};
use arrow::record_batch::RecordBatch;
use output::features::{FeatureGroup, FeatureRecord};
use output::quantities::{TMT_CORRECTED_KEY, TMT_MBR_KEY, TMT_PLEX_KEY, TMT_UNMIX_KEY};
use output::tmt::{
    is_tmt_study_table, RunDesignColumns, StudyGroup, TmtStudyLayout, TmtStudyRow,
    TMT_STUDY_PEP_KEY, TMT_STUDY_PROTEIN_FDR_KEY, TMT_STUDY_PSM_FDR_KEY, TMT_STUDY_RUNS_KEY,
    TMT_STUDY_SDRF_KEY,
};
use output::{FeatureParquetWriter, GroupAt};
use quant::isobaric::Plex;
use rayon::prelude::*;

use crate::quant::{GroupTally, ProteinGroups};
use crate::sdrf::{ChannelSample, IsobaricDesign};
use join::StudyJoin;

/// File-name suffix of a per-run isobaric table.
pub(crate) const TMT_SUFFIX: &str = ".tmt.parquet";

/// Per-run isobaric tables of a quant directory (study tables left out), sorted; empty when
/// it holds none.
pub(crate) fn study_tables(quant_dir: &Path, output: &Path) -> Result<Vec<PathBuf>, String> {
    let rd = std::fs::read_dir(quant_dir).map_err(|e| format!("{}: {e}", quant_dir.display()))?;
    let out = with_suffix(output, TMT_SUFFIX);
    let mut paths = Vec::new();
    for e in rd.filter_map(|e| e.ok()) {
        let p = e.path();
        let is_table = p
            .file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|n| n.ends_with(TMT_SUFFIX));
        if !is_table || p == out || !p.is_file() || is_tmt_study_table(&p)? {
            continue;
        }
        paths.push(p);
    }
    paths.sort();
    Ok(paths)
}

pub(crate) fn with_suffix(base: &Path, suffix: &str) -> PathBuf {
    let mut p = base.as_os_str().to_owned();
    p.push(suffix);
    PathBuf::from(p)
}

/// One row of a per-run table.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RunRow {
    pub filename: String,
    pub scannr: i32,
    pub spec_id: String,
    pub quant_scan: String,
    pub quant_ms_level: u8,
    pub rt: Option<f64>,
    pub peptide: String,
    pub charge: u8,
    pub proteins: String,
    pub q_value: Option<f64>,
    pub purity: Option<f32>,
    pub explained: Option<f32>,
    pub intensities: Vec<f32>,
    pub raw: Option<Vec<f32>>,
    pub intensity_sum: f32,
    pub sn_sum: Option<f32>,
    pub sn: Vec<Option<f32>>,
    pub interference: Option<f32>,
    pub unmixed: Vec<Option<f32>>,
}

/// A per-run table with its layout.
pub(crate) struct RunTable {
    pub layout: TmtStudyLayout,
    pub unmix_mode: String,
    pub rows: Vec<RunRow>,
}

fn col<'a, T: 'static>(b: &'a RecordBatch, name: &str, path: &Path) -> Result<&'a T, String> {
    let i = b
        .schema()
        .index_of(name)
        .map_err(|_| format!("{}: no column {name}", path.display()))?;
    b.column(i).as_any().downcast_ref::<T>().ok_or_else(|| {
        format!(
            "{}: column {name} has type {}",
            path.display(),
            b.column(i).data_type()
        )
    })
}

/// A column that a minor version added; `None` in a table of an earlier one.
fn added_col<'a, T: 'static>(
    b: &'a RecordBatch,
    name: &str,
    path: &Path,
) -> Result<Option<&'a T>, String> {
    match b.column_by_name(name) {
        Some(_) => col(b, name, path).map(Some),
        None => Ok(None),
    }
}

fn opt_f32(a: &Float32Array, i: usize) -> Option<f32> {
    a.is_valid(i).then(|| a.value(i))
}

fn opt_f64(a: &Float64Array, i: usize) -> Option<f64> {
    a.is_valid(i).then(|| a.value(i))
}

/// Reads a per-run `<stem>.tmt.parquet` of a search without rescoring.
pub(crate) fn read_run_table(path: &Path) -> Result<RunTable, String> {
    let t = output::read_tmt_parquet(path)?;
    let meta = |k: &str| t.meta.get(k).cloned();
    if meta(TMT_MBR_KEY).is_some() {
        return Err(format!(
            "{}: written by a search with --mbr; a TMT study joins the pooled rescoring onto \
             runs searched without rescoring",
            path.display()
        ));
    }
    let plex = Plex::parse(
        &meta(TMT_PLEX_KEY)
            .ok_or_else(|| format!("{}: no {TMT_PLEX_KEY} metadata", path.display()))?,
    )
    .map_err(|e| format!("{}: {e}", path.display()))?;
    let corrected = meta(TMT_CORRECTED_KEY).as_deref() == Some("true");
    let unmix_mode = meta(TMT_UNMIX_KEY).unwrap_or_else(|| "off".to_string());
    let layout = TmtStudyLayout {
        plex,
        corrected,
        unmixed: unmix_mode != "off",
    };
    let prefix = if matches!(plex, Plex::Itraq4 | Plex::Itraq8) {
        "itraq"
    } else {
        "tmt"
    };
    let names: Vec<&str> = plex.channels().iter().map(|c| c.name).collect();
    let mut rows = Vec::new();
    for b in &t.batches {
        let block = |head: &str| -> Result<Vec<&Float32Array>, String> {
            names
                .iter()
                .map(|c| col::<Float32Array>(b, &format!("{head}{prefix}_{c}"), path))
                .collect()
        };
        let filename = col::<StringArray>(b, "filename", path)?;
        let scannr = col::<Int32Array>(b, "scannr", path)?;
        let spec_id = col::<StringArray>(b, "spec_id", path)?;
        let quant_scan = col::<StringArray>(b, "quant_scan", path)?;
        let level = col::<UInt8Array>(b, "quant_ms_level", path)?;
        let rt = col::<Float64Array>(b, "rt", path)?;
        let peptide = col::<StringArray>(b, "peptide", path)?;
        let charge = col::<UInt8Array>(b, "charge", path)?;
        let proteins = col::<StringArray>(b, "proteins", path)?;
        let q = col::<Float64Array>(b, "psm_q_value", path)?;
        let purity = col::<Float32Array>(b, "purity", path)?;
        let explained = added_col::<Float32Array>(b, "explained_ion_current", path)?;
        let shown = block("")?;
        let raw = if corrected {
            block("raw_")?
        } else {
            Vec::new()
        };
        let sum = col::<Float32Array>(b, "reporter_intensity_sum", path)?;
        let sn_sum = col::<Float32Array>(b, "reporter_sn_sum", path)?;
        let sn = block("sn_")?;
        let (interference, unmix) = if layout.unmixed {
            (
                Some(col::<Float32Array>(b, "interference", path)?),
                block("unmix_")?,
            )
        } else {
            (None, Vec::new())
        };
        for i in 0..b.num_rows() {
            rows.push(RunRow {
                filename: filename.value(i).to_string(),
                scannr: scannr.value(i),
                spec_id: spec_id.value(i).to_string(),
                quant_scan: quant_scan.value(i).to_string(),
                quant_ms_level: level.value(i),
                rt: opt_f64(rt, i),
                peptide: peptide.value(i).to_string(),
                charge: charge.value(i),
                proteins: proteins.value(i).to_string(),
                q_value: opt_f64(q, i),
                purity: opt_f32(purity, i),
                explained: explained.and_then(|a| opt_f32(a, i)),
                intensities: shown.iter().map(|a| a.value(i)).collect(),
                raw: corrected.then(|| raw.iter().map(|a| a.value(i)).collect()),
                intensity_sum: sum.value(i),
                sn_sum: opt_f32(sn_sum, i),
                sn: sn.iter().map(|a| opt_f32(a, i)).collect(),
                interference: interference.and_then(|a| opt_f32(a, i)),
                unmixed: unmix.iter().map(|a| opt_f32(a, i)).collect(),
            });
        }
    }
    if let Some(r) = rows.iter().find(|r| r.q_value.is_some()) {
        return Err(format!(
            "{}: {} carries a per-run q-value: the run was rescored on its own and its table \
             holds only the PSMs at that run's threshold; search the runs of a TMT study \
             without --rescore and rescore their PINs together",
            path.display(),
            r.spec_id
        ));
    }
    Ok(RunTable {
        layout,
        unmix_mode,
        rows,
    })
}

/// Join key of a PSM: its run and its SpecId.
pub(crate) fn psm_key(run: &str, spec_id: &str) -> u128 {
    let half = |salt: u8| {
        let mut h = BuildHasherDefault::<DefaultHasher>::default().build_hasher();
        salt.hash(&mut h);
        run.hash(&mut h);
        spec_id.hash(&mut h);
        h.finish()
    };
    (u128::from(half(0)) << 64) | u128::from(half(1))
}

/// A pooled target PSM at the PSM threshold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pooled {
    pub q: f64,
    pub pep: f64,
    pub score: Option<f64>,
    pub joined: bool,
}

/// The pooled target PSMs at q <= `max_q` and, when given, PEP <= `max_pep`, keyed by (run,
/// SpecId), collected while the pooled results are read for the study's inference; the run is
/// the SpecId's `<run>/` prefix. They are kept as a compact list in file order while the
/// inference runs and keyed when it is done.
#[derive(Default)]
pub(crate) struct PooledTargets {
    rows: Vec<PooledRow>,
    files: Vec<(PathBuf, usize)>,
    read: usize,
}

/// A pooled target row: its key, q, PEP and score (NaN when it has none; scores are finite).
type PooledRow = (u128, [f64; 3]);

impl PooledTargets {
    /// The key and pooled values of a target row at the thresholds.
    pub(crate) fn pick(
        row: &output::PsmResultRow<'_>,
        max_q: f64,
        max_pep: Option<f64>,
    ) -> Option<PooledRow> {
        if row.q_value > max_q || max_pep.is_some_and(|c| row.pep > c) {
            return None;
        }
        let key = psm_key(output::spec_id_run(row.psm_id), row.psm_id);
        Some((key, [row.q_value, row.pep, row.score.unwrap_or(f64::NAN)]))
    }

    /// Adds a target row of `path`, in file order.
    pub(crate) fn take(&mut self, path: &Path, row: Option<PooledRow>) {
        self.read += 1;
        let Some(row) = row else { return };
        if self.files.last().is_none_or(|(p, _)| p != path) {
            self.files.push((path.to_path_buf(), self.rows.len()));
        }
        self.rows.push(row);
    }

    /// The pooled PSMs with the number of target PSMs read; an error names the first PSMId
    /// seen twice.
    pub(crate) fn finish(self) -> Result<(HashMap<u128, Pooled>, usize), String> {
        let mut map = HashMap::with_capacity(self.rows.len());
        for (i, &(key, [q, pep, score])) in self.rows.iter().enumerate() {
            let v = Pooled {
                q,
                pep,
                score: (!score.is_nan()).then_some(score),
                joined: false,
            };
            if map.insert(key, v).is_some() {
                let f = self.files.partition_point(|&(_, start)| start <= i);
                let path = &self.files[f.saturating_sub(1)].0;
                return Err(repeated_pooled_id(path, key));
            }
        }
        Ok((map, self.read))
    }
}

/// The error for the PSMId of `path` whose join key is `key`, seen twice in the pooled results.
fn repeated_pooled_id(path: &Path, key: u128) -> String {
    let err = |e: &dyn std::fmt::Display| format!("{}: {e}", path.display());
    let file = match std::fs::File::open(path) {
        Ok(f) => f,
        Err(e) => return err(&e),
    };
    let mut reader = match output::PsmResultReader::new(std::io::BufReader::new(file)) {
        Ok(r) => r,
        Err(e) => return err(&e),
    };
    loop {
        match reader.next_row() {
            Ok(Some(row)) if psm_key(output::spec_id_run(row.psm_id), row.psm_id) == key => {
                return err(&format!(
                    "duplicate PSMId `{}` in the pooled results",
                    row.psm_id
                ));
            }
            Ok(Some(_)) => {}
            Ok(None) => return err(&"a repeated PSMId is no longer in the file"),
            Err(e) => return err(&e),
        }
    }
}

/// [`PooledTargets`] of the result files `paths`.
pub(crate) fn pooled_targets(
    paths: &[PathBuf],
    max_q: f64,
    max_pep: Option<f64>,
) -> Result<(HashMap<u128, Pooled>, usize), String> {
    let mut pooled = PooledTargets::default();
    crate::inference::read_all_with(
        paths,
        |r| PooledTargets::pick(r, max_q, max_pep),
        |p, x| pooled.take(p, x),
    )?;
    pooled.finish()
}

/// The place in `plex` of the channel the SDRF calls `name`. A run whose labels all lack N and C
/// (`six_plex`) has the TMT6plex reagents, of which 128 and 130 are the C forms: they are found
/// by their reporter m/z. In other runs a name without N or C is the N form (`131` in a
/// TMT10plex).
fn channel_place(plex: Plex, name: &str, six_plex: bool) -> Option<usize> {
    let channels = plex.channels();
    let named = |n: &str| channels.iter().position(|c| c.name == n);
    let same_reagent = || {
        let six = Plex::Tmt6.channels().iter().find(|c| c.name == name)?;
        channels.iter().position(|c| c.mz == six.mz)
    };
    named(name)
        .or_else(|| six_plex.then(same_reagent).flatten())
        .or_else(|| named(&format!("{name}N")))
}

/// The SDRF columns of one run: the samples of the plex channels in kit order.
pub(crate) fn run_design(
    design: Option<&IsobaricDesign>,
    run: &str,
    plex: Plex,
) -> Result<RunDesignColumns, String> {
    let channels = plex.channels();
    let Some(d) = design else {
        return Ok(RunDesignColumns {
            channels: vec![None; channels.len()],
            ..Default::default()
        });
    };
    let r = d.runs.get(run).ok_or_else(|| {
        format!(
            "--sdrf {}: run {run} has no `comment[data file]` row",
            d.path.display()
        )
    })?;
    let mut out: Vec<Option<(String, &'static str)>> = vec![None; channels.len()];
    let six = Plex::Tmt6.channels();
    let six_plex = r.channels.keys().all(|c| six.iter().any(|k| k.name == c));
    for (name, ChannelSample { sample, role }) in &r.channels {
        let i = channel_place(plex, name, six_plex).ok_or_else(|| {
            format!(
                "--sdrf {}: run {run} names channel {name}, which {} does not have",
                d.path.display(),
                plex.name()
            )
        })?;
        if out[i].is_some() {
            return Err(format!(
                "--sdrf {}: run {run} names channel {} twice",
                d.path.display(),
                channels[i].name
            ));
        }
        out[i] = Some((sample.clone(), role.as_str()));
    }
    Ok(RunDesignColumns {
        plex: Some(r.plex),
        fraction: r.fraction.clone(),
        instrument: r.instrument.clone(),
        channels: out,
    })
}

/// Counts of the join over the study.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct StudyCounts {
    pub run_rows: usize,
    pub kept: usize,
    pub not_at_q: usize,
    pub grouped: usize,
    pub unique: usize,
    /// Grouped rows whose group came from a protein accession ([`StudyGroups::accession_fallback`]).
    pub by_accession: usize,
    /// SpecId prefix (`<spectrum file stem>/`) to the run whose rows carry it.
    pub spec_prefixes: HashMap<String, String>,
}

/// What [`study_rows`] looks up for a run row, in parallel: its join key and, when the key is
/// in the pooled results, its bare sequence, its place among the groups and its group columns.
struct RowLookup<'g> {
    key: u128,
    joined: Option<(String, GroupAt<'g>, Option<StudyGroup>, bool)>,
}

/// Joins one run's rows to the pooled results and links the groups. Keys and
/// groups are looked up for all rows in parallel; the checks, counts and the join itself run
/// in row order.
pub(crate) fn study_rows(
    rows: Vec<RunRow>,
    pooled: &mut HashMap<u128, Pooled>,
    groups: &ProteinGroups<'_>,
    fallback: Option<&Fallback>,
    tally: &mut GroupTally,
    counts: &mut StudyCounts,
) -> Result<Vec<TmtStudyRow>, String> {
    let at_q: &HashMap<u128, Pooled> = pooled;
    let looked: Vec<RowLookup<'_>> = rows
        .par_iter()
        .with_min_len(256)
        .map(|r| {
            let key = psm_key(output::spec_id_run(&r.spec_id), &r.spec_id);
            let joined = at_q.contains_key(&key).then(|| {
                let (sequence, _) = crate::quant::parse_peptidoform(&r.peptide);
                let mut at = groups.inf.group_at(&sequence, groups.max_q);
                let mut by_accession = false;
                if let (GroupAt::NoGroup | GroupAt::AboveCut, Some(f)) = (&at, fallback) {
                    if let Some(group) = f.group_of(groups.inf, &r.proteins) {
                        at = GroupAt::Group {
                            group,
                            unique: false,
                        };
                        by_accession = true;
                    }
                }
                let group = match at {
                    GroupAt::Group { group, unique } => Some(StudyGroup {
                        accessions: group.accessions.join(";"),
                        anchor: group.lead.clone(),
                        unique,
                        q_value: group.q_value,
                    }),
                    GroupAt::NoGroup | GroupAt::AboveCut => None,
                };
                (sequence, at, group, by_accession)
            });
            RowLookup { key, joined }
        })
        .collect();
    let mut out = Vec::with_capacity(rows.len());
    let mut last: Option<(String, String)> = None;
    for (r, l) in rows.into_iter().zip(looked) {
        counts.run_rows += 1;
        let prefix = output::spec_id_run(&r.spec_id);
        let checked = last
            .as_ref()
            .is_some_and(|(p, f)| p == prefix && *f == r.filename);
        if !checked {
            match counts.spec_prefixes.get(prefix) {
                Some(run) if *run != r.filename => {
                    return Err(format!(
                        "runs {run} and {} have SpecIds with the same prefix `{prefix}/` (e.g. {}); \
                         the pooled results cannot be told apart by run",
                        r.filename, r.spec_id
                    ));
                }
                Some(_) => {}
                None => {
                    counts
                        .spec_prefixes
                        .insert(prefix.to_string(), r.filename.clone());
                }
            }
            last = Some((prefix.to_string(), r.filename.clone()));
        }
        let Some((sequence, at, group, by_accession)) = l.joined else {
            counts.not_at_q += 1;
            continue;
        };
        let Some(p) = pooled.get_mut(&l.key) else {
            counts.not_at_q += 1;
            continue;
        };
        p.joined = true;
        let p = *p;
        counts.kept += 1;
        tally.count(&at);
        if let Some(g) = &group {
            counts.grouped += 1;
            counts.unique += usize::from(g.unique);
            counts.by_accession += usize::from(by_accession);
        }
        out.push(TmtStudyRow {
            filename: r.filename,
            scannr: r.scannr,
            spec_id: r.spec_id,
            quant_scan: r.quant_scan,
            quant_ms_level: r.quant_ms_level,
            rt: r.rt,
            peptide: r.peptide,
            sequence,
            charge: r.charge,
            proteins: r.proteins,
            psm_q_value: p.q,
            psm_pep: p.pep,
            psm_score: p.score,
            purity: r.purity,
            explained: r.explained,
            intensities: r.intensities,
            raw: r.raw,
            intensity_sum: r.intensity_sum,
            sn_sum: r.sn_sum,
            sn: r.sn,
            interference: r.interference,
            unmixed: r.unmixed,
            group,
        });
    }
    Ok(out)
}

/// Theoretical m/z of a peptidoform (residues, `[UNIMOD:n]` or `[+mass]` tags) at `charge`;
/// `None` when a tag has no bundled Unimod mass.
pub(crate) fn peptidoform_mz(peptidoform: &str, charge: u8) -> Option<f64> {
    let mut mods: HashMap<String, f64> = HashMap::new();
    let mut rest = peptidoform;
    while let Some(start) = rest.find('[') {
        let end = rest[start..].find(']')? + start;
        let tag = &rest[start + 1..end];
        if !(tag.starts_with('+') || tag.starts_with('-')) {
            mods.insert(tag.to_string(), model::isomers::bundled_unimod_mass(tag)?);
        }
        rest = &rest[end + 1..];
    }
    let masses = quant::ms2::residue_masses(peptidoform, &mods).ok()?;
    let z = f64::from(charge.max(1));
    Some((masses.iter().sum::<f64>() + model::mass::H2O) / z + model::mass::PROTON)
}

/// The QPX feature of a study row, with its group, or without one and the search's proteins;
/// `None` when the m/z cannot be computed.
pub(crate) fn feature_record(
    r: &TmtStudyRow,
    plex: Plex,
    feature_id: i64,
) -> Option<FeatureRecord> {
    let g = r.group.as_ref();
    let mz = peptidoform_mz(&r.peptide, r.charge)? as f32;
    let (_, modifications) = crate::quant::parse_peptidoform(&r.peptide);
    let labels: Vec<String> = plex
        .channels()
        .iter()
        .map(|c| format!("{}{}", plex.label_prefix(), c.name))
        .collect();
    Some(FeatureRecord {
        feature_id,
        sequence: r.sequence.clone(),
        peptidoform: r.peptide.clone(),
        modifications,
        charge: i16::from(r.charge),
        pep: Some(r.psm_pep),
        is_decoy: false,
        calculated_mz: mz,
        observed_mz: mz,
        mass_error_ppm: None,
        additional_scores: std::iter::once(("psm_q_value".to_string(), r.psm_q_value, false))
            .chain(crate::quant::run::scan_scores(
                r.purity,
                r.explained,
                r.sn_sum,
                r.interference,
            ))
            .collect(),
        run_file_name: r.filename.clone(),
        cv_params: Vec::new(),
        scan: if r.scannr > 0 {
            vec![r.scannr]
        } else {
            Vec::new()
        },
        rt: r.rt.map(|t| t as f32),
        missed_cleavages: None,
        intensities: labels
            .into_iter()
            .zip(r.intensities.iter().copied())
            .collect(),
        additional_intensities: Vec::new(),
        proteins: g
            .map_or(r.proteins.as_str(), |g| g.accessions.as_str())
            .split(';')
            .filter(|a| !a.is_empty())
            .map(|a| (a.to_string(), None, None, None, None))
            .collect(),
        id_run_file_name: Some(r.filename.clone()),
        rt_start: None,
        rt_stop: None,
        psm_ids: Vec::new(),
        mbr: None,
        group: g.map(|g| FeatureGroup {
            anchor: g.anchor.clone(),
            unique: g.unique,
            global_q: g.q_value,
        }),
    })
}

/// The protein options with the fixed modifications the runs were searched with when no fixed list
/// is given: the defaults and the tag of `plex`. Protein inference needs the N-terminal tag to
/// tell it from an annotated modification on the first residue.
fn with_tag(given: &crate::cli::ProteinArgs, plex: Plex) -> crate::cli::ProteinArgs {
    let mut proteins = given.clone();
    if proteins.db.fixed_mods.is_none() {
        let kit = crate::search::isobaric_label_of_plex(plex);
        let mut fixed = crate::models::default_fixed_mods();
        fixed.extend(crate::tag::on_amines(kit));
        proteins.db.fixed_mods = Some(crate::cli::ModList(fixed));
    }
    proteins
}

/// `andes quant finalize` on a TMT study (module doc).
pub(crate) fn finalize(
    a: &crate::cli::QuantFinalizeArgs,
    tables: &[PathBuf],
) -> Result<(), String> {
    let t0 = std::time::Instant::now();
    let database = a.database.as_ref().ok_or(
        "a TMT study needs --database (with the search's database options) for the protein \
         groups",
    )?;
    if a.psms.is_empty() || a.decoy_psms.is_empty() {
        return Err(
            "a TMT study needs --psms and --decoy-psms: the pooled Percolator results of every \
             run's PIN"
                .into(),
        );
    }
    let first = tables.first().ok_or("a TMT study needs a run table")?;
    let proteins = with_tag(&a.proteins, read_run_table(first)?.layout.plex);
    let psm_fdr = a.proteins.psm_fdr;
    let mut pooled_rows = PooledTargets::default();
    let (inf, _) = crate::inference::infer_from_files_with(
        database,
        &proteins,
        &a.psms,
        &a.decoy_psms,
        |r| PooledTargets::pick(r, psm_fdr, a.pep),
        |p, x| pooled_rows.take(p, x),
    )
    .map_err(|e| e.to_string())?;
    let (pooled, read) = pooled_rows.finish()?;
    study(a, tables, &inf, pooled, read, &StudyGroups::default(), t0)
}

/// How the rows of a TMT study are linked to protein groups beyond their bare sequence.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct StudyGroups {
    /// A row whose sequence is in no group at the cut gets the passing group that holds one
    /// of its proteins (not unique, so it adds nothing to protein quantities).
    pub accession_fallback: bool,
    /// Rows in no group are written to the feature view, without a group.
    pub keep_ungrouped: bool,
    /// Whether the pg view is run-level; `None`: when the study has one run.
    pub run_level: Option<bool>,
}

/// The passing target groups by protein accession (the whole FASTA identifier, as both the
/// groups and the run tables carry it, so a decoy or entrapment protein never stands for its
/// target): the group with the lowest q, then the lowest id.
pub(crate) struct Fallback {
    by_accession: HashMap<String, usize>,
}

impl Fallback {
    pub(crate) fn new(inf: &output::Inference, max_q: f64) -> Fallback {
        let mut order: Vec<usize> = (0..inf.groups.len())
            .filter(|&i| !inf.groups[i].is_decoy && inf.groups[i].q_value <= max_q)
            .collect();
        order.sort_by(|&x, &y| {
            let (gx, gy) = (&inf.groups[x], &inf.groups[y]);
            gx.q_value.total_cmp(&gy.q_value).then(gx.id.cmp(&gy.id))
        });
        let mut by_accession = HashMap::new();
        for i in order {
            for acc in &inf.groups[i].accessions {
                by_accession.entry(acc.clone()).or_insert(i);
            }
        }
        Fallback { by_accession }
    }

    /// The group of a row's `;`-separated proteins.
    fn group_of<'g>(
        &self,
        inf: &'g output::Inference,
        proteins: &str,
    ) -> Option<&'g output::protein::inference::ProteinGroup> {
        proteins
            .split(';')
            .filter_map(|p| self.by_accession.get(p.trim()))
            .map(|&i| &inf.groups[i])
            .min_by(|a, b| a.q_value.total_cmp(&b.q_value).then(a.id.cmp(&b.id)))
    }
}

/// The TMT study step of `quant finalize` against the protein groups `inf`: joins every
/// run table of `tables` to the pooled target PSMs `pooled` (`read` target PSMs read),
/// writes the study table and, with `--output-parquet`, the QPX views.
pub(crate) fn study(
    a: &crate::cli::QuantFinalizeArgs,
    tables: &[PathBuf],
    inf: &output::Inference,
    pooled: HashMap<u128, Pooled>,
    read: usize,
    how: &StudyGroups,
    t0: std::time::Instant,
) -> Result<(), String> {
    let psm_fdr = a.proteins.psm_fdr;
    let design = a
        .sdrf
        .as_deref()
        .map(crate::sdrf::isobaric_design)
        .transpose()?;
    log::info!(
        target: "tmt",
        "TMT study: {} run tables in {}, pooled results {}, {}",
        tables.len(),
        a.quant_dir.display(),
        a.psms.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", "),
        match &design {
            Some(d) => format!("SDRF {} ({} runs, {} plexes)", d.path.display(), d.runs.len(), d.plexes),
            None => "no SDRF (plex, fraction, instrument and channel samples are empty)".into(),
        }
    );
    if design.is_none() {
        log::warn!(
            "a TMT study without --sdrf: the table has no plex, fraction, instrument or channel \
             samples"
        );
    }
    let groups = ProteinGroups {
        inf,
        max_q: a.proteins.protein_fdr,
    };
    let pooled_at_q = pooled.len();
    log::info!(
        target: "tmt",
        "pooled results: {read} target PSMs, {pooled_at_q} at q <= {psm_fdr}{} [{:.2}s]",
        a.pep.map_or_else(String::new, |p| format!(" and PEP <= {p}")),
        t0.elapsed().as_secs_f64()
    );

    let out_path = with_suffix(&a.output, TMT_SUFFIX);
    if let Some(parent) = out_path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent).map_err(|e| format!("create {}: {e}", parent.display()))?;
    }
    let features = match &a.output_parquet {
        Some(dir) => {
            std::fs::create_dir_all(dir).map_err(|e| format!("create {}: {e}", dir.display()))?;
            let path = dir.join("quantms.feature.parquet");
            Some((FeatureParquetWriter::new(&path), path))
        }
        None => None,
    };
    let mut join = StudyJoin {
        a,
        design: design.as_ref(),
        groups: &groups,
        out_path: &out_path,
        n_tables: tables.len(),
        pooled,
        writer: None,
        features,
        how,
        fallback: how
            .accession_fallback
            .then(|| Fallback::new(inf, a.proteins.protein_fdr)),
        tally: GroupTally::default(),
        counts: StudyCounts::default(),
        runs: Vec::new(),
        no_mz: 0,
        feature_id: 0,
        spent: [std::time::Duration::ZERO; 3],
    };
    join.run(tables)?;
    log::debug!(
        target: "tmt",
        "run loop: join {:.1} s, features {:.1} s, waiting on the writers {:.1} s",
        join.spent[0].as_secs_f64(),
        join.spent[1].as_secs_f64(),
        join.spent[2].as_secs_f64()
    );
    let StudyJoin {
        pooled,
        writer,
        features,
        tally,
        counts,
        runs,
        no_mz,
        feature_id,
        ..
    } = join;
    let (w, _, _) =
        writer.ok_or_else(|| format!("{}: no TMT run tables", a.quant_dir.display()))?;
    let written = w.rows();
    w.finish()?;
    let unjoined = pooled.values().filter(|p| !p.joined).count();
    if let Some(d) = &design {
        let missing = d.runs.keys().filter(|r| !runs.contains(r)).count();
        if missing > 0 {
            log::warn!(
                "--sdrf {}: {missing} of its {} runs have no table in {}",
                d.path.display(),
                d.runs.len(),
                a.quant_dir.display()
            );
        }
    }
    if no_mz > 0 {
        log::warn!(
            "{no_mz} grouped rows left out of quantms.feature.parquet: a modification has no \
             bundled Unimod mass, so the m/z is unknown (they are in {})",
            out_path.display()
        );
    }
    if let (Some((fw, fpath)), Some(dir)) = (features, &a.output_parquet) {
        fw.finish()
            .map_err(|e| format!("write {}: {e}", fpath.display()))?;
        log::info!(
            target: "tmt",
            "wrote {} ({} features: the rows in a protein group)",
            fpath.display(),
            feature_id
        );
        let run_level = how.run_level.unwrap_or(runs.len() == 1);
        tally.write_pg(dir, &groups, &runs, run_level)?;
    }
    log_study_summary(&StudySummary {
        n_runs: runs.len(),
        out_path: &out_path,
        read,
        pooled_at_q,
        unjoined,
        written,
        counts: &counts,
        tally: &tally,
        groups_at_fdr: inf
            .groups
            .iter()
            .filter(|g| g.q_value <= a.proteins.protein_fdr)
            .count(),
        t0,
    });
    Ok(())
}

/// The study table's metadata: plex, correction, unmixing, the FDR settings, the run count and
/// the SDRF file name.
fn study_meta(
    a: &crate::cli::QuantFinalizeArgs,
    table: &RunTable,
    psm_fdr: f64,
    n_tables: usize,
    design: Option<&IsobaricDesign>,
) -> Vec<(&'static str, String)> {
    vec![
        (TMT_PLEX_KEY, table.layout.plex.name().to_string()),
        (TMT_CORRECTED_KEY, table.layout.corrected.to_string()),
        (TMT_UNMIX_KEY, table.unmix_mode.clone()),
        (TMT_STUDY_PSM_FDR_KEY, psm_fdr.to_string()),
        (
            TMT_STUDY_PROTEIN_FDR_KEY,
            a.proteins.protein_fdr.to_string(),
        ),
        (
            TMT_STUDY_PEP_KEY,
            a.pep.map_or_else(|| "none".to_string(), |p| p.to_string()),
        ),
        (TMT_STUDY_RUNS_KEY, n_tables.to_string()),
        (
            TMT_STUDY_SDRF_KEY,
            design
                .and_then(|d| d.path.file_name())
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_default(),
        ),
    ]
}

/// What the TMT study summary reports.
struct StudySummary<'a> {
    n_runs: usize,
    out_path: &'a Path,
    read: usize,
    pooled_at_q: usize,
    unjoined: usize,
    written: usize,
    counts: &'a StudyCounts,
    tally: &'a GroupTally,
    groups_at_fdr: usize,
    t0: std::time::Instant,
}

/// The end-of-study summary table on the `summary` log target.
fn log_study_summary(sum: &StudySummary<'_>) {
    let pct = |n: usize, d: usize| {
        if d == 0 {
            0.0
        } else {
            100.0 * n as f64 / d as f64
        }
    };
    let s = |label: &str, n: usize, note: String| {
        log::info!(target: "summary", "{label:<44}{n:>12}   {note}");
    };
    log::info!(target: "summary", "TMT study  {} runs  {}", sum.n_runs, sum.out_path.display());
    s(
        "pooled target PSMs at q <= --psm-fdr",
        sum.pooled_at_q,
        format!("of {}", sum.read),
    );
    s(
        "  joined to a run's reporter row",
        sum.pooled_at_q - sum.unjoined,
        format!(
            "{:.1} %",
            pct(sum.pooled_at_q - sum.unjoined, sum.pooled_at_q)
        ),
    );
    s(
        "  without a reporter row",
        sum.unjoined,
        "no quantification scan, scan range short of the reporters, or run not in --quant-dir"
            .into(),
    );
    s(
        "run PSMs with reporters",
        sum.counts.run_rows,
        String::new(),
    );
    s(
        "  above q or not rescored",
        sum.counts.not_at_q,
        String::new(),
    );
    s("rows written", sum.written, String::new());
    s(
        "  in a protein group at --protein-fdr",
        sum.counts.grouped,
        format!(
            "{} unique; no group {}, group above the cut {}",
            sum.counts.unique, sum.tally.no_group, sum.tally.above_cut
        ),
    );
    if sum.counts.by_accession > 0 {
        s(
            "    through a protein accession",
            sum.counts.by_accession,
            "sequence in no group; the group of one of its proteins, not unique".into(),
        );
    }
    s(
        "target protein groups at --protein-fdr",
        sum.groups_at_fdr,
        format!("{} with rows", sum.tally.counts.len()),
    );
    log::info!(
        target: "summary",
        "wall {:.1} s",
        sum.t0.elapsed().as_secs_f64()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use parquet::arrow::ArrowWriter;
    use parquet::file::metadata::KeyValue;
    use parquet::file::properties::WriterProperties;

    #[test]
    fn a_study_without_a_fixed_list_knows_the_tag_of_its_runs() {
        #[derive(clap::Parser)]
        struct Wrap {
            #[command(flatten)]
            proteins: crate::cli::ProteinArgs,
        }
        let terminal = |argv: &[&str]| {
            let given = <Wrap as clap::Parser>::parse_from(argv).proteins;
            let db = with_tag(&given, Plex::Tmt11).db;
            let aa = crate::models::search_aa_set(&db, None).unwrap();
            aa.fixed_terminal_deltas()
        };
        let (_, tag) = input::IsobaricLabel::Tmt.tag();
        let [(at, mass)] = terminal(&["andes"])[..] else {
            panic!("one fixed terminal modification");
        };
        assert_eq!(at, model::ModLocation::NTerm);
        assert!((mass - tag).abs() < 1e-3, "{mass}");
        assert!(terminal(&["andes", "--fixed-mods", "Carbamidomethyl (C)"]).is_empty());
    }

    fn run_row(run: &str, scan: i32, peptide: &str) -> RunRow {
        RunRow {
            filename: run.into(),
            scannr: scan,
            spec_id: format!("{run}/scan={scan}_{scan}_1"),
            quant_scan: format!("ms3_{scan}"),
            quant_ms_level: 3,
            rt: Some(1.0),
            peptide: peptide.into(),
            charge: 2,
            proteins: "sp|P1|A".into(),
            q_value: None,
            purity: Some(0.8),
            explained: Some(0.5),
            intensities: vec![1.0; 6],
            raw: None,
            intensity_sum: 6.0,
            sn_sum: None,
            sn: vec![None; 6],
            interference: None,
            unmixed: Vec::new(),
        }
    }

    fn rewrite_without(path: &Path, columns: &[&str]) {
        let table = output::read_tmt_parquet(path).unwrap();
        let batch = &table.batches[0];
        let kept: Vec<usize> = (0..batch.num_columns())
            .filter(|&i| !columns.contains(&batch.schema().field(i).name().as_str()))
            .collect();
        assert_eq!(kept.len() + columns.len(), batch.num_columns());
        let batch = batch.project(&kept).unwrap();
        let meta = table
            .meta
            .into_iter()
            .filter(|(key, _)| key.starts_with("andes."))
            .map(|(key, value)| KeyValue::new(key, value))
            .collect();
        let props = WriterProperties::builder()
            .set_key_value_metadata(Some(meta))
            .build();
        let file = std::fs::File::create(path).unwrap();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props)).unwrap();
        writer.write(&batch).unwrap();
        writer.close().unwrap();
    }

    #[test]
    fn a_table_without_the_columns_of_a_later_minor_version_is_read() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("r.tmt.parquet");
        let row = output::TmtRow {
            id: output::QuantId {
                file_idx: 0,
                run: "r".into(),
                spec_id: "r/s_7_1".into(),
                scan: 7,
                rt_seconds: None,
                sequence: "PEPTIDEK".into(),
                peptidoform: "PEPTIDEK".into(),
                modifications: Vec::new(),
                charge: 2,
                proteins: vec!["sp|P1|A".into()],
                is_decoy: false,
                calculated_mz: 500.0,
                observed_mz: 500.0,
                q_value: None,
                pep: None,
                missed_cleavages: None,
                psm_index: 0,
            },
            quant_scan_id: "s7".into(),
            quant_ms_level: 2,
            purity: Some(0.75),
            explained: Some(0.5),
            raw: vec![100.0; 6],
            corrected: vec![100.0; 6],
            sn: None,
            interference: Some(0.25),
            unmixed: None,
            transfer: None,
        };
        output::write_tmt_parquet(&path, Plex::Tmt6, &[row], false, None).unwrap();
        let measures = |path: &Path| {
            let row = &read_run_table(path).unwrap().rows[0];
            (row.purity, row.explained, row.interference)
        };
        assert_eq!(measures(&path), (Some(0.75), Some(0.5), Some(0.25)));
        rewrite_without(&path, &["explained_ion_current", "interference"]);
        assert_eq!(measures(&path), (Some(0.75), None, None));
    }

    fn pooled(entries: &[(&str, f64, f64)]) -> HashMap<u128, Pooled> {
        entries
            .iter()
            .map(|&(id, q, pep)| {
                (
                    psm_key(output::spec_id_run(id), id),
                    Pooled {
                        q,
                        pep,
                        score: Some(1.0),
                        joined: false,
                    },
                )
            })
            .collect()
    }

    fn inference(peptides: &[(&str, &str)]) -> output::Inference {
        let mut inf = output::Inference::default();
        for (i, (pep, prot)) in peptides.iter().enumerate() {
            inf.groups.push(output::protein::inference::ProteinGroup {
                id: i,
                lead: prot.to_string(),
                families: vec![prot.to_string()],
                accessions: vec![prot.to_string()],
                peptides: 1,
                unique: 1,
                razor: 0,
                psms: 1,
                score: 1.0,
                q_value: 0.0,
                subsumed: Vec::new(),
                peptides_per_accession: Vec::new(),
                is_decoy: false,
            });
            inf.peptide_group
                .insert(model::isomers::fold_isoleucine_text(pep), i);
        }
        inf
    }

    #[test]
    fn rows_join_on_run_and_spec_id_and_keep_the_pooled_pep() {
        let inf = inference(&[("PEPTIDEK", "sp|P1|A")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let mut map = pooled(&[
            ("a/scan=1_1_1", 0.001, 0.01),
            ("a/scan=2_2_1", 0.002, 0.2),
            ("b/scan=3_3_1", 0.003, 0.01),
        ]);
        let rows = vec![
            run_row("a", 1, "PEPTIDEK"),
            run_row("a", 2, "PEPTIDEK"),
            run_row("a", 3, "PEPTIDEK"),
            run_row("a", 4, "PEPTIDEK"),
        ];
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(rows, &mut map, &groups, None, &mut tally, &mut c).unwrap();
        assert_eq!(out.len(), 2, "scan 3 is run b's, scan 4 is not rescored");
        assert_eq!(c.not_at_q, 2);
        assert_eq!((out[0].psm_pep, out[1].psm_pep), (0.01, 0.2));
        assert_eq!(c.kept, 2);
        let joined: Vec<bool> = {
            let mut v: Vec<(f64, bool)> = map.values().map(|p| (p.q, p.joined)).collect();
            v.sort_by(|x, y| x.0.total_cmp(&y.0));
            v.into_iter().map(|x| x.1).collect()
        };
        assert_eq!(joined, vec![true, true, false]);
        assert_eq!(out[0].psm_q_value, 0.001);
    }

    #[test]
    fn runs_sharing_a_spec_id_prefix_are_refused() {
        let inf = inference(&[("PEPTIDEK", "sp|P1|A")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let mut c = StudyCounts::default();
        let mut tally = GroupTally::default();
        let mut map = HashMap::new();
        study_rows(
            vec![run_row("a", 1, "PEPTIDEK")],
            &mut map,
            &groups,
            None,
            &mut tally,
            &mut c,
        )
        .unwrap();
        let mut r = run_row("b", 1, "PEPTIDEK");
        r.spec_id = "a/scan=2_2_1".into();
        let e = study_rows(vec![r], &mut map, &groups, None, &mut tally, &mut c).unwrap_err();
        assert!(e.contains("same prefix `a/`"), "{e}");
    }

    #[test]
    fn the_pep_threshold_applies_with_the_q_threshold() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("t.psms");
        std::fs::write(
            &p,
            "PSMId\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n\
             a/s_1_1\t3\t0.001\t0.01\tK.PEPK.A\tP1\n\
             a/s_2_1\t2\t0.002\t0.3\tK.PEPK.A\tP1\n\
             a/s_3_1\t1\t0.2\t0.5\tK.PEPK.A\tP1\n",
        )
        .unwrap();
        let paths = [p];
        assert_eq!(pooled_targets(&paths, 0.01, None).unwrap().0.len(), 2);
        let (kept, read) = pooled_targets(&paths, 0.01, Some(0.1)).unwrap();
        assert_eq!((kept.len(), read), (1, 3));
    }

    #[test]
    fn rows_link_to_the_group_of_their_bare_sequence() {
        let inf = inference(&[("PEPTIDEK", "sp|P1|A"), ("OTHERK", "sp|P2|B")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 1.0,
        };
        let mut map = pooled(&[("a/scan=1_1_1", 0.001, 0.01), ("a/scan=2_2_1", 0.001, 0.01)]);
        let rows = vec![
            run_row("a", 1, "PEPTIDEK[UNIMOD:737]"),
            run_row("a", 2, "UNSEENK"),
        ];
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(rows, &mut map, &groups, None, &mut tally, &mut c).unwrap();
        let g = out[0].group.as_ref().expect("grouped");
        assert_eq!(out[0].sequence, "PEPTIDEK");
        assert_eq!((g.anchor.as_str(), g.unique), ("sp|P1|A", true));
        assert!(out[1].group.is_none());
        assert_eq!((c.grouped, tally.no_group), (1, 1));
    }

    #[test]
    fn fallback_groups_rows_through_their_proteins() {
        let inf = inference(&[("PEPTIDEK", "sp|P1|A"), ("OTHERK", "sp|P2|B")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let fallback = Fallback::new(&inf, 0.01);
        let mut map = pooled(&[
            ("a/scan=1_1_1", 0.001, 0.01),
            ("a/scan=2_2_1", 0.001, 0.01),
            ("a/scan=3_3_1", 0.001, 0.01),
        ]);
        let mut unseen = run_row("a", 2, "UNSEENK");
        unseen.proteins = "XXX_sp|P9|Z;sp|P2|B".into();
        let mut lonely = run_row("a", 3, "LONELYK");
        lonely.proteins = "sp|P3|C".into();
        let rows = vec![run_row("a", 1, "PEPTIDEK"), unseen, lonely];
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(rows, &mut map, &groups, Some(&fallback), &mut tally, &mut c).unwrap();
        let g0 = out[0].group.as_ref().expect("by sequence");
        assert_eq!((g0.anchor.as_str(), g0.unique), ("sp|P1|A", true));
        let g1 = out[1].group.as_ref().expect("by its protein");
        assert_eq!((g1.anchor.as_str(), g1.unique), ("sp|P2|B", false));
        assert!(out[2].group.is_none(), "no passing group holds P3");
        assert_eq!(tally.counts[&1].total, 1);
        assert_eq!(tally.counts[&1].unique, 0);
        assert_eq!(tally.no_group, 1);
        assert_eq!((c.grouped, c.by_accession), (2, 1));
    }

    #[test]
    fn a_decoy_protein_does_not_stand_for_its_target_in_the_fallback() {
        let inf = inference(&[("PEPTIDEK", "sp|P1|A"), ("OTHERK", "sp|P2|B")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let fallback = Fallback::new(&inf, 0.01);
        let mut map = pooled(&[("a/scan=2_2_1", 0.001, 0.01)]);
        let mut row = run_row("a", 2, "UNSEENK");
        row.proteins = "XXX_sp|P1|A;sp|P2|B".into();
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(vec![row], &mut map, &groups, Some(&fallback), &mut tally, &mut c).unwrap();
        let g = out[0].group.as_ref().expect("through sp|P2|B");
        assert_eq!(g.anchor, "sp|P2|B");
    }

    #[test]
    fn without_fallback_a_row_of_an_unseen_sequence_has_no_group() {
        let inf = inference(&[("OTHERK", "sp|P2|B")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let mut map = pooled(&[("a/scan=2_2_1", 0.001, 0.01)]);
        let mut unseen = run_row("a", 2, "UNSEENK");
        unseen.proteins = "sp|P2|B".into();
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(vec![unseen], &mut map, &groups, None, &mut tally, &mut c).unwrap();
        assert!(out[0].group.is_none());
    }

    #[test]
    fn a_fallback_group_above_the_cut_is_not_used() {
        let mut inf = inference(&[("OTHERK", "sp|P2|B")]);
        inf.groups[0].q_value = 0.5;
        let f = Fallback::new(&inf, 0.01);
        assert!(f.group_of(&inf, "sp|P2|B").is_none());
    }

    #[test]
    fn an_ungrouped_row_is_a_feature_with_the_searchs_proteins() {
        let inf = inference(&[("OTHERK", "sp|P2|B")]);
        let groups = ProteinGroups {
            inf: &inf,
            max_q: 0.01,
        };
        let mut map = pooled(&[("a/scan=3_3_1", 0.001, 0.01)]);
        let mut lonely = run_row("a", 3, "GLNWLYK");
        lonely.proteins = "sp|P3|C;sp|P4|D".into();
        let mut tally = GroupTally::default();
        let mut c = StudyCounts::default();
        let out = study_rows(vec![lonely], &mut map, &groups, None, &mut tally, &mut c).unwrap();
        let f = feature_record(&out[0], Plex::Tmt6, 7).expect("an m/z");
        assert!(f.group.is_none());
        let accs: Vec<&str> = f.proteins.iter().map(|p| p.0.as_str()).collect();
        assert_eq!(accs, ["sp|P3|C", "sp|P4|D"]);
    }

    #[test]
    fn sdrf_channels_map_to_kit_order_with_reference_and_blank() {
        let text = "source name\tcharacteristics[biological replicate]\tcomment[label]\tcomment[data file]\n\
                    GIS\tpooled\tTMT126\tr1.raw\n\
                    S1\t1\tTMT127\tr1.raw\n\
                    x-blank\t1\tTMT131\tr1.raw\n";
        let mut d = crate::sdrf::parse_isobaric_design(text).unwrap();
        d.path = PathBuf::from("d.sdrf.tsv");
        let cols = run_design(Some(&d), "r1", Plex::Tmt6).unwrap();
        assert_eq!(cols.plex, Some(1));
        assert_eq!(cols.channels[0], Some(("GIS".into(), "reference")));
        assert_eq!(cols.channels[1], Some(("S1".into(), "sample")));
        assert_eq!(cols.channels[2], None);
        assert_eq!(cols.channels[5], Some(("x-blank".into(), "blank")));
        let e = run_design(Some(&d), "r2", Plex::Tmt6).unwrap_err();
        assert!(e.contains("no `comment[data file]` row"), "{e}");
        let e = run_design(Some(&d), "r1", Plex::Itraq4).unwrap_err();
        assert!(e.contains("does not have"), "{e}");
        let tmt10 = "source name\tcomment[label]\tcomment[data file]\nS\tTMT131\tr.raw\n";
        let d = crate::sdrf::parse_isobaric_design(tmt10).unwrap();
        let cols = run_design(Some(&d), "r", Plex::Tmt11).unwrap();
        assert_eq!(cols.channels[9], Some(("S".into(), "sample")));
    }

    #[test]
    fn peptidoform_mz_adds_unimod_and_mass_tags() {
        let plain = peptidoform_mz("PEPTIDEK", 2).unwrap();
        let tmt = peptidoform_mz("PEPTIDEK[UNIMOD:737]", 2).unwrap();
        assert!(
            (tmt - plain - 229.162932 / 2.0).abs() < 1e-4,
            "{plain} {tmt}"
        );
        let tag = peptidoform_mz("PEPTIDEK[+229.16293]", 2).unwrap();
        assert!((tag - tmt).abs() < 1e-4);
        assert!(peptidoform_mz("PEPTIDEK[NoSuchMod]", 2).is_none());
    }

    #[test]
    fn six_plex_labels_keep_their_reagents_in_a_larger_plex() {
        let mut sheet = "source name\tcomment[label]\tcomment[data file]".to_string();
        for c in 126..=131 {
            sheet.push_str(&format!("\nS{c}\tTMT{c}\tr.raw"));
        }
        let d = crate::sdrf::parse_isobaric_design(&sheet).unwrap();
        let cols = run_design(Some(&d), "r", Plex::Tmt11).unwrap();
        for c in Plex::Tmt6.channels() {
            let i = Plex::Tmt11.channels().iter().position(|k| k.mz == c.mz);
            let sample = (format!("S{}", c.name), "sample");
            assert_eq!(cols.channels[i.unwrap()], Some(sample), "{}", c.name);
        }
    }

    #[test]
    fn a_channel_that_six_plex_does_not_have_makes_plain_names_the_n_forms() {
        let sheet = "source name\tcomment[label]\tcomment[data file]\n\
                     S1\tTMT128\tr.raw\nS2\tTMT132\tr.raw";
        let d = crate::sdrf::parse_isobaric_design(sheet).unwrap();
        let cols = run_design(Some(&d), "r", Plex::Tmt16).unwrap();
        for (name, sample) in [("128N", "S1"), ("132N", "S2")] {
            let i = Plex::Tmt16.channels().iter().position(|c| c.name == name);
            let found = &cols.channels[i.unwrap()];
            assert_eq!(found, &Some((sample.to_string(), "sample")), "{name}");
        }
    }
}
