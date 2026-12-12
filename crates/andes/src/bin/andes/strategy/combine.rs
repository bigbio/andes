//! The combiner of a strategy's stages: each stage's rescored PSMs (targets and decoys) are
//! joined to their spectrum and precursor error through the stage's PIN, merged per scan with the
//! multi-arm selection ([`super::arms::combine`]) and written as one PSM table.

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use model::mass::ISOTOPE;
use output::PercolatorPsm;

use super::arms::{self, ArmRow};

/// Parts per million in one.
const PPM: f64 = 1e6;

/// The rescored rows of one stage.
pub(super) struct StageRows {
    pub(super) name: String,
    pub(super) rows: Vec<ArmRow>,
    /// The PSMId and the proteins of each row, in the order of `rows`.
    pub(super) ids: Vec<(String, String)>,
}

/// Numbers the precursors ([`precursor_key`]) of every stage: a precursor has the same number in
/// all stages.
#[derive(Default)]
pub(super) struct Scans {
    numbers: HashMap<String, usize>,
}

impl Scans {
    fn number(&mut self, key: &str) -> usize {
        let next = self.numbers.len();
        *self.numbers.entry(key.to_string()).or_insert(next)
    }
}

/// The spectrum of a PIN SpecId: the SpecId up to its scan number, without the rank and row
/// suffixes (`<title>_<scan>_<rank>[_<row>]`): the first `_<scan>_` followed by one or two
/// numeric fields only, so a rank or row equal to the scan number is not taken for it.
pub(super) fn spectrum_key<'a>(spec_id: &'a str, scan: &str) -> &'a str {
    let marker = format!("_{scan}_");
    let suffix_fields = |rest: &str| {
        let fields: Vec<&str> = rest.split('_').collect();
        fields.len() <= 2
            && fields
                .iter()
                .all(|f| !f.is_empty() && f.bytes().all(|b| b.is_ascii_digit()))
    };
    spec_id
        .match_indices('_')
        .map(|(at, _)| at)
        .filter(|&at| spec_id[at..].starts_with(&marker))
        .find(|&at| suffix_fields(&spec_id[at + marker.len()..]))
        .map_or(spec_id, |at| &spec_id[..at + 1 + scan.len()])
}

/// The precursor a PIN row explains: its spectrum and its experimental mass as the PIN writes
/// it. Co-isolated precursors of one spectrum (`--chimeric`) and the charge states of one
/// precursor are different precursors, as in the rescorer's target-decoy competition, which
/// keeps one row per scan and experimental mass.
pub(super) fn precursor_key(spectrum: &str, exp_mass: &str) -> String {
    format!("{spectrum}\t{exp_mass}")
}

/// The precursor mass error in ppm after the isotope offset.
pub(super) fn error_ppm(exp_mass: f64, calc_mass: f64, isotope: f64) -> f64 {
    (exp_mass - isotope * ISOTOPE - calc_mass) / calc_mass * PPM
}

/// The spectrum key and precursor error of each PIN row whose SpecId is in `wanted`.
fn pin_rows(pin: &Path, wanted: &HashSet<&str>) -> Result<HashMap<String, (String, f64)>, String> {
    let cannot = |e: std::io::Error| format!("cannot read {}: {e}", pin.display());
    let file = std::fs::File::open(pin).map_err(cannot)?;
    let mut lines = std::io::BufReader::new(file).lines();
    let header = lines
        .next()
        .ok_or_else(|| format!("{} is empty", pin.display()))?
        .map_err(cannot)?;
    let column = |name: &str| {
        header
            .split('\t')
            .position(|c| c == name)
            .ok_or_else(|| format!("{} has no {name} column", pin.display()))
    };
    let (id_col, scan_col, exp_col, calc_col, iso_col) = (
        column("SpecId")?,
        column("ScanNr")?,
        column("ExpMass")?,
        column("CalcMass")?,
        column("isotope_error")?,
    );
    let mut out = HashMap::with_capacity(wanted.len());
    for line in lines {
        let line = line.map_err(cannot)?;
        let fields: Vec<&str> = line.split('\t').collect();
        let Some(&id) = fields.get(id_col) else {
            continue;
        };
        if !wanted.contains(id) {
            continue;
        }
        let number = |col: usize| fields.get(col).and_then(|v| v.parse::<f64>().ok());
        let (Some(scan), Some(exp), Some(calc), Some(iso)) = (
            fields.get(scan_col),
            number(exp_col),
            number(calc_col),
            number(iso_col),
        ) else {
            return Err(format!("{}: a malformed row for {id}", pin.display()));
        };
        out.insert(
            id.to_string(),
            (
                precursor_key(spectrum_key(id, scan), fields[exp_col]),
                error_ppm(exp, calc, iso),
            ),
        );
    }
    Ok(out)
}

/// The rows of the stage `name` whose PIN is `pin`, from its rescored targets and decoys.
pub(super) fn stage_rows(
    name: &str,
    pin: &Path,
    (targets, decoys): (
        &HashMap<String, PercolatorPsm>,
        &HashMap<String, PercolatorPsm>,
    ),
    scans: &mut Scans,
) -> Result<StageRows, String> {
    let wanted: HashSet<&str> = targets
        .keys()
        .chain(decoys.keys())
        .map(String::as_str)
        .collect();
    let joined = pin_rows(pin, &wanted)?;
    let mut ordered: Vec<(&PercolatorPsm, bool)> = targets
        .values()
        .map(|p| (p, true))
        .chain(decoys.values().map(|p| (p, false)))
        .collect();
    ordered.sort_by(|a, b| a.0.psm_id.cmp(&b.0.psm_id));
    let mut rows = Vec::with_capacity(ordered.len());
    let mut ids = Vec::with_capacity(ordered.len());
    for (p, is_target) in ordered {
        let Some((key, error)) = joined.get(&p.psm_id) else {
            return Err(format!(
                "stage {name}: the rescored PSM {} is not in {}",
                p.psm_id,
                pin.display()
            ));
        };
        rows.push(ArmRow {
            scan: scans.number(key),
            q: p.q_value,
            is_target,
            peptide: p.peptide.clone(),
            error_ppm: *error,
            accept_q: 0.0,
        });
        ids.push((p.psm_id.clone(), p.proteins.clone()));
    }
    Ok(StageRows {
        name: name.to_string(),
        rows,
        ids,
    })
}

/// Writes the combined PSMs of `stages` to `path`: the winners, best first, with the stage that
/// won, whether another stage explains the precursor with a different sequence (`Conflict`), the
/// q-value in the winning stage and the combined q-value. Returns the
/// number of targets at a combined q-value <= `fdr`.
pub(super) fn write_combined(path: &Path, stages: &[StageRows], fdr: f64) -> Result<usize, String> {
    let sets: Vec<&[ArmRow]> = stages.iter().map(|s| s.rows.as_slice()).collect();
    let (kept, _) = arms::combine(&sets);
    let cannot = |e: std::io::Error| format!("cannot write {}: {e}", path.display());
    let mut out = BufWriter::new(std::fs::File::create(path).map_err(cannot)?);
    writeln!(
        out,
        "PSMId\tStage\tLabel\tConflict\tstage-q-value\tq-value\tpeptide\tproteinIds"
    )
    .map_err(cannot)?;
    let mut accepted = 0usize;
    for (w, q) in &kept {
        let stage = &stages[w.arm];
        let row = &stage.rows[w.row];
        let (id, proteins) = &stage.ids[w.row];
        if w.is_target && *q <= fdr {
            accepted += 1;
        }
        writeln!(
            out,
            "{id}\t{}\t{}\t{}\t{}\t{q}\t{}\t{proteins}",
            stage.name,
            if w.is_target { 1 } else { -1 },
            u8::from(w.conflict),
            row.q,
            row.peptide
        )
        .map_err(cannot)?;
    }
    out.flush().map_err(cannot)?;
    Ok(accepted)
}

#[cfg(test)]
#[path = "tests/combine.rs"]
mod tests;
