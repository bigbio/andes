//! The combiner of a strategy's stages: each stage's rescored PSMs (targets and decoys) are
//! joined to their spectrum and precursor error through the stage's PIN, merged per scan with the
//! multi-arm selection ([`super::arms::combine`]) and written as one PSM table.

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufWriter, Write};
use std::path::Path;

use model::mass::ISOTOPE;
use output::PercolatorPsm;

use super::arms::{self, ArmRow, Selection};

/// Parts per million in one.
const PPM: f64 = 1e6;

/// What a stage's rescored PSM carries beyond the fields the arm selection reads: the identity the
/// run's outputs report it by, and the two scores the final write and protein inference need.
pub(super) struct RowPsm {
    pub(super) id: String,
    pub(super) proteins: String,
    pub(super) score: Option<f64>,
    pub(super) pep: f64,
    /// The charge the PSM was matched at, in a run that reports entrapment estimates.
    pub(super) charge: Option<u8>,
}

/// The rescored rows of one stage.
pub(super) struct StageRows {
    pub(super) name: String,
    pub(super) rows: Vec<ArmRow>,
    /// The identity and scores of each row, in the order of `rows`.
    pub(super) ids: Vec<RowPsm>,
    /// What this stage and those before it accept together, once [`add_stage`] has counted it.
    pub(super) reached: Reached,
}

/// What a stage and those before it accept together.
#[derive(Default)]
pub(super) struct Reached {
    /// The selection the stage table reports, without its errors.
    pub(super) table: Option<Selection>,
    /// The PSMs accepted at the run's `--psm-fdr`.
    pub(super) accepted: usize,
}

impl StageRows {
    /// The stage with the charge of each row from `charges`, by PSM id.
    pub(super) fn with_charges(mut self, charges: &HashMap<String, u8>) -> Self {
        for psm in &mut self.ids {
            psm.charge = charges.get(&psm.id).copied();
        }
        self
    }

    /// The target PSMs the stage accepts at `fdr`, each by its [`psm_mark`].
    pub(super) fn accepted_marks(&self, fdr: f64) -> HashSet<(usize, u64)> {
        self.rows
            .iter()
            .filter(|row| row.is_target && row.q <= fdr)
            .map(psm_mark)
            .collect()
    }

    fn retain(&mut self, needed: &[bool]) {
        let mut flags = needed.iter();
        self.rows.retain(|_| flags.next().is_some_and(|&n| n));
        let mut flags = needed.iter();
        self.ids.retain(|_| flags.next().is_some_and(|&n| n));
        self.rows.shrink_to_fit();
        self.ids.shrink_to_fit();
    }
}

/// What tells a PSM from the others of every stage: its precursor and a hash of its peptidoform.
pub(super) fn psm_mark(row: &ArmRow) -> (usize, u64) {
    (row.scan, model::hash::fnv1a64(row.peptide.bytes()))
}

/// The rows of each stage, as the selection reads them.
pub(super) fn row_sets(stages: &[StageRows]) -> Vec<&[ArmRow]> {
    stages.iter().map(|s| s.rows.as_slice()).collect()
}

/// Adds `stage` to `stages`: counts what they accept together at the stage table's FDR and at the
/// run's, then drops the rows of every stage that no later step reads ([`arms::needed`]), so that
/// what the stages hold follows the precursors of the run and not the number of stages.
pub(super) fn add_stage(
    stages: &mut Vec<StageRows>,
    mut stage: StageRows,
    (table_fdr, fdr): (f64, f64),
) {
    let mut sets = row_sets(stages);
    sets.push(&stage.rows);
    let reached = Reached {
        table: Some(Selection {
            errors_ppm: Vec::new(),
            ..arms::select(&sets, table_fdr)
        }),
        accepted: arms::select(&sets, fdr).accepted,
    };
    let needed = arms::needed(&sets);
    stage.reached = reached;
    stages.push(stage);
    for (stage, needed) in stages.iter_mut().zip(&needed) {
        stage.retain(needed);
    }
}

/// The line that opens a combined table, followed by the run's `--psm-fdr`: the estimates in the
/// table hold up to that cutoff and no further.
pub(super) const CUTOFF_LINE: &str = "#psm-fdr\t";

/// The most isotope spacings a stage's experimental mass may be moved by (the monoisotopic
/// correction of the open stage) and still be the precursor of the same spectrum in another stage.
const MAX_ISOTOPE_SHIFT: f64 = 4.0;

/// How far from a whole number of isotope spacings two experimental masses of one precursor may
/// be, in Da.
const ISOTOPE_SHIFT_TOLERANCE_DA: f64 = 0.02;

/// A precursor seen so far in a spectrum: its experimental mass, number and the stage that
/// first wrote it.
struct Seen {
    mass: f64,
    number: usize,
    stage: String,
}

/// Numbers the precursors of every stage: a precursor has the same number in all stages. A
/// precursor is a spectrum and an experimental mass; the mass of another stage that differs by
/// whole isotope spacings, as the open stage's monoisotopic correction writes it, is the same
/// precursor. Within one stage only equal masses are, so co-isolated precursors of one spectrum
/// stay apart.
#[derive(Default)]
pub(super) struct Scans {
    seen: HashMap<String, Vec<Seen>>,
    count: usize,
}

impl Scans {
    /// The spectra the precursors `numbers` are of.
    pub(super) fn spectra_of(&self, numbers: &HashSet<usize>) -> HashSet<String> {
        self.seen
            .iter()
            .filter(|(_, seen)| seen.iter().any(|s| numbers.contains(&s.number)))
            .map(|(spectrum, _)| spectrum.clone())
            .collect()
    }

    /// The spectrum of each precursor, by the precursor's number.
    pub(super) fn by_number(&self) -> HashMap<usize, &str> {
        self.seen
            .iter()
            .flat_map(|(spectrum, seen)| seen.iter().map(move |s| (s.number, spectrum.as_str())))
            .collect()
    }

    pub(super) fn number(&mut self, spectrum: &str, exp_mass: f64, stage: &str) -> usize {
        let seen = self.seen.entry(spectrum.to_string()).or_default();
        let equal = |s: &Seen| exp_mass == s.mass;
        let close =
            |s: &Seen| s.stage != stage && (exp_mass - s.mass).abs() <= ISOTOPE_SHIFT_TOLERANCE_DA;
        let moved = |s: &Seen| {
            let shifts = (exp_mass - s.mass) / ISOTOPE;
            let whole = shifts.round();
            s.stage != stage
                && whole != 0.0
                && whole.abs() <= MAX_ISOTOPE_SHIFT
                && (shifts - whole).abs() * ISOTOPE <= ISOTOPE_SHIFT_TOLERANCE_DA
        };
        if let Some(s) = seen.iter().find(|s| equal(s)) {
            return s.number;
        }
        if let Some(s) = seen.iter().find(|s| close(s)) {
            return s.number;
        }
        if let Some(s) = seen.iter().find(|s| moved(s)) {
            return s.number;
        }
        let number = self.count;
        self.count += 1;
        seen.push(Seen {
            mass: exp_mass,
            number,
            stage: stage.to_string(),
        });
        number
    }
}

/// The spectrum of a PIN row: its run and scan number, which no rank or row suffix changes.
/// Without a run in the SpecId (an MGF without a file prefix) the SpecId up to its scan number
/// ([`spectrum_key`]).
pub(super) fn spectrum_of(spec_id: &str, run: &str, scan: &str) -> String {
    if run.is_empty() {
        spectrum_key(spec_id, scan).to_string()
    } else {
        format!("{run}\t{scan}")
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

/// The precursor mass error in ppm after the isotope offset.
pub(super) fn error_ppm(exp_mass: f64, calc_mass: f64, isotope: f64) -> f64 {
    (exp_mass - isotope * ISOTOPE - calc_mass) / calc_mass * PPM
}

/// What the combiner reads of a PIN row.
struct PinRow {
    spectrum: String,
    exp_mass: f64,
    error_ppm: f64,
}

/// The spectrum, experimental mass and precursor error of each PIN row whose SpecId is in
/// `wanted`.
fn pin_rows(pin: &Path, wanted: &HashSet<&str>) -> Result<HashMap<String, PinRow>, String> {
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
    let (id_col, scan_col, exp_col, calc_col, iso_col, run_col) = (
        column("SpecId")?,
        column("ScanNr")?,
        column("ExpMass")?,
        column("CalcMass")?,
        column("isotope_error")?,
        column("FileName")?,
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
        let run = fields.get(run_col).copied().unwrap_or_default();
        out.insert(
            id.to_string(),
            PinRow {
                spectrum: spectrum_of(id, run, scan),
                exp_mass: exp,
                error_ppm: error_ppm(exp, calc, iso),
            },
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
        let Some(row) = joined.get(&p.psm_id) else {
            return Err(format!(
                "stage {name}: the rescored PSM {} is not in {}",
                p.psm_id,
                pin.display()
            ));
        };
        rows.push(ArmRow {
            scan: scans.number(&row.spectrum, row.exp_mass, name),
            q: p.q_value,
            is_target,
            peptide: p.peptide.clone(),
            error_ppm: row.error_ppm,
            accept_q: 0.0,
        });
        ids.push(RowPsm {
            id: p.psm_id.clone(),
            proteins: p.proteins.clone(),
            score: p.score,
            pep: p.pep,
            charge: None,
        });
    }
    Ok(StageRows {
        name: name.to_string(),
        rows,
        ids,
        reached: Reached::default(),
    })
}

/// The winners of a combined table and how many of them are targets at a combined q-value within
/// the run's `--psm-fdr`.
pub(super) struct Combined {
    pub(super) kept: Vec<(arms::Winner, f64)>,
    pub(super) accepted: usize,
}

/// Writes the combined PSMs of `stages` to `path`: the winners, best first, with the stage that
/// won, whether another stage explains the precursor with a different sequence (`Conflict`), the
/// q-value in the winning stage and the combined q-value. Returns the winners, so that the run's
/// own outputs are written from the same selection rather than a second one.
pub(super) fn write_combined(
    path: &Path,
    stages: &[StageRows],
    fdr: f64,
) -> Result<Combined, String> {
    let (kept, _) = arms::combine(&row_sets(stages), fdr);
    let cannot = |e: std::io::Error| format!("cannot write {}: {e}", path.display());
    let mut out = BufWriter::new(std::fs::File::create(path).map_err(cannot)?);
    writeln!(out, "{CUTOFF_LINE}{fdr}").map_err(cannot)?;
    writeln!(
        out,
        "PSMId\tStage\tLabel\tConflict\tstage-q-value\tq-value\tpeptide\tproteinIds"
    )
    .map_err(cannot)?;
    let mut accepted = 0usize;
    for (w, q) in &kept {
        let stage = &stages[w.arm];
        let row = &stage.rows[w.row];
        let psm = &stage.ids[w.row];
        if w.is_target && *q <= fdr {
            accepted += 1;
        }
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{q}\t{}\t{}",
            psm.id,
            stage.name,
            if w.is_target { 1 } else { -1 },
            u8::from(w.conflict),
            row.q,
            row.peptide,
            psm.proteins
        )
        .map_err(cannot)?;
    }
    out.flush().map_err(cannot)?;
    Ok(Combined { kept, accepted })
}

#[cfg(test)]
#[path = "tests/combine.rs"]
mod tests;
