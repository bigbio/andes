use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use input::IsobaricLabel;
use model::activation::ActivationMethod;
use model::modification::Modification;
use model::unimod::UnimodMod;

use crate::params::sources::{ParamSources, Source};

mod sites;

#[derive(Debug, Clone, PartialEq)]
pub enum Quant {
    Lfq,
    Isobaric(String),
    Label(String),
}

/// How the instrument chose the precursors it fragmented.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Acquisition {
    Dda,
    Dia,
}

#[derive(Debug, Clone, Default)]
pub struct SdrfSettings {
    pub path: PathBuf,
    pub data_files: Vec<PathBuf>,
    /// The file names the SDRF gives, in the order of `data_files` (which may be a converted
    /// copy found next to the SDRF instead).
    pub data_names: Vec<String>,
    pub enzyme: Option<String>,
    pub precursor_tol: Option<String>,
    pub fragment_tol: Option<String>,
    pub fixed_mods: Option<Vec<String>>,
    pub variable_mods: Option<Vec<String>>,
    /// The modification columns are there but name nothing, so the lists above are `None`.
    pub unknown_mods: bool,
    /// What the modification cells say that the lists do not follow, each with whether its
    /// modification is a fixed one.
    pub mod_notes: Vec<(bool, String)>,
    pub quant: Option<Quant>,
    /// Why the label column gives no quantification; `quant` is then `None`. An error unless the
    /// quantification is set elsewhere.
    pub unread_labels: Option<String>,
    /// The files of each isobaric tag, when the channels of the files need more than one.
    pub mixed_kits: Option<String>,
    pub dissociation: Option<ActivationMethod>,
    pub xl: Vec<String>,
    /// The `comment[proteomics data acquisition method]` of the rows; `None` when the column
    /// is absent or names neither data-dependent nor data-independent acquisition.
    pub acquisition: Option<Acquisition>,
    /// The number of SDRF rows these settings come from.
    pub rows: usize,
    /// The cross-linkers each input file's rows declare: the file name the SDRF first gives
    /// for it and the linkers, in the order the files first appear. Files are told apart by
    /// the stem of their path, the key [`apply`] matches `--spectrum` inputs to the SDRF by, so
    /// rows that name one input twice, as a raw file and its converted copy, are one file
    /// whether or not the files lie next to the SDRF.
    pub xl_files: Vec<(String, Vec<xl::crosslinker::Crosslinker>)>,
}

const DATA_FILE: &str = "comment[data file]";
const CLEAVAGE: &str = "comment[cleavage agent details]";
const MODS: &str = "comment[modification parameters]";
const PRECURSOR_TOL: &str = "comment[precursor mass tolerance]";
const FRAGMENT_TOL: &str = "comment[fragment mass tolerance]";
const LABEL: &str = "comment[label]";
const DISSOCIATION: &str = "comment[dissociation method]";
const XL: &str = "comment[cross-linker]";
const ACQUISITION: &str = "comment[proteomics data acquisition method]";

pub fn read(path: &Path) -> Result<SdrfSettings, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("--sdrf: cannot read {}: {e}", path.display()))?;
    let dir = path.parent().unwrap_or_else(|| Path::new("."));
    parse(&text, dir)
        .map(|mut s| {
            s.path = path.to_path_buf();
            s
        })
        .map_err(|e| format!("--sdrf {}: {e}", path.display()))
}

pub fn parse(text: &str, dir: &Path) -> Result<SdrfSettings, String> {
    settings_of(&parse_rows(text)?, dir)
}

/// The SDRF's rows split into groups that agree on every setting andes reads, one
/// [`SdrfSettings`] per group, in the order each group's first row appears. A file whose
/// rows all agree gives one group, the same settings [`parse`] gives.
pub fn split(text: &str, dir: &Path) -> Result<Vec<SdrfSettings>, String> {
    let mut groups: Vec<(Vec<String>, Vec<RowSettings>)> = Vec::new();
    for row in parse_rows(text)? {
        let key: Vec<String> = SETTINGS.iter().map(|(_, k)| k(&row)).collect();
        match groups.iter_mut().find(|(k, _)| *k == key) {
            Some((_, rows)) => rows.push(row),
            None => groups.push((key, vec![row])),
        }
    }
    groups
        .iter()
        .map(|(_, rows)| settings_of(rows, dir))
        .collect()
}

type SettingKey = fn(&RowSettings) -> String;

/// The settings every row of one andes run must share: the SDRF column and the row's value.
const SETTINGS: [(&str, SettingKey); 7] = [
    (CLEAVAGE, |r| r.enzymes.join(",")),
    (MODS, |r| {
        if r.listed == Listed::Unknown {
            return NOT_AVAILABLE.to_string();
        }
        let mut m: Vec<String> = r.mods.iter().map(|m| m.key()).collect();
        m.sort();
        m.join(", ")
    }),
    (PRECURSOR_TOL, |r| r.precursor_tol.clone().unwrap_or_default()),
    (DISSOCIATION, |r| r.dissociation.clone().unwrap_or_default()),
    (LABEL, |r| r.label.as_deref().map(label_kind).unwrap_or("").to_string()),
    (XL, |r| r.xl.join("; ")),
    (ACQUISITION, |r| match r.acquisition {
        Some(Acquisition::Dda) => "dda".into(),
        Some(Acquisition::Dia) => "dia".into(),
        None => String::new(),
    }),
];

const NOT_AVAILABLE: &str = "not available";
const NOT_APPLICABLE: &str = "not applicable";

/// What the modification columns of a row say.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Listed {
    /// The file has no modification column.
    NoColumn,
    /// Every cell is empty or `not available`: the modifications are not known.
    Unknown,
    /// At least one modification, or `not applicable` for none.
    Complete,
}

impl Listed {
    fn of(cells: &[&str], any: bool) -> Self {
        let says = |what: &str| cells.iter().any(|c| c.trim().eq_ignore_ascii_case(what));
        if cells.is_empty() {
            Listed::NoColumn
        } else if any || (says(NOT_APPLICABLE) && !says(NOT_AVAILABLE)) {
            Listed::Complete
        } else {
            Listed::Unknown
        }
    }
}

fn parse_rows(text: &str) -> Result<Vec<RowSettings>, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header: Vec<String> = lines
        .next()
        .ok_or("empty file")?
        .split('\t')
        .map(norm_header)
        .collect();
    let cols = |name: &str| -> Vec<usize> {
        header
            .iter()
            .enumerate()
            .filter(|(_, h)| h.as_str() == name)
            .map(|(i, _)| i)
            .collect()
    };
    let data_col = *cols(DATA_FILE)
        .first()
        .ok_or_else(|| format!("no `{DATA_FILE}` column"))?;
    let (cleave, mods) = (cols(CLEAVAGE), cols(MODS));
    let (ptol, ftol) = (cols(PRECURSOR_TOL), cols(FRAGMENT_TOL));
    let (label_col, diss) = (cols(LABEL), cols(DISSOCIATION));
    let (xl_col, acq) = (cols(XL), cols(ACQUISITION));

    let mut rows: Vec<RowSettings> = Vec::new();
    for (n, line) in lines.enumerate() {
        let cells: Vec<&str> = line.split('\t').collect();
        if cells.len() != header.len() {
            return Err(format!(
                "row {} has {} fields, the header {}",
                n + 2,
                cells.len(),
                header.len()
            ));
        }
        let cell = |i: usize| value(cells[i]);
        let at = |e: String| format!("row {}: {e}", n + 2);
        let file = cell(data_col).ok_or_else(|| format!("row {}: no data file", n + 2))?;
        let mut enzymes = Vec::new();
        for &i in &cleave {
            if let Some(v) = cell(i) {
                let e = enzyme_of(&v).map_err(at)?;
                if !enzymes.contains(&e) {
                    enzymes.push(e);
                }
            }
        }
        let mut row_mods = Vec::new();
        for &i in &mods {
            if let Some(v) = cell(i) {
                row_mods.extend(ModParam::parse(&v).map_err(at)?);
            }
        }
        let mod_cells: Vec<&str> = mods.iter().map(|&i| cells[i]).collect();
        rows.push(RowSettings {
            file,
            enzymes,
            listed: Listed::of(&mod_cells, !row_mods.is_empty()),
            mods: row_mods,
            precursor_tol: ptol
                .first()
                .and_then(|&i| cell(i))
                .map(|v| tolerance(&v))
                .transpose()?,
            fragment_tol: ftol.first().and_then(|&i| cell(i)),
            label: label_col
                .first()
                .and_then(|&i| cell(i))
                .map(|v| nt(&v).map_err(|e| at(format!("`{LABEL}` {e}"))))
                .transpose()?,
            dissociation: diss
                .first()
                .and_then(|&i| cell(i))
                .map(|v| nt(&v).map_err(|e| at(format!("`{DISSOCIATION}` {e}"))))
                .transpose()?,
            xl: xl_col.iter().filter_map(|&i| cell(i)).collect(),
            acquisition: acq
                .first()
                .and_then(|&i| cell(i))
                .map(|v| acquisition_of(&v).map_err(|e| at(format!("`{ACQUISITION}` {e}"))))
                .transpose()?
                .flatten(),
        });
    }
    if rows.is_empty() {
        return Err("no data rows".into());
    }
    Ok(rows)
}

fn settings_of(rows: &[RowSettings], dir: &Path) -> Result<SdrfSettings, String> {
    for (column, key) in &SETTINGS[..5] {
        agree(rows, column, key)?;
    }
    let mut linkers: Vec<String> = Vec::new();
    for v in rows.iter().flat_map(|r| r.xl.iter()) {
        if !linkers.contains(v) {
            xl::spec::from_sdrf(v, model::unimod::bundled())
                .map_err(|e| format!("`{XL}`: {e}"))?;
            linkers.push(v.clone());
        }
    }
    if !linkers.is_empty() && rows.iter().any(|r| r.xl.is_empty()) {
        return Err(format!(
            "`{XL}` is set for some files and not others; split the SDRF into crosslinked and \
             linear runs"
        ));
    }

    let first = &rows[0];
    let mut data_files: Vec<PathBuf> = Vec::new();
    let mut data_names: Vec<String> = Vec::new();
    let mut xl_files: Vec<(String, Vec<xl::crosslinker::Crosslinker>)> = Vec::new();
    let mut xl_stems: Vec<std::ffi::OsString> = Vec::new();
    for r in rows {
        let p = resolve_data_file(dir, &r.file);
        let stem = p.file_stem().unwrap_or(p.as_os_str()).to_os_string();
        if !data_files.contains(&p) {
            data_files.push(p);
            data_names.push(r.file.clone());
        }
        let file = match xl_stems.iter().position(|f| *f == stem) {
            Some(i) => i,
            None => {
                xl_stems.push(stem);
                xl_files.push((r.file.clone(), Vec::new()));
                xl_stems.len() - 1
            }
        };
        for v in &r.xl {
            let x = xl::spec::from_sdrf(v, model::unimod::bundled())
                .map_err(|e| format!("`{XL}`: {e}"))?;
            let forms = &mut xl_files[file].1;
            if !forms.iter().any(|f| f.name.eq_ignore_ascii_case(&x.name)) {
                forms.push(x);
            }
        }
    }
    let labels: BTreeSet<String> = rows.iter().filter_map(|r| r.label.clone()).collect();
    let (quant, unread_labels) = match quant_of(&labels, &first.mods) {
        Ok(quant) => (quant, None),
        Err(why) => (None, Some(why)),
    };
    let mixed_kits = match &quant {
        Some(Quant::Isobaric(plex)) => mixed_kits(rows, plex),
        _ => None,
    };
    let labelled_by_mods = matches!(
        first.label.as_deref().map(label_kind),
        Some("silac" | "dimethyl")
    );
    let searched = |m: &&ModParam| !labelled_by_mods || !m.is_label_channel();
    let (fixed_mods, variable_mods) = if first.listed != Listed::Complete {
        (None, None)
    } else {
        let list = |fixed: bool| -> Result<Vec<String>, String> {
            let mut items = Vec::new();
            for m in first.mods.iter().filter(searched) {
                let item = m.item()?;
                if m.fixed == fixed && !items.contains(&item) {
                    items.push(item);
                }
            }
            Ok(items)
        };
        (Some(list(true)?), Some(list(false)?))
    };
    let mut mod_notes: Vec<(bool, String)> = Vec::new();
    for m in rows.iter().flat_map(|r| &r.mods) {
        for note in m.notes.iter().map(|n| (m.fixed, n.clone())) {
            if !mod_notes.contains(&note) {
                mod_notes.push(note);
            }
        }
    }
    Ok(SdrfSettings {
        path: PathBuf::new(),
        data_files,
        data_names,
        enzyme: (!first.enzymes.is_empty()).then(|| first.enzymes.join(",")),
        precursor_tol: first.precursor_tol.clone(),
        fragment_tol: first.fragment_tol.clone(),
        fixed_mods,
        variable_mods,
        unknown_mods: first.listed == Listed::Unknown,
        mod_notes,
        quant,
        unread_labels,
        mixed_kits,
        dissociation: first.dissociation.as_deref().and_then(dissociation_of),
        xl: linkers,
        acquisition: first.acquisition,
        rows: rows.len(),
        xl_files,
    })
}

/// The files of each isobaric tag, when one tag does not have the channels of every file: all are
/// searched with that of `plex`, the kit that holds every channel of the sheet.
fn mixed_kits(rows: &[RowSettings], plex: &str) -> Option<String> {
    let mut channels: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
    for r in rows {
        channels.entry(&r.file).or_default().extend(r.label.clone());
    }
    let mut files: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    for (file, labels) in &channels {
        if let Ok(Some(Quant::Isobaric(p))) = quant_of(labels, &[]) {
            let kit = crate::search::isobaric_label_of_plex(quant::Plex::parse(&p).ok()?);
            files.entry(kit.tag().0).or_default().push(file.to_string());
        }
    }
    let list: Vec<String> = files
        .iter()
        .map(|(tag, files)| format!("{tag}: {}", crate::tag::some_of(files)))
        .collect();
    (list.len() > 1).then(|| {
        format!(
            "the channels of the files in `{LABEL}` are those of different tags ({}), but all \
             files are searched and quantified as {plex}; if they were labelled with different \
             kits, split the SDRF by kit",
            list.join("; ")
        )
    })
}

const SPECTRUM_EXTENSIONS: &[&str] = &["mzML", "mzml", "raw", "d", "mgf"];

fn resolve_data_file(dir: &Path, file: &str) -> PathBuf {
    let p = dir.join(file);
    if p.exists() {
        return p;
    }
    SPECTRUM_EXTENSIONS
        .iter()
        .map(|ext| p.with_extension(ext))
        .find(|c| c.exists())
        .unwrap_or(p)
}

struct RowSettings {
    file: String,
    enzymes: Vec<String>,
    listed: Listed,
    mods: Vec<ModParam>,
    precursor_tol: Option<String>,
    fragment_tol: Option<String>,
    label: Option<String>,
    dissociation: Option<String>,
    xl: Vec<String>,
    acquisition: Option<Acquisition>,
}

fn agree(
    rows: &[RowSettings],
    column: &str,
    key: impl Fn(&RowSettings) -> String,
) -> Result<(), String> {
    let first = key(&rows[0]);
    if let Some(r) = rows.iter().find(|r| key(r) != first) {
        let show = |s: &str| {
            if s.is_empty() {
                "(none)".to_string()
            } else {
                s.to_string()
            }
        };
        return Err(format!(
            "`{column}` differs between files: {} has {}, {} has {}; one andes run searches every \
             file with one setting, so split the SDRF by setting",
            rows[0].file,
            show(&first),
            r.file,
            show(&key(r))
        ));
    }
    Ok(())
}

pub(crate) fn norm_header(h: &str) -> String {
    let h = h.trim().to_ascii_lowercase();
    let h = h.split_whitespace().collect::<Vec<_>>().join(" ");
    h.replace(" [", "[").replace("[ ", "[").replace(" ]", "]")
}

fn value(cell: &str) -> Option<String> {
    let v = cell.trim();
    let absent = v.is_empty()
        || v.eq_ignore_ascii_case(NOT_AVAILABLE)
        || v.eq_ignore_ascii_case(NOT_APPLICABLE);
    (!absent).then(|| v.to_string())
}

/// The `KEY=value` pairs of an SDRF cell. A key given twice is an error: the cell holds two
/// terms (`NT=Trypsin/P;AC=MS:1001313;NT=Lys-C;AC=MS:1001309`), and each needs its own
/// repeated column; reading only one of them would search with the wrong settings.
#[allow(
    clippy::collapsible_match,
    reason = "a guard that inserts would hide the side effect; the insert stays in the arm body"
)]
fn key_values(v: &str) -> Result<BTreeMap<String, String>, String> {
    let mut out = BTreeMap::new();
    for part in v.split(';') {
        match part.split_once('=') {
            Some((k, val)) => {
                let key = k.trim().to_ascii_uppercase();
                if out.insert(key.clone(), val.trim().to_string()).is_some() {
                    return Err(format!(
                        "`{v}`: {key}= appears twice in one cell; give each term its own \
                         column (repeat the column header)"
                    ));
                }
            }
            None if !part.trim().is_empty() => {
                if out.insert("NT".to_string(), part.trim().to_string()).is_some() {
                    return Err(format!(
                        "`{v}`: two terms in one cell; give each term its own column (repeat \
                         the column header)"
                    ));
                }
            }
            None => {}
        }
    }
    Ok(out)
}

fn nt(v: &str) -> Result<String, String> {
    Ok(key_values(v)?
        .remove("NT")
        .unwrap_or_else(|| v.trim().to_string()))
}

fn enzyme_of(v: &str) -> Result<String, String> {
    let given = nt(v).map_err(|e| format!("`{CLEAVAGE}` {e}"))?;
    let name = given.to_ascii_lowercase();
    let andes = match name.as_str() {
        "trypsin" | "trypsin/p" => "trypsin",
        "lys-c" | "lys-c/p" | "lysc" | "endoproteinase lys-c" => "lysc",
        "lys-n" | "lysn" => "lysn",
        "asp-n" | "asp-n/b" | "aspn" | "asp-n_ambic" => "aspn",
        "glu-c" | "gluc" | "glutamyl endopeptidase" | "v8-de" | "v8-e" => "gluc",
        "chymotrypsin" | "chymotrypsin/p" => "chymotrypsin",
        "arg-c" | "arg-c/p" | "argc" => "argc",
        "alpha-lytic protease" | "alpha-lp" | "alp" => "alphalp",
        "unspecific cleavage" | "nonspecific" | "non-specific" => "nonspecific",
        "no cleavage" | "nocleavage" => "nocleavage",
        _ => {
            return Err(format!(
                "`{CLEAVAGE}`: protease `{given}` has no andes equivalent; give --enzyme"
            ))
        }
    };
    Ok(andes.to_string())
}

fn tolerance(v: &str) -> Result<String, String> {
    let lower = v.trim().to_ascii_lowercase();
    for (unit, scale, out) in [("ppm", 1.0, "ppm"), ("mmu", 0.001, "da"), ("da", 1.0, "da")] {
        if let Some(num) = lower.strip_suffix(unit) {
            let x: f64 = num
                .trim()
                .parse()
                .map_err(|_| format!("tolerance `{v}`: `{}` is not a number", num.trim()))?;
            return Ok(format!("{}{out}", x * scale));
        }
    }
    Err(format!(
        "tolerance `{v}`: expected a value in ppm, Da or mmu"
    ))
}

#[derive(Debug, Clone, PartialEq)]
struct ModParam {
    names: Vec<String>,
    fixed: bool,
    position: &'static str,
    residues: String,
    notes: Vec<String>,
}

impl ModParam {
    /// The modification of an SDRF cell, once per position it is listed at (`TA=K,N-term` is
    /// lysine anywhere and the N-terminus).
    fn parse(v: &str) -> Result<Vec<Self>, String> {
        let kv = key_values(v).map_err(|e| format!("`{MODS}` {e}"))?;
        let mut names: Vec<String> = kv.get("NT").cloned().into_iter().collect();
        if let Some(ac) = kv
            .get("AC")
            .filter(|a| a.to_ascii_uppercase().starts_with("UNIMOD:"))
        {
            names.push(ac.to_ascii_uppercase());
        }
        if names.is_empty() {
            return Err(format!("`{MODS}` `{v}`: no NT= or UNIMOD AC="));
        }
        let fixed = match kv.get("MT").map(|s| s.to_ascii_lowercase()) {
            Some(t) if t == "fixed" => true,
            Some(t) if t == "variable" => false,
            _ => return Err(format!("`{MODS}` `{v}`: MT= must be Fixed or Variable")),
        };
        let position = match kv.get("PP") {
            None => sites::ANYWHERE,
            Some(pp) => {
                sites::position(pp).ok_or_else(|| format!("`{MODS}` `{v}`: unknown PP= `{pp}`"))?
            }
        };
        let targets = kv.get("TA").map_or("", String::as_str);
        let unimod = names.iter().find_map(|n| record(n));
        let mut sites = sites::read(position, targets, unimod);
        let unread = sites.unread.join("`, `");
        if sites.at.is_empty() {
            return Err(if unread.is_empty() {
                format!("`{MODS}` `{v}`: PP=Anywhere needs TA= residues")
            } else {
                format!("`{MODS}` `{v}`: `{unread}` is neither one-letter residues nor a terminus")
            });
        }
        for (end, residues) in sites.at.iter_mut().filter(|(_, r)| r.is_empty()) {
            if let Some(needed) = unimod.and_then(|u| sites::residues_it_needs(u, end)) {
                if needed.is_empty() {
                    return Err(format!(
                        "`{MODS}` `{v}`: the modification removes more than some residues weigh; \
                         name its residues in TA="
                    ));
                }
                *residues = needed;
            }
        }
        let mut notes = Vec::new();
        if let [name, accession] = &names[..] {
            notes.extend(disagreement(name, accession).map(|what| format!("`{v}`: {what}")));
        }
        if !unread.is_empty() {
            notes.push(format!(
                "`{v}`: `{unread}` in TA= is neither one-letter residues nor a terminus at the \
                 PP= position, so the search leaves it out"
            ));
        }
        let at = |(position, residues)| ModParam {
            names: names.clone(),
            fixed,
            position,
            residues,
            notes: notes.clone(),
        };
        Ok(sites.at.into_iter().map(at).collect())
    }

    fn item(&self) -> Result<String, String> {
        let sites = match (self.position, self.residues.is_empty()) {
            (sites::ANYWHERE, _) => self.residues.clone(),
            (pos, true) => pos.to_string(),
            (pos, false) => format!("{pos} {}", self.residues),
        };
        let mut last = String::new();
        for name in &self.names {
            let item = format!("{name} ({sites})");
            match model::modification::spec::parse_mod_list(&item, self.fixed) {
                Ok(_) => return Ok(item),
                Err(e) => last = e.to_string(),
            }
        }
        Err(format!(
            "`{MODS}`: {} ({sites}) does not resolve: {last}",
            self.names.join(" / ")
        ))
    }

    fn key(&self) -> String {
        format!(
            "{} ({} {}) {}",
            self.names.join("/"),
            self.position,
            self.residues,
            if self.fixed { "fixed" } else { "variable" }
        )
    }

    /// A SILAC label on every residue it names (`TA=K,R` holds Lys6 and Arg6), or dimethyl.
    fn is_label_channel(&self) -> bool {
        let silac = !self.residues.is_empty()
            && self.residues.chars().all(|r| self.silac_token(&r.to_string()).is_some());
        silac || self.names.iter().any(|n| dimethyl_name(n))
    }

    fn silac_token(&self, residues: &str) -> Option<(&'static str, f64)> {
        self.names.iter().find_map(|n| silac_token(n, residues))
    }
}

/// The UNIMOD record of a modification's name or accession.
fn record(name: &str) -> Option<&'static UnimodMod> {
    let db = model::unimod::bundled();
    db.resolve(name)
        .ok()
        .flatten()
        .or_else(|| db.resolve_alias(name))
}

/// What to say when a cell's NT= and AC= are not one UNIMOD record. The name is the one that is
/// searched; a name UNIMOD does not have leaves the choice to the accession, and is no conflict.
fn disagreement(name: &str, accession: &str) -> Option<String> {
    let named = record(name)?;
    let (_, number) = accession.split_once(':')?;
    let digits = number
        .trim()
        .trim_end_matches(|c: char| !c.is_ascii_digit());
    let accession = format!("UNIMOD:{digits}");
    if accession == named.accession {
        return None;
    }
    let other = match model::unimod::bundled().by_accession(&accession) {
        Some(other) => format!("{accession} is {}", other.name),
        None => format!("UNIMOD has no record {accession}"),
    };
    Some(format!(
        "NT= is {} ({}) but {other}; the search uses the name",
        named.name, named.accession
    ))
}

fn silac_token(name: &str, residues: &str) -> Option<(&'static str, f64)> {
    let n = name.to_ascii_lowercase();
    let r = residues;
    let tok = match (n.as_str(), r) {
        ("label:2h(4)" | "unimod:481", "K") => ("Lys4", 4.0),
        ("label:13c(6)" | "unimod:188", "K") => ("Lys6", 6.0),
        ("label:13c(6)15n(2)" | "unimod:259", "K") => ("Lys8", 8.0),
        ("label:13c(6)" | "unimod:188", "R") => ("Arg6", 6.0),
        ("label:13c(6)15n(4)" | "unimod:267", "R") => ("Arg10", 10.0),
        ("label:2h(3)" | "unimod:262", "L") => ("Leu3", 3.0),
        _ => return None,
    };
    Some(tok)
}

fn dimethyl_name(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n.starts_with("dimethyl") || matches!(n.as_str(), "unimod:36" | "unimod:199" | "unimod:510")
}

fn label_kind(label: &str) -> &str {
    let l = label.to_ascii_lowercase();
    if l == "label free sample" {
        "lfq"
    } else if l.starts_with("tmt") {
        "tmt"
    } else if l.starts_with("itraq") {
        "itraq"
    } else if l.starts_with("silac") {
        "silac"
    } else if l.starts_with("dimethyl") {
        "dimethyl"
    } else {
        label
    }
}

const ISOBARIC: &[(&str, &[&str])] = &[
    ("tmt6", &["126", "127", "128", "129", "130", "131"]),
    (
        "tmt10",
        &[
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131",
        ],
    ),
    (
        "tmt11",
        &[
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C",
        ],
    ),
    (
        "tmt16",
        &[
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C",
            "132N", "132C", "133N", "133C", "134N",
        ],
    ),
    (
        "tmt18",
        &[
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C",
            "132N", "132C", "133N", "133C", "134N", "134C", "135N",
        ],
    ),
    ("itraq4", &["114", "115", "116", "117"]),
    (
        "itraq8",
        &["113", "114", "115", "116", "117", "118", "119", "121"],
    ),
];

fn isobaric_channel(label: &str) -> String {
    let l = label.to_ascii_uppercase();
    let tail = l.rsplit(['-', ' ']).next().unwrap_or(&l);
    let tail = tail
        .trim_start_matches("TMTPRO")
        .trim_start_matches("TMT")
        .trim_start_matches("ITRAQ");
    tail.to_string()
}

fn quant_of(labels: &BTreeSet<String>, mods: &[ModParam]) -> Result<Option<Quant>, String> {
    let Some(first) = labels.iter().next() else {
        return Ok(None);
    };
    let kind = label_kind(first).to_string();
    match kind.as_str() {
        "lfq" => Ok(Some(Quant::Lfq)),
        "tmt" | "itraq" => {
            let channels: BTreeSet<String> = labels.iter().map(|l| isobaric_channel(l)).collect();
            for (plex, set) in ISOBARIC
                .iter()
                .filter(|(p, _)| p.starts_with(kind.as_str()))
            {
                let fits = channels
                    .iter()
                    .all(|c| set.contains(&c.as_str()) || set.contains(&format!("{c}N").as_str()));
                if fits {
                    return Ok(Some(Quant::Isobaric(plex.to_string())));
                }
            }
            Err(format!(
                "`{LABEL}`: no {} plex holds the channels {}; give --tmt",
                kind.to_ascii_uppercase(),
                channels.iter().cloned().collect::<Vec<_>>().join(", ")
            ))
        }
        "silac" => {
            let n = labels.len();
            if !(2..=3).contains(&n) {
                return Err(format!("`{LABEL}`: {n} SILAC channels; andes takes 2 or 3"));
            }
            let mut per_residue: BTreeMap<String, Vec<(&str, f64)>> = BTreeMap::new();
            for m in mods {
                for r in m.residues.chars() {
                    if let Some(t) = m.silac_token(&r.to_string()) {
                        let v = per_residue.entry(r.to_string()).or_default();
                        if !v.contains(&t) {
                            v.push(t);
                        }
                    }
                }
            }
            if per_residue.is_empty() {
                return Err(format!(
                    "`{LABEL}`: SILAC labels but no Label: modification in `{MODS}`; give --label"
                ));
            }
            let mut medium = Vec::new();
            let mut heavy = Vec::new();
            for v in per_residue.values_mut() {
                v.sort_by(|a, b| a.1.total_cmp(&b.1));
                heavy.push(v[v.len() - 1].0);
                if n == 3 {
                    if v.len() < 2 {
                        return Err(format!(
                            "`{LABEL}`: three SILAC channels but one label on a residue; give --label"
                        ));
                    }
                    medium.push(v[v.len() - 2].0);
                }
            }
            let spec = if n == 3 {
                format!("[][{}][{}]", medium.join(","), heavy.join(","))
            } else {
                format!("[][{}]", heavy.join(","))
            };
            Ok(Some(Quant::Label(spec)))
        }
        "dimethyl" => {
            let set: BTreeSet<String> = labels.iter().map(|l| l.to_ascii_uppercase()).collect();
            let two: BTreeSet<String> = ["DIMETHYL0", "DIMETHYL4"].map(String::from).into();
            let three: BTreeSet<String> = ["DIMETHYL0", "DIMETHYL4", "DIMETHYL8"]
                .map(String::from)
                .into();
            if set == two {
                Ok(Some(Quant::Label("dimethyl2".into())))
            } else if set == three {
                Ok(Some(Quant::Label("dimethyl3".into())))
            } else {
                Err(format!(
                    "`{LABEL}`: dimethyl channels {set:?}; give --label"
                ))
            }
        }
        other => Err(format!(
            "`{LABEL}`: label `{other}` has no andes quantification; give --tmt, --lfq or --label"
        )),
    }
}

/// PRIDE accessions of data-independent acquisition (PRIDE:0000450) and its sub-methods:
/// SWATH MS, MSE, HDMSE, PAcIFIC, all-ion fragmentation, SONAR and diaPASEF.
const DIA_ACCESSIONS: &[&str] = &[
    "PRIDE:0000450",
    "PRIDE:0000447",
    "PRIDE:0000451",
    "PRIDE:0000452",
    "PRIDE:0000453",
    "PRIDE:0000454",
    "PRIDE:0000462",
    "PRIDE:0000650",
];

/// Names of data-independent acquisition and its sub-methods, lower case.
const DIA_NAMES: &[&str] = &[
    "data-independent acquisition",
    "swath ms",
    "mse",
    "hdmse",
    "pacific",
    "all-ion fragmentation",
    "sonar",
    "diapasef",
];

/// The acquisition an SDRF cell names, by its PRIDE accession, else by its name: DIA or one of
/// its sub-methods, a name holding `swath` or `diapasef`, or `dia` as a word; DDA by
/// `PRIDE:0000627` or its name. `None` for any other method.
fn acquisition_of(v: &str) -> Result<Option<Acquisition>, String> {
    let kv = key_values(v)?;
    let accession = kv.get("AC").map(|a| a.to_ascii_uppercase());
    match accession.as_deref() {
        Some(a) if DIA_ACCESSIONS.contains(&a) => return Ok(Some(Acquisition::Dia)),
        Some("PRIDE:0000627") => return Ok(Some(Acquisition::Dda)),
        _ => {}
    }
    let Some(name) = kv.get("NT").map(|n| n.trim().to_ascii_lowercase()) else {
        return Ok(None);
    };
    let words: Vec<&str> = name
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|w| !w.is_empty())
        .collect();
    let dia = DIA_NAMES.contains(&name.as_str())
        || name.contains("swath")
        || name.contains("diapasef")
        || words.contains(&"dia");
    Ok(if dia {
        Some(Acquisition::Dia)
    } else if name == "data-dependent acquisition" || name == "dda" {
        Some(Acquisition::Dda)
    } else {
        None
    })
}

fn dissociation_of(v: &str) -> Option<ActivationMethod> {
    match v.to_ascii_lowercase().as_str() {
        "hcd"
        | "beam-type collision-induced dissociation"
        | "higher energy beam-type collision-induced dissociation" => Some(ActivationMethod::HCD),
        "cid" | "collision-induced dissociation" => Some(ActivationMethod::CID),
        "etd" | "electron transfer dissociation" => Some(ActivationMethod::ETD),
        "ethcd" | "electron transfer/higher-energy collision dissociation" => {
            Some(ActivationMethod::EThcD)
        }
        _ => None,
    }
}

/// The kit of the isobaric channels: that of `--tmt`, else of the SDRF's labels.
fn kit_of(s: &SdrfSettings, args: &crate::SearchArgs) -> Result<Option<IsobaricLabel>, String> {
    let labels = match &s.quant {
        Some(Quant::Isobaric(plex)) if args.label.is_none() => Some(quant::Plex::parse(plex)?),
        _ => None,
    };
    let plex = args.tmt.or(labels);
    Ok(plex.map(crate::search::isobaric_label_of_plex))
}

fn missing_tag(
    s: &SdrfSettings,
    args: &crate::SearchArgs,
    kit: Option<IsobaricLabel>,
) -> Result<Vec<Modification>, String> {
    if args.xl.is_some() || !s.xl.is_empty() {
        return Ok(Vec::new());
    }
    let given = &args.db;
    let (Some(kit), None, Some(fixed)) = (kit, &given.fixed_mods, &s.fixed_mods) else {
        return Ok(Vec::new());
    };
    let mut mods = crate::cli::parse_fixed_mods(&fixed.join(", "))?.0;
    mods.extend(match (&given.variable_mods, &s.variable_mods) {
        (Some(list), _) => list.0.clone(),
        (None, Some(list)) => crate::cli::parse_variable_mods(&list.join(", "))?.0,
        (None, None) => Vec::new(),
    });
    let mut tag = crate::tag::missing(kit, &mods);
    tag.retain(|m| m.fixed || given.variable_mods.is_none());
    Ok(tag)
}

/// Two crosslinker definitions that link the same way: equal once each end's residues are
/// taken as a set (`TA=K,S` and `TA=S,K`).
fn same_linker(a: &xl::crosslinker::Crosslinker, b: &xl::crosslinker::Crosslinker) -> bool {
    let canonical = |x: &xl::crosslinker::Crosslinker| {
        let mut x = x.clone();
        for e in x.ends.iter_mut() {
            e.residues.sort_unstable();
            e.residues.dedup();
        }
        x
    };
    canonical(a) == canonical(b)
}

pub fn apply(
    s: &SdrfSettings,
    args: &mut crate::SearchArgs,
    m: &clap::ArgMatches,
    src: &mut ParamSources,
) -> Result<Vec<String>, String> {
    let held = |src: &ParamSources, id: &str| {
        crate::config::cli_set(m, id) || src.source(id) == Source::Config
    };
    let mut applied = Vec::new();
    let mut kept = Vec::new();
    let mut warnings = Vec::new();
    let names = |v: &[String]| {
        if v.is_empty() {
            "none".to_string()
        } else {
            v.join(", ")
        }
    };

    if held(src, "spectrum") {
        let sdrf_stems: BTreeSet<_> = s.data_files.iter().filter_map(|p| p.file_stem()).collect();
        let extra: Vec<String> = args
            .spectrum
            .iter()
            .filter(|p| p.file_stem().is_some_and(|n| !sdrf_stems.contains(n)))
            .map(|p| p.display().to_string())
            .collect();
        if !extra.is_empty() {
            warnings.push(format!(
                "WARN: --spectrum files not in the SDRF (its settings still apply): {}",
                extra.join(", ")
            ));
        }
        kept.push("spectrum");
    } else {
        let missing: Vec<String> = s
            .data_files
            .iter()
            .filter(|p| !p.exists())
            .map(|p| p.display().to_string())
            .collect();
        if !missing.is_empty() {
            return Err(format!(
                "--sdrf: data files not found next to the SDRF: {} (give --spectrum to point at them)",
                missing.join(", ")
            ));
        }
        args.spectrum = s.data_files.clone();
        src.record_as("spectrum", Source::Sdrf, &s.data_files);
        applied.push(format!("{} data files", s.data_files.len()));
    }
    if let Some(e) = &s.enzyme {
        if held(src, "enzyme") {
            kept.push("enzyme");
        } else {
            args.db.enzyme = crate::cli::parse_enzyme_list(e)?;
            src.record_as("enzyme", Source::Sdrf, e);
            applied.push(format!("enzyme {e}"));
        }
    }
    if let Some(t) = &s.precursor_tol {
        if held(src, "precursor_tol") {
            kept.push("precursor_tol");
        } else {
            args.precursor_tol = crate::parse_precursor_tol(t)?;
            src.record_as("precursor_tol", Source::Sdrf, t);
            applied.push(format!("precursor tolerance {t}"));
        }
    }
    let kit = kit_of(s, args)?;
    let tag = missing_tag(s, args, kit)?;
    let with_tag = |list: &[String], fixed: bool| -> Vec<String> {
        let added = crate::tag::items(&tag, fixed);
        list.iter().cloned().chain(added).collect()
    };
    if let Some(f) = &s.fixed_mods {
        if held(src, "fixed_mods") {
            kept.push("fixed_mods");
        } else {
            let f = with_tag(f, true);
            args.db.fixed_mods = Some(crate::cli::parse_fixed_mods(&f.join(", "))?);
            src.record_as("fixed_mods", Source::Sdrf, &f);
            applied.push(format!("fixed mods {}", names(&f)));
        }
    }
    if let Some(v) = &s.variable_mods {
        if held(src, "variable_mods") {
            kept.push("variable_mods");
        } else {
            let v = with_tag(v, false);
            args.db.variable_mods = Some(crate::cli::parse_variable_mods(&v.join(", "))?);
            src.record_as("variable_mods", Source::Sdrf, &v);
            applied.push(format!("variable mods {}", names(&v)));
        }
    }
    if s.unknown_mods {
        let default: Vec<&str> = [("fixed_mods", "fixed"), ("variable_mods", "variable")]
            .into_iter()
            .filter_map(|(id, kind)| (!held(src, id)).then_some(kind))
            .collect();
        if !default.is_empty() {
            warnings.push(format!(
                "WARN: `{MODS}` names no modification (`{NOT_AVAILABLE}` or empty); the search \
                 uses the default modifications ({}). Write `{NOT_APPLICABLE}` in the SDRF to \
                 search without modifications",
                default.join(" and ")
            ));
        }
    }
    for (fixed, note) in &s.mod_notes {
        let id = if *fixed {
            "fixed_mods"
        } else {
            "variable_mods"
        };
        if !held(src, id) {
            warnings.push(format!("WARN: `{MODS}`: {note}"));
        }
    }
    if !tag.is_empty() {
        warnings.push(format!(
            "WARN: the peptides are labelled, but `{MODS}` lists no isobaric tag; the search adds \
             {}. List the tag in the SDRF if the kit is another one, or give --fixed-mods to \
             search without it",
            crate::tag::by_kind(&tag)
        ));
    }
    let lists = [&args.db.fixed_mods, &args.db.variable_mods];
    let listed: Vec<Modification> = lists
        .into_iter()
        .flatten()
        .flat_map(|list| list.0.clone())
        .collect();
    if let Some(what) = kit.and_then(|kit| crate::tag::of_another_kit(kit, &listed)) {
        warnings.push(format!("WARN: {what}"));
    }
    let quant_held = ["tmt", "lfq", "label"].iter().any(|&id| held(src, id));
    if let Some(why) = &s.unread_labels {
        if !quant_held {
            return Err(format!("--sdrf {}: {why}", s.path.display()));
        }
        kept.push("quantification");
        if args.tmt.is_none() && args.label.is_none() {
            warnings.push(format!(
                "WARN: {why}; no isobaric tag is added to the modifications the SDRF lists"
            ));
        }
    }
    if let Some(what) = s.mixed_kits.as_ref().filter(|_| !quant_held) {
        warnings.push(format!("WARN: {what}"));
    }
    if let Some(q) = &s.quant {
        if quant_held {
            kept.push("quantification");
        } else {
            match q {
                Quant::Lfq => {
                    args.lfq = true;
                    src.record_as("lfq", Source::Sdrf, &true);
                    applied.push("label-free quantification (--lfq)".into());
                }
                Quant::Isobaric(p) => {
                    args.tmt = Some(quant::Plex::parse(p)?);
                    src.record_as("tmt", Source::Sdrf, p);
                    applied.push(format!("--tmt {p}"));
                }
                Quant::Label(spec) => {
                    args.label = Some(spec.clone());
                    src.record_as("label", Source::Sdrf, spec);
                    applied.push(format!("--label {spec}"));
                }
            }
        }
    }
    if !s.xl.is_empty() {
        if held(src, "xl") {
            kept.push("xl");
        } else {
            let mut set: Vec<xl::crosslinker::Crosslinker> = Vec::new();
            for v in &s.xl {
                let x = xl::spec::from_sdrf(v, model::unimod::bundled())
                    .map_err(|e| format!("--sdrf `{XL}`: {e}"))?;
                match set.iter().find(|y| y.name == x.name) {
                    // The same definition written differently (fields or sites in another
                    // order).
                    Some(y) if same_linker(y, &x) => continue,
                    Some(_) => {
                        return Err(format!(
                            "--sdrf `{XL}`: {} appears with different settings in different rows",
                            x.name
                        ))
                    }
                    None => set.push(x),
                }
            }
            let names: Vec<String> = set
                .iter()
                .map(|x| format!("{} ({})", x.name, x.describe_sites()))
                .collect();
            applied.push(format!("crosslink search --xl {}", names.join("; ")));
            args.xl = Some(crate::cli::XlSet(set));
            src.record_unwritable("xl", Source::Sdrf, "the SDRF gives it; add --xl to name it");
        }
        args.sdrf_xl_files = s.xl_files.clone();
    }
    args.sdrf_dissociation = s.dissociation;
    if s.acquisition == Some(Acquisition::Dia) && !args.dia {
        warnings.push(format!(
            "WARN: `{ACQUISITION}` says data-independent acquisition, but the search is not a DIA \
             search; add --dia to search the runs as DIA"
        ));
    }
    let mut out = vec![format!("SDRF {}: {}", s.path.display(), applied.join("; "))];
    out.extend(warnings);
    if !kept.is_empty() {
        out.push(format!(
            "SDRF: the command line or --config set {}; the SDRF values are not used",
            kept.join(", ")
        ));
    }
    if let Some(f) = &s.fragment_tol {
        out.push(format!(
            "SDRF: fragment mass tolerance {f} not applied; andes measures each run's fragment \
             error (--fragment-tol-ppm / --fragment-tol-da fix one)"
        ));
    }
    Ok(out)
}

const SOURCE_NAME: &str = "source name";
const FRACTION: &str = "comment[fraction identifier]";
const TECHNICAL_REPLICATE: &str = "comment[technical replicate]";
pub(crate) const COHORT_PROJECT: &str = "comment[cohort project]";
const INSTRUMENT: &str = "comment[instrument]";
const POOLED_SAMPLE: &str = "characteristics[pooled sample]";
const BIOLOGICAL_REPLICATE: &str = "characteristics[biological replicate]";
const CHARACTERISTICS: &str = "characteristics[";
/// Cell values (lower case) that mark a channel without sample.
const BLANK_VALUES: [&str; 3] = ["blank", "empty", "empty channel"];

/// Role of an isobaric channel in its plex.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChannelRole {
    /// A sample of the study.
    Sample,
    /// A pooled reference: `characteristics[pooled sample]` is `pooled` or `SN=...`, or
    /// `characteristics[biological replicate]` is `pooled`.
    Reference,
    /// A channel without sample: a `characteristics[...]` cell, or the last `-`/`_`/space
    /// separated word of the source name, is `blank`, `empty` or `empty channel`.
    Blank,
}

impl ChannelRole {
    pub fn as_str(self) -> &'static str {
        match self {
            ChannelRole::Sample => "sample",
            ChannelRole::Reference => "reference",
            ChannelRole::Blank => "blank",
        }
    }
}

/// The sample of one channel of a run.
#[derive(Debug, Clone, PartialEq)]
pub struct ChannelSample {
    /// The SDRF source name.
    pub sample: String,
    pub role: ChannelRole,
}

/// One run (data file) of an isobaric SDRF.
#[derive(Debug, Clone, PartialEq)]
pub struct RunDesign {
    /// The plex (one labelled sample set, 1-based in SDRF order): the files of one cohort
    /// project whose channels have the same samples and technical replicates
    /// (`comment[technical replicate]` may differ between the channels of a file, as when it
    /// counts a sample's measurements).
    pub plex: u32,
    pub fraction: Option<String>,
    /// The NT= name of `comment[instrument]`.
    pub instrument: Option<String>,
    /// SDRF channel (the label without its kit prefix, e.g. `127N`) to its sample.
    pub channels: BTreeMap<String, ChannelSample>,
}

/// The channel design of an isobaric SDRF, by run name (the data file name without its
/// extension, and without `.gz`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IsobaricDesign {
    pub path: PathBuf,
    pub runs: BTreeMap<String, RunDesign>,
    pub plexes: u32,
}

/// The sample (`source name`) of each run (data file name without extension) of an SDRF.
/// A label-free run measures one sample; a data file that the SDRF gives two source names is
/// an error, as is an SDRF without the two columns.
pub fn sources_by_run(path: &Path) -> Result<BTreeMap<String, String>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("--sdrf: cannot read {}: {e}", path.display()))?;
    parse_sources_by_run(&text).map_err(|e| format!("--sdrf {}: {e}", path.display()))
}

pub fn parse_sources_by_run(text: &str) -> Result<BTreeMap<String, String>, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header: Vec<String> = lines
        .next()
        .ok_or("empty file")?
        .split('\t')
        .map(norm_header)
        .collect();
    let first = |name: &str| header.iter().position(|h| h == name);
    let data_col = first(DATA_FILE).ok_or_else(|| format!("no `{DATA_FILE}` column"))?;
    let source_col = first(SOURCE_NAME).ok_or_else(|| format!("no `{SOURCE_NAME}` column"))?;
    let mut out: BTreeMap<String, String> = BTreeMap::new();
    for (n, line) in lines.enumerate() {
        let cells: Vec<&str> = line.split('\t').collect();
        let cell = |i: usize| cells.get(i).and_then(|c| value(c));
        let (Some(file), Some(source)) = (cell(data_col), cell(source_col)) else {
            return Err(format!(
                "row {}: no `{DATA_FILE}` or `{SOURCE_NAME}`",
                n + 2
            ));
        };
        let run = run_name(&file);
        match out.get(&run) {
            Some(kept) if *kept != source => {
                return Err(format!(
                    "data file `{file}` has the source names `{kept}` and `{source}`; a \
                     label-free run measures one sample"
                ));
            }
            _ => {
                out.insert(run, source);
            }
        }
    }
    Ok(out)
}

/// Run name of an SDRF data file, as andes names a run after its spectrum file.
pub(crate) fn run_name(file: &str) -> String {
    let name = file.rsplit(['/', '\\']).next().unwrap_or(file);
    if let Some(run) = crate::spectra::d_archive_run(name) {
        return run.to_string();
    }
    let name = name.strip_suffix(".gz").unwrap_or(name);
    match name.rfind('.') {
        Some(i) if i > 0 => name[..i].to_string(),
        _ => name.to_string(),
    }
}

fn is_blank_word(v: &str) -> bool {
    BLANK_VALUES.contains(&v.trim().to_ascii_lowercase().as_str())
}

/// A plex: per channel its source name and the cells that tell plexes of one sample set apart
/// (technical replicate, cohort projects).
type PlexKey = Vec<(String, String, Vec<Option<String>>)>;

/// Reads the channel design of an isobaric SDRF (`andes quant finalize --sdrf`).
pub fn isobaric_design(path: &Path) -> Result<IsobaricDesign, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("--sdrf: cannot read {}: {e}", path.display()))?;
    parse_isobaric_design(&text)
        .map(|mut d| {
            d.path = path.to_path_buf();
            d
        })
        .map_err(|e| format!("--sdrf {}: {e}", path.display()))
}

pub fn parse_isobaric_design(text: &str) -> Result<IsobaricDesign, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let header: Vec<String> = lines
        .next()
        .ok_or("empty file")?
        .split('\t')
        .map(norm_header)
        .collect();
    let first = |name: &str| header.iter().position(|h| h == name);
    let data_col = first(DATA_FILE).ok_or_else(|| format!("no `{DATA_FILE}` column"))?;
    let label_col = first(LABEL).ok_or_else(|| format!("no `{LABEL}` column"))?;
    let source_col = first(SOURCE_NAME).ok_or_else(|| format!("no `{SOURCE_NAME}` column"))?;
    let fraction_col = first(FRACTION);
    let projects = (0..header.len()).filter(|&i| header[i] == COHORT_PROJECT);
    let plex_cols: Vec<usize> = first(TECHNICAL_REPLICATE)
        .into_iter()
        .chain(projects)
        .collect();
    let (instrument_col, pooled_col) = (first(INSTRUMENT), first(POOLED_SAMPLE));
    let bio_col = first(BIOLOGICAL_REPLICATE);
    let characteristics: Vec<usize> = header
        .iter()
        .enumerate()
        .filter(|(_, h)| h.starts_with(CHARACTERISTICS))
        .map(|(i, _)| i)
        .collect();

    let mut order: Vec<String> = Vec::new();
    let mut runs: BTreeMap<String, RunDesign> = BTreeMap::new();
    let mut plex_cells: BTreeMap<(String, String), Vec<Option<String>>> = BTreeMap::new();
    for (n, line) in lines.enumerate() {
        let row = n + 2;
        let cells: Vec<&str> = line.split('\t').collect();
        if cells.len() != header.len() {
            return Err(format!(
                "row {row} has {} fields, the header {}",
                cells.len(),
                header.len()
            ));
        }
        let cell = |i: usize| value(cells[i]);
        let file = cell(data_col).ok_or_else(|| format!("row {row}: no data file"))?;
        let label = cell(label_col).ok_or_else(|| format!("row {row}: no `{LABEL}`"))?;
        let kind = label_kind(&label);
        if kind != "tmt" && kind != "itraq" {
            return Err(format!(
                "row {row}: `{LABEL}` is `{label}`, not an isobaric (TMT or iTRAQ) channel"
            ));
        }
        let sample = cells[source_col].trim().to_string();
        if sample.is_empty() {
            return Err(format!("row {row}: no `{SOURCE_NAME}`"));
        }
        let last_word = sample.rsplit(['-', '_', ' ']).next().unwrap_or(&sample);
        let blank =
            is_blank_word(last_word) || characteristics.iter().any(|&i| is_blank_word(cells[i]));
        let pooled = pooled_col.and_then(cell).is_some_and(|v| {
            let l = v.to_ascii_lowercase();
            l == "pooled" || l.starts_with("sn=")
        }) || bio_col
            .and_then(cell)
            .is_some_and(|v| v.eq_ignore_ascii_case("pooled"));
        let role = if blank {
            ChannelRole::Blank
        } else if pooled {
            ChannelRole::Reference
        } else {
            ChannelRole::Sample
        };
        let name = run_name(&file);
        let fraction = fraction_col.and_then(cell);
        let plex_values = plex_cols.iter().map(|&i| cell(i)).collect();
        let instrument = instrument_col
            .and_then(cell)
            .map(|v| nt(&v).map_err(|e| format!("row {row}: `{INSTRUMENT}` {e}")))
            .transpose()?;
        let run = runs.entry(name.clone()).or_insert_with(|| {
            order.push(name.clone());
            RunDesign {
                plex: 0,
                fraction: fraction.clone(),
                instrument: instrument.clone(),
                channels: BTreeMap::new(),
            }
        });
        if run.fraction != fraction || run.instrument != instrument {
            return Err(format!(
                "row {row}: {file} has another fraction or instrument than its first row"
            ));
        }
        let channel = isobaric_channel(&label);
        plex_cells.insert((name.clone(), channel.clone()), plex_values);
        let entry = ChannelSample { sample, role };
        if let Some(prev) = run.channels.insert(channel.clone(), entry.clone()) {
            if prev != entry {
                return Err(format!(
                    "row {row}: {file} channel {channel} is given twice, as {} and {}",
                    prev.sample, entry.sample
                ));
            }
        }
    }
    if runs.is_empty() {
        return Err("no data rows".into());
    }

    let mut plex_of: BTreeMap<PlexKey, u32> = BTreeMap::new();
    let mut seen: BTreeMap<(u32, Option<String>), String> = BTreeMap::new();
    for name in &order {
        let run = runs.get_mut(name).expect("every ordered run was inserted");
        let key: PlexKey = run
            .channels
            .iter()
            .map(|(c, s)| {
                let cells = plex_cells
                    .remove(&(name.clone(), c.clone()))
                    .unwrap_or_default();
                (c.clone(), s.sample.clone(), cells)
            })
            .collect();
        let next = plex_of.len() as u32 + 1;
        let plex = *plex_of.entry(key).or_insert(next);
        run.plex = plex;
        if let Some(other) = seen.insert((plex, run.fraction.clone()), name.clone()) {
            return Err(format!(
                "{other} and {name} have the same channel samples, technical replicate and \
                 fraction ({}), so their plexes cannot be told apart; give each file its \
                 `{FRACTION}` or `{TECHNICAL_REPLICATE}`",
                run.fraction.as_deref().unwrap_or("none")
            ));
        }
    }
    Ok(IsobaricDesign {
        path: PathBuf::new(),
        plexes: plex_of.len() as u32,
        runs,
    })
}

#[cfg(test)]
#[path = "sdrf/tests/sdrf.rs"]
mod tests;

#[cfg(test)]
#[path = "sdrf/tests/tag.rs"]
mod tag_tests;
