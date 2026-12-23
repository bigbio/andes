//! The fraction class of a project (proteome or a PTM enrichment), from the modifications
//! its runs are searched with, and whether a peptidoform carries the class modification.

use model::modification::{ModLocation, ResidueSpec};
use serde::{Deserialize, Serialize};

pub use super::peptidoform::{Form, ProjectMods};

/// Unimod accessions of the class modifications.
const PHOSPHO: &str = "UNIMOD:21";
const ACETYL: &str = "UNIMOD:1";
const GG: &str = "UNIMOD:121";

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Serialize, Deserialize,
)]
#[serde(rename_all = "lowercase")]
pub enum FractionClass {
    /// Not enriched: the proteome.
    #[default]
    Global,
    Phospho,
    /// Phosphotyrosine enrichment; only an override chooses it.
    #[serde(rename = "ptyr")]
    PhosphoTyr,
    /// Acetyl-lysine enrichment.
    Acetyl,
    /// Ubiquitin remnant (GG on lysine) enrichment.
    Ubiquityl,
}

impl FractionClass {
    pub fn name(&self) -> &'static str {
        match self {
            FractionClass::Global => "global",
            FractionClass::Phospho => "phospho",
            FractionClass::PhosphoTyr => "ptyr",
            FractionClass::Acetyl => "acetyl",
            FractionClass::Ubiquityl => "ubiquityl",
        }
    }

    /// The class modification's accession and the residues it is enriched on; none for
    /// the proteome.
    fn target(&self) -> Option<(&'static str, &'static [u8])> {
        match self {
            FractionClass::Global => None,
            FractionClass::Phospho | FractionClass::PhosphoTyr => Some((PHOSPHO, b"STY")),
            FractionClass::Acetyl => Some((ACETYL, b"K")),
            FractionClass::Ubiquityl => Some((GG, b"K")),
        }
    }

    /// Whether the peptidoform carries the class modification on one of the class residues
    /// (a terminal modification does not count: N-terminal acetyl is not acetyl-K).
    pub fn carries(&self, f: &Form) -> bool {
        let Some((acc, residues)) = self.target() else {
            return false;
        };
        f.sites
            .iter()
            .any(|s| !s.nterm && !s.cterm && s.id == acc && residues.contains(&s.residue))
    }
}

/// The class of a project searched with `mods`: by the Unimod accession of a variable
/// modification on a residue (phospho on any residue, acetyl and GG on K); `over` wins. Two
/// classes without `over` are an error.
pub fn class_of(mods: &ProjectMods, over: Option<FractionClass>) -> Result<FractionClass, String> {
    if let Some(c) = over {
        return Ok(c);
    }
    let mut found: Vec<FractionClass> = Vec::new();
    for m in mods.all().iter().filter(|m| !m.fixed) {
        if m.location != ModLocation::Anywhere {
            continue;
        }
        let on_k = m.residue == ResidueSpec::Specific(b'K');
        let class = match m.accession.as_deref() {
            Some(PHOSPHO) => FractionClass::Phospho,
            Some(ACETYL) if on_k => FractionClass::Acetyl,
            Some(GG) if on_k => FractionClass::Ubiquityl,
            _ => continue,
        };
        if !found.contains(&class) {
            found.push(class);
        }
    }
    match found.as_slice() {
        [] => Ok(FractionClass::Global),
        [c] => Ok(*c),
        _ => Err(format!(
            "{}: two fraction classes; set cohort.overrides class",
            found.iter().map(|c| c.name()).collect::<Vec<_>>().join(" and ")
        )),
    }
}

#[cfg(test)]
#[path = "tests/class.rs"]
mod tests;
