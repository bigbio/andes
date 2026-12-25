//! Peptidoforms of andes result rows: each mass token of a peptide split into the run's
//! Unimod modifications, and the key one peptide has across isobaric plexes.

use model::modification::{ModLocation, Modification};

use super::Mods;

/// Largest difference between a mass token and the modification masses it is explained by.
/// Tokens carry 5 decimals, so rounding stays below 1e-5 Da per modification.
pub(super) const MASS_MATCH_DA: f64 = 0.001;

/// Unimod accessions of the isobaric labels (TMT6/10/11plex, TMTpro, iTRAQ4plex,
/// iTRAQ8plex), left out of a peptidoform's key.
const LABEL_ACCESSIONS: [&str; 4] = ["UNIMOD:737", "UNIMOD:2016", "UNIMOD:214", "UNIMOD:730"];

/// The modifications a project's runs are searched with, one entry per site.
pub struct ProjectMods {
    mods: Vec<Modification>,
}

impl ProjectMods {
    /// The resolved fixed and variable modifications of `m`.
    pub fn new(m: &Mods) -> Result<ProjectMods, String> {
        let mut mods = Vec::new();
        for (items, fixed) in [(&m.fixed, true), (&m.variable, false)] {
            if items.is_empty() {
                continue;
            }
            let list = items.join(", ");
            let parsed = model::modification::spec::parse_mod_list(&list, fixed)
                .map_err(|e| format!("modifications `{list}`: {e}"))?;
            mods.extend(parsed);
        }
        Ok(ProjectMods { mods })
    }

    /// Every resolved modification, fixed first.
    pub fn all(&self) -> &[Modification] {
        &self.mods
    }
}

/// Whether `m` is an isobaric label.
pub fn is_label(m: &Modification) -> bool {
    m.accession
        .as_deref()
        .is_some_and(|a| LABEL_ACCESSIONS.contains(&a))
        || [
            input::IsobaricLabel::Tmt,
            input::IsobaricLabel::TmtPro,
            input::IsobaricLabel::Itraq,
            input::IsobaricLabel::Itraq8,
        ]
        .iter()
        .any(|l| l.tag().0.eq_ignore_ascii_case(&m.name))
}

/// One modification of a [`Form`].
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    /// Residue index, 0-based.
    pub position: usize,
    /// The residue it sits on.
    pub residue: u8,
    /// Its Unimod accession, else its name.
    pub id: String,
    /// On the peptide N-terminus (summed into the first residue's token).
    pub nterm: bool,
    /// On the peptide C-terminus.
    pub cterm: bool,
    pub label: bool,
}

/// A peptide split into its residues and the modifications on them.
#[derive(Debug, Clone, PartialEq)]
pub struct Form {
    pub sequence: Vec<u8>,
    pub sites: Vec<Site>,
    /// Whether a mass token had more than one explanation (see [`decompose`]).
    pub ambiguous: bool,
}

impl Form {
    /// The peptidoform without its isobaric labels: residues with I read as L, each other
    /// modification as `[<accession>]` after its residue (before it, ending in `-`, on the
    /// N-terminus; after the last residue, starting with `-`, on the C-terminus).
    pub fn key(&self) -> String {
        let mut out = String::with_capacity(self.sequence.len() + 12 * self.sites.len());
        let kept: Vec<&Site> = self.sites.iter().filter(|s| !s.label).collect();
        for s in kept.iter().filter(|s| s.nterm) {
            out.push_str(&format!("[{}]-", s.id));
        }
        for (i, &aa) in self.sequence.iter().enumerate() {
            out.push(if aa == b'I' { 'L' } else { aa as char });
            for s in kept
                .iter()
                .filter(|s| s.position == i && !s.nterm && !s.cterm)
            {
                out.push_str(&format!("[{}]", s.id));
            }
        }
        for s in kept.iter().filter(|s| s.cterm) {
            out.push_str(&format!("-[{}]", s.id));
        }
        out
    }
}

/// The peptide column without its flanking residues: `R.PEPK.L` is `PEPK`.
pub fn strip_flanks(peptide: &str) -> &str {
    let b = peptide.as_bytes();
    let n = b.len();
    let flank = |c: u8| c.is_ascii_uppercase() || c == b'-' || c == b'_';
    let start = if n >= 2 && b[1] == b'.' && flank(b[0]) { 2 } else { 0 };
    let end = if n >= start + 2 && b[n - 2] == b'.' && flank(b[n - 1]) {
        n - 2
    } else {
        n
    };
    &peptide[start..end.max(start)]
}

/// One explanation of a mass token: its residue, N-terminal and C-terminal modifications.
type Explanation<'a> = [&'a [&'a Modification]; 3];

/// What the search puts on `aa` at a residue or a terminus, `at` being its location, then the
/// protein's: the fixed modifications of one location together (none when the first has none),
/// or one variable modification of any of them.
fn choices<'a>(mods: &'a [Modification], aa: u8, at: &[ModLocation]) -> Vec<Vec<&'a Modification>> {
    let on = |m: &Modification, l: ModLocation| m.location == l && m.applies_to(aa, l);
    let mut out: Vec<Vec<&Modification>> = Vec::new();
    for &l in at {
        let mut fixed: Vec<&Modification> = mods.iter().filter(|m| m.fixed && on(m, l)).collect();
        fixed.sort_by_key(|m| mod_id(m));
        if out.is_empty() || !fixed.is_empty() {
            out.push(fixed);
        }
    }
    let variable = |m: &&Modification| !m.fixed && at.iter().any(|&l| on(m, l));
    out.extend(mods.iter().filter(variable).map(|m| vec![m]));
    out
}

fn mod_id(m: &Modification) -> String {
    m.accession.clone().unwrap_or_else(|| m.name.clone())
}

/// Splits `peptide` (andes result format, `R.AS+79.96633PEK.L`) into its residues and the
/// project's modifications. Each `+mass` / `-mass` token is the summed mass of the
/// modifications on the residue before it, on the first residue those of the N-terminus and
/// on the last those of the C-terminus included ([`choices`]). A token that no combination
/// explains within [`MASS_MATCH_DA`] is an error naming it and the peptide; of two
/// combinations with different modifications the one with a modification other than a label on
/// the residue is taken, and the form is marked ambiguous.
pub fn decompose(peptide: &str, mods: &ProjectMods) -> Result<Form, String> {
    let core = strip_flanks(peptide).as_bytes();
    let mut sequence: Vec<u8> = Vec::with_capacity(core.len());
    let mut tokens: Vec<(usize, f64, String)> = Vec::new();
    let mut i = 0;
    while i < core.len() {
        let c = core[i];
        if c.is_ascii_uppercase() {
            sequence.push(c);
            i += 1;
            continue;
        }
        if c != b'+' && c != b'-' {
            return Err(format!("{peptide}: unexpected `{}` in the peptide", c as char));
        }
        let start = i;
        i += 1;
        while i < core.len() && (core[i].is_ascii_digit() || core[i] == b'.') {
            i += 1;
        }
        let text = std::str::from_utf8(&core[start..i]).unwrap_or_default();
        let mass: f64 = text
            .parse()
            .map_err(|_| format!("{peptide}: mass `{text}` is not a number"))?;
        let at = sequence.len().saturating_sub(1);
        match tokens.last_mut() {
            Some((p, m, t)) if *p == at && !sequence.is_empty() => {
                *m += mass;
                t.push_str(text);
            }
            _ => tokens.push((at, mass, text.to_string())),
        }
    }
    if sequence.is_empty() {
        return Err(format!("{peptide}: no residues"));
    }
    let last = sequence.len() - 1;
    let all = mods.all();
    let mut sites: Vec<Site> = Vec::new();
    let mut ambiguous = false;
    for (pos, mass, text) in tokens {
        let aa = sequence[pos];
        let residue = choices(all, aa, &[ModLocation::Anywhere]);
        let nterm = if pos == 0 {
            choices(all, aa, &[ModLocation::NTerm, ModLocation::ProtNTerm])
        } else {
            vec![Vec::new()]
        };
        let cterm = if pos == last {
            choices(all, aa, &[ModLocation::CTerm, ModLocation::ProtCTerm])
        } else {
            vec![Vec::new()]
        };
        let mut explained: Vec<([Vec<String>; 3], Explanation<'_>)> = Vec::new();
        for r in &residue {
            for n in &nterm {
                for t in &cterm {
                    let combo: Explanation<'_> = [r, n, t];
                    let sum: f64 = combo.concat().iter().map(|m| m.mass_delta).sum();
                    if (sum - mass).abs() > MASS_MATCH_DA || combo.iter().all(|s| s.is_empty()) {
                        continue;
                    }
                    let k = combo.map(|s| s.iter().map(|m| mod_id(m)).collect());
                    if !explained.iter().any(|(e, _)| *e == k) {
                        explained.push((k, combo));
                    }
                }
            }
        }
        ambiguous |= explained.len() > 1;
        let residue_first = |c: &Explanation<'_>| c[0].iter().any(|m| !is_label(m));
        let found = explained
            .into_iter()
            .min_by(|(ka, a), (kb, b)| residue_first(b).cmp(&residue_first(a)).then_with(|| ka.cmp(kb)))
            .map(|(_, c)| c);
        let Some([r, n, t]) = found else {
            return Err(format!(
                "{peptide}: mass `{text}` on {} is not a sum of the project's modifications",
                aa as char
            ));
        };
        for (stack, nterm, cterm) in [(n, true, false), (r, false, false), (t, false, true)] {
            sites.extend(stack.iter().map(|m| Site {
                position: pos,
                residue: aa,
                id: mod_id(m),
                nterm,
                cterm,
                label: is_label(m),
            }));
        }
    }
    Ok(Form {
        sequence,
        sites,
        ambiguous,
    })
}

#[cfg(test)]
#[path = "tests/peptidoform.rs"]
mod tests;
