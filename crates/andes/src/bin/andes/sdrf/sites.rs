//! The sites of an SDRF modification cell: the residues and termini its `TA=` lists, at the
//! position its `PP=` gives. One cell can hold several positions, as `TA=K,N-term` does.

use model::amino_acid::set::STANDARD_RESIDUES;
use model::unimod::{SitePosition, UnimodMod};
use model::AminoAcid;

pub(super) const ANYWHERE: &str = "Anywhere";
pub(super) const N_TERM: &str = "N-term";
pub(super) const C_TERM: &str = "C-term";
pub(super) const PROTEIN_N_TERM: &str = "Protein N-term";
pub(super) const PROTEIN_C_TERM: &str = "Protein C-term";

const SEPARATORS: [char; 3] = [' ', '-', '_'];

/// Words whose letters are all residue codes and all different, as those of `STY` are: the
/// three-letter codes and names of residues, and other words a `TA=` may hold.
const WORDS: [&str; 21] = [
    "ARG", "ASN", "ASP", "CYS", "GLN", "GLY", "HIS", "ILE", "LYS", "MET", "PHE", "SER", "THR",
    "TRP", "TYR", "VAL", "GLYCINE", "LYSINE", "VALINE", "ANY", "NA",
];

#[derive(Debug, Default)]
pub(super) struct Sites {
    /// Each position with its residues; no residues mean any residue of a terminus.
    pub(super) at: Vec<(&'static str, String)>,
    /// The `TA=` entries that name neither a residue nor a terminus `PP=` allows.
    pub(super) unread: Vec<String>,
}

/// Reads the `TA=` entries `targets` of a modification at the `PP=` position `position`.
///
/// `PP=` tells which kind of terminus an entry such as `N-term` means. A residue listed beside a
/// terminus is a site anywhere in the peptide (`K,N-term`), but one that UNIMOD (`record`)
/// modifies only at that terminus is read there (`N-term,Q` of `Gln->pyro-Glu`).
pub(super) fn read(position: &'static str, targets: &str, record: Option<&UnimodMod>) -> Sites {
    let mut sites = Sites::default();
    let mut residues = String::new();
    let mut termini: Vec<&'static str> = Vec::new();
    for entry in targets.split(',').filter_map(super::value) {
        if entry == "X" {
            continue;
        }
        let Some((end, rest)) = terminus(&entry) else {
            match residue_codes(&entry) {
                Some(codes) => residues.push_str(&codes),
                None => sites.unread.push(entry),
            }
            continue;
        };
        let end = match position {
            ANYWHERE => end,
            _ if n_terminal(position) == n_terminal(end) => position,
            _ => {
                sites.unread.push(entry);
                continue;
            }
        };
        if rest.is_empty() {
            if !termini.contains(&end) {
                termini.push(end);
            }
        } else if let Some(codes) = residue_codes(rest) {
            add(&mut sites.at, end, &codes);
        } else {
            sites.unread.push(entry);
        }
    }
    if termini.is_empty() {
        if !residues.is_empty() || (position != ANYWHERE && sites.at.is_empty()) {
            add(&mut sites.at, position, &residues);
        }
        return sites;
    }
    for residue in residues.chars() {
        let only_there = |end: &&&'static str| record.is_some_and(|r| only_at(r, residue, end));
        match termini.iter().find(only_there) {
            Some(&end) => add(&mut sites.at, end, &residue.to_string()),
            None => add(&mut sites.at, ANYWHERE, &residue.to_string()),
        }
    }
    for end in termini {
        if !sites.at.iter().any(|(position, _)| *position == end) {
            add(&mut sites.at, end, "");
        }
    }
    sites
}

/// The residues UNIMOD gives `record` at the terminus `end`, when the modification cannot be on any
/// residue there: UNIMOD has it only on residues at that terminus (`Gln->pyro-Glu`), or it removes
/// more than some residue weighs (`Met-loss`). Else `None`.
pub(super) fn residues_it_needs(record: &UnimodMod, end: &str) -> Option<String> {
    let residue_there =
        |s: &&model::unimod::Specificity| same_end(s.position, end) && s.site.len() == 1;
    let residues: Vec<_> = record.specificities.iter().filter(residue_there).collect();
    let only_there = !residues.is_empty() && residues.len() == record.specificities.len();
    let too_heavy = STANDARD_RESIDUES
        .iter()
        .filter_map(|&r| AminoAcid::standard(r))
        .any(|aa| aa.mass + record.mono_mass <= 0.0);
    let codes = || residues.iter().map(|s| s.site.as_str()).collect();
    (only_there || too_heavy).then(codes)
}

fn add(at: &mut Vec<(&'static str, String)>, position: &'static str, residues: &str) {
    match at.iter_mut().find(|(p, _)| *p == position) {
        Some((_, listed)) => listed.push_str(residues),
        None => at.push((position, residues.to_string())),
    }
}

fn n_terminal(position: &str) -> bool {
    matches!(position, N_TERM | PROTEIN_N_TERM)
}

/// Whether UNIMOD position `p` is at the end of the peptide that `position` names.
fn same_end(p: SitePosition, position: &str) -> bool {
    if n_terminal(position) {
        p.needs_n_terminus()
    } else {
        p.needs_c_terminus()
    }
}

fn only_at(record: &UnimodMod, residue: char, end: &str) -> bool {
    let mut listed = record
        .specificities
        .iter()
        .filter(|s| s.site.chars().eq([residue]))
        .peekable();
    listed.peek().is_some() && listed.all(|s| same_end(s.position, end))
}

/// The position a `PP=` value names: `Anywhere`, or a terminus in any spelling [`terminus`] reads
/// (`Protein N-term`, `N-terminus`, `Peptide C-term`); `None` for any other text.
pub(super) fn position(value: &str) -> Option<&'static str> {
    if value.eq_ignore_ascii_case(ANYWHERE) {
        return Some(ANYWHERE);
    }
    match terminus(value) {
        Some((end, "")) => Some(end),
        _ => None,
    }
}

/// The terminus a `TA=` entry starts with (`N-term`, `Protein N-term`, `nterm`, `N terminal`)
/// and what follows it: `Q` in `N-term Q`.
fn terminus(entry: &str) -> Option<(&'static str, &str)> {
    let lower = entry.to_ascii_lowercase();
    let scope = ["protein", "peptide", "any"]
        .into_iter()
        .find(|word| lower.starts_with(word));
    let end = lower[scope.map_or(0, str::len)..].trim_start_matches(SEPARATORS);
    let (n, rest) = match end.strip_prefix('n') {
        Some(rest) => (true, rest),
        None => (false, end.strip_prefix('c')?),
    };
    let rest = rest.trim_start_matches(SEPARATORS);
    let rest = ["terminus", "terminal", "term"]
        .into_iter()
        .find_map(|word| rest.strip_prefix(word))?;
    if rest.starts_with(|c: char| c.is_ascii_alphanumeric()) {
        return None;
    }
    let position = match (n, scope == Some("protein")) {
        (true, true) => PROTEIN_N_TERM,
        (true, false) => N_TERM,
        (false, true) => PROTEIN_C_TERM,
        (false, false) => C_TERM,
    };
    let after = &entry[entry.len() - rest.len()..];
    Some((position, after.trim_start_matches(SEPARATORS)))
}

/// The one-letter residue codes of a `TA=` entry: one letter, or several without commas (`STY`,
/// `S/T/Y`, `S T Y`), which must be different upper-case codes of the standard residues and not
/// a word ([`WORDS`]) or part of a terminus; `None` when it is not residues.
fn residue_codes(entry: &str) -> Option<String> {
    let codes: String = entry.split([' ', '/']).collect();
    if codes.len() == 1 && codes.bytes().all(|b| b.is_ascii_alphabetic()) {
        return Some(codes.to_ascii_uppercase());
    }
    let different = |(i, code): (usize, u8)| {
        STANDARD_RESIDUES.contains(&code) && !codes.as_bytes()[..i].contains(&code)
    };
    let listed = !codes.is_empty()
        && codes.bytes().enumerate().all(different)
        && !codes.contains("TERM")
        && !WORDS.contains(&codes.as_str());
    listed.then_some(codes)
}
