//! Token vocabulary of the de novo decoder.
//!
//! The vocabulary is the `vocab.tsv` file beside this module; `scripts/novo/vocab.py` reads the
//! same file, so a token id means the same thing in training and in inference. Ids follow the row
//! order of the file. Isoleucine is mapped to leucine because the two have the same mass.
//!
//! A modification without a token of its own becomes a delta-mass token holding its shift in whole
//! daltons (`deltas.tsv`, built from `resources/unimod.obo`). The token follows the residue it sits
//! on, and an N-terminal one comes first. A shift outside the vocabulary's dense range becomes
//! `<dother>`, one token shared by every such shift, so the peptidoform is still scored.

use crate::rt::RtPeptide;
use std::collections::HashMap;
use std::sync::OnceLock;

/// Longest token sequence the decoder handles; a peptidoform needing more is not scored.
pub const MAX_TOKENS: usize = 40;
pub const PAD: u32 = 0;
pub const BOS: u32 = 1;
pub const EOS: u32 = 2;

const TABLE: &str = include_str!("vocab.tsv");
const DELTAS: &str = include_str!("deltas.tsv");

struct Vocab {
    ids: HashMap<&'static str, u32>,
    names: Vec<&'static str>,
    shifts: HashMap<u32, i32>,
}

fn vocab() -> &'static Vocab {
    static VOCAB: OnceLock<Vocab> = OnceLock::new();
    VOCAB.get_or_init(|| {
        let names: Vec<&'static str> = TABLE
            .lines()
            .skip(1)
            .filter_map(|line| line.split('\t').next())
            .collect();
        let ids = names
            .iter()
            .enumerate()
            .map(|(i, name)| (*name, i as u32))
            .collect();
        let shifts = DELTAS
            .lines()
            .skip(1)
            .filter_map(|line| {
                let (id, shift) = line.split_once('\t')?;
                Some((id.parse().ok()?, shift.parse().ok()?))
            })
            .collect();
        Vocab { ids, names, shifts }
    })
}

/// Number of tokens, special tokens included.
pub fn size() -> usize {
    vocab().names.len()
}

/// Fingerprint of the two tables a token id depends on, `vocab.tsv` followed by `deltas.tsv`.
/// `scripts/novo/export.py` writes the same value into a model's manifest, so a decoder trained
/// against another vocabulary is refused rather than scored with token ids that mean something
/// else. A token count alone does not catch it: two tables can hold the same number of different
/// tokens.
pub fn fingerprint() -> u64 {
    model::hash::fnv1a64_extend(model::hash::fnv1a64(TABLE.as_bytes()), DELTAS.as_bytes())
}

/// The peptidoform of a token sequence, in ProForma, or `None` when the sequence holds a token a
/// peptidoform cannot: a special token, a delta-mass bin (which names no particular modification)
/// or an N-terminal modification anywhere but first.
///
/// Token names are already ProForma: a residue is its letter, a modified residue carries its
/// `[UNIMOD:n]` and an N-terminal modification ends in `-`.
pub fn proforma(tokens: &[u32]) -> Option<String> {
    if tokens.is_empty() {
        return None;
    }
    let mut out = String::new();
    for (i, &id) in tokens.iter().enumerate() {
        let name = token(id)?;
        if name.starts_with('<') || (name.ends_with('-') && i > 0) {
            return None;
        }
        out.push_str(name);
    }
    Some(out)
}

/// A token beam search may propose, and the mass it adds to the peptidoform.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Emittable {
    pub id: u32,
    /// Monoisotopic mass the token adds, in daltons.
    pub mass: f64,
    /// An N-terminal modification, which only the first token of a peptidoform may be: that is
    /// the only place [`tokenise`] writes one, so it is the only place the decoder was trained
    /// to read one.
    pub n_terminal_only: bool,
}

/// Monoisotopic mass of an elemental composition as `standard_composition` gives it.
fn composition_mass((c, h, n, o, s): (u32, u32, u32, u32, u32)) -> f64 {
    use model::mass;
    f64::from(c) * mass::C
        + f64::from(h) * mass::H
        + f64::from(n) * mass::N
        + f64::from(o) * mass::O
        + f64::from(s) * mass::S
}

/// Monoisotopic mass of a Unimod modification, or an error naming the accession the bundled
/// table does not hold. A missing `resources/unimod.obo` leaves that table empty, so this fails
/// rather than letting a modification contribute nothing to a candidate's mass.
fn unimod_mass(accession: u32) -> Result<f64, String> {
    match model::unimod::resolve(&format!("UNIMOD:{accession}")) {
        Ok(Some(m)) => Ok(m.mono_mass),
        _ => Err(format!(
            "the de novo vocabulary names UNIMOD:{accession}, which the bundled Unimod table \
             does not hold; resources/unimod.obo is missing or does not match this vocabulary"
        )),
    }
}

/// The tokens beam search may propose, in id order: the unmodified residues, the modified
/// residues and the N-terminal modifications the vocabulary names, each with its exact mass.
///
/// Delta-mass tokens are left out. Their mass is a whole-dalton bin, so a candidate holding one
/// could not be held to a precursor tolerance, and the bin names no modification that could be
/// reported. They stay in the vocabulary for scoring a peptidoform that is already known, where
/// the exact mass comes from the peptidoform rather than from the token.
pub fn emittable() -> Result<&'static [Emittable], String> {
    static SET: OnceLock<Result<Vec<Emittable>, String>> = OnceLock::new();
    SET.get_or_init(build_emittable)
        .as_deref()
        .map_err(Clone::clone)
}

fn build_emittable() -> Result<Vec<Emittable>, String> {
    let mut out = Vec::new();
    for (i, line) in TABLE.lines().skip(1).enumerate() {
        let mut fields = line.split('\t');
        let (Some(_token), Some(kind), Some(residue), Some(unimod)) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return Err(format!(
                "row {} of the de novo vocabulary has fewer than four fields",
                i + 2
            ));
        };
        let accession = || {
            unimod.trim().parse::<u32>().map_err(|_| {
                format!(
                    "row {} of the de novo vocabulary is a {kind} token with no Unimod accession",
                    i + 2
                )
            })
        };
        let residue_mass = || {
            let byte = residue.trim().as_bytes().first().copied().unwrap_or(0);
            model::amino_acid::standard_composition(byte)
                .map(composition_mass)
                .ok_or_else(|| {
                    format!(
                        "row {} of the de novo vocabulary names the residue `{residue}`, which is \
                         not one of the twenty",
                        i + 2
                    )
                })
        };
        let (mass, n_terminal_only) = match kind {
            "residue" => (residue_mass()?, false),
            "modified" => (residue_mass()? + unimod_mass(accession()?)?, false),
            "nterm" => (unimod_mass(accession()?)?, true),
            _ => continue,
        };
        out.push(Emittable {
            id: i as u32,
            mass,
            n_terminal_only,
        });
    }
    Ok(out)
}

/// The token string of an id.
pub fn token(id: u32) -> Option<&'static str> {
    vocab().names.get(id as usize).copied()
}

/// Token shared by every shift the dense delta bins do not reach.
const OTHER: &str = "<dother>";

fn delta_token(unimod: u32) -> Option<u32> {
    let vocab = vocab();
    let shift = vocab.shifts.get(&unimod)?;
    vocab
        .ids
        .get(format!("<d{shift:+}>").as_str())
        .or_else(|| vocab.ids.get(OTHER))
        .copied()
}

/// Token ids of a peptidoform, or `None` when it cannot be scored: more than [`MAX_TOKENS`]
/// tokens, a modification Unimod does not list, a C-terminal modification, two N-terminal
/// modifications or two modifications on one residue.
///
/// Modification positions follow [`RtPeptide`]: 0 is the N terminus, 1 to `n` the residues and
/// `n + 1` the C terminus.
pub fn tokenise(peptide: &RtPeptide) -> Option<Vec<u32>> {
    let ids = &vocab().ids;
    let len = peptide.sequence.len();
    let mut nterm = None;
    let mut on_residue: Vec<Option<u32>> = vec![None; len];
    for &(pos, id) in &peptide.mods {
        if pos == 0 {
            if nterm.replace(id).is_some() {
                return None;
            }
        } else if pos <= len {
            if on_residue[pos - 1].replace(id).is_some() {
                return None;
            }
        } else {
            return None;
        }
    }
    let mut out = Vec::with_capacity(len + 1);
    if let Some(id) = nterm {
        let known = ids.get(format!("[UNIMOD:{id}]-").as_str()).copied();
        out.push(known.or_else(|| delta_token(id))?);
    }
    for (residue, modification) in peptide.sequence.chars().zip(on_residue) {
        let residue = if residue == 'I' { 'L' } else { residue };
        let plain = *ids.get(residue.to_string().as_str())?;
        let known = modification
            .and_then(|id| ids.get(format!("{residue}[UNIMOD:{id}]").as_str()).copied());
        match (modification, known) {
            (None, _) => out.push(plain),
            (Some(_), Some(token)) => out.push(token),
            (Some(id), None) => out.extend([plain, delta_token(id)?]),
        }
    }
    (out.len() <= MAX_TOKENS).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const FIXTURE: &str = include_str!("../../fixtures/novo_tokens.tsv");

    fn tokens(proforma: &str) -> Option<Vec<&'static str>> {
        let peptide = RtPeptide::from_proforma(proforma)?;
        tokenise(&peptide).map(|ids| ids.into_iter().filter_map(token).collect())
    }

    #[test]
    fn shared_fixture_matches_the_python_tokeniser() {
        for line in FIXTURE.lines().skip(1) {
            let (proforma, expected) = line.split_once('\t').unwrap();
            let got = tokens(proforma)
                .map(|t| t.join(" "))
                .unwrap_or_else(|| "-".to_string());
            assert_eq!(got, expected, "{proforma}");
        }
    }

    #[test]
    fn special_ids_are_fixed() {
        assert_eq!(token(PAD), Some("<pad>"));
        assert_eq!(token(BOS), Some("<bos>"));
        assert_eq!(token(EOS), Some("<eos>"));
    }

    #[test]
    fn isoleucine_and_leucine_share_a_token() {
        let a = RtPeptide::from_proforma("AILK").unwrap();
        let b = RtPeptide::from_proforma("ALLK").unwrap();
        assert_eq!(tokenise(&a), tokenise(&b));
    }

    #[test]
    fn an_unlisted_modification_becomes_a_delta_token_after_its_residue() {
        assert_eq!(
            tokens("AAAK[UNIMOD:5]"),
            Some(vec!["A", "A", "A", "K", "<d+43>"])
        );
        assert_eq!(
            tokens("[UNIMOD:5]-AAAK"),
            Some(vec!["<d+43>", "A", "A", "A", "K"])
        );
        assert_eq!(
            tokens("AAAK[UNIMOD:121]"),
            Some(vec!["A", "A", "A", "K[UNIMOD:121]"])
        );
    }

    #[test]
    fn a_shift_outside_the_token_range_falls_back_to_one_token() {
        for proforma in ["AAAK[UNIMOD:50]", "AAAK[UNIMOD:1287]", "AAAK[UNIMOD:213]"] {
            assert_eq!(
                tokens(proforma),
                Some(vec!["A", "A", "A", "K", OTHER]),
                "{proforma}"
            );
        }
    }

    #[test]
    fn a_modification_unimod_does_not_know_is_not_scored() {
        assert_eq!(tokens("AAAK[UNIMOD:999]"), None);
        assert_eq!(tokens("AAAK[UNIMOD:999999]"), None);
    }

    #[test]
    fn sparse_biological_modifications_keep_their_residue() {
        for token in ["R[UNIMOD:7]", "P[UNIMOD:35]", "K[UNIMOD:35]"] {
            let residue = &token[..1];
            assert_eq!(
                tokens(&format!("AA{token}")),
                Some(vec!["A", "A", token]),
                "{residue}"
            );
        }
    }

    #[test]
    fn vocabulary_has_no_duplicate_tokens() {
        assert_eq!(vocab().ids.len(), size());
    }

    fn mass_of(name: &str) -> f64 {
        let id = vocab().ids[name];
        emittable()
            .expect("the emittable set")
            .iter()
            .find(|e| e.id == id)
            .unwrap_or_else(|| panic!("{name} is not emittable"))
            .mass
    }

    #[test]
    fn an_emittable_token_carries_its_monoisotopic_residue_mass() {
        assert!((mass_of("G") - 57.021463735).abs() < 1e-6, "glycine");
        assert!((mass_of("W") - 186.079312952).abs() < 1e-6, "tryptophan");
        assert!(
            (mass_of("C[UNIMOD:4]") - mass_of("C") - 57.021464).abs() < 1e-4,
            "carbamidomethyl adds its Unimod mass to cysteine"
        );
        assert!(
            (mass_of("M[UNIMOD:35]") - mass_of("M") - 15.994915).abs() < 1e-4,
            "oxidation adds one oxygen to methionine"
        );
        assert!(
            (mass_of("[UNIMOD:1]-") - 42.010565).abs() < 1e-4,
            "an N-terminal acetyl carries the modification's mass alone"
        );
    }

    #[test]
    fn only_residue_and_modified_tokens_are_emittable() {
        let set = emittable().expect("the emittable set");
        assert_eq!(set.len(), 49, "19 residues, 23 modified and 7 N-terminal");
        for e in set {
            let name = token(e.id).expect("a named token");
            assert!(
                !name.starts_with("<d"),
                "{name} is a delta-mass bin and cannot be held to a precursor tolerance"
            );
            assert!(e.mass.is_finite(), "{name} has no mass");
            assert!(
                e.mass > 0.0 || e.n_terminal_only,
                "{name} does not add mass, and beam search prunes on the mass of a sequence only \
                 growing after its first token"
            );
            assert_eq!(e.n_terminal_only, name.ends_with('-'), "{name}");
        }
        let ids: Vec<u32> = set.iter().map(|e| e.id).collect();
        let mut sorted = ids.clone();
        sorted.sort_unstable();
        sorted.dedup();
        assert_eq!(
            ids, sorted,
            "the set is in id order and holds no token twice"
        );
        for special in [PAD, BOS, EOS] {
            assert!(!ids.contains(&special), "a special token is not emittable");
        }
    }

    fn id_of(name: &str) -> u32 {
        vocab().ids[name]
    }

    #[test]
    fn a_candidates_tokens_become_a_peptidoform() {
        let ids: Vec<u32> = ["A", "C[UNIMOD:4]", "D", "K"]
            .iter()
            .map(|n| id_of(n))
            .collect();
        assert_eq!(proforma(&ids).as_deref(), Some("AC[UNIMOD:4]DK"));
        let with_nterm: Vec<u32> = ["[UNIMOD:1]-", "S", "K"].iter().map(|n| id_of(n)).collect();
        assert_eq!(proforma(&with_nterm).as_deref(), Some("[UNIMOD:1]-SK"));
        assert_eq!(proforma(&[]), None);
    }

    #[test]
    fn a_candidates_peptidoform_tokenises_back_to_the_same_tokens() {
        for names in [
            vec!["P", "E", "P", "T", "L", "D", "E", "K"],
            vec!["M[UNIMOD:35]", "N", "V", "S", "H", "K"],
            vec!["[UNIMOD:1]-", "A", "C[UNIMOD:4]", "R"],
        ] {
            let ids: Vec<u32> = names.iter().map(|n| id_of(n)).collect();
            let text = proforma(&ids).expect("a peptidoform");
            let peptide = RtPeptide::from_proforma(&text).expect("a readable peptidoform");
            assert_eq!(
                tokenise(&peptide).as_deref(),
                Some(ids.as_slice()),
                "{text} does not tokenise back to the tokens it came from"
            );
        }
    }

    #[test]
    fn a_sequence_holding_a_token_no_peptidoform_can_hold_is_refused() {
        for name in ["<pad>", "<bos>", "<eos>", "<d+57>", "<dother>"] {
            let ids = vec![id_of("A"), id_of(name), id_of("K")];
            assert_eq!(proforma(&ids), None, "{name} is not part of a peptidoform");
        }
        let late_nterm = vec![id_of("A"), id_of("[UNIMOD:1]-")];
        assert_eq!(
            proforma(&late_nterm),
            None,
            "an N-terminal modification cannot follow a residue"
        );
    }

    #[test]
    fn a_modification_that_takes_mass_away_carries_a_negative_mass() {
        for (name, shift) in [("[UNIMOD:27]-", -18.010565), ("[UNIMOD:28]-", -17.026549)] {
            let mass = mass_of(name);
            assert!(
                (mass - shift).abs() < 1e-4,
                "{name} converts the first residue and loses mass: {mass} against {shift}"
            );
        }
    }

    #[test]
    fn every_emittable_token_can_start_a_peptidoform_except_the_n_terminal_ones() {
        let set = emittable().expect("the emittable set");
        let n_terminal = set.iter().filter(|e| e.n_terminal_only).count();
        assert_eq!(n_terminal, 7);
        assert!(
            set.iter().filter(|e| !e.n_terminal_only).count() == 42,
            "the residues and modified residues stay available at every position"
        );
    }
}
