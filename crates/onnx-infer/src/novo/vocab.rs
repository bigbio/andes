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
}
