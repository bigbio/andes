//! Token vocabulary of the de novo decoder.
//!
//! The vocabulary is the `vocab.tsv` file beside this module; `scripts/novo/vocab.py` reads the
//! same file, so a token id means the same thing in training and in inference. Ids follow the row
//! order of the file. Isoleucine is mapped to leucine because the two have the same mass.

use crate::rt::RtPeptide;
use std::collections::HashMap;
use std::sync::OnceLock;

/// Longest token sequence the decoder handles; a peptidoform needing more is not scored.
pub const MAX_TOKENS: usize = 40;
pub const PAD: u32 = 0;
pub const BOS: u32 = 1;
pub const EOS: u32 = 2;

const TABLE: &str = include_str!("vocab.tsv");

struct Vocab {
    ids: HashMap<&'static str, u32>,
    names: Vec<&'static str>,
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
        Vocab { ids, names }
    })
}

/// Number of tokens, special tokens included.
pub fn size() -> usize {
    vocab().names.len()
}

/// The token string of an id.
pub fn token(id: u32) -> Option<&'static str> {
    vocab().names.get(id as usize).copied()
}

/// Token ids of a peptidoform, or `None` when it cannot be scored: more than [`MAX_TOKENS`]
/// tokens, a modification outside the vocabulary, a C-terminal modification, two N-terminal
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
        out.push(*ids.get(format!("[UNIMOD:{id}]-").as_str())?);
    }
    for (residue, modification) in peptide.sequence.chars().zip(on_residue) {
        let residue = if residue == 'I' { 'L' } else { residue };
        let token = match modification {
            Some(id) => format!("{residue}[UNIMOD:{id}]"),
            None => residue.to_string(),
        };
        out.push(*ids.get(token.as_str())?);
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
    fn vocabulary_has_no_duplicate_tokens() {
        assert_eq!(vocab().ids.len(), size());
    }
}
