//! Near-identical copies of cross-linked peptides in other proteins.
//!
//! On a proteome-sized database the false inter-links a rescorer accepts are mostly a
//! correct peptide with a wrong partner that is a near-copy of the true one (a homolog one
//! or two residues away, or the same sequence up to I/L). A reversed decoy is never that
//! close, so the decoys undercount these errors. An inter-link whose peptide has such a copy
//! in a protein it does not list is moved to `LinkClass::InterAmbiguous`, which gets no
//! q-value (`crate::xl::fdr::levels_of`).

use std::collections::{HashMap, HashSet};
use std::path::Path;

/// Substitutions (same length, I = L) within which a peptide counts as a near-copy. On the
/// PXD042173 truth set searched against human + library, 44 % of the accepted false
/// inter-link partners were within 2 substitutions of the true library peptide, against
/// 18 % of the decoy partners.
pub(crate) const NEAR_COPY_MAX_SUBSTITUTIONS: usize = 2;

/// The segments of a peptide of length `len`: two peptides within
/// `NEAR_COPY_MAX_SUBSTITUTIONS` substitutions share one of them exactly.
fn segments(len: usize) -> Vec<(usize, usize)> {
    let n = NEAR_COPY_MAX_SUBSTITUTIONS + 1;
    (0..n).map(|k| (k * len / n, (k + 1) * len / n)).collect()
}

/// The bare sequence of a peptide as an andes table writes it (`K.PEPM[UNIMOD:35]K.L`, or
/// `K.PEPK+176.01430K.L` for a modification without an accession), with I read as L.
pub(crate) fn folded(peptide: &str) -> Vec<u8> {
    let core = match peptide.as_bytes() {
        [_, b'.', mid @ .., b'.', _] => mid,
        bare => bare,
    };
    let mut out = Vec::with_capacity(core.len());
    let mut depth = 0usize;
    for &b in core {
        match b {
            b'[' => depth += 1,
            b']' => depth = depth.saturating_sub(1),
            b'A'..=b'Z' if depth == 0 => out.push(if b == b'I' { b'L' } else { b }),
            _ => {}
        }
    }
    out
}

fn substitutions(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

/// For each of `peptides` (folded), the accessions of the proteins of the database `db`, read as
/// a search reads it, holding a near-copy of it, as [`near_copies_in`]. A protein `is_decoy`
/// marks by its accession (the search's `--decoy-prefix` and `--decoy-suffix`) holds no copy, nor
/// does a variant or chain entry of a PEFF file, which repeats its protein.
pub(crate) fn near_copies(
    db: &Path,
    peptides: &[Vec<u8>],
    cap: usize,
    is_decoy: impl Fn(&str) -> bool,
) -> Result<Vec<Vec<String>>, String> {
    let loaded = input::load_protein_database(db, &input::UniProtOptions::default())
        .map_err(|e| format!("{}: {e}", db.display()))?;
    let targets = loaded
        .db
        .proteins
        .iter()
        .filter(|p| p.entry_kind() == model::EntryKind::Reference && !is_decoy(&p.accession));
    Ok(near_copies_in(
        targets.map(|p| (&p.accession, &p.sequence)),
        peptides,
        cap,
    ))
}

/// For each of `peptides` (folded), the accessions of `proteins` (accession and sequence)
/// holding a cleavage-bounded window within `NEAR_COPY_MAX_SUBSTITUTIONS` substitutions of it,
/// at most `cap` per peptide. A window starts at the protein N-terminus, with or without its
/// initiator methionine, or after K/R, and ends at the C-terminus or on K/R (tryptic and Lys-C
/// peptides; the cross-link searches this check was measured on).
pub(crate) fn near_copies_in<A: AsRef<str>, S: AsRef<[u8]>>(
    proteins: impl IntoIterator<Item = (A, S)>,
    peptides: &[Vec<u8>],
    cap: usize,
) -> Vec<Vec<String>> {
    let mut index: HashMap<(usize, usize, &[u8]), Vec<u32>> = HashMap::new();
    let mut lengths: HashSet<usize> = HashSet::new();
    for (i, p) in peptides.iter().enumerate() {
        if p.len() < NEAR_COPY_MAX_SUBSTITUTIONS + 1 {
            continue;
        }
        lengths.insert(p.len());
        for (k, (a, b)) in segments(p.len()).into_iter().enumerate() {
            index
                .entry((p.len(), k, &p[a..b]))
                .or_default()
                .push(i as u32);
        }
    }
    let max_len = lengths.iter().copied().max().unwrap_or(0);
    let mut out: Vec<Vec<String>> = vec![Vec::new(); peptides.len()];
    for (accession, seq) in proteins {
        let accession = accession.as_ref();
        let seq: Vec<u8> = seq
            .as_ref()
            .iter()
            .filter(|b| b.is_ascii_alphabetic())
            .map(|b| match b.to_ascii_uppercase() {
                b'I' => b'L',
                c => c,
            })
            .collect();
        let starts = std::iter::once(0).chain(
            (0..seq.len())
                .filter(|&i| matches!(seq[i], b'K' | b'R') || (i == 0 && seq[i] == b'M'))
                .map(|i| i + 1),
        );
        for s in starts {
            for e in s + 1..=seq.len().min(s + max_len) {
                if !(e == seq.len() || matches!(seq[e - 1], b'K' | b'R')) {
                    continue;
                }
                let len = e - s;
                if !lengths.contains(&len) {
                    continue;
                }
                let w = &seq[s..e];
                for (k, (a, b)) in segments(len).into_iter().enumerate() {
                    let Some(hits) = index.get(&(len, k, &w[a..b])) else {
                        continue;
                    };
                    for &i in hits {
                        let o = &mut out[i as usize];
                        if o.len() < cap
                            && !o.iter().any(|x| x == accession)
                            && substitutions(&peptides[i as usize], w)
                                <= NEAR_COPY_MAX_SUBSTITUTIONS
                        {
                            o.push(accession.to_string());
                        }
                    }
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_table_peptide_folds_to_its_bare_sequence_with_i_as_l() {
        assert_eq!(folded("K.PEPM[UNIMOD:35]IK.L"), b"PEPMLK");
        assert_eq!(folded("TIDEK"), b"TLDEK");
    }

    #[test]
    fn a_modification_written_as_a_mass_leaves_the_flanking_residues_out() {
        assert_eq!(folded("K.PEPK+176.01430IK.L"), b"PEPKLK");
        assert_eq!(folded("R.M+15.99491PEPK+176.01430IK.-"), b"MPEPKLK");
        assert_eq!(folded("PEPK+176.01430IK"), b"PEPKLK");
    }

    #[test]
    fn a_copy_that_starts_after_the_removed_initiator_methionine_is_found() {
        let proteins = [
            ("P1", b"MTLDEAGNSKR".as_slice()),
            ("P2", b"ATLDEAGNSKR".as_slice()),
        ];
        assert_eq!(
            near_copies_in(proteins, &[b"TLDEAGHSK".to_vec()], 8),
            [["P1"]],
            "only a methionine is removed from a protein's N-terminus"
        );
    }

    #[test]
    fn copies_within_two_substitutions_in_cleavage_bounded_windows_are_found() {
        let t = tempfile::tempdir().unwrap();
        let db = t.path().join("db.fasta");
        std::fs::write(
            &db,
            ">P1 one\nMKTLDEAGHSKR\n>P2 two\nAKTIDEAGNSKR\n>P3 three\nAKTWWWWWWSKR\n>P4 four\nATIDEAGHSKR\n",
        )
        .unwrap();
        let hits = near_copies(&db, &[b"TLDEAGHSK".to_vec()], 8, |_| false).unwrap();
        assert_eq!(
            hits[0],
            ["P1", "P2"],
            "P2 is one substitution away (I = L), P3 too far, P4 not cleavage-bounded"
        );
        let capped = near_copies(&db, &[b"TLDEAGHSK".to_vec()], 1, |_| false).unwrap();
        assert_eq!(capped[0], ["P1"]);
        let in_memory = [
            ("P1", b"MKTLDEAGHSKR".as_slice()),
            ("P2", b"AKTIDEAGNSKR".as_slice()),
            ("P3", b"AKTWWWWWWSKR".as_slice()),
            ("P4", b"ATIDEAGHSKR".as_slice()),
        ];
        assert_eq!(
            near_copies_in(in_memory.into_iter(), &[b"TLDEAGHSK".to_vec()], 8),
            hits,
            "the proteins held in memory give the copies the FASTA file gives"
        );
    }

    #[test]
    fn a_fasta_gives_the_copies_of_its_records_held_in_memory_in_file_order() {
        let t = tempfile::tempdir().unwrap();
        let db = t.path().join("db.fasta");
        std::fs::write(&db, ">P1 one\nMKTLDEA\nGHSKR\n>P2 two\nAKTIDEAGNSKR\n").unwrap();
        let peptides = [b"TLDEAGHSK".to_vec()];
        let hits = near_copies(&db, &peptides, 8, |_| false).unwrap();
        assert_eq!(hits[0], ["P1", "P2"], "a copy across a line break is found");
        let in_memory = [
            ("P1", b"MKTLDEAGHSKR".as_slice()),
            ("P2", b"AKTIDEAGNSKR".as_slice()),
        ];
        assert_eq!(near_copies_in(in_memory.into_iter(), &peptides, 8), hits);
        assert_eq!(
            near_copies(&db, &peptides, 1, |_| false).unwrap()[0],
            ["P1"]
        );
    }

    #[test]
    fn every_database_format_a_search_reads_gives_the_same_copies() {
        let t = tempfile::tempdir().unwrap();
        let fasta =
            ">sp|P00001|ONE_HUMAN One\nMKTLDEAGHSKR\n>sp|P00002|TWO_HUMAN Two\nAKTIDEAGNSKR\n";
        let peff = ">sp|P00001|ONE_HUMAN \\PName=One \\VariantSimple=(2|R) \
                    \\Processed=(3|12|PEFF:0001022|mature protein)\nMKTLDEAGHSKR\n\
                    >sp|P00002|TWO_HUMAN \\PName=Two\nAKTIDEAGNSKR\n";
        let gz = |text: &str| {
            let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            std::io::Write::write_all(&mut w, text.as_bytes()).unwrap();
            w.finish().unwrap()
        };
        let xml = [
            ("P00001", "ONE_HUMAN", "MKTLDEAGHSKR"),
            ("P00002", "TWO_HUMAN", "AKTIDEAGNSKR"),
        ]
        .map(|(accession, name, sequence)| {
            format!(
                "<entry dataset=\"Swiss-Prot\"><accession>{accession}</accession>\
                     <name>{name}</name><sequence length=\"12\">{sequence}</sequence></entry>"
            )
        })
        .concat();
        let xml = format!("<uniprot>{xml}</uniprot>");
        let databases = [
            ("db.fasta", fasta.into()),
            ("db.fasta.gz", gz(fasta)),
            ("db.xml", xml.clone().into_bytes()),
            ("db.xml.gz", gz(&xml)),
            ("db.peff", peff.into()),
        ];
        for (name, bytes) in databases {
            let db = t.path().join(name);
            std::fs::write(&db, bytes).unwrap();
            let hits = near_copies(&db, &[b"TLDEAGHSK".to_vec()], 8, |_| false).unwrap();
            assert_eq!(
                hits,
                [["sp|P00001|ONE_HUMAN", "sp|P00002|TWO_HUMAN"]],
                "{name}"
            );
        }
    }

    #[test]
    fn a_record_the_search_refuses_is_an_error_naming_the_database() {
        let t = tempfile::tempdir().unwrap();
        let db = t.path().join("db.fasta");
        std::fs::write(&db, "AKTLDEAGHSKR\n>P1 one\nMKTLDEAGHSKR\n").unwrap();
        let e = near_copies(&db, &[b"TLDEAGHSK".to_vec()], 8, |_| false).unwrap_err();
        assert!(e.contains("db.fasta"), "{e}");
    }

    #[test]
    fn a_decoy_protein_holds_no_near_copy() {
        let t = tempfile::tempdir().unwrap();
        let db = t.path().join("db.fasta");
        std::fs::write(
            &db,
            ">P1\nMKTLDEAGHSKR\n>XXX_P9\nAKTIDEAGNSKR\n>P2_rev\nAKTIDEAGNSKR\n",
        )
        .unwrap();
        let peptide = [b"TLDEAGHSK".to_vec()];
        let with = |suffix: Option<&'static str>| {
            near_copies(&db, &peptide, 8, |a| {
                search::decoy::is_decoy_accession_affix(a, "XXX_", suffix)
            })
            .unwrap()
            .remove(0)
        };
        assert_eq!(
            with(None),
            ["P1", "P2_rev"],
            "XXX_P9 is a decoy of --decoy-prefix"
        );
        assert_eq!(
            with(Some("_rev")),
            ["P1"],
            "P2_rev is a decoy of --decoy-suffix _rev"
        );
    }
}
