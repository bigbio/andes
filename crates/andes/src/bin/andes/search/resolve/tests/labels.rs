//! Tests of the label channels a `--label` search adds to the declared modifications.

use super::with_label_mods;
use model::{AminoAcidSetBuilder, Protein, ProteinDb};
use quant::label::LabelSpec;
use search::{enumerate_candidates, SearchIndex, SearchParams};

/// The modification names of each residue of the distinct forms of GASLER in a dimethyl2 search
/// with `variable` declared.
fn forms(variable: &str) -> Vec<Vec<String>> {
    forms_of(b"GASLER", variable)
}

/// `forms` of `peptide`, read from a protein that starts with GASLER.
fn forms_of(peptide: &[u8], variable: &str) -> Vec<Vec<String>> {
    let declared = AminoAcidSetBuilder::new_standard()
        .add_mods(crate::cli::parse_variable_mods(variable).unwrap().0)
        .build()
        .unwrap();
    let aa = with_label_mods(&declared, &LabelSpec::parse("dimethyl2").unwrap()).unwrap();
    let mut params = SearchParams::default_tryptic(aa);
    params.min_length = 6;
    params.max_variable_mods_per_peptide = 1;
    params.max_label_sites = 2;
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: String::new(),
            sequence: b"GASLERAAEFKRASLEK".to_vec(),
            annotation: None,
        }],
    };
    let mut out: Vec<Vec<String>> =
        enumerate_candidates(&SearchIndex::from_target_db(&db, "XXX"), &params, "XXX")
            .filter(|c| !c.is_decoy)
            .filter(|c| {
                c.peptide
                    .residues
                    .iter()
                    .map(|a| a.residue)
                    .eq(peptide.iter().copied())
            })
            .map(|c| {
                let name = |m: &model::Modification| m.name.clone();
                c.peptide
                    .residues
                    .iter()
                    .map(|a| a.mod_.map_or(String::new(), name))
                    .collect()
            })
            .collect();
    out.sort();
    out.dedup();
    out
}

fn ends(n: &str, c: &str) -> Vec<String> {
    let mut v = vec![String::new(); 6];
    (v[0], v[5]) = (n.into(), c.into());
    v
}

#[test]
fn a_modification_named_as_a_label_on_another_residue_is_not_a_label() {
    let forms = forms("Dimethyl (R)");
    for label in ["Dimethyl", "Dimethyl:2H(4)"] {
        for arginine in ["", "Dimethyl"] {
            let want = ends(label, arginine);
            assert!(forms.contains(&want), "{want:?} not in {forms:?}");
        }
    }
}

#[test]
fn a_label_also_declared_as_a_modification_stays_a_label() {
    assert_eq!(forms("Dimethyl (N-term)"), forms(""));
    assert_eq!(forms("Dimethyl (Protein N-term)"), forms(""));
}

#[test]
fn a_first_arginine_keeps_its_label_beside_a_side_chain_modification_of_that_name() {
    let forms = forms_of(b"RASLEK", "Dimethyl (R)");
    for label in ["Dimethyl", "Dimethyl:2H(4)"] {
        let want = ends(label, label);
        assert!(forms.contains(&want), "{want:?} not in {forms:?}");
    }
}
