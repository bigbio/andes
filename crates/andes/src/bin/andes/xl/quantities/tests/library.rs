//! Tests of the cross-link precursor library: envelopes, formulas and keys.

use model::amino_acid::AminoAcid;
use model::peptide::Peptide;
use quant::formula::Formula;
use xl::crosslinker::Crosslinker;

use super::*;
use crate::xl::csms::peptidoform;

fn peptide(sequence: &[u8]) -> Peptide {
    let residues = sequence
        .iter()
        .map(|&r| AminoAcid::standard(r).expect("standard residue"))
        .collect();
    Peptide::new(residues, b'K', b'A')
}

fn linker(spec: &str) -> Crosslinker {
    xl::spec::XlDecl::parse(spec)
        .and_then(|d| d.resolve(model::unimod::bundled()))
        .expect("bundled reagent")
}

#[test]
fn the_traced_envelope_holds_the_coverage_and_sums_to_one() {
    let full = [0.1, 0.2, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02];
    let (env, share) = traced_envelope(&full);
    assert_eq!(env.len(), 6);
    assert!((env.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert!((share - 0.95).abs() < 1e-12);
    assert!((env[2] - 0.3 / 0.95).abs() < 1e-12);
}

#[test]
fn the_traced_envelope_keeps_between_the_fewest_and_the_most_isotopes() {
    let (short, share) = traced_envelope(&[0.9, 0.08, 0.02]);
    assert_eq!(short.len(), 3);
    assert!((share - 1.0).abs() < 1e-12);
    let narrow = [0.97, 0.01, 0.01, 0.005, 0.005];
    assert_eq!(traced_envelope(&narrow).0.len(), MIN_ISOTOPES);
    let flat = [1.0 / 30.0; 30];
    assert_eq!(traced_envelope(&flat).0.len(), MAX_ISOTOPES);
    assert_eq!(traced_envelope(&[]), (vec![1.0], 1.0));
    assert_eq!(traced_envelope(&[0.0, 0.0]), (vec![1.0], 1.0));
}

#[test]
fn the_pair_formula_is_both_peptides_and_the_link() {
    let (a, b) = (peptide(b"AAK"), peptide(b"GK"));
    let f = pair_formula(&a, &b, &linker("DSS"));
    let mut expected = Formula::peptide(b"AAK".iter().map(|&r| (r, 0.0)));
    expected.add(Formula::peptide(b"GK".iter().map(|&r| (r, 0.0))));
    assert_eq!(f.c, expected.c + 8);
    assert_eq!(f.h, expected.h + 10);
    assert_eq!(f.o, expected.o + 2);
    assert_eq!((f.n, f.s), (expected.n, expected.s));
    let neutral = a.mass() + b.mass() + linker("DSS").intact;
    assert!(
        (f.monoisotopic_mass() - neutral).abs() < 1e-6,
        "{} vs {neutral}",
        f.monoisotopic_mass()
    );
}

#[test]
fn a_zero_length_link_removes_water() {
    let (a, b) = (peptide(b"AAK"), peptide(b"GDK"));
    let f = pair_formula(&a, &b, &linker("EDC"));
    let neutral = a.mass() + b.mass() + linker("EDC").intact;
    assert!((f.monoisotopic_mass() - neutral).abs() < 1e-6);
}

#[test]
fn a_cross_linked_pair_has_a_wider_envelope_than_one_of_its_peptides() {
    let a = peptide(b"LVNEVTEFAKTCVADESAENCDK");
    let b = peptide(b"ALVLIAFAQYLQQCPFEDHVK");
    let (pair, _) =
        traced_envelope(&pair_formula(&a, &b, &linker("DSS")).envelope(ENVELOPE_ISOTOPES));
    let (single, _) = traced_envelope(&peptide_formula(&a).envelope(ENVELOPE_ISOTOPES));
    assert!(
        pair.len() > single.len(),
        "{} vs {}",
        pair.len(),
        single.len()
    );
    assert!(pair[0] < single[0]);
    let top = pair.iter().copied().fold(0.0, f64::max);
    assert!(
        pair[0] < 0.5 * top,
        "the monoisotopic peak is weak: {pair:?}"
    );
}

#[test]
fn the_peptidoform_has_no_flanking_residues() {
    assert_eq!(peptidoform(&peptide(b"AAK")), "AAK");
}

fn side(peptide: &str, site: usize, kind: &str) -> Side {
    Side {
        peptide: peptide.into(),
        bare: peptide.into(),
        site,
        site_kind: kind.into(),
    }
}

#[test]
fn a_side_key_marks_a_terminal_link() {
    assert_eq!(side_key(&side("AAK", 1, "A")), "AAK@1");
    assert_eq!(side_key(&side("AAK", 1, "nterm")), "AAK@1n");
    assert_eq!(side_key(&side("AAK", 1, "cterm")), "AAK@1c");
}

#[test]
fn the_pair_key_has_no_sites_and_the_sites_key_orders_the_sides() {
    let mut sides = [side("GKGK", 2, "K"), side("AKAK", 4, "K")];
    let (pair, sites) = keys_of(&mut sides, "DSS");
    assert_eq!(pair, "DSS|AKAK|GKGK");
    assert_eq!(sites, "DSS|AKAK@4|GKGK@2");
    assert_eq!(sides[0].peptide, "AKAK");
    let mut isomer = [side("AKAK", 2, "K"), side("GKGK", 2, "K")];
    let (same_pair, other_sites) = keys_of(&mut isomer, "DSS");
    assert_eq!(same_pair, pair, "site isomers are one peptide pair");
    assert_ne!(other_sites, sites);
}

#[test]
fn a_pair_of_one_peptide_orders_its_sides_by_site() {
    let mut sides = [side("AKAK", 4, "K"), side("AKAK", 2, "K")];
    let (pair, sites) = keys_of(&mut sides, "BS3");
    assert_eq!(pair, "BS3|AKAK|AKAK");
    assert_eq!(sites, "BS3|AKAK@2|AKAK@4");
}

#[test]
fn only_the_sites_of_an_inter_protein_link_get_their_protein_pair_q_value() {
    let at = |protein_pair: &str, link: &'static str| Sites {
        pair: 0,
        key: format!("DSS|AKAK@2|GKG@2|{protein_pair}|{link}"),
        sides: [side("AKAK", 2, "K"), side("GKG", 2, "K")],
        residue_pair: String::new(),
        protein_pair: protein_pair.into(),
        link,
        q: 0.0,
        protein_pair_q: Some(1.0),
    };
    let mut sites = vec![
        at("P -- Q", "inter"),
        at("P -- P", "intra"),
        at("P -- R", "inter"),
        at("P -- Q", "inter_ambiguous"),
    ];
    let protein_pairs: HashMap<String, f64> = [("P -- Q", 0.004), ("P -- P", 0.001)]
        .into_iter()
        .map(|(k, q)| (k.to_string(), q))
        .collect();
    set_protein_pair_q(&mut sites, &protein_pairs);
    let q: Vec<Option<f64>> = sites.iter().map(|s| s.protein_pair_q).collect();
    assert_eq!(q, vec![Some(0.004), None, None, None]);
}
