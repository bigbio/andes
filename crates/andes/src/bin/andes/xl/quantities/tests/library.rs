//! Tests of the cross-link precursor library: envelopes, formulas and keys.

use model::amino_acid::AminoAcid;
use model::peptide::Peptide;
use quant::formula::Formula;
use xl::crosslinker::Crosslinker;

use super::*;
use crate::xl::csms::{pair_formula, peptidoform};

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

/// A reagent without heavy isotopes has one formula for its report and its envelope, so the
/// envelopes of label-free quantification with such a reagent do not change.
#[test]
fn the_envelope_formula_of_an_unlabelled_link_is_the_reported_formula() {
    let (a, b) = (peptide(b"AAK"), peptide(b"GDK"));
    for name in ["DSS", "DSSO", "EDC", "DSA", "BS2G"] {
        let x = linker(name);
        assert_eq!(
            envelope_formula(&a, &b, &x),
            pair_formula(&a, &b, &x),
            "{name}"
        );
    }
}

/// The six fixed 13C of DSA-13C6 (`H(6) 13C(6) O(2)`) are in its intact mass and not in its
/// envelope: the envelope is that of DSA's pair less six natural carbons, so its monoisotopic
/// peak is larger by 1/0.9893^6, 0.9893 being the natural abundance of 12C (IUPAC). The
/// reported formula counts them as carbon, as it does for DSA.
#[test]
fn the_envelope_of_a_13c_labelled_link_leaves_out_its_heavy_carbons() {
    let (a, b) = (peptide(b"AAK"), peptide(b"GK"));
    let (light, heavy) = (linker("DSA"), linker("DSA-13C6"));
    assert_eq!(pair_formula(&a, &b, &heavy), pair_formula(&a, &b, &light));
    let el = envelope_formula(&a, &b, &light);
    let eh = envelope_formula(&a, &b, &heavy);
    assert_eq!(eh.c + 6, el.c);
    assert_eq!((eh.h, eh.n, eh.o, eh.s), (el.h, el.n, el.o, el.s));
    let neutral = a.mass() + b.mass() + heavy.intact;
    assert!(
        (eh.monoisotopic_mass() + 6.0 * model::mass::C13 - neutral).abs() < 1e-6,
        "{} vs {neutral}",
        eh.monoisotopic_mass()
    );
    let m0 = |f: &Formula| {
        let (env, share) = f.envelope_and_share(ENVELOPE_ISOTOPES);
        env[0] * share
    };
    let ratio = m0(&eh) / m0(&el);
    assert!((ratio - 0.9893_f64.powi(-6)).abs() < 1e-9, "{ratio}");
    let (traced, _) = traced_envelope(&eh.envelope(ENVELOPE_ISOTOPES));
    let (folded, _) = traced_envelope(&pair_formula(&a, &b, &heavy).envelope(ENVELOPE_ISOTOPES));
    assert!(traced[0] > folded[0], "{traced:?} vs {folded:?}");
}

/// The deuterium of DSS-d4 (`H(6) 2H(4) C(8) O(2)`) and DSS-d12 (`H(-2) 2H(12) C(8) O(2)`) is
/// in the intact mass and not in the envelope; the reported formula counts it as hydrogen.
#[test]
fn the_envelope_of_a_deuterated_link_leaves_out_its_deuterium() {
    let (a, b) = (peptide(b"AAK"), peptide(b"GK"));
    let light = linker("DSS");
    let el = envelope_formula(&a, &b, &light);
    for (name, d) in [("DSS-d4", 4), ("DSS-d12", 12)] {
        let heavy = linker(name);
        assert_eq!(
            pair_formula(&a, &b, &heavy),
            pair_formula(&a, &b, &light),
            "{name}"
        );
        let eh = envelope_formula(&a, &b, &heavy);
        assert_eq!(eh.h + d, el.h, "{name}");
        assert_eq!((eh.c, eh.n, eh.o, eh.s), (el.c, el.n, el.o, el.s), "{name}");
        let neutral = a.mass() + b.mass() + heavy.intact;
        assert!(
            (eh.monoisotopic_mass() + f64::from(d) * model::mass::H2 - neutral).abs() < 1e-6,
            "{name}: {} vs {neutral}",
            eh.monoisotopic_mass()
        );
    }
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

mod labelled {
    use super::super::super::family::tests::{csm, dss_family, index_of, monolink, peptide, table};
    use super::*;

    const LINK: SitesOf<'static> = SitesOf {
        residue_pair: "P:2 -- Q:2",
        class: "inter",
        q: 0.01,
    };

    #[test]
    fn a_light_and_a_heavy_match_of_one_link_share_its_pair_sites_and_ion() {
        let f = dss_family();
        let (a, b) = (peptide(b"AKVLR", &[], None), peptide(b"GKLR", &[], None));
        let light = table(vec![a.clone(), b.clone()], &f.members[0]);
        let heavy = table(vec![a.clone(), b.clone()], &f.members[1]);
        let at = |run: &XlRun| csm(index_of(run, &a), index_of(run, &b), 3);
        let mut builder = Builder::default();
        let first = builder.add(&at(&light), &light, Some(&f), LINK, || "P -- Q".into());
        let second = builder.add(&at(&heavy), &heavy, Some(&f), LINK, || {
            panic!("the sites of the link are known")
        });
        assert_eq!(first, second);
        let lib = builder.lib;
        assert_eq!(lib.pairs.len(), 1);
        assert_eq!(lib.pairs[0].linker, "DSS");
        assert_eq!(lib.pairs[0].key, "DSS|AKVLR|GKLR");
        assert_eq!(lib.sites.len(), 1);
        assert_eq!(lib.sites[0].protein_pair, "P -- Q");
        assert_eq!(lib.ions.len(), 1);
        let ion = &lib.ions[0];
        assert_eq!(ion.channels, family::channel_ions(&a, &b, 3, &f));
        assert_eq!(ion.mono_mz, ion.channels[0].mono_mz);
        assert_eq!(ion.envelope, ion.channels[0].envelope);
        let heavy_ion = lib.traced(0, 1);
        assert_eq!(heavy_ion.mono_mz, ion.channels[1].mono_mz);
        assert_eq!(heavy_ion.charge, 3);
        assert_eq!(lib.traced(0, 0).mono_mz, ion.mono_mz);
    }

    #[test]
    fn without_a_family_an_ion_is_its_linker_s_own() {
        let heavy = linker("DSS-d4");
        let (a, b) = (peptide(b"AKVLR", &[], None), peptide(b"GKLR", &[], None));
        let run = table(vec![a.clone(), b.clone()], &heavy);
        let mut builder = Builder::default();
        let m = csm(index_of(&run, &a), index_of(&run, &b), 2);
        builder.add(&m, &run, None, LINK, || "P -- Q".into());
        let lib = builder.lib;
        assert_eq!(lib.pairs[0].key, "DSS-d4|AKVLR|GKLR");
        let ion = &lib.ions[0];
        assert!(ion.channels.is_empty());
        let neutral = a.mass() + b.mass() + heavy.intact;
        assert_eq!(ion.mono_mz, neutral / 2.0 + PROTON);
        let traced = lib.traced(0, 0);
        assert_eq!(
            (traced.mono_mz, traced.envelope, traced.isotope_share),
            (ion.mono_mz, ion.envelope.as_slice(), ion.isotope_share)
        );
        assert_eq!(lib.traced(0, 1).mono_mz, ion.mono_mz);
    }

    #[test]
    fn a_match_with_a_monolink_of_the_family_is_dropped_and_counted() {
        let f = dss_family();
        let water = monolink("DSS-d4", "DSS-d4:water");
        let plain = peptide(b"AKVKR", &[], None);
        let mono = peptide(b"AKVKR", &[3], Some(water));
        let other = peptide(b"GKLR", &[], None);
        let peptides = vec![plain.clone(), mono.clone(), other.clone()];
        let light = table(peptides.clone(), &f.members[0]);
        let heavy = table(peptides, &f.members[1]);
        let on = |run: &XlRun, p: &Peptide| csm(index_of(run, p), index_of(run, &other), 3);
        let mut dropped = Dropped::default();
        let heavy_plain = on(&heavy, &plain);
        assert_eq!(
            dropped.channel(&heavy_plain, 1, &heavy.table, Some(&f)),
            Some(1)
        );
        let light_plain = on(&light, &plain);
        assert_eq!(
            dropped.channel(&light_plain, 0, &light.table, Some(&f)),
            Some(0)
        );
        let heavy_mono = on(&heavy, &mono);
        assert_eq!(
            dropped.channel(&heavy_mono, 1, &heavy.table, Some(&f)),
            None
        );
        let light_mono = on(&light, &mono);
        assert_eq!(
            dropped.channel(&light_mono, 0, &light.table, Some(&f)),
            None
        );
        assert_eq!(
            dropped,
            Dropped {
                multi_unit: 1,
                mixed_channel: 1
            }
        );
        assert_eq!(dropped.channel(&heavy_mono, 1, &heavy.table, None), Some(0));
        assert_eq!(
            dropped,
            Dropped {
                multi_unit: 1,
                mixed_channel: 1
            },
            "label-free quantification drops nothing"
        );
    }
}
