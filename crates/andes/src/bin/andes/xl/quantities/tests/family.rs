//! Tests of the labelled reagent family: the channel of each linker, the species of a match
//! and the ions of a pair in each channel.

use clap::Parser;
use model::amino_acid::AminoAcid;
use model::mass::D_H;
use model::modification::{ModLocation, ResidueSpec};
use quant::label::SPAN_SLOTS;
use search::candidates::Candidate;
use search::crosslinks::PeptideHit;
use xl::crosslinker::LinkForm;
use xl::sites::LinkSite;

use super::*;
use crate::xl::csms::{envelope_formula, pair_formula};

#[derive(Parser, Debug)]
struct Wrap {
    #[command(flatten)]
    args: Cli,
}

pub(in crate::xl::quantities) fn cli(extra: &[&str]) -> Cli {
    let argv = std::iter::once("andes").chain(extra.iter().copied());
    Wrap::try_parse_from(argv).expect("flags parse").args
}

pub(in crate::xl::quantities) fn linker(spec: &str) -> Crosslinker {
    xl::spec::XlDecl::parse(spec)
        .and_then(|d| d.resolve(model::unimod::bundled()))
        .expect("bundled reagent")
}

/// A peptide of `sequence` with `modification` on each residue at the positions `at`.
pub(in crate::xl::quantities) fn peptide(
    sequence: &[u8],
    at: &[usize],
    modification: Option<&'static Modification>,
) -> Peptide {
    let residues = sequence
        .iter()
        .enumerate()
        .map(|(i, &r)| {
            let mut aa = AminoAcid::standard(r).expect("standard residue");
            if at.contains(&i) {
                aa.mod_ = modification;
            }
            aa
        })
        .collect();
    Peptide::new(residues, b'K', b'A')
}

/// The candidate table of `linker` holding `peptides`.
pub(in crate::xl::quantities) fn table(peptides: Vec<Peptide>, linker: &Crosslinker) -> XlRun {
    let candidates = peptides
        .into_iter()
        .enumerate()
        .map(|(i, peptide)| Candidate {
            peptide,
            protein_index: 0,
            start_offset_in_protein: 10 * i,
            is_decoy: false,
            is_protein_n_term: false,
            is_protein_c_term: false,
        })
        .collect();
    XlRun {
        linker: linker.clone(),
        table: XlCandidates::from_candidates(candidates, linker),
    }
}

/// The index of the peptide whose sequence and modifications are those of `p` in `run`.
pub(in crate::xl::quantities) fn index_of(run: &XlRun, p: &Peptide) -> u32 {
    let key = |q: &Peptide| {
        q.residues
            .iter()
            .map(|aa| (aa.residue, aa.mod_.map(|m| m.name.clone())))
            .collect::<Vec<_>>()
    };
    let i = run
        .table
        .peptides()
        .iter()
        .position(|x| key(&x.peptide) == key(p))
        .expect("peptide in the table");
    i as u32
}

/// A match of the peptides at `alpha` and `beta`, each linked at its second residue.
pub(in crate::xl::quantities) fn csm(alpha: u32, beta: u32, charge: u8) -> Csm {
    let hit = |pep: u32| PeptideHit {
        pep,
        site: LinkSite {
            pos: 1,
            n_term: false,
            c_term: false,
        },
        form: LinkForm::Intact,
        score: 1.0,
        form_scores: Default::default(),
        n_sites: 1,
        site_margin: None,
        gap_next: None,
        mass_err_ppm: 0.0,
        ms3: None,
    };
    Csm {
        alpha: hit(alpha),
        beta: hit(beta),
        pair_key: [Vec::new(), Vec::new()],
        pair_score: 1.0,
        second_pair_score: None,
        second_pair: None,
        kind: search::crosslinks::PairKind::Full,
        iso: 0,
        class: xl::decoy::PairClass::TT,
        intra: false,
        homotypic: false,
        precursor_err_ppm: 0.0,
        b_stub_ions: 0,
        n_mass_pairs: 1,
        alpha_doublet: None,
        beta_doublet: None,
        rescores: Default::default(),
        frag: Default::default(),
        charge,
    }
}

/// The family of `DSS; DSS-d4` searched in that order.
pub(in crate::xl::quantities) fn dss_family() -> Family {
    let runs = [
        table(Vec::new(), &linker("DSS")),
        table(Vec::new(), &linker("DSS-d4")),
    ];
    Family::of(&runs, &cli(&[]))
        .expect("one family")
        .expect("a family")
}

fn leak(m: Modification) -> &'static Modification {
    Box::leak(Box::new(m))
}

/// The modification of the monolink `name` of `reagent` on lysine.
pub(in crate::xl::quantities) fn monolink(reagent: &str, name: &str) -> &'static Modification {
    let l = linker(reagent);
    let m = l
        .monolinks
        .iter()
        .find(|m| m.name == name)
        .expect("monolink of the reagent");
    leak(Modification {
        accession: m.accession.clone(),
        ..Modification::new(
            m.name.clone(),
            m.mass,
            ResidueSpec::Specific(b'K'),
            ModLocation::Anywhere,
            false,
        )
    })
}

#[test]
fn the_family_gives_each_searched_linker_its_channel_lightest_first() {
    let runs = [
        table(Vec::new(), &linker("DSS-d4")),
        table(Vec::new(), &linker("DSS")),
    ];
    let f = Family::of(&runs, &cli(&["--lfq-tol", "5ppm"]))
        .expect("one family")
        .expect("a family");
    assert_eq!(f.name, "DSS");
    assert_eq!(f.labels, vec!["DSS", "DSS-d4"]);
    assert_eq!(f.channel_of_linker, vec![1, 0]);
    assert_eq!(f.tol_ppm, 5.0);
    assert!(f
        .monolinks
        .iter()
        .any(|(name, _, c)| name == "DSS-d4:water" && *c == 1));
    assert!(f.monolinks.iter().any(|(_, _, c)| *c == 0));
    let d = cli(&[]);
    assert_eq!(
        (f.p_2h, f.p_heavy),
        (d.label_2h_enrichment_chemical, d.label_heavy_enrichment)
    );
}

#[test]
fn label_free_linkers_have_no_family() {
    let runs = [
        table(Vec::new(), &linker("DSS")),
        table(Vec::new(), &linker("DSSO")),
    ];
    assert_eq!(Family::of(&runs, &cli(&[])), Ok(None));
    assert_eq!(Family::of(&runs[..1], &cli(&["--mbr"])), Ok(None));
}

#[test]
fn a_family_refuses_what_it_cannot_quantify_as_channels() {
    let pair = [
        table(Vec::new(), &linker("DSS")),
        table(Vec::new(), &linker("DSS-d4")),
    ];
    let refused =
        |runs: &[XlRun], flags: &[&str], fragment: &str| match Family::of(runs, &cli(flags)) {
            Err(e) => assert!(e.contains(fragment), "{e}"),
            Ok(f) => panic!("{flags:?} gave {f:?}"),
        };
    refused(&pair, &["--mbr"], "--mbr");
    refused(&pair, &["--lfq-tol", "0.01Da"], "ppm");
    let with_other = [
        table(Vec::new(), &linker("DSS")),
        table(Vec::new(), &linker("DSS-d4")),
        table(Vec::new(), &linker("DSSO")),
    ];
    refused(&with_other, &[], "DSSO is not a form of DSS");
}

#[test]
fn a_heavy_match_with_its_own_monolink_is_a_multi_unit_species() {
    let f = dss_family();
    let heavy = linker("DSS-d4");
    let plain = peptide(b"AKVKR", &[], None);
    let mono = peptide(b"AKVKR", &[3], Some(monolink("DSS-d4", "DSS-d4:water")));
    let other = peptide(b"GKLR", &[], None);
    let run = table(vec![plain.clone(), mono.clone(), other.clone()], &heavy);
    let (p, m, o) = (
        index_of(&run, &plain),
        index_of(&run, &mono),
        index_of(&run, &other),
    );
    assert_eq!(species(&csm(p, o, 3), &run.table, 1, &f), Species::Plain);
    assert_eq!(
        species(&csm(m, o, 3), &run.table, 1, &f),
        Species::MultiUnit
    );
    assert_eq!(
        species(&csm(o, m, 3), &run.table, 1, &f),
        Species::MultiUnit
    );
}

#[test]
fn a_light_match_with_the_heavy_monolink_is_a_mixed_channel_species() {
    let f = dss_family();
    let light = linker("DSS");
    let mono = peptide(b"AKVKR", &[3], Some(monolink("DSS-d4", "DSS-d4:water")));
    let other = peptide(b"GKLR", &[], None);
    let run = table(vec![mono.clone(), other.clone()], &light);
    let (m, o) = (index_of(&run, &mono), index_of(&run, &other));
    assert_eq!(
        species(&csm(m, o, 3), &run.table, 0, &f),
        Species::MixedChannel
    );
}

#[test]
fn a_monolink_of_a_form_that_was_not_searched_is_a_mixed_channel_species() {
    let (d4, d12) = (linker("BS3-d4"), linker("BS3-d12"));
    let runs = [table(Vec::new(), &d4), table(Vec::new(), &d12)];
    let f = Family::of(&runs, &cli(&[]))
        .expect("one family")
        .expect("a family");
    assert_eq!(f.labels, vec!["DSS-d4", "DSS-d12"]);
    assert!(
        f.monolinks.iter().all(|(_, _, c)| *c < 2),
        "no channel added"
    );
    let water = monolink("DSS", "Xlink:DSS[156]");
    let light = peptide(b"AKVKR", &[3], Some(water));
    let own = peptide(b"AKVKR", &[3], Some(monolink("DSS-d4", "DSS-d4:water")));
    let plain = peptide(b"AKVKR", &[], None);
    let other = peptide(b"GKLR", &[], None);
    let run = table(
        vec![light.clone(), own.clone(), plain.clone(), other.clone()],
        &d4,
    );
    let at = |p: &Peptide| index_of(&run, p);
    let o = at(&other);
    for c in 0..2 {
        assert_eq!(
            species(&csm(at(&light), o, 3), &run.table, c, &f),
            Species::MixedChannel,
            "the light DSS monolink in channel {c}"
        );
    }
    assert_eq!(
        species(&csm(at(&own), o, 3), &run.table, 0, &f),
        Species::MultiUnit
    );
    assert_eq!(
        species(&csm(at(&plain), o, 3), &run.table, 0, &f),
        Species::Plain
    );
}

#[test]
fn a_monolink_inside_a_combined_modification_is_found_through_its_components() {
    let f = dss_family();
    let water = &linker("DSS").monolinks[0];
    let own = monolink("DSS", &water.name);
    let acetyl = leak(Modification::new(
        "Acetyl".to_string(),
        42.010_565,
        ResidueSpec::Wildcard,
        ModLocation::NTerm,
        false,
    ));
    let combined = leak(Modification {
        parts: vec![acetyl, own],
        ..Modification::new(
            "Acetyl+monolink".to_string(),
            acetyl.mass_delta + own.mass_delta,
            ResidueSpec::Specific(b'K'),
            ModLocation::NTerm,
            false,
        )
    });
    let mono = peptide(b"KAKVR", &[0], Some(combined));
    let other = peptide(b"GKLR", &[], None);
    let run = table(vec![mono.clone(), other.clone()], &linker("DSS"));
    let (m, o) = (index_of(&run, &mono), index_of(&run, &other));
    assert_eq!(
        species(&csm(m, o, 3), &run.table, 0, &f),
        Species::MultiUnit
    );
    assert_eq!(
        species(&csm(m, o, 3), &run.table, 1, &f),
        Species::MixedChannel
    );
}

#[test]
fn the_heavy_channel_lies_four_deuterium_spacings_above_the_light_one() {
    let mut f = dss_family();
    f.p_2h = 0.99;
    let (a, b) = (
        peptide(b"LVNEVTEFAKTCVADESAENCDK", &[], None),
        peptide(b"ALVLIAFAQYLQQCPFEDHVK", &[], None),
    );
    let z = 3u8;
    let ions = channel_ions(&a, &b, z, &f);
    assert_eq!(ions.len(), 2);
    let (light, heavy) = (&ions[0], &ions[1]);
    let spacing = heavy.mono_mz - light.mono_mz;
    assert!(
        (spacing - 4.0 * D_H / f64::from(z)).abs() < 1e-5,
        "{spacing}"
    );
    assert_eq!(light.model.values().len(), SPAN_SLOTS);
    assert!((light.model.values().iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert_eq!(light.model.at(-1), 0.0);
    assert!((light.envelope.iter().sum::<f64>() - 1.0).abs() < 1e-12);

    let mut natural = pair_formula(&a, &b, &f.members[1]);
    natural.h -= 4;
    let l = natural.envelope(SPAN_ISOTOPES);
    let (q, p) = (0.01f64, 0.99f64);
    let s1 = 4.0 * q * p.powi(3);
    let s2 = 6.0 * q * q * p * p;
    let total = l.iter().sum::<f64>() * (p.powi(4) + s1 + s2);
    let at_minus_2 = heavy.model.at(-2) * total;
    assert!(
        (at_minus_2 - s2 * l[0]).abs() < 1e-12,
        "{at_minus_2} vs {}",
        s2 * l[0]
    );
    let at_minus_1 = heavy.model.at(-1) * total;
    assert!((at_minus_1 - (s1 * l[0] + s2 * l[1])).abs() < 1e-12);
    for (ion, linker) in ions.iter().zip(&f.members) {
        let traced = traced_envelope(&envelope_formula(&a, &b, linker).envelope(ENVELOPE_ISOTOPES));
        assert_eq!((&ion.envelope, ion.isotope_share), (&traced.0, traced.1));
    }
}

/// A fixed heavy atom of a labelled reagent is fully enriched: it moves the monoisotope and
/// adds no isotope spread, so each channel traces the envelope label-free quantification
/// traces for its linker (`envelope_formula`), not that of its natural formula, which would
/// spread the six 13C of DSA-13C6 over the envelope a second time.
#[test]
fn a_channel_traces_its_envelope_without_the_fixed_heavy_atoms_of_its_reagent() {
    let runs = [
        table(Vec::new(), &linker("DSA")),
        table(Vec::new(), &linker("DSA-13C6")),
    ];
    let f = Family::of(&runs, &cli(&[]))
        .expect("one family")
        .expect("a family");
    let (a, b) = (
        peptide(b"LVNEVTEFAKTCVADESAENCDK", &[], None),
        peptide(b"ALVLIAFAQYLQQCPFEDHVK", &[], None),
    );
    let ions = channel_ions(&a, &b, 3, &f);
    assert_eq!(ions.len(), 2);
    for (ion, linker) in ions.iter().zip(&f.members) {
        let traced = traced_envelope(&envelope_formula(&a, &b, linker).envelope(ENVELOPE_ISOTOPES));
        assert_eq!(
            (&ion.envelope, ion.isotope_share),
            (&traced.0, traced.1),
            "{}",
            linker.name
        );
    }
    let natural =
        traced_envelope(&pair_formula(&a, &b, &f.members[1]).envelope(ENVELOPE_ISOTOPES)).0;
    let (light, heavy) = (&ions[0], &ions[1]);
    assert_ne!(heavy.envelope, natural, "DSA-13C6 traced as natural carbon");
    let mono_share = |ion: &ChannelIon| ion.envelope[0] * ion.isotope_share;
    assert!(
        mono_share(heavy) > mono_share(light),
        "six fewer carbons that spread put more of the envelope on the monoisotope: {} vs {}",
        mono_share(heavy),
        mono_share(light)
    );
}
