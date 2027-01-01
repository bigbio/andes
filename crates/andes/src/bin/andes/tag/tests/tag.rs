use model::mass::{C, C13, H, N, N15, O};

use super::*;

fn mods(fixed: &str, variable: &str) -> Vec<Modification> {
    let mut mods = spec::parse_mod_list(fixed, true).unwrap();
    mods.extend(spec::parse_mod_list(variable, false).unwrap());
    mods
}

fn given_by_mass(items: &str) -> Vec<Modification> {
    let items: Vec<serde_yaml::Value> = serde_yaml::from_str(items).unwrap();
    let list = crate::config::mods::mod_list("search.fixed_mods", &items, true);
    list.unwrap().0
}

#[test]
fn every_kit_has_its_tag_on_lysine_and_the_peptide_n_terminus() {
    let tmt6 = 20.0 * H + 8.0 * C + 4.0 * C13 + N + N15 + 2.0 * O;
    let tmtpro = 25.0 * H + 8.0 * C + 7.0 * C13 + N + 2.0 * N15 + 3.0 * O;
    let itraq4 = 12.0 * H + 4.0 * C + 3.0 * C13 + N + N15 + O;
    let itraq8 = 24.0 * H + 7.0 * C + 7.0 * C13 + 3.0 * N + N15 + 3.0 * O;
    for (label, name, mass) in [
        (IsobaricLabel::Tmt, "TMT6plex", tmt6),
        (IsobaricLabel::TmtPro, "TMTpro", tmtpro),
        (IsobaricLabel::Itraq, "iTRAQ4plex", itraq4),
        (IsobaricLabel::Itraq8, "iTRAQ8plex", itraq8),
    ] {
        let tag = on_amines(label);
        let sites: Vec<String> = tag.iter().map(spec::describe).collect();
        assert_eq!(sites, [format!("{name} (K)"), format!("{name} (N-term)")]);
        for m in &tag {
            assert!(
                (m.mass_delta - mass).abs() < 2e-6,
                "{name}: {}",
                m.mass_delta
            );
            assert!(m.accession.is_some() && m.fixed);
        }
    }
}

#[test]
fn a_list_that_names_any_tag_needs_no_other() {
    for named in [
        "TMT6plex (K)",
        "TMTpro (N-term)",
        "TMT2plex (K)",
        "iTRAQ4plex (Y)",
        "iodoTMT6plex (C)",
        "Label:13C(6)15N(2)+TMT6plex (K)",
    ] {
        assert!(missing(IsobaricLabel::Tmt, &mods(named, "")).is_empty());
        assert!(missing(IsobaricLabel::Tmt, &mods("", named)).is_empty());
    }
    let by_mass = given_by_mass("[{mass: 304.2071, sites: K}]");
    assert!(missing(IsobaricLabel::TmtPro, &by_mass).is_empty());
}

#[test]
fn a_tag_that_lists_lack_is_named_after_its_kit_so_that_it_can_be_added() {
    let lacks = |mods: &[Modification]| untagged(IsobaricLabel::Tmt, mods);
    let by_mass = given_by_mass("[{mass: 304.2071, sites: K}]");
    assert_eq!(lacks(&by_mass).as_deref(), Some("TMTpro (N-term)"));
    for other_mass in ["TMT (K)", "Label:13C(6)15N(2)+TMT6plex (K)"] {
        let lacks = lacks(&mods(other_mass, ""));
        assert_eq!(lacks.as_deref(), Some("TMT6plex (N-term)"), "{other_mass}");
    }
}

#[test]
fn lists_name_the_amines_they_leave_without_a_tag() {
    let left_out = |list: &str| untagged(IsobaricLabel::Tmt, &mods(list, "Oxidation (M)"));
    for (list, items) in [
        ("", Some("TMT6plex (K), TMT6plex (N-term)")),
        (
            "Carbamidomethyl (C), TMT6plex (K)",
            Some("TMT6plex (N-term)"),
        ),
        ("TMT6plex (N-term)", Some("TMT6plex (K)")),
        (
            "TMTpro (K), TMTpro (Protein N-term)",
            Some("TMTpro (N-term)"),
        ),
        (
            "TMT6plex (N-term K)",
            Some("TMT6plex (K), TMT6plex (N-term ACDEFGHILMNPQRSTVWY)"),
        ),
        (
            "TMT6plex (K), Gln->pyro-Glu (N-term Q)",
            Some("TMT6plex (N-term ACDEFGHIKLMNPRSTVWY)"),
        ),
        ("TMT6plex (K), iodoTMT6plex (C)", Some("TMT6plex (N-term)")),
        ("TMT6plex (K), TMT6plex (N-term)", None),
        ("TMT6plex (K), TMT6plex (N-term ACDEFGHIKLMNPQRSTVWY)", None),
        (
            "Gln->pyro-Glu (N-term Q), TMT6plex (K), TMT6plex (N-term ACDEFGHIKLMNPRSTVWY)",
            None,
        ),
        ("TMTpro (K), TMTpro (N-term)", None),
        ("iodoTMT6plex (C)", None),
    ] {
        assert_eq!(left_out(list).as_deref(), items, "{list}");
    }
    let variable = mods("", "TMT6plex (K), TMT6plex (N-term)");
    assert_eq!(untagged(IsobaricLabel::Tmt, &variable), None);
}

#[test]
fn a_variable_tag_on_the_protein_n_terminus_takes_the_n_terminal_site() {
    let variable = |list: &str| spec::parse_mod_list(list, false).unwrap();
    let why = |list: &str| taken_site(IsobaricLabel::Tmt, &variable(list));
    let taken = why("TMT6plex (Protein N-term)").unwrap();
    assert!(taken.contains("TMT6plex (N-term)"), "{taken}");
    assert_eq!(why("Oxidation (M), Acetyl (Protein N-term)"), None);
}

#[test]
fn a_residue_holds_the_tag_alone_or_stacked_on_another_modification() {
    let of =
        |list: &str| -> &'static Modification { Box::leak(Box::new(mods(list, "").remove(0))) };
    let (tag, acetyl) = (of("TMT6plex (N-term)"), of("Acetyl (K)"));
    let stacked = Modification {
        name: "stacked".into(),
        mass_delta: tag.mass_delta + acetyl.mass_delta,
        parts: vec![acetyl, tag],
        ..acetyl.clone()
    };
    assert!(holds_tag(tag) && holds_tag(&stacked));
    assert!(!holds_tag(acetyl));
}
