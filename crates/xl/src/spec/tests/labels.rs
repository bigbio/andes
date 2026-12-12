//! Tests of how the labelled forms among the declared linkers of a search name the declared
//! light linker they are forms of, so that a reagent family is keyed on the declared set.

use model::crosslinkers::Reagent;

use super::{custom, resolve_label_of, XlDecl};
use crate::crosslinker::{family, label_families, Crosslinker};

const LIGHT: &str = "sites: K, Protein N-term\nintact: {composition: H(10) C(8) O(2)}\n";
const HEAVY: &str = "sites: K, Protein N-term\nintact: {composition: H(6) 2H(4) C(8) O(2)}\n";

fn entry(yaml: &str) -> Crosslinker {
    let r: Reagent = serde_yaml::from_str(yaml).unwrap();
    custom(&r, model::unimod::bundled()).unwrap()
}

fn table(name: &str) -> Crosslinker {
    XlDecl::parse(name)
        .and_then(|d| d.resolve(model::unimod::bundled()))
        .unwrap()
}

fn declared(mut linkers: Vec<Crosslinker>) -> Vec<Crosslinker> {
    resolve_label_of(&mut linkers);
    linkers
}

/// The first two declared linkers of the first reagent family of `linkers`, and its name.
fn family_of(linkers: &[Crosslinker]) -> Option<(String, String, String)> {
    let mut members = label_families(linkers).into_iter().next()?.members;
    members.sort_unstable();
    let (a, b) = (&linkers[members[0]], &linkers[members[1]]);
    Some((a.name.clone(), b.name.clone(), family(a).to_string()))
}

fn named(a: &str, b: &str, f: &str) -> Option<(String, String, String)> {
    Some((a.to_string(), b.to_string(), f.to_string()))
}

/// A custom light entry named `BS3`, a bundled alias of DSS, is the light form of a heavy entry
/// that names `BS3` (which the reagent table turns into `DSS`) and of the table's `BS3-d4`.
#[test]
fn a_labelled_form_names_a_custom_light_entry_that_takes_a_bundled_name() {
    let light = entry(&format!("name: BS3\n{LIGHT}"));
    let heavy = entry(&format!("name: MyBS3-d4\nlabel_of: BS3\n{HEAVY}"));
    assert_eq!(heavy.label_of.as_deref(), Some("DSS"));
    let set = declared(vec![light.clone(), heavy]);
    assert_eq!(set[1].label_of.as_deref(), Some("BS3"));
    assert_eq!(family_of(&set), named("BS3", "MyBS3-d4", "BS3"));
    let set = declared(vec![light, table("BS3-d4")]);
    assert_eq!(set[1].label_of.as_deref(), Some("BS3"));
    assert_eq!(family_of(&set), named("BS3", "DSS-d4", "BS3"));
}

/// A heavy entry may name its custom light entry by one of the light entry's aliases, or by
/// an XLMOD accession the light entry lists, also one that the reagent table gives DSS.
#[test]
fn a_labelled_form_names_a_custom_light_entry_by_its_alias_or_xlmod_accession() {
    let set = declared(vec![
        entry(&format!("name: MyLight\naliases: [ML]\n{LIGHT}")),
        entry(&format!("name: MyLight-d4\nlabel_of: ML\n{HEAVY}")),
    ]);
    assert_eq!(set[1].label_of.as_deref(), Some("MyLight"));
    assert_eq!(family_of(&set), named("MyLight", "MyLight-d4", "MyLight"));
    let set = declared(vec![
        entry(&format!("name: MyBS3\nxlmod: [XLMOD:02000]\n{LIGHT}")),
        entry(&format!("name: MyBS3-d4\nlabel_of: XLMOD:02000\n{HEAVY}")),
    ]);
    assert_eq!(set[1].label_of.as_deref(), Some("MyBS3"));
    assert_eq!(family_of(&set), named("MyBS3", "MyBS3-d4", "MyBS3"));
}

/// Declared linkers of the reagent table keep the families they had, linkers without a label
/// form no family, and a labelled form whose light reagent is not declared keeps its label.
#[test]
fn declared_linkers_without_a_shared_reagent_keep_their_families() {
    let set = declared(vec![table("BS3"), table("BS3-d4")]);
    assert_eq!(set[1].label_of.as_deref(), Some("DSS"));
    assert_eq!(family_of(&set), named("DSS", "DSS-d4", "DSS"));
    let set = declared(vec![table("BS3-d4"), table("DSS-d12")]);
    assert_eq!(family_of(&set), named("DSS-d4", "DSS-d12", "DSS"));
    assert_eq!(
        family_of(&declared(vec![table("BS3"), table("DSSO")])),
        None
    );
    assert_eq!(family_of(&declared(vec![table("DSS-d12")])), None);
    assert_eq!(
        family_of(&declared(vec![table("DSS-d4"), table("BS2G")])),
        None
    );
    let unrelated = declared(vec![
        entry(&format!("name: MyLinker\n{LIGHT}")),
        entry(&format!("name: Other\n{HEAVY}")),
    ]);
    assert_eq!(family_of(&unrelated), None);
    let alone = declared(vec![
        entry(&format!("name: MyLinker-d4\nlabel_of: MyLinker\n{HEAVY}")),
        table("DSSO"),
    ]);
    assert_eq!(alone[0].label_of.as_deref(), Some("MyLinker"));
    assert_eq!(family_of(&alone), None);
    let two_lights = declared(vec![entry(&format!("name: BS3\n{LIGHT}")), table("DSS")]);
    assert_eq!(family_of(&two_lights), None);
    let both = declared(vec![
        entry(&format!("name: BS3\n{LIGHT}")),
        table("DSS"),
        table("DSS-d4"),
    ]);
    assert_eq!(both[2].label_of.as_deref(), Some("DSS"));
}

/// A labelled linker is never taken for the light form of another: two labelled forms of an
/// undeclared light reagent keep that reagent as their family when one of them lists its name
/// as an alias, and a labelled form whose `label_of` the table turns into `DSS` finds the
/// declared custom `BS3`, not an unrelated labelled linker with alias `DSS`.
#[test]
fn a_labelled_form_is_not_the_light_form_of_another() {
    let set = declared(vec![
        entry(&format!(
            "name: MyLinker-d4\nlabel_of: MyLinker\naliases: [MyLinker]\n{HEAVY}"
        )),
        entry(&format!("name: MyLinker-d12\nlabel_of: MyLinker\n{HEAVY}")),
    ]);
    assert_eq!(set[0].label_of.as_deref(), Some("MyLinker"));
    assert_eq!(set[1].label_of.as_deref(), Some("MyLinker"));
    assert_eq!(
        family_of(&set),
        named("MyLinker-d4", "MyLinker-d12", "MyLinker")
    );
    let set = declared(vec![
        entry(&format!("name: BS3\n{LIGHT}")),
        entry(&format!("name: MyBS3-d4\nlabel_of: BS3\n{HEAVY}")),
        entry(
            "name: Other-d4\nlabel_of: Other\naliases: [DSS]\nsites: K\nintact: {composition: 2H(4) C(5) O(2)}\n",
        ),
    ]);
    assert_eq!(set[1].label_of.as_deref(), Some("BS3"));
    assert_eq!(set[2].label_of.as_deref(), Some("Other"));
    assert_eq!(family_of(&set), named("BS3", "MyBS3-d4", "BS3"));
}
