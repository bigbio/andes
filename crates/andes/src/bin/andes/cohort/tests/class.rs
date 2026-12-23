use super::*;
use crate::cohort::Mods;

fn mods(fixed: &str, variable: &str) -> ProjectMods {
    let items = |s: &str| crate::cohort::mod_items(s);
    ProjectMods::new(&Mods {
        fixed: items(fixed),
        variable: items(variable),
    })
    .unwrap()
}

fn class(variable: &str) -> Result<FractionClass, String> {
    class_of(&mods("Carbamidomethyl (C), TMTpro (N-term)", variable), None)
}

#[test]
fn class_from_variable_mods() {
    assert_eq!(class("Oxidation (M)"), Ok(FractionClass::Global));
    assert_eq!(class("Oxidation (M), Phospho (STY)"), Ok(FractionClass::Phospho));
    assert_eq!(
        class("Oxidation (M), TMTpro (K), Acetyl (K)"),
        Ok(FractionClass::Acetyl)
    );
    assert_eq!(class("Oxidation (M), TMTpro (K), GG (K)"), Ok(FractionClass::Ubiquityl));
    assert_eq!(class("GlyGly (K)"), Ok(FractionClass::Ubiquityl));
    assert_eq!(class("UNIMOD:121 (K)"), Ok(FractionClass::Ubiquityl));
    assert_eq!(
        class("Oxidation (M), Acetyl (Protein N-term)"),
        Ok(FractionClass::Global),
        "N-terminal acetyl is not an acetyl enrichment"
    );
}

#[test]
fn two_classes_need_an_override() {
    let m = mods("Carbamidomethyl (C)", "Phospho (STY), GG (K)");
    assert!(class_of(&m, None).unwrap_err().contains("two fraction classes"));
    assert_eq!(
        class_of(&m, Some(FractionClass::Ubiquityl)),
        Ok(FractionClass::Ubiquityl)
    );
}

#[test]
fn ptyr_is_chosen_by_override_only() {
    let m = mods("Carbamidomethyl (C)", "Phospho (Y)");
    assert_eq!(class_of(&m, None), Ok(FractionClass::Phospho));
    assert_eq!(
        class_of(&m, Some(FractionClass::PhosphoTyr)),
        Ok(FractionClass::PhosphoTyr)
    );
    assert_eq!(FractionClass::PhosphoTyr.name(), "ptyr");
}

#[test]
fn the_plan_records_each_runs_class_and_the_override() {
    use crate::cohort::tests::{cfg, sdrf, write};
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r2.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n  overrides:\n    - {project: A, search: {variable_mods: \"Oxidation (M), Phospho (STY)\"}}\n    - {project: B, class: ptyr, search: {variable_mods: \"Phospho (Y)\"}}\n");
    let p = crate::cohort::plan(&c, d).unwrap();
    let of = |proj: &str| p.runs.iter().find(|r| r.project == proj).unwrap().class;
    assert_eq!(of("A"), FractionClass::Phospho);
    assert_eq!(of("B"), FractionClass::PhosphoTyr);
    let json = serde_json::to_value(&p).unwrap();
    assert_eq!(json["runs"][1]["class"], "ptyr");
}

#[test]
fn two_classes_in_one_project_are_a_plan_error_naming_it() {
    use crate::cohort::tests::{cfg, sdrf, write};
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n  overrides:\n    - {project: A, search: {variable_mods: \"Phospho (STY), GG (K)\"}}\n");
    let e = crate::cohort::plan(&c, d).unwrap_err();
    assert!(
        e.errors.iter().any(|m| m.starts_with("A:") && m.contains("two fraction classes")),
        "{:?}",
        e.errors
    );
}
