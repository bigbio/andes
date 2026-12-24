use super::*;
use crate::cohort::class::FractionClass;
use crate::cohort::Mods;

use model::{AminoAcidSetBuilder, Terminus};

fn mods(fixed: &str, variable: &str) -> ProjectMods {
    let items = |s: &str| crate::cohort::mod_items(s);
    ProjectMods::new(&Mods {
        fixed: items(fixed),
        variable: items(variable),
    })
    .unwrap()
}

fn global() -> ProjectMods {
    mods(
        "Carbamidomethyl (C), TMTpro (N-term), TMTpro (K)",
        "Oxidation (M)",
    )
}

fn acetyl() -> ProjectMods {
    mods(
        "Carbamidomethyl (C), TMTpro (N-term)",
        "Oxidation (M), TMTpro (K), Acetyl (K)",
    )
}

fn gg() -> ProjectMods {
    mods(
        "Carbamidomethyl (C), TMTpro (N-term)",
        "Oxidation (M), TMTpro (K), GG (K)",
    )
}

fn phospho() -> ProjectMods {
    mods(
        "Carbamidomethyl (C), TMTpro (N-term), TMTpro (K)",
        "Oxidation (M), Phospho (STY)",
    )
}

fn key(p: &str, m: &ProjectMods) -> String {
    decompose(p, m).unwrap().key()
}

#[test]
fn decomposes_real_rows() {
    assert_eq!(
        key(
            "K.K+346.21771LHEEELQELQAQLQEQHVQLDVDVSK+304.20715PDLTAALR.D",
            &acetyl()
        ),
        "K[UNIMOD:1]LHEEELQELQAQLQEQHVQLDVDVSKPDLTAALR"
    );
    assert_eq!(
        key(
            "K.K+418.25007LHEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D",
            &gg()
        ),
        "K[UNIMOD:121]LHEEELQELQAQLQEQHVQLDVDVSK[UNIMOD:121]PDLTAALR"
    );
    assert_eq!(
        key(
            "R.M+320.20206LPHAPGVQM+15.99492QALPEDAVHEDS+79.96633GDEDGEDPDK+304.20715R.L",
            &phospho()
        ),
        "M[UNIMOD:35]LPHAPGVQM[UNIMOD:35]QALPEDAVHEDS[UNIMOD:21]GDEDGEDPDKR"
    );
    assert_eq!(
        key("R.G+304.20715LGHQVATDALVAM+15.99492EK+42.01056.A", &acetyl()),
        "GLGHQVATDALVAM[UNIMOD:35]EK[UNIMOD:1]"
    );
    assert_eq!(
        key("R.N+304.20715HSGGC+57.02146K+304.20715.L", &global()),
        "NHSGGC[UNIMOD:4]K"
    );
}

#[test]
fn an_unexplained_mass_is_an_error_naming_the_token_and_peptide() {
    let e = decompose("R.AS+12.34500PEK.L", &phospho()).unwrap_err();
    assert!(e.contains("+12.34500") && e.contains("R.AS+12.34500PEK.L"), "{e}");
}

#[test]
fn isoleucine_folds_to_leucine_in_the_key() {
    assert_eq!(
        key("R.I+304.20715PEK+304.20715.L", &global()),
        key("R.L+304.20715PEK+304.20715.L", &global())
    );
}

#[test]
fn key_strips_labels_across_plexes() {
    let itraq = mods(
        "Carbamidomethyl (C), iTRAQ4plex (N-term), iTRAQ4plex (K)",
        "Oxidation (M)",
    );
    let tmt = global();
    assert_eq!(
        key("R.A+144.10206SPEK+144.10206.L", &itraq),
        key("R.A+304.20715SPEK+304.20715.L", &tmt)
    );
    assert_eq!(key("R.A+304.20715SPEK+304.20715.L", &tmt), "ASPEK");
}

#[test]
fn class_carries_its_mod_on_its_residues() {
    let form = |p: &str, m: &ProjectMods| decompose(p, m).unwrap();
    assert!(FractionClass::Acetyl.carries(&form(
        "K.K+346.21771LHEEELQELQAQLQEQHVQLDVDVSK+304.20715PDLTAALR.D",
        &acetyl()
    )));
    assert!(!FractionClass::Acetyl.carries(&form("R.A+304.20715SPEK+304.20715.L", &acetyl())));
    assert!(FractionClass::Ubiquityl.carries(&form(
        "K.T+304.20715EAAK+114.04293EESQQMVLDLEDLDNLQTPESVLLSAVSGEDTQDR.T",
        &gg()
    )));
    assert!(FractionClass::Phospho.carries(&form(
        "R.P+304.20715LQLPGAEGPALS+79.96633DGEEGGGEPGAGGGAAGAAGAGR.R",
        &phospho()
    )));
    assert!(!FractionClass::Global.carries(&form(
        "R.P+304.20715LQLPGAEGPALS+79.96633DGEEGGGEPGAGGGAAGAAGAGR.R",
        &phospho()
    )));
    let nterm = mods("TMTpro (K)", "Acetyl (Protein N-term)");
    assert!(
        !FractionClass::Acetyl.carries(&form("_.A+42.01056SPEK+304.20715.L", &nterm)),
        "N-terminal acetyl is not acetyl-K"
    );
}

#[test]
fn a_mass_with_two_placements_keys_the_residue_modification() {
    let m = mods(
        "Carbamidomethyl (C), TMTpro (N-term)",
        "Oxidation (M), TMTpro (K), Acetyl (K), Acetyl (N-term)",
    );
    let f = decompose("K.K+346.21771LHEESR.D", &m).unwrap();
    assert!(f.ambiguous);
    assert_eq!(f.key(), "K[UNIMOD:1]LHEESR");
    assert!(FractionClass::Acetyl.carries(&f));
    let plain = decompose("K.K+346.21771LHEESK+304.20715PDLTAALR.D", &acetyl()).unwrap();
    assert!(!plain.ambiguous);
}

#[test]
fn two_fixed_modifications_of_one_residue_are_one_token() {
    let m = mods("Label:13C(6) (K), TMTpro (K)", "Oxidation (M)");
    let f = decompose("K.PEPK+310.22728.L", &m).unwrap();
    assert!(!f.ambiguous);
    assert_eq!(f.key(), "PEPK[UNIMOD:188]", "6.02013 + 304.20715");
}

#[test]
fn a_fixed_protein_terminal_modification_is_only_on_protein_termini() {
    let m = mods("Acetyl (Protein N-term)", "Oxidation (M)");
    assert_eq!(
        decompose("K.M+15.99492PEPR.L", &m).unwrap().key(),
        "M[UNIMOD:35]PEPR"
    );
    assert_eq!(
        decompose("_.M+58.00548PEPR.L", &m).unwrap().key(),
        "[UNIMOD:1]-M[UNIMOD:35]PEPR",
        "42.01057 + 15.99492"
    );
}

#[test]
fn every_modified_residue_of_the_search_is_the_sum_of_its_modifications() {
    let project = mods(
        "Carbamidomethyl (C), Label:13C(6) (K), TMTpro (K), TMTpro (N-term), \
         Acetyl (Protein N-term)",
        "Oxidation (M), Phospho (STY), Amidated (C-term), Methyl (Protein C-term)",
    );
    let set = AminoAcidSetBuilder::new_standard()
        .add_mods(project.all().to_vec())
        .build()
        .unwrap();
    let mut checked = 0;
    for &residue in b"ACDEFGHIKLMNPQRSTVWY" {
        for n in Terminus::ALL {
            for c in Terminus::ALL {
                for aa in set.forms(residue, n, c) {
                    let Some(m) = aa.mod_ else { continue };
                    let before = if n == Terminus::No { "G" } else { "" };
                    let after = if c == Terminus::No { "G" } else { "" };
                    let peptide = format!("{before}{}{:+.5}{after}", residue as char, m.mass_delta);
                    let form = decompose(&peptide, &project)
                        .unwrap_or_else(|e| panic!("{n:?} {c:?} {}: {e}", m.name));
                    let mut found: Vec<String> = form.sites.iter().map(|s| s.id.clone()).collect();
                    let mut searched: Vec<String> = match set.stack_parts(m) {
                        Some(parts) => parts.iter().map(|p| mod_id(p)).collect(),
                        None => vec![mod_id(m)],
                    };
                    found.sort();
                    searched.sort();
                    assert_eq!(found, searched, "{peptide} {n:?} {c:?}");
                    assert!(!form.ambiguous, "{peptide} {n:?} {c:?}");
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 200, "{checked}");
}
