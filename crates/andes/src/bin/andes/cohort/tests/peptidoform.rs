use super::*;
use crate::cohort::class::FractionClass;
use crate::cohort::Mods;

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
