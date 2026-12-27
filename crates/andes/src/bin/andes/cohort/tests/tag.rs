use super::tests::{cfg, flag, write};
use super::*;

const CARBAMIDOMETHYL: &str = "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed";
const LYSINE_TAG: &str = "NT=TMT6plex;AC=UNIMOD:737;TA=K;MT=Fixed";

fn planned(tolerances: &[&str], cells: &[&str], over: &str, config: &str) -> Plan {
    let labels = ["TMT126", "TMT127N", "TMT131"];
    try_planned(&labels, tolerances, cells, over, config).unwrap()
}

fn try_planned(
    labels: &[&str],
    tolerances: &[&str],
    cells: &[&str],
    over: &str,
    config: &str,
) -> Result<Plan, Problems> {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let mut sheet = String::from("source name\tcomment[data file]\tcomment[label]");
    sheet.push_str("\tcomment[precursor mass tolerance]\tcomment[cleavage agent details]");
    cells
        .iter()
        .for_each(|_| sheet.push_str("\tcomment[modification parameters]"));
    for tolerance in tolerances {
        let file = format!("{}.raw", tolerance.replace(' ', "-"));
        write(d, &file, "spectra");
        for label in labels {
            let cells = cells.join("\t");
            let row = format!("\ns\t{file}\t{label}\t{tolerance}\tNT=Trypsin\t{cells}");
            sheet.push_str(&row);
        }
    }
    write(d, "a.sdrf.tsv", &sheet);
    let cohort = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n  overrides:\n";
    let config = format!("{config}{cohort}    - {{project: A, search: {{{over}}}}}\n");
    plan(&cfg(&config), d)
}

fn about_the_tag(p: &Plan) -> Vec<&String> {
    p.warnings
        .iter()
        .filter(|w| w.contains("the peptides are labelled"))
        .collect()
}

#[test]
fn a_project_whose_sheet_lists_no_tag_is_planned_with_it_and_one_warning() {
    let p = planned(&["10 ppm", "20 ppm"], &[CARBAMIDOMETHYL], "", "");
    assert_eq!(p.runs.len(), 2, "one settings group per tolerance");
    for r in &p.runs {
        let fixed = "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)";
        assert_eq!(flag(r, "--fixed-mods"), Some(fixed));
        assert_eq!(list(&r.mods.fixed), fixed);
        assert_eq!(flag(r, "--variable-mods"), Some(""));
    }
    let [warning] = about_the_tag(&p)[..] else {
        panic!("one warning: {:?}", p.warnings);
    };
    assert!(
        warning.starts_with("A: ")
            && warning.contains("a.sdrf.tsv")
            && warning.contains("TMT6plex (K)"),
        "{warning}"
    );
}

#[test]
fn the_planned_tag_is_variable_where_another_variable_modification_takes_its_site() {
    let acetyl = "NT=Acetyl;AC=UNIMOD:1;TA=K;MT=Variable";
    let p = planned(&["10 ppm"], &[CARBAMIDOMETHYL, acetyl], "", "");
    let r = &p.runs[0];
    let (fixed, variable) = (
        "Carbamidomethyl (C), TMT6plex (N-term)",
        "Acetyl (K), TMT6plex (K)",
    );
    assert_eq!(flag(r, "--fixed-mods"), Some(fixed));
    assert_eq!(flag(r, "--variable-mods"), Some(variable));
    assert_eq!(
        (list(&r.mods.fixed), list(&r.mods.variable)),
        (fixed.into(), variable.into())
    );
}

#[test]
fn a_fixed_modification_of_one_n_terminal_residue_leaves_the_planned_tag_on_the_others() {
    let pyro_glu = "Gln->pyro-Glu (N-term Q)";
    let on_others = "TMT6plex (K), TMT6plex (N-term ACDEFGHIKLMNPRSTVWY)";
    let on_all = "TMT6plex (K), TMT6plex (N-term)";
    for (kind, fixed, variable) in [
        ("Fixed", &*format!("{pyro_glu}, {on_others}"), ""),
        ("Variable", on_all, pyro_glu),
    ] {
        let cell = format!("NT=Gln->pyro-Glu;AC=UNIMOD:28;TA=Q;PP=Any N-term;MT={kind}");
        let p = planned(&["10 ppm"], &[&cell], "", "");
        let r = &p.runs[0];
        assert_eq!(flag(r, "--fixed-mods"), Some(fixed), "{kind}");
        assert_eq!(flag(r, "--variable-mods"), Some(variable), "{kind}");
        assert_eq!(
            (list(&r.mods.fixed), list(&r.mods.variable)),
            (fixed.into(), variable.into())
        );
        let [added] = about_the_tag(&p)[..] else {
            panic!("one warning: {:?}", p.warnings);
        };
        assert!(added.contains("the searches add"), "{added}");
    }
}

#[test]
fn the_planned_tag_is_that_of_the_configs_plex_or_else_of_the_labels() {
    for (config, tag) in [
        ("quant: {tmt: tmt16}\n", "TMTpro"),
        ("quant: {lfq: false}\n", "TMT6plex"),
    ] {
        let p = planned(&["10 ppm"], &[CARBAMIDOMETHYL], "", config);
        let fixed = format!("Carbamidomethyl (C), {tag} (K), {tag} (N-term)");
        let r = &p.runs[0];
        assert_eq!(flag(r, "--fixed-mods"), Some(fixed.as_str()), "{config}");
        assert_eq!(list(&r.mods.fixed), fixed, "{config}");
        let [warning] = about_the_tag(&p)[..] else {
            panic!("one warning: {:?}", p.warnings);
        };
        assert!(warning.contains(&format!("{tag} (K)")), "{warning}");
    }
}

#[test]
fn a_list_given_by_an_override_or_the_config_is_not_changed_but_its_missing_tag_is_a_warning() {
    let over = "fixed_mods: \"Carbamidomethyl (C)\"";
    let config = "search: {fixed_mods: [\"Carbamidomethyl (C)\"]}\n";
    for p in [
        planned(&["10 ppm"], &[CARBAMIDOMETHYL], over, ""),
        planned(&["10 ppm"], &[CARBAMIDOMETHYL], "", config),
    ] {
        assert_eq!(p.runs[0].mods.fixed, ["Carbamidomethyl (C)"]);
        let warnings = about_the_tag(&p);
        assert_eq!(warnings.len(), 1, "{:?}", p.warnings);
        assert!(
            warnings[0].contains("TMT6plex (K), TMT6plex (N-term)")
                && warnings[0].contains("search.fixed_mods"),
            "{warnings:?}"
        );
    }
}

#[test]
fn a_config_variable_modification_on_lysine_leaves_lysine_without_the_added_tag() {
    let by_mass = "search: {variable_mods: [{mass: 42.010565, sites: K}]}\n";
    let p = planned(&["10 ppm"], &[CARBAMIDOMETHYL], "", by_mass);
    assert_eq!(
        p.runs[0].mods.fixed,
        ["Carbamidomethyl (C)", "TMT6plex (N-term)"]
    );
    let [added, lacking] = about_the_tag(&p)[..] else {
        panic!("what was added, and what is missing: {:?}", p.warnings);
    };
    assert!(added.contains("add fixed TMT6plex (N-term)."), "{added}");
    assert!(lacking.contains("lack TMT6plex (K):"), "{lacking}");
}

#[test]
fn a_cross_link_project_gets_no_tag_because_a_linked_lysine_carries_none() {
    let p = planned(&["10 ppm"], &[CARBAMIDOMETHYL], "xl: DSSO", "");
    assert_eq!(p.runs[0].kind, Kind::Xl);
    assert_eq!(p.runs[0].mods.fixed, ["Carbamidomethyl (C)"]);
    let [warning] = about_the_tag(&p)[..] else {
        panic!("one warning: {:?}", p.warnings);
    };
    assert!(
        warning.contains("TMT6plex (K), TMT6plex (N-term)"),
        "{warning}"
    );
}

#[test]
fn a_sheet_with_the_tag_on_lysine_alone_is_planned_as_written_with_a_warning() {
    let p = planned(
        &["10 ppm", "20 ppm"],
        &[CARBAMIDOMETHYL, LYSINE_TAG],
        "",
        "",
    );
    assert_eq!(
        p.runs[0].mods.fixed,
        ["Carbamidomethyl (C)", "TMT6plex (K)"]
    );
    let [warning] = about_the_tag(&p)[..] else {
        panic!("one warning: {:?}", p.warnings);
    };
    assert!(
        warning.starts_with("A: ") && warning.contains("TMT6plex (N-term)"),
        "{warning}"
    );
}

#[test]
fn a_sheet_with_the_whole_tag_is_no_warning() {
    let n_term = "NT=TMT6plex;AC=UNIMOD:737;PP=Any N-term;MT=Fixed";
    let p = planned(&["10 ppm"], &[CARBAMIDOMETHYL, LYSINE_TAG, n_term], "", "");
    assert_eq!(about_the_tag(&p), Vec::<&String>::new());
}

#[test]
fn a_project_whose_modifications_are_not_available_is_planned_with_the_defaults_and_a_warning() {
    let unknown = |p: &Plan| {
        p.warnings
            .iter()
            .filter(|w| w.contains("names no modification"))
            .count()
    };
    let p = planned(&["10 ppm"], &["not available"], "", "");
    let r = &p.runs[0];
    assert_eq!(flag(r, "--fixed-mods"), None);
    assert_eq!(flag(r, "--variable-mods"), None);
    let fixed = "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)";
    assert_eq!(list(&r.mods.fixed), fixed);
    let variable = "Oxidation (M), Acetyl (Protein N-term)";
    assert_eq!(list(&r.mods.variable), variable);
    assert_eq!(unknown(&p), 1, "{:?}", p.warnings);

    let given = "search: {fixed_mods: [Carbamidomethyl (C)], variable_mods: [Oxidation (M)]}\n";
    let p = planned(&["10 ppm"], &["not available"], "", given);
    assert_eq!(unknown(&p), 0, "{:?}", p.warnings);
}

#[test]
fn a_config_plex_replaces_labels_that_name_no_channel() {
    let labelled = |config| try_planned(&["TMT6PLEX"], &["10 ppm"], &[CARBAMIDOMETHYL], "", config);
    let p = labelled("quant: {tmt: tmt6}\n").unwrap();
    assert_eq!(p.runs[0].kind, Kind::Tmt);
    let fixed = "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)";
    assert_eq!(list(&p.runs[0].mods.fixed), fixed);

    let problems = labelled("").unwrap_err();
    let [error] = &problems.errors[..] else {
        panic!("one error: {:?}", problems.errors);
    };
    assert!(
        error.starts_with("A: ") && error.contains("a.sdrf.tsv") && error.contains("6PLEX"),
        "{error}"
    );
}

#[test]
fn a_planned_sheet_that_lists_the_tag_of_another_kit_is_a_warning() {
    let native = ["TA=K", "PP=Any N-term"].map(|s| format!("NT=TMT;AC=UNIMOD:739;{s};MT=Fixed"));
    let p = planned(&["10 ppm", "20 ppm"], &[&native[0], &native[1]], "", "");
    assert_eq!(p.runs[0].mods.fixed, ["TMT (K)", "TMT (N-term)"]);
    let [warning] = about_the_tag(&p)[..] else {
        panic!("one warning: {:?}", p.warnings);
    };
    assert!(
        warning.contains("TMT (K), TMT (N-term)") && warning.contains("TMT6plex"),
        "{warning}"
    );
}

#[test]
fn a_planned_name_and_accession_of_two_records_are_a_warning() {
    let cell = "NT=Acetyl;AC=UNIMOD:21;TA=S;MT=Variable";
    let named = |w: &&String| w.contains("UNIMOD:21");
    let warned = |p: &Plan| p.warnings.iter().filter(named).count();
    let p = planned(&["10 ppm", "20 ppm"], &[LYSINE_TAG, cell], "", "");
    assert_eq!(warned(&p), 1, "{:?}", p.warnings);
    let over = "variable_mods: \"Oxidation (M)\"";
    let p = planned(&["10 ppm"], &[LYSINE_TAG, cell], over, "");
    assert_eq!(warned(&p), 0, "{:?}", p.warnings);
}

#[test]
fn a_config_variable_modification_on_the_site_of_the_default_tag_is_a_planning_error() {
    let config = "search: {variable_mods: [Acetyl (K)]}\n";
    let planned = try_planned(&["TMT126"], &["10 ppm"], &["not available"], "", config);
    let problems = planned.unwrap_err();
    let [error] = &problems.errors[..] else {
        panic!("one error: {:?}", problems.errors);
    };
    assert!(
        error.starts_with("A: ") && error.contains("Acetyl (K)") && error.contains("TMT6plex (K)"),
        "{error}"
    );
}
