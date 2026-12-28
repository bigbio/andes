use super::*;

const CARBAMIDOMETHYL: &str = "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed";
const OXIDATION: &str = "NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable";
const TMT10: &[&str] = &["TMT126", "TMT127N", "TMT131"];

struct Searched {
    fixed: Vec<String>,
    variable: Vec<String>,
    recorded: Option<serde_yaml::Value>,
    warnings: Vec<String>,
    residues: model::AminoAcidSet,
}

impl Searched {
    fn on_n_terminal(&self, residue: u8) -> Vec<&str> {
        let at = model::ModLocation::NTerm;
        let forms = self.residues.variants_for(residue, at).iter();
        forms
            .map(|aa| aa.mod_.map_or("nothing", |m| m.name.as_str()))
            .collect()
    }
}

fn searched(labels: &[&str], cells: &[&str], flags: &[&str], config: Option<&str>) -> Searched {
    try_searched(labels, cells, flags, config).unwrap()
}

fn try_searched(
    labels: &[&str],
    cells: &[&str],
    flags: &[&str],
    config: Option<&str>,
) -> Result<Searched, String> {
    use clap::{CommandFactory, FromArgMatches};
    let mut sheet = String::from("source name\tcomment[data file]\tcomment[label]");
    for cell in cells {
        let column = if cell.contains("XLMOD:") { XL } else { MODS };
        sheet.push_str(&format!("\t{column}"));
    }
    for (i, label) in labels.iter().enumerate() {
        sheet.push_str(&format!("\ns{i}\tx.raw\t{label}"));
        cells.iter().for_each(|c| sheet.push_str(&format!("\t{c}")));
    }
    let settings = parse(&sheet, Path::new("."))?;
    let search = "andes --spectrum x.raw --database y --output-pin o";
    let m = crate::TopCli::command()
        .try_get_matches_from(search.split(' ').chain(flags.iter().copied()))
        .unwrap();
    let mut args = crate::SearchArgs::from_arg_matches(&m).unwrap();
    let mut sources = crate::params::sources::from_command_line(&m);
    if let Some(yaml) = config {
        let config = crate::config::RunConfig::from_yaml_str(yaml).unwrap();
        crate::config::apply(config, &mut args, &m, &mut sources).unwrap();
    }
    let lines = apply(&settings, &mut args, &m, &mut sources)?;
    let residues = crate::models::search_aa_set(&args.db, None);
    let described = |list: &Option<crate::cli::ModList>| {
        let mods = list.iter().flat_map(|l| &l.0);
        mods.map(model::modification::spec::describe).collect()
    };
    Ok(Searched {
        fixed: described(&args.db.fixed_mods),
        variable: described(&args.db.variable_mods),
        recorded: sources.value("fixed_mods").cloned(),
        warnings: lines
            .iter()
            .filter_map(|l| l.strip_prefix("WARN: "))
            .map(str::to_string)
            .collect(),
        residues: residues.expect("the lists can be searched together"),
    })
}

#[test]
fn a_labelled_sheet_without_a_tag_is_searched_with_the_tag_on_lysine_and_the_peptide_n_terminus() {
    for (labels, tag) in [
        (&["TMT126", "TMT131"][..], "TMT6plex"),
        (TMT10, "TMT6plex"),
        (&["TMT126", "TMT131C"], "TMT6plex"),
        (&["TMT126", "TMT134N"], "TMTpro"),
        (&["TMT126", "TMT135N"], "TMTpro"),
        (&["iTRAQ4plex-114", "iTRAQ4plex-117"], "iTRAQ4plex"),
        (&["iTRAQ8plex-113", "iTRAQ8plex-121"], "iTRAQ8plex"),
    ] {
        let tagged = [format!("{tag} (K)"), format!("{tag} (N-term)")];
        let s = searched(labels, &[CARBAMIDOMETHYL, OXIDATION], &[], None);
        assert_eq!(s.fixed[0], "Carbamidomethyl (C)");
        assert_eq!(s.fixed[1..], tagged, "{labels:?}");
        assert_eq!(s.variable, ["Oxidation (M)"]);
        assert_eq!(
            s.recorded,
            serde_yaml::to_value(&s.fixed).ok(),
            "the written config repeats the search"
        );
        let [warning] = &s.warnings[..] else {
            panic!("one warning: {:?}", s.warnings);
        };
        assert!(
            tagged.iter().all(|t| warning.contains(t)) && warning.contains(MODS),
            "{warning}"
        );

        let only_variable = searched(labels, &[OXIDATION], &[], None);
        assert_eq!(only_variable.fixed, tagged, "{labels:?}");
        assert_eq!(only_variable.variable, ["Oxidation (M)"]);
    }
}

#[test]
fn a_sheet_that_names_a_tag_is_searched_as_written() {
    let on_lysine = "NT=TMT6plex;AC=UNIMOD:737;TA=K;MT=Variable";
    let s = searched(TMT10, &[OXIDATION, on_lysine], &[], None);
    assert_eq!(s.fixed, Vec::<String>::new());
    assert_eq!(s.variable, ["Oxidation (M)", "TMT6plex (K)"]);
    assert!(s.warnings.is_empty(), "{:?}", s.warnings);

    for (cell, fixed) in [
        ("NT=TMT6plex;AC=UNIMOD:737;TA=K;MT=Fixed", "TMT6plex (K)"),
        (
            "NT=TMTpro;AC=UNIMOD:2016;PP=Any N-term;MT=Fixed",
            "TMTpro (N-term)",
        ),
        (
            "NT=iodoTMT6plex;AC=UNIMOD:1342;TA=C;MT=Fixed",
            "iodoTMT6plex (C)",
        ),
        (
            "NT=ten plex reagent;AC=UNIMOD:737;TA=K;MT=Fixed",
            "TMT6plex (K)",
        ),
    ] {
        let s = searched(TMT10, &[OXIDATION, cell], &[], None);
        assert_eq!(s.fixed, [fixed], "{cell}");
        assert_eq!(s.variable, ["Oxidation (M)"], "{cell}");
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
    }
}

#[test]
fn a_label_free_sheet_gets_no_tag() {
    let s = searched(&["label free sample"], &[CARBAMIDOMETHYL], &[], None);
    assert_eq!(s.fixed, ["Carbamidomethyl (C)"]);
    assert!(s.warnings.is_empty(), "{:?}", s.warnings);
}

#[test]
fn the_added_tag_is_variable_where_another_variable_modification_takes_its_site() {
    let acetyl_k = "NT=Acetyl;AC=UNIMOD:1;TA=K;MT=Variable";
    let s = searched(TMT10, &[CARBAMIDOMETHYL, acetyl_k], &[], None);
    assert_eq!(s.fixed, ["Carbamidomethyl (C)", "TMT6plex (N-term)"]);
    assert_eq!(s.variable, ["Acetyl (K)", "TMT6plex (K)"]);
    assert_eq!(s.warnings.len(), 1, "{:?}", s.warnings);

    let acetyl_n = "NT=Acetyl;AC=UNIMOD:1;PP=Any N-term;MT=Variable";
    let s = searched(TMT10, &[CARBAMIDOMETHYL, acetyl_n], &[], None);
    assert_eq!(s.fixed, ["Carbamidomethyl (C)", "TMT6plex (K)"]);
    assert_eq!(s.variable, ["Acetyl (N-term)", "TMT6plex (N-term)"]);
}

#[test]
fn an_amine_that_a_fixed_modification_blocks_gets_no_tag() {
    let blocked = "NT=Propionyl;AC=UNIMOD:58;TA=K;MT=Fixed";
    let s = searched(TMT10, &[blocked], &[], None);
    assert_eq!(s.fixed, ["Propionyl (K)", "TMT6plex (N-term)"]);
    assert!(!s.warnings[0].contains("TMT6plex (K)"), "{:?}", s.warnings);
}

fn pyro_glu(kind: &str) -> String {
    format!("NT=Gln->pyro-Glu;AC=UNIMOD:28;TA=Q;PP=Any N-term;MT={kind}")
}

#[test]
fn a_fixed_modification_of_one_n_terminal_residue_leaves_the_tag_on_the_other_residues() {
    let s = searched(TMT10, &[&pyro_glu("Fixed")], &[], None);
    let others = "TMT6plex (N-term ACDEFGHIKLMNPRSTVWY)";
    let listed = ["Gln->pyro-Glu (N-term Q)", "TMT6plex (K)", others];
    assert_eq!(s.recorded, serde_yaml::to_value(listed).ok());
    assert_eq!(s.on_n_terminal(b'Q'), ["Gln->pyro-Glu"]);
    assert_eq!(s.on_n_terminal(b'A'), ["TMT6plex"]);
    assert_eq!(s.warnings.len(), 1, "{:?}", s.warnings);
    assert!(s.warnings[0].contains(others), "{:?}", s.warnings);

    let s = searched(TMT10, &[&pyro_glu("Variable")], &[], None);
    assert_eq!(s.fixed, ["TMT6plex (K)", "TMT6plex (N-term)"]);
    assert_eq!(s.variable, ["Gln->pyro-Glu (N-term Q)"]);
    assert_eq!(s.on_n_terminal(b'Q'), ["TMT6plex", "Gln->pyro-Glu"]);
    assert_eq!(s.on_n_terminal(b'A'), ["TMT6plex"]);
}

#[test]
fn the_tag_on_the_other_residues_is_variable_where_a_variable_modification_takes_them() {
    let acetyl = "NT=Acetyl;AC=UNIMOD:1;PP=Any N-term;MT=Variable";
    let s = searched(TMT10, &[&pyro_glu("Fixed"), acetyl], &[], None);
    assert_eq!(s.fixed, ["Gln->pyro-Glu (N-term Q)", "TMT6plex (K)"]);
    assert_eq!(s.on_n_terminal(b'Q'), ["Gln->pyro-Glu", "Acetyl"]);
    assert_eq!(s.on_n_terminal(b'A'), ["nothing", "Acetyl", "TMT6plex"]);

    let pyro_cys = "NT=Pyro-carbamidomethyl;AC=UNIMOD:26;TA=C;PP=Any N-term;MT=Variable";
    let s = searched(TMT10, &[&pyro_glu("Fixed"), pyro_cys], &[], None);
    let on_cysteine = ["Pyro-carbamidomethyl (N-term C)", "TMT6plex (N-term C)"];
    assert_eq!(s.variable, on_cysteine);
    assert_eq!(s.on_n_terminal(b'Q'), ["Gln->pyro-Glu"]);
    assert_eq!(s.on_n_terminal(b'A'), ["TMT6plex"]);
}

#[test]
fn a_cross_link_search_gets_no_tag_because_a_linked_lysine_carries_none() {
    let linker = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,nterm;MH=54.01;ML=85.98";
    for s in [
        searched(TMT10, &[CARBAMIDOMETHYL, linker], &["--lfq"], None),
        searched(TMT10, &[CARBAMIDOMETHYL], &["--lfq", "--xl", "DSSO"], None),
    ] {
        assert_eq!(s.fixed, ["Carbamidomethyl (C)"]);
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
    }
}

#[test]
fn a_fixed_list_from_the_command_line_or_the_config_gets_no_tag() {
    let given = ["--fixed-mods", "Carbamidomethyl (C)"];
    let config = "search: {fixed_mods: [\"Carbamidomethyl (C)\"]}\n";
    for s in [
        searched(TMT10, &[OXIDATION], &given, None),
        searched(TMT10, &[OXIDATION], &[], Some(config)),
    ] {
        assert_eq!(s.fixed, ["Carbamidomethyl (C)"]);
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
    }
}

#[test]
fn the_label_channels_given_by_the_user_replace_the_labels_of_the_sheet() {
    for (flags, config) in [
        (&["--label", "[][Lys8,Arg10]"][..], None),
        (&[], Some("quant: {label: dimethyl2}\n")),
    ] {
        let s = searched(TMT10, &[CARBAMIDOMETHYL], flags, config);
        assert_eq!(s.fixed, ["Carbamidomethyl (C)"], "{flags:?} {config:?}");
        assert!(s.warnings.is_empty(), "{:?}", s.warnings);
    }
}

#[test]
fn a_variable_list_from_the_command_line_is_not_changed() {
    let tag = ["--variable-mods", "TMT6plex (K), TMT6plex (N-term)"];
    let s = searched(TMT10, &[CARBAMIDOMETHYL], &tag, None);
    assert_eq!(s.fixed, ["Carbamidomethyl (C)"], "the list names the tag");

    let acetyl = ["--variable-mods", "Acetyl (K)"];
    let s = searched(TMT10, &[CARBAMIDOMETHYL], &acetyl, None);
    assert_eq!(s.variable, ["Acetyl (K)"]);
    assert_eq!(s.fixed, ["Carbamidomethyl (C)", "TMT6plex (N-term)"]);
    assert!(!s.warnings[0].contains("TMT6plex (K)"), "{:?}", s.warnings);
}

#[test]
fn the_added_tag_is_that_of_the_plex_given_by_the_user_or_else_of_the_labels() {
    for (flags, config, tag) in [
        (&["--tmt", "tmt16"][..], None, "TMTpro"),
        (&[], Some("quant: {tmt: tmt16}\n"), "TMTpro"),
        (&["--lfq"], None, "TMT6plex"),
        (&[], Some("quant: {lfq: false}\n"), "TMT6plex"),
    ] {
        let s = searched(TMT10, &[OXIDATION], flags, config);
        let tagged = [format!("{tag} (K)"), format!("{tag} (N-term)")];
        assert_eq!(s.fixed, tagged, "{flags:?} {config:?}");
        assert_eq!(s.warnings.len(), 1, "{:?}", s.warnings);
        assert!(s.warnings[0].contains(&tagged[0]), "{:?}", s.warnings);
    }
    let s = searched(
        &["label free sample"],
        &[OXIDATION],
        &["--tmt", "tmt10"],
        None,
    );
    assert_eq!(s.fixed, ["TMT6plex (K)", "TMT6plex (N-term)"]);
}

#[test]
fn a_plex_given_by_the_user_replaces_labels_that_name_no_channel() {
    for label in ["TMT6PLEX", "TMT"] {
        let e = try_searched(&[label], &[OXIDATION], &[], None).err();
        assert!(e.is_some_and(|e| e.contains("give --tmt")), "{label}");
        for (flags, config) in [
            (&["--tmt", "tmt6"][..], None),
            (&[], Some("quant: {tmt: tmt6}\n")),
        ] {
            let s = searched(&[label], &[OXIDATION], flags, config);
            assert_eq!(s.fixed, ["TMT6plex (K)", "TMT6plex (N-term)"], "{label}");
            assert_eq!(s.warnings.len(), 1, "{:?}", s.warnings);
        }
    }
}

#[test]
fn labels_that_name_no_channel_are_a_warning_when_the_search_does_not_need_the_plex() {
    let s = searched(&["TMT6PLEX"], &[OXIDATION], &["--lfq"], None);
    assert_eq!(s.fixed, Vec::<String>::new());
    let [warning] = &s.warnings[..] else {
        panic!("one warning: {:?}", s.warnings);
    };
    assert!(
        warning.contains("6PLEX") && warning.contains("no isobaric tag is added"),
        "{warning}"
    );
}

fn on_amines(name: &str) -> [String; 2] {
    ["TA=K", "PP=Any N-term"].map(|site| format!("NT={name};{site};MT=Fixed"))
}

#[test]
fn a_listed_tag_of_another_kit_than_the_channels_is_a_warning_that_names_both() {
    for (labels, listed, needed) in [
        (TMT10, "TMT", "TMT6plex"),
        (&["TMT126", "TMT134N"], "TMT6plex", "TMTpro"),
        (&["TMT126", "TMT134N"], "TMTpro_zero", "TMTpro"),
        (&["iTRAQ114", "iTRAQ121"], "iTRAQ4plex", "iTRAQ8plex"),
        (TMT10, "iTRAQ4plex", "TMT6plex"),
    ] {
        let [on_k, on_n] = on_amines(listed);
        let s = searched(labels, &[&on_k, &on_n], &[], None);
        let as_written = [format!("{listed} (K)"), format!("{listed} (N-term)")];
        assert_eq!(s.fixed, as_written, "the sheet is searched as written");
        let [warning] = &s.warnings[..] else {
            panic!("{listed}: one warning: {:?}", s.warnings);
        };
        assert!(
            warning.contains(&as_written.join(", ")) && warning.contains(needed),
            "{warning}"
        );
    }
}

#[test]
fn a_listed_tag_that_the_channels_allow_is_no_warning() {
    for (labels, listed) in [
        (TMT10, "TMT6plex"),
        (TMT10, "TMTpro"),
        (&["TMT126", "TMT131C"], "TMTpro"),
        (&["TMT126", "TMT127"], "TMT2plex"),
        (&["TMT126", "TMT134N"], "TMTpro"),
        (&["TMT126", "TMT134N"], "shTMTpro"),
        (&["iTRAQ114", "iTRAQ117"], "iTRAQ4plex114"),
        (&["iTRAQ114", "iTRAQ117"], "iTRAQ8plex"),
        (&["iTRAQ113", "iTRAQ121"], "iTRAQ8plex:13C(6)15N(2)"),
        (&["label free sample"], "TMT"),
    ] {
        let [on_k, on_n] = on_amines(listed);
        let s = searched(labels, &[&on_k, &on_n], &[], None);
        assert!(s.warnings.is_empty(), "{listed}: {:?}", s.warnings);
    }
    let ([a, b], [c, d]) = (on_amines("TMTpro"), on_amines("TMT6plex"));
    let variable = [a, b, c, d].map(|cell| cell.replace("Fixed", "Variable"));
    let cells: Vec<&str> = variable.iter().map(String::as_str).collect();
    let s = searched(&["TMT126", "TMT134N"], &cells, &[], None);
    assert!(s.warnings.is_empty(), "both kits: {:?}", s.warnings);
}

#[test]
fn a_name_and_an_accession_of_two_records_are_a_warning_that_names_both() {
    let unlabelled = &["label free sample"];
    for (cell, searched_as, named) in [
        (
            "NT=TMT;AC=UNIMOD:737;TA=K;MT=Fixed",
            "TMT (K)",
            ["UNIMOD:739", "UNIMOD:737", "TMT6plex"],
        ),
        (
            "NT=TMT10plex;AC=UNIMOD:2016;TA=K;MT=Fixed",
            "TMT6plex (K)",
            ["UNIMOD:737", "UNIMOD:2016", "TMTpro"],
        ),
        (
            "NT=Acetyl;AC=UNIMOD:67;TA=K;MT=Fixed",
            "Acetyl (K)",
            ["UNIMOD:67", "Acetyl", "no record"],
        ),
    ] {
        let s = searched(unlabelled, &[cell], &[], None);
        assert_eq!(s.fixed, [searched_as]);
        let [warning] = &s.warnings[..] else {
            panic!("{cell}: one warning: {:?}", s.warnings);
        };
        assert!(named.iter().all(|n| warning.contains(n)), "{warning}");

        let given = ["--fixed-mods", "Carbamidomethyl (C)"];
        let s = searched(unlabelled, &[cell], &given, None);
        assert!(s.warnings.is_empty(), "not searched: {:?}", s.warnings);
    }
}

#[test]
fn a_synonym_or_another_spelling_of_the_accession_is_no_warning() {
    for cell in [
        "NT=TMT10plex;AC=UNIMOD:737;TA=K;MT=Fixed",
        "NT=GlyGly;AC=UNIMOD:121;TA=K;MT=Fixed",
        "NT=oxidation;AC=unimod:35;TA=M;MT=Fixed",
        "NT=Oxidation;AC=UNIMOD: 35;TA=M;MT=Fixed",
        "NT=Oxidation;AC=UNIMOD:35\";TA=M;MT=Fixed",
        "NT=Phosphorylation;AC=UNIMOD:21;TA=S;MT=Fixed",
        "NT=Oxidation;AC=MOD:00425;TA=M;MT=Fixed",
    ] {
        let s = searched(&["label free sample"], &[cell], &[], None);
        assert_eq!(s.fixed.len(), 1, "{cell}");
        assert!(s.warnings.is_empty(), "{cell}: {:?}", s.warnings);
    }
}

#[test]
fn a_target_that_cannot_be_read_beside_one_that_can_is_a_warning() {
    let cell = "NT=Oxidation;AC=UNIMOD:35;TA=M,Trp;MT=Variable";
    let s = searched(&["label free sample"], &[cell], &[], None);
    assert_eq!(s.variable, ["Oxidation (M)"]);
    let [warning] = &s.warnings[..] else {
        panic!("one warning: {:?}", s.warnings);
    };
    assert!(warning.contains("Trp"), "{warning}");
}

#[test]
fn files_whose_channels_need_two_kits_are_a_warning_that_names_them() {
    use clap::{CommandFactory, FromArgMatches};
    let warned = |second: &str| -> Vec<String> {
        let sheet = format!(
            "source name\tcomment[data file]\tcomment[label]\n\
             s\tf1.raw\tTMT126\ns\tf1.raw\tTMT131C\ns\tf2.raw\tTMT126\ns\tf2.raw\t{second}"
        );
        let settings = parse(&sheet, Path::new(".")).unwrap();
        let m = crate::TopCli::command()
            .try_get_matches_from("andes --spectrum f1.raw --database y --output-pin o".split(' '))
            .unwrap();
        let mut args = crate::SearchArgs::from_arg_matches(&m).unwrap();
        let mut sources = crate::params::sources::from_command_line(&m);
        let lines = apply(&settings, &mut args, &m, &mut sources).unwrap();
        lines.into_iter().filter(|l| l.contains("f2.raw")).collect()
    };
    let two_kits = warned("TMT134N");
    let [warning] = &two_kits[..] else {
        panic!("one warning: {two_kits:?}");
    };
    assert!(
        warning.starts_with("WARN: ")
            && warning.contains("f1.raw")
            && warning.contains("TMT6plex")
            && warning.contains("TMTpro"),
        "{warning}"
    );
    assert_eq!(
        warned("TMT131"),
        Vec::<String>::new(),
        "tmt10 and tmt11 have one tag"
    );
}

#[test]
fn the_tag_a_search_adds_itself_has_its_unimod_accession() {
    use clap::{CommandFactory, FromArgMatches};
    let m = crate::TopCli::command()
        .try_get_matches_from("andes --spectrum x.raw --database y --output-pin o".split(' '))
        .unwrap();
    let args = crate::SearchArgs::from_arg_matches(&m).unwrap();
    for (kit, accession) in [
        (IsobaricLabel::Tmt, "UNIMOD:737"),
        (IsobaricLabel::TmtPro, "UNIMOD:2016"),
        (IsobaricLabel::Itraq, "UNIMOD:214"),
        (IsobaricLabel::Itraq8, "UNIMOD:730"),
    ] {
        let aa = crate::models::search_aa_set(&args.db, Some(kit)).unwrap();
        let tag: Vec<_> = aa
            .distinct_mods()
            .into_iter()
            .filter(|m| crate::tag::has_tag_mass(kit, m))
            .collect();
        assert_eq!(tag.len(), 2, "{kit:?}");
        for m in tag {
            assert!(m.fixed);
            assert_eq!(m.accession.as_deref(), Some(accession), "{kit:?}");
        }
    }
}
