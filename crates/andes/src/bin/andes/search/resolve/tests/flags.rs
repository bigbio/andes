//! Tests of incompatible flag combinations.

use super::checks::{check_flag_combinations, resolve_predict_plan};

use super::*;
use clap::Parser;

#[derive(Parser, Debug)]
struct Wrap {
    #[command(flatten)]
    args: Cli,
}

fn args(extra: &[&str]) -> Cli {
    let argv = std::iter::once("andes").chain(extra.iter().copied());
    Wrap::try_parse_from(argv).unwrap().args
}

/// The start-up checks of `prepare_cli`: the prediction plan, then the flag combinations.
fn checked(extra: &[&str]) -> Result<(), String> {
    let mut cli = args(extra);
    resolve_predict_plan(&mut cli)?;
    check_flag_combinations(&cli)
}

/// A strategy file with a chemistry stage, in a directory that lives as long as the guard.
fn chemistry_strategy() -> (tempfile::TempDir, String) {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("chemistry.yaml");
    std::fs::write(&path, "strategy:\n  stages: [main, chemistry]\n").unwrap();
    let text = path.to_str().unwrap().to_string();
    (dir, text)
}

fn accepted(extra: &[&str]) {
    if let Err(e) = checked(extra) {
        panic!("{extra:?} was rejected: {e}");
    }
}

fn rejected(extra: &[&str], fragment: &str) {
    match checked(extra) {
        Ok(()) => panic!("{extra:?} was accepted"),
        Err(e) => assert!(e.contains(fragment), "{extra:?}: {e}"),
    }
}

fn accepted_cli(cli: &Cli) {
    if let Err(e) = check_flag_combinations(cli) {
        panic!("{:?} was rejected: {e}", cli.xl);
    }
}

fn rejected_cli(cli: &Cli, fragment: &str) {
    match check_flag_combinations(cli) {
        Ok(()) => panic!("{:?} was accepted", cli.xl),
        Err(e) => assert!(e.contains(fragment), "{e}"),
    }
}

#[test]
fn typical_runs_are_accepted() {
    accepted(&[]);
    accepted(&["--rescore"]);
    accepted(&["--rescore", "--localize", "ipf"]);
    let (_dir, chemistry) = chemistry_strategy();
    accepted(&["--rescore", "--chimeric", "--strategy", chemistry.as_str()]);
    accepted(&["--dia"]);
    accepted(&["--strategy", "open"]);
    accepted(&["--strategy", "advanced"]);
    accepted(&["--lfq", "--mbr", "--rescore"]);
    accepted(&["--glyco", "--glyco-index-sequon-only"]);
    accepted(&["--glyco", "--rescore", "--psm-fdr", "0.05"]);
    accepted(&["--glyco", "--lfq", "--mbr", "--rescore"]);
    accepted(&["--xl", "DSSO"]);
}

#[test]
fn top_n_must_be_positive() {
    rejected(&["--top-n", "0"], "--top-n must be at least 1");
}

#[test]
fn localize_needs_rescoring() {
    rejected(&["--localize", "ipf"], "--localize ipf needs --rescore");
}

#[test]
fn external_percolator_flags_are_unknown() {
    for removed in [
        "--percolator-bin",
        "--percolator-docker",
        "--percolator-image",
        "--percolator-args",
    ] {
        let err = Wrap::try_parse_from(["andes", "--rescore", removed]).unwrap_err();
        assert_eq!(
            err.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{removed}"
        );
    }
}

#[test]
fn crosslink_rescoring_follows_the_engine_rule_of_psms() {
    accepted(&["--xl", "DSSO", "--rescore"]);
    for removed in ["--xl-rescore-intra", "--xl-rescore-inter"] {
        let err = Wrap::try_parse_from(["andes", "--xl", "DSSO", removed]).unwrap_err();
        assert_eq!(
            err.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{removed}"
        );
    }
}

#[test]
fn rescore_native_is_an_unknown_flag() {
    let argv = ["andes", "--rescore-native"];
    let err = Wrap::try_parse_from(argv).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
}

#[test]
fn chimeric_parses_alone_and_with_a_mode() {
    use crate::cli::ChimericMode;
    assert_eq!(args(&[]).chimeric, None);
    let forms: [(&[&str], ChimericMode); 5] = [
        (&["--chimeric"], ChimericMode::Precursor),
        (&["--chimeric", "--rescore"], ChimericMode::Precursor),
        (&["--chimeric=precursor"], ChimericMode::Precursor),
        (&["--chimeric=window", "--rescore"], ChimericMode::Window),
        (&["--chimeric=window"], ChimericMode::Window),
    ];
    for (given, mode) in forms {
        let cli = args(given);
        assert_eq!(cli.chimeric, Some(mode), "{given:?}");
        assert_eq!(cli.window_search(), mode == ChimericMode::Window);
    }
    let argv = ["andes", "--chimeric=wide"];
    let err = Wrap::try_parse_from(argv).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::InvalidValue);
    assert_eq!(args(&["--ms-level", "3"]).searched_ms_level(), 3);
    let window = args(&["--ms-level", "3", "--chimeric=window"]);
    assert_eq!(window.searched_ms_level(), 2);
}

#[test]
fn the_window_search_is_refused_where_it_cannot_run() {
    let window = ["--chimeric=window"];
    let with = |extra: &[&'static str]| [&window[..], extra].concat();
    accepted(&with(&["--predict", "rt,ms2", "--tmt", "tmt10plex"]));
    for path in ["a.mzML", "a.mzML.gz", "a.raw", "a.d", "a.wiff"] {
        accepted(&with(&["--spectrum", path]));
    }
    let needs = "--chimeric=window needs mzML";
    rejected(&with(&["--spectrum", "a.mgf"]), needs);
    let second_mgf = ["--spectrum", "a.mzML", "--spectrum", "b.mgf.gz"];
    rejected(&with(&second_mgf), needs);
    accepted(&["--chimeric", "--spectrum", "a.mgf"]);
    rejected(&with(&["--dia"]), "--dia and --chimeric");
    rejected(&with(&["--strategy", "open"]), "with --chimeric");
    let xl = "--xl does not support: --chimeric";
    rejected(&with(&["--xl", "DSSO"]), xl);
    rejected(&with(&["--glyco"]), "--chimeric=window and --glyco");
}

#[test]
fn the_window_search_takes_no_further_strategy_stage() {
    let window = ["--rescore", "--chimeric=window", "--strategy"];
    let with = |strategy: &'static str| [&window[..], &[strategy]].concat();
    accepted(&with("standard"));
    let alone = "--chimeric=window runs the main search alone: strategy";
    rejected(&with("advanced"), alone);
    let (_dir, chemistry) = chemistry_strategy();
    rejected(&[&window[..], &[chemistry.as_str()]].concat(), alone);
}

#[test]
fn dia_is_not_combined_with_other_modes() {
    rejected(&["--dia", "--chimeric"], "--dia and --chimeric");
    rejected(
        &["--dia", "--strategy", "open"],
        "--dia and --strategy open",
    );
    let (_dir, chemistry) = chemistry_strategy();
    rejected(
        &["--dia", "--strategy", chemistry.as_str()],
        "--dia and a chemistry stage",
    );
    rejected(&["--dia", "--glyco"], "--dia and --glyco");
    rejected(&["--dia", "--xl", "DSSO"], "--dia and --xl");
}

#[test]
fn predicted_mobility_needs_dia() {
    rejected(
        &["--predict", "rt,im", "--predictor", "im=peptdeep"],
        "--predict im scores DIA runs: add --dia",
    );
    rejected(&["--predict", "rt,im"], "--predict im scores DIA runs: add --dia");
    rejected(
        &["--dia", "--predict", "rt", "--predictor", "ms2=peptdeep"],
        "ms2 is not in --predict",
    );
    accepted(&["--dia", "--predict", "rt,ms2,im", "--predictor", "im=peptdeep"]);
    accepted(&["--dia", "--predict", "rt,ms2,im"]);
}

#[test]
fn predicted_mobility_needs_the_andes_pass_2() {
    let needs = "--predict im places DIA pass-2 precursors";
    rejected(&["--dia", "--predict", "im"], needs);
    rejected(&["--dia", "--predict", "rt,im"], needs);
    rejected(&["--dia", "--predict", "ms2,im"], needs);
    rejected(&["--dia", "--predict", "rt,ms2,im", "--predictor", "rt=peptdeep"], needs);
    rejected(&["--dia", "--predict", "rt,ms2,im", "--predictor", "ms2=peptdeep"], needs);
    rejected(&["--dia", "--predict", "rt,ms2,im", "--top-n", "100"], needs);
}

#[test]
fn sequon_only_needs_glyco() {
    rejected(
        &["--glyco-index-sequon-only"],
        "--glyco-index-sequon-only requires --glyco",
    );
}

#[test]
fn open_search_is_not_combined_with_other_modes() {
    let open = ["--strategy", "open"];
    let with = |extra: &[&'static str]| [&open[..], extra].concat();
    rejected(&with(&["--glyco"]), "not supported with --glyco");
    rejected(&with(&["--chimeric"]), "with --chimeric");
    rejected(&with(&["--label", "x"]), "with --label");
    rejected(&with(&["--tmt", "tmt10plex"]), "with --tmt");
    rejected(&with(&["--lfq"]), "with --lfq or --mbr");
    rejected(&with(&["--mbr"]), "with --lfq or --mbr");
    rejected(&with(&["--xl", "DSSO"]), "with --xl");
    rejected(
        &with(&["--isotope-error", "0..2"]),
        "remove --isotope-error",
    );
}

#[test]
fn xl_rejects_the_flags_it_does_not_support() {
    let (_dir, chemistry) = chemistry_strategy();
    rejected(
        &[
            "--xl",
            "DSSO",
            "--output-tsv",
            "out.tsv",
            "--chimeric",
            "--strategy",
            chemistry.as_str(),
        ],
        "--xl does not support: --output-tsv, a chemistry stage, --chimeric",
    );
    rejected(
        &["--xl", "DSSO", "--tmt", "tmt10plex"],
        "--xl does not support: --tmt",
    );
}

#[test]
fn xl_quantification_is_lfq_with_optional_match_between_runs() {
    accepted(&["--xl", "DSSO", "--lfq"]);
    accepted(&["--xl", "DSSO", "--lfq", "--mbr"]);
    accepted(&[
        "--xl",
        "BS3",
        "--lfq",
        "--mbr",
        "--xl-fdr",
        "0.05",
        "--xl-cohort-fdr",
        "out/cohort",
    ]);
    rejected(&["--xl", "DSSO", "--mbr"], "--xl --mbr needs --lfq");
    accepted(&["--xl", "BS3; BS3-d4"]);
    accepted(&["--xl", "DSS-d12", "--lfq"]);
    accepted(&["--xl", "BS3; BS3-d4", "--lfq"]);
    accepted(&["--xl", "BS3-d4; BS3-d12", "--lfq"]);
    let cli = args(&["--xl", "DSSO", "--lfq"]);
    assert_eq!(cli.xl_fdr, 0.01);
    assert_eq!(cli.xl_cohort_fdr, None);
}

/// `--xl --lfq` keys reagent families on the linkers `search.xl` declares: a heavy entry that
/// names a custom light entry by its name, an alias or an XLMOD accession is a form of it, as
/// the table's `BS3-d4` is of a custom entry named `BS3`. A family is quantified as labelled
/// channels, which `--mbr` does not support, so its refusal names the family that was found.
#[test]
fn xl_lfq_finds_the_forms_of_one_declared_reagent_whatever_names_they_use() {
    let check = |yaml: &str| {
        let mut cli = args(&["--lfq", "--mbr"]);
        let v: serde_yaml::Value = serde_yaml::from_str(yaml).unwrap();
        cli.xl = Some(crate::config::mods::xl_set(&v).unwrap());
        check_flag_combinations(&cli)
    };
    let light = "sites: K, intact: {composition: H(10) C(8) O(2)}";
    let heavy = "sites: K, intact: {composition: H(6) 2H(4) C(8) O(2)}";
    for (yaml, family) in [
        (
            format!("[{{name: BS3, {light}}}, {{name: MyBS3-d4, label_of: BS3, {heavy}}}]"),
            "labelled reagent family BS3 (BS3, MyBS3-d4)",
        ),
        (
            format!("[{{name: BS3, {light}}}, BS3-d4]"),
            "labelled reagent family BS3 (BS3, DSS-d4)",
        ),
        (
            format!(
                "[{{name: MyLight, aliases: [ML], {light}}}, \
                 {{name: MyLight-d4, label_of: ML, {heavy}}}]"
            ),
            "labelled reagent family MyLight (MyLight, MyLight-d4)",
        ),
        (
            format!(
                "[{{name: MyBS3, xlmod: [XLMOD:02000], {light}}}, \
                 {{name: MyBS3-d4, label_of: XLMOD:02000, {heavy}}}]"
            ),
            "labelled reagent family MyBS3 (MyBS3, MyBS3-d4)",
        ),
    ] {
        match check(&yaml) {
            Ok(()) => panic!("{yaml} was accepted"),
            Err(e) => assert!(e.contains(family), "{yaml}: {e}"),
        }
    }
    for yaml in [
        format!("[{{name: MyLinker, {light}}}, {{name: Other, {heavy}}}]"),
        "[BS3, DSSO]".to_string(),
        format!("[{{name: MyLinker-d4, label_of: MyLinker, {heavy}}}, DSSO]"),
    ] {
        if let Err(e) = check(&yaml) {
            panic!("{yaml} was rejected: {e}");
        }
    }
}

/// A labelled form whose `label_of` names a declared labelled form by that form's alias is a
/// labelled form of a labelled form, refused as one that names it by its name.
#[test]
fn a_labelled_form_of_a_declared_labelled_form_named_by_its_alias_is_refused() {
    let mut cli = args(&["--lfq"]);
    let v: serde_yaml::Value = serde_yaml::from_str(
        "[{name: MyD4, aliases: [MD4], label_of: DSS, sites: K, \
           intact: {composition: H(6) 2H(4) C(8) O(2)}}, \
          {name: MyD8, label_of: MD4, sites: K, intact: {composition: H(2) 2H(8) C(8) O(2)}}]",
    )
    .unwrap();
    cli.xl = Some(crate::config::mods::xl_set(&v).unwrap());
    rejected_cli(
        &cli,
        "--xl --lfq: MyD8 is a labelled form of MyD4, itself a labelled form of DSS",
    );
}

/// A labelled form that answers to the light reagent's name, here by an alias, is not the
/// parent of another labelled form of that reagent: both name the light reagent, and the
/// family is accepted.
#[test]
fn a_labelled_form_answering_to_the_light_name_is_no_parent_of_its_sibling() {
    let mut cli = args(&["--lfq"]);
    let v: serde_yaml::Value = serde_yaml::from_str(
        "[{name: MyD4, aliases: [DSS], label_of: DSS, sites: K, \
           intact: {composition: H(6) 2H(4) C(8) O(2)}}, \
          {name: MyD8, label_of: DSS, sites: K, intact: {composition: H(2) 2H(8) C(8) O(2)}}]",
    )
    .unwrap();
    cli.xl = Some(crate::config::mods::xl_set(&v).unwrap());
    accepted_cli(&cli);
}

#[test]
fn a_labelled_reagent_family_is_refused_naming_the_flag_to_change() {
    rejected(
        &["--xl", "DSS; DSS-d4; DSSO", "--lfq"],
        "--xl --lfq: DSSO is not a form of DSS",
    );
    rejected(
        &["--xl", "DSS; DSS-d4; BS2G; BS2G-d4", "--lfq"],
        "--xl --lfq: the declared linkers hold 2 labelled reagent families",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--mbr"],
        "--xl --lfq --mbr: match between runs is not supported",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--lfq-tol", "0.01da"],
        "needs --lfq-tol in ppm",
    );
    rejected(
        &["--xl", "DSA; DSA-13C6", "--lfq", "--isotope-error", "0..6"],
        "--isotope-error 0..6: DSA-13C6 lies 6 isotope spacings above DSA",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error=-6..0"],
        "--isotope-error -6..0: DSS-d4 lies 4 isotope spacings above DSS",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--label", "silac2"],
        "--xl does not support: --label",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error=-1..3"],
        "--isotope-error -1..3: DSS-d4 lies 4 isotope spacings above DSS, so a precursor of \
         DSS picked at isotope offset +3 would also match DSS-d4 at offset -1",
    );
    rejected(
        &["--xl", "DSA; DSA-13C6", "--lfq", "--isotope-error", "7..13"],
        "--isotope-error 7..13: DSA-13C6 lies 6 isotope spacings above DSA",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error", "3..5"],
        "--isotope-error 3..5: DSS-d4 lies 4 isotope spacings above DSS, so a precursor of \
         DSS-d4 picked at its monoisotopic peak would also match DSS at isotope offset +4; give \
         --isotope-error a range whose ends differ by less than 4 and that holds neither 4 nor -4",
    );
    rejected(
        &["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error=-4..-3"],
        "--isotope-error -4..-3: DSS-d4 lies 4 isotope spacings above DSS, so a precursor of \
         DSS picked at its monoisotopic peak would also match DSS-d4 at isotope offset -4",
    );
    accepted(&["--xl", "DSA; DSA-13C6", "--lfq"]);
    accepted(&["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error=-1..2"]);
    accepted(&["--xl", "BS3; BS3-d4", "--isotope-error", "0..6"]);
}

/// SDRF settings declaring the cross-linker cells `xl`, and in each file the cross-linkers
/// its rows name, resolved as the SDRF reader resolves them.
fn sdrf(xl: &[&str], files: &[(&str, &[&str])]) -> crate::sdrf::SdrfSettings {
    let form = |n: &&str| xl::spec::from_sdrf(n, model::unimod::bundled()).unwrap();
    crate::sdrf::SdrfSettings {
        xl: xl.iter().map(|x| x.to_string()).collect(),
        xl_files: files
            .iter()
            .map(|(f, n)| (f.to_string(), n.iter().map(form).collect()))
            .collect(),
        ..Default::default()
    }
}

/// The flags of an `--lfq` search given `--spectrum` and `extra`, with the SDRF `s` applied.
fn sdrf_applied(s: &crate::sdrf::SdrfSettings, extra: &[&str]) -> Result<Cli, String> {
    use clap::{CommandFactory, FromArgMatches};
    let base = [
        "andes",
        "--spectrum",
        "x",
        "--database",
        "y",
        "--output-pin",
        "o",
        "--lfq",
    ];
    let m = crate::TopCli::command()
        .try_get_matches_from(base.iter().chain(extra))
        .unwrap();
    let mut cli = Cli::from_arg_matches(&m).unwrap();
    let mut sources = crate::params::sources::ParamSources::default();
    crate::sdrf::apply(s, &mut cli, &m, &mut sources)?;
    Ok(cli)
}

/// An SDRF file that declares some but not all forms of the family --xl --lfq quantifies is
/// refused, whether the SDRF or --xl declares the family; a single reagent in --xl, files
/// that declare every form, and files that declare none of the family's forms pass.
#[test]
fn an_sdrf_file_that_lacks_a_form_of_the_family_is_refused_for_lfq() {
    let checked = |s: &crate::sdrf::SdrfSettings, extra: &[&str]| -> Result<(), String> {
        check_flag_combinations(&sdrf_applied(s, extra)?)
    };
    let family = ["NT=DSS;AC=XLMOD:02001", "NT=DSS-d4;AC=XLMOD:02002"];
    let split = sdrf(
        &family,
        &[
            ("a.raw", &["DSS"]),
            ("b.raw", &["DSS-d4"]),
            ("c.raw", &["DSS"]),
        ],
    );
    for extra in [&[][..], &["--xl", "DSS; DSS-d4"], &["--xl", "BS3; BS3-d4"]] {
        let e = checked(&split, extra).unwrap_err();
        assert!(
            e.contains(
                "--sdrf with --lfq: `comment[cross-linker]` of a.raw declares only DSS of DSS, \
                 DSS-d4, the forms of DSS (2 more files lack a form)"
            ),
            "{extra:?}: {e}"
        );
    }
    checked(&split, &["--xl", "DSS"]).unwrap();
    checked(&split, &["--xl", "DSS-d4"]).unwrap();
    let whole = sdrf(
        &family,
        &[("a.raw", &["DSS", "DSS-d4"]), ("b.raw", &["DSS-d4", "DSS"])],
    );
    checked(&whole, &[]).unwrap();
    checked(&whole, &["--xl", "DSS; DSS-d4"]).unwrap();
    let other = sdrf(
        &["NT=DSSO;AC=XLMOD:02126"],
        &[("a.raw", &["DSSO"]), ("b.raw", &["DSSO"])],
    );
    checked(&other, &["--xl", "DSS; DSS-d4"]).unwrap();
}

/// Rows that name one input as a raw file and its converted copy declare the forms of that one
/// input when `--spectrum` points at it and neither file lies next to the SDRF: the forms are
/// grouped by the file stem, the key `--spectrum` inputs are matched to the SDRF by.
#[test]
fn one_input_named_two_ways_holds_both_forms_with_spectrum_and_no_files_by_the_sdrf() {
    let dir = tempfile::tempdir().unwrap();
    let text = "source name\tcomment[data file]\tcomment[label]\tcomment[cross-linker]\n\
                s\ta.raw\tlabel free sample\tNT=DSS;AC=XLMOD:02001\n\
                s\ta.mzML\tlabel free sample\tNT=DSS-d4;AC=XLMOD:02002\n";
    let s = crate::sdrf::parse(text, dir.path()).unwrap();
    let cli = sdrf_applied(&s, &["--spectrum", "/data/a.mzML"]).unwrap();
    if let Err(e) = check_flag_combinations(&cli) {
        panic!("one input named two ways was refused: {e}");
    }
}

/// A family member is declared by an SDRF file when it is the file's reagent, by a name, an
/// alias or an XLMOD accession, whatever the member is called: a custom entry named `BS3` is
/// the SDRF's `NT=BS3`, and custom entries known only by their XLMOD accessions are the
/// SDRF's forms of those accessions.
#[test]
fn an_sdrf_file_declares_the_custom_entries_that_are_its_reagents() {
    let configured = |s: &crate::sdrf::SdrfSettings, yaml: &str| -> Result<(), String> {
        let mut cli = sdrf_applied(s, &[]).unwrap();
        let v: serde_yaml::Value = serde_yaml::from_str(yaml).unwrap();
        cli.xl = Some(crate::config::mods::xl_set(&v).unwrap());
        check_flag_combinations(&cli)
    };
    let light = "sites: K, intact: {composition: H(10) C(8) O(2)}";
    let heavy = "sites: K, intact: {composition: H(6) 2H(4) C(8) O(2)}";
    let cells = ["NT=BS3;AC=XLMOD:02000", "NT=BS3-d4;AC=XLMOD:02002"];
    let whole = sdrf(&cells, &[("a.raw", &cells[..]), ("b.raw", &cells[..])]);
    let named_bs3 = format!("[{{name: BS3, {light}}}, BS3-d4]");
    if let Err(e) = configured(&whole, &named_bs3) {
        panic!("{named_bs3} with whole files was refused: {e}");
    }
    let split = sdrf(&cells, &[("a.raw", &cells[..1]), ("b.raw", &cells[1..])]);
    let by_xlmod = format!(
        "[{{name: MyBS3, xlmod: [XLMOD:02000], {light}}}, \
         {{name: MyBS3-d4, label_of: XLMOD:02000, xlmod: [XLMOD:02002], {heavy}}}]"
    );
    let e = configured(&split, &by_xlmod).unwrap_err();
    assert!(
        e.contains(
            "`comment[cross-linker]` of a.raw declares only MyBS3 of MyBS3, MyBS3-d4, the forms \
             of MyBS3 (1 more files lack a form)"
        ),
        "{e}"
    );
}

#[test]
fn a_labelled_reagent_family_is_refused_for_what_its_envelope_cannot_model() {
    let dss = args(&["--xl", "DSS"]).xl.unwrap().0[0].clone();
    let family = |forms: &[(
        &str,
        f64,
        Option<model::crosslinkers::Elements>,
        Option<&str>,
    )]| {
        let mut cli = args(&["--xl", "DSS", "--lfq"]);
        cli.xl = Some(crate::cli::XlSet(
            forms
                .iter()
                .map(
                    |&(name, intact, composition, label_of)| xl::crosslinker::Crosslinker {
                        name: name.into(),
                        intact,
                        composition,
                        label_of: label_of.map(str::to_string),
                        ..dss.clone()
                    },
                )
                .collect(),
        ));
        cli
    };
    let light = dss.composition.unwrap();
    let with = |f: fn(&mut model::crosslinkers::Elements)| {
        let mut c = light;
        f(&mut c);
        Some(c)
    };
    let d4 = with(|c| {
        c.h -= 4;
        c.h2 += 4;
    });
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, None, None),
            ("DSS-d4", dss.intact + 4.0, d4, Some("DSS")),
        ]),
        "--xl --lfq: DSS is defined by a mass alone",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            (
                "DSS-18O",
                dss.intact + 4.0,
                with(|c| c.o18 = 2),
                Some("DSS"),
            ),
        ]),
        "--xl --lfq: DSS-18O carries 18O",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            ("DSS-x", dss.intact + 4.0, with(|c| c.c13 = -1), Some("DSS")),
        ]),
        "--xl --lfq: the composition of DSS-x removes heavy isotopes",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            ("DSS-d4", dss.intact + 4.0, d4, Some("DSS")),
            ("DSS-d8", dss.intact + 8.0, d4, Some("DSS-d4")),
        ]),
        "--xl --lfq: DSS-d8 is a labelled form of DSS-d4, itself a labelled form of DSS",
    );
    rejected_cli(
        &family(&[
            ("DSS-d4", dss.intact + 4.0, d4, Some("DSS")),
            ("DSS-d8", dss.intact + 8.0, d4, Some("DSS-d4")),
        ]),
        "--xl --lfq: DSS-d8 is a labelled form of DSS-d4, itself a labelled form of DSS",
    );
    rejected_cli(
        &family(&[
            ("DSS-d8a", dss.intact + 8.0, d4, Some("DSS-d4")),
            ("DSS-d8b", dss.intact + 12.0, d4, Some("DSS-d4")),
        ]),
        "--xl --lfq: DSS-d8a is a labelled form of DSS-d4, itself a labelled form of DSS",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            (
                "DSS-c",
                dss.intact + 16.09,
                with(|c| {
                    c.h -= 4;
                    c.h2 += 4;
                    c.c += 1;
                }),
                Some("DSS"),
            ),
        ]),
        "--xl --lfq: DSS and DSS-c differ in more than their isotopes",
    );
    accepted_cli(&family(&[
        ("DSS-d4", dss.intact + 4.0, d4, Some("DSS")),
        ("DSS-d12", dss.intact + 12.0, d4, Some("DSS")),
    ]));
    accepted_cli(&family(&[
        ("DSS", dss.intact, Some(light), Some("DSS")),
        ("DSS-d4", dss.intact + 4.0, d4, Some("DSS")),
    ]));
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            ("DSS-d4", dss.intact + 0.3, d4, Some("DSS")),
        ]),
        "less than half an isotope spacing",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            ("DSS-d40", dss.intact + 40.0, d4, Some("DSS")),
        ]),
        "--xl --lfq: DSS-d40 lies 40 isotope spacings above DSS",
    );
    rejected_cli(
        &family(&[
            ("DSS", dss.intact, Some(light), None),
            ("DSS-d2", dss.intact + 2.0, d4, Some("DSS")),
        ]),
        "the --xl default --isotope-error 0..2: DSS-d2 lies 2 isotope spacings above DSS",
    );
    let six: Vec<(String, f64)> = (0..=quant::label::MAX_CHANNELS)
        .map(|k| (format!("DSS-x{k}"), dss.intact + 4.0 * k as f64))
        .collect();
    let six: Vec<_> = six
        .iter()
        .map(|(n, m)| (n.as_str(), *m, Some(light), Some("DSS")))
        .collect();
    rejected_cli(&family(&six), "--xl --lfq: DSS has 6 forms");
}

#[test]
fn an_xl_search_rejects_two_inputs_that_share_a_run_name() {
    let dir = tempfile::tempdir().unwrap();
    let scratch = dir.path().to_string_lossy().into_owned();
    let pin = dir.path().join("out.pin").to_string_lossy().into_owned();
    let run = |extra: &[&str]| {
        let mut argv = vec![
            "--xl",
            "DSSO",
            "--spectrum",
            "/condition_A/sample.mzML",
            "--spectrum",
            "/condition_B/sample.mzML",
            "--temp-dir",
            &scratch,
            "--output-pin",
            &pin,
        ];
        argv.extend_from_slice(extra);
        let mut cli = args(&argv);
        super::inputs::prepare_run(&mut cli)
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    for quantified in [&["--lfq"][..], &["--lfq", "--mbr"]] {
        let e = run(quantified).expect_err("two runs named `sample`");
        assert!(e.starts_with("--xl --lfq: "), "{e}");
        assert!(
            e.contains("/condition_A/sample.mzML") && e.contains("/condition_B/sample.mzML"),
            "{e}"
        );
    }
    let e = run(&[]).expect_err("their spectra share their names in the PIN");
    assert!(e.contains("share the run name \"sample\""), "{e}");
}

#[test]
fn xl_quantification_rejects_a_data_file_of_two_samples_before_the_search() {
    let dir = tempfile::tempdir().unwrap();
    let scratch = dir.path().to_string_lossy().into_owned();
    let pin = dir.path().join("out.pin").to_string_lossy().into_owned();
    let sdrf = dir.path().join("design.sdrf.tsv");
    let run = |rows: &str| {
        std::fs::write(&sdrf, format!("source name\tcomment[data file]\n{rows}")).unwrap();
        let sdrf = sdrf.to_string_lossy().into_owned();
        let mut cli = args(&[
            "--xl",
            "DSSO",
            "--lfq",
            "--sdrf",
            &sdrf,
            "--spectrum",
            "/data/a.mzML",
            "--temp-dir",
            &scratch,
            "--output-pin",
            &pin,
        ]);
        super::inputs::prepare_run(&mut cli)
            .map(|_| ())
            .map_err(|e| e.to_string())
    };
    run("s1\ta.raw\ns2\tb.raw\n").expect("one sample per data file");
    let e = run("s1\ta.raw\ns2\ta.raw\n").expect_err("a.raw of two samples");
    assert!(
        e.contains("--sdrf") && e.contains("a.raw") && e.contains("s1") && e.contains("s2"),
        "{e}"
    );
}

#[test]
fn glyco_rejects_the_flags_it_does_not_support() {
    rejected(
        &[
            "--glyco",
            "--output-parquet",
            "out",
            "--rescore",
            "--pep",
            "0.01",
        ],
        "--glyco does not support: --output-parquet, --pep",
    );
    let (_dir, chemistry) = chemistry_strategy();
    rejected(
        &["--glyco", "--strategy", chemistry.as_str()],
        "--glyco does not support: a chemistry stage",
    );
}

#[test]
fn glyco_match_between_runs_needs_lfq() {
    rejected(&["--glyco", "--mbr"], "--glyco --mbr needs --lfq");
}

#[test]
fn the_diagnostic_glyco_pin_is_not_rescored() {
    accepted(&["--glyco", "--debug-glyco"]);
    rejected(
        &["--glyco", "--debug-glyco", "--rescore"],
        "--debug-glyco and --rescore cannot be combined",
    );
}

#[test]
fn glyco_quantification_needs_the_identification_q_values() {
    rejected(&["--glyco", "--lfq"], "--glyco --lfq needs --rescore");
    rejected(
        &["--glyco", "--lfq", "--mbr"],
        "--glyco --lfq needs --rescore",
    );
}

/// A strategy file with `text`, in a directory that lives as long as the guard.
fn strategy_file(text: &str) -> (tempfile::TempDir, String) {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("strategy.yaml");
    std::fs::write(&path, text).unwrap();
    let path = path.to_str().unwrap().to_string();
    (dir, path)
}

#[test]
fn dia_glyco_and_xl_run_the_main_search_alone() {
    for mode in [&["--dia"][..], &["--glyco"][..], &["--xl", "DSSO"][..]] {
        let mut argv = mode.to_vec();
        argv.extend(["--strategy", "advanced"]);
        rejected(
            &argv,
            "runs the main search alone: strategy advanced adds tune, widen, widen",
        );
        accepted(mode);
    }
}

#[test]
fn tune_combines_with_open_and_open_with_chemistry() {
    let (_g, tune_open) = strategy_file("strategy:\n  stages: [tune, open]\n");
    accepted(&["--strategy", tune_open.as_str()]);
    let (_h, open_chemistry) = strategy_file("strategy:\n  stages: [open, chemistry]\n");
    accepted(&["--strategy", open_chemistry.as_str()]);
    let (_i, all) = strategy_file("strategy:\n  stages: [tune, open, chemistry]\n");
    accepted(&["--strategy", all.as_str()]);
}

#[test]
fn the_removed_slice_width_flag_is_unknown() {
    let err = Wrap::try_parse_from(["andes", "--fragment-index-slice-da", "80"]).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
}

#[test]
fn the_removed_mode_flags_are_unknown() {
    for removed in ["--refine", "--optimize", "--open-search"] {
        let err = Wrap::try_parse_from(["andes", removed]).unwrap_err();
        assert_eq!(
            err.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{removed}"
        );
    }
    let err = Wrap::try_parse_from(["andes", "--refine-config", "x.yaml"]).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
    let err = Wrap::try_parse_from(["andes", "--optimize-sample", "60"]).unwrap_err();
    assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument);
}

#[test]
fn a_strategy_with_a_widen_stage_runs_it_as_its_own_search() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("widen.yaml");
    std::fs::write(
        &path,
        "strategy:\n  stages:\n    - main\n    - {kind: widen, digestion: {termini: 1}}\n",
    )
    .unwrap();
    let parsed = Wrap::try_parse_from(["andes", "--strategy", path.to_str().unwrap()]).unwrap();
    assert!(parsed.args.strategy.runs_stages());
}

/// A strategy file whose last stage is `novo`, in a directory that lives as long as the guard.
fn novo_strategy() -> (tempfile::TempDir, String) {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("novo.yaml");
    std::fs::write(&path, "strategy:\n  stages: [main, novo]\n").unwrap();
    let text = path.to_str().unwrap().to_string();
    (dir, text)
}

#[test]
fn a_novo_stage_without_a_decoder_is_rejected_before_the_search() {
    let (_guard, strategy) = novo_strategy();
    rejected(
        &["--strategy", &strategy, "--spectrum", "a.mzML", "--database", "d.fasta"],
        "--predictor-models",
    );

    let models = tempfile::tempdir().unwrap();
    let empty = models.path().to_str().unwrap().to_string();
    rejected(
        &[
            "--strategy", &strategy, "--spectrum", "a.mzML", "--database", "d.fasta",
            "--predictor-models", &empty,
        ],
        "holds no novo/ directory",
    );

    std::fs::create_dir(models.path().join("novo")).unwrap();
    accepted(&[
        "--strategy", &strategy, "--spectrum", "a.mzML", "--database", "d.fasta",
        "--predictor-models", &empty,
    ]);
}

#[test]
fn a_novo_stage_with_entrapment_is_rejected_before_the_search() {
    let (_guard, strategy) = novo_strategy();
    let models = tempfile::tempdir().unwrap();
    std::fs::create_dir(models.path().join("novo")).unwrap();
    rejected(
        &[
            "--strategy", &strategy, "--spectrum", "a.mzML", "--database", "d.fasta",
            "--predictor-models", models.path().to_str().unwrap(),
            "--add-entrapment",
        ],
        "--add-entrapment cannot be combined",
    );
}

#[test]
fn predict_novo_without_a_decoder_is_rejected_before_the_search() {
    rejected(
        &[
            "--spectrum", "a.mzML", "--database", "d.fasta",
            "--predict", "rt,ms2,novo",
        ],
        "--predictor-models",
    );
}
