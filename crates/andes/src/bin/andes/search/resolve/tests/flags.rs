//! Tests of incompatible flag combinations.

use super::checks::check_flag_combinations;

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

fn accepted(extra: &[&str]) {
    if let Err(e) = check_flag_combinations(&args(extra)) {
        panic!("{extra:?} was rejected: {e}");
    }
}

fn rejected(extra: &[&str], fragment: &str) {
    match check_flag_combinations(&args(extra)) {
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
    accepted(&["--rescore", "--chimeric", "--refine"]);
    accepted(&["--dia"]);
    accepted(&["--open-search"]);
    accepted(&["--lfq", "--mbr", "--rescore"]);
    accepted(&["--glyco", "--glyco-index-sequon-only"]);
    accepted(&["--glyco", "--lfq", "--mbr"]);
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
fn dia_is_not_combined_with_other_modes() {
    rejected(&["--dia", "--chimeric"], "--dia and --chimeric");
    rejected(&["--dia", "--open-search"], "--dia and --open-search");
    rejected(&["--dia", "--refine"], "--dia and --refine");
    rejected(&["--dia", "--glyco"], "--dia and --glyco");
    rejected(&["--dia", "--xl", "DSSO"], "--dia and --xl");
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
    rejected(&["--open-search", "--glyco"], "not supported with --glyco");
    rejected(&["--open-search", "--chimeric"], "with --chimeric");
    rejected(&["--open-search", "--label", "x"], "with --label");
    rejected(&["--open-search", "--tmt", "tmt10plex"], "with --tmt");
    rejected(&["--open-search", "--lfq"], "with --lfq or --mbr");
    rejected(&["--open-search", "--mbr"], "with --lfq or --mbr");
    rejected(&["--open-search", "--refine"], "with --refine");
    rejected(&["--open-search", "--xl", "DSSO"], "with --xl");
    rejected(
        &["--open-search", "--isotope-error", "0..2"],
        "remove --isotope-error",
    );
}

#[test]
fn xl_rejects_the_flags_it_does_not_support() {
    rejected(
        &[
            "--xl",
            "DSSO",
            "--output-tsv",
            "out.tsv",
            "--chimeric",
            "--refine",
        ],
        "--xl does not support: --output-tsv, --refine, --chimeric",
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
    accepted(&["--xl", "DSA; DSA-13C6", "--lfq"]);
    accepted(&["--xl", "BS3; BS3-d4", "--lfq", "--isotope-error=-1..2"]);
    accepted(&["--xl", "BS3; BS3-d4", "--isotope-error", "0..6"]);
}

/// An SDRF file that declares some but not all forms of the family --xl --lfq quantifies is
/// refused, whether the SDRF or --xl declares the family; a single reagent in --xl, files
/// that declare every form, and files that declare none of the family's forms pass.
#[test]
fn an_sdrf_file_that_lacks_a_form_of_the_family_is_refused_for_lfq() {
    use clap::{CommandFactory, FromArgMatches};
    let sdrf = |xl: &[&str], files: &[(&str, &[&str])]| crate::sdrf::SdrfSettings {
        xl: xl.iter().map(|x| x.to_string()).collect(),
        xl_files: files
            .iter()
            .map(|(f, n)| (f.to_string(), n.iter().map(|n| n.to_string()).collect()))
            .collect(),
        ..Default::default()
    };
    let checked = |s: &crate::sdrf::SdrfSettings, extra: &[&str]| -> Result<(), String> {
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
        check_flag_combinations(&cli)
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
fn xl_quantification_rejects_two_inputs_that_share_a_run_name() {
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
    run(&[]).expect("without quantification the search does not name runs by their stem");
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
        "--glyco does not support: --output-parquet, --rescore, --pep",
    );
    rejected(
        &["--glyco", "--refine"],
        "--glyco does not support: --refine",
    );
}

#[test]
fn glyco_match_between_runs_needs_lfq() {
    rejected(&["--glyco", "--mbr"], "--glyco --mbr needs --lfq");
}

#[test]
fn optimize_is_not_supported_with_glyco() {
    rejected(
        &["--glyco", "--optimize"],
        "--optimize is not supported with --glyco",
    );
}
