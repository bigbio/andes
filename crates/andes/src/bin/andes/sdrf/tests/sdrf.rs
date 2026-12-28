use super::*;

fn sdrf(header: &[&str], rows: &[&[&str]]) -> String {
    let mut s = header.join("\t");
    for r in rows {
        s.push('\n');
        s.push_str(&r.join("\t"));
    }
    s
}

const H: &[&str] = &[
    "source name",
    "Comment[data file]",
    "comment[label]",
    "comment[cleavage agent details]",
    "comment[modification parameters]",
    "comment[modification parameters]",
    "comment[precursor mass tolerance]",
    "comment[fragment mass tolerance]",
    "comment[dissociation method]",
];

#[test]
fn label_free_trypsin_phospho() {
    let t = sdrf(
        H,
        &[
            &[
                "s1",
                "a.raw",
                "label free sample",
                "NT=Trypsin;AC=MS:1001251",
                "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed;PP=Anywhere",
                "NT=Phospho;TA=S,T,Y;MT=Variable;PP=Anywhere",
                "10 ppm",
                "0.02 Da",
                "NT=HCD;AC=PRIDE:0000590",
            ],
            &[
                "s2",
                "b.raw",
                "label free sample",
                "NT=Trypsin;AC=MS:1001251",
                "NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed;PP=Anywhere",
                "NT=Phospho;TA=S,T,Y;MT=Variable;PP=Anywhere",
                "10 ppm",
                "0.02 Da",
                "NT=HCD;AC=PRIDE:0000590",
            ],
        ],
    );
    let s = parse(&t, Path::new("/d")).unwrap();
    assert_eq!(
        s.data_files,
        vec![PathBuf::from("/d/a.raw"), PathBuf::from("/d/b.raw")]
    );
    assert_eq!(s.enzyme.as_deref(), Some("trypsin"));
    assert_eq!(s.precursor_tol.as_deref(), Some("10ppm"));
    assert_eq!(s.fixed_mods, Some(vec!["Carbamidomethyl (C)".to_string()]));
    assert_eq!(s.variable_mods, Some(vec!["Phospho (STY)".to_string()]));
    assert_eq!(s.quant, Some(Quant::Lfq));
    assert_eq!(s.dissociation, Some(ActivationMethod::HCD));
    assert_eq!(s.fragment_tol.as_deref(), Some("0.02 Da"));
    model::modification::spec::parse_mod_list(&s.fixed_mods.unwrap().join(", "), true).unwrap();
    model::modification::spec::parse_mod_list(&s.variable_mods.unwrap().join(", "), false).unwrap();
}

#[test]
fn tmt_plex_is_the_smallest_holding_the_labels() {
    let row = |f: &str, l: &str| -> Vec<String> {
        vec![
            "s".into(),
            f.into(),
            l.into(),
            "NT=Trypsin".into(),
            "NT=TMT6plex;TA=K;MT=Fixed;PP=Anywhere".into(),
            "NT=TMT6plex;PP=Any N-term;MT=Fixed".into(),
            "20 ppm".into(),
            "not available".into(),
            "HCD".into(),
        ]
    };
    let labels10 = [
        "TMT126", "TMT127N", "TMT127C", "TMT128N", "TMT128C", "TMT129N", "TMT129C", "TMT130N",
        "TMT130C", "TMT131",
    ];
    let rows: Vec<Vec<String>> = labels10.iter().map(|l| row("a.raw", l)).collect();
    let refs: Vec<Vec<&str>> = rows
        .iter()
        .map(|r| r.iter().map(String::as_str).collect())
        .collect();
    let slices: Vec<&[&str]> = refs.iter().map(|r| r.as_slice()).collect();
    let s = parse(&sdrf(H, &slices), Path::new(".")).unwrap();
    assert_eq!(s.quant, Some(Quant::Isobaric("tmt10".into())));
    assert_eq!(s.data_files.len(), 1);
    assert_eq!(
        s.fixed_mods,
        Some(vec![
            "TMT6plex (K)".to_string(),
            "TMT6plex (N-term)".to_string()
        ])
    );
    let mut rows11 = rows.clone();
    rows11.push(row("a.raw", "TMT131C"));
    let refs: Vec<Vec<&str>> = rows11
        .iter()
        .map(|r| r.iter().map(String::as_str).collect())
        .collect();
    let slices: Vec<&[&str]> = refs.iter().map(|r| r.as_slice()).collect();
    let s = parse(&sdrf(H, &slices), Path::new(".")).unwrap();
    assert_eq!(s.quant, Some(Quant::Isobaric("tmt11".into())));
}

#[test]
fn silac_channels_come_from_the_label_mods_and_leave_the_search_lists() {
    let silac = |mods: [&str; 2]| {
        let rows = ["SILAC light", "SILAC heavy"]
            .map(|l| ["s", "a.raw", l, "NT=Trypsin", mods[0], mods[1], "10 ppm", "", ""]);
        let slices: Vec<&[&str]> = rows.iter().map(|r| r.as_slice()).collect();
        parse(&sdrf(H, &slices), Path::new(".")).unwrap()
    };
    let s = silac([
        "NT=Label:13C(6)15N(2);TA=K;MT=Variable;PP=Anywhere",
        "NT=Label:13C(6)15N(4);TA=R;MT=Variable;PP=Anywhere",
    ]);
    assert_eq!(s.quant, Some(Quant::Label("[][Lys8,Arg10]".into())));
    assert_eq!(s.variable_mods, Some(vec![]));
    let s = silac(["NT=Label:13C(6);TA=K,R;MT=Variable;PP=Anywhere", ""]);
    assert_eq!(s.quant, Some(Quant::Label("[][Lys6,Arg6]".into())));
    assert_eq!(s.variable_mods, Some(vec![]));
}

#[test]
fn rows_that_disagree_are_an_error_naming_the_column_and_files() {
    let a: &[&str] = &[
        "s",
        "a.raw",
        "label free sample",
        "Trypsin",
        "",
        "",
        "10 ppm",
        "",
        "",
    ];
    let b: &[&str] = &[
        "s",
        "b.raw",
        "label free sample",
        "Lys-C",
        "",
        "",
        "10 ppm",
        "",
        "",
    ];
    let e = parse(&sdrf(H, &[a, b]), Path::new(".")).unwrap_err();
    assert!(
        e.contains("cleavage agent details") && e.contains("a.raw") && e.contains("b.raw"),
        "{e}"
    );
}

#[test]
fn the_name_or_the_accession_whichever_resolves() {
    let item = |v: &str| ModParam::parse(v).unwrap()[0].item();
    assert_eq!(
        item("NT=Acetyl;AC=UNIMOD:67;PP=Protein N-term;MT=Variable").unwrap(),
        "Acetyl (Protein N-term)"
    );
    assert_eq!(
        item("NT=Phosphorylation;AC=UNIMOD:21;TA=S,T;MT=Variable").unwrap(),
        "UNIMOD:21 (ST)"
    );
    assert!(item("NT=Nothing;TA=S;MT=Variable").is_err());
}

#[test]
fn a_converted_data_file_is_found_by_its_stem() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("run1.mzML"), "").unwrap();
    assert_eq!(
        resolve_data_file(dir.path(), "run1.raw"),
        dir.path().join("run1.mzML")
    );
    assert_eq!(
        resolve_data_file(dir.path(), "run2.raw"),
        dir.path().join("run2.raw")
    );
}

#[test]
fn terminal_mods_and_reserved_words() {
    assert_eq!(
        ModParam::parse("NT=Acetyl;AC=UNIMOD:1;PP=Protein N-term;MT=Variable").unwrap()[0]
            .item()
            .unwrap(),
        "Acetyl (Protein N-term)"
    );
    assert_eq!(
        ModParam::parse("NT=Gln->pyro-Glu;TA=Q;PP=Any N-term;MT=Variable").unwrap()[0]
            .item()
            .unwrap(),
        "Gln->pyro-Glu (N-term Q)"
    );
    assert!(
        ModParam::parse("NT=Oxidation;TA=M").is_err(),
        "MT is required"
    );
    assert_eq!(value(" not applicable "), None);
    assert_eq!(tolerance("20 mmu").unwrap(), "0.02da");
    assert_eq!(norm_header("Comment [ Data File ]"), "comment[data file]");
    assert!(enzyme_of("NT=Pepsin").is_err());
    let two = enzyme_of("NT=Trypsin/P;AC=MS:1001313;NT=Lys-C;AC=MS:1001309").unwrap_err();
    assert!(
        two.contains("NT= appears twice") && two.contains(CLEAVAGE),
        "{two}"
    );
    assert_eq!(enzyme_of("NT=Trypsin/P;AC=MS:1001313").unwrap(), "trypsin");
    for both in ["NT=Trypsin;Lys-C", "Lys-C;NT=Trypsin"] {
        assert!(enzyme_of(both).is_err(), "{both}");
    }
    assert_eq!(enzyme_of("Trypsin").unwrap(), "trypsin");
}

const HX: &[&str] = &[
    "source name",
    "comment[data file]",
    "comment[label]",
    "comment[cross-linker]",
];

#[test]
fn the_crosslinkers_are_read_checked_and_listed() {
    let row = |f: &'static str, x: &'static str| -> Vec<&'static str> {
        vec!["s", f, "label free sample", x]
    };
    let dsso = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98";
    let t = sdrf(HX, &[&row("a.raw", dsso), &row("b.raw", dsso)]);
    let s = parse(&t, Path::new(".")).unwrap();
    assert_eq!(s.xl, vec![dsso.to_string()]);
    let t = sdrf(
        HX,
        &[&row("a.raw", dsso), &row("b.raw", "NT=DSS;AC=XLMOD:02001")],
    );
    let s = parse(&t, Path::new(".")).unwrap();
    assert_eq!(
        s.xl,
        vec![dsso.to_string(), "NT=DSS;AC=XLMOD:02001".to_string()]
    );
    let t = sdrf(HX, &[&row("a.raw", dsso), &row("b.raw", "not applicable")]);
    let e = parse(&t, Path::new(".")).unwrap_err();
    assert!(
        e.contains("cross-linker") && e.contains("some files"),
        "{e}"
    );
    let t = sdrf(HX, &[&row("a.raw", "NT=DSS;CL=yes")]);
    let e = parse(&t, Path::new(".")).unwrap_err();
    assert!(e.contains("CL=yes but DSS is not MS-cleavable"), "{e}");
    let t = sdrf(HX, &[&row("a.raw", "not applicable")]);
    assert!(parse(&t, Path::new(".")).unwrap().xl.is_empty());
}

#[test]
fn every_crosslinker_column_of_a_row_is_read() {
    let h = [
        "source name",
        "comment[data file]",
        "comment[label]",
        "comment[cross-linker]",
        "comment[cross-linker]",
    ];
    let pdh = "NT=PDH;AC=XLMOD:02209";
    let dmtmm = "NT=DMTMM;AC=XLMOD:02208";
    let t = sdrf(
        &h,
        &[
            &["s", "a.raw", "label free sample", pdh, dmtmm],
            &["s", "b.raw", "label free sample", "NT=DSS;AC=XLMOD:02001", "not applicable"],
        ],
    );
    let s = parse(&t, Path::new(".")).unwrap();
    assert_eq!(
        s.xl,
        vec![pdh.to_string(), dmtmm.to_string(), "NT=DSS;AC=XLMOD:02001".to_string()]
    );
    let groups = split(&t, Path::new(".")).unwrap();
    assert_eq!(groups.len(), 2);
    assert_eq!(groups[0].xl, vec![pdh.to_string(), dmtmm.to_string()]);
    assert_eq!(groups[1].xl, vec!["NT=DSS;AC=XLMOD:02001".to_string()]);
}

#[test]
fn the_sdrf_crosslinker_applies_below_the_command_line_and_the_config() {
    use clap::{CommandFactory, FromArgMatches};
    let s = SdrfSettings {
        xl: vec!["NT=DSBU;AC=XLMOD:02120;TA=K,nterm".into()],
        ..Default::default()
    };
    let run = |extra: &[&str], yaml: Option<&str>| -> crate::SearchArgs {
        let base = [
            "andes",
            "--spectrum",
            "x",
            "--database",
            "y",
            "--output-pin",
            "o",
        ];
        let m = crate::TopCli::command()
            .try_get_matches_from(base.iter().chain(extra))
            .unwrap();
        let mut a = crate::SearchArgs::from_arg_matches(&m).unwrap();
        let mut src = ParamSources::default();
        if let Some(y) = yaml {
            let c = crate::config::RunConfig::from_yaml_str(y).unwrap();
            crate::config::apply(c, &mut a, &m, &mut src).unwrap();
        }
        apply(&s, &mut a, &m, &mut src).unwrap();
        a
    };
    let x = run(&[], None).xl.unwrap().0.remove(0);
    assert_eq!(x.name, "DSBU");
    assert_eq!(x.describe_sites(), "K, Protein N-term");
    assert_eq!(
        run(&["--xl", "DSS"], None).xl.unwrap().0.remove(0).name,
        "DSS"
    );
    let cfg = Some("search:\n  xl: DSSO\n");
    assert_eq!(run(&[], cfg).xl.unwrap().0.remove(0).name, "DSSO");
    assert_eq!(
        run(&["--xl", "DSS"], cfg).xl.unwrap().0.remove(0).name,
        "DSS"
    );
}

#[test]
fn equal_sdrf_crosslinkers_written_differently_are_one_linker() {
    use clap::{CommandFactory, FromArgMatches};
    let apply_xl = |cells: &[&str]| -> Result<Vec<String>, String> {
        let s = SdrfSettings {
            xl: cells.iter().map(|c| c.to_string()).collect(),
            ..Default::default()
        };
        let base = [
            "andes",
            "--spectrum",
            "x",
            "--database",
            "y",
            "--output-pin",
            "o",
        ];
        let m = crate::TopCli::command().try_get_matches_from(base).unwrap();
        let mut a = crate::SearchArgs::from_arg_matches(&m).unwrap();
        apply(&s, &mut a, &m, &mut ParamSources::default())?;
        Ok(a.xl.unwrap().0.into_iter().map(|x| x.name).collect())
    };
    assert_eq!(
        apply_xl(&["NT=DSSO;AC=XLMOD:02126", "AC=XLMOD:02126;NT=DSSO"]).unwrap(),
        vec!["DSSO"]
    );
    assert_eq!(
        apply_xl(&["NT=DSSO;TA=K,S", "NT=DSSO;TA=S,K"]).unwrap(),
        vec!["DSSO"]
    );
    let e = apply_xl(&["NT=DSSO;TA=K", "NT=DSSO;TA=K,S"]).unwrap_err();
    assert!(e.contains("different settings"), "{e}");
}

#[test]
fn a_spectrum_missing_from_the_sdrf_is_a_line_of_its_own_marked_as_a_warning() {
    use clap::{CommandFactory, FromArgMatches};
    let s = SdrfSettings {
        data_files: vec![PathBuf::from("run1.mzML")],
        ..Default::default()
    };
    let base = [
        "andes",
        "--spectrum",
        "other.mzML",
        "--database",
        "y",
        "--output-pin",
        "o",
    ];
    let m = crate::TopCli::command().try_get_matches_from(base).unwrap();
    let mut a = crate::SearchArgs::from_arg_matches(&m).unwrap();
    let lines = apply(&s, &mut a, &m, &mut ParamSources::default()).unwrap();
    assert!(!lines[0].contains("WARN"), "{lines:?}");
    assert!(
        lines
            .iter()
            .any(|l| l.starts_with("WARN: --spectrum files not in the SDRF")
                && l.ends_with("other.mzML")),
        "{lines:?}"
    );
}

const DESIGN_H: &[&str] = &[
    "source name",
    "characteristics[organism part]",
    "characteristics[biological replicate]",
    "comment[instrument]",
    "comment[label]",
    "comment[fraction identifier]",
    "comment[technical replicate]",
    "comment[data file]",
];

fn design_row<'a>(
    source: &'a str,
    part: &'a str,
    bio: &'a str,
    label: &'a str,
    fraction: &'a str,
    file: &'a str,
) -> [&'a str; 8] {
    [
        source,
        part,
        bio,
        "NT=Orbitrap Fusion;AC=MS:1002416",
        label,
        fraction,
        "1",
        file,
    ]
}

#[test]
fn reference_and_blank_channels_get_their_roles_and_fractions_one_plex() {
    let rows = [
        design_row("S1", "Lung", "1", "TMT126", "1", "p1_Fr01.raw"),
        design_row("S2", "Liver", "1", "TMT127N", "1", "p1_Fr01.raw"),
        design_row(
            "PXD-GIS",
            "Global Internal Standard",
            "pooled",
            "TMT131",
            "1",
            "p1_Fr01.raw",
        ),
        design_row("PXD-blank", "blank", "1", "TMT127C", "1", "p1_Fr01.raw"),
        design_row("S1", "Lung", "1", "TMT126", "2", "p1_Fr02.raw"),
        design_row("S2", "Liver", "1", "TMT127N", "2", "p1_Fr02.raw"),
        design_row(
            "PXD-GIS",
            "Global Internal Standard",
            "pooled",
            "TMT131",
            "2",
            "p1_Fr02.raw",
        ),
        design_row("PXD-blank", "blank", "1", "TMT127C", "2", "p1_Fr02.raw"),
        design_row("S3", "Lung", "1", "TMT126", "1", "p2_Fr01.mzML.gz"),
    ];
    let rows: Vec<&[&str]> = rows.iter().map(|r| &r[..]).collect();
    let d = parse_isobaric_design(&sdrf(DESIGN_H, &rows)).unwrap();
    assert_eq!(d.plexes, 2);
    let r1 = &d.runs["p1_Fr01"];
    let r2 = &d.runs["p1_Fr02"];
    assert_eq!((r1.plex, r2.plex, d.runs["p2_Fr01"].plex), (1, 1, 2));
    assert_eq!(r2.fraction.as_deref(), Some("2"));
    assert_eq!(r1.instrument.as_deref(), Some("Orbitrap Fusion"));
    assert_eq!(r1.channels["126"].role, ChannelRole::Sample);
    assert_eq!(r1.channels["131"].role, ChannelRole::Reference);
    assert_eq!(r1.channels["131"].sample, "PXD-GIS");
    assert_eq!(r1.channels["127C"].role, ChannelRole::Blank);
}

#[test]
fn the_pooled_sample_column_and_an_empty_source_name_word_set_the_roles() {
    let h = [
        "source name",
        "characteristics[pooled sample]",
        "comment[label]",
        "comment[data file]",
    ];
    let rows: [&[&str]; 3] = [
        &["ref", "SN=a,b", "TMT126", "x.raw"],
        &["s", "not pooled", "TMT127N", "x.raw"],
        &["chan_empty", "not pooled", "TMT127C", "x.raw"],
    ];
    let d = parse_isobaric_design(&sdrf(&h, &rows)).unwrap();
    let c = &d.runs["x"].channels;
    assert_eq!(c["126"].role, ChannelRole::Reference);
    assert_eq!(c["127N"].role, ChannelRole::Sample);
    assert_eq!(c["127C"].role, ChannelRole::Blank);
    assert_eq!(d.runs["x"].fraction, None);
}

#[test]
fn two_files_of_one_channel_map_and_fraction_are_refused() {
    let rows = [
        design_row("S1", "Lung", "1", "TMT126", "1", "a.raw"),
        design_row("S1", "Lung", "1", "TMT126", "1", "b.raw"),
    ];
    let rows: Vec<&[&str]> = rows.iter().map(|r| &r[..]).collect();
    let e = parse_isobaric_design(&sdrf(DESIGN_H, &rows)).unwrap_err();
    assert!(e.contains("cannot be told apart"), "{e}");
    let rows = [design_row(
        "S1",
        "Lung",
        "1",
        "label free sample",
        "1",
        "a.raw",
    )];
    let rows: Vec<&[&str]> = rows.iter().map(|r| &r[..]).collect();
    let e = parse_isobaric_design(&sdrf(DESIGN_H, &rows)).unwrap_err();
    assert!(e.contains("not an isobaric"), "{e}");
}

#[test]
fn a_technical_replicate_per_channel_keeps_the_fractions_of_a_plex_together() {
    let h = [
        "source name",
        "comment[label]",
        "comment[technical replicate]",
        "comment[fraction identifier]",
        "comment[data file]",
    ];
    let rows: [&[&str]; 8] = [
        &["S1", "TMT126", "2", "1", "p_Fr01.raw"],
        &["S2", "TMT127N", "3", "1", "p_Fr01.raw"],
        &["S1", "TMT126", "2", "2", "p_Fr02.raw"],
        &["S2", "TMT127N", "3", "2", "p_Fr02.raw"],
        &["S1", "TMT126", "4", "1", "q_Fr01.raw"],
        &["S2", "TMT127N", "4", "1", "q_Fr01.raw"],
        &["S1", "TMT126", "2", "3", "p_Fr03.raw"],
        &["S2", "TMT127N", "3", "3", "p_Fr03.raw"],
    ];
    let d = parse_isobaric_design(&sdrf(&h, &rows)).unwrap();
    let plex = |r: &str| d.runs[r].plex;
    assert_eq!((plex("p_Fr01"), plex("p_Fr02"), plex("p_Fr03")), (1, 1, 1));
    assert_eq!(
        plex("q_Fr01"),
        2,
        "a repeat injection of the plex is its own plex"
    );
}

#[test]
fn the_files_of_two_cohort_projects_are_two_plexes() {
    let h = [
        "source name",
        "comment[label]",
        "comment[fraction identifier]",
        "comment[data file]",
        "comment[cohort project]",
        "comment[cohort project]",
    ];
    let rows: [&[&str]; 5] = [
        &["S1", "TMT126", "1", "A.f1.raw", "not available", "A"],
        &["S1", "TMT126", "2", "A.f2.raw", "not available", "A"],
        &["S1", "TMT126", "1", "B.f1.raw", "set 1", "B"],
        &["S1", "TMT126", "3", "B.f3.raw", "set 1", "B"],
        &["S1", "TMT126", "4", "B.f4.raw", "set 2", "B"],
    ];
    let d = parse_isobaric_design(&sdrf(&h, &rows)).unwrap();
    let plex = |r: &str| d.runs[r].plex;
    assert_eq!(
        ["A.f1", "A.f2", "B.f1", "B.f3", "B.f4"].map(plex),
        [1, 1, 2, 2, 3]
    );
}

#[test]
fn a_data_file_names_its_run_as_the_run_tables_do() {
    for file in [
        "x.raw",
        "x.mzML",
        "x.mzML.gz",
        "x.mgf.gz",
        "x.d",
        "x.d.zip",
        "x.d.tar",
        "x.d.tar.gz",
        "x.d.tgz",
        "x.d.gz",
        "X/x.D.ZIP",
    ] {
        assert_eq!(run_name(file), "x", "{file}");
    }
    assert_eq!(run_name("x.1.d.zip"), "x.1");
}

#[test]
fn the_sample_of_a_label_free_run_is_its_source_name() {
    let h = ["source name", "comment[label]", "comment[data file]"];
    let rows: [&[&str]; 4] = [
        &["HSA 0.1x", "label free sample", "dir/HSA_0.1x_001.raw"],
        &["HSA 0.1x", "label free sample", "HSA_0.1x_002.mzML.gz"],
        &["HSA 1x", "label free sample", "HSA_1x_001.raw"],
        &["HSA 1x", "label free sample", "HSA_1x_001.raw"],
    ];
    let samples = parse_sources_by_run(&sdrf(&h, &rows)).unwrap();
    assert_eq!(samples.len(), 3);
    assert_eq!(samples["HSA_0.1x_001"], "HSA 0.1x");
    assert_eq!(samples["HSA_0.1x_002"], "HSA 0.1x");
    assert_eq!(samples["HSA_1x_001"], "HSA 1x");
    let two: [&[&str]; 2] = [
        &["A", "label free sample", "r.raw"],
        &["B", "label free sample", "r.raw"],
    ];
    let e = parse_sources_by_run(&sdrf(&h, &two)).unwrap_err();
    assert!(e.contains("one sample"), "{e}");
    assert!(parse_sources_by_run("comment[data file]\nr.raw\n").is_err());
}

/// The cross-linker names each file of `s` declares.
fn xl_names(s: &SdrfSettings) -> Vec<(String, Vec<String>)> {
    s.xl_files
        .iter()
        .map(|(f, x)| (f.clone(), x.iter().map(|x| x.name.clone()).collect()))
        .collect()
}

#[test]
fn each_file_records_the_crosslinkers_its_rows_declare() {
    let h = [
        "source name",
        "comment[data file]",
        "comment[label]",
        "comment[cross-linker]",
        "comment[cross-linker]",
    ];
    let dss = "NT=DSS;AC=XLMOD:02001";
    let d4 = "NT=DSS-d4;AC=XLMOD:02002";
    let files = |rows: &[&[&str]]| xl_names(&parse(&sdrf(&h, rows), Path::new(".")).unwrap());
    let owned = |v: &[(&str, &[&str])]| -> Vec<(String, Vec<String>)> {
        v.iter()
            .map(|(f, n)| (f.to_string(), n.iter().map(|n| n.to_string()).collect()))
            .collect()
    };
    let s = parse(
        &sdrf(
            &h,
            &[
                &["s", "a.raw", "label free sample", dss, "not applicable"],
                &["s", "b.raw", "label free sample", d4, "not applicable"],
            ],
        ),
        Path::new("."),
    )
    .unwrap();
    assert_eq!(s.xl, vec![dss.to_string(), d4.to_string()]);
    assert_eq!(
        xl_names(&s),
        owned(&[("a.raw", &["DSS"]), ("b.raw", &["DSS-d4"])])
    );
    assert_eq!(
        files(&[
            &["s", "a.raw", "label free sample", dss, d4],
            &["s", "b.raw", "label free sample", d4, dss],
        ]),
        owned(&[("a.raw", &["DSS", "DSS-d4"]), ("b.raw", &["DSS-d4", "DSS"])])
    );
}

/// Two rows that name one input file in two ways, as a raw file and the converted copy found
/// next to the SDRF, declare the cross-linkers of that one file.
#[test]
fn rows_that_name_one_input_two_ways_declare_its_crosslinkers_together() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("a.mzML"), "").unwrap();
    let h = [
        "source name",
        "comment[data file]",
        "comment[label]",
        "comment[cross-linker]",
    ];
    let t = sdrf(
        &h,
        &[
            &["s", "a.raw", "label free sample", "NT=DSS;AC=XLMOD:02001"],
            &[
                "s",
                "a.mzML",
                "label free sample",
                "NT=DSS-d4;AC=XLMOD:02002",
            ],
        ],
    );
    let s = parse(&t, dir.path()).unwrap();
    assert_eq!(s.data_files, vec![dir.path().join("a.mzML")]);
    assert_eq!(
        xl_names(&s),
        vec![(
            "a.raw".to_string(),
            vec!["DSS".to_string(), "DSS-d4".to_string()]
        )]
    );
}

/// The SDRF's per-file cross-linkers reach the search whatever sets --xl, so that a family
/// re-declared by --xl or --config is checked against the files as the SDRF's own is.
#[test]
fn a_split_family_reaches_the_search_whatever_sets_the_crosslinkers() {
    use clap::{CommandFactory, FromArgMatches};
    let form = |n: &str| xl::spec::from_sdrf(n, model::unimod::bundled()).unwrap();
    let files = vec![
        ("a.raw".to_string(), vec![form("DSS")]),
        ("b.raw".to_string(), vec![form("DSS-d4")]),
    ];
    let s = SdrfSettings {
        xl: vec![
            "NT=DSS;AC=XLMOD:02001".into(),
            "NT=DSS-d4;AC=XLMOD:02002".into(),
        ],
        xl_files: files.clone(),
        ..Default::default()
    };
    let run = |extra: &[&str]| -> crate::SearchArgs {
        let base = [
            "andes",
            "--spectrum",
            "x",
            "--database",
            "y",
            "--output-pin",
            "o",
        ];
        let m = crate::TopCli::command()
            .try_get_matches_from(base.iter().chain(extra))
            .unwrap();
        let mut a = crate::SearchArgs::from_arg_matches(&m).unwrap();
        apply(&s, &mut a, &m, &mut ParamSources::default()).unwrap();
        a
    };
    assert_eq!(run(&[]).sdrf_xl_files, files);
    assert_eq!(run(&["--xl", "DSS; DSS-d4"]).sdrf_xl_files, files);
}

#[test]
fn acquisition_method_is_read_by_accession_or_name_and_splits_settings_groups() {
    let h = &[
        "source name",
        "comment[data file]",
        "Comment[proteomics data acquisition method]",
    ];
    let rows: &[&[&str]] = &[
        &[
            "s1",
            "a.raw",
            "NT=Data-independent acquisition;AC=PRIDE:0000450",
        ],
        &["s2", "b.raw", "AC=PRIDE:0000450"],
        &["s3", "c.raw", "data-dependent acquisition"],
        &["s4", "d.raw", "not available"],
    ];
    let groups = split(&sdrf(h, rows), Path::new(".")).unwrap();
    let acq: Vec<Option<Acquisition>> = groups.iter().map(|g| g.acquisition).collect();
    assert_eq!(acq, [Some(Acquisition::Dia), Some(Acquisition::Dda), None]);
    assert_eq!(groups[0].data_names, ["a.raw", "b.raw"]);
    assert_eq!(acquisition_of("NT=Selected reaction monitoring").unwrap(), None);
}

#[test]
fn dia_sub_methods_are_dia() {
    let dia = Some(Acquisition::Dia);
    for v in [
        "NT=diaPASEF;AC=PRIDE:0000650",
        "NT=SWATH MS;AC=PRIDE:0000447",
        "AC=PRIDE:0000451",
        "AC=PRIDE:0000452",
        "AC=PRIDE:0000453",
        "AC=PRIDE:0000454",
        "AC=PRIDE:0000462",
        "SWATH-MS",
        "swath",
        "dia-PASEF",
        "DIA",
        "NT=MSE",
        "NT=All-ion fragmentation",
    ] {
        assert_eq!(acquisition_of(v).unwrap(), dia, "{v}");
    }
    for v in [
        "NT=Parallel reaction monitoring;AC=PRIDE:0000629",
        "NT=Selected reaction monitoring;AC=PRIDE:0000630",
        "NT=PRM;AC=PRIDE:0000463",
        "media",
    ] {
        assert_eq!(acquisition_of(v).unwrap(), None, "{v}");
    }
    assert_eq!(acquisition_of("DDA").unwrap(), Some(Acquisition::Dda));
}

fn with_modification_cells(cells: [&str; 2]) -> String {
    sdrf(
        H,
        &[&["s1", "a.raw", "label free sample", "NT=Trypsin", cells[0], cells[1], "", "", ""]],
    )
}

#[test]
fn unknown_modifications_leave_the_defaults() {
    for cells in [
        ["not available", "not available"],
        ["Not Available", ""],
        ["", ""],
        ["not available", "not applicable"],
    ] {
        let s = parse(&with_modification_cells(cells), Path::new(".")).unwrap();
        assert_eq!((s.fixed_mods, s.variable_mods), (None, None), "{cells:?}");
    }
}

#[test]
fn modifications_that_do_not_apply_are_searched_as_none() {
    for cells in [["not applicable", "not applicable"], ["not applicable", ""]] {
        let s = parse(&with_modification_cells(cells), Path::new(".")).unwrap();
        assert_eq!(
            (s.fixed_mods, s.variable_mods),
            (Some(vec![]), Some(vec![])),
            "{cells:?}"
        );
    }
}

#[test]
fn one_listed_modification_makes_the_lists_complete() {
    let phospho = "NT=Phospho;TA=S,T,Y;MT=Variable;PP=Anywhere";
    let s = parse(
        &with_modification_cells([phospho, "not available"]),
        Path::new("."),
    )
    .unwrap();
    assert_eq!(s.fixed_mods, Some(vec![]));
    assert_eq!(s.variable_mods, Some(vec!["Phospho (STY)".to_string()]));
}

#[test]
fn unknown_modifications_are_a_group_of_their_own_and_warn() {
    use clap::{CommandFactory, FromArgMatches};
    let row = |file: &'static str, cell: &'static str| {
        ["s", file, "label free sample", "NT=Trypsin", cell, "", "", "", ""]
    };
    let (unknown, none) = (row("a.raw", "not available"), row("b.raw", "not applicable"));
    let t = sdrf(H, &[&unknown, &none]);
    let groups = split(&t, Path::new(".")).unwrap();
    assert_eq!(groups.len(), 2);
    assert_eq!(groups[0].fixed_mods, None);
    assert_eq!(groups[1].fixed_mods, Some(vec![]));
    let e = parse(&t, Path::new(".")).unwrap_err();
    assert!(e.contains("not available") && e.contains("(none)"), "{e}");

    let base = [
        "andes", "--spectrum", "a.raw", "--database", "y", "--output-pin", "o",
    ];
    let lines = |s: &SdrfSettings| {
        let m = crate::TopCli::command().try_get_matches_from(base).unwrap();
        let mut a = crate::SearchArgs::from_arg_matches(&m).unwrap();
        apply(s, &mut a, &m, &mut ParamSources::default()).unwrap()
    };
    let warned = |s: &SdrfSettings| {
        lines(s)
            .iter()
            .any(|l| l.starts_with("WARN") && l.contains("default modifications"))
    };
    assert!(warned(&groups[0]), "{:?}", lines(&groups[0]));
    assert!(!warned(&groups[1]), "{:?}", lines(&groups[1]));
}

fn lists(cell: &str) -> Result<(Vec<String>, Vec<String>), String> {
    let s = parse(&with_modification_cells([cell, ""]), Path::new("."))?;
    Ok((
        s.fixed_mods.unwrap_or_default(),
        s.variable_mods.unwrap_or_default(),
    ))
}

#[test]
fn a_terminus_listed_beside_residues_is_a_site_of_its_own() {
    let tmt = "NT=TMT6plex;AC=UNIMOD:737;MT=Fixed";
    for (sites, listed) in [
        ("TA=K,N-term", ["TMT6plex (K)", "TMT6plex (N-term)"]),
        (
            "TA=N-term, K;PP=Anywhere",
            ["TMT6plex (K)", "TMT6plex (N-term)"],
        ),
        ("TA=K,nterm", ["TMT6plex (K)", "TMT6plex (N-term)"]),
        (
            "TA=K,N-term;PP=Any N-term",
            ["TMT6plex (K)", "TMT6plex (N-term)"],
        ),
        (
            "TA=K,Protein N-term",
            ["TMT6plex (K)", "TMT6plex (Protein N-term)"],
        ),
        (
            "TA=K,N-term;PP=Protein N-term",
            ["TMT6plex (K)", "TMT6plex (Protein N-term)"],
        ),
    ] {
        let (fixed, variable) = lists(&format!("{tmt};{sites}")).unwrap();
        assert_eq!(fixed, listed, "{sites}");
        assert!(variable.is_empty(), "{variable:?}");
    }
    let methyl = lists("NT=Methyl;AC=UNIMOD:34;TA=C-term,D,E;PP=Anywhere;MT=Variable");
    assert_eq!(methyl.unwrap().1, ["Methyl (DE)", "Methyl (C-term)"]);
}

#[test]
fn a_terminus_alone_in_the_targets_is_the_site() {
    for (sites, site) in [
        ("TA=Protein N-term", "Protein N-term"),
        ("TA=N-term", "N-term"),
        ("TA=Any N-term", "N-term"),
        ("TA=N-term;PP=Protein N-term", "Protein N-term"),
        ("TA=NTERM", "N-term"),
        ("TA=N terminal", "N-term"),
        ("TA=C-term;PP=Any C-term", "C-term"),
    ] {
        let listed = lists(&format!("NT=Acetyl;AC=UNIMOD:1;MT=Variable;{sites}"));
        assert_eq!(listed.unwrap().1, [format!("Acetyl ({site})")], "{sites}");
    }
}

#[test]
fn a_residue_that_unimod_modifies_only_at_the_listed_terminus_is_read_there() {
    for (cell, listed) in [
        ("NT=Gln->pyro-Glu;TA=N-term,Q", "Gln->pyro-Glu (N-term Q)"),
        ("NT=Gln->pyro-Glu;TA=N-term Q", "Gln->pyro-Glu (N-term Q)"),
        (
            "NT=Met-loss;TA=Protein N-term, M",
            "Met-loss (Protein N-term M)",
        ),
    ] {
        let (_, variable) = lists(&format!("{cell};MT=Variable")).unwrap();
        assert_eq!(variable, [listed], "{cell}");
    }
}

#[test]
fn a_terminal_modification_of_some_residues_is_on_those_when_no_target_is_given() {
    for (cell, listed) in [
        ("NT=Gln->pyro-Glu;PP=Any N-term", "Gln->pyro-Glu (N-term Q)"),
        ("NT=Glu->pyro-Glu;PP=Any N-term", "Glu->pyro-Glu (N-term E)"),
        ("NT=Gln->pyro-Glu;TA=N-term", "Gln->pyro-Glu (N-term Q)"),
        (
            "NT=Gln->pyro-Glu;PP=Protein N-term",
            "Gln->pyro-Glu (Protein N-term Q)",
        ),
        ("NT=Acetyl;PP=Any N-term", "Acetyl (N-term)"),
        ("NT=Acetyl;PP=Protein N-term", "Acetyl (Protein N-term)"),
        ("NT=TMT6plex;PP=Any N-term", "TMT6plex (N-term)"),
        ("NT=Phospho;PP=Any N-term", "Phospho (N-term)"),
        (
            "NT=Trimethyl;PP=Protein N-term",
            "Trimethyl (Protein N-term)",
        ),
        (
            "NT=Gln->pyro-Glu;TA=E;PP=Any N-term",
            "Gln->pyro-Glu (N-term E)",
        ),
    ] {
        let (_, variable) = lists(&format!("{cell};MT=Variable")).unwrap();
        assert_eq!(variable, [listed], "{cell}");
    }
}

#[test]
fn residues_written_without_commas_are_a_residue_list() {
    for (cell, listed) in [
        ("NT=Deamidated;AC=UNIMOD:7;TA=NQ", "Deamidated (NQ)"),
        ("NT=Phospho;AC=UNIMOD:21;TA=STY", "Phospho (STY)"),
        ("NT=Phospho;AC=UNIMOD:21;TA=ST;PP=Anywhere", "Phospho (ST)"),
        ("NT=Phospho;AC=UNIMOD:21;TA=S/T/Y", "Phospho (STY)"),
        ("NT=Deamidated;AC=UNIMOD:7;TA=N Q", "Deamidated (NQ)"),
        ("NT=Methyl;AC=UNIMOD:34;TA=KR", "Methyl (KR)"),
    ] {
        let (_, variable) = lists(&format!("{cell};MT=Variable")).unwrap();
        assert_eq!(variable, [listed], "{cell}");
    }
}

#[test]
fn a_word_in_the_targets_is_never_read_as_residues() {
    for word in [
        "Methionine",
        "MET",
        "CYS",
        "LYSINE",
        "VALINE",
        "SERINE",
        "ANY",
        "any",
        "ANYWHERE",
        "NA",
        "N/A",
        "NTERMQ",
        "TERM",
        "['C']",
    ] {
        let e = lists(&format!("NT=Oxidation;AC=UNIMOD:35;TA={word};MT=Variable")).unwrap_err();
        assert!(e.contains(&format!("TA={word}")), "{word}: {e}");
    }
}

#[test]
fn methionine_loss_without_a_residue_is_searched_on_methionine_only() {
    for position in ["PP=Protein N-term", "TA=Protein N-term"] {
        for name in ["Met-loss", "Met-loss+Acetyl"] {
            let (_, variable) = lists(&format!("NT={name};{position};MT=Variable")).unwrap();
            assert_eq!(
                variable,
                [format!("{name} (Protein N-term M)")],
                "{position}"
            );
        }
    }
    for (cell, listed) in [
        ("NT=Acetyl;PP=Protein N-term", "Acetyl (Protein N-term)"),
        ("NT=Ammonia-loss;PP=Any N-term", "Ammonia-loss (N-term)"),
        (
            "NT=Met-loss;TA=M;PP=Protein N-term",
            "Met-loss (Protein N-term M)",
        ),
    ] {
        let (_, variable) = lists(&format!("{cell};MT=Variable")).unwrap();
        assert_eq!(variable, [listed], "{cell}");
    }
}

#[test]
fn a_site_that_two_cells_list_is_searched_once() {
    let both = "NT=TMT6plex;AC=UNIMOD:737;TA=K,N-term;MT=Fixed";
    let n_term = "NT=TMT6plex;AC=UNIMOD:737;PP=Any N-term;MT=Fixed";
    let s = parse(&with_modification_cells([both, n_term]), Path::new(".")).unwrap();
    let listed = ["TMT6plex (K)", "TMT6plex (N-term)"].map(String::from);
    assert_eq!(s.fixed_mods, Some(listed.to_vec()));
}

#[test]
fn a_position_is_read_in_every_spelling_that_names_one_terminus() {
    for (position, site) in [
        ("N-terminus", "N-term"),
        ("Peptide N-term", "N-term"),
        ("Any N-terminus", "N-term"),
        ("C-terminus", "C-term"),
        ("Peptide C-terminus", "C-term"),
        ("Protein N-terminus", "Protein N-term"),
        ("protein n-terminal", "Protein N-term"),
        ("Protein C-terminus", "Protein C-term"),
    ] {
        let listed = lists(&format!("NT=Acetyl;AC=UNIMOD:1;MT=Variable;PP={position}"));
        assert_eq!(
            listed.map(|l| l.1),
            Ok(vec![format!("Acetyl ({site})")]),
            "{position}"
        );
    }
    for position in ["terminus", "N-term Q", "side chain"] {
        let e = lists(&format!("NT=Acetyl;AC=UNIMOD:1;MT=Variable;PP={position}")).unwrap_err();
        assert!(e.contains("unknown PP="), "{position}: {e}");
    }
}

/// What [`apply`] logs for the settings `s`, and the sources it records, with the flags `extra`.
fn applied(s: &SdrfSettings, extra: &[&str]) -> (Vec<String>, ParamSources) {
    use clap::{CommandFactory, FromArgMatches};
    let base = [
        "andes",
        "--spectrum",
        "x",
        "--database",
        "y",
        "--output-pin",
        "o",
    ];
    let m = crate::TopCli::command()
        .try_get_matches_from(base.iter().chain(extra))
        .unwrap();
    let mut args = crate::SearchArgs::from_arg_matches(&m).unwrap();
    let mut sources = crate::params::sources::from_command_line(&m);
    let lines = apply(s, &mut args, &m, &mut sources).unwrap();
    (lines, sources)
}

#[test]
fn a_dia_acquisition_without_the_dia_flag_is_a_warning() {
    let s = SdrfSettings {
        acquisition: Some(Acquisition::Dia),
        ..Default::default()
    };
    let warned = |lines: &[String]| {
        lines
            .iter()
            .any(|l| l.starts_with("WARN: ") && l.contains("--dia"))
    };
    assert!(warned(&applied(&s, &[]).0));
    assert!(!warned(&applied(&s, &["--dia"]).0));
    let dda = SdrfSettings {
        acquisition: Some(Acquisition::Dda),
        ..Default::default()
    };
    assert!(!warned(&applied(&dda, &[]).0));
}

#[test]
fn printing_a_config_stops_at_a_crosslinker_that_only_the_sdrf_gives() {
    let s = SdrfSettings {
        xl: vec!["NT=DSBU;AC=XLMOD:02120;TA=K,nterm".into()],
        ..Default::default()
    };
    let e = crate::params::render::effective_config(&applied(&s, &[]).1).unwrap_err();
    assert!(e.contains("`xl`") && e.contains("--xl"), "{e}");
    let (_, sources) = applied(&s, &["--xl", "DSS"]);
    let text = crate::params::render::effective_config(&sources).unwrap();
    assert!(text.contains("DSS"), "{text}");
}
