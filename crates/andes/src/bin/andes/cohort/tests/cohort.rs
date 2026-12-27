use super::*;

pub(super) const HEAD: &str = "source name\tcomment[data file]\tcomment[cleavage agent details]\t\
                    comment[modification parameters]\tcomment[precursor mass tolerance]\t\
                    comment[label]\tcomment[cross-linker]";

pub(super) fn sdrf(rows: &[(&str, &str, &str)]) -> String {
    let mut s = String::from(HEAD);
    for (file, tol, xl) in rows {
        s.push_str(&format!(
            "\ns\t{file}\tNT=Trypsin;AC=MS:1001251\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             {tol}\tlabel free sample\t{xl}"
        ));
    }
    s
}

pub(super) const DSSO: &str = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98";

pub(super) fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

#[cfg(unix)]
pub(super) fn write_program(dir: &Path, name: &str, script: &str) -> PathBuf {
    let p = dir.join(name);
    let written_by_a_child = std::process::Command::new("/bin/sh")
        .args(["-c", "printf %s \"$1\" > \"$0\" && chmod 755 \"$0\""])
        .args([p.as_os_str(), script.as_ref()])
        .status()
        .unwrap();
    assert!(written_by_a_child.success(), "cannot write {}", p.display());
    p
}

#[test]
#[cfg(unix)]
fn a_program_a_test_wrote_runs_while_other_tests_start_programs() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    std::thread::scope(|s| {
        for test in 0..16 {
            s.spawn(move || {
                for i in 0..25 {
                    let p = write_program(d, &format!("{test}-{i}"), "#!/bin/sh\nexit 0\n");
                    assert!(std::process::Command::new(p).status().unwrap().success());
                }
            });
        }
    });
}

pub(super) fn cfg(yaml: &str) -> RunConfig {
    RunConfig::from_yaml_str(yaml).unwrap()
}

#[test]
fn two_projects_share_a_group_and_get_distinct_run_names() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", DSSO), ("r2.raw", "10 ppm", DSSO)]),
    );
    std::fs::create_dir_all(d.join("b")).unwrap();
    write(d, "b/b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", DSSO)]));
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    write(d, "b/r1.raw", "spectra");
    let c = cfg("cohort:\n  name: t\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b/b.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    let names: Vec<&str> = p.runs.iter().map(|r| r.run.as_str()).collect();
    assert_eq!(names, ["A.r1", "A.r2", "B.r1"]);
    assert_eq!(p.groups.len(), 1);
    assert_eq!(p.groups[0].kind, Kind::Xl);
    assert_eq!(p.groups[0].stages, ["xl-fdr"]);
    assert_eq!(p.groups[0].projects, ["A", "B"]);
    assert_eq!(p.runs[0].stage_as, "A.r1.raw");
    assert!(p.warnings.is_empty(), "{:?}", p.warnings);
    let a = &p.runs[0].args;
    let value = |flag: &str| &a[a.iter().position(|x| x == flag).unwrap() + 1];
    crate::cli::parse_xl(value("--xl")).unwrap();
    crate::cli::parse_fixed_mods(value("--fixed-mods")).unwrap();
    assert_eq!(value("--variable-mods"), "", "no variable mods in the SDRF");
    crate::cli::parse_variable_mods(value("--variable-mods")).unwrap();
}

#[test]
fn disagreeing_rows_split_into_settings_groups() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", ""), ("r2.raw", "20 ppm", "")]),
    );
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.runs.len(), 2);
    let tol = |r: &PlannedRun| {
        let i = r.args.iter().position(|a| a == "--precursor-tol").unwrap();
        r.args[i + 1].clone()
    };
    assert_eq!(tol(&p.runs[0]), "10ppm");
    assert_eq!(tol(&p.runs[1]), "20ppm");
    assert_eq!(
        p.groups.len(),
        1,
        "precursor tolerance does not split the FDR group"
    );
    assert_eq!(p.groups[0].kind, Kind::Lfq);
    assert!(p.warnings.iter().any(|w| w.contains("2 settings groups")));
    assert!(sdrf::parse(&std::fs::read_to_string(d.join("a.sdrf.tsv")).unwrap(), d).is_err());
}

#[test]
fn every_problem_is_reported_at_once() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(
        d,
        "b.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", "NT=unknown reagent;AC=XLMOD:99999")]),
    );
    let c = cfg("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n    - {project: C, sdrf: missing.sdrf.tsv}\n  overrides:\n    - {project: Z, search: {enzyme: trypsin}}\n");
    let e = plan(&c, d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.starts_with("B:") && m.contains("cross-linker")),
        "{e:?}"
    );
    assert!(
        e.iter()
            .any(|m| m.starts_with("C:") && m.contains("cannot read")),
        "{e:?}"
    );
    assert!(e.iter().any(|m| m.contains("overrides: Z")), "{e:?}");
}

#[test]
fn duplicate_run_names_are_an_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    let c = cfg("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    assert!(e.iter().any(|m| m.contains("run name r1")), "{e:?}");
}

#[test]
fn override_replaces_the_sdrf_and_config_keys_win_over_the_sdrf() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "", DSSO)]));
    let c = cfg("search: {enzyme: lysc}\ncohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n  overrides:\n    - {project: A, search: {precursor_tol: 5ppm, xl: DSBU}}\n");
    let p = plan(&c, d).unwrap();
    let a = &p.runs[0].args;
    assert!(
        !a.contains(&"--enzyme".to_string()),
        "config enzyme applies: {a:?}"
    );
    let i = a.iter().position(|x| x == "--precursor-tol").unwrap();
    assert_eq!(a[i + 1], "5ppm");
    let i = a.iter().position(|x| x == "--xl").unwrap();
    assert_eq!(a[i + 1], "DSBU");
    assert_eq!(p.groups[0].name, "xl");
}

#[test]
fn projects_with_other_enzymes_and_linkers_share_the_kind_group() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", DSSO)]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r2.raw", "10 ppm", DSSO)]));
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n  overrides:\n    - {project: B, search: {enzyme: lysc, xl: DSBU}}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.groups.len(), 1);
    assert_eq!(p.groups[0].name, "xl");
    assert_eq!(p.groups[0].projects, ["A", "B"]);
    assert_ne!(
        p.runs[0].args, p.runs[1].args,
        "each run keeps its own search"
    );
}

#[test]
fn excluded_projects_are_not_planned() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r9.raw", "10 ppm", "")]));
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n  exclude: [B]\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.runs.len(), 1);
    assert_eq!(p.runs[0].project, "A");
}

#[test]
fn unreadable_data_files_are_a_warning() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.zip", "10 ppm", ""), ("r2.d.zip", "10 ppm", "")]),
    );
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let w = plan(&c, d).unwrap().warnings;
    assert!(
        w.iter()
            .any(|m| m.contains("1 of 2 data files") && m.contains("r1.zip")),
        "{w:?}"
    );
    assert!(readable(Path::new("x.mzML.gz")) && readable(Path::new("x.d")));
}

#[test]
fn data_files_are_found_under_data_dir_by_name() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", DSSO)]));
    write(
        d,
        "b.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", DSSO), ("r2.d.zip", "10 ppm", DSSO)]),
    );
    for sub in ["raw/A", "raw/B", "raw/other"] {
        std::fs::create_dir_all(d.join(sub)).unwrap();
    }
    write(d, "raw/A/r1.mzML", "spectra");
    write(d, "raw/B/r1.raw", "spectra");
    write(d, "raw/other/r1.raw", "spectra");
    write(d, "raw/B/r2.d.zip", "spectra");
    let yaml = "cohort:\n  name: t\n  data_dir: raw\n  output_dir: out\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n";
    let p = plan(&cfg(yaml), d).unwrap();
    let file = |run: &str| p.runs.iter().find(|r| r.run == run).unwrap();
    assert_eq!(file("A.r1").file, d.join("raw/A/r1.mzML"), "converted copy");
    assert_eq!(file("A.r1").stage_as, "A.r1.mzML");
    assert_eq!(
        file("B.r1").file,
        d.join("raw/B/r1.raw"),
        "project folder wins"
    );
    assert_eq!(file("B.r2").stage_as, "B.r2.d.zip");
    assert_eq!(p.output_dir, d.join("out"));
    assert_eq!(file("B.r2").dir, Path::new("runs/B.r2"));
    assert_eq!(
        p.groups[0].dir,
        Path::new("groups").join(&p.groups[0].name)
    );
    assert!(p.groups[0]
        .inputs
        .contains(&PathBuf::from("runs/A.r1/A.r1.xl.tsv")));

    std::fs::remove_file(d.join("raw/B/r1.raw")).unwrap();
    write(
        d,
        "b.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", DSSO), ("r9.raw", "10 ppm", DSSO)]),
    );
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.contains("B:") && m.contains("2 of 2 data files")),
        "{e:?}"
    );
}

#[test]
fn data_dir_lookup_takes_the_sdrf_name_and_rejects_ambiguous_or_broken_files() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", DSSO), ("r2.raw", "10 ppm", DSSO)]),
    );
    write(d, "r1.mzML", "spectra");
    std::fs::create_dir_all(d.join("raw/A")).unwrap();
    write(d, "raw/A/r1.raw", "spectra");
    write(d, "raw/A/r1.mzML", "spectra");
    write(d, "raw/A/r2.mzML", "spectra");
    #[cfg(unix)]
    std::os::unix::fs::symlink(d.join("nowhere.raw"), d.join("raw/A/r2.raw")).unwrap();
    let yaml = "cohort:\n  name: t\n  data_dir: raw\n  output_dir: out\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let p = plan(&cfg(yaml), d).unwrap();
    let file = |run: &str| p.runs.iter().find(|r| r.run == run).unwrap().file.clone();
    assert_eq!(
        file("A.r1"),
        d.join("raw/A/r1.raw"),
        "the SDRF's own name wins"
    );
    #[cfg(unix)]
    assert_eq!(
        file("A.r2"),
        d.join("raw/A/r2.mzML"),
        "a broken link is not a match"
    );
    write(d, "raw/A/r2.mgf", "spectra");
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.contains("r2.raw: 2 files") && m.contains("match")),
        "{e:?}"
    );
}

#[test]
fn a_bad_sdrf_tolerance_or_a_path_in_the_run_name_is_a_plan_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "-1 ppm", DSSO)]));
    write(d, "r1.raw", "spectra");
    let yaml = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter().any(|m| m.contains("precursor tolerance `-1ppm`")),
        "{e:?}"
    );
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", DSSO)]));
    let yaml = "cohort:\n  sdrfs:\n    - {project: lab/A, sdrf: a.sdrf.tsv}\n";
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter().any(|m| m.contains("is not a single file name")),
        "{e:?}"
    );
    assert!(valid_run_name("A.r1") && !valid_run_name("..") && !valid_run_name("a/b"));
}

#[test]
fn a_run_name_that_would_move_its_marker_is_refused() {
    for name in ["A.10:30", "a:..:b", "A.r\t1", "A.r\n1"] {
        assert!(!valid_run_name(name), "{name:?}");
    }
    assert!(valid_run_name("A.run 1 (2)#x"));
}

#[test]
fn two_projects_with_the_same_file_name_get_their_own_file_and_run() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    let yaml = "cohort:\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n";
    std::fs::create_dir_all(d.join("raw")).unwrap();
    write(d, "raw/r1.raw", "spectra");
    let flat = t.path().join("raw/A");
    std::fs::create_dir_all(&flat).unwrap();
    std::fs::create_dir_all(d.join("raw/B")).unwrap();
    write(d, "raw/A/r1.raw", "spectra");
    write(d, "raw/B/r1.raw", "spectra");
    let p = plan(&cfg(yaml), d).unwrap();
    let a = p.runs.iter().find(|r| r.project == "A").unwrap();
    let b = p.runs.iter().find(|r| r.project == "B").unwrap();
    assert_eq!((a.run.as_str(), b.run.as_str()), ("A.r1", "B.r1"));
    assert_eq!(a.file, d.join("raw/A/r1.raw"));
    assert_eq!(b.file, d.join("raw/B/r1.raw"));
    assert_ne!(a.stage_as, b.stage_as);

    std::fs::remove_dir_all(d.join("raw/A")).unwrap();
    std::fs::remove_dir_all(d.join("raw/B")).unwrap();
    std::fs::create_dir_all(d.join("raw/x")).unwrap();
    write(d, "raw/x/r1.raw", "spectra");
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(e.iter().any(|m| m.contains("2 files under")), "{e:?}");
}

#[test]
fn one_spectrum_file_given_to_two_projects_is_an_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.contains("spectrum file of both A.r1 and B.r1")),
        "{e:?}"
    );
}

#[test]
fn a_project_without_a_folder_does_not_take_another_projects_file() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    std::fs::create_dir_all(d.join("raw/B")).unwrap();
    write(d, "raw/B/r1.raw", "spectra");
    let yaml = "cohort:\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n";
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.starts_with("A:") && m.contains("1 of 1 data files")),
        "{e:?}"
    );
    write(d, "raw/r1.raw", "spectra");
    let p = plan(&cfg(yaml), d).unwrap();
    let file = |run: &str| p.runs.iter().find(|r| r.run == run).unwrap().file.clone();
    assert_eq!(file("A.r1"), d.join("raw/r1.raw"));
    assert_eq!(file("B.r1"), d.join("raw/B/r1.raw"));
}

#[test]
fn the_config_quant_section_sets_the_kind_of_data() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let sdrfs = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let p = plan(&cfg(sdrfs), d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Lfq, "the SDRF says label free");
    assert!(p.runs[0].args.contains(&"--lfq".to_string()));

    let p = plan(&cfg(&format!("quant: {{tmt: tmt10}}\n{sdrfs}")), d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Tmt);
    assert_eq!(p.groups[0].stages, ["rescore", "tmt-finalize"]);
    assert!(
        !p.runs[0].args.iter().any(|a| a == "--lfq" || a == "--tmt"),
        "the runner's --config applies the config: {:?}",
        p.runs[0].args
    );
    assert!(
        p.warnings.iter().any(|w| w.contains("makes its runs tmt")),
        "{:?}",
        p.warnings
    );

    let p = plan(&cfg(&format!("quant: {{lfq: true}}\n{sdrfs}")), d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Lfq);
    assert!(
        p.warnings.is_empty(),
        "config and SDRF agree: {:?}",
        p.warnings
    );
    let p = plan(&cfg(&format!("quant: {{lfq: false}}\n{sdrfs}")), d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Dda);
}

#[cfg(unix)]
#[test]
fn linked_folders_are_followed_once_and_keep_their_project() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    std::fs::create_dir_all(d.join("store/b")).unwrap();
    std::fs::create_dir_all(d.join("raw/A")).unwrap();
    write(d, "raw/A/r1.raw", "spectra");
    write(d, "store/b/r1.raw", "spectra");
    std::os::unix::fs::symlink(d.join("store/b"), d.join("raw/B")).unwrap();
    std::os::unix::fs::symlink(d.join("store/b"), d.join("raw/A/alias")).unwrap();
    std::os::unix::fs::symlink(d.join("raw"), d.join("raw/loop")).unwrap();
    let yaml = "cohort:\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n";
    let p = plan(&cfg(yaml), d).unwrap();
    let file = |run: &str| p.runs.iter().find(|r| r.run == run).unwrap().file.clone();
    assert_eq!(file("A.r1"), d.join("raw/A/r1.raw"));
    assert_eq!(file("B.r1"), d.join("store/b/r1.raw"));
    let index = index_files(&d.join("raw")).unwrap();
    assert_eq!(index["r1.raw"].len(), 2, "{:?}", index["r1.raw"]);
}

#[test]
fn an_empty_data_file_is_an_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", ""), ("r2.raw", "10 ppm", "")]),
    );
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.contains("1 of 2 data files") && m.contains("empty")),
        "{e:?}"
    );
}

#[test]
fn defaults_come_from_the_flags() {
    assert_eq!(
        crate::cli::default_value::<crate::cli::DatabaseArgs>("enzyme"),
        "trypsin"
    );
    assert!(!crate::cli::default_value::<crate::cli::SearchArgs>("precursor_tol").is_empty());
}

#[test]
fn file_names_split_at_the_format_suffix() {
    assert_eq!(split_name("x.d.zip"), ("x", ".d.zip"));
    assert_eq!(split_name("x.d.gz"), ("x", ".d.gz"));
    assert_eq!(split_name("run.1.RAW"), ("run.1", ".RAW"));
    assert_eq!(split_name("a.mzML.gz"), ("a", ".mzML.gz"));
    assert_eq!(split_name("noext"), ("noext", ""));
}

/// The value after `flag` in a run's arguments.
pub(super) fn flag<'a>(r: &'a PlannedRun, flag: &str) -> Option<&'a str> {
    let i = r.args.iter().position(|a| a == flag)?;
    r.args.get(i + 1).map(String::as_str)
}

/// An SDRF with a `comment[proteomics data acquisition method]` column: one row per
/// (data file, acquisition method).
fn sdrf_acquired(rows: &[(&str, &str)]) -> String {
    let mut s = format!("{HEAD}\tcomment[proteomics data acquisition method]");
    for (file, method) in rows {
        s.push_str(&format!(
            "\ns\t{file}\tNT=Trypsin;AC=MS:1001251\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             10 ppm\tlabel free sample\t\t{method}"
        ));
    }
    s
}

/// The errors of planning project A from `text`, its spectrum files written beside it.
fn plan_errors(d: &Path, text: &str, files: &[&str]) -> Vec<String> {
    write(d, "a.sdrf.tsv", text);
    for f in files {
        write(d, f, "spectra");
    }
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    plan(&c, d).unwrap_err().errors
}

fn dia_errors(e: &[String]) -> Vec<&String> {
    e.iter()
        .filter(|m| m.starts_with("A:") && m.contains("DIA") && m.contains("quantmsdiann"))
        .collect()
}

#[test]
fn dia_sdrf_is_a_planning_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let text = sdrf_acquired(&[(
        "r1.raw",
        "NT=Data-independent acquisition;AC=PRIDE:0000450",
    )]);
    let e = plan_errors(d, &text, &["r1.raw"]);
    let dia = dia_errors(&e);
    assert_eq!(dia.len(), 1, "{e:?}");
    assert!(dia[0].contains("a.sdrf.tsv is DIA"), "{e:?}");
}

#[test]
fn dia_pasef_and_swath_sdrfs_are_a_planning_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    for method in ["NT=diaPASEF;AC=PRIDE:0000650", "NT=SWATH MS;AC=PRIDE:0000447", "SWATH-MS"] {
        let e = plan_errors(d, &sdrf_acquired(&[("r1.raw", method)]), &["r1.raw"]);
        assert_eq!(dia_errors(&e).len(), 1, "{method}: {e:?}");
    }
}

#[test]
fn a_mixed_sdrf_is_one_error_for_its_dia_rows() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let text = sdrf_acquired(&[
        ("r1.raw", "NT=Data-dependent acquisition;AC=PRIDE:0000627"),
        ("r2.raw", "NT=diaPASEF;AC=PRIDE:0000650"),
        ("r3.raw", "NT=diaPASEF;AC=PRIDE:0000650"),
    ]);
    let e = plan_errors(d, &text, &["r1.raw", "r2.raw", "r3.raw"]);
    let dia = dia_errors(&e);
    assert_eq!(dia.len(), 1, "{e:?}");
    assert!(dia[0].contains("a.sdrf.tsv has 2 DIA rows"), "{e:?}");
}

#[test]
fn lfq_runs_get_quant_dir() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let rows = [("r1.raw", "10 ppm", ""), ("r2.raw", "10 ppm", "")];
    write(d, "a.sdrf.tsv", &sdrf(&rows));
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Lfq);
    for r in &p.runs {
        assert_eq!(
            flag(r, "--quant-dir").map(Path::new),
            Some(Path::new("groups/lfq/quant")),
            "{r:?}"
        );
    }
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&rows).replace("label free sample", "TMT126"),
    );
    let p = plan(&c, d).unwrap();
    assert_eq!(p.groups[0].kind, Kind::Tmt);
    for r in &p.runs {
        assert!(!r.args.iter().any(|a| a == "--quant-dir"), "{r:?}");
    }
}

fn labelled_sdrf(labels: [&str; 2], linker: &str) -> String {
    let mut s = String::from(HEAD);
    for (file, tolerance) in [("r1.raw", "10 ppm"), ("r2.raw", "20 ppm")] {
        for label in labels {
            s.push_str(&format!(
                "\ns\t{file}\tNT=Trypsin;AC=MS:1001251\t\
                 NT=Label:13C(6);TA=K,R;MT=Variable;PP=Anywhere\t{tolerance}\t{label}\t{linker}"
            ));
        }
    }
    s
}

#[test]
fn a_project_with_label_channels_is_a_planning_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let planned = |text: &str, quant: &str| {
        write(d, "a.sdrf.tsv", text);
        let sdrfs = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
        plan(&cfg(&format!("{quant}{sdrfs}")), d)
    };
    let silac = labelled_sdrf(["SILAC light", "SILAC heavy"], "");
    let dimethyl = labelled_sdrf(["DIMETHYL0", "DIMETHYL4"], "");
    let label_free = sdrf(&[("r1.raw", "10 ppm", "")]);
    for (text, quant) in [
        (&silac, ""),
        (&dimethyl, ""),
        (&label_free, "quant: {label: \"[][Lys8,Arg10]\"}\n"),
    ] {
        let e = planned(text, quant).unwrap_err().errors;
        assert_eq!(e.len(), 1, "one error for a project of two parts: {e:?}");
        assert!(
            e[0].starts_with("A:") && e[0].contains("label ratios") && e[0].contains("exclude A"),
            "{e:?}"
        );
    }
    let lfq = planned(&silac, "quant: {lfq: true}\n").unwrap();
    assert_eq!(lfq.groups[0].kind, Kind::Lfq, "the config asks for it");
    let xl = planned(&labelled_sdrf(["SILAC light", "SILAC heavy"], DSSO), "").unwrap();
    assert_eq!(
        xl.groups[0].kind,
        Kind::Xl,
        "its tables are not label ratios"
    );
}

#[test]
fn dia_config_is_a_planning_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", ""), ("r2.raw", "20 ppm", "")]),
    );
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let c = cfg("search: {dia: true}\ncohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    assert_eq!(dia_errors(&e).len(), 1, "one error for a project of two parts: {e:?}");
}

#[test]
fn searches_share_index_cache() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", ""), ("r2.raw", "10 ppm", DSSO)]),
    );
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let sdrfs = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let p = plan(&cfg(sdrfs), d).unwrap();
    assert_eq!(p.runs.len(), 2);
    for r in &p.runs {
        assert_eq!(flag(r, "--index-cache-dir"), Some("index"), "{r:?}");
    }
    let shared = d.join("shared/cache");
    let yaml = format!("{sdrfs}  index_cache_dir: {}\n", shared.display());
    let p = plan(&cfg(&yaml), d).unwrap();
    for r in &p.runs {
        assert_eq!(
            flag(r, "--index-cache-dir"),
            Some(shared.to_str().unwrap()),
            "{r:?}"
        );
    }
}

#[test]
fn predict_default_rt_ms2() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let sdrfs = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let p = plan(&cfg(sdrfs), d).unwrap();
    assert_eq!(flag(&p.runs[0], "--predict"), Some("rt,ms2"));
    let p = plan(&cfg(&format!("rescoring: {{predict: [rt]}}\n{sdrfs}")), d).unwrap();
    assert!(
        !p.runs[0].args.iter().any(|a| a == "--predict"),
        "the runner's --config applies the config: {:?}",
        p.runs[0].args
    );
}

#[test]
fn paths_are_relative() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let c = cfg("cohort:\n  name: t\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.output_dir, d.join("t"));
    assert_eq!(p.runs[0].dir, Path::new("runs/A.r1"));
    assert_eq!(p.groups[0].dir, Path::new("groups/lfq"));
    assert_eq!(p.groups[0].inputs, [Path::new("runs/A.r1/A.r1.pin")]);
}

#[test]
fn data_file_found_twice() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    for sub in ["raw/x", "raw/y"] {
        std::fs::create_dir_all(d.join(sub)).unwrap();
        write(d, &format!("{sub}/r1.raw"), "spectra");
    }
    let yaml = "cohort:\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    let x = d.join("raw/x/r1.raw").display().to_string();
    let y = d.join("raw/y/r1.raw").display().to_string();
    assert!(
        e.iter()
            .any(|m| m.contains("r1.raw:") && m.contains(&x) && m.contains(&y)),
        "{e:?}"
    );
}

#[test]
fn data_file_missing() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&[("r1.raw", "10 ppm", ""), ("r2.raw", "10 ppm", "")]),
    );
    std::fs::create_dir_all(d.join("raw")).unwrap();
    write(d, "raw/r1.raw", "spectra");
    let yaml = "cohort:\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let e = plan(&cfg(yaml), d).unwrap_err().errors;
    assert!(
        e.iter()
            .any(|m| m.starts_with("A:") && m.contains("r2.raw: not found")),
        "{e:?}"
    );
}

#[test]
fn run_name_template_is_checked() {
    assert!(check_template("{project}.{stem}").is_ok());
    assert!(check_template("{project}").is_err());
    assert!(check_template("{stem}.{lab}").is_err());
    assert!(check_template("{project}/{stem}").is_err());
}

#[test]
fn a_relative_base_gives_a_plan_with_absolute_paths() {
    let t = tempfile::Builder::new()
        .prefix("plan-base")
        .tempdir_in(".")
        .unwrap();
    let base = Path::new(".").join(t.path().file_name().unwrap());
    assert!(base.is_relative());
    write(&base, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    std::fs::create_dir_all(base.join("raw")).unwrap();
    write(&base, "raw/r1.raw", "spectra");
    let yaml =
        "cohort:\n  name: t\n  data_dir: raw\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let p = plan(&cfg(yaml), &base).unwrap_or_else(|e| panic!("{:?}", e.errors));
    let next_to = plan(
        &cfg("cohort:\n  name: t\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n"),
        &base,
    );
    assert!(p.output_dir.is_absolute(), "{}", p.output_dir.display());
    let next_to = next_to.unwrap_or_else(|e| panic!("{:?}", e.errors));
    for r in p.runs.iter().chain(next_to.runs.iter()) {
        assert!(r.sdrf.is_absolute(), "{}", r.sdrf.display());
        assert!(r.file.is_absolute(), "{}", r.file.display());
    }
}

#[test]
fn modifications_set_only_in_the_config_are_recorded_in_the_plan() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let c = cfg("search:\n  fixed_mods: [\"TMTpro (K)\", {name: TMTpro, sites: N-term}]\n  variable_mods: [\"Oxidation (M)\", \"Phospho (STY)\"]\ncohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    let r = &p.runs[0];
    assert_eq!(r.mods.fixed, ["TMTpro (K)", "TMTpro (N-term)"]);
    assert_eq!(r.mods.variable, ["Oxidation (M)", "Phospho (STY)"]);
    assert_eq!(flag(r, "--fixed-mods"), None, "the config applies: {r:?}");
    assert_eq!(
        flag(r, "--variable-mods"),
        None,
        "the config applies: {r:?}"
    );
    let json = serde_json::to_value(&p).unwrap();
    assert_eq!(
        json["runs"][0]["mods"]["variable"],
        serde_json::json!(["Oxidation (M)", "Phospho (STY)"])
    );
}

#[test]
fn modification_lists_split_at_commas_with_or_without_a_space() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("r2.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    write(d, "r2.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n  overrides:\n    - {project: A, search: {variable_mods: \"Phospho (STY),Oxidation (M)\"}}\n    - {project: B, search: {variable_mods: \"Oxidation (M)\"}}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(p.runs[0].mods.variable, ["Phospho (STY)", "Oxidation (M)"]);
    assert_eq!(p.runs[1].mods.variable, ["Oxidation (M)"]);
    assert_eq!(p.runs[0].mods.fixed.len(), 1, "{:?}", p.runs[0].mods);
    assert!(p.runs[0].mods.fixed[0].starts_with("Carbamidomethyl"));
    assert_eq!(
        flag(&p.runs[0], "--variable-mods"),
        Some("Phospho (STY), Oxidation (M)")
    );
    let finalize = p.units.iter().find(|u| u.id == "lfq-finalize:lfq").unwrap();
    let i = finalize
        .args
        .iter()
        .position(|a| a == "--variable-mods")
        .unwrap();
    assert_eq!(finalize.args[i + 1], "Oxidation (M), Phospho (STY)");
}

#[test]
fn a_run_without_modifications_anywhere_records_the_search_defaults() {
    assert_eq!(
        effective_mods(&None, None, crate::models::DEFAULT_VARIABLE_MODS),
        ["Oxidation (M)", "Acetyl (Protein N-term)"]
    );
    assert_eq!(
        effective_mods(&Some(Vec::new()), None, "Oxidation (M)"),
        Vec::<String>::new(),
        "an empty list is no modification, not the default"
    );
    assert_eq!(mod_items("none"), Vec::<String>::new());
    assert_eq!(mod_items(" A (K) ,B (STY)"), ["A (K)", "B (STY)"]);
}

/// A plan of TMT projects, each `(project, search override, spectrum files)` (the override
/// as YAML inside `search: {..}`, e.g. `variable_mods: "Phospho (STY)"`), with `extra`
/// appended to the cohort section; the folder lives as long as the returned guard.
pub(super) fn tmt_projects(
    projects: &[(&str, &str, &[&str])],
    extra: &str,
) -> (tempfile::TempDir, Result<Plan, Problems>) {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let mut yaml = String::from("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n");
    let mut overrides = String::from("  overrides:\n");
    for (p, search, files) in projects {
        let rows: Vec<(&str, &str, &str)> = files.iter().map(|f| (*f, "10 ppm", "")).collect();
        let name = format!("{p}.sdrf.tsv");
        write(d, &name, &sdrf(&rows).replace("label free sample", "TMT126"));
        for f in *files {
            write(d, f, "spectra");
        }
        yaml.push_str(&format!("    - {{project: {p}, sdrf: {name}}}\n"));
        overrides.push_str(&format!(
            "    - {{project: {p}, search: {{{search}}}}}\n"
        ));
    }
    yaml.push_str(&overrides);
    yaml.push_str(extra);
    let p = plan(&cfg(&yaml), d);
    (t, p)
}

#[test]
fn dataset_fdr_is_planned_with_its_candidate_pool() {
    let (_t, p) = tmt_projects(
        &[("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"]), ("P", r#"variable_mods: "Phospho (STY)""#, &["p1.raw"])],
        "  fdr: dataset\n  candidate_fdr: 0.04\n",
    );
    let p = p.unwrap();
    assert_eq!(p.fdr, FdrMode::Dataset);
    assert_eq!(p.candidate_fdr, 0.04);
    assert_eq!(p.groups[0].stages, ["rescore", "cohort-fdr", "tmt-finalize"]);
}

#[test]
fn pooled_is_the_default_and_unchanged() {
    let (_t, p) = tmt_projects(
        &[("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"]), ("P", r#"variable_mods: "Phospho (STY)""#, &["p1.raw"])],
        "",
    );
    let p = p.unwrap();
    assert_eq!(p.fdr, FdrMode::Pooled);
    assert_eq!(p.candidate_fdr, 0.05);
    assert_eq!(p.groups[0].stages, ["rescore", "tmt-finalize"]);
}

#[test]
fn dataset_fdr_needs_a_global_project_and_tmt_groups() {
    let (_t, p) = tmt_projects(&[("P", r#"variable_mods: "Phospho (STY)""#, &["p1.raw"])], "  fdr: dataset\n");
    let e = p.unwrap_err();
    assert!(
        e.errors
            .iter()
            .any(|m| m.contains("needs at least one proteome (global) project") && m.contains("tmt")),
        "{:?}",
        e.errors
    );
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    write(d, "r1.raw", "spectra");
    let c = cfg("cohort:\n  fdr: dataset\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err();
    assert!(
        e.errors.iter().any(|m| m.contains("group lfq") && m.contains("fdr: dataset")),
        "{:?}",
        e.errors
    );
}

#[test]
fn candidate_fdr_out_of_range_is_refused() {
    for v in ["0", "1.5", "-0.1"] {
        let (_t, p) = tmt_projects(
            &[("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"])],
            &format!("  fdr: dataset\n  candidate_fdr: {v}\n"),
        );
        let e = p.unwrap_err();
        assert!(
            e.errors.iter().any(|m| m.contains("cohort.candidate_fdr")),
            "{v}: {:?}",
            e.errors
        );
    }
}

#[test]
fn a_psm_fdr_above_the_candidate_pool_is_an_error_of_dataset_fdr() {
    let planned = |extra: &str| {
        tmt_projects(
            &[("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"])],
            extra,
        )
        .1
    };
    let above = "  candidate_fdr: 0.02\nrescoring: {psm_fdr: 0.05}\n";
    let e = planned(&format!("  fdr: dataset\n{above}"))
        .unwrap_err()
        .errors;
    assert!(
        e.len() == 1
            && e[0].contains("rescoring.psm_fdr 0.05")
            && e[0].contains("cohort.candidate_fdr 0.02"),
        "{e:?}"
    );
    for allowed in [above, "  fdr: dataset\nrescoring: {psm_fdr: 0.05}\n"] {
        assert!(planned(allowed).is_ok(), "{allowed}");
    }
}

#[test]
fn a_dalton_lfq_tolerance_is_an_error_of_a_cohort_that_transfers_quantities() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("r1.raw", "10 ppm", "")]));
    let planned = |quant: &str| {
        plan(
            &cfg(&format!(
                "quant: {{{quant}}}\ncohort:\n  sdrfs:\n    - {{project: A, sdrf: a.sdrf.tsv}}\n"
            )),
            d,
        )
    };
    let e = planned("lfq_tol: 0.02da").unwrap_err().errors;
    assert!(
        e.len() == 1 && e[0].contains("quant.lfq_tol") && e[0].contains("ppm"),
        "{e:?}"
    );
    for quant in ["lfq_tol: 8ppm", "lfq: false, lfq_tol: 0.02da"] {
        assert!(planned(quant).is_ok(), "{quant}");
    }
}

#[test]
fn a_tmt_run_without_a_fixed_list_records_the_tag_the_search_adds() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "r1.raw", "spectra");
    let no_modifications = sdrf(&[("r1.raw", "10 ppm", "")])
        .replace("label free sample", "TMT126")
        .replace("\tcomment[modification parameters]", "")
        .replace("\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed", "");
    write(d, "a.sdrf.tsv", &no_modifications);
    let fixed = |config: &str| {
        let sdrfs = "cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
        let p = plan(&cfg(&format!("{config}{sdrfs}")), d).unwrap();
        assert_eq!(flag(&p.runs[0], "--fixed-mods"), None, "the search adds it");
        p.runs[0].mods.fixed.clone()
    };
    let with_tag = |tag: &str| {
        [
            "Carbamidomethyl (C)".to_string(),
            format!("{tag} (K)"),
            format!("{tag} (N-term)"),
        ]
    };
    assert_eq!(fixed(""), with_tag("TMT6plex"));
    assert_eq!(fixed("quant: {tmt: tmt16}\n"), with_tag("TMTpro"));
    assert_eq!(
        fixed("search: {fixed_mods: [\"Carbamidomethyl (C)\"]}\n"),
        ["Carbamidomethyl (C)"],
        "the search adds no tag to a list"
    );
}

#[test]
fn a_chemistry_stage_is_an_error_of_dataset_fdr() {
    let planned = |extra: &str| {
        tmt_projects(
            &[("G", r#"variable_mods: "Oxidation (M)""#, &["g1.raw"])],
            extra,
        )
        .1
    };
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let file = write(d, "s.yaml", "strategy: {stages: [main, chemistry]}\n");
    let written = "strategy: {stages: [main, chemistry]}\n".to_string();
    for strategy in [written.clone(), format!("strategy: {}\n", file.display())] {
        let e = planned(&format!("  fdr: dataset\n{strategy}"))
            .unwrap_err()
            .errors;
        assert!(
            e.len() == 1 && e[0].contains("chemistry") && e[0].contains("cohort.fdr: dataset"),
            "{e:?}"
        );
    }
    for allowed in [&written, "  fdr: dataset\nstrategy: advanced\n"] {
        assert!(planned(allowed).is_ok(), "{allowed}");
    }
}

#[test]
fn a_config_mass_that_is_not_the_names_is_an_error_of_dataset_fdr() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let tmt = sdrf(&[("r1.raw", "10 ppm", "")]).replace("label free sample", "TMT126");
    write(d, "a.sdrf.tsv", &tmt);
    write(d, "r1.raw", "spectra");
    let planned = |fdr: &str, mass: &str| {
        plan(
            &cfg(&format!(
                "search:\n  variable_mods:\n    - {{name: Deamidated, mass: {mass}, sites: NQ}}\n\
                 cohort:\n  fdr: {fdr}\n  sdrfs:\n    - {{project: A, sdrf: a.sdrf.tsv}}\n"
            )),
            d,
        )
        .map_err(|e| e.errors)
    };
    for (fdr, mass) in [("dataset", "0.984"), ("pooled", "0.98")] {
        assert!(planned(fdr, mass).is_ok(), "{fdr} {mass}");
    }
    let e = planned("dataset", "0.98").unwrap_err();
    assert!(e.len() == 1 && e[0].contains("+0.98 (NQ)"), "{e:?}");
}

#[test]
fn a_strategy_file_is_read_from_the_folder_of_the_config() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let tmt = sdrf(&[("r1.raw", "10 ppm", "")]).replace("label free sample", "TMT126");
    write(d, "a.sdrf.tsv", &tmt);
    write(d, "r1.raw", "spectra");
    write(d, "s.yaml", "strategy: {stages: [main, chemistry]}\n");
    let planned = |strategy: &str| {
        plan(
            &cfg(&format!(
                "strategy: {strategy}\ncohort:\n  fdr: dataset\n  sdrfs:\n    \
                 - {{project: A, sdrf: a.sdrf.tsv}}\n"
            )),
            d,
        )
        .unwrap_err()
        .errors
    };
    let e = planned("s.yaml");
    assert!(e.len() == 1 && e[0].contains("chemistry"), "{e:?}");
    let e = planned("missing.yaml");
    assert!(e.len() == 1 && e[0].contains("missing.yaml"), "{e:?}");
}
