use super::*;
use crate::cohort::command::absolute_root;
use crate::cohort::tests::{cfg, sdrf, write, HEAD};
use crate::cohort::{plan, Kind};

use clap::Parser;

/// A cohort in `d` from the SDRFs `sdrfs` (project, file name, text), with a database and
/// the config written to `d/c.yaml`, which the plan records.
fn planned(d: &Path, extra: &str, sdrfs: &[(&str, &str, String)], raws: &[&str]) -> Plan {
    std::fs::create_dir_all(d).unwrap();
    write(d, "db.fasta", ">P1\nPEPTIDEK\n");
    for f in raws {
        write(d, f, "spectra");
    }
    let mut yaml = format!("io: {{database: db.fasta}}\n{extra}cohort:\n  sdrfs:\n");
    for (project, name, text) in sdrfs {
        write(d, name, text);
        yaml.push_str(&format!("    - {{project: {project}, sdrf: {name}}}\n"));
    }
    let config = write(d, "c.yaml", &yaml);
    let mut p = plan(&cfg(&yaml), d).unwrap_or_else(|e| panic!("{:?}", e.errors));
    p.config = config;
    p
}

/// An HLA-like label-free project: nonspecific cleavage, carbamidomethyl C fixed and
/// oxidation of M variable, two runs.
fn hla(d: &Path) -> Plan {
    let mods = "comment[modification parameters]";
    let mut s = HEAD.replace(mods, &format!("{mods}\t{mods}"));
    for f in ["h1.raw", "h2.raw"] {
        s.push_str(&format!(
            "\ns\t{f}\tNT=unspecific cleavage;AC=MS:1001956\t\
             NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             NT=Oxidation;AC=UNIMOD:35;TA=M;MT=Variable\t10 ppm\tlabel free sample\t"
        ));
    }
    planned(d, "", &[("HLA", "hla.sdrf.tsv", s)], &["h1.raw", "h2.raw"])
}

/// A label-free-off (DDA) project of the runs `files`.
fn dda(d: &Path, files: &[&str]) -> Plan {
    let rows: Vec<(&str, &str, &str)> = files.iter().map(|f| (*f, "10 ppm", "")).collect();
    planned(
        d,
        "quant: {lfq: false}\n",
        &[("A", "a.sdrf.tsv", sdrf(&rows))],
        files,
    )
}

fn unit<'a>(p: &'a Plan, id: &str) -> &'a Unit {
    p.units
        .iter()
        .find(|u| u.id == id)
        .unwrap_or_else(|| panic!("no unit {id}"))
}

fn text(line: &[OsString]) -> Vec<String> {
    line.iter()
        .map(|a| a.to_string_lossy().into_owned())
        .collect()
}

fn value<'a>(line: &'a [String], flag: &str) -> Option<&'a str> {
    let i = line.iter().position(|a| a == flag)?;
    line.get(i + 1).map(String::as_str)
}

fn args_of(p: &Plan, id: &str, root: &Path) -> Vec<Vec<String>> {
    let cfg = RunConfig::load(&p.config).unwrap();
    stage_args(p, &root.join("plan.json"), unit(p, id), root, &cfg)
        .unwrap_or_else(|e| panic!("{id}: {e}"))
        .iter()
        .map(|l| text(l))
        .collect()
}

#[test]
fn lfq_finalize_carries_enzyme_and_mods() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = hla(d);
    let lines = args_of(&p, "lfq-finalize:lfq", d);
    assert_eq!(lines.len(), 1, "{lines:?}");
    let l = &lines[0];
    assert_eq!(&l[..2], ["quant", "finalize"]);
    assert_eq!(value(l, "--enzyme"), Some("nonspecific"), "{l:?}");
    assert_eq!(value(l, "--variable-mods"), Some("Oxidation (M)"), "{l:?}");
    assert_eq!(
        value(l, "--fixed-mods"),
        Some("Carbamidomethyl (C)"),
        "{l:?}"
    );
    let db = d.join("db.fasta").display().to_string();
    assert_eq!(value(l, "--database"), Some(db.as_str()), "{l:?}");
    let quant = d.join("groups/lfq/quant").display().to_string();
    assert_eq!(value(l, "--quant-dir"), Some(quant.as_str()), "{l:?}");
    let config = d.join("c.yaml").display().to_string();
    assert_eq!(value(l, "--config"), Some(config.as_str()), "{l:?}");
}

#[test]
fn every_command_line_parses() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let mut plans = vec![hla(&d.join("hla"))];
    let tmt = sdrf(&[("t1.raw", "10 ppm", ""), ("t2.raw", "10 ppm", "")])
        .replace("label free sample", "TMT126");
    plans.push(planned(
        &d.join("tmt"),
        "",
        &[("T", "t.sdrf.tsv", tmt)],
        &["t1.raw", "t2.raw"],
    ));
    plans.push(dda(&d.join("dda"), &["a.raw"]));
    let dsso = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98";
    plans.push(planned(
        &d.join("xl"),
        "",
        &[("X", "x.sdrf.tsv", sdrf(&[("x1.raw", "10 ppm", dsso)]))],
        &["x1.raw"],
    ));
    let mut kinds = std::collections::BTreeSet::new();
    for p in &plans {
        for u in p.units.iter().filter(|u| u.kind != UnitKind::Search) {
            kinds.insert(u.kind.name());
            for l in args_of(p, &u.id, d) {
                let argv = std::iter::once("andes".to_string()).chain(l.iter().cloned());
                let top = crate::TopCli::try_parse_from(argv)
                    .unwrap_or_else(|e| panic!("{}: {l:?}: {e}", u.id));
                assert!(top.command.is_some(), "{}: {l:?}", u.id);
            }
        }
    }
    assert_eq!(kinds.len(), 7, "every group unit kind: {kinds:?}");
}

#[test]
fn tmt_finalize_reads_the_merged_sdrf_and_the_linked_tables() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let tmt = sdrf(&[("t1.raw", "10 ppm", "")]).replace("label free sample", "TMT126");
    let p = planned(d, "", &[("T", "t.sdrf.tsv", tmt)], &["t1.raw"]);
    let lines = args_of(&p, "tmt-finalize:tmt", d);
    let l = &lines[0];
    let g = d.join("groups/tmt");
    let at = |f: &str| g.join(f).display().to_string();
    assert_eq!(value(l, "--sdrf"), Some(at("tmt.sdrf.tsv").as_str()));
    assert_eq!(value(l, "--quant-dir"), Some(at("tmt_tables").as_str()));
    assert_eq!(value(l, "--psms"), Some(at("tmt.target.psms.txt").as_str()));
    assert_eq!(value(l, "--output-parquet"), Some(at("qpx").as_str()));
    let enzyme = crate::cohort::tests::flag(&p.runs[0], "--enzyme");
    assert!(enzyme.is_some(), "{:?}", p.runs[0]);
    assert_eq!(value(l, "--enzyme"), enzyme, "{l:?}");
}

#[test]
fn rescore_cap_is_three_quarters_of_the_unit_memory() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dda(d, &["a.raw"]);
    let cap = |p: &Plan, gb: u32| {
        let mut u = unit(p, "rescore:dda").clone();
        u.size.memory_gb = gb;
        let cfg = RunConfig::load(&p.config).unwrap();
        let lines = stage_args(p, &d.join("plan.json"), &u, d, &cfg).unwrap();
        value(&text(&lines[0]), "--rescore-memory-gb")
            .unwrap()
            .to_string()
    };
    assert_eq!(cap(&p, 158), "118");
    assert_eq!(cap(&p, 316), "237");
    assert_eq!(cap(&p, 1), "1");
}

#[test]
fn rescore_of_one_run_reads_its_pin_and_of_several_the_pooled_copy() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let one = dda(&d.join("one"), &["a.raw"]);
    let l = &args_of(&one, "rescore:dda", d)[0];
    assert_eq!(l[0], "rescore");
    assert_eq!(
        l.last().unwrap(),
        &d.join("runs/A.a/A.a.pin").display().to_string()
    );
    assert_eq!(
        value(l, "--rescore-memory-gb"),
        Some("24"),
        "three quarters of 32 GB"
    );
    assert_eq!(value(l, "--num-threads"), Some("32"));
    assert!(l.contains(&"-Y".to_string()));
    let two = dda(&d.join("two"), &["a.raw", "b.raw"]);
    let l = &args_of(&two, "rescore:dda", d)[0];
    assert_eq!(
        l.last().unwrap(),
        &d.join("groups/dda/dda.pin.tmp").display().to_string()
    );
    assert_eq!(
        value(l, "--weights"),
        Some(
            d.join("groups/dda/dda.weights.txt")
                .display()
                .to_string()
                .as_str()
        )
    );
}

#[test]
fn pins_concatenate_with_one_header() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let a = write(
        d,
        "a.pin",
        "SpecId\tLabel\tScore\na_1\t1\t2.0\na_2\t-1\t0.5\n",
    );
    let b = write(d, "b.pin", "SpecId\tLabel\tScore\nb_1\t1\t3.0\n");
    let out = d.join("ab.pin");
    concat_pins(&[a.clone(), b], &out).unwrap();
    assert_eq!(
        std::fs::read_to_string(&out).unwrap(),
        "SpecId\tLabel\tScore\na_1\t1\t2.0\na_2\t-1\t0.5\nb_1\t1\t3.0\n"
    );
    let c = write(d, "c.pin", "SpecId\tLabel\tOther\nc_1\t1\t3.0\n");
    let e = concat_pins(&[a, c], &out).unwrap_err();
    assert!(e.contains("c.pin"), "{e}");
}

/// Two TMT SDRFs with other modification parameters and other columns: project A with a
/// repeated `characteristics[cell type]` column and an empty 135N channel, project B with a
/// disease column.
fn two_tmt_sdrfs(d: &Path) -> (Vec<(PathBuf, String)>, Vec<PlannedRun>) {
    let a = "source name\tcharacteristics[cell type]\tcharacteristics[cell type]\t\
             comment[data file]\tcomment[label]\tcomment[modification parameters]\t\
             comment[modification parameters]\n\
             S1\tT cell\tCD4\ta1.raw\tTMT126\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             NT=Phospho;AC=UNIMOD:21;TA=S,T,Y;MT=Variable\n\
             not available\tnot available\tnot available\ta1.raw\tTMT135N\t\
             NT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             NT=Phospho;AC=UNIMOD:21;TA=S,T,Y;MT=Variable\n";
    let b = "source name\tcomment[data file]\tcomment[label]\tcharacteristics[disease]\t\
             characteristics[cell type]\tcomment[modification parameters]\n\
             S2\tf01.raw\tTMT126\tnormal\tB cell\tNT=Acetyl;AC=UNIMOD:1;TA=K;MT=Variable\n";
    let (pa, pb) = (write(d, "a.sdrf.tsv", a), write(d, "b.sdrf.tsv", b));
    let run = |run: &str, project: &str, sdrf: &Path, file: &str| PlannedRun {
        run: run.into(),
        project: project.into(),
        sdrf: sdrf.to_path_buf(),
        file: d.join(file),
        dir: Path::new("runs").join(run),
        stage_as: format!("{run}.mzML"),
        kind: Kind::Tmt,
        group: "tmt".into(),
        args: Vec::new(),
        mods: Default::default(),
        class: Default::default(),
    };
    (
        vec![(pa.clone(), a.to_string()), (pb.clone(), b.to_string())],
        vec![
            run("A.a1", "A", &pa, "a1.mzML"),
            run("B.f01", "B", &pb, "f01.raw"),
        ],
    )
}

#[test]
fn sdrfs_with_other_modifications_merge() {
    let t = tempfile::tempdir().unwrap();
    let (inputs, runs) = two_tmt_sdrfs(t.path());
    let merged = merge_sdrfs(&inputs, &runs.iter().collect::<Vec<_>>()).unwrap();
    let lines: Vec<&str> = merged.lines().collect();
    let header: Vec<&str> = lines[0].split('\t').collect();
    assert_eq!(
        header,
        [
            "source name",
            "characteristics[cell type]",
            "characteristics[cell type]",
            "comment[data file]",
            "comment[label]",
            "characteristics[disease]"
        ],
        "columns keyed by (name, occurrence), modification parameters dropped"
    );
    assert_eq!(lines.len(), 4, "{merged}");
    assert_eq!(
        lines[3].split('\t').collect::<Vec<_>>(),
        [
            "S2",
            "B cell",
            "not available",
            "B.f01.mzML",
            "TMT126",
            "normal"
        ],
        "an absent column is not available; the data file is the run's staged name"
    );
    assert!(lines[1].ends_with("\tnot available"), "{}", lines[1]);
    let design = crate::sdrf::parse_isobaric_design(&merged).unwrap();
    let names: Vec<&String> = design.runs.keys().collect();
    assert_eq!(
        names,
        ["A.a1", "B.f01"],
        "the runs as the TMT tables name them"
    );
}

#[test]
fn merged_sdrf_keeps_empty_channel() {
    let t = tempfile::tempdir().unwrap();
    let (inputs, runs) = two_tmt_sdrfs(t.path());
    let merged = merge_sdrfs(&inputs, &runs.iter().collect::<Vec<_>>()).unwrap();
    let rows: Vec<Vec<&str>> = merged
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0][0], "S1");
    assert_eq!(
        &rows[1][..5],
        [
            "not available",
            "not available",
            "not available",
            "A.a1.mzML",
            "TMT135N"
        ]
    );
    assert_eq!(rows[2][0], "S2", "input order");
}

/// The searches of `runs` finished: their markers and non-empty PINs.
fn searched(p: &Plan, root: &Path, runs: &[&str]) {
    for r in runs {
        let dir = root.join("runs").join(r);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join(format!("{r}.pin")),
            format!("SpecId\tLabel\n{r}_1\t1\n"),
        )
        .unwrap();
        let m = root.join(marker(&crate::cohort::units::search_id(r)));
        std::fs::create_dir_all(m.parent().unwrap()).unwrap();
        std::fs::write(m, "").unwrap();
    }
    assert!(p.runs.len() >= runs.len());
}

#[cfg(unix)]
/// A program that notes each call in `<dir>/calls` and exits with `code`.
fn program(dir: &Path, code: i32) -> PathBuf {
    use std::os::unix::fs::PermissionsExt;
    let p = dir.join(format!("andes{code}"));
    let script = format!(
        "#!/bin/sh\necho \"$@\" >> '{}'\nexit {code}\n",
        dir.join("calls").display()
    );
    std::fs::write(&p, script).unwrap();
    std::fs::set_permissions(&p, std::fs::Permissions::from_mode(0o755)).unwrap();
    p
}

fn calls(dir: &Path) -> usize {
    std::fs::read_to_string(dir.join("calls")).map_or(0, |t| t.lines().count())
}

#[test]
#[cfg(unix)]
fn short_group_refused() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dda(d, &["a.raw", "b.raw", "c.raw"]);
    searched(&p, d, &["A.a", "A.c"]);
    let u = unit(&p, "rescore:dda");
    let e = run_with(&program(d, 0), &p, &d.join("plan.json"), u, d)
        .unwrap_err()
        .to_string();
    assert!(e.contains("A.b"), "{e}");
    assert!(!e.contains("A.a") && !e.contains("A.c"), "{e}");
    assert_eq!(calls(d), 0, "nothing runs");
    assert!(!d.join(".done/rescore/dda").exists());

    searched(&p, d, &["A.b"]);
    std::fs::write(d.join("runs/A.b/A.b.pin"), "").unwrap();
    let e = check_ready(&p, u, d).unwrap_err();
    assert!(e.contains("A.b.pin") && e.contains("empty"), "{e}");
}

#[test]
#[cfg(unix)]
fn stage_marker_only_on_success() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dda(d, &["a.raw", "b.raw"]);
    searched(&p, d, &["A.a", "A.b"]);
    let u = unit(&p, "rescore:dda");
    let done = d.join(".done/rescore/dda");
    let pooled = d.join("groups/dda/dda.pin.tmp");
    let e = run_with(&program(d, 1), &p, &d.join("plan.json"), u, d)
        .unwrap_err()
        .to_string();
    assert!(e.contains("rescore:dda"), "{e}");
    assert!(e.contains("logs"), "names the log: {e}");
    assert!(!done.exists(), "no marker after a failed command");
    assert!(!pooled.exists(), "the pooled PIN is removed");
    assert_eq!(calls(d), 1);

    run_with(&program(d, 0), &p, &d.join("plan.json"), u, d).unwrap();
    assert_eq!(calls(d), 2, "a rerun runs again");
    assert!(done.exists());
    assert!(!d.join(".done/rescore/dda.tmp").exists());
    assert!(!pooled.exists());
    let call = std::fs::read_to_string(d.join("calls")).unwrap();
    assert!(
        call.lines().last().unwrap().starts_with("rescore "),
        "{call}"
    );
}

#[test]
fn a_relative_root_is_made_absolute() {
    let t = tempfile::Builder::new()
        .prefix("stage-root")
        .tempdir_in(".")
        .unwrap();
    let rel = Path::new(".")
        .join(t.path().file_name().unwrap())
        .join("cohort");
    assert!(rel.is_relative());
    let abs = absolute_root(&rel).unwrap();
    assert!(abs.is_absolute(), "{}", abs.display());
    assert!(abs.is_dir());
    assert_eq!(abs, std::fs::canonicalize(&rel).unwrap());
}

#[test]
fn a_given_database_reaches_every_stage_that_reads_one() {
    use crate::cohort::command::with_database;
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let staged = write(d, "staged.fasta", ">P1\nPEPTIDEK\n");
    let staged_text = staged.display().to_string();
    let dsso = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98";
    let mut plans = vec![
        hla(&d.join("hla")),
        dda(&d.join("dda"), &["a.raw"]),
        planned(
            &d.join("xl"),
            "",
            &[("X", "x.sdrf.tsv", sdrf(&[("x1.raw", "10 ppm", dsso)]))],
            &["x1.raw"],
        ),
    ];
    let mut checked = BTreeSet::new();
    for p in &mut plans {
        p.runs.iter_mut().for_each(|r| with_database(r, &staged));
        let ids: Vec<(String, UnitKind)> = p
            .units
            .iter()
            .filter(|u| {
                matches!(
                    u.kind,
                    UnitKind::LfqFinalize | UnitKind::Inference | UnitKind::XlFdr
                )
            })
            .map(|u| (u.id.clone(), u.kind))
            .collect();
        for (id, kind) in ids {
            for l in args_of(p, &id, d) {
                assert_eq!(value(&l, "--database"), Some(staged_text.as_str()), "{l:?}");
            }
            checked.insert(kind.name());
        }
    }
    assert_eq!(checked.len(), 3, "{checked:?}");
}

#[test]
fn a_tmt_merge_reads_the_given_sdrf_of_each_project() {
    use crate::cohort::command::with_sdrfs;
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let tmt = sdrf(&[("t1.raw", "10 ppm", "")]).replace("label free sample", "TMT126");
    let mut p = planned(d, "", &[("T", "t.sdrf.tsv", tmt.clone())], &["t1.raw"]);
    std::fs::create_dir_all(d.join("task/sdrf")).unwrap();
    let staged = write(
        &d.join("task/sdrf"),
        "T.sdrf.tsv",
        &tmt.replace("\ns\t", "\nstaged sample\t"),
    );
    std::fs::remove_file(d.join("t.sdrf.tsv")).unwrap();
    with_sdrfs(&mut p, "tmt", &[("T".into(), staged.clone())]).unwrap();
    assert!(p.runs.iter().all(|r| r.sdrf == staged));
    for r in &p.runs {
        let dir = d.join(&r.dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(format!("{}.tmt.parquet", r.run)), "table").unwrap();
    }
    let g = p.groups.iter().find(|g| g.name == "tmt").unwrap();
    tmt_inputs(&runs_of(&p, g), &d.join(&g.dir), &g.name, d).unwrap();
    let merged = std::fs::read_to_string(d.join("groups/tmt/tmt.sdrf.tsv")).unwrap();
    assert!(merged.contains("staged sample"), "{merged}");
    assert!(
        merged.contains(&p.runs[0].stage_as),
        "the data file is named as the run was staged: {merged}"
    );

    let e = with_sdrfs(&mut p, "tmt", &[("U".into(), staged)]).unwrap_err();
    assert!(e.contains("project T"), "{e}");
}

/// A `dataset` FDR TMT cohort in `d`: a global project G (runs G.g1, G.g2) and a phospho
/// project P (run P.p1).
fn dataset(d: &Path) -> Plan {
    std::fs::create_dir_all(d).unwrap();
    write(d, "db.fasta", ">P1\nPEPTIDEK\n");
    for f in ["g1.raw", "g2.raw", "p1.raw"] {
        write(d, f, "spectra");
    }
    let g = sdrf(&[("g1.raw", "10 ppm", ""), ("g2.raw", "10 ppm", "")]).replace("label free sample", "TMT126");
    let mods = "comment[modification parameters]";
    let p = format!(
        "{}\ns\tp1.raw\tNT=Trypsin;AC=MS:1001251\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
         NT=Phospho;AC=UNIMOD:21;TA=S,T,Y;MT=Variable\t10 ppm\tTMT126\t",
        HEAD.replace(mods, &format!("{mods}\t{mods}"))
    );
    write(d, "g.sdrf.tsv", &g);
    write(d, "p.sdrf.tsv", &p);
    let yaml = "io: {database: db.fasta}\ncohort:\n  fdr: dataset\n  sdrfs:\n    \
                - {project: G, sdrf: g.sdrf.tsv}\n    - {project: P, sdrf: p.sdrf.tsv}\n";
    let config = write(d, "c.yaml", yaml);
    let mut plan = plan(&cfg(yaml), d).unwrap_or_else(|e| panic!("{:?}", e.errors));
    plan.config = config;
    plan
}

#[test]
fn dataset_units_command_lines() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dataset(d);
    let l = &args_of(&p, "rescore:tmt.P", d)[0];
    let psms = d.join("groups/tmt/P/P.target.psms.txt").display().to_string();
    assert_eq!(value(l, "--results-psms"), Some(psms.as_str()), "{l:?}");
    let f = &args_of(&p, "cohort-fdr:tmt", d)[0];
    assert_eq!(&f[..2], ["cohort", "fdr"]);
    assert_eq!(value(f, "--group"), Some("tmt"));
    let z = &args_of(&p, "tmt-finalize:tmt", d)[0];
    assert_eq!(&z[..2], ["cohort", "finalize"]);
    for flag in ["--fixed-mods", "--variable-mods"] {
        assert!(z.iter().filter(|a| *a == flag).count() <= 1, "{flag}: {z:?}");
    }
    for u in p.units.iter().filter(|u| u.kind != UnitKind::Search) {
        for l in args_of(&p, &u.id, d) {
            let argv = std::iter::once("andes".to_string()).chain(l.iter().cloned());
            let top = crate::TopCli::try_parse_from(argv).unwrap_or_else(|e| panic!("{}: {l:?}: {e}", u.id));
            assert!(top.command.is_some(), "{}: {l:?}", u.id);
        }
    }
}

#[test]
fn parallel_rescores_use_their_own_folders() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dataset(d);
    let g = &args_of(&p, "rescore:tmt.G", d)[0];
    let q = &args_of(&p, "rescore:tmt.P", d)[0];
    assert_ne!(value(g, "--temp-dir"), value(q, "--temp-dir"));
    assert_ne!(g.last(), q.last());
    assert_eq!(g.last().unwrap(), &d.join("groups/tmt/G/G.pin.tmp").display().to_string());
    assert_eq!(q.last().unwrap(), &d.join("runs/P.p1/P.p1.pin").display().to_string());
}

#[test]
fn per_project_tables_hold_only_that_projects_runs() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dataset(d);
    for r in &p.runs {
        let dir = d.join(&r.dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join(format!("{}.tmt.parquet", r.run)), "table").unwrap();
    }
    let u = unit(&p, "tmt-finalize:tmt");
    let g = group_of(&p, u).unwrap();
    prepare(&p, u, g, d, None).unwrap();
    let names: Vec<String> = std::fs::read_dir(d.join("groups/tmt/P/tmt_tables"))
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(names, ["P.p1.tmt.parquet"]);
    let s = std::fs::read_to_string(d.join("groups/tmt/P/P.sdrf.tsv")).unwrap();
    assert_eq!(s.lines().count(), 2, "{s}");
    assert!(!s.contains("g1") && !s.contains("g2"), "{s}");
    let n = std::fs::read_dir(d.join("groups/tmt/G/tmt_tables")).unwrap().count();
    assert_eq!(n, 2);
}

#[test]
#[cfg(unix)]
fn dataset_units_run_and_wait_for_their_needs() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = dataset(d);
    searched(&p, d, &["P.p1"]);
    std::fs::write(d.join("runs/P.p1/P.p1.tmt.parquet"), "table").unwrap();
    let u = unit(&p, "rescore:tmt.P");
    run_with(&program(d, 0), &p, &d.join("plan.json"), u, d).unwrap();
    assert!(d.join(".done/rescore/tmt.P").exists());
    let call = std::fs::read_to_string(d.join("calls")).unwrap();
    assert!(call.contains("runs/P.p1/P.p1.pin") && !call.contains("G.g1"), "{call}");
    let e = check_ready(&p, unit(&p, "cohort-fdr:tmt"), d).unwrap_err();
    assert!(e.contains("rescore:tmt.G") && !e.contains("rescore:tmt.P,"), "{e}");
    let e = check_ready(&p, unit(&p, "rescore:tmt.G"), d).unwrap_err();
    assert!(e.contains("search:G.g1") && !e.contains("P.p1"), "{e}");
}
