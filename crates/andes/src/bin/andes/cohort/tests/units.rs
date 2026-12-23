use super::*;
use crate::cohort::tests::{cfg, flag, sdrf, write, HEAD};
use crate::cohort::{plan, Kind};

use std::path::Path;

fn two_runs(label: &str) -> (tempfile::TempDir, Plan) {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let rows = [("a.raw", "10 ppm", ""), ("b.raw", "10 ppm", "")];
    write(
        d,
        "a.sdrf.tsv",
        &sdrf(&rows).replace("label free sample", label),
    );
    write(d, "a.raw", "spectra");
    write(d, "b.raw", "spectra");
    let c =
        cfg("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    (t, p)
}

fn ids(p: &Plan) -> Vec<&str> {
    p.units.iter().map(|u| u.id.as_str()).collect()
}

fn unit<'a>(p: &'a Plan, id: &str) -> &'a Unit {
    p.units
        .iter()
        .find(|u| u.id == id)
        .unwrap_or_else(|| panic!("no unit {id}: {:?}", ids(p)))
}

#[test]
fn tmt_chain() {
    let (_t, p) = two_runs("TMT126");
    assert_eq!(p.groups[0].kind, Kind::Tmt);
    assert_eq!(p.groups[0].stages, ["rescore", "tmt-finalize"]);
    assert_eq!(
        ids(&p),
        ["search:a", "search:b", "rescore:tmt", "tmt-finalize:tmt"]
    );
    assert_eq!(unit(&p, "rescore:tmt").needs, ["search:a", "search:b"]);
    assert_eq!(unit(&p, "tmt-finalize:tmt").needs, ["rescore:tmt"]);
    let s = unit(&p, "search:a");
    assert_eq!(s.kind, UnitKind::Search);
    assert_eq!(s.run.as_deref(), Some("a"));
    assert_eq!(s.group, "tmt");
    assert!(s.needs.is_empty());
    assert_eq!(
        s.outputs,
        [
            PathBuf::from("runs/a/a.pin"),
            PathBuf::from("runs/a/a.tmt.parquet"),
            PathBuf::from(".done/search/a")
        ],
        "the TMT table tmt-finalize reads, the marker last"
    );
    assert_eq!(
        s.size,
        Size {
            threads: 16,
            memory_gb: 32
        }
    );
    let r = unit(&p, "rescore:tmt");
    assert_eq!(r.run, None);
    for f in [
        "tmt.target.psms.txt",
        "tmt.decoy.psms.txt",
        "tmt.weights.txt",
    ] {
        assert!(
            r.outputs.contains(&Path::new("groups/tmt").join(f)),
            "{:?}",
            r.outputs
        );
    }
    assert_eq!(
        r.size,
        Size {
            threads: 32,
            memory_gb: 32
        },
        "small raw files: the floor"
    );
    let f = unit(&p, "tmt-finalize:tmt");
    for q in ["quantms.feature.parquet", "quantms.pg.parquet"] {
        assert!(
            f.outputs.contains(&Path::new("groups/tmt/qpx").join(q)),
            "{:?}",
            f.outputs
        );
    }
    assert_eq!(
        f.size,
        Size {
            threads: 32,
            memory_gb: 64
        }
    );
    let json = serde_json::to_value(&p).unwrap();
    assert_eq!(json["units"][3]["kind"], "tmt-finalize");
    assert_eq!(json["units"][0]["run"], "a");
}

#[test]
fn lfq_chain() {
    let (_t, p) = two_runs("label free sample");
    assert_eq!(
        p.groups[0].stages,
        ["rescore", "library", "extract", "lfq-finalize"]
    );
    assert_eq!(
        ids(&p),
        [
            "search:a",
            "search:b",
            "rescore:lfq",
            "library:lfq",
            "extract:lfq:a",
            "extract:lfq:b",
            "lfq-finalize:lfq"
        ]
    );
    assert_eq!(unit(&p, "library:lfq").needs, ["rescore:lfq"]);
    assert_eq!(unit(&p, "extract:lfq:a").needs, ["library:lfq"]);
    assert_eq!(unit(&p, "extract:lfq:a").run.as_deref(), Some("a"));
    assert_eq!(
        unit(&p, "lfq-finalize:lfq").needs,
        ["extract:lfq:a", "extract:lfq:b"]
    );
    let size = |id: &str| unit(&p, id).size;
    assert_eq!(
        size("library:lfq"),
        Size {
            threads: 32,
            memory_gb: 64
        }
    );
    assert_eq!(
        size("extract:lfq:b"),
        Size {
            threads: 8,
            memory_gb: 16
        }
    );
    assert!(unit(&p, "search:a")
        .outputs
        .contains(&PathBuf::from("groups/lfq/quant/a.quant.parquet")));
    assert_eq!(
        unit(&p, "library:lfq").outputs,
        [
            PathBuf::from("groups/lfq/quant/library.parquet"),
            PathBuf::from("groups/lfq/quant/alignment.parquet"),
            PathBuf::from(".done/library/lfq")
        ]
    );
    assert_eq!(
        unit(&p, "extract:lfq:b").outputs,
        [
            PathBuf::from("groups/lfq/quant/b.extract.parquet"),
            PathBuf::from(".done/extract/lfq/b")
        ]
    );
}

#[test]
fn dda_and_xl_chains() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("a.raw", "10 ppm", "")]));
    write(d, "a.raw", "spectra");
    let c = cfg("quant: {lfq: false}\ncohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(ids(&p), ["search:a", "rescore:dda", "inference:dda"]);
    assert_eq!(unit(&p, "inference:dda").needs, ["rescore:dda"]);
    assert_eq!(
        unit(&p, "inference:dda").outputs,
        [
            PathBuf::from("groups/dda/dda.pg.parquet"),
            PathBuf::from(".done/inference/dda")
        ]
    );

    let dsso = "NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98";
    write(d, "a.sdrf.tsv", &sdrf(&[("a.raw", "10 ppm", dsso)]));
    let c =
        cfg("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    assert_eq!(ids(&p), ["search:a", "xl-fdr:xl"]);
    assert_eq!(unit(&p, "xl-fdr:xl").needs, ["search:a"]);
    assert!(unit(&p, "search:a")
        .outputs
        .contains(&PathBuf::from("runs/a/a.xl.tsv")));
    assert!(unit(&p, "xl-fdr:xl")
        .outputs
        .contains(&PathBuf::from("groups/xl/xl.A.xl.tsv")));
}

#[test]
fn every_unit_has_a_marker() {
    for label in ["TMT126", "label free sample"] {
        let (_t, p) = two_runs(label);
        assert!(!p.units.is_empty());
        for u in &p.units {
            let marker =
                u.id.split(':')
                    .fold(PathBuf::from(".done"), |p, s| p.join(s));
            assert_eq!(u.outputs.last(), Some(&marker), "{u:?}");
        }
    }
}

// Grows sparse raw files of hundreds of GiB, which NTFS allocates in full.
#[cfg(unix)]
#[test]
fn rescore_memory_follows_the_raw_files() {
    let (t, p) = two_runs("TMT126");
    let d = std::fs::canonicalize(t.path()).unwrap();
    let gib: u64 = 1 << 30;
    let grow = |name: &str, bytes: u64| {
        std::fs::File::options()
            .write(true)
            .open(d.join(name))
            .unwrap()
            .set_len(bytes)
            .unwrap();
    };
    let memory = || {
        let u = units(&p).unwrap();
        u.iter()
            .find(|u| u.id == "rescore:tmt")
            .unwrap()
            .size
            .memory_gb
    };
    grow("a.raw", 150 * gib);
    grow("b.raw", 50 * gib + 1);
    assert_eq!(memory(), 51, "a quarter of the raw size, rounded up");
    grow("a.raw", 3000 * gib);
    assert_eq!(memory(), 480, "the ceiling");
}

/// A TMT SDRF of one run per file, trypsin, carbamidomethyl C and one variable modification.
fn tmt_sdrf(files: &[&str], variable: &str) -> String {
    let mods = "comment[modification parameters]";
    let mut s = HEAD.replace(mods, &format!("{mods}\t{mods}"));
    for f in files {
        s.push_str(&format!(
            "\ns\t{f}\tNT=Trypsin;AC=MS:1001251\tNT=Carbamidomethyl;AC=UNIMOD:4;TA=C;MT=Fixed\t\
             {variable}\t10 ppm\tTMT126\t"
        ));
    }
    s
}

fn arg<'a>(u: &'a Unit, flag: &str) -> Option<&'a str> {
    let i = u.args.iter().position(|a| a == flag)?;
    u.args.get(i + 1).map(String::as_str)
}

#[test]
fn one_tmt_group_takes_the_union_of_the_modifications() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let phospho = "NT=Phospho;AC=UNIMOD:21;TA=S,T,Y;MT=Variable";
    let acetyl = "NT=Acetyl;AC=UNIMOD:1;TA=K;MT=Variable";
    write(d, "p.sdrf.tsv", &tmt_sdrf(&["p1.raw", "p2.raw"], phospho));
    write(d, "a.sdrf.tsv", &tmt_sdrf(&["a1.raw"], acetyl));
    for f in ["p1.raw", "p2.raw", "a1.raw"] {
        write(d, f, "spectra");
    }
    let c = cfg("cohort:\n  sdrfs:\n    - {project: P, sdrf: p.sdrf.tsv}\n    - {project: A, sdrf: a.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    let names: Vec<&str> = p.groups.iter().map(|g| g.name.as_str()).collect();
    assert_eq!(names, ["tmt"]);
    assert_eq!(p.groups[0].projects, ["P", "A"]);
    assert_ne!(
        flag(&p.runs[0], "--variable-mods"),
        flag(&p.runs[2], "--variable-mods"),
        "each run keeps its own modifications"
    );
    let f = unit(&p, "tmt-finalize:tmt");
    let variable = arg(f, "--variable-mods").unwrap_or_else(|| panic!("{f:?}"));
    let parts: Vec<&str> = variable.split(", ").collect();
    assert_eq!(parts.len(), 2, "{variable}");
    assert!(parts.iter().any(|m| m.contains("Phospho")), "{variable}");
    assert!(parts.iter().any(|m| m.contains("Acetyl")), "{variable}");
    let mut sorted = parts.clone();
    sorted.sort();
    assert_eq!(parts, sorted, "a deterministic order");
    let fixed = arg(f, "--fixed-mods").unwrap_or_else(|| panic!("{f:?}"));
    assert_eq!(fixed.split(", ").count(), 1, "deduplicated: {fixed}");
    assert_eq!(arg(f, "--enzyme"), flag(&p.runs[0], "--enzyme"));
    assert!(unit(&p, "search:P.p1").args.is_empty());
}

#[test]
fn lfq_projects_with_other_enzymes_are_a_planning_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let hla = sdrf(&[("h1.raw", "10 ppm", "")]).replace(
        "NT=Trypsin;AC=MS:1001251",
        "NT=unspecific cleavage;AC=MS:1001956",
    );
    write(d, "hla.sdrf.tsv", &hla);
    write(d, "lfq.sdrf.tsv", &sdrf(&[("t1.raw", "10 ppm", "")]));
    write(d, "h1.raw", "spectra");
    write(d, "t1.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: HLA, sdrf: hla.sdrf.tsv}\n    - {project: T, sdrf: lfq.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    let m: Vec<&String> = e.iter().filter(|m| m.contains("enzyme")).collect();
    assert_eq!(m.len(), 1, "{e:?}");
    for want in ["HLA", "T:", "nonspecific", "trypsin", "lfq"] {
        assert!(m[0].contains(want), "{want}: {}", m[0]);
    }
}

#[test]
fn lfq_projects_share_the_lfq_group_and_its_quant_dir() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    write(d, "a.sdrf.tsv", &sdrf(&[("a1.raw", "10 ppm", "")]));
    write(d, "b.sdrf.tsv", &sdrf(&[("b1.raw", "20 ppm", "")]));
    write(d, "a1.raw", "spectra");
    write(d, "b1.raw", "spectra");
    let c = cfg("cohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n    - {project: B, sdrf: b.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    let names: Vec<&str> = p.groups.iter().map(|g| g.name.as_str()).collect();
    assert_eq!(names, ["lfq"]);
    for r in &p.runs {
        assert_eq!(
            flag(r, "--quant-dir").map(Path::new),
            Some(Path::new("groups/lfq/quant")),
            "{r:?}"
        );
    }
    assert!(ids(&p).contains(&"lfq-finalize:lfq"), "{:?}", ids(&p));
}

#[test]
fn run_name_collision() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    for p in ["A", "B"] {
        std::fs::create_dir_all(d.join(p)).unwrap();
        write(
            d,
            &format!("{p}/{p}.sdrf.tsv"),
            &sdrf(&[("f01.raw", "10 ppm", "")]),
        );
        write(d, &format!("{p}/f01.raw"), "spectra");
    }
    let c = cfg("cohort:\n  run_name: \"{stem}\"\n  sdrfs:\n    - {project: A, sdrf: A/A.sdrf.tsv}\n    - {project: B, sdrf: B/B.sdrf.tsv}\n");
    let e = plan(&c, d).unwrap_err().errors;
    let m: Vec<&String> = e.iter().filter(|m| m.contains("run name f01")).collect();
    assert_eq!(m.len(), 1, "{e:?}");
    assert!(
        m[0].contains("projects A and B"),
        "names both projects: {}",
        m[0]
    );
}

#[test]
fn a_modification_variable_in_one_run_is_left_out_of_the_fixed_union() {
    let (_t, mut p) = two_runs("TMT126");
    let args = |fixed: &str, variable: &str| -> Vec<String> {
        ["--fixed-mods", fixed, "--variable-mods", variable]
            .iter()
            .map(|s| s.to_string())
            .collect()
    };
    p.runs[0].args = args(
        "Carbamidomethyl (C), TMTpro (N-term), TMTpro (K)",
        "Oxidation (M)",
    );
    p.runs[1].args = args(
        "Carbamidomethyl (C), TMTpro (N-term)",
        "Oxidation (M), TMTpro (K), GG (K)",
    );
    let a = last_stage_args(&p, &p.groups[0]).unwrap();
    let value = |flag: &str| a[a.iter().position(|x| x == flag).unwrap() + 1].clone();
    assert_eq!(
        value("--fixed-mods"),
        "Carbamidomethyl (C), TMTpro (N-term)"
    );
    assert_eq!(
        value("--variable-mods"),
        "GG (K), Oxidation (M), TMTpro (K)"
    );
}

const GLOBAL: &str = r#"variable_mods: "Oxidation (M)""#;
const PHOSPHO: &str = r#"variable_mods: "Oxidation (M), Phospho (STY)""#;

fn dataset(projects: &[(&str, &str, &[&str])]) -> (tempfile::TempDir, Plan) {
    let (t, p) = crate::cohort::tests::tmt_projects(projects, "  fdr: dataset\n");
    (t, p.unwrap())
}

fn value<'a>(args: &'a [String], f: &str) -> Option<&'a str> {
    let i = args.iter().position(|a| a == f)?;
    args.get(i + 1).map(String::as_str)
}

#[test]
fn dataset_tmt_chain() {
    let (_t, p) = dataset(&[("G", GLOBAL, &["g1.raw", "g2.raw"]), ("P", PHOSPHO, &["p1.raw"])]);
    assert_eq!(
        ids(&p),
        [
            "search:g1",
            "search:g2",
            "search:p1",
            "rescore:tmt.G",
            "rescore:tmt.P",
            "cohort-fdr:tmt",
            "tmt-finalize:tmt"
        ]
    );
    assert_eq!(unit(&p, "rescore:tmt.G").needs, ["search:g1", "search:g2"]);
    assert_eq!(unit(&p, "rescore:tmt.P").needs, ["search:p1"]);
    assert_eq!(unit(&p, "cohort-fdr:tmt").needs, ["rescore:tmt.G", "rescore:tmt.P"]);
    assert_eq!(unit(&p, "tmt-finalize:tmt").needs, ["cohort-fdr:tmt"]);
    let has = |id: &str, f: &str| {
        let u = unit(&p, id);
        assert!(u.outputs.contains(&PathBuf::from(f)), "{id}: {f} not in {:?}", u.outputs);
    };
    for f in ["G.target.psms.txt", "G.decoy.psms.txt", "G.weights.txt"] {
        has("rescore:tmt.G", &format!("groups/tmt/G/{f}"));
    }
    for f in [
        "groups/tmt/G/G.cohort.target.psms.txt",
        "groups/tmt/G/G.cohort.decoy.psms.txt",
        "groups/tmt/P/P.cohort.target.psms.txt",
        "groups/tmt/P/P.cohort.decoy.psms.txt",
        "groups/tmt/tmt.cohort.fdr.tsv",
    ] {
        has("cohort-fdr:tmt", f);
    }
    for f in [
        "groups/tmt/P/P.tmt.parquet",
        "groups/tmt/P/qpx/quantms.feature.parquet",
        "groups/tmt/P/qpx/quantms.pg.parquet",
        "groups/tmt/G/qpx/quantms.pg.parquet",
    ] {
        has("tmt-finalize:tmt", f);
    }
    assert_eq!(unit(&p, "rescore:tmt.P").project.as_deref(), Some("P"));
    assert_eq!(unit(&p, "cohort-fdr:tmt").project, None);
    assert_eq!(unit(&p, "cohort-fdr:tmt").kind.name(), "cohort-fdr");
    let json = serde_json::to_value(unit(&p, "cohort-fdr:tmt")).unwrap();
    assert!(json.get("project").is_none(), "{json}");
}

#[test]
fn markers_of_the_two_modes_do_not_collide() {
    let projects: &[(&str, &str, &[&str])] = &[("G", GLOBAL, &["g1.raw"]), ("P", PHOSPHO, &["p1.raw"])];
    let (_t, d) = dataset(projects);
    let (_u, pooled) = crate::cohort::tests::tmt_projects(projects, "");
    let markers: Vec<PathBuf> = d
        .units
        .iter()
        .chain(pooled.unwrap().units.iter())
        .map(|u| marker(&u.id))
        .collect();
    for a in &markers {
        for b in &markers {
            assert!(a == b || !b.starts_with(a), "{} is a folder of {}", a.display(), b.display());
        }
    }
}

#[test]
fn evidence_mods_turn_conflicting_fixed_labels_variable() {
    let (_t, p) = dataset(&[
        ("G1", r#"fixed_mods: "Carbamidomethyl (C), TMTpro (N-term), TMTpro (K)", variable_mods: "Oxidation (M)""#, &["g1.raw"]),
        ("G2", r#"fixed_mods: "Carbamidomethyl (C), iTRAQ4plex (N-term), iTRAQ4plex (K)", variable_mods: "Oxidation (M)""#, &["g2.raw"]),
        ("P", r#"fixed_mods: "Carbamidomethyl (C), TMT6plex (K)", variable_mods: "Phospho (STY)""#, &["p1.raw"]),
    ]);
    let a = &unit(&p, "tmt-finalize:tmt").args;
    assert_eq!(a.iter().filter(|x| *x == "--fixed-mods").count(), 1, "{a:?}");
    assert_eq!(a.iter().filter(|x| *x == "--variable-mods").count(), 1, "{a:?}");
    let fixed = value(a, "--fixed-mods").unwrap();
    let variable = value(a, "--variable-mods").unwrap();
    assert!(!fixed.contains("(K)") && !fixed.contains("(N-term)"), "{fixed}");
    assert!(fixed.contains("Carbamidomethyl (C)"), "{fixed}");
    for m in ["TMTpro (K)", "iTRAQ4plex (K)", "TMTpro (N-term)", "iTRAQ4plex (N-term)"] {
        assert!(variable.contains(m), "{m} not in {variable}");
    }
    assert!(!variable.contains("Phospho") && !variable.contains("TMT6plex"), "only global projects: {variable}");
}

#[cfg(unix)]
#[test]
fn dataset_rescore_memory_is_per_project() {
    let (t, p) = dataset(&[("G", GLOBAL, &["g1.raw", "g2.raw"]), ("P", PHOSPHO, &["p1.raw"])]);
    let d = std::fs::canonicalize(t.path()).unwrap();
    let gib: u64 = 1 << 30;
    for f in ["g1.raw", "g2.raw"] {
        std::fs::File::options()
            .write(true)
            .open(d.join(f))
            .unwrap()
            .set_len(300 * gib)
            .unwrap();
    }
    let u = units(&p).unwrap();
    let mem = |id: &str| u.iter().find(|x| x.id == id).unwrap().size.memory_gb;
    assert_eq!(mem("rescore:tmt.G"), 150, "0.25 x 600 GiB");
    assert_eq!(mem("rescore:tmt.P"), 32, "the floor");
}
