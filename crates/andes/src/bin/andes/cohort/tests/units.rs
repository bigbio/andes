use super::*;
use crate::cohort::tests::{cfg, flag, sdrf, write};
use crate::cohort::{plan, Kind, PlannedRun};

use std::collections::BTreeSet;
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
    assert!(s.outputs.contains(&PathBuf::from("runs/a/a.pin")));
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
            let marker = Path::new(".done").join(&u.id);
            assert!(u.outputs.contains(&marker), "{u:?}");
        }
    }
}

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

#[test]
fn mixed_enzymes_split_groups() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let hla = sdrf(&[("h1.raw", "10 ppm", ""), ("h2.raw", "10 ppm", "")]).replace(
        "NT=Trypsin;AC=MS:1001251",
        "NT=unspecific cleavage;AC=MS:1001956",
    );
    write(d, "hla.sdrf.tsv", &hla);
    write(
        d,
        "lfq.sdrf.tsv",
        &sdrf(&[("t1.raw", "10 ppm", ""), ("t2.raw", "10 ppm", "")]),
    );
    for f in ["h1.raw", "h2.raw", "t1.raw", "t2.raw"] {
        write(d, f, "spectra");
    }
    let c = cfg("cohort:\n  sdrfs:\n    - {project: HLA, sdrf: hla.sdrf.tsv}\n    - {project: T, sdrf: lfq.sdrf.tsv}\n");
    let p = plan(&c, d).unwrap();
    let names: Vec<&str> = p.groups.iter().map(|g| g.name.as_str()).collect();
    assert_eq!(names, ["lfq-1", "lfq-2"]);
    assert_eq!(p.groups[0].projects, ["HLA"]);
    assert_eq!(p.groups[1].projects, ["T"]);
    for g in &p.groups {
        let members: Vec<&PlannedRun> = p.runs.iter().filter(|r| r.group == g.name).collect();
        assert_eq!(members.len(), 2);
        let enzymes: BTreeSet<Option<&str>> = members.iter().map(|r| flag(r, "--enzyme")).collect();
        assert_eq!(enzymes.len(), 1, "{}: {enzymes:?}", g.name);
        let quant = format!("groups/{}/quant", g.name);
        for r in &members {
            assert_eq!(flag(r, "--quant-dir"), Some(quant.as_str()), "{r:?}");
        }
    }
    assert_eq!(flag(&p.runs[2], "--quant-dir"), Some("groups/lfq-2/quant"));
    assert!(ids(&p).contains(&"lfq-finalize:lfq-2"), "{:?}", ids(&p));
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
