use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, UNIX_EPOCH};

use super::*;
use crate::cohort::command::write_marker;
use crate::cohort::plan;
use crate::cohort::tests::{cfg, sdrf, write, DSSO};
use crate::cohort::units::marker;

/// A DDA cohort of the runs `files` in `d`, planned from a config with a database.
fn cohort(d: &Path, files: &[&str]) -> Plan {
    std::fs::create_dir_all(d).unwrap();
    write(d, "db.fasta", ">P1\nPEPTIDEK\n");
    let rows: Vec<(&str, &str, &str)> = files.iter().map(|f| (*f, "10 ppm", "")).collect();
    write(d, "a.sdrf.tsv", &sdrf(&rows));
    for f in files {
        write(d, f, "spectra");
    }
    planned(d, "io: {database: db.fasta}\nquant: {lfq: false}\ncohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n")
}

fn planned(d: &Path, yaml: &str) -> Plan {
    let mut p = plan(&cfg(yaml), d).unwrap_or_else(|e| panic!("{:?}", e.errors));
    p.config = write(d, "c.yaml", yaml);
    p
}

/// Write `file` with one byte and a modification time no earlier call gave.
fn write_output(file: &Path) {
    static WRITTEN: AtomicU64 = AtomicU64::new(0);
    let time = UNIX_EPOCH + Duration::from_secs(1 + WRITTEN.fetch_add(1, Ordering::Relaxed));
    std::fs::create_dir_all(file.parent().unwrap()).unwrap();
    std::fs::write(file, "x").unwrap();
    let f = std::fs::File::options().write(true).open(file).unwrap();
    f.set_modified(time).unwrap();
}

/// Write a unit's outputs, its marker last, as a finished unit leaves them.
fn finish(p: &Plan, u: &Unit, root: &Path) {
    let mark = marker(&u.id);
    for o in u.outputs.iter().filter(|o| **o != mark) {
        write_output(&root.join(o));
    }
    let print = match u.kind {
        UnitKind::Search => String::new(),
        _ => fingerprint(p, u, root, &RunConfig::load(&p.config).unwrap()).unwrap(),
    };
    write_marker(&root.join(mark), &print).unwrap();
}

#[test]
fn units_run_after_the_units_they_need() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let mut p = cohort(d, &["a.raw", "b.raw"]);
    p.units.reverse();
    let mut order: Vec<String> = Vec::new();
    let s = walk(&p, d, |u| {
        for n in &u.needs {
            assert!(order.contains(n), "{} ran before {n}", u.id);
        }
        order.push(u.id.clone());
        finish(&p, u, d);
        Ok(Outcome::Ran)
    })
    .unwrap();
    assert_eq!(order.len(), p.units.len(), "every unit ran once: {order:?}");
    assert_eq!(
        s,
        Summary {
            ran: p.units.len(),
            kept: 0
        }
    );
    assert!(order.iter().any(|i| i == "rescore:dda"), "{order:?}");
}

/// A walk whose searches are kept when their marker is there and whose stages are `finish`ed.
fn walk_again(p: &Plan, d: &Path, calls: &mut Vec<String>) -> Summary {
    walk(p, d, |u| {
        calls.push(u.id.clone());
        if u.id.starts_with("search:") && d.join(marker(&u.id)).exists() {
            return Ok(Outcome::Kept);
        }
        finish(p, u, d);
        Ok(Outcome::Ran)
    })
    .unwrap()
}

#[test]
fn a_second_walk_runs_nothing() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = cohort(d, &["a.raw", "b.raw"]);
    let mut first = Vec::new();
    let s = walk_again(&p, d, &mut first);
    assert_eq!(s.ran, p.units.len());
    let mut second = Vec::new();
    let s = walk_again(&p, d, &mut second);
    assert_eq!(
        s,
        Summary {
            ran: 0,
            kept: p.units.len()
        }
    );
    assert!(
        second.iter().all(|i| i.starts_with("search:")),
        "only the searches are asked: {second:?}"
    );
}

#[test]
fn a_rerun_search_reruns_what_needs_it() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = cohort(d, &["a.raw", "b.raw"]);
    walk_again(&p, d, &mut Vec::new());
    std::fs::remove_file(d.join(marker("search:A.a"))).unwrap();
    let mut calls = Vec::new();
    let s = walk_again(&p, d, &mut calls);
    assert_eq!(
        s.ran,
        p.units.len() - 1,
        "all but the other search: {calls:?}"
    );
    assert_eq!(s.kept, 1);
    assert!(calls.contains(&"rescore:dda".to_string()), "{calls:?}");
}

#[test]
fn a_stage_missing_an_output_runs_again() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = cohort(d, &["a.raw"]);
    walk_again(&p, d, &mut Vec::new());
    let rescore = p.units.iter().find(|u| u.id == "rescore:dda").unwrap();
    let out = rescore
        .outputs
        .iter()
        .find(|o| **o != marker(&rescore.id))
        .unwrap();
    std::fs::remove_file(d.join(out)).unwrap();
    let mut calls = Vec::new();
    let s = walk_again(&p, d, &mut calls);
    assert!(
        s.ran >= 1 && calls.contains(&"rescore:dda".to_string()),
        "{calls:?}"
    );
}

#[test]
fn a_failed_unit_stops_the_walk() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = cohort(d, &["a.raw"]);
    walk_again(&p, d, &mut Vec::new());
    assert!(d.join(marker("inference:dda")).exists());
    std::fs::remove_file(d.join(marker("search:A.a"))).unwrap();
    let mut seen: Vec<String> = Vec::new();
    let e = walk(&p, d, |u| {
        seen.push(u.id.clone());
        if u.id == "rescore:dda" {
            return Err("rescore:dda: the command failed".into());
        }
        finish(&p, u, d);
        Ok(Outcome::Ran)
    })
    .unwrap_err()
    .to_string();
    assert!(e.contains("rescore:dda"), "{e}");
    assert_eq!(seen.last().map(String::as_str), Some("rescore:dda"));
    assert!(
        !seen.iter().any(|i| i == "inference:dda"),
        "no unit after the failed one ran: {seen:?}"
    );
    assert!(!d.join(marker("rescore:dda")).exists());
    assert!(
        !d.join(marker("inference:dda")).exists(),
        "the rerun search removed the marker of the unit two steps after it"
    );
    let mut calls = Vec::new();
    walk_again(&p, d, &mut calls);
    assert!(
        calls.iter().any(|i| i == "inference:dda"),
        "the next walk runs it again: {calls:?}"
    );
}

#[test]
fn removing_dependents_reaches_every_unit_after_a_search_and_no_other() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let p = cohort(d, &["a.raw", "b.raw"]);
    walk_again(&p, d, &mut Vec::new());
    remove_dependents(&p, d, "search:A.a").unwrap();
    for u in &p.units {
        let kept = d.join(marker(&u.id)).exists();
        assert_eq!(kept, u.id.starts_with("search:"), "{}", u.id);
    }
}

#[test]
fn a_need_the_plan_lacks_or_a_cycle_is_an_error() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let mut p = cohort(d, &["a.raw"]);
    p.units[0].needs.push("nothing:here".into());
    let e = walk(&p, d, |_| Ok(Outcome::Ran)).unwrap_err().to_string();
    assert!(e.contains("nothing:here"), "{e}");

    let mut p = cohort(&d.join("two"), &["a.raw"]);
    let last = p.units.last().unwrap().id.clone();
    p.units[0].needs.push(last);
    let e = walk(&p, d, |_| Ok(Outcome::Ran)).unwrap_err().to_string();
    assert!(e.contains("cycle"), "{e}");
}

fn projects(d: &Path, names: &[&str], label: &str, xl: &str) -> String {
    write(d, "db.fasta", ">P1\nPEPTIDEK\n");
    let mut yaml = String::new();
    for n in names {
        write(d, &format!("{n}.raw"), "spectra");
        let text = sdrf(&[(&format!("{n}.raw"), "10 ppm", xl)]);
        write(
            d,
            &format!("{n}.sdrf.tsv"),
            &text.replace("label free sample", label),
        );
        yaml.push_str(&format!("    - {{project: {n}, sdrf: {n}.sdrf.tsv}}\n"));
    }
    yaml
}

fn stages_run(p: &Plan, d: &Path) -> Vec<String> {
    let mut calls = Vec::new();
    walk_again(p, d, &mut calls);
    calls.retain(|c| !c.starts_with("search:"));
    calls
}

#[test]
fn excluding_a_project_runs_every_stage_of_its_group_again_and_no_search() {
    for (quant, label, xl) in [
        ("lfq: false", "label free sample", ""),
        ("", "label free sample", ""),
        ("", "TMT126", ""),
        ("", "label free sample", DSSO),
    ] {
        let t = tempfile::tempdir().unwrap();
        let d = &std::fs::canonicalize(t.path()).unwrap();
        let sdrfs = projects(d, &["A", "B"], label, xl);
        let both =
            format!("io: {{database: db.fasta}}\nquant: {{{quant}}}\ncohort:\n  sdrfs:\n{sdrfs}");
        let first = planned(d, &both);
        assert_eq!(stages_run(&first, d).len(), first.units.len() - 2);
        assert_eq!(
            stages_run(&planned(d, &both), d),
            [""; 0],
            "{quant} {label}"
        );
        let one = planned(d, &format!("{both}  exclude: [B]\n"));
        let mut calls = Vec::new();
        let s = walk_again(&one, d, &mut calls);
        assert_eq!(
            s,
            Summary {
                ran: one.units.len() - 1,
                kept: 1
            },
            "{quant} {label}: {calls:?}"
        );
    }
}

#[test]
fn a_new_sample_in_an_sdrf_runs_the_tmt_finalize_again_and_keeps_the_rescoring() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let sdrfs = projects(d, &["A", "B"], "TMT126", "");
    let yaml = format!("io: {{database: db.fasta}}\ncohort:\n  sdrfs:\n{sdrfs}");
    stages_run(&planned(d, &yaml), d);
    let b = d.join("B.sdrf.tsv");
    let text = std::fs::read_to_string(&b).unwrap();
    std::fs::write(&b, text.replace("\ns\t", "\npooled reference\t")).unwrap();
    assert_eq!(stages_run(&planned(d, &yaml), d), ["tmt-finalize:tmt"]);
}

#[test]
fn a_dataset_group_runs_again_from_the_first_stage_a_change_reaches() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let sdrfs = projects(d, &["G", "H", "P"], "TMT126", "");
    let yaml = |candidate: &str, class: &str, end: &str| {
        format!(
            "io: {{database: db.fasta}}\ncohort:\n  fdr: dataset\n  candidate_fdr: {candidate}\n  \
             sdrfs:\n{sdrfs}  overrides:\n    - {{project: P, class: {class}}}\n{end}"
        )
    };
    let base = yaml("0.05", "phospho", "");
    for (change, changed) in [
        ("candidate_fdr", yaml("0.1", "phospho", "")),
        ("class", yaml("0.05", "ptyr", "")),
        ("exclude", yaml("0.05", "phospho", "  exclude: [H]\n")),
    ] {
        stages_run(&planned(d, &base), d);
        assert_eq!(stages_run(&planned(d, &base), d), [""; 0], "{change}");
        assert_eq!(
            stages_run(&planned(d, &changed), d),
            ["cohort-fdr:tmt", "tmt-finalize:tmt"],
            "{change}"
        );
    }
}

#[test]
fn a_stage_runs_again_when_a_file_it_read_was_written_again() {
    let t = tempfile::tempdir().unwrap();
    let d = &std::fs::canonicalize(t.path()).unwrap();
    let sdrfs = projects(d, &["A", "B"], "label free sample", "");
    let yaml = format!("io: {{database: db.fasta}}\ncohort:\n  sdrfs:\n{sdrfs}");
    let p = planned(d, &yaml);
    let every = stages_run(&p, d);
    assert_eq!(
        every,
        [
            "rescore:lfq",
            "library:lfq",
            "extract:lfq:A.A",
            "extract:lfq:B.B",
            "lfq-finalize:lfq"
        ]
    );
    for (written_by, again) in [
        ("search:B.B", &every[..]),
        ("rescore:lfq", &every[1..]),
        ("library:lfq", &every[2..]),
        ("extract:lfq:A.A", &every[4..]),
        ("lfq-finalize:lfq", &[]),
    ] {
        let u = p.units.iter().find(|u| u.id == written_by).unwrap();
        write_output(&d.join(&u.outputs[0]));
        assert_eq!(stages_run(&p, d), again, "an output of {written_by}");
    }
}

#[test]
fn searches_run_again_in_the_other_fdr_mode_run_every_stage_of_this_one_again() {
    for (mode, other) in [("pooled", "dataset"), ("dataset", "pooled")] {
        let t = tempfile::tempdir().unwrap();
        let d = &std::fs::canonicalize(t.path()).unwrap();
        let sdrfs = projects(d, &["A", "B"], "TMT126", "");
        let in_mode = |fdr: &str| {
            let yaml =
                format!("io: {{database: db.fasta}}\ncohort:\n  fdr: {fdr}\n  sdrfs:\n{sdrfs}");
            planned(d, &yaml)
        };
        let every = stages_run(&in_mode(mode), d);
        assert_eq!(stages_run(&in_mode(mode), d), [""; 0], "{mode}");
        for search in ["search:A.A", "search:B.B"] {
            std::fs::remove_file(d.join(marker(search))).unwrap();
        }
        stages_run(&in_mode(other), d);
        assert_eq!(stages_run(&in_mode(mode), d), every, "{mode}");
    }
}
