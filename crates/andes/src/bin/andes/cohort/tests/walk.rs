use super::*;
use crate::cohort::command::write_marker;
use crate::cohort::plan;
use crate::cohort::tests::{cfg, sdrf, write};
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
    let yaml = "io: {database: db.fasta}\nquant: {lfq: false}\ncohort:\n  sdrfs:\n    - {project: A, sdrf: a.sdrf.tsv}\n";
    let mut p = plan(&cfg(yaml), d).unwrap_or_else(|e| panic!("{:?}", e.errors));
    p.config = write(d, "c.yaml", yaml);
    p
}

/// Write a unit's outputs, its marker last, as a finished unit leaves them.
fn finish(u: &Unit, root: &Path) {
    let mark = marker(&u.id);
    for o in u.outputs.iter().filter(|o| **o != mark) {
        let p = root.join(o);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(p, "x").unwrap();
    }
    write_marker(&root.join(mark)).unwrap();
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
        finish(u, d);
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
        finish(u, d);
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
        finish(u, d);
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
