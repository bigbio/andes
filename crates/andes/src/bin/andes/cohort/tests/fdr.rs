use super::*;
use crate::cohort::tests::tmt_projects;
use crate::cohort::Plan;

use std::path::Path;

const HEADER: &str = "PSMId\tfilename\tcharge\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds";
const GLOBAL: &str = r#"variable_mods: "Oxidation (M)""#;
const GG: &str = r#"variable_mods: "Oxidation (M), GG (K)""#;
const ACETYL: &str = r#"variable_mods: "Oxidation (M), Acetyl (K)""#;
const ITRAQ: &str = r#"fixed_mods: "Carbamidomethyl (C), iTRAQ4plex (N-term), iTRAQ4plex (K)", variable_mods: "Oxidation (M)""#;
const TMTPRO: &str = r#"fixed_mods: "Carbamidomethyl (C), TMTpro (N-term), TMTpro (K)", variable_mods: "Oxidation (M)""#;

/// A peptide sequence per index, from residues that do not fold (no I or L).
fn seq(i: usize) -> String {
    const AA: &[u8] = b"ACDEFGHMNPQRSTVWY";
    let mut s = String::from("PEP");
    let mut k = i;
    loop {
        s.push(AA[k % AA.len()] as char);
        k /= AA.len();
        if k == 0 {
            break;
        }
    }
    s.push('R');
    s
}

/// One result row: `(psm id, own q, pep, score, peptide)`.
type Row<'a> = (String, f64, f64, f64, String);

fn write_rows(path: &Path, rows: &[Row]) {
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    let mut s = String::from(HEADER);
    for (id, q, pep, score, peptide) in rows {
        s.push_str(&format!(
            "\n{id}\tf.raw\t2\t{score}\t{q}\t{pep}\t{peptide}\tsp|P1|A_HUMAN\tsp|P2|B_HUMAN"
        ));
    }
    s.push('\n');
    std::fs::write(path, s).unwrap();
}

fn row(run: &str, n: usize, q: f64, pep: f64, peptide: &str) -> Row<'static> {
    (format!("{run}/scan={n}"), q, pep, 1.0, format!("K.{peptide}.L"))
}

/// Writes each project's rescored files under `root` and runs the cohort FDR.
fn run(
    plan: &Plan,
    root: &Path,
    files: &[(&str, Vec<Row>, Vec<Row>)],
    fdr: f64,
) -> Result<Vec<SummaryRow>, String> {
    for (p, t, d) in files {
        write_rows(&root.join(format!("groups/tmt/{p}/{p}.target.psms.txt")), t);
        write_rows(&root.join(format!("groups/tmt/{p}/{p}.decoy.psms.txt")), d);
    }
    cohort_fdr(plan, "tmt", root, fdr)
}

fn read(path: &Path) -> Vec<Vec<String>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn q_of(root: &Path, project: &str, peptide: &str) -> f64 {
    let rows = read(&root.join(format!("groups/tmt/{project}/{project}.cohort.target.psms.txt")));
    let r = rows
        .iter()
        .find(|r| r[6] == format!("K.{peptide}.L"))
        .unwrap_or_else(|| panic!("{peptide} not in {project}"));
    r[4].parse().unwrap()
}

#[test]
fn best_pep_per_peptidoform_across_projects() {
    let (_t, p) = tmt_projects(
        &[("G1", GLOBAL, &["a.raw"]), ("G2", GLOBAL, &["b.raw"])],
        "  fdr: dataset\n",
    );
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let mut g1: Vec<Row> = (0..20)
        .map(|i| row("a", i, 0.001, 1e-6 * 10f64.powf(i as f64 * 4.0 / 19.0), &seq(i)))
        .collect();
    g1[0].2 = 1e-6;
    let g2 = vec![row("b", 1, 0.001, 1e-3, &seq(0))];
    let decoy = vec![row("a", 99, 0.001, 1.2e-3, "DECQYR")];
    let s = run(&p, root.path(), &[("G1", g1, decoy), ("G2", g2, vec![])], 0.01).unwrap();
    let r = root.path();
    for i in 0..15 {
        assert!((q_of(r, "G1", &seq(i)) - 1.0 / 15.0).abs() < 1e-12, "{i}");
    }
    for i in 15..20 {
        assert!((q_of(r, "G1", &seq(i)) - 2.0 / 20.0).abs() < 1e-12, "{i}");
    }
    assert!((q_of(r, "G2", &seq(0)) - 1.0 / 15.0).abs() < 1e-12, "the peptidoform's q, from its best PEP");
    let global = s.iter().find(|x| x.class == "global").unwrap();
    assert_eq!((global.target_peptidoforms, global.decoy_peptidoforms), (20, 1));
    assert_eq!(global.projects, 2);
}

#[test]
fn peptide_q_counts_each_peptidoform_once() {
    let c = |key: u32, decoy: bool, pep: f64| Candidate { subgroup: 0, key, decoy, pep };
    let q = peptide_q(&[c(0, false, 1e-6), c(0, false, 1e-3), c(1, false, 1e-5), c(2, true, 1e-4)]);
    assert_eq!(q.len(), 3);
    assert!((q[&(0, 0, false)] - 0.5).abs() < 1e-12, "(0+1)/2 made monotone");
}

#[test]
fn labelled_forms_of_one_peptide_are_one_key() {
    let (_t, p) = tmt_projects(&[("I", ITRAQ, &["a.raw"]), ("T", TMTPRO, &["b.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let i = vec![row("a", 1, 0.001, 1e-6, "A+144.10206SPEK+144.10206")];
    let t = vec![row("b", 1, 0.001, 1e-6, "A+304.20715SPEK+304.20715")];
    let s = run(&p, root.path(), &[("I", i, vec![]), ("T", t, vec![])], 0.01).unwrap();
    assert_eq!(s.iter().find(|x| x.class == "global").unwrap().target_peptidoforms, 1);
}

#[test]
fn classes_do_not_share_keys() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["a.raw"]), ("U", GG, &["b.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let g = vec![row("a", 1, 0.001, 1e-6, "PEPMR")];
    let u = vec![row("b", 1, 0.001, 1e-6, "PEPMR")];
    let s = run(&p, root.path(), &[("G", g, vec![]), ("U", u, vec![])], 0.01).unwrap();
    let n = |c: &str, sub: &str| {
        s.iter()
            .find(|x| x.class == c && x.subgroup == sub)
            .map(|x| x.target_peptidoforms)
            .unwrap_or(0)
    };
    assert_eq!(n("global", "unmodified"), 1);
    assert_eq!(n("ubiquityl", "unmodified"), 1);
}

#[test]
fn modified_and_unmodified_subgroups_are_separate() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["g.raw"]), ("U", GG, &["b.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let mut t: Vec<Row> = (0..10)
        .map(|i| row("b", i, 0.001, 1e-6, &format!("{}K+114.04293R", seq(i).trim_end_matches('R'))))
        .collect();
    t.extend((10..20).map(|i| row("b", i, 0.001, 1e-4, &seq(i))));
    let d: Vec<Row> = (0..5).map(|i| row("b", 100 + i, 0.001, 1e-5, &format!("DEC{}R", seq(i)))).collect();
    run(&p, root.path(), &[("G", vec![], vec![]), ("U", t, d)], 0.01).unwrap();
    let modified = format!("{}K+114.04293R", seq(0).trim_end_matches('R'));
    assert!((q_of(root.path(), "U", &modified) - 0.1).abs() < 1e-12, "1/10: no decoy among modified");
    assert!(q_of(root.path(), "U", &seq(10)) > 0.4, "unmodified ranked under 5 decoys");
}

#[test]
fn cohort_rows_keep_the_pool_and_take_the_larger_q() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["a.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let mut r1 = row("a", 1, 0.002, 1e-4, "PEPTMR");
    r1.3 = 2.5;
    let r2 = row("a", 2, 0.06, 1e-5, "PEPTWR");
    run(&p, root.path(), &[("G", vec![r1, r2], vec![])], 0.01).unwrap();
    let path = root.path().join("groups/tmt/G/G.cohort.target.psms.txt");
    let text = std::fs::read_to_string(&path).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], HEADER);
    assert_eq!(lines.len(), 2, "r2 is outside the candidate pool: {text}");
    let f: Vec<&str> = lines[1].split('\t').collect();
    assert!((f[3].parse::<f64>().unwrap() - (4.0 + 2.5e-6)).abs() < 1e-9, "{}", f[3]);
    let q: f64 = f[4].parse().unwrap();
    assert!((q - 1.0).abs() < 1e-12, "max(own 0.002, peptide (0+1)/1)");
    assert_eq!(
        [f[0], f[1], f[2], f[5], f[6], f[7], f[8]],
        ["a/scan=1", "f.raw", "2", "0.0001", "K.PEPTMR.L", "sp|P1|A_HUMAN", "sp|P2|B_HUMAN"],
        "every other column kept byte for byte"
    );
}

#[test]
fn the_rows_of_packed_files_are_read_with_their_runs_modifications() {
    for (files, named) in [
        (["a.mzML.gz", "b.mzML.gz"], ["a.mzML", "b.mzML"]),
        (["a.d.zip", "b.d.zip"], ["a", "b"]),
    ] {
        let (_t, p) = tmt_projects(&[("G", GLOBAL, &files)], "  fdr: dataset\n");
        let mut p = p.unwrap();
        p.runs[1].mods.variable.push("Acetyl (K)".into());
        let root = tempfile::tempdir().unwrap();
        let t = vec![
            row(named[0], 1, 0.001, 1e-6, "PEPMR"),
            row(named[1], 1, 0.001, 1e-6, "PEPK+42.01057R"),
        ];
        let s = run(&p, root.path(), &[("G", t, vec![])], 0.01).unwrap();
        let found: usize = s.iter().map(|x| x.target_peptidoforms).sum();
        assert_eq!(found, 2, "{files:?}");
    }
}

#[test]
fn empty_project_writes_header_only_files() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["a.raw"]), ("E", GLOBAL, &["e.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let g = vec![row("a", 1, 0.001, 1e-6, "PEPMR")];
    run(&p, root.path(), &[("G", g, vec![]), ("E", vec![], vec![])], 0.01).unwrap();
    for f in ["E.cohort.target.psms.txt", "E.cohort.decoy.psms.txt"] {
        let text = std::fs::read_to_string(root.path().join("groups/tmt/E").join(f)).unwrap();
        assert_eq!(text.lines().collect::<Vec<_>>(), [HEADER]);
    }
}

#[test]
fn few_decoys_warn_but_compute() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["g.raw"]), ("A", ACETYL, &["b.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let t: Vec<Row> = (0..10).map(|i| row("b", i, 0.001, 1e-6 * (i + 1) as f64, &seq(i))).collect();
    let d: Vec<Row> = (0..3).map(|i| row("b", 50 + i, 0.001, 1e-3, &format!("DEC{}R", seq(i)))).collect();
    let s = run(&p, root.path(), &[("G", vec![], vec![]), ("A", t, d)], 0.01).unwrap();
    let r = s.iter().find(|x| x.class == "acetyl" && x.subgroup == "unmodified").unwrap();
    assert_eq!((r.target_peptidoforms, r.decoy_peptidoforms), (10, 3));
    let rows = read(&root.path().join("groups/tmt/A/A.cohort.target.psms.txt"));
    assert_eq!(rows.len(), 10);
    assert!(rows.iter().all(|r| r[4].parse::<f64>().is_ok()));
    let tsv = std::fs::read_to_string(root.path().join("groups/tmt/tmt.cohort.fdr.tsv")).unwrap();
    assert!(tsv.starts_with("class\tsubgroup\tprojects\ttarget_peptidoforms\tdecoy_peptidoforms\taccepted_targets\taccepted_decoys\n"), "{tsv}");
    assert!(tsv.contains("acetyl\tunmodified\t1\t10\t3\t"), "{tsv}");
}

#[test]
fn an_unexplained_peptide_is_an_error_naming_the_file() {
    let (_t, p) = tmt_projects(&[("G", GLOBAL, &["a.raw"])], "  fdr: dataset\n");
    let p = p.unwrap();
    let root = tempfile::tempdir().unwrap();
    let g = vec![row("a", 1, 0.001, 1e-6, "PEP+12.34500MR")];
    let e = run(&p, root.path(), &[("G", g, vec![])], 0.01).unwrap_err();
    assert!(e.contains("G.target.psms.txt") && e.contains("+12.34500"), "{e}");
}
