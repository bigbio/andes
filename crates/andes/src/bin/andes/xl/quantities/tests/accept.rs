//! Tests of reading the q-values of `andes cohort xl-fdr`.

use super::*;

fn write_protein_pairs(base: &Path, rows: &str) {
    std::fs::write(
        with_suffix(base, ".xl.ppi.tsv"),
        format!("protein_pair\tclass\tlink\tscore\tq_value\n{rows}"),
    )
    .expect("written");
}

#[test]
fn only_target_rows_give_q_values() {
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("cohort");
    std::fs::write(
        with_suffix(&base, ".xl.residue_pairs.tsv"),
        "residue_pair\tclass\tscore\tq_value\nP:2 -- P:9\tTT\t9.1\t0.004\nP:3 -- rev_P:9\tTD\t8.0\t0.004\n\
         P:5 -- P:9\tTT\t1.0\tNA\n",
    )
    .expect("written");
    std::fs::write(
        with_suffix(&base, ".xl.tsv"),
        "spectrum\tscan\tclass\tq_value\nrun1.17.17.3\t17\tTT\t0.01\nrun1.18.18.3\t18\tDD\t0.5\n",
    )
    .expect("written");
    write_protein_pairs(
        &base,
        "P -- Q\tTT\tinter\t9.1\t0.002\nP -- rev_Q\tTD\tinter\t8.0\t0.002\n\
         P -- R\tTT\tinter\t1.0\tNA\n",
    );
    let cohort = CohortFdr::read(&base).expect("read");
    assert_eq!(cohort.residue_pairs.len(), 1);
    assert_eq!(cohort.residue_pairs.get("P:2 -- P:9"), Some(&0.004));
    assert_eq!(cohort.matches.len(), 1);
    assert_eq!(cohort.matches.get("run1.17.17.3"), Some(&0.01));
    assert_eq!(cohort.protein_pairs.len(), 1);
    assert_eq!(cohort.protein_pairs.get("P -- Q"), Some(&0.002));
}

#[test]
fn a_table_that_is_not_of_the_cohort_fdr_is_an_error_that_names_it() {
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("cohort");
    let missing = CohortFdr::read(&base).err().expect("no file");
    assert!(
        missing.contains("--xl-cohort-fdr") && missing.contains("cohort.xl.residue_pairs.tsv"),
        "{missing}"
    );
    std::fs::write(with_suffix(&base, ".xl.residue_pairs.tsv"), "a\tb\n1\t2\n").expect("written");
    let wrong = CohortFdr::read(&base).err().expect("wrong table");
    assert!(wrong.contains("`residue_pair` column"), "{wrong}");
}

#[test]
fn a_spectrum_that_the_cohort_lists_twice_is_an_error_and_not_the_last_q_value() {
    let dir = tempfile::tempdir().expect("tempdir");
    let base = dir.path().join("cohort");
    std::fs::write(
        with_suffix(&base, ".xl.residue_pairs.tsv"),
        "residue_pair\tclass\tscore\tq_value\nP:2 -- P:9\tTT\t9.1\t0.004\n",
    )
    .expect("written");
    write_protein_pairs(&base, "");
    std::fs::write(
        with_suffix(&base, ".xl.tsv"),
        "spectrum\tscan\tclass\tq_value\nsample/scan=42\t42\tTT\t0.2\n\
         sample/scan=43\t43\tTT\t0.01\nsample/scan=42\t42\tTT\t0.001\n",
    )
    .expect("written");
    let e = CohortFdr::read(&base).err().expect("ambiguous");
    assert!(e.contains("`sample/scan=42` more than once"), "{e}");
    assert!(
        e.contains("two runs of the cohort list have the same name"),
        "{e}"
    );
    std::fs::write(
        with_suffix(&base, ".xl.tsv"),
        "spectrum\tscan\tclass\tq_value\nsample/scan=42\t42\tTD\t0.2\n\
         sample/scan=42\t42\tTT\t0.001\n",
    )
    .expect("written");
    assert!(
        CohortFdr::read(&base).is_err(),
        "a decoy row with the title of a target row is the same collision"
    );
}

#[test]
fn a_search_gives_its_target_inter_protein_pairs_their_q_value() {
    use xl::rollup::{Item, LinkClass};
    let mut rows = vec![
        (
            "P1:5 -- P2:9",
            "P1 -- P2",
            30.0,
            PairClass::TT,
            LinkClass::Inter,
        ),
        (
            "P1:3 -- P1:8",
            "P1 -- P1",
            30.0,
            PairClass::TT,
            LinkClass::Intra,
        ),
        (
            "P1:7 -- rev_P3:2",
            "P1 -- rev_P3",
            25.0,
            PairClass::TD,
            LinkClass::Inter,
        ),
    ];
    let leaders: Vec<(String, String)> = (1..=9)
        .map(|k| (format!("L{k}:1 -- M{k}:2"), format!("L{k} -- M{k}")))
        .collect();
    for (k, (rp, ppi)) in leaders.iter().enumerate() {
        rows.push((
            rp.as_str(),
            ppi.as_str(),
            40.0 + k as f64,
            PairClass::TT,
            LinkClass::Inter,
        ));
    }
    let items = rows
        .iter()
        .map(|&(key, _, score, class, link)| Item {
            key: key.to_string(),
            score,
            class,
            link,
            n_csms: 1,
        })
        .collect();
    let ppi = rows.iter().map(|r| r.1.to_string()).collect();
    let levels = crate::xl::fdr::levels_of(items, ppi, (0..rows.len()).collect());
    let decoy_has_q = levels
        .ppi
        .iter()
        .zip(&levels.ppi_q)
        .any(|(g, q)| g.class == PairClass::TD && q.is_some());
    assert!(
        decoy_has_q,
        "the decoy protein pair has a q-value to leave out"
    );
    let q = own_protein_pair_qvalues(&levels);
    assert!(q.contains_key("P1 -- P2"));
    assert!(
        !q.contains_key("P1 -- rev_P3"),
        "a decoy protein pair is not a target"
    );
    assert!(
        !q.contains_key("P1 -- P1"),
        "an intra-link has no protein-pair q-value"
    );
    assert_eq!(q.len(), 10);
}
