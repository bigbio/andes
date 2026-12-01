//! Tests of the cross-link CSM, residue-pair and protein-pair levels.

use super::*;
use xl::decoy::PairClass::{DD, TD, TT};
use xl::rollup::LinkClass::{Homotypic, Inter, InterAmbiguous, Intra};

type Row = (String, String, f64, PairClass, LinkClass);

fn row(rp: &str, ppi: &str, score: f64, class: PairClass, link: LinkClass) -> Row {
    (rp.to_string(), ppi.to_string(), score, class, link)
}

/// Nine target-target CSMs of `link`, each on its own residue and protein pair, all scored
/// above `score`, so a target at `score` has the class-wise q-value 2 / 10.
fn leaders(link: LinkClass, score: f64) -> Vec<Row> {
    (1..=9)
        .map(|k| {
            let rp = format!("L{k}:1 -- M{k}:2");
            let ppi = format!("L{k} -- M{k}");
            row(&rp, &ppi, score + k as f64, TT, link)
        })
        .collect()
}

fn levels(rows: &[Row]) -> Levels {
    let items = rows
        .iter()
        .map(|(rp, _, score, class, link)| Item {
            key: rp.clone(),
            score: *score,
            class: *class,
            link: *link,
            n_csms: 1,
        })
        .collect();
    let ppi = rows.iter().map(|r| r.1.clone()).collect();
    levels_of(items, ppi, (0..rows.len()).collect())
}

#[test]
fn a_residue_pair_takes_the_class_of_its_lowest_q_csm_not_its_highest_score() {
    let site = "P1:5 -- P1:5";
    let mut rows = vec![
        row(site, "P1 -- P1", 2.0, TT, Intra),
        row(site, "P1 -- P1", 50.0, TT, Homotypic),
        row("P2:3 -- P2:3", "P2 -- P2", 80.0, TD, Homotypic),
        row("P3:4 -- P3:4", "P3 -- P3", 70.0, DD, Homotypic),
    ];
    rows.extend(leaders(Intra, 2.0));
    let l = levels(&rows);
    assert!(
        l.csm_q[0] < l.csm_q[1],
        "the intra CSM leads most of its class, the homotypic one trails two decoys: {:?}",
        l.csm_q
    );
    let (g, q) =
        l.rp.iter()
            .zip(&l.rp_q)
            .find(|(g, _)| g.key == site)
            .unwrap();
    assert_eq!(
        (g.link, g.score, g.best, g.n_csms),
        (Intra, 2.0, 0, 2),
        "the pair score of the homotypic CSM is on another scale and does not decide"
    );
    assert_eq!(*q, l.csm_q[0]);
}

#[test]
fn a_protein_pair_whose_best_csm_is_a_near_copy_has_no_ppi_q_value() {
    let site = "P1:5 -- P2:9";
    let mut rows = vec![
        row(site, "P1 -- P2", 3.0, TT, InterAmbiguous),
        row(site, "P1 -- P2", 9.0, TT, Inter),
        row("P1:7 -- P5:2", "P1 -- P5", 10.0, TD, Inter),
        row("P1:8 -- P6:2", "P1 -- P6", 11.0, DD, Inter),
        row("P3:2 -- P4:6", "P3 -- P4", 12.0, TT, Inter),
    ];
    rows.extend(leaders(InterAmbiguous, 3.0));
    let l = levels(&rows);
    let rp = l.rp.iter().find(|g| g.key == site).unwrap();
    assert_eq!((rp.link, rp.score, rp.n_csms), (InterAmbiguous, 3.0, 2));
    let ppi_q = |key: &str| {
        l.ppi
            .iter()
            .zip(&l.ppi_q)
            .find(|(g, _)| g.key == key)
            .map(|(g, q)| (g.link, *q))
            .unwrap()
    };
    assert_eq!(
        ppi_q("P1 -- P2"),
        (InterAmbiguous, None),
        "protein-pair q-values cover inter-links only"
    );
    assert!(matches!(ppi_q("P3 -- P4"), (Inter, Some(_))));
}

#[test]
fn every_crosslink_pin_column_has_its_own_name() {
    let fixed = [
        "SpecId", "Label", "ScanNr", "ExpMass", "CalcMass", "FileName", "Peptide", "Proteins",
    ];
    let mut names: Vec<&str> = fixed.to_vec();
    names.extend(FEATURES);
    names.extend(crate::xl::fragments::FEATURES);
    names.extend(crate::xl::ms2::FEATURES);
    let n = names.len();
    names.sort_unstable();
    names.dedup();
    assert_eq!(names.len(), n);
    assert!(GAP_FEATURES.iter().all(|g| FEATURES.contains(g)));
}
