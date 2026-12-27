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
fn a_near_copy_inter_link_gets_no_q_value_at_any_level() {
    let mut rows = vec![
        row("P1:5 -- P2:9", "P1 -- P2", 30.0, TT, InterAmbiguous),
        row("P1:6 -- P2:9", "P1 -- P2", 29.0, TT, InterAmbiguous),
        row("P1:7 -- P5:2", "P1 -- P5", 1.0, TD, InterAmbiguous),
        row("P3:2 -- P4:6", "P3 -- P4", 12.0, TT, Inter),
        row("P3:3 -- P4:6", "P3 -- P4", 11.0, TT, Inter),
    ];
    rows.extend(leaders(InterAmbiguous, 20.0));
    let l = levels(&rows);
    for (it, q) in l.csm_items.iter().zip(&l.csm_q) {
        assert_eq!(
            q.is_some(),
            it.link == Inter,
            "{} {:?}: only the inter-links have a CSM q-value",
            it.key,
            it.link
        );
    }
    for (g, (q, q2)) in l.rp.iter().zip(l.rp_q.iter().zip(&l.rp_q2)) {
        assert_eq!(q.is_some(), g.link == Inter, "{}", g.key);
        assert!(g.link == Inter || q2.is_none(), "{}", g.key);
    }
    let ppi = |key: &str| {
        l.ppi
            .iter()
            .zip(&l.ppi_q)
            .find(|(g, _)| g.key == key)
            .map(|(g, q)| (g.link, g.n_csms, *q))
            .unwrap()
    };
    assert_eq!(ppi("P1 -- P2"), (InterAmbiguous, 2, None));
    assert!(matches!(ppi("P3 -- P4"), (Inter, 2, Some(_))));
}

#[test]
fn a_pair_that_also_holds_an_inter_link_is_led_by_it_and_keeps_its_q_value() {
    let site = "P1:5 -- P2:9";
    let mut rows = vec![
        row(site, "P1 -- P2", 30.0, TT, InterAmbiguous),
        row(site, "P1 -- P2", 9.0, TT, Inter),
        row("P1:7 -- P5:2", "P1 -- P5", 10.0, TD, Inter),
        row("P1:8 -- P6:2", "P1 -- P6", 11.0, DD, Inter),
        row("P3:2 -- P4:6", "P3 -- P4", 12.0, TT, Inter),
    ];
    rows.extend(leaders(InterAmbiguous, 3.0));
    let l = levels(&rows);
    let (rp, q, q2) =
        l.rp.iter()
            .zip(l.rp_q.iter().zip(&l.rp_q2))
            .find(|(g, _)| g.key == site)
            .map(|(g, (q, q2))| (g, *q, *q2))
            .unwrap();
    assert_eq!(
        (rp.link, rp.score, rp.best, rp.n_csms),
        (Inter, 9.0, 1, 2),
        "the near-copy CSM has no q-value and ranks last, whatever its score"
    );
    assert_eq!(q, l.csm_q[1]);
    assert!(q.is_some());
    assert_eq!(
        q2, None,
        "the near-copy CSM has no q-value, so the pair has one CSM with a q-value, not two"
    );
    let ppi_q = |key: &str| {
        l.ppi
            .iter()
            .zip(&l.ppi_q)
            .find(|(g, _)| g.key == key)
            .map(|(g, q)| (g.link, *q))
            .unwrap()
    };
    assert!(matches!(ppi_q("P1 -- P2"), (Inter, Some(_))));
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

#[test]
fn a_csm_without_a_model_score_gets_no_q_value_and_moves_no_other() {
    let mut scored: Vec<Row> = (0..100)
        .map(|k| {
            row(
                &format!("T{k}:1 -- U{k}:2"),
                "T -- U",
                100.0 + k as f64,
                TT,
                Intra,
            )
        })
        .collect();
    scored.extend((0..10).map(|k| {
        row(
            &format!("D{k}:1 -- E{k}:2"),
            "D -- E",
            100.5 + 10.0 * k as f64,
            TD,
            Intra,
        )
    }));
    let mut all = scored.clone();
    all.extend((0..5).map(|k| {
        row(
            &format!("N{k}:1 -- O{k}:2"),
            "N -- O",
            f64::NEG_INFINITY,
            DD,
            Intra,
        )
    }));
    all.push(row("V:1 -- W:2", "V -- W", f64::NEG_INFINITY, TT, Intra));
    let (alone, with) = (levels(&scored), levels(&all));
    assert_eq!(
        with.csm_q[..scored.len()],
        alone.csm_q[..],
        "rows without a score do not count in the class FDR"
    );
    assert!(
        with.csm_q[scored.len()..].iter().all(Option::is_none),
        "{:?}",
        &with.csm_q[scored.len()..]
    );
}

/// Nine target-target residue pairs of `link` with two CSMs each, and a target-decoy and a
/// decoy-decoy pair of two, all scored below 30.
fn min_two_population(link: LinkClass) -> Vec<Row> {
    let mut rows = Vec::new();
    for k in 0..9 {
        let rp = format!("A{k}:1 -- B{k}:2");
        let ppi = format!("A{k} -- B{k}");
        rows.push(row(&rp, &ppi, 10.0 + k as f64, TT, link));
        rows.push(row(&rp, &ppi, 9.0 + k as f64, TT, link));
    }
    for (rp, ppi, score, class) in [
        ("C:1 -- D:2", "C -- D", 12.5, TD),
        ("E:1 -- F:2", "E -- F", 11.5, DD),
    ] {
        rows.push(row(rp, ppi, score, class, link));
        rows.push(row(rp, ppi, score - 1.0, class, link));
    }
    rows
}

/// `lone` is a residue pair with one scored CSM of `link`; `extra` a second CSM of the same
/// residue pair that has no CSM q-value. The pair reports both CSMs but stays out of the
/// two-CSM population, and the other pairs' two-CSM q-values are those without `extra`.
fn assert_a_csm_without_q_value_does_not_count_towards_two(link: LinkClass, extra: Row) {
    let lone = "X:1 -- Y:2";
    let mut base = min_two_population(link);
    base.push(row(lone, "X -- Y", 50.0, TT, link));
    let mut all = base.clone();
    all.push(extra);
    let (without, with) = (levels(&base), levels(&all));
    assert!(with.csm_q[base.len()].is_none());
    let pair = |l: &Levels, key: &str| {
        l.rp.iter()
            .zip(l.rp_q.iter().zip(&l.rp_q2))
            .find(|(g, _)| g.key == key)
            .map(|(g, (q, q2))| (g.n_csms, *q, *q2))
            .unwrap()
    };
    assert_eq!(with.rp.len(), without.rp.len());
    for (g, q2) in without.rp.iter().zip(&without.rp_q2) {
        if g.key != lone {
            assert_eq!(pair(&with, &g.key).2, *q2, "{}", g.key);
        }
    }
    let (n, q, q2) = pair(&with, lone);
    assert_eq!(n, 2, "the reported total still counts every CSM");
    assert_eq!(q, pair(&without, lone).1);
    assert!(q.is_some());
    assert_eq!(q2, None, "one CSM with a q-value is not two");
}

#[test]
fn an_unscored_csm_does_not_make_a_residue_pair_one_of_two_csms() {
    assert_a_csm_without_q_value_does_not_count_towards_two(
        Intra,
        row("X:1 -- Y:2", "X -- Y", f64::NEG_INFINITY, TT, Intra),
    );
}

#[test]
fn a_near_copy_csm_does_not_make_a_residue_pair_one_of_two_csms() {
    assert_a_csm_without_q_value_does_not_count_towards_two(
        Inter,
        row("X:1 -- Y:2", "X -- Y", 60.0, TT, InterAmbiguous),
    );
}

#[test]
fn each_linker_gets_its_share_of_the_pooled_list_with_its_own_estimate() {
    let mut rows: Vec<(&str, PairClass, LinkClass, Option<f64>)> = Vec::new();
    rows.extend((0..1_200).map(|_| ("DSS", TT, Inter, Some(0.004))));
    rows.extend((0..30).map(|_| ("DSS", TD, Inter, Some(0.04))));
    rows.extend((0..7).map(|_| ("DSS", DD, Inter, Some(0.04))));
    rows.push(("DSS", TT, InterAmbiguous, None));
    rows.extend((0..50).map(|_| ("DSS-d4", TT, Homotypic, Some(0.03))));
    rows.push(("DSS-d4", TD, Homotypic, Some(0.03)));
    rows.push(("DSS-d4", TT, Intra, None));
    let lines = linker_lines(rows.into_iter());
    assert_eq!(
        lines,
        vec![
            "CSM DSS: inter q<=5%: TT 1,200 TD 30 DD 7 (est. FDR 2.0%, 24 of 1,200); \
             inter q<=1%: TT 1,200 TD 0 DD 0 (est. FDR 0.2%, 2 of 1,200)"
                .to_string(),
            "CSM DSS-d4: intra q<=5%: TT 0 TD 0 DD 0; intra q<=1%: TT 0 TD 0 DD 0; \
             homotypic q<=5%: TT 50 TD 1 DD 0 (est. FDR 4.0%, 2 of 50); \
             homotypic q<=1%: TT 0 TD 0 DD 0"
                .to_string(),
        ]
    );
}

#[test]
fn a_linker_with_only_near_copy_csms_gets_no_line() {
    let rows = [("DSS", TT, InterAmbiguous, None::<f64>)];
    assert!(linker_lines(rows.into_iter()).is_empty());
}

fn two_linker_levels() -> Levels {
    let mut rows = leaders(Inter, 10.0);
    rows.push(row("A:1 -- B:2", "A -- B", 9.5, TT, Inter));
    rows.push(row("C:1 -- D:2", "C -- D", 1.0, TD, Inter));
    levels(&rows)
}

#[test]
fn the_level_lines_are_the_logged_text() {
    let l = two_linker_levels();
    let lines = levels_lines(&l);
    assert_eq!(lines.len(), 4);
    assert_eq!(
        lines[0],
        "CSM: inter all: TT 10 TD 1 DD 0; inter q<=5%: TT 0 TD 0 DD 0; \
         inter q<=1%: TT 0 TD 0 DD 0"
    );
    assert!(lines[1].starts_with("residue pair: inter all: TT 10 TD 1 DD 0"));
    assert!(lines[2].starts_with("residue pair (>=2 CSMs with a q-value): "));
    assert!(lines[3].starts_with("protein pair (inter only): inter all: TT 10 TD 1 DD 0"));
}

#[test]
fn the_statistics_section_holds_the_levels_then_the_linkers() {
    let l = two_linker_levels();
    let single = fdr_section(&l, &[]);
    let expected: String = levels_lines(&l)
        .iter()
        .map(|line| format!("  {line}\n"))
        .collect();
    assert_eq!(
        single,
        format!("──────── Cross-link FDR ────────\n{expected}"),
        "a one-linker search has no per-linker lines"
    );
    let linkers = vec!["CSM DSS: x".to_string(), "CSM DSS-d4: y".to_string()];
    let both = fdr_section(&l, &linkers);
    assert!(both.starts_with(&single));
    let rest: Vec<&str> = both[single.len()..].lines().collect();
    assert_eq!(&rest[..2], &["  CSM DSS: x", "  CSM DSS-d4: y"]);
    assert!(rest[2].starts_with("  per-linker estimate: (max(TD - DD, DD) + 1) / TT"));
    assert_eq!(rest.len(), 3);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("run.statistics.log");
    write_fdr_statistics(&path, &l, &linkers).unwrap();
    assert_eq!(std::fs::read_to_string(&path).unwrap(), both);
}

#[test]
fn a_match_names_the_proteins_of_its_own_kind_and_never_none() {
    let is_decoy = |a: &str| a.starts_with("rev_");
    let both = || [(3_u32, "P1"), (0, "rev_P9")].into_iter();
    assert_eq!(accessions_of(both(), false, is_decoy), vec![(3, "P1")]);
    assert_eq!(accessions_of(both(), true, is_decoy), vec![(0, "rev_P9")]);
    let decoys_only = || [(0_u32, "rev_P9")].into_iter();
    assert_eq!(
        accessions_of(decoys_only(), false, is_decoy),
        vec![(0, "rev_P9")]
    );
}

#[test]
fn a_match_names_only_the_proteins_that_can_carry_its_link() {
    use model::amino_acid::AminoAcid;
    use model::peptide::Peptide;
    use search::candidates::Candidate;
    let names = ["P0", "P1", "rev_P9", "rev_P10"];
    let cand = |seq: &[u8], protein: usize, start: usize, n_term: bool, c_term: bool| Candidate {
        peptide: Peptide::new(
            seq.iter()
                .map(|&r| AminoAcid::standard(r).unwrap())
                .collect(),
            b'K',
            b'A',
        ),
        protein_index: protein,
        start_offset_in_protein: start,
        is_decoy: false,
        is_protein_n_term: n_term,
        is_protein_c_term: c_term,
    };
    let named = |cands: Vec<Candidate>| {
        let t = XlCandidates::from_candidates_with(cands, &Crosslinker::dsso(), |c| {
            names[c.protein_index].starts_with("rev_")
        });
        assert_eq!(t.peptides().len(), 1);
        let p = t.peptides()[0].clone();
        let at = move |pick: &dyn Fn(&LinkSite) -> bool| -> Vec<(u32, &'static str)> {
            let site = p.sites.iter().find(|s| pick(s)).unwrap();
            site_accessions(
                &p,
                site,
                |pi| names.get(pi as usize).copied(),
                |a| a.starts_with("rev_"),
            )
        };
        at
    };
    let lakmr = named(vec![
        cand(b"LAKMR", 1, 7, false, false),
        cand(b"LAKMR", 2, 0, true, false),
        cand(b"LAKMR", 3, 5, false, false),
    ]);
    assert_eq!(
        lakmr(&|s| s.n_term),
        vec![(0, "rev_P9")],
        "only rev_P9 starts with the peptide, so only it can hold the N-terminal link"
    );
    assert_eq!(lakmr(&|s| !s.n_term), vec![(7, "P1")]);
    let akllk = named(vec![
        cand(b"AKLLK", 0, 20, false, true),
        cand(b"AKLLK", 1, 7, false, false),
    ]);
    assert_eq!(
        akllk(&|s| s.pos == 4),
        vec![(20, "P0")],
        "only P0 ends with the peptide, so only it can hold a link at its last lysine"
    );
    assert_eq!(akllk(&|s| s.pos == 1), vec![(20, "P0"), (7, "P1")]);
}
