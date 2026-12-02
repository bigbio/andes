//! Tests of the cross-link CSM rows: a match carries the q-values of its residue pair and
//! protein pair only when it is itself eligible for them.

use xl::decoy::PairClass::TT;
use xl::rollup::Item;
use xl::rollup::LinkClass::{Inter, InterAmbiguous, Intra};

use super::*;
use crate::xl::fdr::levels_of;

fn item(key: &str, score: f64, link: LinkClass) -> Item {
    Item {
        key: key.to_string(),
        score,
        class: TT,
        link,
        n_csms: 1,
    }
}

#[test]
fn a_match_without_its_own_q_value_gets_no_pair_q_value_from_an_eligible_match_of_its_pair() {
    let site = "P1:5 -- P2:9";
    let mut items = vec![
        item(site, 9.0, Inter),
        item(site, 30.0, InterAmbiguous),
        item("P1:3 -- P1:8", 8.0, Intra),
    ];
    let mut ppi = vec![
        "P1 -- P2".to_string(),
        "P1 -- P2".to_string(),
        "P1 -- P2".to_string(),
    ];
    for k in 1..=9 {
        items.push(item(
            &format!("L{k}:1 -- M{k}:2"),
            10.0 + f64::from(k),
            Inter,
        ));
        ppi.push(format!("L{k} -- M{k}"));
        items.push(item(
            &format!("N{k}:1 -- N{k}:5"),
            10.0 + f64::from(k),
            Intra,
        ));
        ppi.push(format!("N{k} -- N{k}"));
    }
    let n = items.len();
    let links: Vec<LinkClass> = items.iter().map(|it| it.link).collect();
    let l = levels_of(items, ppi, (0..n).collect());
    let pair_q = PairQ::of(&l);
    let of = |i: usize, rp: &str| pair_q.of_match(rp, "P1 -- P2", l.csm_q[i], links[i]);

    let (rp, ppi) = of(0, site);
    assert!(
        l.csm_q[0].is_some(),
        "the eligible inter match has a q-value"
    );
    assert!(rp.is_some() && ppi.is_some(), "{rp:?} {ppi:?}");

    assert_eq!(l.csm_q[1], None, "the near copy has no q-value of its own");
    assert!(
        l.rp.iter()
            .zip(&l.rp_q)
            .any(|(g, q)| g.key == site && q.is_some()),
        "its residue pair has a q-value through the eligible match"
    );
    assert_eq!(of(1, site), (None, None));

    assert!(l.csm_q[2].is_some(), "the intra match is scored");
    let (rp, ppi) = of(2, "P1:3 -- P1:8");
    assert!(rp.is_some());
    assert_eq!(
        ppi, None,
        "an intra match gets no protein-pair q-value, even under an inter pair's key"
    );
}
