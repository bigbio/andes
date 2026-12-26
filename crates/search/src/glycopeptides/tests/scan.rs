//! Unit tests of the score spread over a spectrum's accepted glycopeptide winners.

use super::{winner_spread, CheapWinner};

fn winner(slot: usize, score: f32) -> ((u32, u64), CheapWinner) {
    (
        (slot as u32, 0),
        CheapWinner {
            bb_hit_idx: 0,
            cand_slot: slot,
            z: 2,
            isotope_offset: 0,
            rank: score,
            score,
            edge: 0,
            cand_residue_mass: 0.0,
        },
    )
}

#[test]
fn a_glycopeptide_another_winner_outscores_has_no_lead() {
    let spread = winner_spread(&[winner(0, 20.0), winner(1, 32.0), winner(2, 25.0)]);
    assert_eq!(spread.leads(32.0), (7.0, 7.0));
    assert_eq!(spread.leads(25.0), (0.0, 0.0));
    assert_eq!(spread.leads(20.0), (0.0, 0.0));
}
