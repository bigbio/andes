//! Tests of the site margins against the other candidates of the same two peptides.

use super::*;

fn hit(pep: u32, pos: usize, score: f32, margin: Option<f32>) -> PeptideHit {
    PeptideHit {
        pep,
        site: xl::sites::LinkSite {
            pos,
            n_term: false,
            c_term: false,
        },
        form: xl::crosslinker::LinkForm::Intact,
        score,
        form_scores: Default::default(),
        n_sites: 1,
        site_margin: margin,
        gap_next: None,
        mass_err_ppm: 0.0,
        ms3: None,
    }
}

#[test]
fn a_tied_orientation_of_a_heterobifunctional_linker_places_no_site() {
    let (k_of_a, d_of_b) = (hit(1, 2, 30.0, None), hit(2, 5, 30.0, None));
    let (d_of_a, k_of_b) = (hit(1, 4, 30.0, None), hit(2, 1, 30.0, None));
    let (alpha, beta) = capped_by_alternatives(k_of_a, d_of_b, [(&d_of_a, &k_of_b)]);
    assert_eq!(
        (alpha.site_margin, beta.site_margin),
        (Some(0.0), Some(0.0))
    );
}

#[test]
fn an_orientation_the_spectrum_rejects_leaves_the_margins() {
    let (k_of_a, d_of_b) = (hit(1, 2, 30.0, None), hit(2, 5, 28.0, Some(9.0)));
    let (d_of_a, k_of_b) = (hit(1, 4, 21.0, None), hit(2, 1, 22.0, None));
    let (alpha, beta) = capped_by_alternatives(k_of_a, d_of_b, [(&d_of_a, &k_of_b)]);
    assert_eq!(
        (alpha.site_margin, beta.site_margin),
        (Some(9.0), Some(6.0))
    );
}

#[test]
fn the_same_sites_in_swapped_order_or_other_peptides_are_no_alternative() {
    let (a, b) = (hit(1, 2, 30.0, None), hit(2, 5, 30.0, None));
    let (swapped_b, swapped_a) = (hit(2, 5, 30.0, None), hit(1, 2, 30.0, None));
    let (other_a, other_b) = (hit(3, 1, 30.0, None), hit(2, 1, 30.0, None));
    let (alpha, beta) =
        capped_by_alternatives(a, b, [(&swapped_b, &swapped_a), (&other_a, &other_b)]);
    assert_eq!((alpha.site_margin, beta.site_margin), (None, None));
    let (x, y) = (hit(7, 2, 30.0, None), hit(7, 6, 30.0, None));
    let (y2, x2) = (hit(7, 6, 30.0, None), hit(7, 2, 30.0, None));
    let (alpha, beta) = capped_by_alternatives(x, y, [(&y2, &x2)]);
    assert_eq!(
        (alpha.site_margin, beta.site_margin),
        (None, None),
        "one peptide linked to itself, the positions swapped"
    );
}
