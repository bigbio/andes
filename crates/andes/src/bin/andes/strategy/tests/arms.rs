use super::*;

fn row(scan: usize, q: f64, is_target: bool, peptide: &str) -> ArmRow {
    ArmRow {
        scan,
        q,
        is_target,
        peptide: peptide.to_string(),
        error_ppm: 1.0,
        accept_q: 0.0,
    }
}

fn clean_targets(n: usize) -> Vec<ArmRow> {
    (0..n)
        .map(|i| row(100 + i, 0.001 + i as f64 * 0.00002, true, "K.SAMPLER.A"))
        .collect()
}

#[test]
fn the_winner_of_a_scan_is_its_lowest_q_row_over_all_arms() {
    let a = [
        row(1, 0.02, true, "K.PEPTIDEK.A"),
        row(2, 0.001, true, "K.AAAK.A"),
    ];
    let b = [
        row(1, 0.004, true, "K.PEPTIDEK.A"),
        row(2, 0.3, false, "K.KAAA.A"),
    ];
    let w = winners(&[&a, &b]);
    assert_eq!(w.len(), 2);
    assert_eq!((w[0].scan, w[0].arm, w[0].q), (1, 1, 0.004));
    assert_eq!((w[1].scan, w[1].arm, w[1].q), (2, 0, 0.001));
    assert!(w.iter().all(|w| !w.conflict));
}

#[test]
fn a_decoy_wins_a_tie_in_q_against_a_target() {
    let a = [row(7, 0.5, true, "K.PEPTIDEK.A")];
    let b = [row(7, 0.5, false, "K.KEDITPEP.A")];
    let w = winners(&[&a, &b]);
    assert_eq!(w.len(), 1);
    assert!(!w[0].is_target);
    assert_eq!(w[0].arm, 1);
    let w = winners(&[&b, &a]);
    assert!(!w[0].is_target);
    assert_eq!(w[0].arm, 0);
}

#[test]
fn a_sequence_conflict_keeps_its_lowest_q_winner_and_is_counted() {
    let mut a = clean_targets(150);
    a.push(row(1, 0.0005, true, "K.PEPTIDEK.A"));
    let conflicting = [row(1, 0.01, true, "K.OTHERSEQK.A")];
    let w = winners(&[&a, &conflicting]);
    let flagged: Vec<(usize, usize)> = w
        .iter()
        .filter(|w| w.conflict)
        .map(|w| (w.scan, w.arm))
        .collect();
    assert_eq!(flagged, [(1, 0)]);
    let s = select(&[&a, &conflicting], 0.01);
    assert_eq!(s.conflicts, 1);
    assert_eq!(s.accepted, 151, "the conflict winner is accepted");

    let distant = [row(1, 0.2, true, "K.OTHERSEQK.A")];
    let s = select(&[&a, &distant], 0.01);
    assert_eq!(s.conflicts, 0);
    assert_eq!(s.accepted, 151);
}

#[test]
fn a_decoy_row_of_another_arm_is_a_competing_explanation() {
    let a = [row(3, 0.001, true, "K.PEPTIDEK.A")];
    let b = [row(3, 0.04, false, "K.KEDITPEP.A")];
    let w = winners(&[&a, &b]);
    assert!(w[0].conflict && w[0].is_target);
}

#[test]
fn rows_of_the_winning_arm_do_not_conflict_with_the_winner() {
    let a = [
        row(3, 0.001, true, "K.PEPTIDEK.A"),
        row(3, 0.01, true, "K.OTHERSEQK.A"),
    ];
    let w = winners(&[&a]);
    assert!(!w[0].conflict);
}

#[test]
fn the_estimated_fdr_is_monotone_and_counts_decoys_plus_one() {
    let labels = [
        true, true, false, true, true, true, false, false, true, true,
    ];
    let f = fdr_hat(&labels);
    assert_eq!(f.len(), labels.len());
    assert!(f.windows(2).all(|w| w[0] <= w[1]));
    assert_eq!(f[9], 4.0 / 7.0);
    assert_eq!(f[0], 2.0 / 5.0);
    assert!(fdr_hat(&[]).is_empty());
    assert_eq!(fdr_hat(&[false]), [2.0]);
}

#[test]
fn i_and_l_are_the_same_residue() {
    let a = [row(5, 0.001, true, "K.PEPTIDEK.A")];
    let b = [row(5, 0.01, true, "K.PEPTLDEK.A")];
    assert!(!winners(&[&a, &b])[0].conflict);
    assert_eq!(sequence("K.LIVE.R"), "LLVE");
}

#[test]
fn a_modification_only_difference_is_not_a_conflict() {
    let a = [row(6, 0.001, true, "K.PEPM+15.99491TIDEK.A")];
    let b = [
        row(6, 0.01, true, "K.PEPMTIDEK.A"),
        row(6, 0.02, true, "K.PEPM[+15.995]TIDEK.A"),
        row(6, 0.03, true, "-.+229.16293PEPMTIDEK+229.16293.A"),
    ];
    assert!(!winners(&[&a, &b])[0].conflict);
    let s = select(&[&a, &b], 0.01);
    assert_eq!(s.conflicts, 0);
}

#[test]
fn the_sequence_drops_flanks_masses_and_brackets() {
    assert_eq!(sequence("K.SATS+79.96633K.S"), "SATSK");
    assert_eq!(sequence("-.MS[UNIMOD:21]ATK.-"), "MSATK");
    assert_eq!(sequence("AK+42.01057GK"), "AKGK");
}

#[test]
fn an_arm_is_kept_only_when_it_adds_half_a_percent() {
    let sel = |accepted| Selection {
        accepted,
        conflicts: 3,
        errors_ppm: Vec::new(),
    };
    let s = step(1000, 900, &sel(1004));
    assert_eq!(s.added, 4);
    assert!(!s.kept);
    let s = step(1000, 900, &sel(1005));
    assert!(s.kept);
    assert_eq!(s.vs_previous, 0.005);
    assert_eq!(s.vs_base, 105.0 / 900.0);
    assert_eq!(s.conflicts, 3);
    let s = step(1000, 1000, &sel(990));
    assert_eq!(s.added, -10);
    assert!(!s.kept);
    assert!(step(0, 0, &sel(5)).kept);
    assert!(!step(0, 0, &sel(0)).kept);
}

#[test]
fn the_selection_reports_the_absolute_error_of_accepted_targets_only() {
    let mut a = clean_targets(150);
    for (i, r) in a.iter_mut().enumerate() {
        r.error_ppm = if i % 2 == 0 { -3.0 } else { 4.0 };
    }
    let mut late = row(900, 0.5, true, "K.LATEK.A");
    late.error_ppm = 40.0;
    a.push(late);
    a.push(row(901, 0.3, false, "K.DECOYK.A"));
    a.push(row(902, 0.31, false, "K.DECOYRK.A"));
    let s = select(&[&a], 0.01);
    assert_eq!(s.accepted, 150);
    assert_eq!(s.errors_ppm.len(), 150);
    assert!(s.errors_ppm.iter().all(|&e| e == 3.0 || e == 4.0));
}

#[test]
fn the_derived_tolerance_rounds_the_error_quantile_up_to_the_ladder() {
    let errors: Vec<f64> = (1..=200).map(|i| i as f64 / 10.0).collect();
    let d = derived_tolerance(&errors, 5.0).unwrap();
    assert_eq!(d.quantile_ppm, 19.8);
    assert_eq!(d.tolerance_ppm, 20.0);
    let tight: Vec<f64> = (0..200).map(|i| if i < 199 { 1.0 } else { 30.0 }).collect();
    let d = derived_tolerance(&tight, 2.0).unwrap();
    assert_eq!(d.quantile_ppm, 1.0);
    assert_eq!(d.tolerance_ppm, 5.0);
}

#[test]
fn the_derived_tolerance_is_capped_by_the_ladder_and_floored_by_the_base() {
    let wide = [80.0; MIN_ERROR_PSMS];
    assert_eq!(derived_tolerance(&wide, 10.0).unwrap().tolerance_ppm, 50.0);
    let narrow = [3.0; MIN_ERROR_PSMS];
    let d = derived_tolerance(&narrow, 10.0).unwrap();
    assert_eq!(d.quantile_ppm, 3.0);
    assert_eq!(d.tolerance_ppm, 10.0);
    assert_eq!(
        derived_tolerance(&narrow, 70.0).unwrap().tolerance_ppm,
        70.0
    );
}

#[test]
fn the_derived_tolerance_needs_enough_psms() {
    assert!(derived_tolerance(&[3.0; MIN_ERROR_PSMS - 1], 10.0).is_none());
    assert!(derived_tolerance(&[], 10.0).is_none());
}

#[test]
fn the_noise_band_is_the_binomial_sd_of_the_difference() {
    assert_eq!(count_sd(0, 5000), 0.0);
    assert!((count_sd(1000, 5000) - (1000.0f64 * 0.8).sqrt()).abs() < 1e-9);
    assert_eq!(count_sd(10, 0), 0.0);
    assert!(within_noise(814, 814, 5000));
    assert!(within_noise(800, 814, 5000));
    assert!(within_noise(893, 895, 5000));
    assert!(!within_noise(849, 893, 5000));
    assert!(!within_noise(820, 893, 5000));
}

#[test]
fn the_tolerance_within_noise_of_the_best_is_the_widest() {
    let seed1 = [(5.0, 515), (10.0, 814), (20.0, 800), (50.0, 814)];
    assert_eq!(widest_within_noise(&seed1, 5000), Some(50.0));
    let seed0 = [(5.0, 767), (10.0, 820), (20.0, 849), (50.0, 893)];
    assert_eq!(widest_within_noise(&seed0, 5000), Some(50.0));
    let narrow = [(5.0, 900), (10.0, 905), (20.0, 700), (50.0, 600)];
    assert_eq!(widest_within_noise(&narrow, 5000), Some(10.0));
    assert_eq!(widest_within_noise(&[], 5000), None);
}

#[test]
fn a_winner_is_accepted_at_no_less_than_its_accept_q() {
    let mut open = clean_targets(300);
    for r in open.iter_mut().take(10) {
        r.accept_q = 0.2;
    }
    let (kept, _) = combine(&[&open], 0.01);
    let raised = kept.iter().filter(|(_, f)| *f >= 0.2).count();
    assert_eq!(raised, 10, "the offset-group q holds back its rows");
    assert_eq!(select(&[&open], 0.01).accepted, 290);
}

#[test]
fn a_target_the_offset_group_rejects_does_not_support_the_others() {
    let closed = clean_targets(99);
    let mut open = vec![row(900, 0.0005, true, "K.OPENSEQ.A")];
    let passes = select(&[&closed, &open], 0.01);
    assert_eq!(
        passes.accepted, 100,
        "an open target the group accepts counts"
    );
    open[0].accept_q = 0.5;
    let fails = select(&[&closed, &open], 0.01);
    assert_eq!(
        fails.accepted, 0,
        "a rejected open target adds nothing to the count that supports the closed targets"
    );
}
