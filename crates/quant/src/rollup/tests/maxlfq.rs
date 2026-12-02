//! Tests of MaxLFQ: known profiles are recovered from children of different response, the
//! median resists an outlier child, and units without a valid ratio have no value.

use super::*;

fn close(a: Option<f64>, b: f64) -> bool {
    a.is_some_and(|a| (a - b).abs() <= 1e-9 * b.abs().max(1.0))
}

fn profile(abundance: &[f64], response: &[f64]) -> Vec<Vec<f64>> {
    response
        .iter()
        .map(|r| abundance.iter().map(|a| a * r).collect())
        .collect()
}

#[test]
fn a_profile_of_children_with_different_responses_is_recovered_at_the_summed_intensity() {
    let mut children = profile(&[1.0, 2.0, 4.0, 0.5], &[10.0, 3.0, 50.0]);
    children[2][0] = 0.0;
    children[0][3] = f64::NAN;
    let total: f64 = children
        .iter()
        .flatten()
        .copied()
        .filter(|v| v.is_finite() && *v > 0.0)
        .sum();
    let q = maxlfq(&children, 4, 2);
    let values: Vec<f64> = q.iter().map(|v| v.unwrap_or(f64::NAN)).collect();
    assert!(close(Some(values[1] / values[0]), 2.0), "{values:?}");
    assert!(close(Some(values[2] / values[0]), 4.0), "{values:?}");
    assert!(close(Some(values[3] / values[0]), 0.5), "{values:?}");
    assert!(
        close(Some(values.iter().sum()), total),
        "{values:?} against {total}"
    );
}

#[test]
fn one_child_gives_its_own_values() {
    let q = maxlfq(&[vec![5.0, 10.0, 20.0]], 3, 1);
    assert!(
        close(q[0], 5.0) && close(q[1], 10.0) && close(q[2], 20.0),
        "{q:?}"
    );
}

#[test]
fn the_median_ratio_resists_an_outlier_child() {
    let mut children = profile(&[1.0, 3.0], &[1.0, 2.0, 4.0]);
    children[2][1] *= 100.0;
    let q = maxlfq(&children, 2, 2);
    let ratio = q[1].unwrap_or(f64::NAN) / q[0].unwrap_or(f64::NAN);
    assert!(close(Some(ratio), 3.0), "{q:?}");
}

#[test]
fn an_even_number_of_ratios_takes_the_mean_of_the_middle_two_in_log_space() {
    let children = vec![vec![1.0, 2.0], vec![1.0, 8.0]];
    let q = maxlfq(&children, 2, 2);
    let ratio = q[1].unwrap_or(f64::NAN) / q[0].unwrap_or(f64::NAN);
    assert!(close(Some(ratio), 4.0), "{q:?}");
}

#[test]
fn a_unit_with_too_few_shared_children_has_no_value() {
    let children = vec![
        vec![10.0, 20.0, 0.0],
        vec![30.0, 60.0, 0.0],
        vec![0.0, 5.0, 7.0],
    ];
    let q = maxlfq(&children, 3, 2);
    assert!(q[0].is_some() && q[1].is_some(), "{q:?}");
    assert_eq!(q[2], None);
    let q = maxlfq(&children, 3, 1);
    assert!(q.iter().all(Option::is_some), "{q:?}");
}

#[test]
fn separate_components_are_each_scaled_to_their_own_summed_intensity() {
    let children = vec![vec![10.0, 20.0, 0.0, 0.0], vec![0.0, 0.0, 1.0, 3.0]];
    let q = maxlfq(&children, 4, 1);
    assert!(close(q[0], 10.0) && close(q[1], 20.0), "{q:?}");
    assert!(close(q[2], 1.0) && close(q[3], 3.0), "{q:?}");
}

#[test]
fn inconsistent_ratios_get_the_least_squares_profile() {
    let children = vec![
        vec![1.0, 2.0, 0.0],
        vec![0.0, 1.0, 2.0],
        vec![1.0, 0.0, 8.0],
    ];
    let q = maxlfq(&children, 3, 1);
    let x: Vec<f64> = q.iter().map(|v| v.unwrap_or(f64::NAN).log2()).collect();
    assert!(close(Some(x[1] - x[0]), 4.0 / 3.0), "{x:?}");
    assert!(close(Some(x[2] - x[1]), 4.0 / 3.0), "{x:?}");
}

#[test]
fn no_children_or_a_single_unit_give_no_values() {
    assert_eq!(maxlfq(&[], 3, 1), vec![None, None, None]);
    assert_eq!(maxlfq(&[vec![4.0]], 1, 1), vec![None]);
    assert_eq!(maxlfq(&[vec![4.0, 0.0, 2.0]], 3, 1)[1], None);
}

#[test]
fn rows_shorter_than_the_units_are_missing_past_their_end() {
    let q = maxlfq(&[vec![2.0, 4.0]], 3, 1);
    assert!(close(q[0], 2.0) && close(q[1], 4.0), "{q:?}");
    assert_eq!(q[2], None);
}
