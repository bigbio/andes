//! Fragment ions shared between the reported precursors of a run.
//!
//! In a run, ion i of a reported precursor p is shared when another reported precursor q of
//! the same isolation window, whose quantity window overlaps p's in retention time, has an ion
//! within twice the run's fragment extraction tolerance of i's m/z: the two extraction windows
//! overlap, so the trace of i also holds q's signal.
//!
//! The own share of a shared ion is p's expected contribution to its area over the expected
//! total. A precursor's expected contribution to one of its ions is its scale times the ion's
//! predicted intensity; its scale is the summed area of its unshared ions with area above 0
//! over their summed predicted intensity. Each partner q contributes its scale times the
//! predicted intensity of its matching ion times the fraction of q's quantity window that
//! overlaps p's. An unshared ion has own share 1; a shared ion without an estimate (p has no
//! unshared ion with area, or nothing is expected) has none (NaN).

use output::dia::pass2::QuantPlace;

/// One reported row of a run: where its quantities were taken and its ions' areas, m/z and
/// predicted intensities (equal lengths, predicted intensity order).
pub(crate) struct RowIons<'a> {
    pub(crate) place: Option<QuantPlace>,
    pub(crate) area: &'a [f32],
    pub(crate) mz: &'a [f64],
    pub(crate) pred: &'a [f32],
}

/// Own share of every ion of every row (module doc), for a run traced at a fragment extraction
/// tolerance of `frag_ppm`: 1 unshared, NaN without an estimate.
pub(crate) fn own_shares(rows: &[RowIons], frag_ppm: f64) -> Vec<Vec<f32>> {
    let tol = 2.0 * frag_ppm * 1e-6;
    let mut ions: Vec<(u32, f64, usize, usize, [f64; 2])> = Vec::new();
    for (r, row) in rows.iter().enumerate() {
        let Some(p) = row.place else { continue };
        let rt = p.rt_min.map(f64::from);
        if !rt.iter().all(|t| t.is_finite()) {
            continue;
        }
        for (j, &mz) in row.mz.iter().enumerate().filter(|(_, m)| m.is_finite()) {
            ions.push((p.window, mz, r, j, rt));
        }
    }
    ions.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let mut shared: Vec<Vec<bool>> = rows.iter().map(|r| vec![false; r.mz.len()]).collect();
    let mut partners: Vec<Vec<(usize, f64)>> = vec![Vec::new(); ions.len()];
    for a in 0..ions.len() {
        let (win, mz, ra, ja, rta) = ions[a];
        for b in a + 1..ions.len() {
            let (wb, mzb, rb, jb, rtb) = ions[b];
            if wb != win || mzb - mz > tol * mz {
                break;
            }
            let overlap = rta[1].min(rtb[1]) - rta[0].max(rtb[0]);
            if overlap <= 0.0 || ra == rb {
                continue;
            }
            shared[ra][ja] = true;
            shared[rb][jb] = true;
            partners[a].push((b, overlap / (rtb[1] - rtb[0])));
            partners[b].push((a, overlap / (rta[1] - rta[0])));
        }
    }
    let scale: Vec<f64> = rows
        .iter()
        .zip(&shared)
        .map(|(row, sh)| {
            let (mut a, mut p) = (0.0, 0.0);
            for ((&area, &pred), &s) in row.area.iter().zip(row.pred).zip(sh) {
                if !s && area > 0.0 && pred.is_finite() {
                    a += f64::from(area);
                    p += f64::from(pred);
                }
            }
            if a > 0.0 && p > 0.0 {
                a / p
            } else {
                f64::NAN
            }
        })
        .collect();
    let mut own: Vec<Vec<f32>> = rows.iter().map(|r| vec![1.0; r.mz.len()]).collect();
    for (k, &(_, _, r, j, _)) in ions.iter().enumerate() {
        if !shared[r][j] || partners[k].is_empty() {
            continue;
        }
        let expected = |r: usize, j: usize| scale[r] * rows[r].pred.get(j).map_or(f64::NAN, |&p| f64::from(p));
        let mine = expected(r, j);
        let theirs: f64 = partners[k]
            .iter()
            .map(|&(b, frac)| expected(ions[b].2, ions[b].3) * frac)
            .filter(|e| e.is_finite())
            .sum();
        own[r][j] = if mine.is_finite() && mine + theirs > 0.0 {
            (mine / (mine + theirs)) as f32
        } else {
            f32::NAN
        };
    }
    own
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row<'a>(window: u32, rt: [f32; 2], area: &'a [f32], mz: &'a [f64], pred: &'a [f32]) -> RowIons<'a> {
        RowIons {
            place: Some(QuantPlace { window, rt_min: rt }),
            area,
            mz,
            pred,
        }
    }

    #[test]
    fn an_ion_within_both_tolerances_is_split_by_expected_contribution() {
        let p_mz = [300.0, 400.0, 500.0];
        let q_mz = [300.0 * (1.0 + 10e-6), 600.0];
        let rows = [
            row(1, [10.0, 10.4], &[30.0, 20.0, 40.0], &p_mz, &[1.0, 1.0, 2.0]),
            row(1, [10.2, 10.6], &[60.0, 30.0], &q_mz, &[2.0, 1.0]),
        ];
        let own = own_shares(&rows, 7.0);
        assert_eq!(own[0][1..], [1.0, 1.0]);
        assert_eq!(own[1][1], 1.0);
        let (p_scale, q_scale) = (60.0 / 3.0, 30.0);
        let p_mine = p_scale * 1.0;
        let p_theirs = q_scale * 2.0 * 0.5;
        assert!((f64::from(own[0][0]) - p_mine / (p_mine + p_theirs)).abs() < 1e-6);
        let q_mine = q_scale * 2.0;
        let q_theirs = p_scale * 1.0 * 0.5;
        assert!((f64::from(own[1][0]) - q_mine / (q_mine + q_theirs)).abs() < 1e-6);
    }

    #[test]
    fn ions_apart_in_mz_window_or_time_are_not_shared() {
        let a = [300.0];
        let far = [300.0 * (1.0 + 15e-6)];
        let rows = [
            row(1, [10.0, 10.4], &[5.0], &a, &[1.0]),
            row(1, [10.0, 10.4], &[5.0], &far, &[1.0]),
            row(2, [10.0, 10.4], &[5.0], &a, &[1.0]),
            row(1, [10.4, 10.8], &[5.0], &a, &[1.0]),
            RowIons { place: None, area: &[5.0], mz: &a, pred: &[1.0] },
        ];
        assert!(own_shares(&rows, 7.0).iter().flatten().all(|&s| s == 1.0));
    }

    #[test]
    fn a_shared_ion_without_an_unshared_reference_has_no_estimate() {
        let a = [300.0];
        let rows = [
            row(1, [10.0, 10.4], &[5.0], &a, &[1.0]),
            row(1, [10.0, 10.4], &[5.0], &a, &[1.0]),
        ];
        assert!(own_shares(&rows, 7.0).iter().flatten().all(|s| s.is_nan()));
    }

    #[test]
    fn a_wider_extraction_tolerance_shares_ions_further_apart() {
        let a = [300.0, 400.0];
        let near = [300.0 * (1.0 + 15e-6), 500.0];
        let rows = [
            row(1, [10.0, 10.4], &[5.0, 5.0], &a, &[1.0, 1.0]),
            row(1, [10.0, 10.4], &[5.0, 5.0], &near, &[1.0, 1.0]),
        ];
        assert_eq!(own_shares(&rows, 7.0)[0][0], 1.0);
        assert!(own_shares(&rows, 10.0)[0][0] < 1.0);
    }
}
