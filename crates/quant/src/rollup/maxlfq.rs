//! MaxLFQ: the abundance profile of a parent over the units that best agrees with the median
//! ratios of its children between every two units, scaled to the parent's summed intensity
//! (the maximal peptide ratio extraction of Cox et al., Mol. Cell. Proteomics 2014
//! [cite:cox2014_maxlfq]).
//!
//! Between two units, the parent's ratio is the median of the ratios of the children with a
//! value in both, valid when at least `min_ratios` children have one. The profile is the
//! least-squares solution, in log space, of `log a_j - log a_k = log r_jk` over the valid
//! pairs. Units linked by valid ratios form components; each component is solved on its own
//! and rescaled so that its values sum to the summed intensity of the parent's children over
//! its units. A unit with no valid ratio to another unit has no value. The normalisation of
//! the units against each other (the paper's delayed normalisation) is not part of this.

use super::present;

/// The MaxLFQ quantity of a parent in each of `n_units` units, from `children[c][u]`, the
/// intensity of child `c` in unit `u` (a value that is not finite or not above zero, or a
/// unit past the end of the row, is missing). `min_ratios` is the number of children a ratio
/// between two units needs (at least one). Children are meant to be independent measurements,
/// as the peptide species of the paper: rows that move together (charge states of one elution
/// peak) are best summed into one child, or they count as several ratios for one measurement.
/// A parent with a value in one unit only has none: a ratio needs two units.
pub fn maxlfq(children: &[Vec<f64>], n_units: usize, min_ratios: usize) -> Vec<Option<f64>> {
    let logs: Vec<Vec<Option<f64>>> = children
        .iter()
        .map(|row| {
            (0..n_units)
                .map(|u| row.get(u).copied().filter(|&v| present(v)).map(f64::ln))
                .collect()
        })
        .collect();
    let ratios = pair_ratios(&logs, n_units, min_ratios.max(1));
    let mut out = vec![None; n_units];
    for component in components(&ratios, n_units) {
        if component.len() < 2 {
            continue;
        }
        let Some(profile) = solve(&component, &ratios) else {
            continue;
        };
        let total: f64 = component
            .iter()
            .map(|&u| {
                children
                    .iter()
                    .filter_map(|row| row.get(u).copied().filter(|&v| present(v)))
                    .sum::<f64>()
            })
            .sum();
        let peak = profile.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let relative: Vec<f64> = profile.iter().map(|x| (x - peak).exp()).collect();
        let scale = total / relative.iter().sum::<f64>();
        for (&u, r) in component.iter().zip(&relative) {
            out[u] = Some(scale * r).filter(|v| present(*v));
        }
    }
    out
}

/// A valid log ratio `log a_j - log a_k` between units `j < k`.
struct Ratio {
    j: usize,
    k: usize,
    log: f64,
}

/// The median of the children's log ratios between every two units that share at least
/// `min_ratios` children.
fn pair_ratios(logs: &[Vec<Option<f64>>], n_units: usize, min_ratios: usize) -> Vec<Ratio> {
    let mut out = Vec::new();
    let mut diffs = Vec::new();
    for j in 0..n_units {
        for k in j + 1..n_units {
            diffs.clear();
            diffs.extend(logs.iter().filter_map(|row| match (row[j], row[k]) {
                (Some(a), Some(b)) => Some(a - b),
                _ => None,
            }));
            if diffs.len() >= min_ratios {
                out.push(Ratio {
                    j,
                    k,
                    log: median(&mut diffs),
                });
            }
        }
    }
    out
}

/// The median of a non-empty slice: the mean of the two middle values for an even count.
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// The units linked by valid ratios, each component in ascending unit order.
fn components(ratios: &[Ratio], n_units: usize) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..n_units).collect();
    fn root(parent: &mut [usize], mut u: usize) -> usize {
        while parent[u] != u {
            parent[u] = parent[parent[u]];
            u = parent[u];
        }
        u
    }
    for r in ratios {
        let (a, b) = (root(&mut parent, r.j), root(&mut parent, r.k));
        if a != b {
            parent[a.max(b)] = a.min(b);
        }
    }
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_units];
    for u in 0..n_units {
        let r = root(&mut parent, u);
        groups[r].push(u);
    }
    groups.into_iter().filter(|g| !g.is_empty()).collect()
}

/// The log profile of one connected component: the least-squares solution of its ratios,
/// with the profile's sum fixed at zero. The normal equations `L x = b` (`L` the graph
/// Laplacian of the valid pairs) are solved as `(L + 1 1ᵀ) x = b`, which is positive definite
/// on a connected component and whose solution sums to zero because `b` does.
fn solve(component: &[usize], ratios: &[Ratio]) -> Option<Vec<f64>> {
    let m = component.len();
    let mut index = vec![usize::MAX; component.iter().max().map_or(0, |&u| u + 1)];
    for (i, &u) in component.iter().enumerate() {
        index[u] = i;
    }
    let mut a = vec![vec![1.0; m]; m];
    let mut b = vec![0.0; m];
    for r in ratios {
        let (Some(&j), Some(&k)) = (index.get(r.j), index.get(r.k)) else {
            continue;
        };
        if j == usize::MAX || k == usize::MAX {
            continue;
        }
        a[j][j] += 1.0;
        a[k][k] += 1.0;
        a[j][k] -= 1.0;
        a[k][j] -= 1.0;
        b[j] += r.log;
        b[k] -= r.log;
    }
    cholesky_solve(a, b)
}

/// Solves `a x = b` for a symmetric positive definite `a`; `None` when it is not.
fn cholesky_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let m = b.len();
    for i in 0..m {
        for j in 0..=i {
            let s: f64 = (0..j).map(|k| a[i][k] * a[j][k]).sum();
            if i == j {
                let d = a[i][i] - s;
                if d.is_nan() || d <= 0.0 {
                    return None;
                }
                a[i][i] = d.sqrt();
            } else {
                a[i][j] = (a[i][j] - s) / a[j][j];
            }
        }
    }
    for i in 0..m {
        let s: f64 = (0..i).map(|k| a[i][k] * b[k]).sum();
        b[i] = (b[i] - s) / a[i][i];
    }
    for i in (0..m).rev() {
        let s: f64 = (i + 1..m).map(|k| a[k][i] * b[k]).sum();
        b[i] = (b[i] - s) / a[i][i];
    }
    Some(b)
}

#[cfg(test)]
#[path = "tests/maxlfq.rs"]
mod tests;
