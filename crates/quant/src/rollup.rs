//! Roll-ups of child quantities (peptides, precursors) into the quantity of their parent (a
//! protein group, a cross-linked residue pair) per quantification unit: the total intensity,
//! the mean of the most intense children (Top3) and MaxLFQ ([`maxlfq()`]).
//!
//! [`roll_up`] gives the total intensity and Top3 of one parent in one unit, per label:
//! - **Total intensity** is the sum over the children of their intensity in the label.
//! - **Top3** is the mean intensity in the label of the [`TOP_N`] children most intense in the
//!   unit, ranked by their intensity summed over the unit's labels (so on a plex every channel
//!   averages the same children and the channel ratios stay those of the same ions). A parent
//!   with fewer children averages the ones it has. Ties in the ranking are broken by the child
//!   key, ascending; tied children have equal intensity, so the choice does not change the mean.
//! - **Missing values.** A value that is not finite or not above zero is missing. The total is
//!   missing when every child is missing in that label; Top3 averages the ranked children with a
//!   value and is missing when none of them has one.

use std::collections::BTreeMap;

pub mod maxlfq;

pub use maxlfq::maxlfq;

/// Number of children averaged by Top3.
pub const TOP_N: usize = 3;

/// The quantities of one parent in one unit and label.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LabelQuantity {
    pub total_intensity: Option<f64>,
    pub top3: Option<f64>,
}

/// Whether `v` is a value: finite and above zero.
pub fn present(v: f64) -> bool {
    v.is_finite() && v > 0.0
}

/// Total intensity and Top3 per label of one parent in one unit (module doc), from the
/// intensities of its children by child key, one value per label.
pub fn roll_up(children: &BTreeMap<String, Vec<f64>>, n_labels: usize) -> Vec<LabelQuantity> {
    let mut ranked: Vec<(&String, f64)> = children
        .iter()
        .map(|(p, v)| (p, v.iter().copied().filter(|&x| present(x)).sum::<f64>()))
        .filter(|(_, s)| *s > 0.0)
        .collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(b.0)));
    let top: Vec<&Vec<f64>> = ranked
        .iter()
        .take(TOP_N)
        .map(|(p, _)| &children[*p])
        .collect();
    (0..n_labels)
        .map(|l| {
            let at = |v: &Vec<f64>| v.get(l).copied().unwrap_or(0.0);
            let all: Vec<f64> = children.values().map(at).filter(|&x| present(x)).collect();
            let best: Vec<f64> = top.iter().map(|v| at(v)).filter(|&x| present(x)).collect();
            LabelQuantity {
                total_intensity: (!all.is_empty()).then(|| all.iter().sum()),
                top3: (!best.is_empty()).then(|| best.iter().sum::<f64>() / best.len() as f64),
            }
        })
        .collect()
}
