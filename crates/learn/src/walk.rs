//! Walks over sorted score runs: a merge of ascending runs per family, a walk that visits each
//! distinct score once with the count of every family at it, and the step functions of q-values
//! such walks build.

/// `s` with negative zero made positive zero, so equal scores compare equal by `total_cmp`.
pub fn canonical(s: f32) -> f32 {
    if s == 0.0 {
        0.0
    } else {
        s
    }
}

/// A step function of q-values: `q[j]` holds from the score `at[j]` up to the next step.
#[derive(Debug, Clone, Default)]
pub struct Steps {
    pub at: Vec<f32>,
    pub q: Vec<f64>,
}

impl Steps {
    /// The q-value of score `s`, compared by `total_cmp` after [`canonical`].
    pub fn of_member(&self, s: f32) -> f64 {
        let s = canonical(s);
        let k = self.at.partition_point(|&a| a.total_cmp(&s).is_le());
        self.q[k.max(1) - 1]
    }

    /// The q-value of the last step at or below `s`.
    pub fn at_or_below(&self, s: f32) -> f64 {
        let k = self.at.partition_point(|&a| a <= s);
        self.q[k.max(1) - 1]
    }
}

/// A merge of ascending score runs.
pub struct SortedMerge<'a> {
    runs: Vec<Box<dyn Iterator<Item = f32> + 'a>>,
    heads: Vec<Option<f32>>,
}

impl<'a> SortedMerge<'a> {
    pub fn new(mut runs: Vec<Box<dyn Iterator<Item = f32> + 'a>>) -> Self {
        let heads = runs.iter_mut().map(|r| r.next()).collect();
        Self { runs, heads }
    }

    fn peek(&self) -> Option<f32> {
        self.heads.iter().flatten().copied().min_by(f32::total_cmp)
    }

    fn take_equal(&mut self, c: f32) -> usize {
        let mut n = 0;
        for (head, run) in self.heads.iter_mut().zip(&mut self.runs) {
            while *head == Some(c) {
                n += 1;
                *head = run.next();
            }
        }
        n
    }
}

/// Visits every distinct score of the `F` families' merged runs in ascending order with the
/// count of each family at that score, until `visit` returns false.
pub fn walk_scores<const F: usize>(
    mut by_family: [SortedMerge<'_>; F],
    mut visit: impl FnMut(f32, [usize; F]) -> bool,
) {
    loop {
        let low = by_family
            .iter()
            .filter_map(SortedMerge::peek)
            .min_by(f32::total_cmp);
        let Some(c) = low else { break };
        let mut at = [0usize; F];
        for (n, s) in at.iter_mut().zip(&mut by_family) {
            *n = s.take_equal(c);
        }
        if !visit(c, at) {
            break;
        }
    }
}
