//! Cross-validation folds balanced over units: every row of a unit goes to one fold, units are
//! placed in a seeded ParkMiller order as Percolator places spectra, fold sizes stay balanced and
//! no fold is left empty while units remain.

use rayon::prelude::*;

const PARK_MILLER_MODULUS: u64 = 4_294_967_291;

struct ParkMiller(u64);

impl ParkMiller {
    fn new(seed: u64) -> ParkMiller {
        match seed % PARK_MILLER_MODULUS {
            0 => ParkMiller(1),
            s => ParkMiller(s),
        }
    }

    fn next(&mut self) -> u64 {
        self.0 = (self.0 * 279_470_273) % PARK_MILLER_MODULUS;
        self.0
    }
}

pub fn fast_uint_hash(x: u32) -> u32 {
    let x = ((x >> 16) ^ x).wrapping_mul(0x045d_9f3b);
    let x = ((x >> 16) ^ x).wrapping_mul(0x045d_9f3b);
    (x >> 16) ^ x
}

/// A fold for every row of a table.
pub enum FoldMap {
    /// The fold of each row, out of `k` folds.
    Table { k: usize, fold: Vec<u8> },
}

impl FoldMap {
    /// Folds in which every unit goes to one fold: rows are ordered by the hash of their unit,
    /// the unit, the negated label (`label(i)` of row `i`) and the row, then placed by
    /// [`place`].
    pub fn balanced(
        unit: Vec<u32>,
        label: impl Fn(usize) -> i8 + Sync,
        k: usize,
        seed: u64,
    ) -> FoldMap {
        let n = unit.len();
        let mut order: Vec<(u32, u32, i8, u32)> = (0..n)
            .into_par_iter()
            .map(|i| (fast_uint_hash(unit[i]), unit[i], -label(i), i as u32))
            .collect();
        drop(unit);
        order.par_sort_unstable();
        FoldMap::Table {
            k,
            fold: place(&order, |o| o.1, |o| o.3, k, seed),
        }
    }

    /// The fold of each row.
    pub fn into_table(self) -> Vec<u8> {
        let FoldMap::Table { fold, .. } = self;
        fold
    }
}

/// The fold of each row of `order`, rows sorted so that the rows of a unit are consecutive:
/// `group` gives an entry's unit and `row` its row. Each new unit draws a random fold that still
/// has room (fold sizes are balanced to `order.len() / k` rows), and an empty fold is taken
/// when the units left are as many as the empty folds, so no fold is left empty while units
/// remain.
pub fn place<R>(
    order: &[R],
    group: impl Fn(&R) -> u32,
    row: impl Fn(&R) -> u32,
    k: usize,
    seed: u64,
) -> Vec<u8> {
    let k = k.max(1);
    let n = order.len();
    let mut fold = vec![0u8; n];
    if n == 0 {
        return fold;
    }
    let mut remain = vec![0i64; k];
    let mut left = n as i64;
    for f in (0..k).rev() {
        remain[f] = left / (f as i64 + 1);
        left -= remain[f];
    }
    let mut units_left = 1 + order
        .windows(2)
        .filter(|p| group(&p[0]) != group(&p[1]))
        .count();
    let mut empty = vec![true; k];
    let mut empty_folds = k;
    let mut rng = ParkMiller::new(seed);
    let mut previous = group(&order[0]);
    let mut chosen = (rng.next() % k as u64) as usize;
    for (pos, o) in order.iter().enumerate() {
        let (current, i) = (group(o), row(o));
        let new_unit = previous != current;
        if new_unit {
            chosen = (rng.next() % k as u64) as usize;
            if remain.iter().any(|&r| r > 0) {
                while remain[chosen] <= 0 {
                    chosen = (rng.next() % k as u64) as usize;
                }
            }
        }
        if pos == 0 || new_unit {
            if units_left == empty_folds && !empty[chosen] {
                chosen = empty.iter().position(|&e| e).unwrap_or(chosen);
            }
            if empty[chosen] {
                empty[chosen] = false;
                empty_folds -= 1;
            }
            units_left -= 1;
        }
        fold[i as usize] = chosen as u8;
        remain[chosen] -= 1;
        previous = current;
    }
    fold
}
