//! Seeds of every random choice of a learner, derived from one root seed by the learner's
//! scheme. The schemes reproduce the derivations each learner used before they were gathered
//! here, bit for bit.

use crate::sample::sample_hash;

/// How a learner derives its seeds from the root.
///
/// | Scheme | Folds | Sample | Member `m` | Fit of fold `f`, round `r`, member `m` |
/// |---|---|---|---|---|
/// | `Percolator` | root | root | root | root (the SVM fit is deterministic) |
/// | `TransferV1` | root | root | root for `m` = 0, else `sample_hash(m, root ^ MEMBER_SALT)` | member seed + `f` + 1 |
/// | `DiaV1` | root | root | root | `root ^ r << 8 ^ f` |
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedScheme {
    Percolator,
    TransferV1,
    DiaV1,
}

/// What a seed is for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Purpose {
    /// The fold map.
    Folds,
    /// A row sample shared by every member.
    Sample,
    /// The row sample of bagged member `m`.
    Member(usize),
    /// The fit of one fold, round and member.
    Fit {
        fold: usize,
        round: usize,
        member: usize,
    },
}

/// A root seed and the scheme that derives the seed of each purpose from it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Seeds {
    pub root: u64,
    pub scheme: SeedScheme,
}

const MEMBER_SALT: u64 = 0x6d65_6d62_6572_7321;

impl Seeds {
    /// The seed of `p`.
    pub fn of(&self, p: Purpose) -> u64 {
        let root = self.root;
        match (self.scheme, p) {
            (_, Purpose::Folds | Purpose::Sample) => root,
            (SeedScheme::TransferV1, Purpose::Member(m)) => {
                if m == 0 {
                    root
                } else {
                    sample_hash(m as u64, root ^ MEMBER_SALT)
                }
            }
            (SeedScheme::TransferV1, Purpose::Fit { fold, member, .. }) => self
                .of(Purpose::Member(member))
                .wrapping_add(fold as u64 + 1),
            (SeedScheme::DiaV1, Purpose::Fit { fold, round, .. }) => {
                root ^ (round as u64) << 8 ^ fold as u64
            }
            (SeedScheme::Percolator | SeedScheme::DiaV1, Purpose::Member(_))
            | (SeedScheme::Percolator, Purpose::Fit { .. }) => root,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_schemes_reproduce_the_derivations_they_replace() {
        let mut x = 0x0123_4567_89ab_cdefu64;
        for i in 0..1_000_000u64 {
            x = model::hash::splitmix64(x ^ i);
            let root = if i % 7 == 0 { i } else { x };
            let (m, f, r) = ((i % 9) as usize, (i % 3) as usize, (i / 3 % 3) as usize);
            let transfer = Seeds {
                root,
                scheme: SeedScheme::TransferV1,
            };
            let member = if m == 0 {
                root
            } else {
                sample_hash(m as u64, root ^ 0x6d65_6d62_6572_7321)
            };
            assert_eq!(transfer.of(Purpose::Member(m)), member);
            let fit = Purpose::Fit {
                fold: f,
                round: r,
                member: m,
            };
            assert_eq!(transfer.of(fit), member.wrapping_add(f as u64 + 1));
            let dia = Seeds {
                root,
                scheme: SeedScheme::DiaV1,
            };
            assert_eq!(dia.of(fit), root ^ (r as u64) << 8 ^ f as u64);
            for scheme in [SeedScheme::Percolator, SeedScheme::TransferV1, SeedScheme::DiaV1] {
                let s = Seeds { root, scheme };
                assert_eq!(s.of(Purpose::Folds), root);
                assert_eq!(s.of(Purpose::Sample), root);
            }
        }
    }
}
