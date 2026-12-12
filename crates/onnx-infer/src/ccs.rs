//! andes-ccs: the collision cross section (Å², N2, timsTOF vendor scale) of a peptidoform at a
//! precursor charge.
//!
//! The network is the andes-rt trunk ([`crate::rt`]) with the precursor charge as a learned
//! embedding appended to the pooled vector before the two dense layers; it outputs CCS / 100.
//! Weights (`ACCS0001`) use the `ARTN0001` layout with tensors `zemb.weight`
//! ([max charge + 1, width]) and `fc1.weight` ([ch, 2 ch + width]).

use std::io::Read;
use std::path::Path;

use crate::rt::{get_tensor, read_tensors, Head, RtError, RtPeptide, Scratch, Trunk};

/// The network predicts CCS / 100.
const OUTPUT_SCALE: f32 = 100.0;

pub struct CcsModel {
    trunk: Trunk,
    zemb: Vec<f32>,
    zdim: usize,
    max_charge: u8,
    head: Head,
}

impl CcsModel {
    pub fn load(path: impl AsRef<Path>) -> Result<Self, RtError> {
        let mut buf = Vec::new();
        std::fs::File::open(path)?.read_to_end(&mut buf)?;
        Self::from_bytes(&buf)
    }

    pub fn from_bytes(buf: &[u8]) -> Result<Self, RtError> {
        let t = read_tensors(buf, b"ACCS0001")?;
        let trunk = Trunk::from_tensors(&t)?;
        let zemb = get_tensor(&t, "zemb.weight")?;
        let [rows, zdim] = zemb.dims[..] else {
            return Err(RtError::Format("zemb shape".into()));
        };
        let max_charge = rows
            .checked_sub(1)
            .filter(|&m| (1..=u8::MAX as usize).contains(&m))
            .ok_or_else(|| RtError::Format("zemb rows".into()))? as u8;
        let head = Head::from_tensors(&t, trunk.ch(), 2 * trunk.ch() + zdim)?;
        Ok(Self {
            trunk,
            zemb: zemb.data.clone(),
            zdim,
            max_charge,
            head,
        })
    }

    /// The highest precursor charge the model was trained for; charges 1 to this are supported.
    pub fn max_charge(&self) -> u8 {
        self.max_charge
    }

    pub fn supports(&self, p: &RtPeptide, charge: u8) -> bool {
        (1..=self.max_charge).contains(&charge) && p.encode().is_some()
    }

    pub fn predict(&self, p: &RtPeptide, charge: u8) -> Option<f32> {
        self.predict_with(p, charge, &mut Scratch::default())
    }

    /// CCS (Å²) of `p` at `charge`; `None` when the charge is outside 1 to
    /// [`Self::max_charge`] or `p` cannot be encoded.
    pub fn predict_with(&self, p: &RtPeptide, charge: u8, s: &mut Scratch) -> Option<f32> {
        if !(1..=self.max_charge).contains(&charge) {
            return None;
        }
        self.trunk.pool(p, s)?;
        let z = usize::from(charge);
        s.pooled
            .extend_from_slice(&self.zemb[z * self.zdim..(z + 1) * self.zdim]);
        Some(self.head.apply(&s.pooled) * OUTPUT_SCALE)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rt_weights_are_refused_as_ccs_weights() {
        assert!(CcsModel::from_bytes(b"ARTN0001\0\0\0\0").is_err());
    }
}
