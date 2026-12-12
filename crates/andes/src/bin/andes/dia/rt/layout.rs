//! The predictor sources of a [`PredictPlan`], in the order their PIN columns are written:
//! the bundled andes-rt, andes-ms2 and andes-ccs models, one AlphaPeptDeep source for every
//! property that uses it, then DeepLC.

use crate::cli::{ImModel, Ms2Model, PredictPlan, RtModel};

/// The AlphaPeptDeep graphs a source loads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Graphs {
    pub(super) rt: bool,
    pub(super) ms2: bool,
    pub(super) ccs: bool,
}

/// One predictor source of the run and the graphs it loads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Block {
    /// The bundled andes-rt model.
    AndesRt,
    /// The bundled andes-ms2 model.
    AndesMs2,
    /// The bundled andes-ccs model (no PIN column of its own).
    AndesIm,
    /// AlphaPeptDeep, with the graphs it loads.
    PeptDeep(Graphs),
    /// DeepLC retention time.
    DeepLc,
}

/// The sources of `plan`, in PIN column order; empty for an empty plan.
pub(super) fn blocks(plan: &PredictPlan) -> Vec<Block> {
    let mut out = Vec::new();
    if plan.rt == Some(RtModel::Andes) {
        out.push(Block::AndesRt);
    }
    if plan.ms2 == Some(Ms2Model::Andes) {
        out.push(Block::AndesMs2);
    }
    if plan.im == Some(ImModel::Andes) {
        out.push(Block::AndesIm);
    }
    if plan.peptdeep() {
        out.push(Block::PeptDeep(Graphs {
            rt: plan.rt == Some(RtModel::PeptDeep),
            ms2: plan.ms2 == Some(Ms2Model::PeptDeep),
            ccs: plan.im == Some(ImModel::PeptDeep),
        }));
    }
    if plan.rt == Some(RtModel::DeepLc) {
        out.push(Block::DeepLc);
    }
    out
}
