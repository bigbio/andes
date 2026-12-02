//! The gradient-boosted trees behind the `learn` interface: a fit builds the same training
//! [`Dataset`] the callers built before, trains from scratch or continues the warm model's
//! trees, and scores rows with the batch predictor.

use learn::learner::{FitError, Learner, RowsView, TrainView};
use scoring_crate::gbdt::GbdtPeakModel;

use super::train::{train_gbdt, train_gbdt_from, Dataset, TrainParams};

/// The GBDT classifier with its training parameters.
pub struct Gbdt {
    pub params: TrainParams,
}

impl Learner for Gbdt {
    type Model = GbdtPeakModel;

    fn name(&self) -> &'static str {
        "gbdt"
    }

    /// Fails without training when the rows are single-class, and after training when the
    /// trainer fails or the model has no tree.
    fn fit(
        &self,
        view: &TrainView<'_>,
        warm: Option<&GbdtPeakModel>,
        seed: u64,
    ) -> Result<GbdtPeakModel, FitError> {
        let n = view.label.len();
        let pos = view.label.iter().filter(|&&p| p).count();
        if pos == 0 || pos == n {
            return Err(FitError::SingleClass { pos, n });
        }
        let nf = view.rows.nf();
        let mut x = Vec::with_capacity(view.rows.len() * nf);
        for k in 0..view.rows.len() {
            x.extend_from_slice(view.rows.row(k));
        }
        let ds = Dataset {
            x,
            y: view.label.iter().map(|&l| u8::from(l)).collect(),
            groups: view.group.to_vec(),
            n_features: nf,
            feature_names: view.feature_names.to_vec(),
        };
        let trained = match warm {
            None => train_gbdt(&ds, &self.params, seed),
            Some(w) => train_gbdt_from(&ds, &self.params, seed, w.trees.clone()),
        };
        let model = trained.map_err(|e| FitError::Learner(format!("{e:?}")))?;
        if model.trees.is_empty() {
            return Err(FitError::Learner(
                "the classifier found no useful split".to_string(),
            ));
        }
        Ok(model)
    }

    fn score(&self, model: &GbdtPeakModel, rows: &RowsView<'_>, out: &mut [f32]) {
        match rows {
            RowsView::Refs { rows } => model.predict_value_batch(rows, out),
            _ => {
                let refs: Vec<&[f32]> = (0..rows.len()).map(|k| rows.row(k)).collect();
                model.predict_value_batch(&refs, out);
            }
        }
    }

    /// The features, labels and groups of the training [`Dataset`].
    fn data_bytes(&self, view: &TrainView<'_>) -> u64 {
        let (n, nf) = (view.rows.len(), view.rows.nf());
        (4 * n * nf + n + 4 * n) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::hash::splitmix64_next;
    use scoring_crate::gbdt::indexed_feature_names;

    const NF: usize = 6;

    fn synthetic(n: usize) -> (Vec<f32>, Vec<bool>, Vec<u32>) {
        let mut state = 7u64;
        let mut unit = || (splitmix64_next(&mut state) >> 11) as f32 / (1u64 << 53) as f32;
        let label: Vec<bool> = (0..n).map(|i| i % 2 == 0).collect();
        let mut x = Vec::with_capacity(n * NF);
        for &l in &label {
            for f in 0..NF {
                let shift = if l && f < 3 { 0.6 } else { 0.0 };
                x.push(unit() + shift);
            }
        }
        let group = (0..n as u32).map(|i| i / 2).collect();
        (x, label, group)
    }

    fn bits(v: &[f32]) -> Vec<u32> {
        v.iter().map(|s| s.to_bits()).collect()
    }

    #[test]
    fn adapter_equals_direct_training() {
        let n = 500;
        let (x, label, group) = synthetic(n);
        let names = indexed_feature_names(NF as u32);
        let at: Vec<usize> = (0..n).collect();
        let view = TrainView {
            rows: RowsView::Dense {
                x: &x,
                nf: NF,
                at: &at,
            },
            label: &label,
            group: &group,
            feature_names: &names,
        };
        let params = || TrainParams {
            n_rounds: 40,
            ..TrainParams::default()
        };
        let ds = Dataset {
            x: x.clone(),
            y: label.iter().map(|&l| u8::from(l)).collect(),
            groups: group.clone(),
            n_features: NF,
            feature_names: names.clone(),
        };
        let rows: Vec<&[f32]> = x.chunks(NF).collect();
        let refs = RowsView::Refs { rows: &rows };
        let gbdt = Gbdt { params: params() };

        let model = gbdt.fit(&view, None, 7).unwrap();
        let direct = train_gbdt(&ds, &params(), 7).unwrap();
        let (mut got, mut want) = (vec![0.0f32; n], vec![0.0f32; n]);
        gbdt.score(&model, &view.rows, &mut got);
        direct.predict_value_batch(&rows, &mut want);
        assert!(!direct.trees.is_empty());
        assert_eq!(bits(&got), bits(&want));

        let warm = gbdt.fit(&view, Some(&model), 8).unwrap();
        let direct = train_gbdt_from(&ds, &params(), 8, model.trees.clone()).unwrap();
        gbdt.score(&warm, &refs, &mut got);
        direct.predict_value_batch(&rows, &mut want);
        assert!(direct.trees.len() >= model.trees.len());
        assert_eq!(bits(&got), bits(&want));
        assert_eq!(gbdt.data_bytes(&view), (4 * n * NF + n + 4 * n) as u64);
    }

    #[test]
    fn single_class_rows_fail_before_training() {
        let (x, _, group) = synthetic(200);
        let label = vec![true; 200];
        let names = indexed_feature_names(NF as u32);
        let at: Vec<usize> = (0..200).collect();
        let view = TrainView {
            rows: RowsView::Dense {
                x: &x,
                nf: NF,
                at: &at,
            },
            label: &label,
            group: &group,
            feature_names: &names,
        };
        let gbdt = Gbdt {
            params: TrainParams::default(),
        };
        let got = gbdt.fit(&view, None, 1).map(|_| ());
        assert_eq!(got, Err(FitError::SingleClass { pos: 200, n: 200 }));
    }
}
