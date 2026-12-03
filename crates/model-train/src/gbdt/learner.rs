//! The gradient-boosted trees behind the `learn` interface: a fit builds the same training
//! [`Dataset`] the callers built before, trains from scratch or continues the warm model's
//! trees, and scores rows with the batch predictor.

use learn::learner::{FitError, Learner, RowsView, TrainView};
use learn::train::Sample;
use scoring_crate::gbdt::GbdtPeakModel;

use super::train::{train_gbdt, train_gbdt_from, Dataset, TrainParams};

/// The GBDT classifier with its training parameters.
pub struct Gbdt {
    pub params: TrainParams,
    /// Boosting rounds added when continuing from a warm model; `None` keeps
    /// `params.n_rounds`.
    pub warm_rounds: Option<u32>,
    /// A model without trees is a failed fit ("the classifier found no useful split").
    pub require_trees: bool,
}

impl Learner for Gbdt {
    type Model = GbdtPeakModel;

    fn name(&self) -> &'static str {
        "gbdt"
    }

    /// Builds the training [`Dataset`] in one pass over the view's rows; fails without
    /// training when the rows are single-class, and after training when the trainer fails or,
    /// with `require_trees`, the model has no tree.
    fn fit<S: Sample>(
        &self,
        view: &TrainView<'_, S>,
        warm: Option<&GbdtPeakModel>,
        seed: u64,
    ) -> Result<GbdtPeakModel, FitError> {
        let mut x = Vec::new();
        let mut y = Vec::new();
        let mut groups = Vec::new();
        let mut pos = 0usize;
        view.for_each(|row, label, group| {
            x.extend_from_slice(row);
            y.push(u8::from(label));
            groups.push(group);
            pos += usize::from(label);
        });
        let n = y.len();
        if pos == 0 || pos == n {
            return Err(FitError::SingleClass { pos, n });
        }
        let ds = Dataset {
            x,
            y,
            groups,
            n_features: view.nf(),
            feature_names: view.feature_names.to_vec(),
        };
        let trained = match (warm, self.warm_rounds) {
            (None, _) => train_gbdt(&ds, &self.params, seed),
            (Some(w), None) => train_gbdt_from(&ds, &self.params, seed, w.trees.clone()),
            (Some(w), Some(n_rounds)) => {
                let params = TrainParams {
                    n_rounds,
                    ..self.params.clone()
                };
                train_gbdt_from(&ds, &params, seed, w.trees.clone())
            }
        };
        let model = trained.map_err(|e| FitError::Learner(format!("{e:?}")))?;
        if self.require_trees && model.trees.is_empty() {
            return Err(FitError::Learner(
                "the classifier found no useful split".to_string(),
            ));
        }
        Ok(model)
    }

    fn score(&self, model: &GbdtPeakModel, rows: &RowsView<'_>, out: &mut [f32]) {
        match rows {
            RowsView::Refs { rows } => model.predict_value_batch(rows, out),
        }
    }

    /// The features, labels and groups of the training [`Dataset`].
    fn data_bytes(&self, rows: usize, nf: usize) -> u64 {
        (4 * rows * nf + rows + 4 * rows) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::hash::splitmix64_next;
    use scoring_crate::gbdt::indexed_feature_names;

    const NF: usize = 6;

    struct Flat {
        x: Vec<f32>,
        label: Vec<bool>,
        group: Vec<u32>,
    }

    impl Sample for Flat {
        fn len(&self) -> usize {
            self.label.len()
        }
        fn nf(&self) -> usize {
            NF
        }
        fn row(&self, i: usize) -> &[f32] {
            &self.x[i * NF..(i + 1) * NF]
        }
        fn unit(&self, i: usize) -> u64 {
            i as u64
        }
        fn is_target(&self, i: usize) -> bool {
            self.label[i]
        }
        fn group(&self, i: usize) -> u32 {
            self.group[i]
        }
    }

    fn synthetic(n: usize) -> Flat {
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
        Flat { x, label, group }
    }

    fn gbdt_direct_cold(ds: &Dataset, p: &TrainParams, rows: &[&[f32]], out: &mut [f32]) {
        train_gbdt(ds, p, 7).unwrap().predict_value_batch(rows, out);
    }

    fn bits(v: &[f32]) -> Vec<u32> {
        v.iter().map(|s| s.to_bits()).collect()
    }

    #[test]
    fn adapter_equals_direct_training() {
        let n = 500;
        let sample = synthetic(n);
        let names = indexed_feature_names(NF as u32);
        let fold_of = vec![1usize; n];
        let view = TrainView::new(&sample, &fold_of, 0, None, &names);
        let rows: Vec<&[f32]> = sample.x.chunks(NF).collect();
        let refs = RowsView::Refs { rows: &rows };
        let params = || TrainParams {
            n_rounds: 40,
            ..TrainParams::default()
        };
        let ds = Dataset {
            x: sample.x.clone(),
            y: sample.label.iter().map(|&l| u8::from(l)).collect(),
            groups: sample.group.clone(),
            n_features: NF,
            feature_names: names.clone(),
        };
        let gbdt = Gbdt {
            params: params(),
            warm_rounds: None,
            require_trees: true,
        };

        let model = gbdt.fit(&view, None, 7).unwrap();
        let direct = train_gbdt(&ds, &params(), 7).unwrap();
        let (mut got, mut want) = (vec![0.0f32; n], vec![0.0f32; n]);
        gbdt.score(&model, &refs, &mut got);
        direct.predict_value_batch(&rows, &mut want);
        assert!(!direct.trees.is_empty());
        assert_eq!(bits(&got), bits(&want));

        let warm = gbdt.fit(&view, Some(&model), 8).unwrap();
        let direct = train_gbdt_from(&ds, &params(), 8, model.trees.clone()).unwrap();
        gbdt.score(&warm, &refs, &mut got);
        direct.predict_value_batch(&rows, &mut want);
        assert!(direct.trees.len() >= model.trees.len());
        assert_eq!(bits(&got), bits(&want));
        assert_eq!(gbdt.data_bytes(n, NF), (4 * n * NF + n + 4 * n) as u64);

        let short = Gbdt {
            warm_rounds: Some(10),
            ..gbdt
        };
        let warm = short.fit(&view, Some(&model), 9).unwrap();
        let ten = TrainParams {
            n_rounds: 10,
            ..params()
        };
        let direct = train_gbdt_from(&ds, &ten, 9, model.trees.clone()).unwrap();
        short.score(&warm, &refs, &mut got);
        direct.predict_value_batch(&rows, &mut want);
        assert!(direct.trees.len() <= model.trees.len() + 10);
        assert_eq!(bits(&got), bits(&want));
        let cold = short.fit(&view, None, 7).unwrap();
        short.score(&cold, &refs, &mut got);
        gbdt_direct_cold(&ds, &params(), &rows, &mut want);
        assert_eq!(bits(&got), bits(&want), "warm_rounds leaves a cold fit alone");
    }

    #[test]
    fn single_class_rows_fail_before_training() {
        let mut sample = synthetic(200);
        sample.label = vec![true; 200];
        let names = indexed_feature_names(NF as u32);
        let fold_of = vec![1usize; 200];
        let view = TrainView::new(&sample, &fold_of, 0, None, &names);
        let gbdt = Gbdt {
            params: TrainParams::default(),
            warm_rounds: None,
            require_trees: true,
        };
        let got = gbdt.fit(&view, None, 1).map(|_| ());
        assert_eq!(got, Err(FitError::SingleClass { pos: 200, n: 200 }));
    }
}
