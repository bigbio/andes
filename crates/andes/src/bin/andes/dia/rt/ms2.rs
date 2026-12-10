//! MS2 predictions on demand for (peptidoform, charge) pairs of the PIN table that the pooled
//! prediction did not cover, such as the charge siblings that DIA pass 2 nominates, merged into
//! the kept [`PredictedMs2`].

use std::sync::Mutex;

use onnx_infer::predictors::form::{Form, Mass};

use super::{batches, run_parallel, PredictedMs2, Predictors};

impl Predictors {
    /// The first MS2 source's predictions of `pairs` (peptidoform id in `forms`, charge), in
    /// the order given: the source of the kept [`PredictedMs2`]. A pair the source does not
    /// support, or every pair without an MS2 source, gets an empty prediction.
    pub(crate) fn predict_ms2(
        &self,
        forms: &[(Form, Mass)],
        pairs: &[(u32, u8)],
    ) -> Result<Vec<Vec<f32>>, String> {
        let mut out = vec![Vec::new(); pairs.len()];
        let Some(src) = self.sources.iter().find(|s| s.ms2) else {
            return Ok(out);
        };
        let pred = src.pred.as_ref();
        let form = |i: usize| &forms[pairs[i].0 as usize].0;
        let ix: Vec<usize> = (0..pairs.len())
            .filter(|&i| pred.supports_ms2(form(i), pairs[i].1))
            .collect();
        let jobs = batches(ix.iter().map(|&i| pred.batch_key(form(i))), self.batch);
        let done: Mutex<Vec<(usize, Vec<f32>)>> = Mutex::new(Vec::with_capacity(ix.len()));
        run_parallel(&src.sessions, self.threads, &jobs, |s, job| {
            let items: Vec<(&Form, u8)> =
                job.iter().map(|&j| (form(ix[j]), pairs[ix[j]].1)).collect();
            let v = pred
                .ms2(s, &items)
                .map_err(|e| format!("{} MS2: {e}", pred.prefix()))?;
            let mut g = done
                .lock()
                .map_err(|_| format!("{} MS2: prediction lock poisoned", pred.prefix()))?;
            g.extend(job.iter().map(|&j| ix[j]).zip(v));
            Ok(())
        })?;
        let done = done
            .into_inner()
            .map_err(|_| format!("{} MS2: prediction lock poisoned", pred.prefix()))?;
        for (i, v) in done {
            out[i] = v;
        }
        Ok(out)
    }
}

impl PredictedMs2 {
    /// Adds the prediction of each pair of `pairs` (from [`Predictors::predict_ms2`], same
    /// order) that is not empty and not already held; [`Self::get`] is unchanged for the pairs
    /// already held.
    pub(crate) fn extend(&mut self, pairs: &[(u32, u8)], values: Vec<Vec<f32>>) {
        for (&p, v) in pairs.iter().zip(values) {
            if v.is_empty() || self.pair.contains_key(&p) {
                continue;
            }
            self.pair.insert(p, self.values.len() as u32);
            self.values.push(v);
        }
    }
}
