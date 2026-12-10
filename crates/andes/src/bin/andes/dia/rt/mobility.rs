//! Predicted ion mobility of DIA nominees: the first source with a CCS model predicts the
//! collision cross section of (peptidoform, charge) pairs, converted to 1/K0 at the precursor
//! m/z. CCS sources add no PIN column of their own.

use std::sync::Mutex;

use onnx_infer::predictors::ccs_to_k0;
use onnx_infer::predictors::form::{Form, Mass, H2O, PROTON};

use super::{batches, run_parallel, Predictors, Source};

impl Predictors {
    /// The sources that add PIN columns: those with an RT or an MS2 model.
    pub(super) fn pin_sources(&self) -> impl Iterator<Item = &Source> {
        self.sources.iter().filter(|s| s.rt || s.ms2)
    }

    /// Whether a source predicts the CCS of the nominees (`--predict im --predictor im=peptdeep`).
    pub(crate) fn has_ccs(&self) -> bool {
        self.sources.iter().any(|s| s.ccs && s.pred.has_ccs())
    }

    /// Predicted 1/K0 (Vs/cm2) of `items` (peptidoform id in `forms`, charge), in the order
    /// given, from the first source with a CCS model: its CCS converted with
    /// [`ccs_to_k0`] at the precursor m/z of the peptidoform's mass. NaN for a pair the source
    /// does not support, and for every pair without a CCS source.
    pub(crate) fn predict_k0(
        &self,
        forms: &[(Form, Mass)],
        items: &[(u32, u8)],
    ) -> Result<Vec<f32>, String> {
        let mut out = vec![f32::NAN; items.len()];
        let Some(src) = self.sources.iter().find(|s| s.ccs && s.pred.has_ccs()) else {
            return Ok(out);
        };
        let pred = src.pred.as_ref();
        let form = |i: usize| &forms[items[i].0 as usize].0;
        let ix: Vec<usize> = (0..items.len())
            .filter(|&i| pred.supports_ccs(form(i), items[i].1))
            .collect();
        let jobs = batches(ix.iter().map(|&i| pred.batch_key(form(i))), self.batch);
        let done: Mutex<Vec<(usize, f32)>> = Mutex::new(Vec::with_capacity(ix.len()));
        run_parallel(&src.sessions, self.threads, &jobs, |s, job| {
            let batch: Vec<(&Form, u8)> =
                job.iter().map(|&j| (form(ix[j]), items[ix[j]].1)).collect();
            let v = pred
                .ccs(s, &batch)
                .map_err(|e| format!("{} CCS: {e}", pred.prefix()))?;
            let mut g = done
                .lock()
                .map_err(|_| format!("{} CCS: prediction lock poisoned", pred.prefix()))?;
            g.extend(job.iter().map(|&j| ix[j]).zip(v));
            Ok(())
        })?;
        let done = done
            .into_inner()
            .map_err(|_| format!("{} CCS: prediction lock poisoned", pred.prefix()))?;
        for (i, ccs) in done {
            let (f, z) = items[i];
            let mass = &forms[f as usize].1;
            let neutral = mass.res.iter().sum::<f64>() + mass.nterm + H2O;
            let mz = neutral / f64::from(z) + PROTON;
            let k0 = ccs_to_k0(f64::from(ccs), mz, z);
            out[i] = if k0.is_finite() && k0 > 0.0 { k0 as f32 } else { f32::NAN };
        }
        let predicted = out.iter().filter(|v| v.is_finite()).count();
        log::info!(
            target: "predict",
            "{} 1/K0 for {predicted} of {} precursors ({} unsupported)",
            pred.prefix(),
            items.len(),
            items.len() - predicted
        );
        Ok(out)
    }
}
