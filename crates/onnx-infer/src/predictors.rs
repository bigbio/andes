pub mod calibration;
pub mod form;
pub mod spectral;

use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};

use serde::Deserialize;

use crate::ccs::CcsModel;
use crate::deeplc::{self, DeepLcPeptide};
use crate::error::{Error, Result};
use crate::ms2::{Ms2Conditions, Ms2Model, Ms2Scratch, N_BASE_ION, N_ION};
use crate::peptdeep::{pack_ccs_batch, pack_ms2_batch, pack_rt_batch, PeptDeepPeptide};
use crate::rt::{RtModel, Scratch};
use crate::{BackendKind, BackendOptions, OnnxSession};

use form::{Form, Mod};
use spectral::Ion;

#[derive(Clone, Debug)]
pub struct Engine {
    pub kind: BackendKind,
    pub opts: BackendOptions,
}

impl Engine {
    pub fn load(&self, dir: &Path, manifest: &str) -> Result<OnnxSession> {
        let path = dir.join(manifest);
        if !path.is_file() {
            return Err(Error::InvalidArg(format!(
                "model manifest {} not found",
                path.display()
            )));
        }
        OnnxSession::from_manifest_with(&path, self.kind, &self.opts)
            .map_err(|e| Error::InvalidArg(format!("loading {}: {e}", path.display())))
    }
}

pub trait Predictor: Sync {
    fn prefix(&self) -> &str;
    fn ions(&self) -> &[Ion];
    fn has_rt(&self) -> bool;
    fn supports_rt(&self, form: &Form) -> bool;
    fn supports_ms2(&self, form: &Form, charge: u8) -> bool;
    fn batch_key(&self, form: &Form) -> usize;
    fn sessions(&self) -> Result<Vec<OnnxSession>>;
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>>;
    fn ms2(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>>;
    /// Whether the source predicts collision cross sections.
    fn has_ccs(&self) -> bool {
        false
    }
    /// Whether the source predicts the collision cross section of `form` at `charge`.
    fn supports_ccs(&self, _form: &Form, _charge: u8) -> bool {
        false
    }
    /// Collision cross sections (Å²) of `items`, one per item, in order; every item shares one
    /// [`Self::batch_key`].
    fn ccs(&self, _s: &mut [OnnxSession], _items: &[(&Form, u8)]) -> Result<Vec<f32>> {
        Err(Error::InvalidArg(format!("{} has no CCS model", self.prefix())))
    }
}

/// Mason-Schamp coefficient of the collision cross section to reduced mobility conversion for
/// N2 drift gas at 305 K, as in AlphaBase `ccs_to_mobility_bruker`: 1/K0 (Vs/cm2) =
/// CCS (Å²) x sqrt(reduced mass, Da) / charge / this coefficient, so its unit is
/// Å² Da^0.5 cm2/(V s).
pub const CCS_K0_COEFF: f64 = 1059.62245;
/// Mass (Da) of the drift gas, N2, in the reduced mass of [`ccs_to_k0`].
pub const DRIFT_GAS_MASS_DA: f64 = 28.0;

/// Reduced ion mobility 1/K0 (Vs/cm2) of an ion of collision cross section `ccs_a2` (Å²) at
/// `mz` and `charge` in N2: the Mason-Schamp equation [cite:mason1958_mobility] in the form
/// of AlphaBase `ccs_to_mobility_bruker` [cite:zeng2022_alphapeptdeep], with the reduced mass
/// of the ion (`mz` x `charge`) and [`DRIFT_GAS_MASS_DA`]. NaN at charge 0.
pub fn ccs_to_k0(ccs_a2: f64, mz: f64, charge: u8) -> f64 {
    if charge == 0 {
        return f64::NAN;
    }
    let z = f64::from(charge);
    let mass = mz * z;
    let mu = mass * DRIFT_GAS_MASS_DA / (mass + DRIFT_GAS_MASS_DA);
    ccs_a2 * mu.sqrt() / z / CCS_K0_COEFF
}

pub struct NativeRt {
    model: RtModel,
}

impl NativeRt {
    pub fn from_bytes(buf: &[u8]) -> Result<Self> {
        let model = RtModel::from_bytes(buf)
            .map_err(|e| Error::InvalidArg(format!("andes-rt weights: {e}")))?;
        Ok(Self { model })
    }

    pub fn load(path: &Path) -> Result<Self> {
        let model = RtModel::load(path)
            .map_err(|e| Error::InvalidArg(format!("andes-rt weights {}: {e}", path.display())))?;
        Ok(Self { model })
    }
}

impl Predictor for NativeRt {
    fn prefix(&self) -> &str {
        "andesrt"
    }
    fn ions(&self) -> &[Ion] {
        &[]
    }
    fn has_rt(&self) -> bool {
        true
    }
    fn supports_rt(&self, f: &Form) -> bool {
        f.rt_peptide().encode().is_some()
    }
    fn supports_ms2(&self, _: &Form, _: u8) -> bool {
        false
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(Vec::new())
    }
    fn rt(&self, _: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let mut scratch = Scratch::default();
        Ok(forms
            .iter()
            .map(|f| {
                self.model
                    .predict_with(&f.rt_peptide(), &mut scratch)
                    .unwrap_or(f32::NAN)
            })
            .collect())
    }
    fn ms2(&self, _: &mut [OnnxSession], _: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        Err(Error::InvalidArg("andes-rt has no MS2 model".into()))
    }
}

/// The bundled andes-ccs model: collision cross sections only, no RT or MS2.
pub struct NativeCcs {
    model: CcsModel,
}

impl NativeCcs {
    pub fn from_bytes(buf: &[u8]) -> Result<Self> {
        let model = CcsModel::from_bytes(buf)
            .map_err(|e| Error::InvalidArg(format!("andes-ccs weights: {e}")))?;
        Ok(Self { model })
    }
}

impl Predictor for NativeCcs {
    fn prefix(&self) -> &str {
        "andesccs"
    }
    fn ions(&self) -> &[Ion] {
        &[]
    }
    fn has_rt(&self) -> bool {
        false
    }
    fn supports_rt(&self, _: &Form) -> bool {
        false
    }
    fn supports_ms2(&self, _: &Form, _: u8) -> bool {
        false
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(Vec::new())
    }
    fn rt(&self, _: &mut [OnnxSession], _: &[&Form]) -> Result<Vec<f32>> {
        Err(Error::InvalidArg("andes-ccs has no RT model".into()))
    }
    fn ms2(&self, _: &mut [OnnxSession], _: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        Err(Error::InvalidArg("andes-ccs has no MS2 model".into()))
    }
    fn has_ccs(&self) -> bool {
        true
    }
    fn supports_ccs(&self, f: &Form, z: u8) -> bool {
        self.model.supports(&f.rt_peptide(), z)
    }
    fn ccs(&self, _: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<f32>> {
        let mut scratch = Scratch::default();
        Ok(items
            .iter()
            .map(|(f, z)| {
                self.model
                    .predict_with(&f.rt_peptide(), *z, &mut scratch)
                    .unwrap_or(f32::NAN)
            })
            .collect())
    }
}

const MS2_IONS: [Ion; 4] = [(true, 1), (true, 2), (false, 1), (false, 2)];

pub struct NativeMs2 {
    model: Ms2Model,
    /// The run's conditions at charge 0; [`Self::conditions`] sets the charge.
    run: Ms2Conditions,
}

impl NativeMs2 {
    pub fn from_bytes(
        buf: &[u8],
        nce: Option<f32>,
        activation: &str,
        instrument: &str,
    ) -> Result<Self> {
        let model = Ms2Model::from_bytes(buf)
            .map_err(|e| Error::InvalidArg(format!("andes-ms2 weights: {e}")))?;
        Ok(Self {
            model,
            run: Ms2Conditions::new(0, nce, activation, instrument),
        })
    }

    fn conditions(&self, charge: u8) -> Ms2Conditions {
        Ms2Conditions { charge, ..self.run }
    }
}

impl Predictor for NativeMs2 {
    fn prefix(&self) -> &str {
        "andesms2"
    }
    fn ions(&self) -> &[Ion] {
        &MS2_IONS
    }
    fn has_rt(&self) -> bool {
        false
    }
    fn supports_rt(&self, _: &Form) -> bool {
        false
    }
    fn supports_ms2(&self, f: &Form, z: u8) -> bool {
        z > 0 && f.seq.len() >= 2 && f.rt_peptide().encode().is_some()
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(Vec::new())
    }
    fn rt(&self, _: &mut [OnnxSession], _: &[&Form]) -> Result<Vec<f32>> {
        Err(Error::InvalidArg("andes-ms2 has no RT model".into()))
    }
    fn ms2(&self, _: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        let mut scratch = Ms2Scratch::default();
        items
            .iter()
            .map(|(f, z)| {
                let full = self
                    .model
                    .predict_with(&f.rt_peptide(), &self.conditions(*z), &mut scratch)
                    .ok_or_else(|| {
                        Error::Inference("andes-ms2 could not encode a peptidoform".into())
                    })?;
                let mut base = Vec::with_capacity(full.len() / N_ION * N_BASE_ION);
                for site in full.as_chunks::<N_ION>().0 {
                    base.extend_from_slice(&site[..N_BASE_ION]);
                }
                Ok(base)
            })
            .collect()
    }
}

#[derive(Deserialize)]
pub struct PeptDeepMeta {
    pub mod_dim: usize,
    pub mods: HashMap<String, Vec<f32>>,
    pub ms2_frag_types: Vec<String>,
    pub instrument_index: HashMap<String, i64>,
    pub unknown_instrument_index: i64,
}

pub const PEPTDEEP_FILES: [&str; 3] = [
    "peptdeep_rt_dynamic.json",
    "peptdeep_ms2_dynamic.json",
    "peptdeep_mods.json",
];

/// Manifest of the exported AlphaPeptDeep CCS graph (`aa_indices`, `mod_x`, `charges` ->
/// `ccs_pred`), loaded for `--predictor im=peptdeep`.
pub const PEPTDEEP_CCS_FILE: &str = "peptdeep_ccs_dynamic.json";

pub struct PeptDeep {
    dir: PathBuf,
    meta: PeptDeepMeta,
    nce: f32,
    instrument: i64,
    cols: [usize; 4],
    engine: Engine,
    load_rt: bool,
    load_ms2: bool,
    load_ccs: bool,
}

const PDEEP_IONS: [Ion; 4] = [(true, 1), (true, 2), (false, 1), (false, 2)];

/// One AlphaPeptDeep graph, for [`PeptDeep::slot`].
#[derive(Clone, Copy)]
enum Task {
    Rt,
    Ms2,
    Ccs,
}

impl PeptDeep {
    pub fn new(
        dir: &Path,
        nce: f32,
        instrument: &str,
        engine: Engine,
        load_rt: bool,
        load_ms2: bool,
        load_ccs: bool,
    ) -> Result<Self> {
        let need = [
            (load_rt, PEPTDEEP_FILES[0]),
            (load_ms2, PEPTDEEP_FILES[1]),
            (load_ccs, PEPTDEEP_CCS_FILE),
            (true, PEPTDEEP_FILES[2]),
        ];
        for (want, name) in need {
            if want && !dir.join(name).is_file() {
                return Err(Error::InvalidArg(format!(
                    "PeptDeep model file {} not found",
                    dir.join(name).display()
                )));
            }
        }
        let meta_path = dir.join(PEPTDEEP_FILES[2]);
        let file = File::open(&meta_path)
            .map_err(|e| Error::InvalidArg(format!("{}: {e}", meta_path.display())))?;
        let meta: PeptDeepMeta = serde_json::from_reader(std::io::BufReader::new(file))
            .map_err(|e| Error::InvalidArg(format!("{}: {e}", meta_path.display())))?;
        let col = |n: &str| {
            meta.ms2_frag_types
                .iter()
                .position(|f| f == n)
                .ok_or_else(|| {
                    Error::InvalidArg(format!(
                        "{}: ms2_frag_types has no {n}",
                        meta_path.display()
                    ))
                })
        };
        let cols = [col("b_z1")?, col("b_z2")?, col("y_z1")?, col("y_z2")?];
        let instrument = *meta
            .instrument_index
            .get(&instrument.to_uppercase())
            .unwrap_or(&meta.unknown_instrument_index);
        Ok(Self {
            dir: dir.to_path_buf(),
            meta,
            nce,
            instrument,
            cols,
            engine,
            load_rt,
            load_ms2,
            load_ccs,
        })
    }

    pub fn known_mods(&self) -> impl Iterator<Item = &str> {
        self.meta.mods.keys().map(String::as_str)
    }

    pub fn ms2_frag_types(&self) -> &[String] {
        &self.meta.ms2_frag_types
    }

    pub fn ms2_columns(&self) -> [usize; 4] {
        self.cols
    }

    fn supported(&self, f: &Form) -> bool {
        f.mods
            .iter()
            .all(|(s, m)| self.meta.mods.contains_key(&m.alphabase(*s, f.residue(*s))))
    }

    fn peptides<'f>(
        &'f self,
        forms: &[&'f Form],
        names: &'f [Vec<String>],
    ) -> Vec<PeptDeepPeptide<'f>> {
        forms
            .iter()
            .zip(names)
            .map(|(f, n)| PeptDeepPeptide {
                sequence: &f.seq,
                mods: f
                    .mods
                    .iter()
                    .zip(n)
                    .map(|((s, _), name)| (*s, self.meta.mods[name].as_slice()))
                    .collect(),
            })
            .collect()
    }

    fn names(forms: &[&Form]) -> Vec<Vec<String>> {
        forms
            .iter()
            .map(|f| {
                f.mods
                    .iter()
                    .map(|(s, m)| m.alphabase(*s, f.residue(*s)))
                    .collect()
            })
            .collect()
    }

    /// Session index of the RT, MS2 and CCS graphs, in the order [`Predictor::sessions`] loads
    /// the subset of them that is requested.
    fn slot(&self, task: Task) -> usize {
        match task {
            Task::Rt => 0,
            Task::Ms2 => usize::from(self.load_rt),
            Task::Ccs => usize::from(self.load_rt) + usize::from(self.load_ms2),
        }
    }
}

impl Predictor for PeptDeep {
    fn prefix(&self) -> &str {
        "pdeep"
    }
    fn ions(&self) -> &[Ion] {
        if self.load_ms2 {
            &PDEEP_IONS
        } else {
            &[]
        }
    }
    fn has_rt(&self) -> bool {
        self.load_rt
    }
    fn supports_rt(&self, f: &Form) -> bool {
        self.load_rt && self.supported(f)
    }
    fn supports_ms2(&self, f: &Form, z: u8) -> bool {
        self.load_ms2 && z > 0 && f.seq.len() >= 2 && self.supported(f)
    }
    fn batch_key(&self, f: &Form) -> usize {
        f.seq.len()
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        let mut s = Vec::new();
        if self.load_rt {
            s.push(self.engine.load(&self.dir, PEPTDEEP_FILES[0])?);
        }
        if self.load_ms2 {
            s.push(self.engine.load(&self.dir, PEPTDEEP_FILES[1])?);
        }
        if self.load_ccs {
            s.push(self.engine.load(&self.dir, PEPTDEEP_CCS_FILE)?);
        }
        Ok(s)
    }
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let names = Self::names(forms);
        let len = forms[0].seq.len();
        let batch = pack_rt_batch(&self.peptides(forms, &names), len, self.meta.mod_dim)?;
        let out = s[self.slot(Task::Rt)].run(&batch.as_inputs())?;
        let first = out
            .into_iter()
            .next()
            .ok_or_else(|| Error::Inference("PeptDeep RT produced no output".into()))?;
        Ok(first.data)
    }
    fn ms2(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        let len = items[0].0.seq.len();
        let forms: Vec<&Form> = items.iter().map(|(f, _)| *f).collect();
        let charges: Vec<u8> = items.iter().map(|(_, z)| *z).collect();
        let names = Self::names(&forms);
        let batch = pack_ms2_batch(
            &self.peptides(&forms, &names),
            &charges,
            len,
            self.meta.mod_dim,
            self.nce,
            self.instrument,
        )?;
        let outs = s[self.slot(Task::Ms2)].run(&batch.as_inputs())?;
        let out = outs
            .first()
            .ok_or_else(|| Error::Inference("PeptDeep MS2 produced no output".into()))?;
        if out.shape.len() != 3 || out.shape[1] != len - 1 {
            return Err(Error::Inference(format!(
                "PeptDeep MS2 output shape {:?}, expected [batch, {}, columns]",
                out.shape,
                len - 1
            )));
        }
        let (rows, ncol) = (out.shape[1], out.shape[2]);
        Ok((0..items.len())
            .map(|b| {
                let mut v = Vec::with_capacity(rows * 4);
                for r in 0..rows {
                    for (k, &c) in self.cols.iter().enumerate() {
                        let x = out.data[(b * rows + r) * ncol + c].max(0.0);
                        v.push(if PDEEP_IONS[k].1 > charges[b] { 0.0 } else { x });
                    }
                }
                v
            })
            .collect())
    }
    fn has_ccs(&self) -> bool {
        self.load_ccs
    }
    fn supports_ccs(&self, f: &Form, z: u8) -> bool {
        self.load_ccs && z > 0 && self.supported(f)
    }
    fn ccs(&self, s: &mut [OnnxSession], items: &[(&Form, u8)]) -> Result<Vec<f32>> {
        let len = items[0].0.seq.len();
        let forms: Vec<&Form> = items.iter().map(|(f, _)| *f).collect();
        let charges: Vec<u8> = items.iter().map(|(_, z)| *z).collect();
        let names = Self::names(&forms);
        let batch = pack_ccs_batch(
            &self.peptides(&forms, &names),
            &charges,
            len,
            self.meta.mod_dim,
        )?;
        let out = s[self.slot(Task::Ccs)]
            .run(&batch.as_inputs())?
            .into_iter()
            .next()
            .ok_or_else(|| Error::Inference("PeptDeep CCS produced no output".into()))?;
        if out.data.len() != items.len() {
            return Err(Error::Inference(format!(
                "PeptDeep CCS output shape {:?}, expected one value for each of {} peptides",
                out.shape,
                items.len()
            )));
        }
        Ok(out.data)
    }
}

pub const DEEPLC_FILE: &str = "deeplc_rt.json";

pub struct DeepLc {
    dir: PathBuf,
    engine: Engine,
}

impl DeepLc {
    pub fn new(dir: &Path, engine: Engine) -> Result<Self> {
        if !dir.join(DEEPLC_FILE).is_file() {
            return Err(Error::InvalidArg(format!(
                "DeepLC model file {} not found",
                dir.join(DEEPLC_FILE).display()
            )));
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            engine,
        })
    }

    pub fn peptide(f: &Form) -> DeepLcPeptide<'_> {
        let site = |s: usize, m: Mod| match m {
            m if m.nterm_residues().is_some() => 1,
            _ => s,
        };
        DeepLcPeptide {
            sequence: &f.seq,
            mods: f
                .mods
                .iter()
                .map(|&(s, m)| (site(s, m), m.composition()))
                .collect(),
        }
    }
}

impl Predictor for DeepLc {
    fn prefix(&self) -> &str {
        "deeplc"
    }
    fn ions(&self) -> &[Ion] {
        &[]
    }
    fn has_rt(&self) -> bool {
        true
    }
    fn supports_rt(&self, f: &Form) -> bool {
        deeplc::encode(&Self::peptide(f)).is_ok()
    }
    fn supports_ms2(&self, _: &Form, _: u8) -> bool {
        false
    }
    fn batch_key(&self, _: &Form) -> usize {
        0
    }
    fn sessions(&self) -> Result<Vec<OnnxSession>> {
        Ok(vec![self.engine.load(&self.dir, DEEPLC_FILE)?])
    }
    fn rt(&self, s: &mut [OnnxSession], forms: &[&Form]) -> Result<Vec<f32>> {
        let peps: Vec<DeepLcPeptide<'_>> = forms.iter().map(|f| Self::peptide(f)).collect();
        let inputs = deeplc::pack_batch(&peps)?;
        let out = s[0].run(&inputs)?;
        let first = out
            .into_iter()
            .next()
            .ok_or_else(|| Error::Inference("DeepLC produced no output".into()))?;
        Ok(first.data)
    }
    fn ms2(&self, _: &mut [OnnxSession], _: &[(&Form, u8)]) -> Result<Vec<Vec<f32>>> {
        Err(Error::InvalidArg("DeepLC has no MS2 model".into()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn engine() -> Engine {
        Engine {
            kind: BackendKind::Tract,
            opts: BackendOptions::default(),
        }
    }

    #[test]
    fn native_ms2_predicts_the_four_plain_channels_per_site() {
        let buf = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/fixtures/ms2_native/tiny.ams2"
        ))
        .unwrap();
        let p = NativeMs2::from_bytes(&buf, Some(28.0), "HCD-FTMS", "Q Exactive").unwrap();
        assert_eq!(p.prefix(), "andesms2");
        assert_eq!(p.ions().len(), 4);
        let (f, _) = form::parse_peptide("K.PEPM+15.99491TIDEK.R").unwrap();
        assert!(p.supports_ms2(&f, 2));
        assert!(!p.supports_ms2(&f, 0));
        let out = p.ms2(&mut [], &[(&f, 2), (&f, 3)]).unwrap();
        let sites = f.seq.len() - 1;
        assert_eq!(out.len(), 2);
        assert!(out.iter().all(|v| v.len() == sites * 4));
        assert!(out.iter().flatten().all(|x| x.is_finite()));
        assert!(p.rt(&mut [], &[&f]).is_err());
    }

    #[test]
    fn missing_model_files_are_named_in_the_error() {
        let dir = tempfile::tempdir().unwrap();
        let e = PeptDeep::new(dir.path(), 30.0, "QE", engine(), false, true, false)
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("peptdeep_ms2_dynamic.json"), "{e}");
        let e = PeptDeep::new(dir.path(), 30.0, "QE", engine(), false, false, true)
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains(PEPTDEEP_CCS_FILE), "{e}");
        let e = DeepLc::new(dir.path(), engine()).err().unwrap().to_string();
        assert!(e.contains("deeplc_rt.json"), "{e}");
        let e = engine()
            .load(dir.path(), "x.json")
            .err()
            .unwrap()
            .to_string();
        assert!(e.contains("x.json"), "{e}");
    }

    #[test]
    fn peptdeep_marks_forms_with_unknown_mods_unsupported() {
        let dir = tempfile::tempdir().unwrap();
        for f in &PEPTDEEP_FILES[..2] {
            std::fs::write(dir.path().join(f), "{}").unwrap();
        }
        let meta = r#"{"mod_dim": 2, "mods": {"Carbamidomethyl@C": [1.0, 0.0]},
            "ms2_frag_types": ["b_z1","b_z2","y_z1","y_z2"],
            "instrument_index": {"QE": 0}, "unknown_instrument_index": 7}"#;
        std::fs::write(dir.path().join(PEPTDEEP_FILES[2]), meta).unwrap();
        let p = PeptDeep::new(dir.path(), 30.0, "qe", engine(), true, true, false).unwrap();
        let (cam, _) = form::parse_peptide("K.PEPC+57.02146K.R").unwrap();
        let (ox, _) = form::parse_peptide("K.PEPM+15.99491K.R").unwrap();
        assert!(p.supports_rt(&cam) && p.supports_ms2(&cam, 2));
        assert!(!p.supports_rt(&ox) && !p.supports_ms2(&ox, 2));
        assert!(!p.supports_ms2(&cam, 0));
        let rt_only =
            PeptDeep::new(dir.path(), 30.0, "QE", engine(), true, false, false).unwrap();
        assert!(rt_only.ions().is_empty() && !rt_only.supports_ms2(&cam, 2));
        assert!(!p.has_ccs() && !p.supports_ccs(&cam, 2));
        std::fs::write(dir.path().join(PEPTDEEP_CCS_FILE), "{}").unwrap();
        let ccs = PeptDeep::new(dir.path(), 30.0, "QE", engine(), false, false, true).unwrap();
        assert!(ccs.has_ccs() && ccs.supports_ccs(&cam, 2));
        assert!(!ccs.supports_ccs(&cam, 0) && !ccs.supports_ccs(&ox, 2));
        assert!(!ccs.has_rt() && ccs.ions().is_empty());
        assert_eq!(ccs.slot(Task::Ccs), 0);
        assert_eq!(p.slot(Task::Ms2), 1);
        let all = PeptDeep::new(dir.path(), 30.0, "QE", engine(), true, true, true).unwrap();
        assert_eq!(all.slot(Task::Ccs), 2);
    }

    #[test]
    fn ccs_converts_to_the_reduced_mobility_of_alphabase() {
        assert!((ccs_to_k0(399.589142, 701.841133, 2) - 0.98792194).abs() < 1e-7);
        assert!((ccs_to_k0(674.160767, 991.824470, 3) - 1.11695641).abs() < 1e-7);
        assert!(ccs_to_k0(400.0, 700.0, 0).is_nan());
    }

    #[test]
    fn predictors_without_a_ccs_model_say_so() {
        let buf = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/fixtures/ms2_native/tiny.ams2"
        ))
        .unwrap();
        let p = NativeMs2::from_bytes(&buf, Some(28.0), "HCD-FTMS", "Q Exactive").unwrap();
        let (f, _) = form::parse_peptide("K.PEPTIDEK.R").unwrap();
        assert!(!p.has_ccs() && !p.supports_ccs(&f, 2));
        assert!(p.ccs(&mut [], &[(&f, 2)]).is_err());
    }
}
