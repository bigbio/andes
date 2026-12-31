//! `--predict` and `--predictor`: the predicted properties, the model chosen for each, and the
//! [`PredictPlan`] that resolves both once at start-up for every reader (the PIN predictors,
//! the DIA pool size, the cross-link MS2 features).

use clap::ValueEnum;
use onnx_infer::predictors::{DEEPLC_FILE, PEPTDEEP_CCS_FILE, PEPTDEEP_FILES};

/// One `--predict` entry: a predicted property whose features are added to the PIN.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, ValueEnum)]
pub(crate) enum PredictProperty {
    /// Retention-time deviation from the predicted retention time
    #[value(name = "rt")]
    Rt,
    /// Spectral similarity to the predicted fragment intensities
    #[value(name = "ms2")]
    Ms2,
    /// Ion-mobility (1/K0) deviation from the predicted CCS (DIA, diaPASEF)
    #[value(name = "im")]
    Im,
    /// De novo decoder log-probability of each peptidoform against its own spectrum
    #[value(name = "novo")]
    Novo,
    /// No predicted features
    #[value(name = "none")]
    None,
}

impl PredictProperty {
    /// The property as `--predict` spells it.
    pub(crate) fn name(self) -> &'static str {
        match self {
            PredictProperty::Rt => "rt",
            PredictProperty::Ms2 => "ms2",
            PredictProperty::Im => "im",
            PredictProperty::Novo => "novo",
            PredictProperty::None => "none",
        }
    }
}

/// The retention-time model of `--predictor rt=MODEL`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RtModel {
    /// The bundled andes-rt model.
    Andes,
    /// AlphaPeptDeep, from --predictor-models.
    PeptDeep,
    /// DeepLC, from --predictor-models.
    DeepLc,
}

/// The fragment-intensity model of `--predictor ms2=MODEL`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Ms2Model {
    /// The bundled andes-ms2 model.
    Andes,
    /// AlphaPeptDeep, from --predictor-models.
    PeptDeep,
}

/// The ion-mobility model of `--predictor im=MODEL`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ImModel {
    /// The bundled andes-ccs model.
    Andes,
    /// The AlphaPeptDeep CCS model, from --predictor-models.
    PeptDeep,
}

/// One `--predictor` entry, `PROP=MODEL`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PredictorChoice {
    Rt(RtModel),
    Ms2(Ms2Model),
    Im(ImModel),
}

impl PredictorChoice {
    /// The property the entry sets the model of.
    pub(crate) fn property(self) -> PredictProperty {
        match self {
            PredictorChoice::Rt(_) => PredictProperty::Rt,
            PredictorChoice::Ms2(_) => PredictProperty::Ms2,
            PredictorChoice::Im(_) => PredictProperty::Im,
        }
    }

    /// The entry as `--predictor` spells it, `rt=peptdeep`.
    pub(crate) fn text(self) -> &'static str {
        match self {
            PredictorChoice::Rt(RtModel::Andes) => "rt=andes",
            PredictorChoice::Rt(RtModel::PeptDeep) => "rt=peptdeep",
            PredictorChoice::Rt(RtModel::DeepLc) => "rt=deeplc",
            PredictorChoice::Ms2(Ms2Model::Andes) => "ms2=andes",
            PredictorChoice::Ms2(Ms2Model::PeptDeep) => "ms2=peptdeep",
            PredictorChoice::Im(ImModel::Andes) => "im=andes",
            PredictorChoice::Im(ImModel::PeptDeep) => "im=peptdeep",
        }
    }
}

/// The values of `--predictor` with their help, as `--help` and DOCS.md list them.
pub(crate) const PREDICTORS: &[(&str, &str)] = &[
    ("rt=andes", "bundled andes-rt model (default)"),
    ("rt=peptdeep", "AlphaPeptDeep"),
    ("rt=deeplc", "DeepLC"),
    ("ms2=andes", "bundled andes-ms2 model (default)"),
    ("ms2=peptdeep", "AlphaPeptDeep"),
    ("im=andes", "bundled andes-ccs model (default)"),
    ("im=peptdeep", "AlphaPeptDeep CCS"),
];

/// Parses one `--predictor` entry, `PROP=MODEL`. The error names the valid properties, or the
/// valid models of the property.
pub(crate) fn parse_predictor(s: &str) -> Result<PredictorChoice, String> {
    let Some((prop, model)) = s.split_once('=') else {
        return Err(format!(
            "invalid predictor entry `{s}`: expected PROP=MODEL with PROP rt|ms2|im"
        ));
    };
    let models = match prop {
        "rt" => "andes|peptdeep|deeplc",
        "ms2" => "andes|peptdeep",
        "im" => "andes|peptdeep",
        _ => {
            return Err(format!(
                "invalid predictor entry `{s}`: unknown property `{prop}`, expected rt|ms2|im"
            ));
        }
    };
    match (prop, model) {
        ("rt", "andes") => Ok(PredictorChoice::Rt(RtModel::Andes)),
        ("rt", "peptdeep") => Ok(PredictorChoice::Rt(RtModel::PeptDeep)),
        ("rt", "deeplc") => Ok(PredictorChoice::Rt(RtModel::DeepLc)),
        ("ms2", "andes") => Ok(PredictorChoice::Ms2(Ms2Model::Andes)),
        ("ms2", "peptdeep") => Ok(PredictorChoice::Ms2(Ms2Model::PeptDeep)),
        ("im", "andes") => Ok(PredictorChoice::Im(ImModel::Andes)),
        ("im", "peptdeep") => Ok(PredictorChoice::Im(ImModel::PeptDeep)),
        _ => Err(format!(
            "invalid predictor entry `{s}`: the {prop} models are {models}"
        )),
    }
}

/// The model of each predicted property, `None` for a property not predicted. Built once by
/// [`PredictPlan::resolve`] from `--predict` and `--predictor`; every reader uses it instead of
/// the two lists.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct PredictPlan {
    pub(crate) rt: Option<RtModel>,
    pub(crate) ms2: Option<Ms2Model>,
    pub(crate) im: Option<ImModel>,
    /// Whether the de novo decoder writes its columns. It has one model, read from
    /// `--predictor-models`, so `--predictor` takes no `novo=` entry.
    pub(crate) novo: bool,
}

impl PredictPlan {
    /// The plan of the `--predict` properties with the `--predictor` models, andes where no
    /// model is named. Fails when `none` comes with another property, a property is named
    /// twice in `predictor` or is not in `predict`.
    pub(crate) fn resolve(
        predict: &[PredictProperty],
        predictor: &[PredictorChoice],
    ) -> Result<Self, String> {
        let wants = |p: PredictProperty| predict.contains(&p);
        if wants(PredictProperty::None) && predict.iter().any(|&p| p != PredictProperty::None) {
            return Err("--predict none cannot be combined with other entries".into());
        }
        for (i, c) in predictor.iter().enumerate() {
            let prop = c.property();
            if predictor[..i].iter().any(|d| d.property() == prop) {
                return Err(format!(
                    "--predictor names {} twice: give one model per property",
                    prop.name()
                ));
            }
            if !wants(prop) {
                return Err(format!(
                    "--predictor {}: {} is not in --predict; add it to --predict or drop the entry",
                    c.text(),
                    prop.name()
                ));
            }
        }
        let chosen = |p: PredictProperty| predictor.iter().copied().find(|c| c.property() == p);
        let rt = wants(PredictProperty::Rt).then(|| match chosen(PredictProperty::Rt) {
            Some(PredictorChoice::Rt(m)) => m,
            _ => RtModel::Andes,
        });
        let ms2 = wants(PredictProperty::Ms2).then(|| match chosen(PredictProperty::Ms2) {
            Some(PredictorChoice::Ms2(m)) => m,
            _ => Ms2Model::Andes,
        });
        let im = wants(PredictProperty::Im).then(|| match chosen(PredictProperty::Im) {
            Some(PredictorChoice::Im(m)) => m,
            _ => ImModel::Andes,
        });
        Ok(Self {
            rt,
            ms2,
            im,
            novo: wants(PredictProperty::Novo),
        })
    }

    /// Whether no property of a peptide is predicted. The de novo decoder is not one of them: it
    /// reads a spectrum rather than predicting a peptide's properties, and the search loads it on
    /// its own, so a plan holding only `novo` builds no predictor.
    pub(crate) fn is_empty(&self) -> bool {
        self.rt.is_none() && self.ms2.is_none() && self.im.is_none()
    }

    /// Whether a property uses AlphaPeptDeep.
    pub(crate) fn peptdeep(&self) -> bool {
        self.rt == Some(RtModel::PeptDeep)
            || self.ms2 == Some(Ms2Model::PeptDeep)
            || self.im == Some(ImModel::PeptDeep)
    }

    /// The entries that load a third-party model from --predictor-models, as written.
    pub(crate) fn third_party(&self) -> Vec<&'static str> {
        let rt = self
            .rt
            .filter(|&m| m != RtModel::Andes)
            .map(PredictorChoice::Rt);
        let ms2 = self
            .ms2
            .filter(|&m| m != Ms2Model::Andes)
            .map(PredictorChoice::Ms2);
        let im = self
            .im
            .filter(|&m| m != ImModel::Andes)
            .map(PredictorChoice::Im);
        [rt, ms2, im]
            .into_iter()
            .flatten()
            .map(PredictorChoice::text)
            .collect()
    }

    /// The files of --predictor-models that the chosen third-party models read.
    pub(crate) fn model_files(&self) -> Vec<&'static str> {
        let mut files = Vec::new();
        if self.rt == Some(RtModel::PeptDeep) {
            files.push(PEPTDEEP_FILES[0]);
        }
        if self.ms2 == Some(Ms2Model::PeptDeep) {
            files.push(PEPTDEEP_FILES[1]);
        }
        if self.im == Some(ImModel::PeptDeep) {
            files.push(PEPTDEEP_CCS_FILE);
        }
        if self.peptdeep() {
            files.push(PEPTDEEP_FILES[2]);
        }
        if self.rt == Some(RtModel::DeepLc) {
            files.push(DEEPLC_FILE);
        }
        files
    }
}
