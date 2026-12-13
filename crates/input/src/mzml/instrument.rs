//! Instrument detection from the mzML header: the instrument model term, or the mass
//! analyzer of the configuration that the MS2 scans reference.

use std::collections::HashMap;
use std::io::BufRead;

use quick_xml::{events::Event, Reader};

use model::InstrumentType;

use super::attr_str;
use super::cv::{
    CV_ANALYZER_AXIAL_LIT, CV_ANALYZER_FTICR, CV_ANALYZER_ION_TRAP, CV_ANALYZER_LINEAR_ION_TRAP,
    CV_ANALYZER_ORBITRAP, CV_ANALYZER_QUAD_ION_TRAP, CV_ANALYZER_RADIAL_LIT, CV_ANALYZER_TOF,
    CV_ANALYZER_TYPES, CV_MODEL_ORBITRAP_ASTRAL, CV_MODELS_SCIEX_QTOF, CV_MODEL_ORBITRAP_FUSION,
    CV_MODEL_Q_EXACTIVE, CV_MODEL_Q_EXACTIVE_HF, CV_MODEL_Q_EXACTIVE_HF_X,
    CV_MODEL_Q_EXACTIVE_PLUS, CV_MODEL_SCIEX, CV_MS_LEVEL,
};

/// What an instrument model term says about the configuration's analyzer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ModelHint {
    /// The model has this analyzer type.
    Known(InstrumentType),
    /// The brand-level SCIEX term ([`CV_MODEL_SCIEX`]): time-of-flight when the configuration
    /// declares no specific analyzer, as SCIEX's converter writes it for TripleTOF and ZenoTOF
    /// runs; otherwise the declared analyzer decides, since the term also covers QTRAP and
    /// triple quadrupole models.
    SciexBrand,
}

/// The analyzer type of one instrument configuration from its first recognised analyzer
/// (`analyzer`), its model term (`model`) and whether it declares any specific analyzer type
/// (`specific`). An ion-trap analyzer always wins; a model wins over a high-resolution analyzer,
/// except that a model implying time-of-flight never overrides declared analyzers none of which
/// is time-of-flight (a quadrupole-only configuration stays unknown).
fn configuration_type(
    analyzer: Option<InstrumentType>,
    model: Option<ModelHint>,
    specific: bool,
) -> Option<InstrumentType> {
    if analyzer == Some(InstrumentType::LowRes) {
        return analyzer;
    }
    match model {
        Some(ModelHint::SciexBrand) if !specific => Some(InstrumentType::TOF),
        Some(ModelHint::SciexBrand) => analyzer,
        Some(ModelHint::Known(InstrumentType::TOF))
            if specific && analyzer != Some(InstrumentType::TOF) =>
        {
            analyzer
        }
        Some(ModelHint::Known(t)) => Some(t),
        None => analyzer,
    }
}

/// The MS2 analyser of the run: the most frequent analyser among the first MS2 spectra whose
/// instrument configuration is known, else the run's default configuration, else its only one.
pub fn detect_instrument_type<R: BufRead>(reader: R) -> Option<InstrumentType> {
    let header = read_header(reader);
    let counts = header.ms2.iter().filter_map(|(_, t)| *t).fold(
        HashMap::<InstrumentType, usize>::new(),
        |mut m, t| {
            *m.entry(t).or_insert(0) += 1;
            m
        },
    );
    counts
        .iter()
        .max_by_key(|(&k, &n)| (n, std::cmp::Reverse(k as u8)))
        .map(|(&t, _)| t)
        .or(header.fallback)
}

/// The id and MS2 analyser of each of the first MS2 spectra, in file order, to pair with the
/// activation read from the same spectrum. When no spectrum's configuration is known, every
/// spectrum takes the run's default configuration, else its only one, as
/// [`detect_instrument_type`] does; otherwise a spectrum of an unknown configuration has none.
pub fn detect_ms2_analysers<R: BufRead>(reader: R) -> Vec<(String, Option<InstrumentType>)> {
    let header = read_header(reader);
    if header.ms2.iter().any(|(_, t)| t.is_some()) {
        return header.ms2;
    }
    header
        .ms2
        .into_iter()
        .map(|(id, _)| (id, header.fallback))
        .collect()
}

/// The first MS2 spectra of an mzML file with the analyser type of the configuration each
/// references (`None` when it is not known), and the fallback analyser: the run's default
/// configuration, else its only configuration.
struct Header {
    ms2: Vec<(String, Option<InstrumentType>)>,
    fallback: Option<InstrumentType>,
}

fn read_header<R: BufRead>(reader: R) -> Header {
    let mut xml = Reader::from_reader(reader);
    xml.trim_text(true);

    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum S {
        Outside,
        ReferenceableParamGroupList,
        ReferenceableParamGroup,
        InstrumentConfigurationList,
        InstrumentConfiguration,
        ComponentListAnalyzer,
        Run,
        Spectrum,
        Scan,
    }

    let mut state = S::Outside;
    let mut buf: Vec<u8> = Vec::with_capacity(4096);

    let mut ic_map: HashMap<String, InstrumentType> = HashMap::new();
    let mut current_ic_id: Option<String> = None;
    let mut current_ic_model: Option<ModelHint> = None;
    let mut current_ic_analyzer: Option<InstrumentType> = None;
    let mut current_ic_specific = false;

    let mut rpg_map: HashMap<String, ModelHint> = HashMap::new();
    let mut current_rpg_id: Option<String> = None;
    let mut current_rpg_type: Option<ModelHint> = None;

    let mut default_ic_ref: Option<String> = None;

    let mut ms2: Vec<(String, Option<InstrumentType>)> = Vec::new();
    let mut current_spec_id = String::new();
    let mut current_spec_is_ms2: Option<bool> = None;
    let mut current_spec_ic_ref: Option<String> = None;
    let mut ms2_seen: usize = 0;

    const MAX_PEEK: usize = 64;

    loop {
        buf.clear();
        let event = match xml.read_event_into(&mut buf) {
            Ok(e) => e,
            Err(_) => break,
        };
        match event {
            Event::Eof => break,

            Event::Start(ref e) => {
                let tag = e.local_name().as_ref().to_owned();
                match tag.as_slice() {
                    b"referenceableParamGroupList" if state == S::Outside => {
                        state = S::ReferenceableParamGroupList;
                    }
                    b"referenceableParamGroup" if state == S::ReferenceableParamGroupList => {
                        current_rpg_id = attr_str(e, b"id");
                        current_rpg_type = None;
                        state = S::ReferenceableParamGroup;
                    }
                    b"instrumentConfigurationList" if state == S::Outside => {
                        state = S::InstrumentConfigurationList;
                    }
                    b"instrumentConfiguration" if state == S::InstrumentConfigurationList => {
                        current_ic_id = attr_str(e, b"id");
                        current_ic_model = None;
                        current_ic_analyzer = None;
                        current_ic_specific = false;
                        state = S::InstrumentConfiguration;
                    }
                    b"analyzer" if state == S::InstrumentConfiguration => {
                        state = S::ComponentListAnalyzer;
                    }
                    b"run" if state == S::Outside => {
                        default_ic_ref = attr_str(e, b"defaultInstrumentConfigurationRef");
                        state = S::Run;
                    }
                    b"spectrum" if state == S::Run => {
                        current_spec_id = attr_str(e, b"id").unwrap_or_default();
                        current_spec_is_ms2 = None;
                        current_spec_ic_ref = None;
                        state = S::Spectrum;
                    }
                    b"scan" if state == S::Spectrum => {
                        if let Some(r) = attr_str(e, b"instrumentConfigurationRef") {
                            current_spec_ic_ref = Some(r);
                        }
                        state = S::Scan;
                    }
                    _ => {}
                }
            }

            Event::Empty(ref e) => {
                let tag = e.local_name().as_ref().to_owned();
                if tag == b"scan" && state == S::Spectrum {
                    if let Some(r) = attr_str(e, b"instrumentConfigurationRef") {
                        current_spec_ic_ref = Some(r);
                    }
                }
                if tag == b"referenceableParamGroupRef" && state == S::InstrumentConfiguration {
                    if let Some(r) = attr_str(e, b"ref") {
                        if let Some(&t) = rpg_map.get(&r) {
                            current_ic_model = Some(t);
                        }
                    }
                }
                if tag == b"cvParam" {
                    let acc = attr_str(e, b"accession").unwrap_or_default();
                    match state {
                        S::ComponentListAnalyzer => {
                            current_ic_specific |= CV_ANALYZER_TYPES.contains(&acc.as_str());
                            let typ = match acc.as_str() {
                                CV_ANALYZER_ORBITRAP => Some(InstrumentType::QExactive),
                                CV_ANALYZER_FTICR => Some(InstrumentType::HighRes),
                                CV_ANALYZER_TOF => Some(InstrumentType::TOF),
                                CV_ANALYZER_ION_TRAP
                                | CV_ANALYZER_QUAD_ION_TRAP
                                | CV_ANALYZER_RADIAL_LIT
                                | CV_ANALYZER_AXIAL_LIT
                                | CV_ANALYZER_LINEAR_ION_TRAP => Some(InstrumentType::LowRes),
                                _ => None,
                            };
                            if let Some(t) = typ {
                                current_ic_analyzer.get_or_insert(t);
                            }
                        }
                        S::InstrumentConfiguration => {
                            let cv_name = attr_str(e, b"name").unwrap_or_default();
                            if let Some(t) = instrument_model_type(acc.as_str(), &cv_name) {
                                current_ic_model = Some(t);
                            }
                        }
                        S::ReferenceableParamGroup => {
                            let cv_name = attr_str(e, b"name").unwrap_or_default();
                            if current_rpg_type.is_none() {
                                if let Some(t) = instrument_model_type(acc.as_str(), &cv_name) {
                                    current_rpg_type = Some(t);
                                }
                            }
                        }
                        S::Spectrum => {
                            if acc == CV_MS_LEVEL {
                                let val = attr_str(e, b"value").unwrap_or_default();
                                current_spec_is_ms2 = Some(val == "2");
                            }
                        }
                        _ => {}
                    }
                }
            }

            Event::End(ref e) => {
                let tag = e.local_name().as_ref().to_owned();
                match tag.as_slice() {
                    b"referenceableParamGroup" if state == S::ReferenceableParamGroup => {
                        if let (Some(id), Some(t)) =
                            (current_rpg_id.take(), current_rpg_type.take())
                        {
                            rpg_map.insert(id, t);
                        }
                        state = S::ReferenceableParamGroupList;
                    }
                    b"referenceableParamGroupList" if state == S::ReferenceableParamGroupList => {
                        state = S::Outside;
                    }
                    b"analyzer" if state == S::ComponentListAnalyzer => {
                        state = S::InstrumentConfiguration;
                    }
                    b"instrumentConfiguration" if state == S::InstrumentConfiguration => {
                        let ic_type = configuration_type(
                            current_ic_analyzer.take(),
                            current_ic_model.take(),
                            std::mem::take(&mut current_ic_specific),
                        );
                        if let (Some(id), Some(t)) = (current_ic_id.take(), ic_type) {
                            ic_map.insert(id, t);
                        }
                        state = S::InstrumentConfigurationList;
                    }
                    b"instrumentConfigurationList" if state == S::InstrumentConfigurationList => {
                        state = S::Outside;
                    }
                    b"scan" if state == S::Scan => {
                        state = S::Spectrum;
                    }
                    b"spectrum" if state == S::Spectrum => {
                        let is_ms2 = current_spec_is_ms2.unwrap_or(false);
                        if is_ms2 {
                            let ic_ref = current_spec_ic_ref
                                .clone()
                                .or_else(|| default_ic_ref.clone());
                            let t = ic_ref.and_then(|r| ic_map.get(&r).copied());
                            ms2.push((std::mem::take(&mut current_spec_id), t));
                            ms2_seen += 1;
                            if ms2_seen >= MAX_PEEK {
                                break;
                            }
                        }
                        current_spec_is_ms2 = None;
                        current_spec_ic_ref = None;
                        state = S::Run;
                    }
                    b"run" if state == S::Run => {
                        state = S::Outside;
                    }
                    _ => {}
                }
            }

            _ => {}
        }
    }

    let fallback = default_ic_ref
        .as_ref()
        .and_then(|r| ic_map.get(r).copied())
        .or_else(|| {
            (ic_map.len() == 1)
                .then(|| ic_map.values().next().copied())
                .flatten()
        });
    Header { ms2, fallback }
}

fn instrument_model_type(acc: &str, name: &str) -> Option<ModelHint> {
    let known = match acc {
        CV_MODEL_ORBITRAP_ASTRAL => InstrumentType::OrbitrapAstral,
        CV_MODEL_Q_EXACTIVE
        | CV_MODEL_Q_EXACTIVE_HF
        | CV_MODEL_Q_EXACTIVE_HF_X
        | CV_MODEL_Q_EXACTIVE_PLUS
        | CV_MODEL_ORBITRAP_FUSION => InstrumentType::QExactive,
        CV_MODEL_SCIEX => return Some(ModelHint::SciexBrand),
        _ if CV_MODELS_SCIEX_QTOF.contains(&acc) => InstrumentType::TOF,
        _ if name.to_ascii_lowercase().contains("astral") => InstrumentType::OrbitrapAstral,
        _ => return None,
    };
    Some(ModelHint::Known(known))
}
