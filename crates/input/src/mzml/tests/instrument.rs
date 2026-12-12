//! Tests of instrument detection from the mzML header.

use std::io::Cursor;

use model::InstrumentType;

use super::*;
use crate::mzml::detect_instrument_type;

fn wrap_with_instrument_configs(
    instrument_configs: &str,
    default_ic_ref: &str,
    spectra_xml: &str,
) -> String {
    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml">
  <instrumentConfigurationList count="1">
    {instrument_configs}
  </instrumentConfigurationList>
  <run id="r" defaultInstrumentConfigurationRef="{default_ic_ref}">
    <spectrumList count="1" defaultDataProcessingRef="dp">
      {spectra_xml}
    </spectrumList>
  </run>
</mzML>"#
    )
}

fn ic_block(id: &str, analyzer_cv: &str) -> String {
    format!(
        r#"<instrumentConfiguration id="{id}">
              <componentList count="3">
                <source order="1">
                  <cvParam accession="MS:1000398" name="nanoelectrospray" value=""/>
                </source>
                <analyzer order="2">
                  <cvParam accession="{analyzer_cv}" name="" value=""/>
                </analyzer>
                <detector order="3">
                  <cvParam accession="MS:1000624" name="inductive detector" value=""/>
                </detector>
              </componentList>
            </instrumentConfiguration>"#
    )
}

fn ms2_spectrum_with_ic_ref(ic_ref: &str) -> String {
    let mz_b64 = encode_f64_b64(&[100.0]);
    let int_b64 = encode_f64_b64(&[1000.0]);
    format!(
        r#"<spectrum index="0" id="scan=1" defaultArrayLength="1">
              <cvParam accession="MS:1000511" name="ms level" value="2"/>
              <scanList count="1">
                <scan instrumentConfigurationRef="{ic_ref}"/>
              </scanList>
              <precursorList count="1">
                <precursor>
                  <selectedIonList count="1">
                    <selectedIon>
                      <cvParam accession="MS:1000744" name="selected ion m/z" value="500.5"/>
                    </selectedIon>
                  </selectedIonList>
                </precursor>
              </precursorList>
              <binaryDataArrayList count="2">
                {mz}
                {int}
              </binaryDataArrayList>
            </spectrum>"#,
        mz = bda_plain("MS:1000514", &mz_b64),
        int = bda_plain("MS:1000515", &int_b64),
    )
}

#[test]
fn detect_instrument_orbitrap_analyzer_to_qexactive() {
    let xml = wrap_with_instrument_configs(
        &ic_block("IC1", "MS:1000484"),
        "IC1",
        &ms2_spectrum_with_ic_ref("IC1"),
    );
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::QExactive));
}

#[test]
fn detect_instrument_ion_trap_analyzer_to_lowres() {
    let xml = wrap_with_instrument_configs(
        &ic_block("IC1", "MS:1000291"),
        "IC1",
        &ms2_spectrum_with_ic_ref("IC1"),
    );
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::LowRes));
}

#[test]
fn detect_instrument_quad_ion_trap_to_lowres() {
    let xml = wrap_with_instrument_configs(
        &ic_block("IC1", "MS:1000082"),
        "IC1",
        &ms2_spectrum_with_ic_ref("IC1"),
    );
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::LowRes));
}

#[test]
fn detect_instrument_fticr_to_highres() {
    let xml = wrap_with_instrument_configs(
        &ic_block("IC1", "MS:1000079"),
        "IC1",
        &ms2_spectrum_with_ic_ref("IC1"),
    );
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::HighRes));
}

#[test]
fn detect_instrument_tof_analyzer() {
    let xml = wrap_with_instrument_configs(
        &ic_block("IC1", "MS:1000084"),
        "IC1",
        &ms2_spectrum_with_ic_ref("IC1"),
    );
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::TOF));
}

#[test]
fn detect_instrument_ms2_referenced_ic_wins_pxd001819_pattern() {
    let ics = format!(
        "{}\n{}",
        ic_block("IC1", "MS:1000484"),
        ic_block("IC2", "MS:1000264"),
    );
    let xml = wrap_with_instrument_configs(&ics, "IC1", &ms2_spectrum_with_ic_ref("IC2"));
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::LowRes));
}

#[test]
fn detect_instrument_falls_back_to_default_ic_when_scan_lacks_ref() {
    let mz_b64 = encode_f64_b64(&[100.0]);
    let int_b64 = encode_f64_b64(&[1000.0]);
    let spec = format!(
        r#"<spectrum index="0" id="scan=1" defaultArrayLength="1">
              <cvParam accession="MS:1000511" name="ms level" value="2"/>
              <scanList count="1"><scan/></scanList>
              <precursorList count="1">
                <precursor>
                  <selectedIonList count="1">
                    <selectedIon>
                      <cvParam accession="MS:1000744" name="selected ion m/z" value="500.5"/>
                    </selectedIon>
                  </selectedIonList>
                </precursor>
              </precursorList>
              <binaryDataArrayList count="2">
                {mz}
                {int}
              </binaryDataArrayList>
            </spectrum>"#,
        mz = bda_plain("MS:1000514", &mz_b64),
        int = bda_plain("MS:1000515", &int_b64),
    );
    let xml = wrap_with_instrument_configs(&ic_block("IC1", "MS:1000484"), "IC1", &spec);
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::QExactive));
}

#[test]
fn detect_instrument_returns_none_when_no_ic_info() {
    let mz_b64 = encode_f64_b64(&[100.0]);
    let int_b64 = encode_f64_b64(&[1000.0]);
    let spec = ms2_spectrum_xml(
        "scan=1",
        &bda_plain("MS:1000514", &mz_b64),
        &bda_plain("MS:1000515", &int_b64),
        500.5,
        None,
    );
    let xml = wrap_spectra(&spec);
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, None);
}

#[test]
fn detect_instrument_qexactive_model_cv_param() {
    let ic = r#"<instrumentConfiguration id="IC1">
            <cvParam accession="MS:1001911" name="Q Exactive" value=""/>
            <componentList count="3">
              <source order="1">
                <cvParam accession="MS:1000398" name="nanoelectrospray" value=""/>
              </source>
              <analyzer order="2"/>
              <detector order="3"/>
            </componentList>
          </instrumentConfiguration>"#;
    let xml = wrap_with_instrument_configs(ic, "IC1", &ms2_spectrum_with_ic_ref("IC1"));
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::QExactive));
}

fn sciex_ic(model_acc: &str, model_name: &str) -> String {
    format!(
        r#"<instrumentConfiguration id="IC1">
            <cvParam cvRef="MS" accession="{model_acc}" name="{model_name}" />
            <componentList count="3">
              <source order="1"><cvParam cvRef="MS" accession="MS:1000008" name="ionization type" /></source>
              <analyzer order="2"><cvParam cvRef="MS" accession="MS:1000443" name="mass analyzer type" /></analyzer>
              <detector order="3"><cvParam cvRef="MS" accession="MS:1000026" name="detector type" /></detector>
            </componentList>
          </instrumentConfiguration>"#
    )
}

#[test]
fn detect_instrument_sciex_converter_header_is_tof() {
    let ic = sciex_ic("MS:1000121", "AB SCIEX instrument model");
    let xml = wrap_with_instrument_configs(&ic, "IC1", &ms2_spectrum_with_ic_ref("IC1"));
    assert_eq!(
        detect_instrument_type(Cursor::new(xml)),
        Some(InstrumentType::TOF)
    );
}

#[test]
fn detect_instrument_tripletof_model_is_tof() {
    let ic = sciex_ic("MS:1002533", "TripleTOF 6600");
    let xml = wrap_with_instrument_configs(&ic, "IC1", &ms2_spectrum_with_ic_ref("IC1"));
    assert_eq!(
        detect_instrument_type(Cursor::new(xml)),
        Some(InstrumentType::TOF)
    );
}

#[test]
fn detect_instrument_qtrap_model_is_not_tof() {
    let ic = sciex_ic("MS:1000931", "QTRAP 5500");
    let xml = wrap_with_instrument_configs(&ic, "IC1", &ms2_spectrum_with_ic_ref("IC1"));
    assert_eq!(detect_instrument_type(Cursor::new(xml)), None);
}

fn sciex_ic_with_analyzers(
    model_acc: &str,
    model_name: &str,
    analyzers: &[(&str, &str)],
) -> String {
    let analyzers: String = analyzers
        .iter()
        .enumerate()
        .map(|(i, (acc, name))| {
            format!(
                r#"<analyzer order="{}"><cvParam cvRef="MS" accession="{acc}" name="{name}" /></analyzer>"#,
                i + 2
            )
        })
        .collect();
    format!(
        r#"<instrumentConfiguration id="IC1">
            <cvParam cvRef="MS" accession="{model_acc}" name="{model_name}" />
            <componentList count="4">
              <source order="1"><cvParam cvRef="MS" accession="MS:1000073" name="electrospray ionization" /></source>
              {analyzers}
              <detector order="9"><cvParam cvRef="MS" accession="MS:1000253" name="electron multiplier" /></detector>
            </componentList>
          </instrumentConfiguration>"#
    )
}

fn detected(ic: &str) -> Option<InstrumentType> {
    let xml = wrap_with_instrument_configs(ic, "IC1", &ms2_spectrum_with_ic_ref("IC1"));
    detect_instrument_type(Cursor::new(xml))
}

#[test]
fn the_generic_sciex_model_with_only_the_generic_analyzer_is_tof() {
    let ic = sciex_ic_with_analyzers(
        "MS:1000121",
        "SCIEX instrument model",
        &[("MS:1000443", "mass analyzer type")],
    );
    assert_eq!(detected(&ic), Some(InstrumentType::TOF));
    let ic = sciex_ic_with_analyzers("MS:1000121", "SCIEX instrument model", &[]);
    assert_eq!(detected(&ic), Some(InstrumentType::TOF));
}

#[test]
fn the_generic_sciex_model_with_a_quadrupole_and_linear_trap_is_not_tof() {
    let ic = sciex_ic_with_analyzers(
        "MS:1000121",
        "SCIEX instrument model",
        &[
            ("MS:1000081", "quadrupole"),
            ("MS:1000078", "axial ejection linear ion trap"),
        ],
    );
    assert_eq!(detected(&ic), Some(InstrumentType::LowRes));
}

#[test]
fn a_quadrupole_only_configuration_does_not_inherit_tof_from_a_model_term() {
    for (acc, name) in [
        ("MS:1000121", "SCIEX instrument model"),
        ("MS:1002533", "TripleTOF 6600"),
    ] {
        let ic = sciex_ic_with_analyzers(acc, name, &[("MS:1000081", "quadrupole")]);
        assert_eq!(detected(&ic), None, "{name}");
    }
}

#[test]
fn the_generic_sciex_model_with_a_declared_tof_analyzer_is_tof() {
    let ic = sciex_ic_with_analyzers(
        "MS:1000121",
        "SCIEX instrument model",
        &[("MS:1000081", "quadrupole"), ("MS:1000084", "time-of-flight")],
    );
    assert_eq!(detected(&ic), Some(InstrumentType::TOF));
}

#[test]
fn a_qtrap_6500_model_is_not_tof_and_a_tripletof_6600_model_is() {
    let ic = sciex_ic("MS:1002581", "QTRAP 6500");
    assert_eq!(detected(&ic), None);
    let ic = sciex_ic_with_analyzers(
        "MS:1002581",
        "QTRAP 6500",
        &[
            ("MS:1000081", "quadrupole"),
            ("MS:1000078", "axial ejection linear ion trap"),
        ],
    );
    assert_eq!(detected(&ic), Some(InstrumentType::LowRes));
    let ic = sciex_ic("MS:1002533", "TripleTOF 6600");
    assert_eq!(detected(&ic), Some(InstrumentType::TOF));
    let ic = sciex_ic_with_analyzers(
        "MS:1002533",
        "TripleTOF 6600",
        &[("MS:1000081", "quadrupole"), ("MS:1000084", "time-of-flight")],
    );
    assert_eq!(detected(&ic), Some(InstrumentType::TOF));
}

#[test]
fn detect_instrument_astral_model_in_referenceable_param_group() {
    let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml">
  <referenceableParamGroupList count="1">
    <referenceableParamGroup id="commonInstrumentParams">
      <cvParam accession="MS:1003378" name="Orbitrap Astral" value=""/>
      <cvParam accession="MS:1000529" name="instrument serial number" value="FSN123"/>
    </referenceableParamGroup>
  </referenceableParamGroupList>
  <instrumentConfigurationList count="1">
    <instrumentConfiguration id="IC1">
      <referenceableParamGroupRef ref="commonInstrumentParams"/>
      <componentList count="3">
        <source order="1">
          <cvParam accession="MS:1000398" name="nanoelectrospray" value=""/>
        </source>
        <analyzer order="2">
          <cvParam accession="MS:1000484" name="orbitrap" value=""/>
        </analyzer>
        <detector order="3"/>
      </componentList>
    </instrumentConfiguration>
  </instrumentConfigurationList>
  <run id="r" defaultInstrumentConfigurationRef="IC1">
    <spectrumList count="1" defaultDataProcessingRef="dp">
      {spectrum}
    </spectrumList>
  </run>
</mzML>"#
        .replace("{spectrum}", &ms2_spectrum_with_ic_ref("IC1"));
    let result = detect_instrument_type(Cursor::new(xml));
    assert_eq!(result, Some(InstrumentType::OrbitrapAstral));
}

#[test]
fn detect_instrument_fusion_ion_trap_ms2_is_low_res() {
    let doc = |ms2_ic: &str| {
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml">
  <referenceableParamGroupList count="1">
    <referenceableParamGroup id="common">
      <cvParam accession="MS:1002416" name="Orbitrap Fusion" value=""/>
    </referenceableParamGroup>
  </referenceableParamGroupList>
  <instrumentConfigurationList count="2">
    <instrumentConfiguration id="IC1">
      <referenceableParamGroupRef ref="common"/>
      <componentList count="1">
        <analyzer order="2"><cvParam accession="MS:1000484" name="orbitrap" value=""/></analyzer>
      </componentList>
    </instrumentConfiguration>
    <instrumentConfiguration id="IC2">
      <referenceableParamGroupRef ref="common"/>
      <componentList count="1">
        <analyzer order="2"><cvParam accession="MS:1000083" name="radial ejection linear ion trap" value=""/></analyzer>
      </componentList>
    </instrumentConfiguration>
  </instrumentConfigurationList>
  <run id="r" defaultInstrumentConfigurationRef="IC1">
    <spectrumList count="1" defaultDataProcessingRef="dp">
      {spectrum}
    </spectrumList>
  </run>
</mzML>"#
            .replace("{spectrum}", &ms2_spectrum_with_ic_ref(ms2_ic))
    };
    assert_eq!(
        detect_instrument_type(Cursor::new(doc("IC2"))),
        Some(InstrumentType::LowRes)
    );
    assert_eq!(
        detect_instrument_type(Cursor::new(doc("IC1"))),
        Some(InstrumentType::QExactive)
    );
}

fn ms2_spectrum_with_id(id: &str, ic_ref: &str) -> String {
    ms2_spectrum_with_ic_ref(ic_ref).replace(r#"id="scan=1""#, &format!(r#"id="{id}""#))
}

#[test]
fn ms2_analysers_are_listed_per_spectrum() {
    let ics = format!(
        "{}{}{}",
        ic_block("IT", "MS:1000291"),
        ic_block("OT", "MS:1000484"),
        ic_block("Q", "MS:1000081")
    );
    let spectra = [("a", "IT"), ("b", "OT"), ("c", "Q"), ("d", "missing")]
        .iter()
        .map(|(id, ic)| ms2_spectrum_with_id(id, ic))
        .collect::<String>();
    let xml = wrap_with_instrument_configs(&ics, "OT", &spectra);
    assert_eq!(
        crate::mzml::detect_ms2_analysers(Cursor::new(xml)),
        vec![
            ("a".to_string(), Some(InstrumentType::LowRes)),
            ("b".to_string(), Some(InstrumentType::QExactive)),
            ("c".to_string(), None),
            ("d".to_string(), None),
        ]
    );
}

#[test]
fn ms2_analysers_take_the_default_configuration_when_none_is_known() {
    let ics = format!(
        "{}{}",
        ic_block("Q", "MS:1000081"),
        ic_block("OT", "MS:1000484")
    );
    let spectra = ms2_spectrum_with_id("a", "Q") + &ms2_spectrum_with_id("b", "Q");
    let xml = wrap_with_instrument_configs(&ics, "OT", &spectra);
    let got = crate::mzml::detect_ms2_analysers(Cursor::new(xml.clone()));
    assert_eq!(
        got,
        vec![
            ("a".to_string(), Some(InstrumentType::QExactive)),
            ("b".to_string(), Some(InstrumentType::QExactive)),
        ]
    );
    assert_eq!(
        detect_instrument_type(Cursor::new(xml)),
        Some(InstrumentType::QExactive)
    );
}
