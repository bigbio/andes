use std::io::BufRead;

use model::stats::{finite_vec, median_mut, Even};
use quick_xml::{events::Event, Reader};

use crate::acquisition::routing_class;

const CV_COLLISION_ENERGY: &str = "MS:1000045";
const CV_NORMALIZED_COLLISION_ENERGY: &str = "MS:1000138";
const CV_MS_LEVEL: &str = "MS:1000511";
const CV_ISOLATION_LOWER_OFFSET: &str = "MS:1000828";
const CV_ISOLATION_UPPER_OFFSET: &str = "MS:1000829";
const CV_FAIMS_CV: &str = "MS:1001581";
const CV_FILTER_STRING: &str = "MS:1000512";
const CV_CID: &str = "MS:1000133";
const CV_HCD: &str = "MS:1000422";
const CV_ETD: &str = "MS:1000598";

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Ms2MetaSample {
    pub n_ms2: usize,
    /// Collision energy of each sampled MS2 scan that has one: the normalized energy when the
    /// file marks it as such, else the energy as written (absolute in eV for some sources).
    pub collision_energies: Vec<f64>,
    /// Normalized collision energy of each sampled CID MS2 scan: mzML `MS:1000138` on a scan
    /// activated by CID alone, the energy of a Thermo `@cid` scan filter, or the energy of a
    /// Thermo .raw CID scan. Energies of HCD or other activations are left out.
    pub cid_normalized_collision_energies: Vec<f64>,
    pub isolation_widths: Vec<f64>,
    pub faims_cvs: Vec<f32>,
}

fn median(values: &[f64]) -> Option<f64> {
    median_mut(&mut finite_vec(values), Even::Mean)
}

impl Ms2MetaSample {
    pub fn median_collision_energy(&self) -> Option<f64> {
        median(&self.collision_energies)
    }

    pub fn median_cid_normalized_collision_energy(&self) -> Option<f64> {
        median(&self.cid_normalized_collision_energies)
    }

    pub fn collision_energy_range(&self) -> Option<(f64, f64)> {
        let lo = self
            .collision_energies
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .reduce(f64::min)?;
        let hi = self
            .collision_energies
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .reduce(f64::max)?;
        Some((lo, hi))
    }

    pub fn median_isolation_width(&self) -> Option<f64> {
        median(&self.isolation_widths)
    }

    pub fn distinct_faims_cvs(&self) -> Vec<f32> {
        let mut v: Vec<f32> = self
            .faims_cvs
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .collect();
        v.sort_by(f32::total_cmp);
        v.dedup();
        v
    }
}

fn positive(value: Option<f64>) -> Option<f64> {
    value.filter(|v| v.is_finite() && *v > 0.0)
}

/// cvParam/userParam `(accession, value)` pairs of one mzML `referenceableParamGroup`. The
/// value of a scan filter string is its CID energy, as [`crate::mzml::filter_cid_collision_energy`]
/// reads it.
type ParamList = Vec<(String, Option<f64>)>;

pub fn sample_mzml_ms2_meta<R: BufRead>(reader: R, n: usize) -> Ms2MetaSample {
    let mut xml = Reader::from_reader(reader);
    xml.trim_text(true);
    let mut buf: Vec<u8> = Vec::with_capacity(4096);
    let mut out = Ms2MetaSample::default();

    let mut groups: std::collections::HashMap<String, ParamList> = std::collections::HashMap::new();
    let mut active_group: Option<(String, ParamList)> = None;

    let mut in_spectrum = false;
    let mut in_activation = false;
    let mut in_product = false;
    let mut ms_level: Option<u32> = None;
    let mut ce: Option<f64> = None;
    let mut nce: Option<f64> = None;
    let mut filter_nce: Option<f64> = None;
    let mut cid = false;
    let mut other_activation = false;
    let mut lower: Option<f64> = None;
    let mut upper: Option<f64> = None;
    let mut faims: Option<f32> = None;

    while out.n_ms2 < n {
        buf.clear();
        let event = match xml.read_event_into(&mut buf) {
            Ok(e) => e,
            Err(_) => break,
        };
        match event {
            Event::Eof => break,
            Event::Start(ref e) | Event::Empty(ref e) => {
                let is_start = matches!(event, Event::Start(_));
                match e.local_name().as_ref() {
                    b"referenceableParamGroup" if is_start && !in_spectrum => {
                        active_group = attr(e, b"id").map(|id| (id, Vec::new()));
                    }
                    b"referenceableParamGroupRef" if in_spectrum => {
                        if let Some(id) = attr(e, b"ref") {
                            if let Some(cvs) = groups.get(&id) {
                                for (acc, value) in cvs {
                                    if acc == CV_MS_LEVEL {
                                        ms_level = value.map(|v| v as u32);
                                    } else if acc == CV_COLLISION_ENERGY
                                        && in_activation
                                        && ce.is_none()
                                    {
                                        ce = positive(*value);
                                    } else if acc == CV_NORMALIZED_COLLISION_ENERGY
                                        && in_activation
                                        && nce.is_none()
                                    {
                                        nce = positive(*value);
                                    } else if acc == CV_ISOLATION_LOWER_OFFSET
                                        && !in_product
                                        && lower.is_none()
                                    {
                                        lower = *value;
                                    } else if acc == CV_ISOLATION_UPPER_OFFSET
                                        && !in_product
                                        && upper.is_none()
                                    {
                                        upper = *value;
                                    } else if acc == CV_FAIMS_CV && faims.is_none() {
                                        faims = value.map(|v| v as f32);
                                    } else if acc == CV_FILTER_STRING && filter_nce.is_none() {
                                        filter_nce = *value;
                                    } else if in_activation && acc == CV_CID {
                                        cid = true;
                                    } else if in_activation && (acc == CV_HCD || acc == CV_ETD) {
                                        other_activation = true;
                                    }
                                }
                            }
                        }
                    }
                    b"spectrum" if is_start => {
                        in_spectrum = true;
                        in_activation = false;
                        in_product = false;
                        ms_level = None;
                        ce = None;
                        nce = None;
                        filter_nce = None;
                        cid = false;
                        other_activation = false;
                        lower = None;
                        upper = None;
                        faims = None;
                    }
                    b"activation" if is_start && in_spectrum => in_activation = true,
                    b"product" if is_start && in_spectrum => in_product = true,
                    b"cvParam" | b"userParam" if active_group.is_some() => {
                        if let Some(acc) = attr(e, b"accession") {
                            let value = if acc == CV_FILTER_STRING {
                                attr(e, b"value")
                                    .and_then(|f| crate::mzml::filter_cid_collision_energy(&f))
                            } else {
                                attr(e, b"value").and_then(|v| v.trim().parse::<f64>().ok())
                            };
                            if let Some((_, list)) = active_group.as_mut() {
                                list.push((acc, value));
                            }
                        }
                    }
                    b"cvParam" | b"userParam" if in_spectrum => {
                        let Some(acc) = attr(e, b"accession") else {
                            continue;
                        };
                        if acc == CV_FILTER_STRING {
                            if filter_nce.is_none() {
                                filter_nce = attr(e, b"value")
                                    .and_then(|f| crate::mzml::filter_cid_collision_energy(&f));
                            }
                            continue;
                        }
                        let value = attr(e, b"value").and_then(|v| v.trim().parse::<f64>().ok());
                        match acc.as_str() {
                            CV_MS_LEVEL => ms_level = value.map(|v| v as u32),
                            CV_COLLISION_ENERGY if in_activation && ce.is_none() => {
                                ce = positive(value);
                            }
                            CV_NORMALIZED_COLLISION_ENERGY if in_activation && nce.is_none() => {
                                nce = positive(value);
                            }
                            CV_ISOLATION_LOWER_OFFSET if !in_product && lower.is_none() => {
                                lower = value;
                            }
                            CV_ISOLATION_UPPER_OFFSET if !in_product && upper.is_none() => {
                                upper = value;
                            }
                            CV_FAIMS_CV if faims.is_none() => faims = value.map(|v| v as f32),
                            CV_CID if in_activation => cid = true,
                            CV_HCD | CV_ETD if in_activation => other_activation = true,
                            _ => {}
                        }
                    }
                    _ => {}
                }
            }
            Event::End(ref e) => match e.local_name().as_ref() {
                b"referenceableParamGroup" if !in_spectrum => {
                    if let Some((id, list)) = active_group.take() {
                        groups.insert(id, list);
                    }
                }
                b"activation" => in_activation = false,
                b"product" => in_product = false,
                b"spectrum" if in_spectrum => {
                    in_spectrum = false;
                    if ms_level == Some(2) {
                        out.n_ms2 += 1;
                        if let Some(v) = nce.or(ce) {
                            out.collision_energies.push(v);
                        }
                        let cid_nce = nce.filter(|_| cid && !other_activation);
                        if let Some(v) = cid_nce.or(filter_nce) {
                            out.cid_normalized_collision_energies.push(v);
                        }
                        if let (Some(lo), Some(up)) = (lower, upper) {
                            let w = lo.abs() + up.abs();
                            if w > 0.0 {
                                out.isolation_widths.push(w);
                            }
                        }
                        if let Some(cv) = faims {
                            out.faims_cvs.push(cv);
                        }
                    }
                }
                _ => {}
            },
            _ => {}
        }
    }
    out
}

const ISOTOPE_SPACING_DA: f64 = model::mass::ISOTOPE;
const PAIR_TOL_PPM: f64 = 10.0;
const CONTROL_OFFSETS_DA: [f64; 6] = [-0.21, -0.14, -0.07, 0.07, 0.14, 0.21];
const PAIR_PEAKS_PER_SPECTRUM: usize = 200;
pub const HIGH_RES_MIN_ENRICHMENT: f64 = 4.0;
pub const LOW_RES_MAX_ENRICHMENT: f64 = 1.8;
const MIN_PAIRS_HIGH: usize = 100;
const MIN_PEAKS: usize = 5_000;

#[derive(Debug, Clone, PartialEq)]
pub struct ResolutionEvidence {
    pub spectra: usize,
    pub peaks: usize,
    pub isotope_pairs: usize,
    pub chance_pairs: f64,
    pub enrichment: f64,
    pub high_res: Option<bool>,
}

impl ResolutionEvidence {
    pub fn describe(&self) -> String {
        format!(
            "{} spectra, {} peaks: {} isotope pairs at 1.00335/z within {PAIR_TOL_PPM} ppm vs {:.1} \
             by chance (enrichment {:.1}x; high-res at >= {HIGH_RES_MIN_ENRICHMENT}x, low-res below \
             {LOW_RES_MAX_ENRICHMENT}x)",
            self.spectra, self.peaks, self.isotope_pairs, self.chance_pairs, self.enrichment
        )
    }
}

fn count_partners(mzs: &[f64], delta: f64) -> usize {
    let mut n = 0;
    for &mz in mzs {
        let target = mz + delta;
        let tol = target * PAIR_TOL_PPM * 1e-6;
        let i = mzs.partition_point(|&x| x < target - tol);
        if i < mzs.len() && mzs[i] <= target + tol {
            n += 1;
        }
    }
    n
}

pub fn infer_fragment_resolution(spectra: &[model::Spectrum]) -> ResolutionEvidence {
    infer_over(spectra)
}

/// The fragment resolution of the spectra of `activation`'s routing class (PQD counted as
/// CID), as the analyser cross-check of that activation reads it, so that spectra of another
/// activation read in another analyser do not decide it; of all spectra when none records an
/// activation. Too few spectra of the class make no call.
pub fn infer_fragment_resolution_of(
    spectra: &[model::Spectrum],
    activation: model::ActivationMethod,
) -> ResolutionEvidence {
    if spectra.iter().all(|s| s.activation_method.is_none()) {
        return infer_over(spectra);
    }
    let class = Some(routing_class(activation));
    infer_over(
        spectra
            .iter()
            .filter(|s| s.activation_method.map(routing_class) == class),
    )
}

fn infer_over<'a>(spectra: impl IntoIterator<Item = &'a model::Spectrum>) -> ResolutionEvidence {
    let mut peaks = 0usize;
    let mut pairs = 0usize;
    let mut control = 0usize;
    let mut used = 0usize;
    let mut mzs: Vec<f64> = Vec::new();
    for s in spectra {
        if s.peaks.len() < 2 {
            continue;
        }
        used += 1;
        let mut by_int: Vec<&(f64, f32)> = s.peaks.iter().collect();
        if by_int.len() > PAIR_PEAKS_PER_SPECTRUM {
            by_int.select_nth_unstable_by(PAIR_PEAKS_PER_SPECTRUM, |a, b| b.1.total_cmp(&a.1));
            by_int.truncate(PAIR_PEAKS_PER_SPECTRUM);
        }
        mzs.clear();
        mzs.extend(
            by_int
                .iter()
                .map(|p| p.0)
                .filter(|m| m.is_finite() && *m > 0.0),
        );
        mzs.sort_by(f64::total_cmp);
        peaks += mzs.len();
        for z in [1.0, 2.0] {
            let delta = ISOTOPE_SPACING_DA / z;
            pairs += count_partners(&mzs, delta);
            for off in CONTROL_OFFSETS_DA {
                control += count_partners(&mzs, delta + off);
            }
        }
    }
    let chance = control as f64 / CONTROL_OFFSETS_DA.len() as f64;
    let enrichment = pairs as f64 / chance.max(1.0);
    let high_res = if peaks < MIN_PEAKS {
        None
    } else if enrichment >= HIGH_RES_MIN_ENRICHMENT && pairs >= MIN_PAIRS_HIGH {
        Some(true)
    } else if enrichment < LOW_RES_MAX_ENRICHMENT {
        Some(false)
    } else {
        None
    };
    ResolutionEvidence {
        spectra: used,
        peaks,
        isotope_pairs: pairs,
        chance_pairs: chance,
        enrichment,
        high_res,
    }
}

fn attr(e: &quick_xml::events::BytesStart<'_>, name: &[u8]) -> Option<String> {
    e.attributes()
        .filter_map(|a| a.ok())
        .find(|a| a.key.local_name().as_ref() == name)
        .and_then(|a| {
            std::str::from_utf8(a.value.as_ref())
                .ok()
                .map(str::to_owned)
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spectrum(level: u32, ce: Option<f64>, lo: f64, up: f64, faims: Option<f64>) -> String {
        let ce_line = ce
            .map(|v| {
                format!(r#"<cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="{v}"/>"#)
            })
            .unwrap_or_default();
        let faims_line = faims
            .map(|v| {
                format!(r#"<cvParam cvRef="MS" accession="MS:1001581" name="FAIMS compensation voltage" value="{v}"/>"#)
            })
            .unwrap_or_default();
        format!(
            r#"<spectrum index="0" id="scan=1" defaultArrayLength="0">
<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{level}"/>
<scanList count="1"><scan>{faims_line}</scan></scanList>
<precursorList count="1"><precursor>
<isolationWindow>
<cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="500.0"/>
<cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="{lo}"/>
<cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="{up}"/>
</isolationWindow>
<activation>
<cvParam cvRef="MS" accession="MS:1000422" name="beam-type collision-induced dissociation" value=""/>
{ce_line}
</activation>
</precursor></precursorList>
<productList count="1"><product><isolationWindow>
<cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="9.0"/>
<cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="9.0"/>
</isolationWindow></product></productList>
</spectrum>"#
        )
    }

    fn mzml(spectra: &[String]) -> String {
        format!(
            "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"{}\">{}</spectrumList></run></mzML>",
            spectra.len(),
            spectra.join("\n")
        )
    }

    #[test]
    fn reads_collision_energy_isolation_and_faims_of_ms2_only() {
        let doc = mzml(&[
            spectrum(1, None, 0.0, 0.0, Some(-45.0)),
            spectrum(2, Some(28.0), 0.7, 0.7, Some(-45.0)),
            spectrum(2, Some(30.0), 0.7, 0.7, Some(-65.0)),
            spectrum(2, None, 0.8, 0.8, None),
        ]);
        let s = sample_mzml_ms2_meta(doc.as_bytes(), 100);
        assert_eq!(s.n_ms2, 3);
        assert_eq!(s.collision_energies, vec![28.0, 30.0]);
        assert_eq!(s.median_collision_energy(), Some(29.0));
        assert_eq!(s.collision_energy_range(), Some((28.0, 30.0)));
        let w = s.median_isolation_width().unwrap();
        assert!((w - 1.4).abs() < 1e-9, "{w}");
        assert_eq!(s.distinct_faims_cvs(), vec![-65.0, -45.0]);
    }

    #[test]
    fn stops_after_n_ms2_spectra() {
        let doc = mzml(&[
            spectrum(2, Some(27.0), 1.0, 1.0, None),
            spectrum(2, Some(35.0), 1.0, 1.0, None),
        ]);
        let s = sample_mzml_ms2_meta(doc.as_bytes(), 1);
        assert_eq!(s.n_ms2, 1);
        assert_eq!(s.collision_energies, vec![27.0]);
    }

    const CE_EV: &str = concat!(
        r#"<cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="45" "#,
        r#"unitAccession="UO:0000266" unitName="electronvolt"/>"#
    );
    const CE_NORMALIZED: &str = concat!(
        r#"<cvParam cvRef="MS" accession="MS:1000138" name="normalized collision energy" "#,
        r#"value="35" unitAccession="UO:0000187" unitName="percent"/>"#
    );

    /// One CID MS2 spectrum with the given scan filter string and activation parameters.
    fn cid_spectrum(filter: Option<&str>, activation: &str) -> String {
        let filter = filter
            .map(|f| {
                format!(r#"<cvParam accession="MS:1000512" name="filter string" value="{f}"/>"#)
            })
            .unwrap_or_default();
        format!(
            r#"<spectrum index="0" id="scan=1" defaultArrayLength="0">
<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
<scanList count="1"><scan>{filter}</scan></scanList>
<precursorList count="1"><precursor><activation>
<cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" value=""/>
{activation}
</activation></precursor></precursorList>
</spectrum>"#
        )
    }

    fn energies(doc: &str) -> (Vec<f64>, Vec<f64>) {
        let s = sample_mzml_ms2_meta(doc.as_bytes(), 10);
        (s.collision_energies, s.cid_normalized_collision_energies)
    }

    #[test]
    fn a_normalized_collision_energy_is_kept_apart_from_an_absolute_one() {
        let one = |activation: &str| energies(&mzml(&[cid_spectrum(None, activation)]));
        assert_eq!(one(CE_NORMALIZED), (vec![35.0], vec![35.0]));
        assert_eq!(one(CE_EV), (vec![45.0], vec![]));
        let both = (vec![35.0], vec![35.0]);
        assert_eq!(one(&format!("{CE_EV}{CE_NORMALIZED}")), both);
        assert_eq!(one(&format!("{CE_NORMALIZED}{CE_EV}")), both);
    }

    #[test]
    fn referenceable_groups_keep_the_kind_of_collision_energy() {
        let doc = |group: &str| {
            format!(
                r#"<?xml version="1.0"?><mzML><referenceableParamGroupList count="1">
<referenceableParamGroup id="act">{group}</referenceableParamGroup>
</referenceableParamGroupList><run><spectrumList count="1">{}</spectrumList></run></mzML>"#,
                cid_spectrum(None, r#"<referenceableParamGroupRef ref="act"/>"#)
            )
        };
        assert_eq!(energies(&doc(CE_EV)), (vec![45.0], vec![]));
        let both = (vec![35.0], vec![35.0]);
        assert_eq!(energies(&doc(&format!("{CE_EV}{CE_NORMALIZED}"))), both);
        assert_eq!(energies(&doc(&format!("{CE_NORMALIZED}{CE_EV}"))), both);
    }

    #[test]
    fn a_thermo_filter_gives_the_normalized_energy_of_a_cid_or_hcd_reaction() {
        let ce = r#"<cvParam accession="MS:1000045" name="collision energy" value="35"/>"#;
        let with = |filter: &str| energies(&mzml(&[cid_spectrum(Some(filter), ce)]));
        let cid = "ITMS + c NSI d Full ms2 445.12@cid35.00 [120.00-2000.00]";
        assert_eq!(with(cid), (vec![35.0], vec![35.0]));
        let ethcd = "FTMS + p NSI d Full ms2 445.12@etd25.00@hcd30.00 [120.00-2000.00]";
        assert_eq!(with(ethcd), (vec![35.0], vec![]));
        let ms3 = "ITMS + c NSI d Full ms3 405.52@hcd25.00 375.51@cid40.00 [99.00-1137.00]";
        assert_eq!(with(ms3), (vec![35.0], vec![40.0]));
        let hcd = "FTMS + c NSI d Full ms2 445.12@hcd30.00 [120.00-2000.00]";
        assert_eq!(with(hcd), (vec![35.0], vec![]));
    }

    #[test]
    fn the_cid_energy_pool_leaves_out_hcd_scans_of_a_mixed_run() {
        let hcd = |activation: &str| {
            cid_spectrum(None, activation).replace(
                r#"accession="MS:1000133" name="collision-induced dissociation""#,
                r#"accession="MS:1000422" name="beam-type collision-induced dissociation""#,
            )
        };
        let doc = mzml(&[
            cid_spectrum(None, CE_EV),
            cid_spectrum(None, CE_EV),
            hcd(CE_NORMALIZED),
        ]);
        assert_eq!(energies(&doc), (vec![45.0, 45.0, 35.0], vec![]));
        let doc = mzml(&[cid_spectrum(None, CE_NORMALIZED), hcd(CE_NORMALIZED)]);
        assert_eq!(energies(&doc), (vec![35.0, 35.0], vec![35.0]));
    }

    #[test]
    fn a_filter_string_in_a_referenced_group_gives_its_cid_energy() {
        let filter = |f: &str| {
            format!(r#"<cvParam accession="MS:1000512" name="filter string" value="{f}"/>"#)
        };
        let doc = |group: String| {
            let spectrum = cid_spectrum(None, CE_EV).replace(
                "<scan></scan>",
                r#"<scan><referenceableParamGroupRef ref="scan"/></scan>"#,
            );
            format!(
                r#"<?xml version="1.0"?><mzML><referenceableParamGroupList count="1">
<referenceableParamGroup id="scan">{group}</referenceableParamGroup>
</referenceableParamGroupList><run><spectrumList count="1">{spectrum}</spectrumList></run></mzML>"#
            )
        };
        let cid = filter("ITMS + c NSI d Full ms2 445.12@cid35.00 [120.00-2000.00]");
        assert_eq!(energies(&doc(cid)), (vec![45.0], vec![35.0]));
        let hcd = filter("FTMS + c NSI d Full ms2 445.12@hcd30.00 [120.00-2000.00]");
        assert_eq!(energies(&doc(hcd)), (vec![45.0], vec![]));
    }

    #[test]
    fn no_metadata_gives_an_empty_sample() {
        let s = sample_mzml_ms2_meta(mzml(&[]).as_bytes(), 10);
        assert_eq!(s, Ms2MetaSample::default());
        assert_eq!(s.median_collision_energy(), None);
        assert_eq!(s.median_isolation_width(), None);
        assert!(s.distinct_faims_cvs().is_empty());
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            let (u1, u2) = (self.next().max(1e-12), self.next());
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        }
    }

    fn synthetic(n_spectra: usize, mz_sd_da: f64, seed: u64) -> Vec<model::Spectrum> {
        let mut r = Lcg(seed);
        (0..n_spectra)
            .map(|_| {
                let mut peaks: Vec<(f64, f32)> = Vec::new();
                for _ in 0..30 {
                    let mono = 150.0 + 1200.0 * r.next();
                    let z = if r.next() < 0.8 { 1.0 } else { 2.0 };
                    let i = (1000.0 * r.next()) as f32 + 10.0;
                    peaks.push((mono + mz_sd_da * r.normal(), i));
                    peaks.push((
                        mono + ISOTOPE_SPACING_DA / z + mz_sd_da * r.normal(),
                        0.6 * i,
                    ));
                }
                for _ in 0..60 {
                    peaks.push((150.0 + 1200.0 * r.next(), (300.0 * r.next()) as f32 + 1.0));
                }
                peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
                model::Spectrum {
                    peaks,
                    ..Default::default()
                }
            })
            .collect()
    }

    #[test]
    fn orbitrap_like_peaks_are_called_high_resolution() {
        let ev = infer_fragment_resolution(&synthetic(300, 0.0015, 7));
        assert_eq!(ev.high_res, Some(true), "{}", ev.describe());
        assert!(ev.enrichment > 10.0, "{}", ev.describe());
    }

    #[test]
    fn ion_trap_like_peaks_are_called_low_resolution() {
        let ev = infer_fragment_resolution(&synthetic(300, 0.1, 11));
        assert_eq!(ev.high_res, Some(false), "{}", ev.describe());
    }

    #[test]
    fn a_small_sample_makes_no_call() {
        let ev = infer_fragment_resolution(&synthetic(10, 0.0015, 3));
        assert_eq!(ev.high_res, None, "{}", ev.describe());
        let ev = infer_fragment_resolution(&[]);
        assert_eq!(ev.high_res, None);
        assert_eq!(ev.peaks, 0);
    }

    fn tagged(
        mut spectra: Vec<model::Spectrum>,
        activation: model::ActivationMethod,
    ) -> Vec<model::Spectrum> {
        for s in &mut spectra {
            s.activation_method = Some(activation);
        }
        spectra
    }

    #[test]
    fn ion_trap_pqd_is_not_hidden_by_orbitrap_hcd_spectra() {
        use model::ActivationMethod::{CID, HCD, PQD};
        let mut run = tagged(synthetic(300, 0.1, 13), PQD);
        run.extend(tagged(synthetic(300, 0.0015, 17), HCD));
        let pooled = infer_fragment_resolution(&run);
        assert_ne!(pooled.high_res, Some(false), "{}", pooled.describe());
        let cid = infer_fragment_resolution_of(&run, CID);
        assert_eq!(cid.high_res, Some(false), "{}", cid.describe());
        assert_eq!(cid.spectra, 300);
        assert_eq!(infer_fragment_resolution_of(&run, PQD), cid);
    }

    #[test]
    fn orbitrap_cid_is_not_hidden_by_ion_trap_etd_spectra() {
        use model::ActivationMethod::{CID, ETD};
        let mut run = tagged(synthetic(100, 0.0015, 7), CID);
        run.extend(tagged(synthetic(900, 0.1, 11), ETD));
        let cid = infer_fragment_resolution_of(&run, CID);
        assert_eq!(cid.high_res, Some(true), "{}", cid.describe());
        assert_eq!(cid.spectra, 100);
    }

    #[test]
    fn too_few_spectra_of_the_activation_make_no_call() {
        use model::ActivationMethod::{CID, HCD};
        let mut run = tagged(synthetic(10, 0.1, 23), CID);
        run.extend(tagged(synthetic(300, 0.0015, 29), HCD));
        let cid = infer_fragment_resolution_of(&run, CID);
        assert_eq!(cid.high_res, None, "{}", cid.describe());
    }

    #[test]
    fn spectra_without_an_activation_are_read_all_together() {
        let untagged = synthetic(300, 0.1, 19);
        let all = infer_fragment_resolution(&untagged);
        assert_eq!(all.high_res, Some(false), "{}", all.describe());
        assert_eq!(
            infer_fragment_resolution_of(&untagged, model::ActivationMethod::CID),
            all
        );
    }
}
