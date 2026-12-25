#![allow(dead_code)]

use std::fs::File;
use std::io::BufReader;
use std::path::PathBuf;

use input::{FastaReader, MgfReader};
use model::{
    activation::ActivationMethod, instrument::InstrumentType, protocol::Protocol,
    AminoAcidSetBuilder, ModLocation, Modification, ResidueSpec, Spectrum, Tolerance, H2O, PROTON,
};
use rustc_hash::FxHashMap;
use scoring_crate::params::{FragmentOffsetFrequency, IonType, Partition, SpecDataType};
use scoring_crate::{Param, RankScorer};
use search::SearchIndex;

pub fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
        .canonicalize()
        .unwrap_or_else(|e| panic!("canonicalize {rel}: {e}"))
}

pub fn aa_set() -> model::AminoAcidSet {
    let cam = Modification {
        name: "Carbamidomethyl".into(),
        mass_delta: 57.02146,
        residue: ResidueSpec::Specific(b'C'),
        location: ModLocation::Anywhere,
        fixed: true,
        accession: None,
        neutral_losses: Vec::new(),
        loss_class: 0,
        annotated_site_mass: None,
        blocks_cleavage: false,
        parts: Vec::new(),
        diagnostic_ions: Vec::new(),
    };
    let ox = Modification {
        name: "Oxidation".into(),
        mass_delta: 15.99491,
        residue: ResidueSpec::Specific(b'M'),
        location: ModLocation::Anywhere,
        fixed: false,
        accession: None,
        neutral_losses: Vec::new(),
        loss_class: 0,
        annotated_site_mass: None,
        blocks_cleavage: false,
        parts: Vec::new(),
        diagnostic_ions: Vec::new(),
    };
    AminoAcidSetBuilder::new_standard()
        .add_fixed_mod(cam)
        .add_variable_mod(ox)
        .build()
        .unwrap()
}

pub const FRAGMENT_TOLERANCE_DA: f64 = 0.5;

/// A small ion-trap scorer of singly charged b and y ions.
pub fn ion_trap_scorer() -> RankScorer {
    let part = Partition {
        charge: 2,
        parent_mass: 0.0,
        seg_num: 0,
    };
    let prefix1 = IonType::Prefix {
        charge: 1,
        offset_bits: (PROTON as f32).to_bits(),
        loss_class: 0,
    };
    let suffix1 = IonType::Suffix {
        charge: 1,
        offset_bits: ((H2O + PROTON) as f32).to_bits(),
        loss_class: 0,
    };
    let mut ion_table = FxHashMap::default();
    ion_table.insert(prefix1, vec![0.6_f32, 0.3, 0.05, 0.001]);
    ion_table.insert(suffix1, vec![0.6_f32, 0.3, 0.05, 0.001]);
    ion_table.insert(IonType::Noise, vec![0.1_f32, 0.2, 0.3, 0.4]);
    let mut rank_dist_table = FxHashMap::default();
    rank_dist_table.insert(part, ion_table);
    let mut frag_off_table = FxHashMap::default();
    frag_off_table.insert(
        part,
        vec![
            FragmentOffsetFrequency {
                ion_type: prefix1,
                frequency: 0.7,
            },
            FragmentOffsetFrequency {
                ion_type: suffix1,
                frequency: 0.7,
            },
        ],
    );
    let mut param = Param {
        version: 10001,
        data_type: SpecDataType {
            activation: ActivationMethod::CID,
            instrument: InstrumentType::LowRes,
            enzyme: None,
            protocol: Protocol::Automatic,
        },
        mme: Tolerance::Da(FRAGMENT_TOLERANCE_DA),
        apply_deconvolution: false,
        deconvolution_error_tolerance: 0.0,
        charge_hist: vec![(2, 100)],
        min_charge: 2,
        max_charge: 2,
        num_segments: 1,
        partitions: vec![part],
        num_precursor_off: 0,
        precursor_off_map: FxHashMap::default(),
        frag_off_table,
        max_rank: 3,
        rank_dist_table,
        error_scaling_factor: 0,
        ion_err_dist_table: FxHashMap::default(),
        noise_err_dist_table: FxHashMap::default(),
        ion_existence_table: FxHashMap::default(),
        partition_ion_types_cache: FxHashMap::default(),
        gbdt_peak_model: None,
        frag_intensity_model: None,
        rich_ion_model: None,
    };
    param.rebuild_cache();
    RankScorer::new(&param)
}

/// The spectra of `test.mgf.gz` and an index of BSA with its decoys.
pub fn bsa_inputs() -> (Vec<Spectrum>, SearchIndex) {
    let target = FastaReader::load_all(BufReader::new(
        File::open(fixture("test-fixtures/BSA.fasta")).unwrap(),
    ))
    .unwrap();
    let idx = SearchIndex::from_target_db(&target, "XXX");
    let reader = input::open_buf_maybe_gz(&fixture("test-fixtures/test.mgf.gz")).unwrap();
    let spectra: Vec<Spectrum> = MgfReader::new(reader).filter_map(|r| r.ok()).collect();
    assert!(
        spectra.len() > 1000,
        "fixture has {} spectra",
        spectra.len()
    );
    (spectra, idx)
}

pub fn strip_flanking_and_mods(pin_pep: &str) -> String {
    let bytes = pin_pep.as_bytes();
    if bytes.len() < 5 {
        return String::new();
    }
    if bytes[1] != b'.' || bytes[bytes.len() - 2] != b'.' {
        return String::new();
    }
    let middle = &pin_pep[2..pin_pep.len() - 2];
    let mut out = String::with_capacity(middle.len());
    let mut chars = middle.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '+' || c == '-' {
            while let Some(&nc) = chars.peek() {
                if nc.is_ascii_digit() || nc == '.' {
                    chars.next();
                } else {
                    break;
                }
            }
        } else if c.is_ascii_uppercase() {
            out.push(c);
        }
    }
    out
}

#[cfg(test)]
mod parser_tests {
    use super::strip_flanking_and_mods;

    #[test]
    fn strips_flanking_only() {
        assert_eq!(strip_flanking_and_mods("R.PEPTIDE.K"), "PEPTIDE");
    }

    #[test]
    fn strips_one_mod_mass() {
        assert_eq!(strip_flanking_and_mods("K.PEPTM+15.995DE.R"), "PEPTMDE");
    }

    #[test]
    fn strips_multiple_mod_masses() {
        assert_eq!(
            strip_flanking_and_mods("K.GAC+57.021LLPKIETM+15.995R.E"),
            "GACLLPKIETMR"
        );
    }

    #[test]
    fn strips_negative_mod_mass() {
        assert_eq!(strip_flanking_and_mods("K.PEPM-18.0R.E"), "PEPMR");
    }

    #[test]
    fn handles_protein_terminal_dash_flanking() {
        assert_eq!(strip_flanking_and_mods("-.PEPTIDE.R"), "PEPTIDE");
        assert_eq!(strip_flanking_and_mods("R.PEPTIDE.-"), "PEPTIDE");
    }
}
