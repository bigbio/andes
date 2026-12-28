//! Everything read from disk before a search: spectra (mzML, MGF, Thermo raw, timsTOF),
//! protein databases (FASTA, UniProt, PEFF) and acquisition metadata. It is the first stage of
//! the pipeline and hands the other crates normalised spectra and protein entries.

pub mod acquisition;
pub mod annotations;
pub mod database;
pub mod fasta;
pub mod isobaric;
pub mod mgf;
pub mod ms1;
pub mod mzml;
pub mod peff;
pub mod resolution;
#[cfg(feature = "thermo")]
pub mod thermo;
/// The parts of the Thermo reader that need no .NET runtime (the scan buffer decoding and the
/// scan filter fields), compiled for their unit tests when the `thermo` feature is off.
#[cfg(all(test, not(feature = "thermo")))]
#[allow(dead_code, unused_imports)]
mod thermo {
    mod filter;
    mod scan;
}
#[cfg(feature = "timstof")]
pub mod timstof;
#[cfg(feature = "sciex")]
pub mod sciex;
pub mod uniprot;

pub use resolution::{
    infer_fragment_resolution, infer_fragment_resolution_of, sample_mzml_ms2_meta, Ms2MetaSample,
    ResolutionEvidence,
};
pub use annotations::entries::{
    add_site_knockoffs, build_entry, knockoff_annotations, KnockoffOptions, SiteKnockoffStats,
};
pub use annotations::{load_annotations, sequence_md5, AnnotationLoadStats, AnnotationsError};
pub use database::{load_protein_database, DatabaseError, DatabaseFormat, LoadedDatabase};
pub use fasta::{FastaParseError, FastaReader};
pub use isobaric::{detect_isobaric, likelier_kit, IsobaricLabel, LikelierKit};
pub use mgf::{MgfParseError, MgfReader};
pub use model::{InstrumentType, Protein, ProteinDb, Spectrum};
pub use mzml::{
    detect_instrument_type, read_spectra_parallel, Ms1Link, MzMLParseError, MzMLReader,
};
pub use peff::{load_peff, PeffError, PeffLoadStats};
#[cfg(feature = "thermo")]
pub use thermo::{ThermoParseError, ThermoRawReader};
#[cfg(feature = "timstof")]
pub use timstof::{TimsTofParseError, TimsTofReader};
#[cfg(feature = "timstof")]
pub use timstof::archive::{d_archive_kind, unpack_d_archive, DArchiveError, DArchiveKind};
#[cfg(feature = "sciex")]
pub use sciex::{SciexParseError, SciexReader};
pub use uniprot::{
    load_uniprot_xml, EvidenceLevel, UniProtLoadStats, UniProtOptions, UniProtParseError,
    UniProtXmlReader,
};

#[derive(Debug, Default)]
pub struct DiaScanMobility {
    /// Shared 1/K0 tables, each indexed by TIMS scan number.
    pub tables: Vec<Vec<f32>>,
    /// Table index for each DIA precursor scan ID.
    pub table_for_scan: Vec<Option<usize>>,
}

impl DiaScanMobility {
    /// The 1/K0 range (Vs/cm2), low to high, of the TIMS scans `window` (first and last scan)
    /// of DIA precursor scan `scan`; `None` without a table for that scan or with a scan
    /// outside its table.
    pub fn k0_range(&self, scan: usize, window: (u32, u32)) -> Option<(f32, f32)> {
        let table = self.tables.get((*self.table_for_scan.get(scan)?)?)?;
        let ka = *table.get(window.0 as usize)?;
        let kb = *table.get(window.1 as usize)?;
        Some((ka.min(kb), ka.max(kb)))
    }
}

/// The peaks of `pairs` with a finite, positive m/z and a finite, non-negative intensity, in
/// their order, then stably sorted by m/z.
pub(crate) fn sanitize_peaks(pairs: impl IntoIterator<Item = (f64, f32)>) -> Vec<(f64, f32)> {
    let mut peaks: Vec<(f64, f32)> = pairs
        .into_iter()
        .filter(|&(mz, it)| mz.is_finite() && mz > 0.0 && it.is_finite() && it >= 0.0)
        .collect();
    sort_peaks_by_mz(&mut peaks);
    peaks
}

/// Stably sorts `peaks` by m/z unless they already are in order.
pub(crate) fn sort_peaks_by_mz(peaks: &mut [(f64, f32)]) {
    if peaks.windows(2).any(|w| w[0].0 > w[1].0) {
        peaks.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    }
}

pub fn open_buf_maybe_gz(
    path: &std::path::Path,
) -> std::io::Result<Box<dyn std::io::BufRead + Send>> {
    let file = std::fs::File::open(path)?;
    let is_gz = path
        .extension()
        .and_then(|e| e.to_str())
        .map(|e| e.eq_ignore_ascii_case("gz"))
        .unwrap_or(false);
    if is_gz {
        Ok(Box::new(std::io::BufReader::new(
            flate2::read::MultiGzDecoder::new(std::io::BufReader::new(file)),
        )))
    } else {
        Ok(Box::new(std::io::BufReader::new(file)))
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Read, Write};

    #[test]
    fn sanitize_peaks_filters_and_sorts() {
        let pairs = vec![
            (300.0, 1000.0f32),
            (f64::NAN, 500.0),
            (0.0, 100.0),
            (-5.0, 100.0),
            (150.0, 2000.0),
            (400.0, f32::NAN),
            (450.0, f32::INFINITY),
            (500.0, -1.0),
            (250.0, 0.0),
        ];
        let out = super::sanitize_peaks(pairs);
        assert_eq!(out, vec![(150.0, 2000.0), (250.0, 0.0), (300.0, 1000.0)]);
    }

    #[test]
    fn multi_member_gzip_is_read_in_full() {
        let mut bytes = Vec::new();
        for part in ["BEGIN IONS\n", "END IONS\n"] {
            let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            enc.write_all(part.as_bytes()).unwrap();
            bytes.extend(enc.finish().unwrap());
        }
        let dir = std::env::temp_dir().join(format!("andes-gz-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("two_members.mgf.gz");
        std::fs::write(&path, &bytes).unwrap();
        let mut text = String::new();
        super::open_buf_maybe_gz(&path)
            .unwrap()
            .read_to_string(&mut text)
            .unwrap();
        std::fs::remove_dir_all(&dir).ok();
        assert_eq!(text, "BEGIN IONS\nEND IONS\n");
    }
}
