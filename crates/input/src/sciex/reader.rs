//! Streaming reader for paired `.wiff` / `.wiff.scan` SCIEX TripleTOF runs.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use cfb::CompoundFile;
use model::activation::ActivationMethod;
use model::scan::{Ms1Scan, ScanContext};
use model::{InstrumentType, Spectrum};
use thiserror::Error;

use crate::mzml::Ms1Link;
use crate::resolution::Ms2MetaSample;
use crate::sciex::scan::{read_and_centroid_block, SCAN_FILE_HEADER_BYTES};
use crate::sciex::wiff::{check_scan_layout, load_wiff_metadata, WiffMetadata, DEFAULT_TDC_BIN_NS};

#[derive(Debug, Error)]
pub enum SciexParseError {
    #[error("open SCIEX .wiff {path}: {source}")]
    OpenWiff {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("open paired .wiff.scan {path}: {source}")]
    OpenScan {
        path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("parse SCIEX .wiff {path}: {reason}")]
    Format { path: String, reason: String },
    #[error("read .wiff.scan block {scan}: {source}")]
    ReadScan {
        scan: usize,
        #[source]
        source: std::io::Error,
    },
}

/// Companion `.wiff.scan` path for a given `.wiff` file path.
pub fn scan_path_for_wiff(wiff_path: &Path) -> PathBuf {
    let mut os = wiff_path.as_os_str().to_os_string();
    os.push(".scan");
    PathBuf::from(os)
}

/// Warns, once per file per run, that `wiff_path` has no `TDCInfo` stream and its m/z uses the
/// default TDC bin width. A run opens the same file several times, so the files already warned
/// about are remembered.
fn warn_default_tdc_bin_once(wiff_path: &Path) {
    static WARNED: OnceLock<Mutex<BTreeSet<PathBuf>>> = OnceLock::new();
    let first = match WARNED.get_or_init(|| Mutex::new(BTreeSet::new())).lock() {
        Ok(mut warned) => warned.insert(wiff_path.to_path_buf()),
        Err(_) => true,
    };
    if first {
        log::warn!(
            target: "input",
            "{} has no TDCInfo stream; its m/z uses the {} ns TDC bin of the TripleTOF 6600 and \
             may be wrong for other instruments. Convert the run to mzML if its identifications \
             or mass errors look off",
            wiff_path.display(),
            DEFAULT_TDC_BIN_NS
        );
    }
}

fn scan_native_id(cycle: usize, exp_one_based: usize) -> String {
    format!("sample=1 period=1 cycle={cycle} experiment={exp_one_based}")
}

/// Probe dominant activation method and analyzer type from a `.wiff` file.
pub fn detect_activation_instrument(
    path: &Path,
) -> (Option<ActivationMethod>, Option<InstrumentType>) {
    let Ok(file) = File::open(path) else {
        return (None, None);
    };
    let Ok(mut cf) = CompoundFile::open(BufReader::new(file)) else {
        return (None, None);
    };
    let Ok(meta) = load_wiff_metadata(&mut cf) else {
        return (None, None);
    };
    if meta.has_tof_data {
        (Some(ActivationMethod::CID), Some(InstrumentType::TOF))
    } else {
        (None, None)
    }
}

/// Sample MS2 acquisition metadata directly from `.wiff` CFBF method tables.
pub fn sample_ms2_meta(path: &Path, sample_n: usize) -> Result<Ms2MetaSample, SciexParseError> {
    let file = File::open(path).map_err(|e| SciexParseError::OpenWiff {
        path: path.display().to_string(),
        source: e,
    })?;
    let mut cf =
        CompoundFile::open(BufReader::new(file)).map_err(|e| SciexParseError::OpenWiff {
            path: path.display().to_string(),
            source: e,
        })?;
    let meta = load_wiff_metadata(&mut cf).map_err(|reason| SciexParseError::Format {
        path: path.display().to_string(),
        reason,
    })?;

    let mut out = Ms2MetaSample::default();
    for scan_idx in 0..meta.idx.len() {
        if out.n_ms2 >= sample_n {
            break;
        }
        let (_, _, exp) = meta.scan_experiment(scan_idx);
        if exp.ms_level != 2 {
            continue;
        }
        out.n_ms2 += 1;
        if let Some(ce) = exp.collision_energy {
            out.collision_energies.push(ce);
        }
        if let (Some(lo), Some(hi)) = (exp.isolation_lower_offset, exp.isolation_upper_offset) {
            out.isolation_widths.push(lo + hi);
        }
    }
    Ok(out)
}

/// Streaming reader over a paired `.wiff` / `.wiff.scan` TripleTOF run.
pub struct SciexReader {
    meta: WiffMetadata,
    scan_reader: BufReader<File>,
    scan_file_len: u64,
    next_scan: usize,
    ms_level: Option<u8>,
    capture_run_ms1: bool,
    run_ms1: Vec<Ms1Scan>,
    capture_scan_context: bool,
    scan_contexts: Vec<ScanContext>,
    latest_ms1_id: Option<String>,
    scratch: Vec<u8>,
}

/// The MS1 scan the following MS2 scans link to: its id, centroided peaks and index in the
/// chunk's MS1 list.
type CurrentMs1 = (String, Vec<(f64, f32)>, usize);

impl SciexReader {
    /// Open a `.wiff` file and its paired `.wiff.scan`. Defaults to yielding MS2 scans only.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self, SciexParseError> {
        let wiff_path = path.as_ref();
        let wiff_file = File::open(wiff_path).map_err(|e| SciexParseError::OpenWiff {
            path: wiff_path.display().to_string(),
            source: e,
        })?;
        let mut cf = CompoundFile::open(BufReader::new(wiff_file)).map_err(|e| {
            SciexParseError::OpenWiff {
                path: wiff_path.display().to_string(),
                source: e,
            }
        })?;
        let meta = load_wiff_metadata(&mut cf).map_err(|reason| SciexParseError::Format {
            path: wiff_path.display().to_string(),
            reason,
        })?;
        if meta.tdc_bin_defaulted {
            warn_default_tdc_bin_once(wiff_path);
        }

        let scan_path = scan_path_for_wiff(wiff_path);
        let scan_file = File::open(&scan_path).map_err(|e| SciexParseError::OpenScan {
            path: scan_path.display().to_string(),
            source: e,
        })?;
        let scan_file_len = scan_file
            .metadata()
            .map_err(|e| SciexParseError::OpenScan {
                path: scan_path.display().to_string(),
                source: e,
            })?
            .len();
        check_scan_layout(&meta.idx, SCAN_FILE_HEADER_BYTES, scan_file_len).map_err(|reason| {
            SciexParseError::Format {
                path: scan_path.display().to_string(),
                reason,
            }
        })?;

        Ok(Self {
            meta,
            scan_reader: BufReader::with_capacity(256 * 1024, scan_file),
            scan_file_len,
            next_scan: 0,
            ms_level: Some(2),
            capture_run_ms1: false,
            run_ms1: Vec::new(),
            capture_scan_context: false,
            scan_contexts: Vec::new(),
            latest_ms1_id: None,
            scratch: Vec::with_capacity(64 * 1024),
        })
    }

    pub fn with_ms_level(mut self, ms_level: Option<u8>) -> Self {
        self.ms_level = ms_level;
        self
    }

    pub fn with_run_ms1_capture(mut self, capture: bool) -> Self {
        self.capture_run_ms1 = capture;
        self
    }

    pub fn with_scan_context_capture(mut self, capture: bool) -> Self {
        self.capture_scan_context = capture;
        self
    }

    pub fn take_run_ms1(&mut self) -> Vec<Ms1Scan> {
        std::mem::take(&mut self.run_ms1)
    }

    pub fn take_scan_contexts(&mut self) -> Vec<ScanContext> {
        std::mem::take(&mut self.scan_contexts)
    }

    fn decode_one(&mut self, scan_idx: usize) -> Result<Vec<(f64, f32)>, SciexParseError> {
        let rec = self.meta.idx[scan_idx];
        let cal = self.meta.cal_for_scan(scan_idx);
        read_and_centroid_block(
            &mut self.scan_reader,
            rec.scan_offset,
            rec.scan_size,
            self.scan_file_len,
            cal,
            &mut self.scratch,
        )
        .map_err(|source| SciexParseError::ReadScan {
            scan: scan_idx + 1,
            source,
        })
    }

    fn build_spectrum(&mut self, scan_idx: usize) -> Result<(u8, Spectrum), SciexParseError> {
        let rec = self.meta.idx[scan_idx];
        let (cycle, exp_num, exp) = self.meta.scan_experiment(scan_idx);
        let id = scan_native_id(cycle, exp_num);
        let peaks = self.decode_one(scan_idx)?;
        let precursor_mz = exp.isolation_target_mz.unwrap_or(0.0);
        let spec = Spectrum {
            title: id,
            precursor_mz,
            precursor_intensity: None,
            precursor_charge: None,
            rt_seconds: Some(rec.rt_ms / 1000.0),
            scan: i32::try_from(scan_idx + 1).ok(),
            peaks,
            activation_method: (exp.ms_level >= 2).then_some(ActivationMethod::CID),
            isolation_lower_offset: exp.isolation_lower_offset,
            isolation_upper_offset: exp.isolation_upper_offset,
            isolation_target_mz: exp.isolation_target_mz,
            mobility_window: None,
            faims_cv: None,
        };
        Ok((exp.ms_level, spec))
    }

    /// Stream MS2 chunks paired with their preceding MS1 scan peaks.
    pub fn read_with_ms1_chunked<F>(
        &mut self,
        chunk_size: usize,
        cap: usize,
        mut on_chunk: F,
    ) -> (usize, Vec<String>)
    where
        F: FnMut(Vec<Spectrum>, Ms1Link),
    {
        let mut err_count = 0usize;
        let mut first_errors: Vec<String> = Vec::new();
        let mut chunk: Vec<Spectrum> = Vec::new();
        let mut ms1_peaks: Vec<Vec<(f64, f32)>> = Vec::new();
        let mut ms2_to_ms1: Vec<Option<usize>> = Vec::new();
        let mut current_ms1: Option<CurrentMs1> = None;
        let mut current_linked = false;
        let mut emitted = 0usize;
        let want_level = self.ms_level.unwrap_or(2);

        while emitted < cap && self.next_scan < self.meta.idx.len() {
            let scan_idx = self.next_scan;
            self.next_scan += 1;
            let (ms_level, spec) = match self.build_spectrum(scan_idx) {
                Ok(pair) => pair,
                Err(e) => {
                    err_count += 1;
                    if first_errors.len() < 3 {
                        first_errors.push(e.to_string());
                    }
                    continue;
                }
            };

            if ms_level == 1 {
                let id = spec.title.clone();
                let rt = spec.rt_seconds.unwrap_or(0.0);
                let peaks = spec.peaks;
                if self.capture_run_ms1 {
                    self.run_ms1.push(Ms1Scan {
                        rt,
                        peaks: peaks.clone(),
                        id: id.clone(),
                        faims_cv: None,
                        mobility: Vec::new(),
                    });
                }
                self.latest_ms1_id = Some(id.clone());
                match current_ms1.as_mut() {
                    Some((cid, cpeaks, cidx)) if !current_linked => {
                        *cid = id;
                        *cpeaks = peaks.clone();
                        ms1_peaks[*cidx] = peaks;
                    }
                    _ => {
                        let cidx = ms1_peaks.len();
                        ms1_peaks.push(peaks.clone());
                        current_ms1 = Some((id, peaks, cidx));
                    }
                }
                current_linked = false;
                continue;
            }

            if ms_level != want_level {
                continue;
            }

            let (_, _, exp) = self.meta.scan_experiment(scan_idx);
            if self.capture_scan_context {
                self.scan_contexts.push(ScanContext {
                    id: spec.title.clone(),
                    parent_id: self.latest_ms1_id.clone(),
                    scan_window: exp.scan_window,
                    faims_cv: None,
                    noise: None,
                    ion_mobility: None,
                });
            }

            let link = current_ms1.as_ref().map(|(_, _, idx)| *idx);
            current_linked |= link.is_some();
            chunk.push(spec);
            ms2_to_ms1.push(link);
            emitted += 1;

            if chunk.len() >= chunk_size {
                let carry = current_ms1
                    .as_ref()
                    .map(|(cid, cpeaks, _)| (cid.clone(), cpeaks.clone()));
                on_chunk(
                    std::mem::take(&mut chunk),
                    Ms1Link {
                        ms1_peaks: std::mem::take(&mut ms1_peaks),
                        ms2_to_ms1: std::mem::take(&mut ms2_to_ms1),
                    },
                );
                current_ms1 = carry.map(|(cid, cpeaks)| {
                    ms1_peaks.push(cpeaks.clone());
                    (cid, cpeaks, 0)
                });
                current_linked = false;
            }
        }

        if !chunk.is_empty() {
            on_chunk(
                chunk,
                Ms1Link {
                    ms1_peaks,
                    ms2_to_ms1,
                },
            );
        }

        (err_count, first_errors)
    }
}

impl Iterator for SciexReader {
    type Item = Result<Spectrum, SciexParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        while self.next_scan < self.meta.idx.len() {
            let scan_idx = self.next_scan;
            self.next_scan += 1;
            let want_level = self.ms_level;
            let (_, _, exp) = self.meta.scan_experiment(scan_idx);
            let is_ms1 = exp.ms_level == 1;
            let wanted = want_level.is_none_or(|w| w == exp.ms_level);
            if !wanted && !(is_ms1 && (self.capture_run_ms1 || self.capture_scan_context)) {
                continue;
            }
            let (ms_level, spec) = match self.build_spectrum(scan_idx) {
                Ok(pair) => pair,
                Err(e) => return Some(Err(e)),
            };
            if ms_level == 1 {
                self.latest_ms1_id = Some(spec.title.clone());
                if self.capture_run_ms1 {
                    self.run_ms1.push(Ms1Scan {
                        rt: spec.rt_seconds.unwrap_or(0.0),
                        peaks: spec.peaks.clone(),
                        id: spec.title.clone(),
                        faims_cv: None,
                        mobility: Vec::new(),
                    });
                }
            } else if self.capture_scan_context && want_level.is_none_or(|w| w == ms_level) {
                self.scan_contexts.push(ScanContext {
                    id: spec.title.clone(),
                    parent_id: self.latest_ms1_id.clone(),
                    scan_window: exp.scan_window,
                    faims_cv: None,
                    noise: None,
                    ion_mobility: None,
                });
            }
            if want_level.is_none_or(|w| w == ms_level) {
                return Some(Ok(spec));
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scan_path_appends_dot_scan_cleanly() {
        assert_eq!(
            scan_path_for_wiff(Path::new("/data/hela.m04.wiff")),
            PathBuf::from("/data/hela.m04.wiff.scan")
        );
    }
}
