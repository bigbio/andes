//! Parsing of CFBF `.wiff` streams: `Idx`, `TOFCalibrationData`, `TDCInfo`,
//! `PeriodStream`, `SWATHMethod`, `ExperimentHeader`, `ExperimentHeaderEx`, and `MassRangeEx`.

use std::io::{Read, Seek};

use byteorder::{ByteOrder, LittleEndian};
use cfb::CompoundFile;

/// Size in bytes of the header that precedes the records of the `Idx` stream. Format layout.
const STREAM_HEADER_BYTES: usize = 32;
/// Size in bytes of one scan record of the `Idx` stream (block offset, block size, RT, TIC).
/// Format layout.
const IDX_RECORD_BYTES: usize = 54;
/// Size in bytes of the `TOFCalibrationData` header (with the default `a`, `b` at bytes
/// 32..48) that precedes the per-scan calibration records. Format layout.
const TOF_HEADER_BYTES: usize = 56;
/// Size in bytes of one per-scan calibration record of `TOFCalibrationData` (`a`, `b` as
/// `f64`, then 4 bytes not read). Format layout.
const TOF_RECORD_BYTES: usize = 20;
/// TDC bin width in nanoseconds used when the `TDCInfo` stream is missing: 25 ps, the
/// TripleTOF 6600 bin (PXD030304) with which the quadratic calibration reproduces the converted
/// mzML's m/z.
pub(crate) const DEFAULT_TDC_BIN_NS: f64 = 0.025;
/// Byte range of the `f64` TDC bin width (nanoseconds) in the `TDCInfo` stream. Format layout.
const TDC_BIN_RANGE: std::ops::Range<usize> = 32..40;
/// Exclusive upper bound, in nanoseconds, of a plausible TDC bin width; a larger value means the
/// stream layout was misread.
const MAX_TDC_BIN_NS: f64 = 10.0;

/// One scan entry parsed from `SampleSubtree/Sample1/Idx`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct IdxRecord {
    /// Block offset in `.wiff.scan` relative to the 48-byte file header.
    pub(crate) scan_offset: u64,
    /// Block byte size in `.wiff.scan`.
    pub(crate) scan_size: u64,
    /// Retention time in milliseconds (`Idx +0x08`, IEEE-754 `f64`).
    pub(crate) rt_ms: f64,
    /// Total ion current recorded in `Idx`.
    pub(crate) tic: f64,
}

/// Per-scan quadratic TOF calibration parameters (`m/z = (a * (x * dt_bin - b))^2`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TofCalParams {
    pub a: f64,
    pub b: f64,
    pub dt_bin: f64,
}

impl TofCalParams {
    /// Convert a raw tick position `x = init_u32 + 4 * cur_t` to `m/z`.
    #[inline]
    pub fn mz(self, x: f64) -> f64 {
        let root = self.a * (x * self.dt_bin - self.b);
        if root.is_finite() && root > 0.0 {
            root * root
        } else {
            0.0
        }
    }

    /// Approximate mass width (`dm`) per 4-tick (`cur_t` step = 1) bin at `mz`.
    #[inline]
    pub fn dm_per_step(self, mz: f64) -> f64 {
        if mz > 0.0 && mz.is_finite() {
            2.0 * self.a * mz.sqrt() * 4.0 * self.dt_bin
        } else {
            0.0
        }
    }
}

/// Parsed per-experiment acquisition metadata from `MethodSubtree`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ExperimentMeta {
    pub(crate) ms_level: u8,
    pub(crate) isolation_target_mz: Option<f64>,
    pub(crate) isolation_lower_offset: Option<f64>,
    pub(crate) isolation_upper_offset: Option<f64>,
    pub(crate) scan_window: Option<(f64, f64)>,
    pub(crate) collision_energy: Option<f64>,
}

/// Full parsed `.wiff` metadata needed to decode `.wiff.scan`.
#[derive(Debug, Clone)]
pub(crate) struct WiffMetadata {
    pub(crate) idx: Vec<IdxRecord>,
    pub(crate) default_cal: TofCalParams,
    pub(crate) scan_cals: Vec<(f64, f64)>,
    pub(crate) experiments: Vec<ExperimentMeta>,
    pub(crate) has_tof_data: bool,
    /// The file has no `TDCInfo` stream, so `default_cal.dt_bin` is `DEFAULT_TDC_BIN_NS`.
    pub(crate) tdc_bin_defaulted: bool,
}

impl WiffMetadata {
    /// Calibration parameters for 0-based scan `scan_idx`.
    #[inline]
    pub(crate) fn cal_for_scan(&self, scan_idx: usize) -> TofCalParams {
        if let Some(&(a, b)) = self.scan_cals.get(scan_idx) {
            if a.is_finite() && a > 0.0 && b.is_finite() {
                return TofCalParams {
                    a,
                    b,
                    dt_bin: self.default_cal.dt_bin,
                };
            }
        }
        self.default_cal
    }

    /// Cycle number (1-based) and experiment metadata for scan `scan_idx`.
    #[inline]
    pub(crate) fn scan_experiment(&self, scan_idx: usize) -> (usize, usize, ExperimentMeta) {
        let n_exp = self.experiments.len().max(1);
        let exp_idx = scan_idx % n_exp;
        let cycle = scan_idx / n_exp + 1;
        let meta = self
            .experiments
            .get(exp_idx)
            .copied()
            .unwrap_or(ExperimentMeta {
                ms_level: if exp_idx == 0 { 1 } else { 2 },
                isolation_target_mz: None,
                isolation_lower_offset: None,
                isolation_upper_offset: None,
                scan_window: None,
                collision_energy: None,
            });
        (cycle, exp_idx + 1, meta)
    }
}

fn read_stream<R: Read + Seek>(cf: &mut CompoundFile<R>, path: &str) -> Option<Vec<u8>> {
    let mut stream = cf.open_stream(path).ok()?;
    let mut buf = Vec::new();
    stream.read_to_end(&mut buf).ok()?;
    Some(buf)
}

/// Parse `SampleSubtree/Sample1/Idx` into scan records.
pub(crate) fn parse_idx(data: &[u8]) -> Result<Vec<IdxRecord>, String> {
    let body = data
        .get(STREAM_HEADER_BYTES..)
        .ok_or_else(|| "Idx stream shorter than 32-byte header".to_string())?;
    let n = body.len() / IDX_RECORD_BYTES;
    let mut out = Vec::with_capacity(n);
    for chunk in body.as_chunks::<IDX_RECORD_BYTES>().0 {
        let scan_offset = u64::from(LittleEndian::read_u32(&chunk[0..4]));
        let scan_size = u64::from(LittleEndian::read_u32(&chunk[4..8]));
        let rt_ms = LittleEndian::read_f64(&chunk[8..16]);
        let tic = LittleEndian::read_f64(&chunk[18..26]);
        out.push(IdxRecord {
            scan_offset,
            scan_size,
            rt_ms,
            tic,
        });
    }
    Ok(out)
}

/// Checks that the `Idx` records describe a plausible `.wiff.scan` layout of `scan_file_len`
/// bytes: the blocks of non-empty records start at non-decreasing offsets inside the file, and
/// every block but the last ends within it. The last block may run past the end of the file:
/// real files cut its trailing end marker short (on PXD030304 run 190115_9131_004HL_007L9 the
/// last block's recorded end lies 4 bytes past the end of the file), and the block reader clamps
/// that read. Offsets are read as `u32`, so a file past 4 GiB, or a misread record layout, fails
/// here naming the 1-based scan instead of yielding empty or garbage spectra. Records of size 0
/// hold no block and are not checked.
pub(crate) fn check_scan_layout(
    idx: &[IdxRecord],
    scan_file_header_bytes: u64,
    scan_file_len: u64,
) -> Result<(), String> {
    let last = idx.iter().rposition(|r| r.scan_size > 0);
    let mut prev_offset = 0u64;
    for (k, rec) in idx.iter().enumerate().filter(|(_, r)| r.scan_size > 0) {
        if rec.scan_offset < prev_offset {
            return Err(format!(
                "scan {} starts at block offset {} before the previous scan's offset {prev_offset}; \
                 the scan index does not match the file layout",
                k + 1,
                rec.scan_offset
            ));
        }
        let start = scan_file_header_bytes.saturating_add(rec.scan_offset);
        if start >= scan_file_len {
            return Err(format!(
                "scan {} starts at byte {start}, past the end of the {scan_file_len}-byte \
                 .wiff.scan file; the scan index does not match the file",
                k + 1
            ));
        }
        let end = start.saturating_add(rec.scan_size);
        if end > scan_file_len && Some(k) != last {
            return Err(format!(
                "scan {} ends at byte {end}, past the end of the {scan_file_len}-byte .wiff.scan \
                 file; the scan index does not match the file",
                k + 1
            ));
        }
        prev_offset = rec.scan_offset;
    }
    Ok(())
}

/// Parse `SampleSubtree/Sample1/TDCInfo` (`dt_bin` at byte offset `0x20`).
///
/// The bin width scales every m/z of the run, so a stream too short to hold it or a value
/// outside `(0, MAX_TDC_BIN_NS)` is an error rather than a silent fallback to the default.
pub(crate) fn parse_tdc_bin_ns(data: &[u8]) -> Result<f64, String> {
    let v = data
        .get(TDC_BIN_RANGE)
        .map(LittleEndian::read_f64)
        .ok_or_else(|| {
            format!(
                "TDCInfo stream is {} bytes, too short to hold the TDC bin width",
                data.len()
            )
        })?;
    if v.is_finite() && v > 0.0 && v < MAX_TDC_BIN_NS {
        Ok(v)
    } else {
        Err(format!(
            "TDCInfo holds an implausible TDC bin width of {v} ns (expected above 0 and below \
             {MAX_TDC_BIN_NS} ns); the run's m/z cannot be calibrated"
        ))
    }
}

/// Parse `SampleSubtree/Sample1/TOFCalibrationData`.
pub(crate) fn parse_tof_calibration(
    data: &[u8],
    dt_bin: f64,
) -> Option<(TofCalParams, Vec<(f64, f64)>)> {
    if data.len() < 48 {
        return None;
    }
    let a0 = LittleEndian::read_f64(&data[32..40]);
    let b0 = LittleEndian::read_f64(&data[40..48]);
    if !a0.is_finite() || a0 <= 0.0 || !b0.is_finite() {
        return None;
    }
    let default_cal = TofCalParams {
        a: a0,
        b: b0,
        dt_bin,
    };
    let mut scan_cals = Vec::new();
    if let Some(table) = data.get(TOF_HEADER_BYTES..) {
        scan_cals.reserve(table.len() / TOF_RECORD_BYTES);
        for rec in table.as_chunks::<TOF_RECORD_BYTES>().0 {
            let a = LittleEndian::read_f64(&rec[0..8]);
            let b = LittleEndian::read_f64(&rec[8..16]);
            scan_cals.push((a, b));
        }
    }
    Some((default_cal, scan_cals))
}

/// Parse `MethodSubtree/Method1/DeviceMethod0/SWATHMethod` isolation windows `(start, end)`.
///
/// The n-th window belongs to the n-th MS2 experiment, so a record with a non-finite or empty
/// range is an error naming the record: dropping it would give every later experiment its
/// neighbour's isolation window. A stream that ends before the declared number of records is an
/// error too; a stream shorter than its header yields no windows, which `load_wiff_metadata`
/// then refuses for any MS2 experiment.
pub(crate) fn parse_swath_windows(data: &[u8]) -> Result<Vec<(f64, f64)>, String> {
    if data.len() < 40 {
        return Ok(Vec::new());
    }
    let n_windows = usize::from(LittleEndian::read_u16(&data[38..40]));
    let mut out = Vec::with_capacity(n_windows);
    for (k, rec) in data[40..]
        .as_chunks::<20>()
        .0
        .iter()
        .take(n_windows)
        .enumerate()
    {
        let lo = LittleEndian::read_f64(&rec[0..8]);
        let hi = LittleEndian::read_f64(&rec[8..16]);
        if !(lo.is_finite() && hi.is_finite() && hi > lo) {
            return Err(format!(
                "SWATH window {} of {n_windows} in the method has an invalid m/z range \
                 ({lo} to {hi}); the isolation windows of this run cannot be assigned",
                k + 1
            ));
        }
        out.push((lo, hi));
    }
    if out.len() < n_windows {
        return Err(format!(
            "the SWATH method declares {n_windows} isolation windows but holds {}; the isolation \
             windows of this run cannot be assigned",
            out.len()
        ));
    }
    Ok(out)
}

fn parse_experiment_ms_level(header: &[u8]) -> Option<u8> {
    header
        .get(0xB0..0xB4)
        .map(LittleEndian::read_u32)
        .and_then(|v| match v {
            1 => Some(1),
            2 => Some(2),
            _ => None,
        })
}

fn parse_experiment_scan_window(header_ex: &[u8]) -> Option<(f64, f64)> {
    let lo = header_ex.get(0x3A..0x42).map(LittleEndian::read_f64)?;
    let hi = header_ex.get(0x42..0x4A).map(LittleEndian::read_f64)?;
    (lo.is_finite() && hi.is_finite() && hi > lo && hi <= 10_000.0).then_some((lo, hi))
}

fn parse_mass_range_ce(mass_range: &[u8]) -> Option<f64> {
    const KEY: [u8; 6] = [0x04, 0x00, b'C', 0x00, b'E', 0x00];
    let pos = mass_range.windows(KEY.len()).position(|w| w == KEY)?;
    let val = mass_range.get(pos + KEY.len()..pos + KEY.len() + 4)?;
    let ce = f64::from(LittleEndian::read_f32(val));
    (ce.is_finite() && ce > 0.0 && ce < 500.0).then_some(ce)
}

fn count_period_experiments<R: Read + Seek>(cf: &mut CompoundFile<R>) -> usize {
    if let Some(ps) = read_stream(
        cf,
        "/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream",
    ) {
        if let Some(bytes) = ps.get(0x4A..0x4E) {
            let n = usize::try_from(LittleEndian::read_u32(bytes)).unwrap_or(0);
            if (1..=4096).contains(&n) {
                return n;
            }
        }
    }
    let mut n = 0usize;
    while cf
        .open_stream(format!(
            "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment{n}/ExperimentHeader"
        ))
        .is_ok()
    {
        n += 1;
    }
    n
}

/// Read all `.wiff` CFBF streams needed for spectrum iteration.
pub(crate) fn load_wiff_metadata<R: Read + Seek>(
    cf: &mut CompoundFile<R>,
) -> Result<WiffMetadata, String> {
    let idx_bytes = read_stream(cf, "/SampleSubtree/Sample1/Idx")
        .ok_or_else(|| "missing /SampleSubtree/Sample1/Idx stream".to_string())?;
    let idx = parse_idx(&idx_bytes)?;

    let tdc_bin = read_stream(cf, "/SampleSubtree/Sample1/TDCInfo")
        .map(|b| parse_tdc_bin_ns(&b))
        .transpose()?;
    let tdc_bin_defaulted = tdc_bin.is_none();
    let dt_bin = tdc_bin.unwrap_or(DEFAULT_TDC_BIN_NS);

    let (default_cal, scan_cals, has_tof_data) =
        match read_stream(cf, "/SampleSubtree/Sample1/TOFCalibrationData")
            .and_then(|b| parse_tof_calibration(&b, dt_bin))
        {
            Some((d, v)) => (d, v, true),
            None => {
                return Err("missing or empty TripleTOF TOFCalibrationData stream".to_string());
            }
        };

    let swath_windows = read_stream(cf, "/MethodSubtree/Method1/DeviceMethod0/SWATHMethod")
        .map(|b| parse_swath_windows(&b))
        .transpose()?
        .unwrap_or_default();

    let n_exp = count_period_experiments(cf).max(if swath_windows.is_empty() {
        1
    } else {
        swath_windows.len() + 1
    });

    let mut experiments = Vec::with_capacity(n_exp);
    let mut ms2_ordinal = 0usize;
    for e in 0..n_exp {
        let base = format!("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment{e}");
        let header = read_stream(cf, &format!("{base}/ExperimentHeader"));
        let header_ex = read_stream(cf, &format!("{base}/ExperimentHeaderEx"));
        let mass_range = read_stream(cf, &format!("{base}/MassRangeEx/MassRangeEx"));

        let ms_level = header
            .as_deref()
            .and_then(parse_experiment_ms_level)
            .unwrap_or(if e == 0 { 1 } else { 2 });
        let scan_window = header_ex.as_deref().and_then(parse_experiment_scan_window);
        let collision_energy = mass_range.as_deref().and_then(parse_mass_range_ce);

        let (iso_target, iso_lo, iso_hi) = if ms_level == 2 {
            let win = swath_windows.get(ms2_ordinal).copied();
            ms2_ordinal += 1;
            match win {
                Some((lo, hi)) => {
                    let mid = 0.5 * (lo + hi);
                    let half = 0.5 * (hi - lo);
                    (Some(mid), Some(half), Some(half))
                }
                None => {
                    return Err(format!(
                        "experiment {} is an MS2 experiment without a SWATH isolation window \
                         ({} windows in the method); the native .wiff reader supports SWATH \
                         (DIA) acquisitions only, convert other .wiff files to mzML",
                        e + 1,
                        swath_windows.len()
                    ));
                }
            }
        } else {
            (None, None, None)
        };

        experiments.push(ExperimentMeta {
            ms_level,
            isolation_target_mz: iso_target,
            isolation_lower_offset: iso_lo,
            isolation_upper_offset: iso_hi,
            scan_window,
            collision_energy,
        });
    }

    Ok(WiffMetadata {
        idx,
        default_cal,
        scan_cals,
        experiments,
        has_tof_data,
        tdc_bin_defaulted,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn idx_record_parses_offset_size_rt_ms_and_tic() {
        let mut buf = vec![0u8; STREAM_HEADER_BYTES + IDX_RECORD_BYTES];
        let rec = &mut buf[STREAM_HEADER_BYTES..];
        LittleEndian::write_u32(&mut rec[0..4], 100);
        LittleEndian::write_u32(&mut rec[4..8], 532);
        LittleEndian::write_f64(&mut rec[8..16], 231.0);
        LittleEndian::write_f64(&mut rec[18..26], 16611.0);

        let parsed = parse_idx(&buf).unwrap();
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].scan_offset, 100);
        assert_eq!(parsed[0].scan_size, 532);
        assert!((parsed[0].rt_ms - 231.0).abs() < 1e-12);
        assert!((parsed[0].tic - 16611.0).abs() < 1e-12);
    }

    fn idx_record(scan_offset: u64, scan_size: u64) -> IdxRecord {
        IdxRecord {
            scan_offset,
            scan_size,
            rt_ms: 0.0,
            tic: 0.0,
        }
    }

    #[test]
    fn a_scan_record_past_the_end_of_the_scan_file_fails_naming_the_scan() {
        let idx = [idx_record(0, 100), idx_record(100, 60), idx_record(160, 0), idx_record(160, 30)];
        let e = check_scan_layout(&idx, 48, 200).unwrap_err();
        assert!(
            e.contains("scan 2 ends at byte 208") && e.contains("200-byte"),
            "{e}"
        );
        assert!(check_scan_layout(&idx, 48, 238).is_ok());
    }

    #[test]
    fn the_last_block_may_run_past_the_end_of_the_scan_file_but_must_start_inside_it() {
        let idx = [idx_record(0, 100), idx_record(100, 60)];
        assert!(check_scan_layout(&idx, 48, 204).is_ok());
        let e = check_scan_layout(&idx, 48, 148).unwrap_err();
        assert!(e.contains("scan 2 starts at byte 148"), "{e}");
    }

    #[test]
    fn a_scan_record_before_its_predecessor_fails_naming_the_scan() {
        let idx = [idx_record(0, 100), idx_record(100, 50), idx_record(40, 10)];
        let e = check_scan_layout(&idx, 48, 1_000).unwrap_err();
        assert!(e.contains("scan 3 starts at block offset 40"), "{e}");
    }

    #[test]
    fn quadratic_calibration_matches_observed_values() {
        let cal = TofCalParams {
            a: 0.0007018860047,
            b: -14.661869181,
            dt_bin: 0.025,
        };
        let mz = cal.mz(1_201_772.0);
        assert!((mz - 445.123_8).abs() < 0.002, "mz={mz}");
    }

    #[test]
    fn mass_range_extracts_ce_not_ces() {
        let mut mr = Vec::new();
        mr.extend_from_slice(&[0x06, 0x00, b'C', 0, b'E', 0, b'S', 0]);
        mr.extend_from_slice(&5.0f32.to_le_bytes());
        mr.extend_from_slice(&[0x04, 0x00, b'C', 0, b'E', 0]);
        mr.extend_from_slice(&32.5f32.to_le_bytes());
        assert_eq!(parse_mass_range_ce(&mr), Some(32.5));
    }

    #[test]
    fn swath_windows_parse_all_entries() {
        let mut sw = vec![0u8; 40 + 2 * 20];
        LittleEndian::write_u16(&mut sw[38..40], 2);
        LittleEndian::write_f64(&mut sw[40..48], 399.5);
        LittleEndian::write_f64(&mut sw[48..56], 406.5);
        LittleEndian::write_f32(&mut sw[56..60], 5.0);
        LittleEndian::write_f64(&mut sw[60..68], 405.5);
        LittleEndian::write_f64(&mut sw[68..76], 412.5);
        LittleEndian::write_f32(&mut sw[76..80], 5.0);

        let wins = parse_swath_windows(&sw).unwrap();
        assert_eq!(wins, vec![(399.5, 406.5), (405.5, 412.5)]);
    }

    #[test]
    fn a_zero_width_swath_window_fails_the_read_naming_the_record() {
        let mut sw = vec![0u8; 40 + 3 * 20];
        LittleEndian::write_u16(&mut sw[38..40], 3);
        for (k, (lo, hi)) in [(399.5, 406.5), (406.0, 406.0), (405.5, 412.5)]
            .into_iter()
            .enumerate()
        {
            let at = 40 + 20 * k;
            LittleEndian::write_f64(&mut sw[at..at + 8], lo);
            LittleEndian::write_f64(&mut sw[at + 8..at + 16], hi);
        }
        let e = parse_swath_windows(&sw).unwrap_err();
        assert!(e.contains("SWATH window 2 of 3") && e.contains("406 to 406"), "{e}");
    }

    #[test]
    fn a_swath_method_with_fewer_records_than_declared_fails_the_read() {
        let mut sw = vec![0u8; 40 + 20];
        LittleEndian::write_u16(&mut sw[38..40], 2);
        LittleEndian::write_f64(&mut sw[40..48], 399.5);
        LittleEndian::write_f64(&mut sw[48..56], 406.5);
        let e = parse_swath_windows(&sw).unwrap_err();
        assert!(e.contains("declares 2") && e.contains("holds 1"), "{e}");
    }

    /// An in-memory `.wiff` compound file holding `streams` (CFBF path, bytes).
    fn compound_file(streams: &[(&str, Vec<u8>)]) -> CompoundFile<std::io::Cursor<Vec<u8>>> {
        use std::io::Write;
        let mut cf = CompoundFile::create(std::io::Cursor::new(Vec::new())).unwrap();
        for (path, bytes) in streams {
            if let Some((parent, _)) = path.rsplit_once('/') {
                cf.create_storage_all(parent).unwrap();
            }
            cf.create_stream(path).unwrap().write_all(bytes).unwrap();
        }
        cf
    }

    /// The streams of a two-experiment run (MS1, then MS2) with no `SWATHMethod`, as in a
    /// data-dependent acquisition.
    fn streams_without_swath_method() -> Vec<(&'static str, Vec<u8>)> {
        let mut idx = vec![0u8; STREAM_HEADER_BYTES + IDX_RECORD_BYTES];
        LittleEndian::write_u32(
            &mut idx[STREAM_HEADER_BYTES + 4..STREAM_HEADER_BYTES + 8],
            8,
        );
        let mut tdc = vec![0u8; 72];
        LittleEndian::write_f64(&mut tdc[32..40], DEFAULT_TDC_BIN_NS);
        let mut tof = vec![0u8; TOF_HEADER_BYTES];
        LittleEndian::write_f64(&mut tof[32..40], 0.0007018860047);
        LittleEndian::write_f64(&mut tof[40..48], -14.661869181);
        let mut ps = vec![0u8; 78];
        LittleEndian::write_u32(&mut ps[0x4A..0x4E], 2);
        let mut eh0 = vec![0u8; 180];
        LittleEndian::write_u32(&mut eh0[0xB0..0xB4], 1);
        let mut eh1 = vec![0u8; 180];
        LittleEndian::write_u32(&mut eh1[0xB0..0xB4], 2);
        vec![
            ("/SampleSubtree/Sample1/Idx", idx),
            ("/SampleSubtree/Sample1/TDCInfo", tdc),
            ("/SampleSubtree/Sample1/TOFCalibrationData", tof),
            (
                "/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream",
                ps,
            ),
            (
                "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment0/ExperimentHeader",
                eh0,
            ),
            (
                "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment1/ExperimentHeader",
                eh1,
            ),
        ]
    }

    #[test]
    fn an_implausible_tdc_bin_width_fails_the_read() {
        let mut tdc = vec![0u8; 72];
        LittleEndian::write_f64(&mut tdc[32..40], 50.0);
        let e = parse_tdc_bin_ns(&tdc).unwrap_err();
        assert!(e.contains("implausible TDC bin width of 50 ns"), "{e}");
        assert!(parse_tdc_bin_ns(&tdc[..16]).is_err());
        LittleEndian::write_f64(&mut tdc[32..40], 0.025);
        assert_eq!(parse_tdc_bin_ns(&tdc), Ok(0.025));

        let mut streams = streams_with_one_swath_window();
        for (path, bytes) in &mut streams {
            if path.ends_with("TDCInfo") {
                LittleEndian::write_f64(&mut bytes[32..40], -1.0);
            }
        }
        let e = load_wiff_metadata(&mut compound_file(&streams)).unwrap_err();
        assert!(e.contains("implausible TDC bin width of -1 ns"), "{e}");
    }

    #[test]
    fn a_missing_tdc_info_stream_uses_the_default_bin_and_is_flagged() {
        let streams: Vec<_> = streams_with_one_swath_window()
            .into_iter()
            .filter(|(path, _)| !path.ends_with("TDCInfo"))
            .collect();
        let meta = load_wiff_metadata(&mut compound_file(&streams)).unwrap();
        assert!(meta.tdc_bin_defaulted);
        assert_eq!(meta.default_cal.dt_bin, DEFAULT_TDC_BIN_NS);
        let mut cf = compound_file(&streams_with_one_swath_window());
        assert!(!load_wiff_metadata(&mut cf).unwrap().tdc_bin_defaulted);
    }

    /// `streams_without_swath_method` plus a `SWATHMethod` with one window, so the MS2
    /// experiment has an isolation window.
    fn streams_with_one_swath_window() -> Vec<(&'static str, Vec<u8>)> {
        let mut sw = vec![0u8; 40 + 20];
        LittleEndian::write_u16(&mut sw[38..40], 1);
        LittleEndian::write_f64(&mut sw[40..48], 399.5);
        LittleEndian::write_f64(&mut sw[48..56], 406.5);
        let mut streams = streams_without_swath_method();
        streams.push(("/MethodSubtree/Method1/DeviceMethod0/SWATHMethod", sw));
        streams
    }

    #[test]
    fn an_ms2_experiment_without_an_isolation_window_fails_the_read() {
        let mut cf = compound_file(&streams_without_swath_method());
        let e = load_wiff_metadata(&mut cf).unwrap_err();
        assert!(
            e.contains("experiment 2") && e.contains("SWATH (DIA) acquisitions only"),
            "{e}"
        );
    }
}
