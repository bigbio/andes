#![cfg(feature = "sciex")]

use std::io::Write;
use std::path::PathBuf;

use byteorder::{ByteOrder, LittleEndian};
use cfb::CompoundFile;
use input::sciex::scan::{centroid_tof_points, SCAN_FILE_HEADER_BYTES};
use input::sciex::wiff::TofCalParams;
use input::{InstrumentType, SciexReader};
use model::activation::ActivationMethod;

/// Lowest Pearson correlation of log intensities between matched native and converted-mzML
/// peaks. The native reader reports each peak's trapezoid profile area and the SCIEX converter
/// writes its own centroid intensity, so the two are not expected to agree exactly: on
/// PXD030304 run 190115_9131_004HL_007L9 the whole-run value is 0.911 with 99.5 % of peaks
/// matched and a median error of 0.09 ppm. Identifications, not this correlation, judge the
/// reader.
const MIN_LOG_INTENSITY_R: f64 = 0.90;

fn write_synthetic_wiff_pair(dir: &std::path::Path) -> PathBuf {
    let wiff_path = dir.join("synthetic.wiff");
    let scan_path = dir.join("synthetic.wiff.scan");

    let a = 0.0007018860047_f64;
    let b = -14.661869181_f64;
    let dt_bin = 0.025_f64;

    let mut blk0 = Vec::new();
    blk0.extend_from_slice(&1_201_760u32.to_le_bytes());
    blk0.extend_from_slice(&[0x7d, 0xe8, 0x03]);
    blk0.extend_from_slice(&[0x7d, 0xb8, 0x0b]);
    blk0.extend_from_slice(&[0x7d, 0xcc, 0x10]);
    blk0.extend_from_slice(&[0x7d, 0xb8, 0x0b]);
    blk0.extend_from_slice(&[0x7d, 0xe8, 0x03]);
    blk0.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);
    while blk0.len() % 4 != 0 {
        blk0.push(0xff);
    }

    let mut blk1 = Vec::new();
    blk1.extend_from_slice(&774_716u32.to_le_bytes());
    blk1.extend_from_slice(&[0x7d, 0x20, 0x03]);
    blk1.extend_from_slice(&[0x7d, 0x84, 0x03]);
    blk1.extend_from_slice(&[0x7d, 0x20, 0x03]);
    blk1.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);
    while blk1.len() % 4 != 0 {
        blk1.push(0xff);
    }

    let mut scan_bytes = vec![0u8; SCAN_FILE_HEADER_BYTES as usize];
    scan_bytes.extend_from_slice(&blk0);
    scan_bytes.extend_from_slice(&blk1);
    std::fs::write(&scan_path, &scan_bytes).unwrap();

    let mut idx = vec![0u8; 32 + 2 * 54];
    LittleEndian::write_u32(&mut idx[4..8], 4);
    for (k, (off, sz, rt_ms, tic)) in [
        (0u32, blk0.len() as u32, 174.0_f64, 12_300.0_f64),
        (blk0.len() as u32, blk1.len() as u32, 231.0_f64, 2_500.0_f64),
    ]
    .into_iter()
    .enumerate()
    {
        let r = &mut idx[32 + k * 54..32 + (k + 1) * 54];
        LittleEndian::write_u32(&mut r[0..4], off);
        LittleEndian::write_u32(&mut r[4..8], sz);
        LittleEndian::write_f64(&mut r[8..16], rt_ms);
        LittleEndian::write_f64(&mut r[18..26], tic);
    }

    let mut tdc = vec![0u8; 72];
    LittleEndian::write_f64(&mut tdc[32..40], dt_bin);

    let mut tof = vec![0u8; 56 + 2 * 20];
    LittleEndian::write_f64(&mut tof[32..40], a);
    LittleEndian::write_f64(&mut tof[40..48], b);
    LittleEndian::write_u32(&mut tof[52..56], 2);
    for k in 0..2 {
        let r = &mut tof[56 + k * 20..56 + (k + 1) * 20];
        LittleEndian::write_f64(&mut r[0..8], a);
        LittleEndian::write_f64(&mut r[8..16], b);
    }

    let mut ps = vec![0u8; 78];
    LittleEndian::write_u32(&mut ps[0x4A..0x4E], 2);

    let mut sw = vec![0u8; 40 + 20];
    LittleEndian::write_u16(&mut sw[36..38], 1);
    LittleEndian::write_u16(&mut sw[38..40], 1);
    LittleEndian::write_f64(&mut sw[40..48], 399.5);
    LittleEndian::write_f64(&mut sw[48..56], 406.5);
    LittleEndian::write_f32(&mut sw[56..60], 5.0);

    let mut eh0 = vec![0u8; 180];
    LittleEndian::write_u32(&mut eh0[0xB0..0xB4], 1);
    let mut eh1 = vec![0u8; 180];
    LittleEndian::write_u32(&mut eh1[0xB0..0xB4], 2);

    let mut mr1 = Vec::new();
    mr1.extend_from_slice(&[0x04, 0x00, b'C', 0, b'E', 0]);
    mr1.extend_from_slice(&22.05_f32.to_le_bytes());

    let wiff_file = std::fs::File::create(&wiff_path).unwrap();
    let mut cf = CompoundFile::create(wiff_file).unwrap();
    cf.create_storage_all("/SampleSubtree/Sample1").unwrap();
    cf.create_storage_all("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment0/MassRangeEx")
        .unwrap();
    cf.create_storage_all("/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment1/MassRangeEx")
        .unwrap();

    for (path, bytes) in [
        ("/SampleSubtree/Sample1/Idx", idx.as_slice()),
        ("/SampleSubtree/Sample1/TDCInfo", tdc.as_slice()),
        ("/SampleSubtree/Sample1/TOFCalibrationData", tof.as_slice()),
        (
            "/MethodSubtree/Method1/DeviceMethod0/SWATHMethod",
            sw.as_slice(),
        ),
        (
            "/MethodSubtree/Method1/DeviceMethod0/Period0/PeriodStream",
            ps.as_slice(),
        ),
        (
            "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment0/ExperimentHeader",
            eh0.as_slice(),
        ),
        (
            "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment1/ExperimentHeader",
            eh1.as_slice(),
        ),
        (
            "/MethodSubtree/Method1/DeviceMethod0/Period0/Experiment1/MassRangeEx/MassRangeEx",
            mr1.as_slice(),
        ),
    ] {
        let mut s = cf.create_stream(path).unwrap();
        s.write_all(bytes).unwrap();
    }
    cf.flush().unwrap();
    wiff_path
}

#[test]
fn reads_synthetic_swath_wiff_pair_and_links_ms1() {
    let dir = tempfile::tempdir().unwrap();
    let wiff_path = write_synthetic_wiff_pair(dir.path());

    let (act, inst) = input::sciex::reader::detect_activation_instrument(&wiff_path);
    assert_eq!(act, Some(ActivationMethod::CID));
    assert_eq!(inst, Some(InstrumentType::TOF));

    let meta = input::sciex::reader::sample_ms2_meta(&wiff_path, 10).unwrap();
    assert_eq!(meta.n_ms2, 1);
    assert!((meta.isolation_widths[0] - 7.0).abs() < 1e-6);
    assert!((meta.collision_energies[0] - 22.05).abs() < 1e-3);

    let mut reader = SciexReader::open(&wiff_path)
        .unwrap()
        .with_run_ms1_capture(true)
        .with_scan_context_capture(true);
    let mut chunks = Vec::new();
    let (errs, _) = reader.read_with_ms1_chunked(10, usize::MAX, |chunk, link| {
        chunks.push((chunk, link));
    });
    assert_eq!(errs, 0);
    assert_eq!(chunks.len(), 1);
    let (specs, link) = &chunks[0];
    assert_eq!(specs.len(), 1);
    assert_eq!(link.ms1_peaks.len(), 1);
    assert_eq!(link.ms2_to_ms1, vec![Some(0)]);
    assert_eq!(specs[0].title, "sample=1 period=1 cycle=1 experiment=2");
    assert_eq!(specs[0].isolation_target_mz, Some(403.0));
    assert_eq!(specs[0].isolation_lower_offset, Some(3.5));
    assert_eq!(specs[0].isolation_upper_offset, Some(3.5));
    assert!((specs[0].rt_seconds.unwrap() - 0.231).abs() < 1e-6);
    assert_eq!(specs[0].peaks.len(), 1);

    let run_ms1 = reader.take_run_ms1();
    assert_eq!(run_ms1.len(), 1);
    assert!((run_ms1[0].rt - 0.174).abs() < 1e-6);
    assert_eq!(run_ms1[0].peaks.len(), 1);
    assert!((run_ms1[0].peaks[0].0 - 445.123).abs() < 0.01);

    let ctx = reader.take_scan_contexts();
    assert_eq!(ctx.len(), 1);
    assert_eq!(
        ctx[0].parent_id.as_deref(),
        Some("sample=1 period=1 cycle=1 experiment=1")
    );
}

#[test]
fn sciex_matches_reference_mzml_when_env_provided() {
    let Ok(wiff_str) = std::env::var("ANDES_TEST_WIFF") else {
        return;
    };
    let Ok(mzml_str) = std::env::var("ANDES_TEST_WIFF_MZML") else {
        return;
    };
    let wiff_path = std::path::Path::new(&wiff_str);
    let mzml_path = std::path::Path::new(&mzml_str);

    let mut wiff_reader = SciexReader::open(wiff_path)
        .unwrap()
        .with_run_ms1_capture(true);
    let mut mzml_reader = input::MzMLReader::new(input::open_buf_maybe_gz(mzml_path).unwrap())
        .with_run_ms1_capture(true);

    let w_specs: Vec<_> = wiff_reader.by_ref().map(|r| r.unwrap()).collect();
    let m_specs: Vec<_> = mzml_reader.by_ref().map(|r| r.unwrap()).collect();
    let w_ms1 = wiff_reader.take_run_ms1();
    let m_ms1 = mzml_reader.take_run_ms1();
    assert!(!w_specs.is_empty());
    let cycle_of = |title: &str| -> Option<u32> {
        title
            .split_whitespace()
            .find_map(|t| t.strip_prefix("cycle="))
            .and_then(|c| c.parse().ok())
    };
    let w_by_title: std::collections::HashMap<&str, &model::Spectrum> =
        w_specs.iter().map(|s| (s.title.as_str(), s)).collect();
    let m_titles: std::collections::HashSet<&str> =
        m_specs.iter().map(|s| s.title.as_str()).collect();
    let missing: Vec<&str> = m_titles
        .iter()
        .copied()
        .filter(|t| !w_by_title.contains_key(t))
        .collect();
    assert!(missing.is_empty(), "reference spectra the native reader lacks: {missing:?}");
    let last_cycle = w_specs.iter().filter_map(|s| cycle_of(&s.title)).max();
    let extra: Vec<&model::Spectrum> = w_specs
        .iter()
        .filter(|s| !m_titles.contains(s.title.as_str()))
        .collect();
    eprintln!(
        "MS2 spectra native {} reference {}; {} native only, all in the final cycle {:?}",
        w_specs.len(),
        m_specs.len(),
        extra.len(),
        last_cycle
    );
    assert!(
        extra.iter().all(|s| cycle_of(&s.title) == last_cycle),
        "native-only spectra outside the final, incomplete cycle"
    );
    assert!(!w_ms1.is_empty());
    let w_ms1_by_id: std::collections::HashMap<&str, _> =
        w_ms1.iter().map(|s| (s.id.as_str(), s)).collect();
    assert!(
        m_ms1.iter().all(|m| w_ms1_by_id.contains_key(m.id.as_str())),
        "reference MS1 scans the native reader lacks"
    );
    assert!(w_ms1.len() - m_ms1.len() <= 1, "more than the final cycle's MS1 scan is extra");
    #[derive(Default)]
    struct Agreement {
        total: usize,
        matched: usize,
        within_1ppm: usize,
        within_5ppm: usize,
        within_20ppm: usize,
    }
    let mut by_level = [Agreement::default(), Agreement::default()];
    let mut log_pairs: Vec<(f64, f64)> = Vec::new();
    let mut ppms = Vec::new();
    let mut compare = |level: usize, w: &[(f64, f32)], m: &[(f64, f32)]| {
        let a = &mut by_level[level];
        for &(mz_m, int_m) in m {
            a.total += 1;
            let Some(&(mz_w, int_w)) = w
                .iter()
                .min_by(|x, y| (x.0 - mz_m).abs().total_cmp(&(y.0 - mz_m).abs()))
            else {
                continue;
            };
            let ppm = (mz_w - mz_m).abs() / mz_m * 1e6;
            if ppm > 40.0 {
                continue;
            }
            a.matched += 1;
            a.within_1ppm += usize::from(ppm <= 1.0);
            a.within_5ppm += usize::from(ppm <= 5.0);
            a.within_20ppm += usize::from(ppm <= 20.0);
            ppms.push(ppm);
            if int_m > 0.0 && int_w > 0.0 {
                log_pairs.push((f64::from(int_m).ln(), f64::from(int_w).ln()));
            }
        }
    };
    for m in &m_ms1 {
        let w = w_ms1_by_id[m.id.as_str()];
        assert!((w.rt - m.rt).abs() < 1e-6, "{}", m.id);
        compare(0, &w.peaks, &m.peaks);
    }
    for m in &m_specs {
        let w = w_by_title[m.title.as_str()];
        assert!((w.precursor_mz - m.precursor_mz).abs() < 1e-9);
        assert_eq!(w.isolation_target_mz, m.isolation_target_mz);
        assert!(
            (w.rt_seconds.unwrap() - m.rt_seconds.unwrap()).abs() < 1e-6,
            "{}",
            m.title
        );
        compare(1, &w.peaks, &m.peaks);
    }
    for (name, a) in ["MS1", "MS2"].iter().zip(&by_level) {
        let pct = |n: usize| n as f64 / a.total.max(1) as f64 * 100.0;
        eprintln!(
            "{name}: reference peaks {}, nearest native peak within 40 ppm {:.1}%, <=1 ppm {:.1}%, <=5 ppm {:.1}%, <=20 ppm {:.1}%",
            a.total,
            pct(a.matched),
            pct(a.within_1ppm),
            pct(a.within_5ppm),
            pct(a.within_20ppm)
        );
    }
    let matched: usize = by_level.iter().map(|a| a.matched).sum();
    let total_m: usize = by_level.iter().map(|a| a.total).sum();
    let within_1ppm: usize = by_level.iter().map(|a| a.within_1ppm).sum();
    let within_5ppm: usize = by_level.iter().map(|a| a.within_5ppm).sum();
    let within_20ppm: usize = by_level.iter().map(|a| a.within_20ppm).sum();
    ppms.sort_by(f64::total_cmp);
    let med_ppm = ppms[ppms.len() / 2];
    let n_lp = log_pairs.len() as f64;
    let mean_x = log_pairs.iter().map(|p| p.0).sum::<f64>() / n_lp;
    let mean_y = log_pairs.iter().map(|p| p.1).sum::<f64>() / n_lp;
    let (mut cov, mut vx, mut vy) = (0.0, 0.0, 0.0);
    for &(x, y) in &log_pairs {
        cov += (x - mean_x) * (y - mean_y);
        vx += (x - mean_x).powi(2);
        vy += (y - mean_y).powi(2);
    }
    let pearson_log = cov / (vx * vy).sqrt();
    eprintln!(
        "whole-run equivalence ({} MS2, {} MS1 scans): matched={matched}/{total_m} ({:.1}%), <=1ppm={:.1}%, <=5ppm={:.1}%, <=20ppm={:.1}%, median |ppm|={med_ppm:.3}, log-int r={pearson_log:.4}",
        w_specs.len(),
        w_ms1.len(),
        matched as f64 / total_m as f64 * 100.0,
        within_1ppm as f64 / total_m as f64 * 100.0,
        within_5ppm as f64 / total_m as f64 * 100.0,
        within_20ppm as f64 / total_m as f64 * 100.0,
    );
    assert!(matched as f64 / total_m as f64 >= 0.99);
    assert!(med_ppm < 1.0, "median ppm too high: {med_ppm}");
    assert!(
        pearson_log >= MIN_LOG_INTENSITY_R,
        "intensity correlation too low: {pearson_log}"
    );
}

#[test]
fn direct_tof_cal_and_centroid_sanity() {
    let cal = TofCalParams {
        a: 0.000701886,
        b: -14.661869,
        dt_bin: 0.025,
    };
    let pts = centroid_tof_points(&[], cal);
    assert!(pts.is_empty());
}
