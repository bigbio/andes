//! Checks the Thermo `.raw` reader on real files given as arguments:
//!
//! ```text
//! cargo run --release -p input --features thermo --example thermo -- a.raw b.raw ...
//! ```
//!
//! For each file it prints one tab-separated line: the MS2 spectra the reader emits (the first
//! needs a native id, a precursor and peaks), the MS2 spectra of a chunked read whose MS1 links
//! must be consistent, the scans whose filter fields and filter text
//! were compared, how many of them give different answers (MS3 precursor, PQD, supplemental
//! collision), and whether four parallel readers give the spectra of one. Mismatching scans
//! follow on lines starting with `#`. The exit status is 1 when any check fails.

use std::process::ExitCode;

use input::ThermoRawReader;

/// Per spectrum: title, precursor m/z, peak count and a checksum of the peaks.
type Summary = Vec<(String, f64, usize, u64)>;

fn summary(reader: ThermoRawReader) -> Result<Summary, String> {
    reader
        .map(|s| {
            let s = s.map_err(|e| e.to_string())?;
            let checksum = s
                .peaks
                .iter()
                .map(|&(mz, i)| mz.to_bits() ^ u64::from(i.to_bits()))
                .fold(0u64, |a, b| a.wrapping_add(b));
            Ok((s.title, s.precursor_mz, s.peaks.len(), checksum))
        })
        .collect()
}

/// The MS2 spectra of a chunked read, or why its MS1 link is inconsistent.
fn chunked(path: &str) -> Result<usize, String> {
    let mut reader = ThermoRawReader::open(path).map_err(|e| e.to_string())?;
    let mut total = 0usize;
    let mut broken = None;
    reader.read_with_ms1_chunked(5000, 0, |chunk, link| {
        if chunk.len() != link.ms2_to_ms1.len() {
            broken = Some(format!(
                "{} MS2 spectra but {} MS1 links",
                chunk.len(),
                link.ms2_to_ms1.len()
            ));
        }
        if link
            .ms2_to_ms1
            .iter()
            .flatten()
            .any(|&i| i >= link.ms1_peaks.len())
        {
            broken = Some("an MS1 link past the MS1 scans".to_string());
        }
        total += chunk.len();
    });
    broken.map_or(Ok(total), Err)
}

fn check(path: &str) -> Result<bool, String> {
    let one = summary(ThermoRawReader::open(path).map_err(|e| e.to_string())?)?;
    let four = summary(
        ThermoRawReader::open(path)
            .map_err(|e| e.to_string())?
            .with_parallel_reads(4),
    )?;
    let chunked_ms2 = chunked(path)?;
    let (compared, mismatches) =
        input::thermo::filter_field_mismatches(path).map_err(|e| e.to_string())?;
    let identical = one == four;
    println!(
        "{path}\t{}\t{chunked_ms2}\t{compared}\t{}\t{identical}",
        one.len(),
        mismatches.len()
    );
    for m in mismatches.iter().take(20) {
        println!("# {m}");
    }
    let first_ok = one
        .first()
        .is_some_and(|(title, mz, n, _)| title.contains("scan=") && *mz > 0.0 && *n > 0);
    Ok(first_ok
        && chunked_ms2 > 0
        && compared > 0
        && mismatches.is_empty()
        && identical)
}

fn main() -> ExitCode {
    let paths: Vec<String> = std::env::args().skip(1).collect();
    if paths.is_empty() {
        eprintln!("usage: thermo <file.raw>...");
        return ExitCode::from(2);
    }
    println!("file\tms2\tchunked_ms2\tfilters_compared\tfilter_mismatches\tparallel_identical");
    let mut ok = true;
    for path in &paths {
        match check(path) {
            Ok(passed) => ok &= passed,
            Err(e) => {
                println!("{path}\terror: {e}");
                ok = false;
            }
        }
    }
    if ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
