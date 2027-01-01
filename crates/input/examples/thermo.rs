//! Checks the Thermo `.raw` reader on real files given as arguments:
//!
//! ```text
//! cargo run --release -p input --features thermo --example thermo -- [--digests FILE] a.raw ...
//! ```
//!
//! For each file it prints one tab-separated line: the MS2 spectra the reader emits (the first
//! needs a native id, a precursor and peaks), the MS2 spectra of a chunked read whose MS1 links
//! must be consistent, the scans whose filter fields and filter text were compared, how many of
//! them give different answers (MS3 precursor, PQD, supplemental collision), the scans any of
//! these reads skipped, the readers a four-reader read really used, whether it gives the
//! spectra of one reader, and the digest of the read. Mismatching scans follow on lines
//! starting with `#`. The exit status is 1 when any check fails.
//!
//! The digest is the 64-bit FNV-1a hash of every MS2 spectrum (every field, peaks as bit
//! patterns) and then every MS1 scan, in reading order, serialised little-endian; the same
//! file read on any platform gives the same digest. `--digests FILE` names a table of
//! `<file name>\t<digest>` lines: every file checked must be listed there with its digest.

use std::collections::HashMap;
use std::process::ExitCode;

use input::{Spectrum, ThermoRawReader};
use model::scan::Ms1Scan;

/// The 64-bit FNV-1a hash of what is fed to it.
struct Digest(u64);

impl Digest {
    fn new() -> Self {
        Digest(0xcbf2_9ce4_8422_2325)
    }

    fn bytes(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= u64::from(b);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    fn u64(&mut self, v: u64) {
        self.bytes(&v.to_le_bytes());
    }

    fn u32(&mut self, v: u32) {
        self.bytes(&v.to_le_bytes());
    }

    fn text(&mut self, v: &str) {
        self.u64(v.len() as u64);
        self.bytes(v.as_bytes());
    }

    /// A present value as a 1 byte and the value, an absent one as a 0 byte.
    fn option<T: Copy>(&mut self, v: Option<T>, mut put: impl FnMut(&mut Self, T)) {
        match v {
            Some(v) => {
                self.bytes(&[1]);
                put(self, v);
            }
            None => self.bytes(&[0]),
        }
    }

    fn peaks(&mut self, peaks: &[(f64, f32)]) {
        self.u64(peaks.len() as u64);
        for &(mz, intensity) in peaks {
            self.u64(mz.to_bits());
            self.u32(intensity.to_bits());
        }
    }

    fn spectrum(&mut self, s: &Spectrum) {
        let Spectrum {
            title,
            precursor_mz,
            precursor_intensity,
            precursor_charge,
            rt_seconds,
            scan,
            peaks,
            activation_method,
            isolation_lower_offset,
            isolation_upper_offset,
            isolation_target_mz,
            mobility_window,
            faims_cv,
        } = s;
        self.bytes(b"ms2");
        self.text(title);
        self.u64(precursor_mz.to_bits());
        self.option(*precursor_intensity, |d, v| d.u32(v.to_bits()));
        self.option(*precursor_charge, |d, v| d.u32(v as u32));
        self.option(*rt_seconds, |d, v| d.u64(v.to_bits()));
        self.option(*scan, |d, v| d.u32(v as u32));
        self.peaks(peaks);
        self.option(activation_method.as_ref(), |d, v| d.text(&format!("{v:?}")));
        self.option(*isolation_lower_offset, |d, v| d.u64(v.to_bits()));
        self.option(*isolation_upper_offset, |d, v| d.u64(v.to_bits()));
        self.option(*isolation_target_mz, |d, v| d.u64(v.to_bits()));
        self.option(*mobility_window, |d, (lo, hi)| {
            d.u32(lo);
            d.u32(hi);
        });
        if let Some(v) = faims_cv {
            self.bytes(b"faims");
            self.u32(v.to_bits());
        }
    }

    fn ms1(&mut self, m: &Ms1Scan) {
        let Ms1Scan {
            rt,
            peaks,
            id,
            faims_cv,
            mobility,
        } = m;
        self.bytes(b"ms1");
        self.u64(rt.to_bits());
        self.peaks(peaks);
        self.text(id);
        self.option(*faims_cv, |d, v| d.u32(v.to_bits()));
        self.u64(mobility.len() as u64);
        for v in mobility {
            self.u32(v.to_bits());
        }
    }
}

/// What one read of a file gave.
struct Read {
    ms2: usize,
    first_ok: bool,
    skipped: usize,
    readers: usize,
    digest: u64,
}

/// Reads every MS2 spectrum and MS1 scan of `path` with `readers` readers.
fn read(path: &str, readers: usize) -> Result<Read, String> {
    let mut reader = ThermoRawReader::open(path)
        .map_err(|e| e.to_string())?
        .with_parallel_reads(readers)
        .with_run_ms1_capture(true);
    let mut digest = Digest::new();
    let mut ms2 = 0usize;
    let mut first_ok = false;
    for s in reader.by_ref() {
        let s = s.map_err(|e| e.to_string())?;
        if ms2 == 0 {
            first_ok = s.title.contains("scan=") && s.precursor_mz > 0.0 && !s.peaks.is_empty();
        }
        digest.spectrum(&s);
        ms2 += 1;
    }
    for m in &reader.take_run_ms1() {
        digest.ms1(m);
    }
    Ok(Read {
        ms2,
        first_ok,
        skipped: reader.skipped_count(),
        readers: reader.active_readers(),
        digest: digest.0,
    })
}

/// The MS2 spectra of a chunked read and the scans it skipped, or why its MS1 link is
/// inconsistent.
fn chunked(path: &str) -> Result<(usize, usize), String> {
    let mut reader = ThermoRawReader::open(path).map_err(|e| e.to_string())?;
    let mut total = 0usize;
    let mut broken = None;
    let (skipped, _) = reader.read_with_ms1_chunked(5000, 0, |chunk, link| {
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
    broken.map_or(Ok((total, skipped)), Err)
}

/// The expected digests by file name, from `<file name>\t<digest>` lines (`#` lines skipped).
fn expected_digests(path: &str) -> Result<HashMap<String, u64>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = HashMap::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (name, digest) = line
            .split_once('\t')
            .ok_or_else(|| format!("{path}: not `<file name>\\t<digest>`: {line}"))?;
        let digest = u64::from_str_radix(digest.trim(), 16)
            .map_err(|e| format!("{path}: bad digest in `{line}`: {e}"))?;
        out.insert(name.trim().to_string(), digest);
    }
    Ok(out)
}

fn file_name(path: &str) -> &str {
    path.rsplit(['/', '\\']).next().unwrap_or(path)
}

fn check(path: &str, expected: Option<&HashMap<String, u64>>) -> Result<bool, String> {
    let one = read(path, 1)?;
    let four = read(path, 4)?;
    let (chunked_ms2, chunked_skipped) = chunked(path)?;
    let filters = input::thermo::filter_field_mismatches(path).map_err(|e| e.to_string())?;
    let skipped = one.skipped + four.skipped + chunked_skipped + filters.skipped;
    let identical = one.ms2 == four.ms2 && one.digest == four.digest;
    let digest_ok = match expected {
        None => true,
        Some(table) => table.get(file_name(path)) == Some(&one.digest),
    };
    println!(
        "{path}\t{}\t{chunked_ms2}\t{}\t{}\t{skipped}\t{}\t{identical}\t{:016x}\t{}",
        one.ms2,
        filters.compared,
        filters.mismatches.len(),
        four.readers,
        one.digest,
        match expected {
            None => "unchecked",
            Some(_) if digest_ok => "expected",
            Some(_) => "UNEXPECTED",
        }
    );
    for m in filters.mismatches.iter().take(20) {
        println!("# {m}");
    }
    Ok(one.first_ok
        && chunked_ms2 == one.ms2
        && filters.compared > 0
        && filters.mismatches.is_empty()
        && skipped == 0
        && four.readers == 4
        && identical
        && digest_ok)
}

fn main() -> ExitCode {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let mut expected = None;
    if args.first().is_some_and(|a| a == "--digests") {
        let Some(table) = args.get(1).cloned() else {
            println!("--digests needs a file");
            return ExitCode::from(2);
        };
        match expected_digests(&table) {
            Ok(t) => expected = Some(t),
            Err(e) => {
                println!("{e}");
                return ExitCode::from(2);
            }
        }
        args.drain(..2);
    }
    if args.is_empty() {
        println!("usage: thermo [--digests FILE] <file.raw>...");
        return ExitCode::from(2);
    }
    println!(
        "file\tms2\tchunked_ms2\tfilters_compared\tfilter_mismatches\tskipped\treaders\t\
         parallel_identical\tdigest\tdigest_check"
    );
    let mut ok = true;
    for path in &args {
        match check(path, expected.as_ref()) {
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
