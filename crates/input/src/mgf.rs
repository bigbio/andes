use std::io::BufRead;

use model::Spectrum;

pub struct MgfReader<R: BufRead> {
    reader: R,
    line_no: usize,
    buf: String,
    spectrum_index: usize,
    /// The charge of the spectra that give none: the last `CHARGE=` outside a spectrum.
    header_charge: Option<i32>,
    /// Whether the last `BEGIN IONS` still lacks its `END IONS`: true between spectra after one
    /// that could not be read, whose remaining lines belong to no other.
    in_spectrum: bool,
    /// Set by an I/O error: the reader returns that error once, then ends, since a stream that
    /// failed (a truncated gzip member) fails the same way on every later read.
    failed: bool,
}

impl<R: BufRead> MgfReader<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line_no: 0,
            buf: String::new(),
            spectrum_index: 0,
            header_charge: None,
            in_spectrum: false,
            failed: false,
        }
    }

    /// Reads up to the next line that is neither blank nor a `#` comment, leaving it in
    /// `self.buf` (read it trimmed with [`Self::line`]); `false` at end of input.
    fn next_significant_line(&mut self) -> Result<bool, MgfParseError> {
        loop {
            self.buf.clear();
            let n = match self.reader.read_line(&mut self.buf) {
                Ok(n) => n,
                Err(source) => {
                    self.failed = true;
                    return Err(MgfParseError::Io {
                        line: self.line_no + 1,
                        source,
                    });
                }
            };
            if n == 0 {
                return Ok(false);
            }
            self.line_no += 1;
            let trimmed = self.buf.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            return Ok(true);
        }
    }

    /// The line [`Self::next_significant_line`] read, trimmed.
    fn line(&self) -> &str {
        self.buf.trim()
    }

    /// Reads up to the next `BEGIN IONS`; `false` at end of input. Header parameters
    /// (`NAME=value`, as `COM=` or `CHARGE=`) may come before it; any other line is an error.
    /// The rest of a spectrum that could not be read is skipped.
    fn next_begin_ions(&mut self) -> Result<bool, MgfParseError> {
        while self.next_significant_line()? {
            if self.line() == "BEGIN IONS" {
                self.in_spectrum = true;
                return Ok(true);
            }
            if self.in_spectrum {
                self.in_spectrum = self.line() != "END IONS";
                continue;
            }
            let Some((name, value)) = header_parameter(self.line()) else {
                return Err(MgfParseError::ExpectedBeginIons {
                    line: self.line_no,
                    got: self.line().to_string(),
                });
            };
            if name.eq_ignore_ascii_case("CHARGE") {
                self.header_charge = known_charge(value, self.line_no)?;
            }
        }
        Ok(false)
    }
}

impl<R: BufRead> Iterator for MgfReader<R> {
    type Item = Result<Spectrum, MgfParseError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        match self.next_begin_ions() {
            Ok(false) => return None,
            Ok(true) => {}
            Err(e) => return Some(Err(e)),
        }

        let begin_line_no = self.line_no;
        self.spectrum_index += 1;

        let mut title = String::new();
        let mut precursor_mz: Option<f64> = None;
        let mut precursor_intensity: Option<f32> = None;
        let mut precursor_charge = self.header_charge;
        let mut rt_seconds: Option<f64> = None;
        let mut scan: Option<i32> = None;
        let mut peaks: Vec<(f64, f32)> = Vec::new();

        loop {
            match self.next_significant_line() {
                Ok(false) => {
                    return Some(Err(MgfParseError::UnterminatedSpectrum {
                        line: begin_line_no,
                    }));
                }
                Ok(true) => {}
                Err(e) => return Some(Err(e)),
            }
            let line = self.line();

            if line == "END IONS" {
                self.in_spectrum = false;
                break;
            }

            if let Some(eq) = line.find('=') {
                let key = &line[..eq];
                let value = line[eq + 1..].trim();
                let is = |name: &str| key.eq_ignore_ascii_case(name);
                if is("TITLE") {
                    title = value.to_string();
                } else if is("PEPMASS") {
                    match parse_pepmass(value) {
                        Ok((mz, intensity)) => {
                            precursor_mz = Some(mz);
                            precursor_intensity = intensity;
                        }
                        Err(()) => {
                            return Some(Err(MgfParseError::BadPepmass {
                                line: self.line_no,
                                got: value.to_string(),
                            }))
                        }
                    }
                } else if is("CHARGE") {
                    match known_charge(value, self.line_no) {
                        Ok(z) => precursor_charge = z,
                        Err(e) => return Some(Err(e)),
                    }
                } else if is("RTINSECONDS") {
                    rt_seconds = value.parse().ok();
                } else if is("SCANS") {
                    scan = value.parse().ok();
                }
                continue;
            }

            match parse_peak(line) {
                Ok(Some((mz, intensity))) => peaks.push((mz, intensity)),
                Ok(None) => {}
                Err(()) => {
                    return Some(Err(MgfParseError::BadPeak {
                        line: self.line_no,
                        got: line.to_string(),
                    }))
                }
            }
        }

        let precursor_mz = match precursor_mz {
            Some(v) => v,
            None => {
                return Some(Err(MgfParseError::MissingPepmass {
                    line: begin_line_no,
                }))
            }
        };

        crate::sort_peaks_by_mz(&mut peaks);

        let scan = scan
            .or_else(|| scan_from_title(&title))
            .or_else(|| i32::try_from(self.spectrum_index).ok());

        Some(Ok(Spectrum {
            title,
            precursor_mz,
            precursor_intensity,
            precursor_charge,
            rt_seconds,
            scan,
            peaks,
            ..Default::default()
        }))
    }
}

/// The name and value of a `NAME=value` line; `None` for any other line.
fn header_parameter(line: &str) -> Option<(&str, &str)> {
    let (name, value) = line.split_once('=')?;
    let named = !name.is_empty()
        && name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_');
    named.then(|| (name, value.trim()))
}

/// The charge a `CHARGE=` value gives, `None` when it leaves the charge open.
fn known_charge(value: &str, line: usize) -> Result<Option<i32>, MgfParseError> {
    let got = || value.to_string();
    match parse_charge(value) {
        Ok(z) => Ok(z.and_then(|z| model::spectrum::known_precursor_charge(i64::from(z)))),
        Err(ChargeError::Malformed) => Err(MgfParseError::BadCharge { line, got: got() }),
        Err(ChargeError::Negative) => Err(MgfParseError::NegativeCharge { line, got: got() }),
    }
}

fn parse_pepmass(value: &str) -> Result<(f64, Option<f32>), ()> {
    let mut iter = value.split_ascii_whitespace();
    let mz: f64 = iter.next().ok_or(())?.parse().map_err(|_| ())?;
    if !mz.is_finite() || mz <= 0.0 {
        return Err(());
    }
    let intensity = iter
        .next()
        .map(|s| s.parse::<f32>())
        .transpose()
        .map_err(|_| ())?;
    Ok((mz, intensity))
}

fn scan_from_title(title: &str) -> Option<i32> {
    if let Some(pos) = title.find("scan=") {
        let digits: String = title[pos + "scan=".len()..]
            .chars()
            .take_while(char::is_ascii_digit)
            .collect();
        if let Ok(scan) = digits.parse::<i32>() {
            return Some(scan);
        }
    }
    let head = title.split_whitespace().next()?;
    let mut fields = head.rsplit('.');
    let charge = fields.next()?;
    let end = fields.next()?;
    let start = fields.next()?;
    fields.next()?;
    if charge.is_empty() || !charge.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let (start, end) = (start.parse::<i32>().ok()?, end.parse::<i32>().ok()?);
    (start > 0 && end >= start).then_some(start)
}

#[derive(Debug, PartialEq, Eq)]
enum ChargeError {
    Malformed,
    Negative,
}

fn parse_charge(value: &str) -> Result<Option<i32>, ChargeError> {
    let mut charge: Option<i32> = None;
    let mut several = false;
    let tokens = value
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|t| !t.is_empty() && !t.eq_ignore_ascii_case("and"));
    for token in tokens {
        let (digits, negative) = if let Some(d) = token.strip_suffix('-') {
            (d, true)
        } else if let Some(d) = token.strip_prefix('-') {
            (d, true)
        } else {
            let d = token.strip_suffix('+').unwrap_or(token);
            (d.strip_prefix('+').unwrap_or(d), false)
        };
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return Err(ChargeError::Malformed);
        }
        let z: i32 = digits.parse().map_err(|_| ChargeError::Malformed)?;
        if negative && z != 0 {
            return Err(ChargeError::Negative);
        }
        match charge {
            None => charge = Some(z),
            Some(first) if first != z => several = true,
            Some(_) => {}
        }
    }
    match charge {
        None => Err(ChargeError::Malformed),
        Some(_) if several => Ok(None),
        Some(z) => Ok(Some(z)),
    }
}

fn parse_peak(line: &str) -> Result<Option<(f64, f32)>, ()> {
    let mut iter = line.split_ascii_whitespace();
    let mz: f64 = iter.next().ok_or(())?.parse().map_err(|_| ())?;
    let intensity: f32 = iter.next().ok_or(())?.parse().map_err(|_| ())?;
    if !mz.is_finite() || mz <= 0.0 || !intensity.is_finite() || intensity < 0.0 {
        return Ok(None);
    }
    Ok(Some((mz, intensity)))
}

#[derive(thiserror::Error, Debug)]
pub enum MgfParseError {
    #[error("I/O error at line {line}: {source}")]
    Io {
        line: usize,
        #[source]
        source: std::io::Error,
    },

    #[error("expected `BEGIN IONS` at line {line}, got {got:?}")]
    ExpectedBeginIons { line: usize, got: String },

    #[error("unterminated spectrum starting at line {line} (no `END IONS` before EOF)")]
    UnterminatedSpectrum { line: usize },

    #[error("malformed PEPMASS at line {line}: {got:?}")]
    BadPepmass { line: usize, got: String },

    #[error("malformed CHARGE at line {line}: {got:?}")]
    BadCharge { line: usize, got: String },

    #[error(
        "negative CHARGE at line {line}: {got:?}; negative-ion spectra are not supported \
         (the precursor mass is computed for a protonated ion)"
    )]
    NegativeCharge { line: usize, got: String },

    #[error("malformed peak line at line {line}: expected `mz intensity`, got {got:?}")]
    BadPeak { line: usize, got: String },

    #[error("missing PEPMASS in spectrum starting at line {line}")]
    MissingPepmass { line: usize },
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stream that gives `ok` bytes, then fails every read, as a truncated gzip member does.
    struct Truncated {
        ok: &'static [u8],
    }

    impl std::io::Read for Truncated {
        fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
            if self.ok.is_empty() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "truncated",
                ));
            }
            let n = self.ok.len().min(out.len());
            out[..n].copy_from_slice(&self.ok[..n]);
            self.ok = &self.ok[n..];
            Ok(n)
        }
    }

    #[test]
    fn a_stream_that_fails_ends_the_reader_after_one_error() {
        let stream = Truncated {
            ok: b"BEGIN IONS\nPEPMASS=500.5\n",
        };
        let results: Vec<_> = MgfReader::new(std::io::BufReader::new(stream))
            .take(5)
            .collect();
        assert_eq!(results.len(), 1, "{results:?}");
        assert!(matches!(results[0], Err(MgfParseError::Io { .. })));
    }

    #[test]
    fn parse_pepmass_with_intensity() {
        assert_eq!(
            parse_pepmass("500.5 1000.0").unwrap(),
            (500.5, Some(1000.0))
        );
    }

    #[test]
    fn parse_pepmass_without_intensity() {
        assert_eq!(parse_pepmass("500.5").unwrap(), (500.5, None));
    }

    #[test]
    fn parse_pepmass_rejects_nonpositive_and_nonfinite() {
        assert!(parse_pepmass("0").is_err());
        assert!(parse_pepmass("0.0 1000.0").is_err());
        assert!(parse_pepmass("-5.0").is_err());
        assert!(parse_pepmass("inf").is_err());
        assert!(parse_pepmass("nan").is_err());
    }

    #[test]
    fn parse_pepmass_garbage_errors() {
        assert!(parse_pepmass("garbage").is_err());
    }

    #[test]
    fn parse_charge_single_value_forms() {
        assert_eq!(parse_charge("2+"), Ok(Some(2)));
        assert_eq!(parse_charge("3+"), Ok(Some(3)));
        assert_eq!(parse_charge("4"), Ok(Some(4)));
        assert_eq!(parse_charge("+2"), Ok(Some(2)));
        assert_eq!(parse_charge(" 2+ "), Ok(Some(2)));
        assert_eq!(parse_charge("0"), Ok(Some(0)));
    }

    #[test]
    fn parse_charge_several_states_is_unknown() {
        assert_eq!(parse_charge("2+ and 3+"), Ok(None));
        assert_eq!(parse_charge("2+,3+"), Ok(None));
        assert_eq!(parse_charge("3 and 4"), Ok(None));
        assert_eq!(parse_charge("2+, 3+ and 4+"), Ok(None));
    }

    #[test]
    fn parse_charge_repeated_state_is_that_state() {
        assert_eq!(parse_charge("2+ and 2+"), Ok(Some(2)));
        assert_eq!(parse_charge("3,3"), Ok(Some(3)));
    }

    #[test]
    fn parse_charge_negative_is_rejected() {
        assert_eq!(parse_charge("1-"), Err(ChargeError::Negative));
        assert_eq!(parse_charge("-2"), Err(ChargeError::Negative));
        assert_eq!(parse_charge("2+ and 2-"), Err(ChargeError::Negative));
    }

    #[test]
    fn parse_charge_malformed_is_rejected() {
        for value in [
            "", "and", "banana", "2+ or 3+", "+", "2++", "+-2", "2.0", "2+and3+",
        ] {
            assert_eq!(
                parse_charge(value),
                Err(ChargeError::Malformed),
                "{value:?}"
            );
        }
    }

    fn read_all(mgf: &str) -> Vec<Spectrum> {
        MgfReader::new(std::io::Cursor::new(mgf.as_bytes()))
            .map(|r| r.unwrap())
            .collect()
    }

    #[test]
    fn charge_zero_is_unknown() {
        let s = read_all("BEGIN IONS\nPEPMASS=500.5\nCHARGE=0\n100 1\nEND IONS\n");
        assert_eq!(s[0].precursor_charge, None);
        let s = read_all("BEGIN IONS\nPEPMASS=500.5\nCHARGE=2+\n100 1\nEND IONS\n");
        assert_eq!(s[0].precursor_charge, Some(2));
    }

    #[test]
    fn several_charge_states_leave_the_charge_unknown() {
        let s = read_all("BEGIN IONS\nPEPMASS=500.5\nCHARGE=2+ and 3+\n100 1\nEND IONS\n");
        assert_eq!(s[0].precursor_charge, None);
    }

    #[test]
    fn header_parameters_before_the_first_spectrum_are_not_errors() {
        let s = read_all(
            "COM=Project 7\nITOL=0.02\nITOLU=Da\nMASS=Monoisotopic\n_CUSTOM=a=b\n\n\
             BEGIN IONS\nPEPMASS=500.5\n100 1\nEND IONS\n",
        );
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].precursor_charge, None);
        assert_eq!(s[0].scan, Some(1));
    }

    #[test]
    fn the_header_charge_is_the_charge_of_spectra_without_their_own() {
        let two = "BEGIN IONS\nPEPMASS=500.5\n100 1\nEND IONS\n\
                   BEGIN IONS\nPEPMASS=500.5\nCHARGE=3+\n100 1\nEND IONS\n\
                   BEGIN IONS\nPEPMASS=500.5\nCHARGE=2+ and 3+\n100 1\nEND IONS\n";
        let charges = |header: &str| -> Vec<Option<i32>> {
            read_all(&format!("{header}\n{two}"))
                .iter()
                .map(|s| s.precursor_charge)
                .collect()
        };
        assert_eq!(charges("CHARGE=2+"), [Some(2), Some(3), None]);
        assert_eq!(charges("CHARGE=2+ and 3+"), [None, Some(3), None]);
    }

    #[test]
    fn the_rest_of_an_unreadable_spectrum_is_skipped() {
        for bad in ["PEPMASS=bad", "CHARGE=x", "not a peak"] {
            let mgf = format!(
                "BEGIN IONS\n{bad}\nPEPMASS=400\nCHARGE=2+\n100 1\nEND IONS\n\
                 BEGIN IONS\nPEPMASS=500.5\n100 1\nEND IONS\n"
            );
            let read: Vec<_> = MgfReader::new(std::io::Cursor::new(mgf.as_bytes())).collect();
            assert_eq!(read.len(), 2, "{bad}: {read:?}");
            assert!(read[0].is_err(), "{bad}: {read:?}");
            let next = read[1].as_ref().unwrap();
            assert_eq!(next.precursor_mz, 500.5, "{bad}");
            assert_eq!(next.precursor_charge, None, "{bad}");
        }
    }

    #[test]
    fn a_negative_header_charge_is_an_error() {
        let mgf = "CHARGE=2-\nBEGIN IONS\nPEPMASS=500.5\n100 1\nEND IONS\n";
        let first = MgfReader::new(std::io::Cursor::new(mgf.as_bytes())).next();
        assert!(
            matches!(first, Some(Err(MgfParseError::NegativeCharge { line: 1, .. }))),
            "{first:?}"
        );
    }

    #[test]
    fn a_line_between_spectra_that_is_no_parameter_is_an_error() {
        for junk in ["junk", "=5", "100.0 2.0", "two words=5"] {
            let mgf = format!("{junk}\nBEGIN IONS\nPEPMASS=500.5\n100 1\nEND IONS\n");
            let first = MgfReader::new(std::io::Cursor::new(mgf.as_bytes())).next();
            assert!(
                matches!(first, Some(Err(MgfParseError::ExpectedBeginIons { line: 1, .. }))),
                "{junk}: {first:?}"
            );
        }
    }

    #[test]
    fn negative_charge_is_an_error_naming_the_line() {
        let mgf = "BEGIN IONS\nPEPMASS=500.5\nCHARGE=2-\n100 1\nEND IONS\n";
        let err = MgfReader::new(std::io::Cursor::new(mgf.as_bytes()))
            .next()
            .unwrap()
            .unwrap_err();
        assert!(
            matches!(err, MgfParseError::NegativeCharge { line: 3, .. }),
            "{err}"
        );
        assert!(
            err.to_string()
                .contains("negative-ion spectra are not supported"),
            "{err}"
        );
    }

    #[test]
    fn out_of_range_charge_is_unknown() {
        let s = read_all("BEGIN IONS\nPEPMASS=500.5\nCHARGE=300+\n100 1\nEND IONS\n");
        assert_eq!(s[0].precursor_charge, None);
    }

    #[test]
    fn scan_from_title_forms() {
        assert_eq!(scan_from_title("run01.1234.1234.2"), Some(1234));
        assert_eq!(
            scan_from_title("run01.1234.1234.2 File:\"run01.raw\", NativeID:\"x\""),
            Some(1234)
        );
        assert_eq!(
            scan_from_title(
                "run01.1234.1234.2 File:\"run01.raw\", NativeID:\"controllerType=0 controllerNumber=1 scan=1234\""
            ),
            Some(1234)
        );
        assert_eq!(
            scan_from_title("controllerType=0 controllerNumber=1 scan=77"),
            Some(77)
        );
        assert_eq!(scan_from_title("my.sample.v2.3"), None);
        assert_eq!(scan_from_title("spectrum 5"), None);
        assert_eq!(scan_from_title(""), None);
    }

    #[test]
    fn scan_number_precedence() {
        let mgf = "BEGIN IONS\nTITLE=a.10.10.2\nSCANS=99\nPEPMASS=500\n100 1\nEND IONS\n\
                   BEGIN IONS\nTITLE=a.20.20.2\nPEPMASS=500\n100 1\nEND IONS\n\
                   BEGIN IONS\nTITLE=no scan here\nPEPMASS=500\n100 1\nEND IONS\n";
        let scans: Vec<_> = read_all(mgf).iter().map(|s| s.scan).collect();
        assert_eq!(scans, vec![Some(99), Some(20), Some(3)]);
    }

    #[test]
    fn parse_peak_space_separator() {
        assert_eq!(parse_peak("100.0 1.5").unwrap(), Some((100.0, 1.5)));
    }

    #[test]
    fn parse_peak_tab_separator() {
        assert_eq!(parse_peak("100.0\t1.5").unwrap(), Some((100.0, 1.5)));
    }

    #[test]
    fn parse_peak_garbage_errors() {
        assert!(parse_peak("not a peak").is_err());
    }

    #[test]
    fn parse_peak_out_of_domain_is_dropped() {
        assert_eq!(parse_peak("0 100").unwrap(), None, "zero m/z");
        assert_eq!(parse_peak("-5 100").unwrap(), None, "negative m/z");
        assert_eq!(parse_peak("inf 100").unwrap(), None, "inf m/z");
        assert_eq!(parse_peak("nan 100").unwrap(), None, "nan m/z");
        assert_eq!(parse_peak("100 -1").unwrap(), None, "negative intensity");
        assert_eq!(parse_peak("100 inf").unwrap(), None, "inf intensity");
        assert_eq!(parse_peak("100 nan").unwrap(), None, "nan intensity");
        assert_eq!(parse_peak("100 0").unwrap(), Some((100.0, 0.0)));
    }
}
