//! The scan records the Thermo shim writes for a block of scans, decoded: per scan its index,
//! MS level, time, scan window, analyser, FAIMS voltage, precursor, scan filter fields and, when
//! asked for, the trailer entries andes reads, the peaks and the reporter-region noise.

use super::filter::{Activation, Order, Reaction, ScanFilter};

/// The peaks of MS1 scans.
pub(crate) const PEAKS_MS1: i32 = 1;
/// The peaks of MS2 and higher scans.
pub(crate) const PEAKS_MSN: i32 = 2;
/// The `Master Scan Number` trailer of MS2 and higher scans.
pub(crate) const TRAILERS: i32 = 4;
/// The centroid masses and noise of MS2 and higher scans.
pub(crate) const NOISE: i32 = 8;
/// Centroid peaks for profile scans.
pub(crate) const CENTROID: i32 = 16;
/// The scan filter text, for checks only.
pub(crate) const FILTER_TEXT: i32 = 32;

/// The dissociation of a precursor, as the shim codes it: unknown 0, CID 1, HCD 2, ETD 4,
/// ETciD 5, EThcD 6, ECD 8, ECciD 9, EChcD 10, NETD 16, PTD 32, MPD 64.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Dissociation(pub u8);

impl Dissociation {
    pub(crate) const UNKNOWN: Self = Self(0);
    pub(crate) const ETHCD: Self = Self(6);
}

/// The mass analyser of a scan, as the shim codes it: unknown 0, ITMS 1, SQMS 3, TOFMS 4,
/// FTMS 5, sector 6, ASTMS 7.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Analyzer(pub u8);

/// The precursor of an MSn scan.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Precursor {
    /// The monoisotopic m/z the instrument assigned, else the isolated m/z.
    pub mz: f64,
    pub charge: i32,
    /// The isolated m/z.
    pub target: f64,
    /// The full isolation width (Th).
    pub width: f64,
    /// The centre of the isolation window relative to `target` (Th).
    pub offset: f64,
    pub dissociation: Dissociation,
    pub energy: f64,
}

impl Precursor {
    /// The isolation window as an mzML file states it: the target m/z and the lower and upper
    /// offsets from it, `width / 2` each, moved by `offset`; none without a target or a width.
    pub(crate) fn isolation_window(&self) -> Option<(f64, f64, f64)> {
        let known = |v: f64| v.is_finite() && v > 0.0;
        if !known(self.target) || !known(self.width) || !self.offset.is_finite() {
            return None;
        }
        let half = 0.5 * self.width;
        Some((self.target, half - self.offset, half + self.offset))
    }
}

/// One trailer entry, its label without the trailing colon.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Trailer {
    pub label: String,
    pub value: String,
}

/// The peak arrays of a scan, as stored: their lengths may differ.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Peaks {
    pub mz: Vec<f64>,
    pub intensity: Vec<f32>,
}

/// The centroid masses and noise of a scan; either is none when the file holds no such array.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Noise {
    pub mass: Option<Vec<f64>>,
    pub noise: Option<Vec<f32>>,
}

/// One scan read from a .raw file.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RawScan {
    /// The 0-based index: one less than the scan number.
    pub index: usize,
    pub level: u8,
    /// The scan start time in minutes.
    pub time: f64,
    pub low_mz: f64,
    pub high_mz: f64,
    pub analyzer: Analyzer,
    /// The first FAIMS compensation voltage.
    pub cv: Option<f32>,
    pub precursor: Option<Precursor>,
    pub filter: ScanFilter,
    pub filter_text: Option<String>,
    /// The trailer entries andes reads by label, in file order; none when not read.
    pub trailers: Option<Vec<Trailer>>,
    /// None when peaks were not read.
    pub peaks: Option<Peaks>,
    /// None when noise was not read.
    pub noise: Option<Noise>,
}

impl RawScan {
    /// The native id of the scan: `controllerType=0 controllerNumber=1 scan=<scan number>`.
    pub(crate) fn native_id(&self) -> String {
        format!(
            "controllerType=0 controllerNumber=1 scan={}",
            self.index + 1
        )
    }
}

/// A scan the shim could not read: its index and the reason.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Failed {
    pub index: usize,
    pub reason: String,
}

/// The number of the `count` scan indices `first`, `first + stride`, ... that are below `len`.
pub(crate) fn indices_below(first: usize, count: usize, stride: usize, len: usize) -> usize {
    if first >= len || count == 0 {
        return 0;
    }
    count.min((len - 1 - first) / stride.max(1) + 1)
}

/// A malformed buffer: the shim and this decoder disagree on the layout.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Malformed(pub &'static str);

impl std::fmt::Display for Malformed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "malformed scan buffer from the Thermo shim: {}", self.0)
    }
}

struct Cursor<'a> {
    data: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8], Malformed> {
        let end = self
            .at
            .checked_add(n)
            .filter(|&end| end <= self.data.len())
            .ok_or(Malformed("truncated"))?;
        let bytes = &self.data[self.at..end];
        self.at = end;
        Ok(bytes)
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N], Malformed> {
        let mut out = [0u8; N];
        out.copy_from_slice(self.take(N)?);
        Ok(out)
    }

    fn u8(&mut self) -> Result<u8, Malformed> {
        Ok(self.array::<1>()?[0])
    }

    fn flag(&mut self) -> Result<bool, Malformed> {
        Ok(self.u8()? != 0)
    }

    fn i32(&mut self) -> Result<i32, Malformed> {
        Ok(i32::from_le_bytes(self.array()?))
    }

    fn f32(&mut self) -> Result<f32, Malformed> {
        Ok(f32::from_le_bytes(self.array()?))
    }

    fn f64(&mut self) -> Result<f64, Malformed> {
        Ok(f64::from_le_bytes(self.array()?))
    }

    /// A count of items of `width` bytes each that the rest of the buffer can hold.
    fn count(&mut self, width: usize) -> Result<usize, Malformed> {
        let n = usize::try_from(self.i32()?).map_err(|_| Malformed("negative length"))?;
        if n.saturating_mul(width) > self.data.len() - self.at {
            return Err(Malformed("length past the end"));
        }
        Ok(n)
    }

    /// A count as [`Cursor::count`], none for a negative marker.
    fn optional_count(&mut self, width: usize) -> Result<Option<usize>, Malformed> {
        let n = self.i32()?;
        if n < 0 {
            return Ok(None);
        }
        let n = n as usize;
        if n.saturating_mul(width) > self.data.len() - self.at {
            return Err(Malformed("length past the end"));
        }
        Ok(Some(n))
    }

    fn text(&mut self) -> Result<String, Malformed> {
        let n = self.count(1)?;
        Ok(String::from_utf8_lossy(self.take(n)?).into_owned())
    }

    fn f64s(&mut self, n: usize) -> Result<Vec<f64>, Malformed> {
        let bytes = self.take(n * 8)?;
        Ok(bytes
            .as_chunks::<8>()
            .0
            .iter()
            .map(|c| f64::from_le_bytes(*c))
            .collect())
    }

    fn f32s(&mut self, n: usize) -> Result<Vec<f32>, Malformed> {
        let bytes = self.take(n * 4)?;
        Ok(bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| f32::from_le_bytes(*c))
            .collect())
    }
}

/// The scans of one shim buffer, in the order they were asked for.
pub(crate) fn decode(data: &[u8]) -> Result<Vec<Result<RawScan, Failed>>, Malformed> {
    let mut c = Cursor { data, at: 0 };
    let n = c.count(1)?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(record(&mut c)?);
    }
    if c.at != data.len() {
        return Err(Malformed("bytes after the last scan"));
    }
    Ok(out)
}

fn record(c: &mut Cursor<'_>) -> Result<Result<RawScan, Failed>, Malformed> {
    let ok = c.flag()?;
    let index = c.i32()? as usize;
    if !ok {
        let reason = c.text()?;
        return Ok(Err(Failed { index, reason }));
    }
    let level = c.u8()?;
    let time = c.f64()?;
    let low_mz = c.f64()?;
    let high_mz = c.f64()?;
    let analyzer = Analyzer(c.u8()?);
    let cv = if c.flag()? { Some(c.f32()?) } else { None };
    let precursor = if c.flag()? {
        Some(Precursor {
            mz: c.f64()?,
            charge: c.i32()?,
            target: c.f64()?,
            width: c.f64()?,
            offset: c.f64()?,
            dissociation: Dissociation(c.u8()?),
            energy: c.f64()?,
        })
    } else {
        None
    };
    let (filter, filter_text) = scan_filter(c)?;
    let trailers = match c.optional_count(8)? {
        Some(n) => Some(
            (0..n)
                .map(|_| {
                    Ok(Trailer {
                        label: c.text()?,
                        value: c.text()?,
                    })
                })
                .collect::<Result<Vec<_>, Malformed>>()?,
        ),
        None => None,
    };
    let peaks = match c.optional_count(8)? {
        Some(n) => {
            let mz = c.f64s(n)?;
            let m = c.count(4)?;
            Some(Peaks {
                mz,
                intensity: c.f32s(m)?,
            })
        }
        None => None,
    };
    let noise = match c.i32()? {
        -2 => None,
        n => {
            let mass = match usize::try_from(n) {
                Ok(n) => Some(c.f64s(n)?),
                Err(_) => None,
            };
            let noise = match c.optional_count(4)? {
                Some(m) => Some(c.f32s(m)?),
                None => None,
            };
            Some(Noise { mass, noise })
        }
    };
    Ok(Ok(RawScan {
        index,
        level,
        time,
        low_mz,
        high_mz,
        analyzer,
        cv,
        precursor,
        filter,
        filter_text,
        trailers,
        peaks,
        noise,
    }))
}

fn scan_filter(c: &mut Cursor<'_>) -> Result<(ScanFilter, Option<String>), Malformed> {
    let order = Order(c.u8()?);
    let precision = c.i32()?;
    let n = c.count(13)?;
    let mut reactions = Vec::with_capacity(n);
    for _ in 0..n {
        reactions.push(Reaction {
            mass: c.f64()?,
            activation: Activation(c.u8()?),
            unique: c.i32()?,
        });
    }
    let text = if c.flag()? { Some(c.text()?) } else { None };
    Ok((
        ScanFilter {
            order,
            precision,
            reactions,
        },
        text,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Writes buffers in the shim's layout.
    #[derive(Default)]
    struct Writer(Vec<u8>);

    impl Writer {
        fn u8(&mut self, v: u8) -> &mut Self {
            self.0.push(v);
            self
        }
        fn i32(&mut self, v: i32) -> &mut Self {
            self.0.extend_from_slice(&v.to_le_bytes());
            self
        }
        fn f32(&mut self, v: f32) -> &mut Self {
            self.0.extend_from_slice(&v.to_le_bytes());
            self
        }
        fn f64(&mut self, v: f64) -> &mut Self {
            self.0.extend_from_slice(&v.to_le_bytes());
            self
        }
        fn text(&mut self, v: &str) -> &mut Self {
            self.i32(v.len() as i32);
            self.0.extend_from_slice(v.as_bytes());
            self
        }
    }

    fn ms1(w: &mut Writer, index: i32) {
        w.u8(1)
            .i32(index)
            .u8(1)
            .f64(1.5)
            .f64(350.0)
            .f64(1500.0)
            .u8(5);
        w.u8(1).f32(-45.0);
        w.u8(0);
        w.u8(1).i32(4).i32(0).u8(0);
        w.i32(-1);
        w.i32(2).f64(400.25).f64(500.5).i32(2).f32(1e5).f32(2e5);
        w.i32(-2);
    }

    fn ms3(w: &mut Writer, index: i32) {
        w.u8(1)
            .i32(index)
            .u8(3)
            .f64(2.25)
            .f64(100.0)
            .f64(500.0)
            .u8(1);
        w.u8(0);
        w.u8(1)
            .f64(375.5128)
            .i32(2)
            .f64(376.0144)
            .f64(2.0)
            .f64(0.25)
            .u8(1)
            .f64(35.0);
        w.u8(3).i32(4).i32(2);
        w.f64(405.5227).u8(1).i32(0);
        w.f64(375.5128).u8(1).i32(1);
        w.u8(1)
            .text("ITMS + c NSI d Full ms3 405.5227@cid25.00 375.5128@cid35.00");
        w.i32(2)
            .text("Master Scan Number")
            .text("4773")
            .text("MS3 Isolation Width")
            .text("2.00");
        w.i32(1).f64(126.1277).i32(0);
        w.i32(1).f64(126.1277).i32(-1);
    }

    #[test]
    fn a_buffer_decodes_into_its_scans() {
        let mut w = Writer::default();
        w.i32(3);
        ms1(&mut w, 0);
        ms3(&mut w, 1);
        w.u8(0).i32(7).text("scan index 7 is outside 0..2");
        let scans = decode(&w.0).expect("decodes");
        assert_eq!(scans.len(), 3);

        let a = scans[0].as_ref().expect("first scan read");
        assert_eq!((a.index, a.level, a.time), (0, 1, 1.5));
        assert_eq!(
            (a.low_mz, a.high_mz, a.analyzer),
            (350.0, 1500.0, Analyzer(5))
        );
        assert_eq!(a.cv, Some(-45.0));
        assert_eq!(a.precursor, None);
        assert_eq!(
            a.filter,
            ScanFilter {
                order: Order(1),
                precision: 4,
                reactions: Vec::new()
            }
        );
        assert_eq!((a.trailers.as_ref(), a.noise.as_ref()), (None, None));
        assert_eq!(
            a.peaks,
            Some(Peaks {
                mz: vec![400.25, 500.5],
                intensity: vec![1e5, 2e5]
            })
        );
        assert_eq!(a.native_id(), "controllerType=0 controllerNumber=1 scan=1");

        let b = scans[1].as_ref().expect("second scan read");
        assert_eq!(
            (b.index, b.level, b.analyzer, b.cv),
            (1, 3, Analyzer(1), None)
        );
        let p = b.precursor.expect("an MS3 scan has a precursor");
        assert_eq!(
            (p.mz, p.charge, p.dissociation),
            (375.5128, 2, Dissociation(1))
        );
        assert_eq!(
            (p.target, p.width, p.offset, p.energy),
            (376.0144, 2.0, 0.25, 35.0)
        );
        assert_eq!(p.isolation_window(), Some((376.0144, 0.75, 1.25)));
        assert_eq!((b.filter.order, b.filter.precision), (Order(3), 4));
        assert_eq!(
            b.filter.reactions[1],
            Reaction {
                mass: 375.5128,
                activation: Activation::CID,
                unique: 1
            }
        );
        assert_eq!(b.filter.last_reaction_mz(), Some(375.5128));
        assert!(b.filter_text.as_deref().is_some_and(|t| t.contains("ms3")));
        let trailers = b.trailers.as_ref().expect("trailers were read");
        assert_eq!(trailers[0].label, "Master Scan Number");
        assert_eq!(trailers[1].value, "2.00");
        assert_eq!(
            b.peaks,
            Some(Peaks {
                mz: vec![126.1277],
                intensity: vec![]
            })
        );
        assert_eq!(
            b.noise,
            Some(Noise {
                mass: Some(vec![126.1277]),
                noise: None
            })
        );

        assert_eq!(
            scans[2],
            Err(Failed {
                index: 7,
                reason: "scan index 7 is outside 0..2".into()
            })
        );
    }

    #[test]
    fn a_malformed_buffer_is_an_error_not_a_panic() {
        let mut w = Writer::default();
        w.i32(1);
        ms1(&mut w, 0);
        let full = w.0.clone();
        for cut in 0..full.len() {
            assert!(decode(&full[..cut]).is_err(), "cut at {cut}");
        }
        let mut extra = full.clone();
        extra.push(0);
        assert_eq!(decode(&extra), Err(Malformed("bytes after the last scan")));
        let mut huge = Writer::default();
        huge.i32(i32::MAX);
        assert!(decode(&huge.0).is_err());
        assert_eq!(decode(&Writer::default().i32(0).0.clone()), Ok(Vec::new()));
    }

    #[test]
    fn only_indices_inside_the_file_are_asked_for() {
        assert_eq!(indices_below(0, 256, 1, 1000), 256);
        assert_eq!(indices_below(900, 256, 1, 1000), 100);
        assert_eq!(indices_below(999, 256, 1, 1000), 1);
        assert_eq!(indices_below(1000, 256, 1, 1000), 0);
        assert_eq!(indices_below(5000, 1, 1, 1000), 0);
        assert_eq!(indices_below(0, 256, 10, 1000), 100);
        assert_eq!(indices_below(5, 256, 10, 1000), 100);
        assert_eq!(indices_below(0, 0, 1, 1000), 0);
        assert_eq!(indices_below(0, 4, 0, 2), 2);
        assert_eq!(indices_below(0, 1, 1, 0), 0);
    }
}
