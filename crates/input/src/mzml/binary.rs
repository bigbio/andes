//! Decoding of one mzML `<binaryDataArray>`: base64, optional zlib, 32- or 64-bit
//! little-endian floats or integers.

use std::io::Read;

use base64::{engine::general_purpose::STANDARD, Engine as _};
use flate2::read::ZlibDecoder;

use super::MzMLParseError;

/// The declared type of an array's values, little-endian.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ElementType {
    F32,
    F64,
    I32,
    I64,
}

impl ElementType {
    fn bytes(self) -> usize {
        match self {
            ElementType::F32 | ElementType::I32 => 4,
            ElementType::F64 | ElementType::I64 => 8,
        }
    }

    /// The values of `bytes`, whose length is a multiple of the element width.
    fn values(self, bytes: &[u8]) -> Vec<f64> {
        let (four, eight) = (bytes.as_chunks::<4>().0, bytes.as_chunks::<8>().0);
        match self {
            ElementType::F32 => four.iter().map(|b| f32::from_le_bytes(*b).into()).collect(),
            ElementType::I32 => four.iter().map(|b| i32::from_le_bytes(*b).into()).collect(),
            ElementType::F64 => eight.iter().map(|b| f64::from_le_bytes(*b)).collect(),
            ElementType::I64 => eight
                .iter()
                .map(|b| i64::from_le_bytes(*b) as f64)
                .collect(),
        }
    }
}

#[derive(Debug)]
pub(super) struct BinaryArrayCtx {
    pub(super) is_mz: bool,
    pub(super) is_intensity: bool,
    pub(super) is_noise_mz: bool,
    pub(super) is_noise: bool,
    pub(super) element: ElementType,
    pub(super) zlib: bool,
    /// The number of values the file declares for the array.
    pub(super) declared_len: Option<usize>,
    pub(super) unsupported: Option<(&'static str, &'static str)>,
    pub(super) b64_text: String,
}

impl BinaryArrayCtx {
    pub(super) fn new(declared_len: Option<usize>) -> Self {
        BinaryArrayCtx {
            is_mz: false,
            is_intensity: false,
            is_noise_mz: false,
            is_noise: false,
            element: ElementType::F64,
            zlib: false,
            declared_len,
            unsupported: None,
            b64_text: String::new(),
        }
    }
}

/// The values of an array. A compressed one is inflated up to its declared length and refused
/// when it holds more, so that a small file cannot ask for a large allocation; without a declared
/// length it is read to its end.
pub(super) fn decode_binary_array(ctx: &BinaryArrayCtx) -> Result<Vec<f64>, MzMLParseError> {
    if let Some((accession, name)) = ctx.unsupported {
        return Err(MzMLParseError::UnsupportedCompression { accession, name });
    }
    let trimmed = ctx.b64_text.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }

    let raw = STANDARD.decode(trimmed)?;

    let bytes: Vec<u8> = if ctx.zlib {
        let limit = ctx
            .declared_len
            .map(|n| (n as u64).saturating_mul(ctx.element.bytes() as u64));
        let mut decoder =
            ZlibDecoder::new(&raw[..]).take(limit.map_or(u64::MAX, |l| l.saturating_add(1)));
        let mut out = Vec::with_capacity(raw.len() * 2);
        decoder
            .read_to_end(&mut out)
            .map_err(MzMLParseError::Zlib)?;
        if let (Some(declared), Some(limit)) = (ctx.declared_len, limit) {
            if out.len() as u64 > limit {
                return Err(MzMLParseError::ArrayTooLong { declared });
            }
        }
        out
    } else {
        raw
    };

    let elem_bytes = ctx.element.bytes();
    if !bytes.len().is_multiple_of(elem_bytes) {
        return Err(MzMLParseError::TruncatedBinary {
            decoded_len: bytes.len(),
            elem_bytes,
        });
    }
    Ok(ctx.element.values(&bytes))
}
