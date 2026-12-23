//! Row identity of the QPX views (specification 1.4, Row Identity): the id of a row is the
//! BLAKE2b hash, with an 8-byte digest, of the canonical JSON array of the row's identity
//! composite values as persisted, read as a big-endian signed 64-bit integer.
//!
//! The canonical JSON is the one Python's `json` module writes with compact separators and
//! `ensure_ascii`: strings escaped with `\uXXXX` for every character outside printable ASCII,
//! `null` for a missing value, integers in decimal and floats as Python's `repr` of the 64-bit
//! value (shortest round-trip digits, exponent form below 1e-4 and from 1e16). A set-valued
//! field (`pg_accessions`, `grouped_runs`) drops duplicate elements and sorts them by their
//! JSON encoding.

/// Version of the bytes and hash above, written to the footer as `identity_hash_version`.
pub const IDENTITY_HASH_VERSION: &str = "1";

/// Footer `identity_source` of a file whose writer derived every id from its composite.
pub const IDENTITY_DERIVED: &str = "derived";

const IV: [u64; 8] = [
    0x6a09_e667_f3bc_c908,
    0xbb67_ae85_84ca_a73b,
    0x3c6e_f372_fe94_f82b,
    0xa54f_f53a_5f1d_36f1,
    0x510e_527f_ade6_82d1,
    0x9b05_688c_2b3e_6c1f,
    0x1f83_d9ab_fb41_bd6b,
    0x5be0_cd19_137e_2179,
];

const SIGMA: [[usize; 16]; 12] = [
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
    [11, 8, 12, 0, 5, 2, 15, 13, 10, 14, 3, 6, 7, 1, 9, 4],
    [7, 9, 3, 1, 13, 12, 11, 14, 2, 6, 5, 10, 4, 0, 15, 8],
    [9, 0, 5, 7, 2, 4, 10, 15, 14, 1, 11, 12, 6, 8, 3, 13],
    [2, 12, 6, 10, 0, 11, 8, 3, 4, 13, 7, 5, 15, 14, 1, 9],
    [12, 5, 1, 15, 14, 13, 4, 10, 0, 7, 6, 3, 9, 2, 8, 11],
    [13, 11, 7, 14, 12, 1, 3, 9, 5, 0, 15, 4, 8, 6, 2, 10],
    [6, 15, 14, 9, 11, 3, 0, 8, 12, 2, 13, 7, 1, 4, 10, 5],
    [10, 2, 8, 4, 7, 6, 1, 5, 15, 11, 9, 14, 3, 12, 13, 0],
    [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    [14, 10, 4, 8, 9, 15, 13, 6, 1, 12, 0, 2, 11, 7, 5, 3],
];

const BLOCK: usize = 128;

/// Digest size in bytes; it is a parameter of the hash, so the result is not a truncated
/// 64-byte digest.
const DIGEST: u64 = 8;

/// The BLAKE2b mixing function G on four words of the working vector.
fn mix(v: &mut [u64; 16], [a, b, c, d]: [usize; 4], x: u64, y: u64) {
    v[a] = v[a].wrapping_add(v[b]).wrapping_add(x);
    v[d] = (v[d] ^ v[a]).rotate_right(32);
    v[c] = v[c].wrapping_add(v[d]);
    v[b] = (v[b] ^ v[c]).rotate_right(24);
    v[a] = v[a].wrapping_add(v[b]).wrapping_add(y);
    v[d] = (v[d] ^ v[a]).rotate_right(16);
    v[c] = v[c].wrapping_add(v[d]);
    v[b] = (v[b] ^ v[c]).rotate_right(63);
}

/// The BLAKE2b compression of one block into the state `h`; `counted` is the number of input
/// bytes up to and including this block, `last` marks the final block.
fn compress(h: &mut [u64; 8], block: &[u8; BLOCK], counted: u128, last: bool) {
    let mut m = [0u64; 16];
    for (i, word) in m.iter_mut().enumerate() {
        let mut bytes = [0u8; 8];
        bytes.copy_from_slice(&block[i * 8..i * 8 + 8]);
        *word = u64::from_le_bytes(bytes);
    }
    let mut v = [0u64; 16];
    v[..8].copy_from_slice(h);
    v[8..].copy_from_slice(&IV);
    v[12] ^= counted as u64;
    v[13] ^= (counted >> 64) as u64;
    if last {
        v[14] = !v[14];
    }
    for s in &SIGMA {
        mix(&mut v, [0, 4, 8, 12], m[s[0]], m[s[1]]);
        mix(&mut v, [1, 5, 9, 13], m[s[2]], m[s[3]]);
        mix(&mut v, [2, 6, 10, 14], m[s[4]], m[s[5]]);
        mix(&mut v, [3, 7, 11, 15], m[s[6]], m[s[7]]);
        mix(&mut v, [0, 5, 10, 15], m[s[8]], m[s[9]]);
        mix(&mut v, [1, 6, 11, 12], m[s[10]], m[s[11]]);
        mix(&mut v, [2, 7, 8, 13], m[s[12]], m[s[13]]);
        mix(&mut v, [3, 4, 9, 14], m[s[14]], m[s[15]]);
    }
    for (i, word) in h.iter_mut().enumerate() {
        *word ^= v[i] ^ v[i + 8];
    }
}

/// BLAKE2b (RFC 7693) of `data` with an 8-byte digest and no key.
pub fn blake2b_8(data: &[u8]) -> [u8; 8] {
    let mut h = IV;
    h[0] ^= 0x0101_0000 ^ DIGEST;
    let mut offset = 0usize;
    while data.len() - offset > BLOCK {
        let mut block = [0u8; BLOCK];
        block.copy_from_slice(&data[offset..offset + BLOCK]);
        offset += BLOCK;
        compress(&mut h, &block, offset as u128, false);
    }
    let mut block = [0u8; BLOCK];
    block[..data.len() - offset].copy_from_slice(&data[offset..]);
    compress(&mut h, &block, data.len() as u128, true);
    h[0].to_le_bytes()
}

/// The id of a row from the canonical JSON bytes of its composite.
pub fn derive_id(canonical: &[u8]) -> i64 {
    i64::from_be_bytes(blake2b_8(canonical))
}

/// Appends `s` as a JSON string, escaped as Python's `json` does with `ensure_ascii`.
fn push_string(out: &mut String, s: &str) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{8}' => out.push_str("\\b"),
            '\u{c}' => out.push_str("\\f"),
            ' '..='~' => out.push(c),
            _ => {
                let mut units = [0u16; 2];
                for unit in c.encode_utf16(&mut units).iter() {
                    out.push_str(&format!("\\u{unit:04x}"));
                }
            }
        }
    }
    out.push('"');
}

/// Appends `v` as Python's `repr` of a float writes it, which is what its `json` module writes:
/// the shortest digits that read back to `v` (of two such forms, the closer one, and on a tie
/// the even one, which is what formatting `v` exactly to that many digits gives), in exponent form when the decimal point falls
/// more than four places before the first digit or more than sixteen after it, and with a
/// trailing `.0` when the value is integral. NaN and infinities are written as `json` does.
fn push_float(out: &mut String, v: f64) {
    if v.is_nan() {
        out.push_str("NaN");
        return;
    }
    if v.is_infinite() {
        out.push_str(if v > 0.0 { "Infinity" } else { "-Infinity" });
        return;
    }
    let shortest = format!("{v:e}");
    let significant = shortest
        .split('e')
        .next()
        .unwrap_or("")
        .chars()
        .filter(char::is_ascii_digit)
        .count()
        .max(1);
    let scientific = format!("{v:.prec$e}", prec = significant - 1);
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((scientific.as_str(), "0"));
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let (sign, mantissa) = match mantissa.strip_prefix('-') {
        Some(m) => ("-", m),
        None => ("", mantissa),
    };
    let digits: String = mantissa.chars().filter(|&c| c != '.').collect();
    let point = exponent + 1;
    out.push_str(sign);
    if point <= -4 || point > 16 {
        out.push_str(&digits[..1]);
        if digits.len() > 1 {
            out.push('.');
            out.push_str(&digits[1..]);
        }
        let exponent_sign = if exponent < 0 { '-' } else { '+' };
        out.push_str(&format!("e{exponent_sign}{:02}", exponent.unsigned_abs()));
    } else if point <= 0 {
        out.push_str("0.");
        for _ in 0..-point {
            out.push('0');
        }
        out.push_str(&digits);
    } else if point as usize >= digits.len() {
        out.push_str(&digits);
        for _ in digits.len()..point as usize {
            out.push('0');
        }
        out.push_str(".0");
    } else {
        let p = point as usize;
        out.push_str(&digits[..p]);
        out.push('.');
        out.push_str(&digits[p..]);
    }
}

/// The canonical JSON array of one row's identity composite, built value by value in
/// composite order, and the id it hashes to.
#[derive(Debug, Clone)]
pub struct Composite {
    json: String,
}

impl Default for Composite {
    fn default() -> Self {
        Self::new()
    }
}

impl Composite {
    pub fn new() -> Self {
        Self {
            json: String::from("["),
        }
    }

    /// The JSON text with a separator appended when a value precedes the next one.
    fn separated(&mut self) -> &mut String {
        if self.json.len() > 1 {
            self.json.push(',');
        }
        &mut self.json
    }

    pub fn string(&mut self, s: &str) -> &mut Self {
        push_string(self.separated(), s);
        self
    }

    pub fn opt_string(&mut self, s: Option<&str>) -> &mut Self {
        match s {
            Some(s) => self.string(s),
            None => self.null(),
        }
    }

    /// An integer-typed column value (any width).
    pub fn int(&mut self, v: i64) -> &mut Self {
        self.separated().push_str(&v.to_string());
        self
    }

    /// A float-typed column value as read back from the file: a `float32` value is widened to
    /// 64 bits first (`f64::from`), so 1234.56 hashes as 1234.56005859375.
    pub fn float(&mut self, v: f64) -> &mut Self {
        push_float(self.separated(), v);
        self
    }

    pub fn opt_float(&mut self, v: Option<f64>) -> &mut Self {
        match v {
            Some(v) => self.float(v),
            None => self.null(),
        }
    }

    pub fn null(&mut self) -> &mut Self {
        self.separated().push_str("null");
        self
    }

    /// An ordered integer list (such as `scan`), kept in its order.
    pub fn int_list(&mut self, values: &[i32]) -> &mut Self {
        let out = self.separated();
        out.push('[');
        for (i, v) in values.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&v.to_string());
        }
        out.push(']');
        self
    }

    /// A set-valued string list (`pg_accessions`, `grouped_runs`): duplicates dropped, the
    /// elements sorted by their JSON encoding.
    pub fn string_set<'a>(&mut self, values: impl IntoIterator<Item = &'a str>) -> &mut Self {
        let mut encoded: Vec<String> = values
            .into_iter()
            .map(|s| {
                let mut e = String::new();
                push_string(&mut e, s);
                e
            })
            .collect();
        encoded.sort_unstable();
        encoded.dedup();
        let out = self.separated();
        out.push('[');
        out.push_str(&encoded.join(","));
        out.push(']');
        self
    }

    /// The canonical JSON array.
    pub fn json(&self) -> String {
        format!("{}]", self.json)
    }

    /// The row id of the composite.
    pub fn id(&self) -> i64 {
        derive_id(self.json().as_bytes())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn float_json(v: f64) -> String {
        let mut s = String::new();
        push_float(&mut s, v);
        s
    }

    #[test]
    fn a_tie_between_two_shortest_forms_rounds_to_even_as_python_repr() {
        assert_eq!(float_json(f64::from(524.3277f32)), "524.3276977539062");
        assert_eq!(float_json(f64::from(3115.346f32)), "3115.345947265625");
    }

    #[test]
    fn blake2b_with_an_8_byte_digest_matches_the_reference() {
        let hex = |b: [u8; 8]| b.iter().map(|x| format!("{x:02x}")).collect::<String>();
        assert_eq!(hex(blake2b_8(b"")), "e4a6a0577479b2b4");
        assert_eq!(hex(blake2b_8(b"abc")), "d8bb14d833d59559");
        assert_eq!(hex(blake2b_8(&[0u8; 128])), "2ca5d3f9f96a9545");
        let counting: Vec<u8> = (0..200u8).collect();
        assert_eq!(hex(blake2b_8(&counting)), "5bfa6575ac9a98bd");
    }

    #[test]
    fn the_specification_test_vectors_derive_their_ids() {
        let mut psm = Composite::new();
        psm.string("run_1").int_list(&[1234]).string("PEPTIDEK").int(2);
        assert_eq!(psm.json(), r#"["run_1",[1234],"PEPTIDEK",2]"#);
        assert_eq!(psm.id(), -5127882623363935776);

        let mut feature = Composite::new();
        feature
            .string("[UNIMOD:1]-AC[UNIMOD:4]DEK")
            .int(3)
            .string("a,b")
            .float(f64::from(1234.56f32));
        assert_eq!(
            feature.json(),
            r#"["[UNIMOD:1]-AC[UNIMOD:4]DEK",3,"a,b",1234.56005859375]"#
        );
        assert_eq!(feature.id(), 6417640111734626350);

        let mut pg = Composite::new();
        pg.string_set(["Q9Y6K9", "P04114", "Q9Y6K9"])
            .string_set(["f2", "f1"])
            .opt_string(Some("TMT126"));
        assert_eq!(pg.json(), r#"[["P04114","Q9Y6K9"],["f1","f2"],"TMT126"]"#);
        assert_eq!(pg.id(), -5459222103841755848);

        let mut unlabelled = Composite::new();
        unlabelled
            .string_set(["P04114"])
            .string_set(["r"])
            .opt_string(None);
        assert_eq!(unlabelled.json(), r#"[["P04114"],["r"],null]"#);
        assert_eq!(unlabelled.id(), -4507348376872481825);
    }

    #[test]
    fn floats_are_written_as_python_repr() {
        let cases: [(f64, &str); 20] = [
            (1.0, "1.0"),
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (1.5e-7, "1.5e-07"),
            (1e15, "1000000000000000.0"),
            (1e16, "1e+16"),
            (1e22, "1e+22"),
            (1e100, "1e+100"),
            (1.2345678901234568e16, "1.2345678901234568e+16"),
            (123456789.123, "123456789.123"),
            (-2.5, "-2.5"),
            (0.1, "0.1"),
            (5e-324, "5e-324"),
            (f64::MAX, "1.7976931348623157e+308"),
            (f64::from(1234.56f32), "1234.56005859375"),
            (f64::from(600.0f32), "600.0"),
            (f64::from(500.2512f32), "500.2511901855469"),
            (-1e-5, "-1e-05"),
        ];
        for (v, want) in cases {
            assert_eq!(float_json(v), want, "{v:?}");
        }
        assert_eq!(float_json(f64::NAN), "NaN");
        assert_eq!(float_json(f64::INFINITY), "Infinity");
        assert_eq!(float_json(f64::NEG_INFINITY), "-Infinity");
    }

    #[test]
    fn strings_are_escaped_as_python_json_with_ensure_ascii() {
        let mut c = Composite::new();
        c.string("\u{e9}\u{1F600}a\"b\\c\n\u{1}\u{7f}\t\u{8}\u{c}\r/");
        assert_eq!(
            c.json(),
            r#"["\u00e9\ud83d\ude00a\"b\\c\n\u0001\u007f\t\b\f\r/"]"#
        );
    }

    #[test]
    fn set_fields_sort_by_their_json_encoding() {
        let mut c = Composite::new();
        c.string_set(["P1 ", "P1", "P1-2", "P1"]);
        assert_eq!(c.json(), r#"[["P1 ","P1","P1-2"]]"#);
        let mut empty = Composite::new();
        empty.string_set(std::iter::empty::<&str>()).int_list(&[]);
        assert_eq!(empty.json(), "[[],[]]");
    }
}
