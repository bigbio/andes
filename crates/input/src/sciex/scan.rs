//! Decoding and centroiding of `.wiff.scan` binary spectrum blocks.
//!
//! `.wiff.scan` begins with a 48-byte file header followed by contiguous blocks indexed by
//! `IdxRecord::scan_offset`. Each non-empty block begins with a little-endian `u32` base tick
//! `init_u32` followed by an opcode byte stream ending at `ff ff ff ff`:
//! - `0x00..=0x7f`: intensity token (`<= 0x7b` literal; `0x7c`, `0x7d`, `0x7e`, `0x7f` precede
//!   a 1-, 2-, 4- or 8-byte LE value).
//!   Each intensity token emits `(init_u32 + 4 * cur_t, intensity)` when non-zero and advances
//!   `cur_t += 1`; decoding stops where a tick would pass `u32::MAX`.
//! - `0x80..=0xff`: time-bin gap token (`<= 0xfb` = `b & 0x7f`; `0xfc..=0xff` precede a value of
//!   the same widths) adding `dt` to `cur_t`.

use std::io::{Read, Seek, SeekFrom};

use byteorder::{ByteOrder, LittleEndian};

use crate::sciex::wiff::TofCalParams;

/// Size in bytes of the `.wiff.scan` file header; block offsets in `Idx` count from its end.
/// Format layout. Public because the reader's integration tests build `.wiff.scan` files.
pub const SCAN_FILE_HEADER_BYTES: u64 = 48;
/// Raw TOF ticks per decoder time step (`cur_t` += 1): a sample sits at
/// `init_tick + TICKS_PER_STEP * cur_t`. Format layout; the calibration's mass width per bin
/// (`TofCalParams::dm_per_step`) assumes the same 4 ticks.
const TICKS_PER_STEP: u32 = 4;
/// Largest tick distance between consecutive samples of one cluster (5 steps, i.e. up to 4
/// empty bins bridged). Measured against the SCIEX-converted centroided mzML of PXD030304 run
/// 007L9: gaps of up to 4 empty bins bridge, 5 or more never do, at any m/z.
const CLUSTER_GAP_TICKS: u32 = 20;
/// Fewest samples a cluster or a split peak needs to give a centroid. A single sample has zero
/// trapezoid area; the SCIEX-converted mzML of PXD030304 run 007L9 has no single-sample peaks.
const MIN_CLUSTER_POINTS: usize = 2;
/// Fraction of a peak's smoothed apex (unitless) above which samples enter its intensity-weighted
/// centroid m/z. Chosen when the decoder was written, not fitted on data; the SCIEX centroid
/// formula is not known.
const APEX_CENTROID_FRACTION: f64 = 0.3;
/// Largest valley between two smoothed apexes, as a fraction (unitless) of the smaller apex, at
/// which the two are split into separate peaks; a shallower dip merges them. Chosen when the
/// decoder was written to limit MS1 over-splitting of noisy dense profiles, not fitted on data.
const MAX_VALLEY_RATIO: f64 = 0.55;
/// Largest span, in decoder time steps (`TICKS_PER_STEP` ticks each), of the samples centroided
/// on one smoothing grid. Bounds the per-cluster grid allocation; a longer cluster is split into
/// pieces within this span (see `grid_pieces`), so no signal is dropped.
const MAX_CLUSTER_STEPS: usize = 16_384;

/// One decoded non-zero TOF bin sample `(x_tick, raw_count)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RawTofPoint {
    pub tick: u32,
    pub count: u32,
}

/// Decode a single `.wiff.scan` block slice starting at `48 + scan_offset`.
///
/// Ticks are strictly increasing by construction: decoding stops at the first token whose time
/// step or tick would leave the `u32` tick range, so no later sample is emitted from a wrapped
/// position.
pub fn decode_scan_block(block: &[u8]) -> Vec<RawTofPoint> {
    if block.len() < 4 {
        return Vec::new();
    }
    let init_tick = u64::from(LittleEndian::read_u32(&block[0..4]));
    let mut cur_t: u64 = 0;
    let mut i = 4usize;
    let mut points = Vec::new();

    while i < block.len() {
        let b = block[i];
        if b == 0xff
            && i + 3 < block.len()
            && block[i + 1] == 0xff
            && block[i + 2] == 0xff
            && block[i + 3] == 0xff
        {
            break;
        }
        if b < 0x80 {
            let (count, step) = if b <= 0x7b {
                (u32::from(b), 1)
            } else {
                match read_wide_value(block, i, b) {
                    Some(v) => v,
                    None => break,
                }
            };
            let Some(tick) = tick_at(init_tick, cur_t) else {
                break;
            };
            if count > 0 {
                points.push(RawTofPoint { tick, count });
            }
            cur_t += 1;
            i += step;
        } else {
            let (dt, step) = if b <= 0xfb {
                (u32::from(b & 0x7f), 1)
            } else {
                match read_wide_value(block, i, b) {
                    Some(v) => v,
                    None => break,
                }
            };
            match cur_t.checked_add(u64::from(dt)) {
                Some(next) if tick_at(init_tick, next).is_some() => cur_t = next,
                _ => break,
            }
            i += step;
        }
    }
    points
}

/// The tick of time step `cur_t` after `init_tick`, or `None` when it lies beyond `u32::MAX`
/// (or the arithmetic overflows `u64`).
fn tick_at(init_tick: u64, cur_t: u64) -> Option<u32> {
    cur_t
        .checked_mul(u64::from(TICKS_PER_STEP))
        .and_then(|d| d.checked_add(init_tick))
        .and_then(|t| u32::try_from(t).ok())
}

/// Reads the little-endian value that follows a wide token at `block[i]`.
///
/// The low two bits of the token select the value width: `0x7c`/`0xfc` 1 byte, `0x7d`/`0xfd`
/// 2 bytes, `0x7e`/`0xfe` 4 bytes, `0x7f`/`0xff` 8 bytes. Returns `(value, bytes consumed
/// including the token)`, with values above `u32::MAX` saturated, or `None` when the block ends
/// inside the value.
fn read_wide_value(block: &[u8], i: usize, token: u8) -> Option<(u32, usize)> {
    let width = 1usize << (token & 0x03);
    let bytes = block.get(i + 1..i + 1 + width)?;
    let value = bytes
        .iter()
        .rev()
        .fold(0u64, |acc, &byte| (acc << 8) | u64::from(byte));
    Some((u32::try_from(value).unwrap_or(u32::MAX), 1 + width))
}

/// Convert raw TOF profile points to calibrated `(m/z, area_intensity)` centroids.
pub fn centroid_tof_points(points: &[RawTofPoint], cal: TofCalParams) -> Vec<(f64, f32)> {
    if points.len() < MIN_CLUSTER_POINTS {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut start = 0usize;
    while start < points.len() {
        let mut end = start + 1;
        while end < points.len()
            && points[end]
                .tick
                .checked_sub(points[end - 1].tick)
                .is_some_and(|d| d <= CLUSTER_GAP_TICKS)
        {
            end += 1;
        }
        for piece in grid_pieces(&points[start..end]) {
            if piece.len() >= MIN_CLUSTER_POINTS {
                centroid_cluster(piece, cal, &mut out);
            }
        }
        start = end;
    }
    out.retain(|&(mz, inten)| mz.is_finite() && mz > 0.0 && inten.is_finite() && inten > 0.0);
    if out.windows(2).any(|w| w[0].0 > w[1].0) {
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    out
}

/// Number of grid steps from tick `x0` through tick `x1` (both included); `x1 >= x0` within a
/// cluster.
fn span_steps(x0: u32, x1: u32) -> usize {
    (x1.saturating_sub(x0) / TICKS_PER_STEP) as usize + 1
}

/// Splits a cluster into consecutive pieces whose span is at most `MAX_CLUSTER_STEPS`.
///
/// A cluster within the limit is one piece. Otherwise each piece ends at the lowest-count sample
/// (the latest one on ties) in the second half of the longest prefix that fits, so the cut falls
/// in a valley next to the limit rather than through a peak where possible.
fn grid_pieces(cluster: &[RawTofPoint]) -> impl Iterator<Item = &[RawTofPoint]> {
    let mut rest = cluster;
    std::iter::from_fn(move || {
        let first = rest.first()?.tick;
        let fits = rest
            .iter()
            .position(|p| span_steps(first, p.tick) > MAX_CLUSTER_STEPS)
            .unwrap_or(rest.len());
        let cut = if fits == rest.len() {
            fits
        } else {
            let lo = fits / 2;
            rest[lo..fits]
                .iter()
                .enumerate()
                .rev()
                .min_by_key(|(_, p)| p.count)
                .map_or(fits, |(k, _)| lo + k + 1)
        };
        let (piece, tail) = rest.split_at(cut);
        rest = tail;
        Some(piece)
    })
}

fn count_points_in_span(cluster: &[RawTofPoint], x0: u32, l: usize, r: usize) -> usize {
    cluster
        .iter()
        .filter(|p| {
            let g = ((p.tick - x0) / TICKS_PER_STEP) as usize + 1;
            g >= l && g <= r
        })
        .count()
}

fn centroid_cluster(cluster: &[RawTofPoint], cal: TofCalParams, out: &mut Vec<(f64, f32)>) {
    let step_f = f64::from(TICKS_PER_STEP);
    if cluster.len() == 2 {
        let y0 = f64::from(cluster[0].count);
        let y1 = f64::from(cluster[1].count);
        let sum_y = y0 + y1;
        if sum_y > 0.0 {
            let dt_steps = f64::from(cluster[1].tick.saturating_sub(cluster[0].tick)) / step_f;
            let area_raw = 0.5 * sum_y * dt_steps;
            let x_c = (f64::from(cluster[0].tick) * y0 + f64::from(cluster[1].tick) * y1) / sum_y;
            let mz = cal.mz(x_c);
            let inten = (area_raw * cal.dm_per_step(mz)) as f32;
            out.push((mz, inten));
        }
        return;
    }

    let x0 = cluster[0].tick;
    let x1 = cluster[cluster.len() - 1].tick;
    let inner_len = span_steps(x0, x1);
    if inner_len > MAX_CLUSTER_STEPS {
        return;
    }
    let grid_len = inner_len + 2;
    let mut ys = vec![0.0f64; grid_len];
    for p in cluster {
        let idx = ((p.tick - x0) / TICKS_PER_STEP) as usize + 1;
        if let Some(slot) = ys.get_mut(idx) {
            *slot += f64::from(p.count);
        }
    }

    let mut smoothed = ys.clone();
    for j in 1..grid_len - 1 {
        smoothed[j] = 0.25 * ys[j - 1] + 0.5 * ys[j] + 0.25 * ys[j + 1];
    }

    let mut spans: Vec<(usize, usize, usize)> = Vec::new();
    let mut i = 1usize;
    while i < grid_len - 1 {
        if smoothed[i] > 0.0 && smoothed[i] >= smoothed[i - 1] && smoothed[i] > smoothed[i + 1] {
            let prev_end = spans.last().map_or(0, |s| s.2 + 1);
            let mut l = i;
            while l > prev_end && smoothed[l - 1] <= smoothed[l] && smoothed[l - 1] > 0.0 {
                l -= 1;
            }
            let mut r = i;
            while r + 1 < grid_len && smoothed[r + 1] <= smoothed[r] && smoothed[r + 1] > 0.0 {
                r += 1;
            }
            let n_pts = count_points_in_span(cluster, x0, l, r);
            if let Some(last) = spans.last_mut() {
                let valley = smoothed[last.2..=l]
                    .iter()
                    .copied()
                    .fold(f64::INFINITY, f64::min);
                let smaller_apex = smoothed[last.1].min(smoothed[i]);
                let prev_pts = count_points_in_span(cluster, x0, last.0, last.2);
                if valley > MAX_VALLEY_RATIO * smaller_apex
                    || n_pts < MIN_CLUSTER_POINTS
                    || prev_pts < MIN_CLUSTER_POINTS
                {
                    if smoothed[i] > smoothed[last.1] {
                        last.1 = i;
                    }
                    last.2 = r;
                    i = r + 1;
                    continue;
                }
            }
            spans.push((l, i, r));
            i = r + 1;
        } else {
            i += 1;
        }
    }

    for (l, apex, r) in spans {
        let thresh = APEX_CENTROID_FRACTION * smoothed[apex];
        let mut num = 0.0f64;
        let mut den = 0.0f64;
        let mut span_pts: Vec<(u32, f64)> = Vec::new();
        for p in cluster {
            let g = ((p.tick - x0) / TICKS_PER_STEP) as usize + 1;
            if g >= l && g <= r {
                let raw = f64::from(p.count);
                if raw > 0.0 {
                    span_pts.push((p.tick, raw));
                    if smoothed[g] >= thresh {
                        num += f64::from(p.tick) * raw;
                        den += raw;
                    }
                }
            }
        }
        if den == 0.0 {
            for &(tick, raw) in &span_pts {
                num += f64::from(tick) * raw;
                den += raw;
            }
        }
        let area_raw = if span_pts.len() >= 2 {
            span_pts
                .windows(2)
                .map(|w| {
                    let dt_steps = f64::from(w[1].0.saturating_sub(w[0].0)) / step_f;
                    0.5 * (w[0].1 + w[1].1) * dt_steps
                })
                .sum::<f64>()
        } else {
            span_pts.first().map_or(0.0, |p| p.1)
        };
        if den > 0.0 && area_raw > 0.0 {
            let mz = cal.mz(num / den);
            let inten = (area_raw * cal.dm_per_step(mz)) as f32;
            out.push((mz, inten));
        }
    }
}

/// Read raw bytes of one `.wiff.scan` block and return calibrated centroid peaks.
pub(crate) fn read_and_centroid_block<R: Read + Seek>(
    reader: &mut R,
    scan_offset: u64,
    scan_size: u64,
    scan_file_len: u64,
    cal: TofCalParams,
    scratch: &mut Vec<u8>,
) -> std::io::Result<Vec<(f64, f32)>> {
    let start = SCAN_FILE_HEADER_BYTES.saturating_add(scan_offset);
    if scan_size == 0 || start >= scan_file_len {
        return Ok(Vec::new());
    }
    let len = scan_size.min(scan_file_len - start) as usize;
    scratch.resize(len, 0);
    reader.seek(SeekFrom::Start(start))?;
    reader.read_exact(scratch)?;
    let pts = decode_scan_block(scratch);
    Ok(centroid_tof_points(&pts, cal))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_symmetric_intensity_and_gap_opcodes() {
        let mut blk = Vec::new();
        blk.extend_from_slice(&1_073_272u32.to_le_bytes());
        blk.extend_from_slice(&[0x00]);
        blk.extend_from_slice(&[0x7d, 0x3a, 0x06]);
        blk.extend_from_slice(&[0xfd, 0x0d, 0x09]);
        blk.extend_from_slice(&[0x7d, 0x8e, 0x0f]);
        blk.extend_from_slice(&[0x82]);
        blk.extend_from_slice(&[0x7c, 0xc8]);
        blk.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);

        let pts = decode_scan_block(&blk);
        assert_eq!(pts.len(), 3);
        assert_eq!(
            pts[0],
            RawTofPoint {
                tick: 1_073_272 + 4,
                count: 0x063a
            }
        );
        assert_eq!(
            pts[1],
            RawTofPoint {
                tick: 1_073_272 + 4 * (1 + 2317 + 1),
                count: 3982
            }
        );
        assert_eq!(
            pts[2],
            RawTofPoint {
                tick: 1_073_272 + 4 * (1 + 1 + 2317 + 1 + 2),
                count: 200
            }
        );
    }

    #[test]
    fn four_byte_intensity_token_does_not_shift_later_bins() {
        let mut blk = Vec::new();
        blk.extend_from_slice(&1_000_000u32.to_le_bytes());
        blk.extend_from_slice(&[0x7e, 0xa0, 0x86, 0x01, 0x00]);
        blk.extend_from_slice(&[0x7d, 0x10, 0x27]);
        blk.extend_from_slice(&[0x85]);
        blk.extend_from_slice(&[0xfe, 0x03, 0x00, 0x00, 0x00]);
        blk.extend_from_slice(&[0x05]);
        blk.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);

        let pts = decode_scan_block(&blk);
        assert_eq!(
            pts,
            vec![
                RawTofPoint {
                    tick: 1_000_000,
                    count: 100_000
                },
                RawTofPoint {
                    tick: 1_000_000 + 4,
                    count: 10_000
                },
                RawTofPoint {
                    tick: 1_000_000 + 4 * (2 + 5 + 3),
                    count: 5
                },
            ]
        );
    }

    #[test]
    fn truncated_wide_token_stops_decoding() {
        let mut blk = Vec::new();
        blk.extend_from_slice(&1_000_000u32.to_le_bytes());
        blk.extend_from_slice(&[0x07, 0x7e, 0x01, 0x02]);
        let pts = decode_scan_block(&blk);
        assert_eq!(
            pts,
            vec![RawTofPoint {
                tick: 1_000_000,
                count: 7
            }]
        );
    }

    #[test]
    fn a_block_whose_ticks_reach_the_u32_limit_stops_decoding_and_centroids() {
        let mut blk = Vec::new();
        blk.extend_from_slice(&0xFFFF_FFF0u32.to_le_bytes());
        blk.extend_from_slice(&[0x10, 0x20, 0x30, 0x20, 0x10, 0x05]);
        blk.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);
        let pts = decode_scan_block(&blk);
        let ticks: Vec<u32> = pts.iter().map(|p| p.tick).collect();
        assert_eq!(ticks, vec![0xFFFF_FFF0, 0xFFFF_FFF4, 0xFFFF_FFF8, 0xFFFF_FFFC]);
        assert!(ticks.windows(2).all(|w| w[0] < w[1]));
        let cal = TofCalParams {
            a: 0.0007018860047,
            b: -14.661869181,
            dt_bin: 0.025,
        };
        let centroids = centroid_tof_points(&pts, cal);
        assert!(centroids.iter().all(|&(mz, i)| mz.is_finite() && i > 0.0));
    }

    #[test]
    fn a_wide_gap_beyond_the_tick_range_stops_decoding() {
        let mut blk = Vec::new();
        blk.extend_from_slice(&1_000_000u32.to_le_bytes());
        blk.extend_from_slice(&[0x07, 0x08]);
        blk.extend_from_slice(&[0xff, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00]);
        blk.extend_from_slice(&[0x09]);
        blk.extend_from_slice(&[0xff, 0xff, 0xff, 0xff]);
        let pts = decode_scan_block(&blk);
        assert_eq!(pts.len(), 2);
        assert_eq!(pts[1].tick, 1_000_004);
    }

    #[test]
    fn a_falling_tick_starts_a_new_cluster() {
        let cal = TofCalParams {
            a: 0.0007018860047,
            b: -14.661869181,
            dt_bin: 0.025,
        };
        let pts: Vec<RawTofPoint> = [1_201_764, 1_201_768, 1_201_772, 1_201_760, 1_201_764]
            .iter()
            .map(|&tick| RawTofPoint { tick, count: 1000 })
            .collect();
        let centroids = centroid_tof_points(&pts, cal);
        assert_eq!(centroids.len(), 2);
    }

    #[test]
    fn a_cluster_longer_than_the_grid_limit_is_split_and_every_peak_centroided() {
        let cal = TofCalParams {
            a: 0.0007018860047,
            b: -14.661869181,
            dt_bin: 0.025,
        };
        const N_STEPS: u32 = 20_000;
        const PEAK_EVERY_STEPS: u32 = 50;
        const SHAPE: [u32; 7] = [10, 100, 400, 1000, 400, 100, 10];
        let x0 = 1_000_000u32;
        let pts: Vec<RawTofPoint> = (0..N_STEPS)
            .map(|s| {
                let offset = (s % PEAK_EVERY_STEPS) as i64 - i64::from(PEAK_EVERY_STEPS / 2);
                let count = usize::try_from(offset + 3)
                    .ok()
                    .and_then(|k| SHAPE.get(k))
                    .copied()
                    .unwrap_or(1);
                RawTofPoint {
                    tick: x0 + TICKS_PER_STEP * s,
                    count,
                }
            })
            .collect();
        assert!(span_steps(pts[0].tick, pts[pts.len() - 1].tick) > MAX_CLUSTER_STEPS);
        let centroids = centroid_tof_points(&pts, cal);
        let centres: Vec<f64> = (0..N_STEPS / PEAK_EVERY_STEPS)
            .map(|k| {
                let step = k * PEAK_EVERY_STEPS + PEAK_EVERY_STEPS / 2;
                cal.mz(f64::from(x0 + TICKS_PER_STEP * step))
            })
            .collect();
        assert_eq!(centroids.len(), centres.len());
        for (&(mz, _), &want) in centroids.iter().zip(&centres) {
            assert!((mz - want).abs() < 1e-6, "centroid {mz} for peak at {want}");
        }
    }

    #[test]
    fn single_noise_points_are_filtered_and_peaks_centroided() {
        let cal = TofCalParams {
            a: 0.0007018860047,
            b: -14.661869181,
            dt_bin: 0.025,
        };
        let pts = vec![
            RawTofPoint {
                tick: 1_070_000,
                count: 15,
            },
            RawTofPoint {
                tick: 1_201_764,
                count: 1000,
            },
            RawTofPoint {
                tick: 1_201_768,
                count: 3000,
            },
            RawTofPoint {
                tick: 1_201_772,
                count: 4300,
            },
            RawTofPoint {
                tick: 1_201_776,
                count: 3000,
            },
            RawTofPoint {
                tick: 1_201_780,
                count: 1000,
            },
        ];
        let centroids = centroid_tof_points(&pts, cal);
        assert_eq!(centroids.len(), 1);
        assert!((centroids[0].0 - 445.1238).abs() < 0.01);
        assert!(centroids[0].1 > 10.0);
    }
}
