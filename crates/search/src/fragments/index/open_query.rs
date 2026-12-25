//! Precomputes the per-(spectrum, charge) vote peak bins and precursor ranges used by the
//! open-search mass-slice queries, so each slice reuses them instead of repeating the peak
//! arithmetic, and runs the prepared vote against one slice index.

use smallvec::SmallVec;

use super::{
    merged_ranges, select_top_k, vote_intensity_floor, ChunkFragmentIndex, PRECURSOR_GATE_MARGIN_DA,
    VOTE_BIN_MARGIN_DA, VOTE_BUF, VOTE_PARTITION_BITS,
};
use crate::params::SearchParams;
use crate::precursor::calibration::observed_neutral_mass;
use model::mass::PROTON;
use model::spectrum::Spectrum;
use model::tolerance::Tolerance;

#[derive(Clone, Copy)]
struct VotePeak {
    mz: f64,
    intensity: f32,
    bin: u32,
    first: u32,
    last: u32,
}

pub(crate) struct OpenVoteQuery {
    ranges: SmallVec<[(f64, f64); 16]>,
    peaks: Vec<VotePeak>,
    complement: Vec<VotePeak>,
}

#[inline]
fn bin_u32(v: usize) -> u32 {
    u32::try_from(v).unwrap_or(u32::MAX)
}

fn vote_peak(mz: f64, intensity: f32, fragment_tol: Tolerance, bin_width: f64) -> VotePeak {
    let tol_da = fragment_tol.as_da(mz);
    let b = (mz / bin_width) as usize;
    let span = ((tol_da / bin_width).ceil() as usize).max(1);
    let first = (((mz - tol_da - VOTE_BIN_MARGIN_DA).max(0.0) / bin_width) as usize)
        .max(b.saturating_sub(span));
    let last =
        (((mz + tol_da + VOTE_BIN_MARGIN_DA) / bin_width) as usize).min(b + span);
    VotePeak {
        mz,
        intensity,
        bin: bin_u32(b),
        first: bin_u32(first),
        last: bin_u32(last),
    }
}

/// Precomputes the peak bin spans and precursor ranges one open-search query unit uses across
/// all mass slices. `fragment_tol` and `bin_width` are the same for every slice of the pass.
pub(crate) fn prepare_open_query(
    spec: &Spectrum,
    charge: u8,
    params: &SearchParams,
    fragment_tol: Tolerance,
    vote_peaks: usize,
    peaks_scale: f64,
) -> Option<OpenVoteQuery> {
    let shift_ppm = params.precursor_mass_shift_ppm;
    let mut exact: SmallVec<[(f64, f64); 16]> = SmallVec::new();
    crate::precursor::matching::for_each_precursor_neutral_window(
        spec,
        charge,
        params,
        shift_ppm,
        |w_lo, w_hi| {
            exact.push((
                w_lo - PRECURSOR_GATE_MARGIN_DA,
                w_hi + PRECURSOR_GATE_MARGIN_DA,
            ));
        },
    );
    if exact.is_empty() {
        return None;
    }
    let ranges = merged_ranges(&exact);
    let bin_width = fragment_tol.as_da(super::VOTE_BIN_REF_MZ).max(0.001);
    let mut intensities = Vec::new();
    let floor = vote_intensity_floor(&spec.peaks, vote_peaks, &mut intensities);
    let mut peaks = Vec::with_capacity(spec.peaks.len());
    for &(mz, intensity) in &spec.peaks {
        if intensity < floor {
            continue;
        }
        peaks.push(vote_peak(
            mz * peaks_scale,
            intensity,
            fragment_tol,
            bin_width,
        ));
    }
    let mut complement = Vec::new();
    if params.open_search.is_some() {
        let base = observed_neutral_mass(spec.precursor_mz, f64::from(charge), shift_ppm);
        for &(mz, intensity) in &spec.peaks {
            if intensity < floor {
                continue;
            }
            let q = base + 2.0 * PROTON - mz * peaks_scale;
            if q <= 0.0 {
                continue;
            }
            complement.push(vote_peak(q, intensity, fragment_tol, bin_width));
        }
    }
    Some(OpenVoteQuery {
        ranges,
        peaks,
        complement,
    })
}

impl ChunkFragmentIndex {
    pub(crate) fn query_prepared_ranked(
        &self,
        query: &OpenVoteQuery,
        fragment_tol: Tolerance,
        top_k: usize,
        min_matched: u16,
    ) -> Vec<(u32, u16, f32)> {
        let block_of = |id: u32| self.block_first_id.partition_point(|&f| f <= id) - 1;
        let spans: SmallVec<[(u32, u32, usize, usize); 16]> = query
            .ranges
            .iter()
            .filter_map(|&(lo, hi)| {
                let a = self.form_mass.partition_point(|&m| m < lo) as u32;
                let b = self.form_mass.partition_point(|&m| m <= hi) as u32;
                (a < b).then(|| (a, b, block_of(a), block_of(b - 1)))
            })
            .collect();
        let (Some(first_span), Some(last_span)) = (spans.first(), spans.last()) else {
            return Vec::new();
        };
        let (id_lo, id_hi) = (first_span.0, last_span.1);
        let n_bins = self.bin_start.len() - 1;
        let width = (id_hi - id_lo) as usize;
        let row_len = self.n_blocks + 1;
        let mut sel = VOTE_BUF.with(|cell| {
            let mut buf = cell.borrow_mut();
            let super::VoteBuffers {
                counts,
                pairs,
                grouped,
                ends,
                ..
            } = &mut *buf;
            let part_len = 1usize << VOTE_PARTITION_BITS;
            if counts.len() < part_len {
                counts.resize(part_len, (0, 0.0));
            }
            pairs.clear();
            let mut add_peak = |p: &VotePeak, clip: bool| {
                let bin = p.bin as usize;
                if clip && bin >= n_bins {
                    return;
                }
                let last = (p.last as usize).min(n_bins - 1);
                let first = p.first as usize;
                if first > last {
                    return;
                }
                let tol_da = fragment_tol.as_da(p.mz);
                for bb in first..=last {
                    let base = self.bin_start[bb] as usize;
                    let row = &self.block_off[bb * row_len..(bb + 1) * row_len];
                    for &(s_lo, s_hi, blk_lo, blk_hi) in &spans {
                        let seg = &self.entries
                            [base + row[blk_lo] as usize..base + row[blk_hi + 1] as usize];
                        for e in seg {
                            if e.0 < s_lo {
                                continue;
                            }
                            if e.0 >= s_hi {
                                break;
                            }
                            if ((e.1 as f64) - p.mz).abs() <= tol_da {
                                pairs.push((e.0 - id_lo, p.intensity));
                            }
                        }
                    }
                }
            };
            for p in &query.peaks {
                add_peak(p, false);
            }
            for p in &query.complement {
                add_peak(p, true);
            }
            let n_parts = (width >> VOTE_PARTITION_BITS) + 1;
            ends.clear();
            let src: &[(u32, f32)] = if n_parts == 1 {
                ends.push(pairs.len());
                pairs
            } else {
                ends.resize(n_parts, 0);
                for &(rel, _) in pairs.iter() {
                    ends[(rel >> VOTE_PARTITION_BITS) as usize] += 1;
                }
                let mut at = 0;
                for e in ends.iter_mut() {
                    let n = *e;
                    *e = at;
                    at += n;
                }
                grouped.clear();
                grouped.resize(pairs.len(), (0, 0.0));
                for &p in pairs.iter() {
                    let slot = &mut ends[(p.0 >> VOTE_PARTITION_BITS) as usize];
                    grouped[*slot] = p;
                    *slot += 1;
                }
                grouped
            };
            let mask = (part_len - 1) as u32;
            let mut sel = Vec::new();
            let mut lo = 0;
            for &hi in ends.iter() {
                let part = &src[lo..hi];
                lo = hi;
                for &(rel, intensity) in part {
                    let slot = &mut counts[(rel & mask) as usize];
                    slot.0 += 1;
                    slot.1 += intensity;
                }
                for &(rel, _) in part {
                    let slot = &mut counts[(rel & mask) as usize];
                    if slot.0 == 0 {
                        continue;
                    }
                    if slot.0 >= min_matched {
                        sel.push((id_lo + rel, slot.0, slot.1));
                    }
                    *slot = (0, 0.0);
                }
            }
            sel
        });
        select_top_k(&mut sel, top_k);
        sel
    }
}
