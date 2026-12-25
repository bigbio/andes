//! Open-search votes with the index on the spectra instead of the peptides. The peaks of a
//! block of spectra are sorted by m/z, and the b/y ions of one peptide form at a time are
//! looked up in them, so the memory follows the spectra and not the database. A form gets the
//! votes and the summed intensity that [`ChunkFragmentIndex::query_where`] gives it.
//!
//! [`ChunkFragmentIndex::query_where`]: super::ChunkFragmentIndex::query_where

use smallvec::SmallVec;

use super::{
    merged_ranges, vote_intensity_floor, PRECURSOR_GATE_MARGIN_DA, VOTE_BIN_REF_MZ,
};
use crate::params::SearchParams;
use crate::precursor::calibration::observed_neutral_mass;
use model::mass::PROTON;
use model::spectrum::Spectrum;
use model::tolerance::Tolerance;

/// Queries per block: their vote counts (2 bytes each) stay in the L1 data cache.
pub(crate) const BLOCK_QUERIES: usize = 1024;
/// Bytes one indexed peak takes in a [`PeakBlock`], with its share of the m/z bins: a block
/// has at most as many bins as peaks.
pub(crate) const INDEXED_PEAK_BYTES: u64 = 18;
const SCAN_LANES: usize = 64;

/// The votes of one form for each query of a block.
pub(crate) type BlockCounts = [u16; BLOCK_QUERIES];

/// One spectrum at one precursor charge.
pub(crate) struct PeakQuery<'a> {
    pub(crate) spectrum: &'a Spectrum,
    pub(crate) charge: u8,
    /// The neutral masses a form may have, sorted and disjoint.
    pub(crate) ranges: SmallVec<[(f64, f64); 16]>,
}

impl<'a> PeakQuery<'a> {
    /// The query of `spectrum` at `charge`, or `None` when no precursor window exists.
    pub(crate) fn new(spectrum: &'a Spectrum, charge: u8, params: &SearchParams) -> Option<Self> {
        let mut windows: SmallVec<[(f64, f64); 16]> = SmallVec::new();
        crate::precursor::matching::for_each_precursor_neutral_window(
            spectrum,
            charge,
            params,
            params.precursor_mass_shift_ppm,
            |lo, hi| {
                windows.push((lo - PRECURSOR_GATE_MARGIN_DA, hi + PRECURSOR_GATE_MARGIN_DA));
            },
        );
        (!windows.is_empty()).then(|| Self {
            spectrum,
            charge,
            ranges: merged_ranges(&windows),
        })
    }

    pub(crate) fn lo(&self) -> f64 {
        self.ranges.first().map_or(f64::INFINITY, |r| r.0)
    }

    pub(crate) fn hi(&self) -> f64 {
        self.ranges.last().map_or(f64::NEG_INFINITY, |r| r.1)
    }

    fn admits(&self, mass: f64) -> bool {
        self.ranges.iter().any(|&(lo, hi)| lo <= mass && mass <= hi)
    }

    fn intensity(&self, peak: u32) -> f32 {
        let peaks = &self.spectrum.peaks;
        peaks[peak as usize % peaks.len()].1
    }
}

/// The peaks and complementary peaks of at most [`BLOCK_QUERIES`] queries, sorted by m/z.
pub(crate) struct PeakBlock<'a> {
    pub(crate) queries: &'a [PeakQuery<'a>],
    /// The mass range that covers every query's ranges.
    pub(crate) lo: f64,
    pub(crate) hi: f64,
    /// The smallest and largest ion m/z each peak matches.
    ion_lo: Vec<f32>,
    ion_hi: Vec<f32>,
    query: Vec<u16>,
    /// Position in the spectrum; a complementary peak's is moved up by the peak count.
    peak: Vec<u32>,
    bins_per_da: f64,
    /// Per m/z bin, the first peak whose `ion_hi` lies in the bin or above it.
    bin_start: Vec<u32>,
}

/// The smallest and largest `f32` within `tol` of `mz`, the test every vote makes; `None` when
/// no `f32` is.
fn matched_ions(mz: f64, tol: f64) -> Option<(f32, f32)> {
    let matches = |x: f32| (f64::from(x) - mz).abs() <= tol;
    let mut lo = (mz - tol) as f32;
    while matches(lo.next_down()) {
        lo = lo.next_down();
    }
    while !matches(lo) {
        if f64::from(lo) > mz + tol {
            return None;
        }
        lo = lo.next_up();
    }
    let mut hi = (mz + tol) as f32;
    while matches(hi.next_up()) {
        hi = hi.next_up();
    }
    while !matches(hi) {
        hi = hi.next_down();
    }
    Some((lo, hi))
}

impl<'a> PeakBlock<'a> {
    pub(crate) fn new(
        queries: &'a [PeakQuery<'a>],
        params: &SearchParams,
        fragment_tol: Tolerance,
        vote_peaks: usize,
        peaks_scale: f64,
    ) -> Self {
        assert!(queries.len() <= BLOCK_QUERIES);
        let mut entries: Vec<(f32, f32, u16, u32)> = Vec::new();
        let mut intensities = Vec::new();
        for (q, query) in queries.iter().enumerate() {
            let peaks = &query.spectrum.peaks;
            let floor = vote_intensity_floor(peaks, vote_peaks, &mut intensities);
            let base = observed_neutral_mass(
                query.spectrum.precursor_mz,
                f64::from(query.charge),
                params.precursor_mass_shift_ppm,
            );
            for (i, &(mz, _)) in peaks.iter().enumerate().filter(|(_, p)| p.1 >= floor) {
                let mz = mz * peaks_scale;
                let complement = base + 2.0 * PROTON - mz;
                for (mz, at) in [(mz, i), (complement, peaks.len() + i)] {
                    if mz <= 0.0 {
                        continue;
                    }
                    if let Some((lo, hi)) = matched_ions(mz, fragment_tol.as_da(mz)) {
                        entries.push((lo, hi, q as u16, at as u32));
                    }
                }
            }
        }
        entries.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let largest = entries.iter().map(|e| e.1).fold(1.0, f32::max);
        let bins_per_da = (1.0 / fragment_tol.as_da(VOTE_BIN_REF_MZ).max(0.001))
            .min(entries.len() as f64 / f64::from(largest));
        let bin = |mz: f32| (f64::from(mz) * bins_per_da) as usize;
        let n_bins = entries.last().map_or(0, |e| bin(e.1) + 1);
        let mut bin_start = Vec::with_capacity(n_bins);
        for (i, e) in entries.iter().enumerate() {
            while bin_start.len() <= bin(e.1) {
                bin_start.push(i as u32);
            }
        }
        Self {
            queries,
            lo: queries.iter().map(PeakQuery::lo).fold(f64::INFINITY, f64::min),
            hi: queries.iter().map(PeakQuery::hi).fold(f64::NEG_INFINITY, f64::max),
            ion_lo: entries.iter().map(|e| e.0).collect(),
            ion_hi: entries.iter().map(|e| e.1).collect(),
            query: entries.iter().map(|e| e.2).collect(),
            peak: entries.iter().map(|e| e.3).collect(),
            bins_per_da,
            bin_start,
        }
    }

    /// The positions of the peaks that match an ion.
    #[inline]
    fn matching(&self, ion: f32) -> std::ops::Range<usize> {
        let bin = (f64::from(ion) * self.bins_per_da) as usize;
        let Some(&start) = self.bin_start.get(bin) else {
            return 0..0;
        };
        let start = start as usize;
        let start = start + self.ion_hi[start..].iter().take_while(|&&hi| hi < ion).count();
        let len = self.ion_lo[start..].iter().take_while(|&&lo| lo <= ion).count();
        start..start + len
    }

    /// Adds the votes of a form's ions to `counts`.
    pub(crate) fn count(&self, ions: &[f32], counts: &mut BlockCounts) {
        for &ion in ions {
            for &q in &self.query[self.matching(ion)] {
                counts[usize::from(q) % BLOCK_QUERIES] += 1;
            }
        }
    }

    /// The summed intensity of the peaks of query `q` that match `ions`, added in the order
    /// of the peaks, since a sum of `f32` depends on it; `None` when the query's precursor
    /// does not admit `mass`.
    pub(crate) fn matched_intensity(
        &self,
        q: usize,
        mass: f64,
        ions: &[f32],
        matched: &mut Vec<u32>,
    ) -> Option<f32> {
        let query = &self.queries[q];
        if !query.admits(mass) {
            return None;
        }
        matched.clear();
        for &ion in ions {
            let range = self.matching(ion);
            let peaks = self.query[range.clone()].iter().zip(&self.peak[range]);
            matched.extend(peaks.filter(|(&of, _)| usize::from(of) == q).map(|(_, &p)| p));
        }
        matched.sort_unstable();
        Some(matched.iter().fold(0.0, |sum, &p| sum + query.intensity(p)))
    }
}

/// Calls `f(query, votes)` for every count that reaches its query's threshold and clears
/// `counts`.
pub(crate) fn take_votes(
    counts: &mut BlockCounts,
    thresholds: &BlockCounts,
    mut f: impl FnMut(usize, u16),
) {
    let (votes, _) = counts.as_chunks::<SCAN_LANES>();
    let (least, _) = thresholds.as_chunks::<SCAN_LANES>();
    let lanes = votes.iter().zip(least);
    for (i, (votes, least)) in lanes.enumerate() {
        let reached = votes.iter().zip(least).fold(false, |any, (v, t)| any | (v >= t));
        if reached {
            for (j, (&v, &t)) in votes.iter().zip(least).enumerate() {
                if v >= t {
                    f(i * SCAN_LANES + j, v);
                }
            }
        }
    }
    counts.fill(0);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_matched_ions_are_exactly_those_within_the_tolerance() {
        for (mz, tol) in [(114.111, 0.0023), (500.25, 0.01), (1999.7, 0.04), (733.1, 0.5)] {
            let (lo, hi) = matched_ions(mz, tol).unwrap();
            let matches = |x: f32| (f64::from(x) - mz).abs() <= tol;
            assert!(matches(lo) && !matches(lo.next_down()), "{mz}");
            assert!(matches(hi) && !matches(hi.next_up()), "{mz}");
        }
        assert_eq!(matched_ions(5000.0001, 1e-9), None);
    }
}
