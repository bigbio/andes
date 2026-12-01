//! The normalised training matrix: rows padded to a whole number of SIMD lanes, with the bias
//! column after the features.

pub const LANES: usize = 8;

pub fn stride_for(ncols: usize) -> usize {
    ncols.div_ceil(LANES) * LANES
}
