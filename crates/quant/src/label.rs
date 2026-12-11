//! Labelled-pair quantification (SILAC, dimethyl and other mass-shift labels): label
//! specifications, the joint fit of the channels' isotope envelopes, and channel classification.

mod classify;
mod fit;
mod modes;
mod spec;

pub use classify::{
    channel_qvalues, channel_score, classify_channel, classify_identified, classify_transferred,
    coelution_factor, decoy_min_sep, decoy_shifts, learn_rt_shifts, log2_ratio, mass_factor,
    median, weighted_qvalues, ChannelStatus, ClassifyParams,
};
pub use fit::{
    fit_group, missing_atom_shares, ChannelEnvelope, ChannelFit, FitParams, GroupFit, GroupProbe,
    DEFAULT_WIDTHS, FREE_WIDTHS,
};
pub use modes::{
    alone, fit_at_profile, fit_channels, log2_ratio_cov, profile_shift, MIN_SHIFT_PAIRS,
    MIN_WIDTH_LLR, SHIFT_SEARCH_PEAK_SDS,
};
pub use spec::{
    Channel, LabelAtoms, LabelSite, LabelSpec, Site, DEFAULT_2H_ENRICHMENT_CHEMICAL,
    DEFAULT_2H_ENRICHMENT_METABOLIC, DEFAULT_HEAVY_ENRICHMENT, PRESETS,
};

pub const D_H: f64 = model::mass::D_H;
pub const LOWEST_OFFSET: i32 = -2;
pub const HIGHEST_OFFSET: i32 = 5;
const READ_OFFSETS: [i32; 5] = [-1, 0, 1, 2, 3];
/// Slots of a channel envelope from LOWEST_OFFSET upward: the isotope envelope of a
/// cross-linked pair of up to about 6 kDa plus a channel spacing of up to MAX_DELTA_ISOTOPES.
pub const SPAN_SLOTS: usize = 32;
/// The highest isotope offset a spanning envelope models.
pub const SPAN_HIGHEST: i32 = LOWEST_OFFSET + SPAN_SLOTS as i32 - 1;
/// Natural isotopes, from the monoisotope, that a spanning envelope is built from.
pub const SPAN_ISOTOPES: usize = (SPAN_HIGHEST + 1) as usize;
/// The highest offset read as a trace.
const READ_HIGHEST: i32 = READ_OFFSETS[READ_OFFSETS.len() - 1];
/// The largest channel spacing, in isotopes, whose reads the light envelope still models.
pub const MAX_DELTA_ISOTOPES: i32 = SPAN_HIGHEST - READ_HIGHEST;
pub const MAX_CHANNELS: usize = 5;
pub const MAX_COMPONENTS: usize = 2 * MAX_CHANNELS;

#[cfg(test)]
#[path = "label/tests/label.rs"]
mod tests;
