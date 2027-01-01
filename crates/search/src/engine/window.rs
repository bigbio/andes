//! The whole-window search of a DDA spectrum (`--chimeric=window`): beside the search of its
//! recorded precursor, every charge is searched for the peptides co-isolated in its isolation
//! window that have an MS1 peak. Searching a DDA spectrum across its full isolation window is the
//! idea of MSFragger-DDA+ [cite:yu2025_msfragger_dda_plus]. Holds the units a chunk is searched
//! as, and what makes a peptide co-isolated.

use model::mass::{ISOTOPE, PROTON};
use model::spectrum::Spectrum;
use rayon::prelude::*;

use super::run::merge_units;
use super::{recalibrate_strong_over_spectrum, PreparedSearch};
use crate::fragments::index::{index_chunk_len, index_order_mass};
use crate::params::{ScoreMode, SearchParams, WindowSearch};
use crate::precursor::calibration::observed_neutral_mass;
use crate::precursor::matching::{dia_neutral_window, matches_precursor_mass, MassError};
use crate::psm::TopNQueue;

/// One search of a chunk's spectrum: at `charge`, or at the charge it records when `None`.
#[derive(Clone, Copy)]
pub(super) struct Unit {
    spectrum: usize,
    charge: Option<i32>,
    /// `Some(at_recorded_charge)` for a search of the co-isolated peptides
    /// ([`WindowSearch::CoIsolated`]), `None` for the recorded precursor.
    co_isolated: Option<bool>,
}

impl Unit {
    /// The search of a spectrum's recorded precursor.
    pub(super) fn plain(spectrum: usize, charge: Option<i32>) -> Self {
        Unit {
            spectrum,
            charge,
            co_isolated: None,
        }
    }
}

/// Whether `spec` records an isolation window of positive width.
fn has_isolation_window(spec: &Spectrum) -> bool {
    match (spec.isolation_lower_offset, spec.isolation_upper_offset) {
        (Some(lo), Some(hi)) => {
            let width = lo.abs() + hi.abs();
            width.is_finite() && width > 0.0
        }
        _ => false,
    }
}

/// Whether a peptide of neutral mass `mass` matches the recorded precursor of `spec` at charge
/// `z`, at any isotope offset.
fn matches_recorded(spec: &Spectrum, mass: f64, z: u8, params: &SearchParams) -> bool {
    params.isotope_error_range.clone().any(|offset| {
        matches_precursor_mass(
            spec,
            mass,
            z,
            offset,
            &params.precursor_tolerance,
            params.precursor_mass_shift_ppm,
        )
        .is_some()
    })
}

impl PreparedSearch<'_> {
    /// The units of the whole-window search of `spectra` and the mass span of its index chunks:
    /// the units of the plain search, and one unit per charge of the range for each spectrum
    /// with an isolation window and survey scans. `None` when no spectrum has both.
    pub(super) fn window_units(
        &self,
        spectra: &[Spectrum],
        params: &SearchParams,
    ) -> Option<(Vec<Unit>, f64)> {
        let charges = || params.charge_range.clone().map(i32::from);
        let per_charge = params.fragment_index_top_k > 0 && charges().count() > 1;
        let mut units: Vec<Unit> = Vec::new();
        let mut any_window = false;
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for (i, s) in spectra.iter().enumerate() {
            (lo, hi) = (lo.min(s.precursor_mz), hi.max(s.precursor_mz));
            let recorded = s.precursor_charge.filter(|&z| z > 0);
            if recorded.is_none() && per_charge {
                units.extend(charges().map(|z| Unit::plain(i, Some(z))));
            } else {
                units.push(Unit::plain(i, None));
            }
            if !has_isolation_window(s) || self.dia_ms1_scans(s.rt_seconds).is_none() {
                continue;
            }
            any_window = true;
            units.extend(charges().map(|z| Unit {
                spectrum: i,
                charge: Some(z),
                co_isolated: Some(recorded.is_none_or(|r| r == z)),
            }));
        }
        any_window.then(|| (units, (2.0 * (hi - lo)).max(1.0)))
    }

    /// Scores the `units` of `spectra` in index chunks of at most `span_da` and merges them into
    /// one queue per spectrum: the top PSMs over its units, their strong scores calibrated over
    /// the pool of all of them.
    pub(super) fn score_units(
        &self,
        spectra: &[Spectrum],
        spectrum_idx_offset: usize,
        params: &SearchParams,
        top_only: bool,
        (mut units, span_da): (Vec<Unit>, f64),
    ) -> Vec<TopNQueue> {
        let unit_mass = |u: &Unit| match u.charge {
            None => index_order_mass(&spectra[u.spectrum]),
            Some(z) => {
                let z = if z > 0 { z } else { 2 };
                spectra[u.spectrum].precursor_mz * f64::from(z)
            }
        };
        units.sort_by(|a, b| {
            unit_mass(a)
                .total_cmp(&unit_mass(b))
                .then(a.spectrum.cmp(&b.spectrum))
        });
        let window_search = params.window == WindowSearch::On;
        let co_isolated = window_search.then(|| {
            [false, true].map(|at_recorded_charge| SearchParams {
                window: WindowSearch::CoIsolated { at_recorded_charge },
                ..params.clone()
            })
        });
        let unit_params = |u: &Unit| match (&co_isolated, u.co_isolated) {
            (Some(by_charge), Some(at_recorded_charge)) => {
                &by_charge[usize::from(at_recorded_charge)]
            }
            _ => params,
        };
        let mut merged: Vec<TopNQueue> = (0..spectra.len())
            .map(|_| TopNQueue::new(params.top_n_psms_per_spectrum))
            .collect();
        let mut pools: Vec<Vec<f32>> = vec![Vec::new(); spectra.len()];
        let complete_later = params.score_mode == ScoreMode::Strong && params.open_search.is_none();
        let mut start = 0;
        while start < units.len() {
            let take = index_chunk_len(&units[start..], unit_mass, span_da);
            let part = &units[start..start + take];
            start += take;
            let owners: Vec<usize> = part.iter().map(|u| u.spectrum).collect();
            let chunk: Vec<Spectrum> = part
                .iter()
                .map(|u| {
                    let mut unit = spectra[u.spectrum].clone();
                    if u.charge.is_some() {
                        unit.precursor_charge = u.charge;
                    }
                    unit
                })
                .collect();
            let part_params: Option<Vec<&SearchParams>> =
                window_search.then(|| part.iter().map(unit_params).collect());
            let got = self.run_chunk_inner(
                &chunk,
                0,
                params,
                part_params.as_deref(),
                complete_later,
                top_only,
                None,
            );
            merge_units(got, &owners, &mut merged, &mut pools, spectrum_idx_offset);
        }
        if window_search {
            let mut searches = vec![0usize; spectra.len()];
            for u in &units {
                searches[u.spectrum] += 1;
            }
            for (pool, _) in pools.iter_mut().zip(&searches).filter(|(_, &n)| n < 2) {
                pool.clear();
            }
        }
        merged
            .par_iter_mut()
            .zip(pools.par_iter())
            .for_each(|(queue, pool)| {
                queue.trim_to_capacity(params.top_n_psms_per_spectrum);
                recalibrate_strong_over_spectrum(queue, pool);
            });
        if complete_later && !top_only {
            self.complete_kept_features(spectra, &mut merged);
        }
        self.frag_pred_cache.clear();
        merged
    }

    /// The m/z of the survey peak of a peptide of neutral mass `mass` co-isolated in `spec` at
    /// charge `z`: its monoisotopic or M+1 m/z lies in the isolation window, its monoisotopic m/z
    /// has a survey peak, and it does not match the recorded precursor. `None` for any other
    /// peptide, and outside a [`WindowSearch::CoIsolated`] search.
    pub(super) fn co_isolated_peak(
        &self,
        spec: &Spectrum,
        mass: f64,
        z: u8,
        params: &SearchParams,
    ) -> Option<f64> {
        let WindowSearch::CoIsolated { at_recorded_charge } = params.window else {
            return None;
        };
        let shift_ppm = params.precursor_mass_shift_ppm;
        let (lo, hi) = dia_neutral_window(
            spec,
            z,
            &params.precursor_tolerance,
            params.chimeric_isolation_halfwidth_da,
            shift_ppm,
        );
        let isolated = |m: f64| (lo..=hi).contains(&m);
        if !isolated(mass) && !isolated(mass + ISOTOPE) {
            return None;
        }
        if at_recorded_charge && matches_recorded(spec, mass, z, params) {
            return None;
        }
        let measured_mass = mass / (1.0 - shift_ppm * 1e-6);
        let mz = measured_mass / f64::from(z) + PROTON;
        self.dia_ms1_peak(spec.rt_seconds, spec.faims_cv, mz, params.dia_ms1_tol_ppm)
    }

    /// The mass error of a co-isolated peptide against its survey peak
    /// ([`Self::co_isolated_peak`]).
    pub(super) fn co_isolated_error(
        &self,
        spec: &Spectrum,
        mass: f64,
        z: u8,
        params: &SearchParams,
    ) -> Option<MassError> {
        let peak = self.co_isolated_peak(spec, mass, z, params)?;
        let observed =
            observed_neutral_mass(peak, f64::from(z), params.precursor_mass_shift_ppm);
        let mass_error_da = mass - observed;
        Some(MassError {
            mass_error_da,
            mass_error_ppm: mass_error_da / observed * 1e6,
            isotope_offset: 0,
        })
    }
}
