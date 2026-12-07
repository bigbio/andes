//! Tests of the shared fit modes: the fit at the identified profile, the per-channel fit, the
//! profiled RT shift and the log2 ratio with the amplitude covariance.

use super::super::tests::synthetic_run_at;
use super::*;
use crate::formula::Formula;
use crate::label::{log2_ratio, ChannelEnvelope, LOWEST_OFFSET, SPAN_ISOTOPES};
use crate::ms1::Ms1Scan;
use model::mass::{D_H, ISOTOPE, PROTON};

fn probe_at(mzs: &[f64], envs: &[ChannelEnvelope], charge: u8, t_hat: f64) -> GroupProbe {
    GroupProbe {
        charge,
        channel_mz: mzs.to_vec(),
        envelopes: envs.to_vec(),
        t_hat,
        s: 3.0,
        w_prior: 4.0,
        rt_shift: vec![0.0; mzs.len()],
        free: vec![true; mzs.len()],
        mobility: None,
        pinned: false,
    }
}

/// A SILAC Lys8 pair at z 2 whose heavy channel elutes at `heavy_apex` and the light one at 120 s.
fn silac_pair(heavy_apex: f64) -> (Ms1RunIndex, GroupProbe) {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::new(&light, 0, 1.0, 8, 0.99);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    let run = synthetic_run_at(
        &[(ml, el, 1e6, 120.0), (mh, eh, 1e6, heavy_apex)],
        2,
        4.0,
        50.0,
    );
    (run, probe_at(&[ml, mh], &[el, eh], 2, 119.0))
}

/// A d4 cross-link pair of 4 kDa at z 4 with spanning envelopes, the light channel at 120 s, the
/// heavy one `shift_s` later, at `h_over_l` heavy to light.
fn d4_pair(h_over_l: f64, shift_s: f64) -> (Ms1RunIndex, GroupProbe) {
    let mass = 4000.0;
    let z = 4u8;
    let light = Formula::averagine(mass).envelope(SPAN_ISOTOPES);
    let el = ChannelEnvelope::spanning(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::spanning(&light, 4, 0.99, 0, 1.0);
    let zf = f64::from(z);
    let ml = (mass + zf * PROTON) / zf;
    let mh = ml + 4.0 * D_H / zf;
    let total = 2e6;
    let (al, ah) = (
        total / (1.0 + h_over_l),
        total * h_over_l / (1.0 + h_over_l),
    );
    let run = synthetic_run_at(
        &[(ml, el, al, 120.0), (mh, eh, ah, 120.0 + shift_s)],
        z,
        4.0,
        50.0,
    );
    (run, probe_at(&[ml, mh], &[el, eh], z, 120.0))
}

#[test]
fn every_channel_identified_is_the_free_fit() {
    let (run, p) = silac_pair(118.0);
    let params = FitParams::default();
    let free = fit_group(&run, &p, &params);
    assert!(free.is_some());
    assert_eq!(fit_channels(&run, &p, &[true, true], &params), free);
    assert_eq!(fit_channels(&run, &p, &[false, false], &params), None);
    assert_eq!(fit_channels(&run, &p, &[true], &params), None);
}

#[test]
fn one_identified_channel_sets_the_profile_and_keeps_its_free_fit() {
    let params = FitParams::default();
    for (c, apex) in [(0usize, 120.0), (1, 116.0)] {
        let (run, p) = silac_pair(116.0);
        let identified: Vec<bool> = (0..2).map(|k| k == c).collect();
        let Some(fit) = fit_channels(&run, &p, &identified, &params) else {
            panic!("no fit with channel {c} identified");
        };
        assert!((fit.t0 - apex).abs() < 0.5, "channel {c}: apex {}", fit.t0);
        let Some(free) = fit_group(&run, &p, &params) else {
            panic!("no free fit");
        };
        assert_eq!(fit.channels[c], free.channels[c]);
        assert_eq!(
            fit.amplitude_cov[c * 2 + c].to_bits(),
            free.amplitude_cov[c * 2 + c].to_bits()
        );
        let Some(((pinned_fit, ()), pinned)) = fit_at_profile(&p, &identified, |q| {
            fit_group(&run, q, &params).map(|f| (f, ()))
        }) else {
            panic!("no fit at the profile of channel {c}");
        };
        assert!(pinned.pinned);
        assert_eq!(pinned.t_hat.to_bits(), fit.t0.to_bits());
        assert_eq!(pinned_fit.t0.to_bits(), fit.t0.to_bits());
        let other = 1 - c;
        assert_eq!(fit.channels[other], pinned_fit.channels[other]);
    }
}

/// Within 0.05 s whichever channel dominates: the apex of the light channel is refitted with the
/// heavy one in the model, where its lone fit reads the heavy envelope (0.3 s off at H:L 10:1).
#[test]
fn profile_shift_recovers_a_deuterium_shift_that_a_lone_fit_misses() {
    let params = FitParams::default();
    let grid: Vec<f64> = (-24..=24).map(|k| f64::from(k) * 0.25).collect();
    for h_over_l in [1.0, 0.25, 4.0, 10.0] {
        let (run, p) = d4_pair(h_over_l, -3.0);
        let Some(shift) = profile_shift(&run, &p, 0, 1, &grid, &params) else {
            panic!("no shift at H:L {h_over_l}");
        };
        let lone = |c: usize| fit_group(&run, &alone(&p, c), &params).map(|f| f.t0);
        let (Some(t_light), Some(t_heavy)) = (lone(0), lone(1)) else {
            panic!("no lone fit at H:L {h_over_l}");
        };
        let lone_shift = t_heavy - t_light;
        assert!((shift + 3.0).abs() < 0.05, "H:L {h_over_l}: {shift:+.3} s");
        let lone_miss = if h_over_l <= 1.0 { 0.5 } else { 0.2 };
        assert!(
            (lone_shift + 3.0).abs() > lone_miss,
            "H:L {h_over_l}: lone {lone_shift:+.3} s"
        );
    }
}

#[test]
fn ratio_error_of_an_overlapping_pair_includes_the_covariance() {
    let (run, p) = d4_pair(1.0, 0.0);
    let Some(fit) = fit_group(&run, &p, &FitParams::default()) else {
        panic!("no fit");
    };
    for c in 0..2 {
        assert_eq!(
            fit.amplitude_cov[c * 2 + c].sqrt().to_bits(),
            fit.channels[c].amplitude_se.to_bits()
        );
    }
    assert!(fit.amplitude_cov[1] < 0.0, "{:?}", fit.amplitude_cov);
    let (Some((r, se)), Some((r_diag, se_diag))) = (
        log2_ratio_cov(&fit, 1, 0),
        log2_ratio(&fit.channels[1], &fit.channels[0]),
    ) else {
        panic!("no ratio");
    };
    assert_eq!(r.to_bits(), r_diag.to_bits());
    assert!(se > se_diag, "{se} vs diagonal-only {se_diag}");
    assert!(log2_ratio_cov(&fit, 1, 2).is_none());
}

/// `d4_pair` with a relative noise of `cv` on every peak and an additive noise of up to
/// `floor` counts, from a fixed `seed`.
fn noisy_d4_pair(
    h_over_l: f64,
    shift_s: f64,
    cv: f64,
    floor: f64,
    seed: u64,
) -> (Ms1RunIndex, GroupProbe) {
    let mass = 4000.0;
    let z = 4u8;
    let light = Formula::averagine(mass).envelope(SPAN_ISOTOPES);
    let el = ChannelEnvelope::spanning(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::spanning(&light, 4, 0.99, 0, 1.0);
    let zf = f64::from(z);
    let ml = (mass + zf * PROTON) / zf;
    let mh = ml + 4.0 * D_H / zf;
    let total = 2e6;
    let species = [
        (ml, el, total / (1.0 + h_over_l), 120.0),
        (mh, eh, total * h_over_l / (1.0 + h_over_l), 120.0 + shift_s),
    ];
    let mut state = seed;
    let mut uniform = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let w = 4.0;
    let scans = (0..240)
        .map(|i| {
            let rt = f64::from(i);
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for &(mz, env, amp, apex) in &species {
                let g = (-(rt - apex).powi(2) / (2.0 * w * w)).exp();
                for off in LOWEST_OFFSET..=env.highest() {
                    let (u1, u2) = (uniform().max(1e-12), uniform());
                    let normal = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
                    let v = amp * env.at(off) * g * (1.0 + cv * normal) + floor * uniform();
                    if v > 50.0 {
                        peaks.push((mz + f64::from(off) * ISOTOPE / zf, v as f32));
                    }
                }
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut merged: Vec<(f64, f32)> = Vec::new();
            for p in peaks {
                match merged.last_mut() {
                    Some(l) if (p.0 - l.0).abs() < l.0 * 8e-6 => l.1 += p.1,
                    _ => merged.push(p),
                }
            }
            Ms1Scan {
                rt,
                peaks: merged,
                id: format!("scan={i}"),
                ..Default::default()
            }
        })
        .collect();
    (
        Ms1RunIndex::new(scans),
        probe_at(&[ml, mh], &[el, eh], z, 120.0),
    )
}

#[test]
fn profile_shift_finds_a_shift_between_grid_points_in_noisy_traces() {
    let params = FitParams::default();
    let grid: Vec<f64> = (-24..=23).map(|k| (f64::from(k) + 0.5) * 0.25).collect();
    for h_over_l in [1.0, 0.25] {
        for shift_s in [-3.0, -2.6] {
            for seed in 1..=3u64 {
                let (run, p) = noisy_d4_pair(h_over_l, shift_s, 0.05, 2000.0, seed);
                let Some(shift) = profile_shift(&run, &p, 0, 1, &grid, &params) else {
                    panic!("H:L {h_over_l}, {shift_s:+.2} s, seed {seed}: no shift");
                };
                assert!(
                    (shift - shift_s).abs() < 0.25,
                    "H:L {h_over_l}, {shift_s:+.2} s, seed {seed}: {shift:+.3} s"
                );
                assert!(grid.iter().all(|&x| x != shift), "{shift:+.3} s");
            }
        }
    }
}

#[test]
fn profile_shift_refuses_a_grid_edge_and_bad_arguments() {
    let params = FitParams::default();
    let (run, p) = d4_pair(1.0, -3.0);
    let short: Vec<f64> = (0..=24).map(|k| f64::from(k) * 0.25).collect();
    assert_eq!(profile_shift(&run, &p, 0, 1, &short, &params), None);
    let grid: Vec<f64> = (-24..=24).map(|k| f64::from(k) * 0.25).collect();
    assert!(profile_shift(&run, &p, 0, 1, &grid, &params).is_some());
    assert_eq!(profile_shift(&run, &p, 0, 0, &grid, &params), None);
    assert_eq!(profile_shift(&run, &p, 0, 2, &grid, &params), None);
    assert_eq!(profile_shift(&run, &p, 0, 1, &grid[10..12], &params), None);
}

#[test]
fn ratio_error_with_the_covariance_matches_the_scatter_of_noise_draws() {
    let params = FitParams::default();
    let draws = 400u64;
    let mut ratios = Vec::new();
    let (mut se_cov, mut se_diag) = (0.0, 0.0);
    for seed in 1..=draws {
        let (run, p) = noisy_d4_pair(1.0, 0.0, 0.0, 1e5, seed);
        let Some(fit) = fit_group(&run, &p, &params) else {
            panic!("seed {seed}: no fit");
        };
        let (Some((r, se)), Some((_, diag))) = (
            log2_ratio_cov(&fit, 1, 0),
            log2_ratio(&fit.channels[1], &fit.channels[0]),
        ) else {
            panic!("seed {seed}: no ratio");
        };
        ratios.push(r);
        se_cov += se / draws as f64;
        se_diag += diag / draws as f64;
    }
    let mean = ratios.iter().sum::<f64>() / ratios.len() as f64;
    let sd =
        (ratios.iter().map(|r| (r - mean).powi(2)).sum::<f64>() / (ratios.len() - 1) as f64).sqrt();
    assert!(
        (sd / se_cov - 1.0).abs() < 0.07,
        "scatter {sd:.4} vs error {se_cov:.4}"
    );
    assert!(
        sd / se_diag > 1.05,
        "scatter {sd:.4} vs diagonal-only error {se_diag:.4}"
    );
}
