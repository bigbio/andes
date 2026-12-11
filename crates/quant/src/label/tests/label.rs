//! Tests of labelled-pair quantification.

use super::classify::{
    channel_qvalues, classify_channel, decoy_min_sep, decoy_shifts, learn_rt_shifts, log2_ratio,
    mass_factor, weighted_qvalues, ChannelStatus, ClassifyParams,
};
use super::fit::{
    fit_group, nn_active_set, nn_enumerate, trace_layout, ChannelEnvelope, FitParams, GroupProbe,
};
use super::spec::{LabelSpec, Site};
use crate::ms1::Ms1RunIndex;
use model::mass::ISOTOPE;

use super::*;
use crate::formula::Formula;
use crate::ms1::Ms1Scan;

#[test]
fn presets_parse() {
    let s = LabelSpec::parse("silac2").unwrap();
    assert_eq!(s.len(), 2);
    assert!(s.has_unlabelled_channel());
    assert_eq!(s.channels[1].name, "Lys8+Arg10");
    assert_eq!(s.channels[1].qpx_label.as_deref(), Some("SILAC heavy"));
    let s = LabelSpec::parse("silac3").unwrap();
    assert_eq!(s.channels[1].qpx_label.as_deref(), Some("SILAC medium"));
    assert!(s.has_deuterium());
    let s = LabelSpec::parse("[][Lys4][Lys6][Lys8]").unwrap();
    assert!(s.channels.iter().all(|c| c.qpx_label.is_none()));
    let s = LabelSpec::parse("dimethyl3").unwrap();
    assert_eq!(s.len(), 3);
    assert!(!s.has_unlabelled_channel());
    assert_eq!(s.channels[2].qpx_label.as_deref(), Some("DIMETHYL8"));
    assert_eq!(s.sites().len(), 2);
    let s = LabelSpec::parse("[][K+8.014199:6C2N,R+10.008269:6C4N]").unwrap();
    assert_eq!(s.channels[1].sites.len(), 2);
    assert_eq!(s.channels[1].sites[0].heavy_atoms, 8);
    assert_eq!(s.channels[1].sites[0].carbon13, 6);
    assert!(!s.channels[1].sites[0].chemical);
    assert!(s.channels[1].qpx_label.is_some());
    for l in &s.channels[1].sites {
        assert!(!l.name.contains('+'), "{}", l.name);
        assert_eq!(s.channel_of_label(l.site, &l.name), Some(1));
    }
}

#[test]
fn bad_specs_are_refused() {
    assert!(LabelSpec::parse("[Lys8]").is_err());
    assert!(LabelSpec::parse("[Lys8][]").is_err());
    assert!(LabelSpec::parse("[][Lys8][Arg10]").is_err());
    assert!(LabelSpec::parse("[][Lys8,Arg10][Lys4,Arg6]").is_err());
    assert!(LabelSpec::parse("[][Foo]").is_err());
    assert!(LabelSpec::parse("[][K+8.014199:8C]").is_err());
    assert!(LabelSpec::parse("[Nterm+28.0313][Nterm+32.056407:4D]").is_err());
    assert!(LabelSpec::parse("[][K+8.014199:6X]").is_err());
    assert!(LabelSpec::parse("[][K+8.014199:6C6C]").is_err());
}

#[test]
fn custom_labels_carry_their_composition() {
    let custom =
        LabelSpec::parse("[Nterm+28.0313][Nterm+32.056407:chem4D][Nterm+36.07567:chem2C6D]")
            .unwrap();
    let preset = LabelSpec::parse("[Dimethyl0][Dimethyl4][Dimethyl8]").unwrap();
    for (c, p) in custom.channels.iter().zip(&preset.channels) {
        let (a, b) = (&c.sites[0], p.label_at(Site::NTerm).unwrap());
        assert_eq!(
            (
                a.deuterium,
                a.heavy_atoms,
                a.carbon13,
                a.natural_c,
                a.natural_h,
                a.chemical
            ),
            (
                b.deuterium,
                b.heavy_atoms,
                b.carbon13,
                b.natural_c,
                b.natural_h,
                b.chemical
            ),
            "{}",
            c.name
        );
    }
    let s = LabelSpec::parse("[][K+8.014199]").unwrap();
    let l = &s.channels[1].sites[0];
    assert!(l.chemical);
    assert_eq!((l.deuterium, l.heavy_atoms), (0, 0));
}

#[test]
fn channel_delta_counts_sites() {
    let s = LabelSpec::parse("silac2").unwrap();
    let sites = s.sites();
    let k = sites
        .iter()
        .position(|x| *x == Site::Residue(b'K'))
        .unwrap();
    let mut counts = vec![0; sites.len()];
    counts[k] = 2;
    assert!((s.channel_delta(1, &sites, &counts) - 16.028398).abs() < 1e-6);
    assert_eq!(s.channel_delta(0, &sites, &counts), 0.0);
}

#[test]
fn deuterium_enrichment_gives_an_m_minus_1() {
    let light = [0.6, 0.3, 0.08, 0.02];
    let e = ChannelEnvelope::new(&light, 8, 0.96, 0, 1.0);
    let r = e.at(-1) / e.at(0);
    assert!(r > 0.2 && r < 0.6, "{r}");
    let total: f64 = e.values().iter().sum();
    assert!((total - 1.0).abs() < 1e-12);
    let plain = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    assert_eq!(plain.at(-1), 0.0);
    assert!((plain.at(0) - 0.6).abs() < 1e-12);
}

pub(crate) fn synthetic_run(
    species: &[(f64, ChannelEnvelope, f64, f64)],
    w: f64,
    noise: f32,
) -> Ms1RunIndex {
    synthetic_run_at(species, 2, w, noise)
}

/// A run of 240 one-second MS1 scans holding each species (m/z, envelope, amplitude, apex) as
/// Gaussian peaks of width `w` on the offsets `LOWEST_OFFSET..=highest()` of its envelope, spaced
/// by `ISOTOPE / charge`, over a floor of `noise` peaks.
pub(crate) fn synthetic_run_at(
    species: &[(f64, ChannelEnvelope, f64, f64)],
    charge: u8,
    w: f64,
    noise: f32,
) -> Ms1RunIndex {
    let z = f64::from(charge);
    let scans = (0..240)
        .map(|i| {
            let rt = i as f64;
            let mut peaks: Vec<(f64, f32)> = Vec::new();
            for &(mz, env, amp, apex) in species {
                let g = (-(rt - apex).powi(2) / (2.0 * w * w)).exp();
                for off in LOWEST_OFFSET..=env.highest() {
                    let v = amp * env.at(off) * g;
                    if v > noise as f64 {
                        peaks.push((mz + off as f64 * ISOTOPE / z, v as f32));
                    }
                }
            }
            for k in 0..50 {
                peaks.push((300.0 + k as f64 * 17.3, noise));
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
    Ms1RunIndex::new(scans)
}

fn probe(mzs: &[f64], envs: &[ChannelEnvelope], t_hat: f64) -> GroupProbe {
    GroupProbe {
        charge: 2,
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

#[test]
fn active_set_matches_the_subset_enumeration() {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut settled = 0;
    for trial in 0..400 {
        let n = 1 + trial % MAX_COMPONENTS;
        let rows = n + 3;
        let mut x: Vec<f64> = (0..rows * n).map(|_| rnd()).collect();
        if trial % 4 == 0 && n >= 2 {
            for r in 0..rows {
                x[r * n + 1] = x[r * n] * (1.0 + 1e-4 * rnd());
            }
        }
        let mut h = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                h[i * n + j] = (0..rows).map(|r| x[r * n + i] * x[r * n + j]).sum();
            }
        }
        let b: Vec<f64> = (0..n).map(|_| 2.0 * rnd() - 0.5).collect();
        let free: Vec<bool> = (0..n).map(|c| trial % 7 != 3 || c != 0).collect();
        let (a_e, llr_e, _) = nn_enumerate(&h, &b, n, &free);
        let Some((a_s, llr_s, passive)) = nn_active_set(&h, &b, n, &free) else {
            continue;
        };
        settled += 1;
        assert!(
            (llr_e - llr_s).abs() <= 1e-9 * llr_e.abs().max(1.0),
            "trial {trial} n {n}: {llr_e} vs {llr_s}"
        );
        let scale = b.iter().chain(&h).fold(0.0f64, |m, &x| m.max(x.abs()));
        for c in 0..n {
            let g = b[c] - (0..n).map(|k| h[c * n + k] * a_s[k]).sum::<f64>();
            if passive[c] {
                assert!(
                    g.abs() <= 1e-7 * scale,
                    "trial {trial}: passive {c} gradient {g}"
                );
            } else if free[c] {
                assert!(g <= 1e-7 * scale, "trial {trial}: free {c} gradient {g}");
            }
        }
        for c in 0..n {
            assert!(a_s[c] >= 0.0 && (free[c] || a_s[c] == 0.0));
            assert_eq!(passive[c], a_s[c] > 0.0);
        }
        if trial % 4 != 0 {
            for c in 0..n {
                assert!((a_e[c] - a_s[c]).abs() <= 1e-6 * (1.0 + a_e[c].abs()));
            }
        }
    }
    assert_eq!(settled, 400, "active set settled on {settled} of 400");
}

#[test]
fn fit_takes_at_most_max_components() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let env = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let mzs: Vec<f64> = (0..=MAX_COMPONENTS)
        .map(|i| 500.0 + 7.0 * i as f64)
        .collect();
    let species: Vec<(f64, ChannelEnvelope, f64, f64)> =
        mzs.iter().map(|&m| (m, env, 1e6, 120.0)).collect();
    let run = synthetic_run(&species, 4.0, 50.0);
    let envs = vec![env; mzs.len()];
    let fit = fit_group(
        &run,
        &probe(&mzs[..MAX_COMPONENTS], &envs[..MAX_COMPONENTS], 121.0),
        &FitParams::default(),
    )
    .expect("a fit of MAX_COMPONENTS components");
    for c in 1..MAX_COMPONENTS {
        let (r, _) = log2_ratio(&fit.channels[c], &fit.channels[0]).unwrap();
        assert!(r.abs() < 0.05, "component {c}: {r}");
    }
    assert!(fit_group(&run, &probe(&mzs, &envs, 121.0), &FitParams::default()).is_none());
}

#[test]
fn pinned_probe_keeps_the_profile() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let env = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let (ml, mo) = (600.3, 612.8);
    let run = synthetic_run(&[(ml, env, 1e6, 100.0), (mo, env, 2e7, 108.0)], 4.0, 50.0);
    let mut p = probe(&[ml, mo], &[env, env], 100.0);
    let free = fit_group(&run, &p, &FitParams::default()).unwrap();
    assert!((free.t0 - 108.0).abs() < 1.5, "free fit moves: {}", free.t0);
    p.pinned = true;
    p.w_prior = 4.0;
    let pinned = fit_group(&run, &p, &FitParams::default()).unwrap();
    assert_eq!(pinned.t0, 100.0);
    assert_eq!(pinned.w, 4.0);
    assert!(
        pinned.channels[1].llr < 0.2 * free.channels[1].llr,
        "{} vs {}",
        pinned.channels[1].llr,
        free.channels[1].llr
    );
    let (r, _) = log2_ratio(&pinned.channels[0], &free.channels[0]).unwrap();
    assert!(r > 0.5, "{r}");
}

#[test]
fn duplex_ratio_is_recovered() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::new(&light, 0, 1.0, 8, 0.99);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    for ratio in [1.0, 0.25, 0.05] {
        let run = synthetic_run(
            &[(ml, el, 1e6, 120.0), (mh, eh, 1e6 * ratio, 120.0)],
            4.0,
            50.0,
        );
        let fit = fit_group(
            &run,
            &probe(&[ml, mh], &[el, eh], 121.0),
            &FitParams::default(),
        )
        .unwrap();
        let (r, se) = log2_ratio(&fit.channels[1], &fit.channels[0]).unwrap();
        assert!((r - ratio.log2()).abs() < 0.05, "ratio {ratio}: {r} ± {se}");
        assert!((fit.t0 - 120.0).abs() <= 1.0);
        assert!(fit.channels[1].envelope_cos > 0.95);
        assert!(
            fit.channels[1].m1_ratio < 0.1,
            "{}",
            fit.channels[1].m1_ratio
        );
    }
}

#[test]
fn absent_channel_is_below_detection() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    let run = synthetic_run(&[(ml, el, 1e6, 120.0)], 4.0, 50.0);
    let fit = fit_group(
        &run,
        &probe(&[ml, mh], &[el, el], 121.0),
        &FitParams::default(),
    )
    .unwrap();
    let h = &fit.channels[1];
    assert!(h.amplitude < 1e3, "{}", h.amplitude);
    let status = classify_channel(
        h,
        0.0,
        fit.channels[0].amplitude,
        false,
        &ClassifyParams::default(),
    );
    assert_eq!(status, ChannelStatus::BelowDetection);
}

#[test]
fn overlapping_lys4_channel_is_unmixed() {
    let light = [0.25, 0.30, 0.22, 0.12, 0.07, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let em = ChannelEnvelope::new(&light, 4, 0.96, 0, 1.0);
    let z = 2.0;
    let ml = 1200.4;
    let mm = ml + 4.025107 / z;
    for ratio in [1.0, 0.2, 0.05] {
        let run = synthetic_run(
            &[(ml, el, 1e6, 100.0), (mm, em, 1e6 * ratio, 100.0)],
            4.0,
            50.0,
        );
        let fit = fit_group(
            &run,
            &probe(&[ml, mm], &[el, em], 100.0),
            &FitParams::default(),
        )
        .unwrap();
        let (r, _) = log2_ratio(&fit.channels[1], &fit.channels[0]).unwrap();
        assert!((r - ratio.log2()).abs() < 0.05, "ratio {ratio}: {r}");
        assert!(
            fit.channels[1].m1_ratio < 0.3,
            "{}",
            fit.channels[1].m1_ratio
        );
        assert!(fit.channels[1].envelope_cos > 0.95);
    }
}

#[test]
fn deuterium_shift_is_learned_and_fitted() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::new(&light, 6, 0.99, 2, 0.99);
    let ml = 700.0;
    let mh = ml + (36.07567 - 28.0313) / 2.0;
    let run = synthetic_run(&[(ml, el, 1e6, 120.0), (mh, eh, 5e5, 117.0)], 4.0, 50.0);
    let mut alone = probe(&[ml, mh], &[el, eh], 120.0);
    alone.free = vec![true, false];
    let a0 = fit_group(&run, &alone, &FitParams::default()).unwrap().t0;
    alone.free = vec![false, true];
    let a1 = fit_group(&run, &alone, &FitParams::default()).unwrap().t0;
    let shifts = learn_rt_shifts(&[(1, a1 - a0)], 2, 1);
    assert!((shifts[1] + 3.0).abs() <= 1.0, "{shifts:?}");
    let mut p = probe(&[ml, mh], &[el, eh], 120.0);
    p.rt_shift = shifts;
    let fit = fit_group(&run, &p, &FitParams::default()).unwrap();
    let (r, _) = log2_ratio(&fit.channels[1], &fit.channels[0]).unwrap();
    assert!((r + 1.0).abs() < 0.1, "{r}");
}

#[test]
fn single_trace_interferer_does_not_move_the_apex() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let eh = ChannelEnvelope::new(&light, 0, 1.0, 8, 0.99);
    let lone = ChannelEnvelope::new(&[1.0], 0, 1.0, 0, 1.0);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    let other = mh + 2.0 * ISOTOPE / 2.0;
    let run = synthetic_run(
        &[
            (ml, el, 1e6, 100.0),
            (mh, eh, 1e6, 100.0),
            (other, lone, 8e6, 107.0),
        ],
        4.0,
        50.0,
    );
    let fit = fit_group(
        &run,
        &probe(&[ml, mh], &[el, eh], 100.0),
        &FitParams::default(),
    )
    .unwrap();
    assert!((fit.t0 - 100.0).abs() < 1.0, "apex {}", fit.t0);
    let (r, _) = log2_ratio(&fit.channels[1], &fit.channels[0]).unwrap();
    assert!(r.abs() < 0.15, "{r}");
}

#[test]
fn spanning_sums_to_one() {
    let labels = [
        (0, 1.0, 0, 1.0),
        (4, 0.99, 0, 1.0),
        (0, 1.0, 6, 0.99),
        (12, 0.99, 0, 1.0),
        (8, 0.96, 2, 0.99),
    ];
    for mass in [1000.0, 3000.0, 4000.0, 5000.0, 6000.0] {
        let light = Formula::averagine(mass).envelope(SPAN_ISOTOPES);
        for &(d, p_2h, h, p_heavy) in &labels {
            let e = ChannelEnvelope::spanning(&light, d, p_2h, h, p_heavy);
            assert_eq!(e.highest(), SPAN_HIGHEST);
            assert_eq!(e.values().len(), SPAN_SLOTS);
            let total: f64 = e.values().iter().sum();
            assert!((total - 1.0).abs() < 1e-12, "{mass} {d} {h}: {total}");
            assert_eq!(e.at(LOWEST_OFFSET - 1), 0.0);
            assert_eq!(e.at(SPAN_HIGHEST + 1), 0.0);
            let peptide = ChannelEnvelope::new(&light, d, p_2h, h, p_heavy);
            assert_eq!(peptide.highest(), HIGHEST_OFFSET);
            assert_eq!(
                peptide.values().len(),
                (HIGHEST_OFFSET - LOWEST_OFFSET + 1) as usize
            );
            assert_eq!(peptide.at(HIGHEST_OFFSET + 1), 0.0);
        }
    }
}

/// The fitted log2(heavy / light) of a noise-free cross-link pair of neutral mass `mass` at
/// charge `z`, whose heavy channel sits `delta` Da above the light one and carries `label`
/// (2H atoms, their enrichment, other heavy atoms, their enrichment), at `h_over_l` heavy to
/// light. The run always holds the spanning envelopes; `span` chooses the fitted ones.
fn cross_link_log2_ratio(
    mass: f64,
    z: u8,
    delta: f64,
    label: (u32, f64, u32, f64),
    h_over_l: f64,
    span: bool,
) -> f64 {
    let (d, p_2h, h, p_heavy) = label;
    let light = Formula::averagine(mass).envelope(SPAN_ISOTOPES);
    let truth_l = ChannelEnvelope::spanning(&light, 0, 1.0, 0, 1.0);
    let truth_h = ChannelEnvelope::spanning(&light, d, p_2h, h, p_heavy);
    let zf = f64::from(z);
    let ml = (mass + zf * model::mass::PROTON) / zf;
    let mh = ml + delta / zf;
    let total = 2e6;
    let (al, ah) = (
        total / (1.0 + h_over_l),
        total * h_over_l / (1.0 + h_over_l),
    );
    let run = synthetic_run_at(
        &[(ml, truth_l, al, 120.0), (mh, truth_h, ah, 120.0)],
        z,
        4.0,
        0.0,
    );
    let (el, eh) = if span {
        (truth_l, truth_h)
    } else {
        (
            ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0),
            ChannelEnvelope::new(&light, d, p_2h, h, p_heavy),
        )
    };
    let mut p = probe(&[ml, mh], &[el, eh], 121.0);
    p.charge = z;
    let Some(fit) = fit_group(&run, &p, &FitParams::default()) else {
        panic!("no fit at {mass} Da, z {z}, delta {delta}, H:L {h_over_l}");
    };
    let Some((r, _)) = log2_ratio(&fit.channels[1], &fit.channels[0]) else {
        panic!("no ratio at {mass} Da, z {z}, delta {delta}, H:L {h_over_l}");
    };
    r
}

#[test]
fn a_cross_link_pair_recovers_its_ratio() {
    let d_h = model::mass::D_H;
    let d4 = (4.0 * d_h, (4, 0.99, 0, 1.0));
    let c13_6 = (6.0 * ISOTOPE, (0, 1.0, 6, 0.99));
    let d12 = (12.0 * d_h, (12, 0.99, 0, 1.0));
    for (delta, label) in [d4, c13_6, d12] {
        for mass in [3000.0, 4000.0, 5000.0] {
            for z in [3u8, 4, 5] {
                for h_over_l in [4.0f64, 1.0, 0.25] {
                    let r = cross_link_log2_ratio(mass, z, delta, label, h_over_l, true);
                    let err = r - h_over_l.log2();
                    assert!(
                        err.abs() < 0.02,
                        "{mass} Da, z {z}, delta {delta}, H:L {h_over_l}: {r} ({err:+})"
                    );
                }
            }
        }
    }
    let r = cross_link_log2_ratio(4000.0, 4, d4.0, d4.1, 0.25, false);
    let bias = r - 0.25f64.log2();
    assert!(bias > 0.2, "peptide envelopes on a 4 kDa d4 pair: {bias:+}");
}

#[test]
fn unmeasured_channel_earns_no_mass_credit() {
    assert_eq!(mass_factor(None, 0.0, 2.0), 0.0);
    assert!((mass_factor(Some(0.0), 0.0, 2.0) - 1.0).abs() < 1e-12);
    assert!(mass_factor(Some(4.0), 0.0, 2.0) < 0.2);
}

#[test]
fn interferer_at_channel_is_flagged() {
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    let other = mh - ISOTOPE / 2.0;
    let run = synthetic_run(&[(ml, el, 1e6, 120.0), (other, el, 2e6, 121.0)], 4.0, 50.0);
    let fit = fit_group(
        &run,
        &probe(&[ml, mh], &[el, el], 121.0),
        &FitParams::default(),
    )
    .unwrap();
    let h = &fit.channels[1];
    let status = classify_channel(
        h,
        0.0,
        fit.channels[0].amplitude,
        false,
        &ClassifyParams::default(),
    );
    assert_ne!(status, ChannelStatus::Matched, "{h:?}");
}

#[test]
fn qvalues_rank_targets_over_decoys() {
    let rows = vec![
        (10.0, false),
        (9.0, false),
        (8.0, true),
        (7.0, false),
        (1.0, true),
    ];
    let q = channel_qvalues(&rows, 1);
    assert!((q[0] - 0.5).abs() < 1e-12);
    let q4 = channel_qvalues(&rows, 4);
    assert!((q4[0] - 0.125).abs() < 1e-12);
    let w: Vec<(f64, f64)> = rows
        .iter()
        .map(|&(s, d)| (s, if d { 0.25 } else { 0.0 }))
        .collect();
    let qw = weighted_qvalues(&w);
    for (a, b) in qw.iter().zip(&q4) {
        assert!((a - b).abs() < 1e-12);
    }
    assert!(q[3] >= q[0]);
    assert_eq!(q.len(), 5);
}

#[test]
fn decoy_shifts_avoid_every_isotope() {
    let deltas = [0.0, 8.014199];
    let min_sep = decoy_min_sep(1200.0, 10.0);
    let all = decoy_shifts(&[0, 1], &deltas, min_sep, 0, 12);
    assert!(!all.is_empty());
    for s in &all {
        for m in [0, 1] {
            for d in deltas {
                for k in -3..=6 {
                    assert!(
                        (deltas[m] + s - d - k as f64 * ISOTOPE).abs() >= min_sep,
                        "{s}"
                    );
                }
            }
        }
    }
    assert!(!all
        .iter()
        .any(|s| (s + 7.0 * crate::decoys::PEPTIDE_MASS_SLOPE).abs() < 1e-9));
    let heavy_only = decoy_shifts(&[1], &deltas, min_sep, 3, 4);
    assert_eq!(heavy_only.len(), 4);
}

/// The base `LOWEST_OFFSET`, frozen so that the reference does not follow a later change.
const FROZEN_LOWEST: i32 = -2;

/// The base `HIGHEST_OFFSET`, frozen so that the reference does not follow a later change.
const FROZEN_HIGHEST: i32 = 5;

/// The base `READ_OFFSETS`, frozen so that the reference does not follow a later change.
const FROZEN_READ: [i32; 5] = [-1, 0, 1, 2, 3];

/// Envelope slots of the base `ChannelEnvelope`, from `FROZEN_LOWEST` to `FROZEN_HIGHEST`.
const BASE_SLOTS: usize = (FROZEN_HIGHEST - FROZEN_LOWEST + 1) as usize;

/// A verbatim copy of `ChannelEnvelope::new` at the commit that introduced the frozen tests, on
/// its 8-slot array, so that a later envelope type is held to the same bits.
fn frozen_envelope(
    light: &[f64],
    deuterium: u32,
    p_2h: f64,
    heavy: u32,
    p_heavy: f64,
) -> [f64; BASE_SLOTS] {
    let lower = |n: u32, p: f64| -> [f64; 3] {
        if n == 0 || p >= 1.0 {
            return [1.0, 0.0, 0.0];
        }
        let q = (1.0 - p).clamp(0.0, 1.0);
        let nf = n as f64;
        let p0 = p.powf(nf);
        let p1 = nf * q * p.powf(nf - 1.0);
        let p2 = if n >= 2 {
            nf * (nf - 1.0) / 2.0 * q * q * p.powf(nf - 2.0)
        } else {
            0.0
        };
        [p0, p1, p2]
    };
    let a = lower(deuterium, p_2h);
    let b = lower(heavy, p_heavy);
    let mut shift = [0.0; 3];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            if i + j < 3 {
                shift[i + j] += x * y;
            }
        }
    }
    let mut out = [0.0; BASE_SLOTS];
    for (k, &v) in light.iter().take((FROZEN_HIGHEST + 1) as usize).enumerate() {
        for (j, &s) in shift.iter().enumerate() {
            let idx = k as i32 - j as i32 - FROZEN_LOWEST;
            out[idx as usize] += v * s;
        }
    }
    let total: f64 = out.iter().sum();
    if total > 0.0 {
        for v in &mut out {
            *v /= total;
        }
    }
    out
}

/// A verbatim copy of the base `ChannelEnvelope::at` on the frozen 8-slot array.
fn frozen_at(envelope: &[f64; BASE_SLOTS], offset: i32) -> f64 {
    if (FROZEN_LOWEST..=FROZEN_HIGHEST).contains(&offset) {
        envelope[(offset - FROZEN_LOWEST) as usize]
    } else {
        0.0
    }
}

/// The frozen trace layout: trace m/z values, each channel's trace per read offset, and the
/// channel mix of every trace.
type FrozenTraces = (Vec<f64>, Vec<[usize; FROZEN_READ.len()]>, Vec<f64>);

/// A verbatim copy of the base `build_traces` on frozen envelopes: the trace m/z values, each
/// channel's trace per read offset and the channel mix of every trace.
fn frozen_build_traces(
    charge: u8,
    channel_mz: &[f64],
    envelopes: &[[f64; BASE_SLOTS]],
    tol_ppm: f64,
) -> FrozenTraces {
    let z = charge.max(1) as f64;
    let n_ch = channel_mz.len();
    let mut mz: Vec<f64> = Vec::new();
    let tol = |m: f64| m * tol_ppm * 1e-6;
    let mut own = vec![[0usize; FROZEN_READ.len()]; n_ch];
    for (c, &mc) in channel_mz.iter().enumerate() {
        for (k, &off) in FROZEN_READ.iter().enumerate() {
            let m = mc + off as f64 * ISOTOPE / z;
            let t = match mz.iter().position(|&x| (x - m).abs() <= tol(m)) {
                Some(t) => t,
                None => {
                    mz.push(m);
                    mz.len() - 1
                }
            };
            own[c][k] = t;
        }
    }
    let n_t = mz.len();
    let mut mix = vec![0.0; n_t * n_ch];
    for (t, &mt) in mz.iter().enumerate() {
        for (c, &mc) in channel_mz.iter().enumerate() {
            for off in FROZEN_LOWEST..=FROZEN_HIGHEST {
                let m = mc + off as f64 * ISOTOPE / z;
                if (m - mt).abs() <= tol(mt) {
                    mix[t * n_ch + c] += frozen_at(&envelopes[c], off);
                }
            }
        }
    }
    (mz, own, mix)
}

/// Light envelopes for the frozen comparisons: empty, a single peak, shorter and longer than
/// the 8 slots, and the envelopes the fit tests use.
fn frozen_lights() -> Vec<Vec<f64>> {
    vec![
        vec![],
        vec![1.0],
        vec![0.6, 0.3, 0.08, 0.02],
        vec![0.55, 0.3, 0.11, 0.04],
        vec![0.25, 0.30, 0.22, 0.12, 0.07, 0.04],
        vec![0.12, 0.2, 0.21, 0.17, 0.12, 0.08, 0.05, 0.03, 0.015, 0.01],
    ]
}

/// A channel's label: deuterium count, 2H enrichment, heavy-atom count, heavy enrichment.
type FrozenLabel = (u32, f64, u32, f64);

/// Labels for the frozen comparisons: unlabelled, partial and complete enrichment, single atoms
/// and zero enrichment.
const FROZEN_LABELS: [FrozenLabel; 10] = [
    (0, 1.0, 0, 1.0),
    (8, 0.96, 0, 1.0),
    (0, 1.0, 6, 0.99),
    (0, 1.0, 8, 0.99),
    (4, 0.96, 0, 1.0),
    (6, 0.99, 2, 0.99),
    (1, 0.5, 1, 0.5),
    (2, 0.9, 10, 0.97),
    (3, 0.0, 0, 1.0),
    (12, 1.0, 6, 1.0),
];

#[test]
fn new_envelope_matches_base_bit_for_bit() {
    for light in frozen_lights() {
        for &(d, p_2h, h, p_heavy) in &FROZEN_LABELS {
            let e = ChannelEnvelope::new(&light, d, p_2h, h, p_heavy);
            let f = frozen_envelope(&light, d, p_2h, h, p_heavy);
            for k in FROZEN_LOWEST..=FROZEN_HIGHEST {
                assert_eq!(
                    e.at(k).to_bits(),
                    f[(k - FROZEN_LOWEST) as usize].to_bits(),
                    "{light:?} {d} {p_2h} {h} {p_heavy} offset {k}"
                );
            }
            for k in [FROZEN_LOWEST - 1, FROZEN_HIGHEST + 1] {
                assert_eq!(e.at(k).to_bits(), frozen_at(&f, k).to_bits());
            }
        }
    }
}

/// A probe for the frozen trace comparison: channel m/z values, light envelope, channel labels.
type FrozenProbe = (Vec<f64>, Vec<f64>, Vec<FrozenLabel>);

/// The channels of the duplex, Lys4 and dimethyl fit tests, and a dimethyl triplex.
fn frozen_probes() -> Vec<FrozenProbe> {
    let light = vec![0.55, 0.3, 0.11, 0.04];
    let lys = vec![0.25, 0.30, 0.22, 0.12, 0.07, 0.04];
    vec![
        (
            vec![600.3, 600.3 + 8.014199 / 2.0],
            light.clone(),
            vec![(0, 1.0, 0, 1.0), (0, 1.0, 8, 0.99)],
        ),
        (
            vec![1200.4, 1200.4 + 4.025107 / 2.0],
            lys,
            vec![(0, 1.0, 0, 1.0), (4, 0.96, 0, 1.0)],
        ),
        (
            vec![700.0, 700.0 + (36.07567 - 28.0313) / 2.0],
            light.clone(),
            vec![(0, 1.0, 0, 1.0), (6, 0.99, 2, 0.99)],
        ),
        (
            vec![
                700.0,
                700.0 + (32.056407 - 28.0313) / 2.0,
                700.0 + (36.07567 - 28.0313) / 2.0,
            ],
            light,
            vec![(0, 1.0, 0, 1.0), (4, 0.99, 0, 1.0), (6, 0.99, 2, 0.99)],
        ),
    ]
}

/// Trace tolerances, in ppm, for the frozen trace comparison: below every near-coincidence of
/// the probes' isotopes, just above each one (Lys4 at 4.9 ppm, dimethyl intermediate at 8.3 ppm,
/// duplex at 10.5 ppm and dimethyl heavy at 12.5 ppm, at charge 1 or 2), the default and wide.
const FROZEN_TOLERANCES_PPM: [f64; 7] = [2.0, 6.0, 9.0, 10.0, 11.0, 13.0, 50.0];

#[test]
fn build_traces_matches_base_bit_for_bit() {
    for (mzs, light, labels) in frozen_probes() {
        let envs: Vec<ChannelEnvelope> = labels
            .iter()
            .map(|&(d, p, h, q)| ChannelEnvelope::new(&light, d, p, h, q))
            .collect();
        let frozen: Vec<[f64; BASE_SLOTS]> = labels
            .iter()
            .map(|&(d, p, h, q)| frozen_envelope(&light, d, p, h, q))
            .collect();
        for tol_ppm in FROZEN_TOLERANCES_PPM {
            for charge in [1u8, 2, 3] {
                let mut p = probe(&mzs, &envs, 100.0);
                p.charge = charge;
                let (mz, own, mix) = trace_layout(&p, tol_ppm);
                let (f_mz, f_own, f_mix) = frozen_build_traces(charge, &mzs, &frozen, tol_ppm);
                let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
                assert_eq!(bits(&mz), bits(&f_mz), "{mzs:?} z {charge} {tol_ppm} ppm");
                assert_eq!(own, f_own, "{mzs:?} z {charge} {tol_ppm} ppm");
                assert_eq!(bits(&mix), bits(&f_mix), "{mzs:?} z {charge} {tol_ppm} ppm");
            }
        }
    }
}

/// Feeds a group fit's base fields, named one by one, into an FNV-1a digest.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
fn digest_fit(h: u64, fit: Option<&GroupFit>) -> u64 {
    use model::hash::fnv1a64_extend;
    let f64_bytes = |v: f64| v.to_bits().to_le_bytes();
    let Some(fit) = fit else {
        return fnv1a64_extend(h, [0u8]);
    };
    let mut h = fnv1a64_extend(h, [1u8]);
    for v in [fit.t0, fit.w, fit.llr, fit.rt_z] {
        h = fnv1a64_extend(h, f64_bytes(v));
    }
    h = fnv1a64_extend(h, fit.n_points.to_le_bytes());
    for c in &fit.channels {
        let ChannelFit {
            amplitude,
            amplitude_se,
            quantity,
            quantity_se,
            llr,
            envelope_cos,
            coherence,
            m1_ratio,
            mass_err_ppm,
            apex_offset,
            trace_quantity,
            ..
        } = c;
        for v in [
            amplitude,
            amplitude_se,
            quantity,
            quantity_se,
            llr,
            envelope_cos,
            coherence,
            m1_ratio,
        ] {
            h = fnv1a64_extend(h, f64_bytes(*v));
        }
        h = match mass_err_ppm {
            Some(v) => fnv1a64_extend(fnv1a64_extend(h, [1u8]), f64_bytes(*v)),
            None => fnv1a64_extend(h, [0u8]),
        };
        for v in [apex_offset, trace_quantity] {
            h = fnv1a64_extend(h, f64_bytes(*v));
        }
    }
    h
}

/// The fit outputs of the duplex, Lys4 and dimethyl scenarios, digested at the commit that
/// introduced the frozen tests. A change to this value is a change to `--label` results.
#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
const FIT_GROUP_DIGEST: u64 = 0x14d4_6cd3_2fec_c24a;

#[cfg(all(target_os = "linux", target_arch = "x86_64"))]
#[test]
fn fit_group_digest_is_pinned() {
    let params = FitParams::default();
    let mut h = model::hash::FNV1A64_OFFSET;
    let light = [0.55, 0.3, 0.11, 0.04];
    let el = ChannelEnvelope::new(&light, 0, 1.0, 0, 1.0);

    let eh = ChannelEnvelope::new(&light, 0, 1.0, 8, 0.99);
    let ml = 600.3;
    let mh = ml + 8.014199 / 2.0;
    for ratio in [1.0, 0.25, 0.05] {
        let run = synthetic_run(
            &[(ml, el, 1e6, 120.0), (mh, eh, 1e6 * ratio, 120.0)],
            4.0,
            50.0,
        );
        let fit = fit_group(&run, &probe(&[ml, mh], &[el, eh], 121.0), &params);
        h = digest_fit(h, fit.as_ref());
    }

    let lys = [0.25, 0.30, 0.22, 0.12, 0.07, 0.04];
    let ll = ChannelEnvelope::new(&lys, 0, 1.0, 0, 1.0);
    let em = ChannelEnvelope::new(&lys, 4, 0.96, 0, 1.0);
    let ml = 1200.4;
    let mm = ml + 4.025107 / 2.0;
    for ratio in [1.0, 0.2, 0.05] {
        let run = synthetic_run(
            &[(ml, ll, 1e6, 100.0), (mm, em, 1e6 * ratio, 100.0)],
            4.0,
            50.0,
        );
        let fit = fit_group(&run, &probe(&[ml, mm], &[ll, em], 100.0), &params);
        h = digest_fit(h, fit.as_ref());
    }

    let ed = ChannelEnvelope::new(&light, 6, 0.99, 2, 0.99);
    let ml = 700.0;
    let mh = ml + (36.07567 - 28.0313) / 2.0;
    let run = synthetic_run(&[(ml, el, 1e6, 120.0), (mh, ed, 5e5, 117.0)], 4.0, 50.0);
    let mut alone = probe(&[ml, mh], &[el, ed], 120.0);
    alone.free = vec![true, false];
    let a0 = fit_group(&run, &alone, &params);
    h = digest_fit(h, a0.as_ref());
    alone.free = vec![false, true];
    let a1 = fit_group(&run, &alone, &params);
    h = digest_fit(h, a1.as_ref());
    let (Some(a0), Some(a1)) = (a0, a1) else {
        panic!("the single-channel dimethyl fits failed");
    };
    let mut p = probe(&[ml, mh], &[el, ed], 120.0);
    p.rt_shift = learn_rt_shifts(&[(1, a1.t0 - a0.t0)], 2, 1);
    h = digest_fit(h, fit_group(&run, &p, &params).as_ref());

    assert_eq!(h, FIT_GROUP_DIGEST, "fit_group digest {h:#018x}");
}

#[test]
fn missing_atom_shares_are_the_binomial_lower_isotopologues() {
    let [p0, p1, p2] = missing_atom_shares(4, 0.99, 0, 0.99);
    assert!((p0 - 0.99f64.powi(4)).abs() < 1e-12);
    assert!((p1 - 4.0 * 0.01 * 0.99f64.powi(3)).abs() < 1e-12);
    assert!((p2 - 6.0 * 1e-4 * 0.99f64.powi(2)).abs() < 1e-12);
    assert_eq!(missing_atom_shares(0, 0.5, 0, 0.5), [1.0, 0.0, 0.0]);
    let left_out = |s: [f64; 3]| 1.0 - s.iter().sum::<f64>();
    assert!(left_out(missing_atom_shares(12, 0.99, 0, 0.99)) < 1e-3);
    assert!(left_out(missing_atom_shares(12, 0.90, 0, 0.99)) > 0.1);
    let mixed = missing_atom_shares(4, 0.98, 6, 0.99);
    let d = missing_atom_shares(4, 0.98, 0, 0.99);
    let c = missing_atom_shares(0, 0.98, 6, 0.99);
    assert!((mixed[1] - (d[0] * c[1] + d[1] * c[0])).abs() < 1e-12);
}
