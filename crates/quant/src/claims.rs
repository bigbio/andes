use model::stats::quantile_sorted;

pub const SEARCH_PPM: f64 = 20.0;
pub const SEARCH_S: f64 = 60.0;
pub const MIN_PAIRS: usize = 30;
const ONE_SD_QUANTILE: f64 = 0.6827;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Probe {
    pub precursor: u32,
    pub charge: u8,
    pub mass: f64,
    pub t0: f64,
    pub w: f64,
    pub identified: bool,
    pub peptide: u32,
    pub mass_err_ppm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Windows {
    pub ppm: f64,
    pub seconds: f64,
    pub sd_ppm: f64,
    pub sd_s: f64,
    pub pairs: usize,
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Claim {
    pub claimant: Option<u32>,
    pub others: [Option<u32>; 2],
    pub dt_s: Option<f32>,
    pub min_abs_dt_s: Option<f32>,
    pub identified: bool,
    pub co_apex: bool,
    pub n: u16,
    pub n_co_apex: u16,
    pub n_identified_co_apex: u16,
    /// Other known ions with an isotope peak on the probe's used traces (`crate::overlap`).
    pub overlap_n: u16,
    /// The largest height ratio of such a peak to the probe's own height on that trace.
    pub overlap_share: f32,
}

impl Claim {
    pub fn claimants(&self) -> impl Iterator<Item = u32> + '_ {
        self.claimant
            .into_iter()
            .chain(self.others.iter().flatten().copied())
    }
}

fn robust_sd(x: &mut [f64], clip: f64) -> f64 {
    x.sort_by(f64::total_cmp);
    let median = quantile_sorted(x, 0.5, false);
    let mut dev: Vec<f64> = x.iter().map(|v| (v - median).abs()).collect();
    dev.sort_by(f64::total_cmp);
    let v = quantile_sorted(&dev, ONE_SD_QUANTILE, false);
    if v > 0.0 {
        return v;
    }
    let ms = dev.iter().map(|d| d.min(clip).powi(2)).sum::<f64>() / dev.len() as f64;
    ms.sqrt()
}

pub fn learn_windows(probes: &[Probe]) -> Option<Windows> {
    let fitted = |p: &Probe| p.mass.is_finite() && p.t0.is_finite() && p.w.is_finite();
    let mut by_peptide: std::collections::HashMap<u32, Vec<&Probe>> = Default::default();
    for p in probes
        .iter()
        .filter(|p| p.identified && fitted(p) && p.mass_err_ppm.is_finite())
    {
        by_peptide.entry(p.peptide).or_default().push(p);
    }
    let (mut de, mut dt) = (Vec::new(), Vec::new());
    for group in by_peptide.values() {
        for (i, a) in group.iter().enumerate() {
            for b in &group[i + 1..] {
                let (lo, hi) = if a.charge <= b.charge { (a, b) } else { (b, a) };
                if lo.charge == hi.charge {
                    continue;
                }
                de.push(lo.mass_err_ppm - hi.mass_err_ppm);
                dt.push(lo.t0 - hi.t0);
            }
        }
    }
    let pairs = de.len();
    if pairs < MIN_PAIRS {
        return None;
    }
    let sd_ppm = robust_sd(&mut de, SEARCH_PPM);
    let sd_s = robust_sd(&mut dt, SEARCH_S);
    if !(sd_ppm > 0.0 && sd_s > 0.0) {
        return None;
    }
    let order = sorted_by_mass(probes);
    let (mut anchors, mut outer) = (0usize, 0usize);
    for me in probes.iter().filter(|p| p.identified && fitted(p)) {
        anchors += 1;
        let tol = me.mass * SEARCH_PPM * 1e-6;
        let lo = order
            .partition_point(|&j| (probes[j].charge, probes[j].mass) < (me.charge, me.mass - tol));
        for &j in &order[lo..] {
            let p = &probes[j];
            if p.charge != me.charge || p.mass > me.mass + tol {
                break;
            }
            let dt = (p.t0 - me.t0).abs();
            if p.precursor == me.precursor || dt > SEARCH_S {
                continue;
            }
            let dppm = ((p.mass - me.mass) / me.mass * 1e6).abs();
            if dppm > SEARCH_PPM {
                continue;
            }
            if dppm > SEARCH_PPM / 2.0 || dt > SEARCH_S / 2.0 {
                outer += 1;
            }
        }
    }
    if anchors == 0 {
        return None;
    }
    let u = (outer as f64 + 1.0) / (anchors as f64 * 3.0 * SEARCH_PPM * SEARCH_S);
    let f0 = 1.0 / (2.0 * std::f64::consts::PI * sd_ppm * sd_s);
    let l = (2.0 * (f0 / u).ln()).max(0.0).sqrt();
    Some(Windows {
        ppm: (l * sd_ppm).min(SEARCH_PPM),
        seconds: (l * sd_s).min(SEARCH_S),
        sd_ppm,
        sd_s,
        pairs,
    })
}

fn sorted_by_mass(probes: &[Probe]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..probes.len())
        .filter(|&i| {
            let p = &probes[i];
            p.mass.is_finite() && p.t0.is_finite() && p.w.is_finite()
        })
        .collect();
    order.sort_unstable_by(|&a, &b| {
        (probes[a].charge, probes[a].mass)
            .partial_cmp(&(probes[b].charge, probes[b].mass))
            .expect("finite masses")
    });
    order
}

pub fn assign(probes: &[Probe], rows: &[usize], windows: Option<Windows>) -> Vec<Claim> {
    let Some(win) = windows else {
        return vec![Claim::default(); rows.len()];
    };
    let order = sorted_by_mass(probes);
    rows.iter()
        .map(|&i| {
            let me = &probes[i];
            if !(me.mass.is_finite() && me.t0.is_finite() && me.w.is_finite()) {
                return Claim::default();
            }
            let tol = me.mass * win.ppm * 1e-6;
            let lo = order.partition_point(|&j| {
                (probes[j].charge, probes[j].mass) < (me.charge, me.mass - tol)
            });
            let mut claim = Claim::default();
            let mut best: Vec<(bool, f64, u32, usize)> = Vec::with_capacity(4);
            let mut min_dt = f64::INFINITY;
            for &j in &order[lo..] {
                let p = &probes[j];
                if p.charge != me.charge || p.mass > me.mass + tol {
                    break;
                }
                let dt = p.t0 - me.t0;
                if p.precursor == me.precursor || dt.abs() > win.seconds {
                    continue;
                }
                claim.n = claim.n.saturating_add(1);
                min_dt = min_dt.min(dt.abs());
                if dt.abs() <= me.w + p.w {
                    claim.n_co_apex = claim.n_co_apex.saturating_add(1);
                    claim.n_identified_co_apex += u16::from(p.identified);
                }
                best.push((p.identified, dt.abs(), p.precursor, j));
                best.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)));
                best.truncate(3);
            }
            if let Some(&(identified, _, id, at)) = best.first() {
                let p = &probes[at];
                let dt = p.t0 - me.t0;
                claim.claimant = Some(id);
                claim.others = [best.get(1).map(|b| b.2), best.get(2).map(|b| b.2)];
                claim.dt_s = Some(dt as f32);
                claim.min_abs_dt_s = Some(min_dt as f32);
                claim.identified = identified;
                claim.co_apex = dt.abs() <= me.w + p.w;
            }
            claim
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn probe(precursor: u32, mass: f64, t0: f64, identified: bool) -> Probe {
        Probe {
            precursor,
            charge: 2,
            mass,
            t0,
            w: 4.0,
            identified,
            peptide: precursor,
            mass_err_ppm: 0.0,
        }
    }

    fn windows() -> Option<Windows> {
        Some(Windows {
            ppm: 2.0,
            seconds: 60.0,
            sd_ppm: 1.0,
            sd_s: 1.0,
            pairs: 100,
        })
    }

    #[test]
    fn co_apex_identified_claimant_is_best() {
        let probes = [
            probe(0, 1000.0, 100.0, false),
            probe(1, 1000.0 + 1.0e-3, 130.0, true),
            probe(2, 1000.0 + 1.0e-3, 102.0, false),
            probe(3, 1000.0 + 0.1, 100.0, true),
        ];
        let c = assign(&probes, &[0], windows());
        assert_eq!(c[0].claimant, Some(1));
        assert_eq!(c[0].others, [Some(2), None]);
        assert_eq!(c[0].n, 2);
        assert_eq!(c[0].n_co_apex, 1);
        assert_eq!(c[0].n_identified_co_apex, 0);
        assert!(c[0].identified && !c[0].co_apex);
        assert_eq!(c[0].dt_s, Some(30.0));
        assert_eq!(c[0].min_abs_dt_s, Some(2.0));
        assert_eq!(c[0].claimants().collect::<Vec<_>>(), [1, 2]);
    }

    #[test]
    fn nearest_apex_among_equals_and_window() {
        let probes = [
            probe(0, 1000.0, 100.0, false),
            probe(1, 1000.0, 105.0, false),
            probe(2, 1000.0, 99.0, false),
            probe(3, 1000.0, 400.0, true),
        ];
        let c = assign(&probes, &[0], windows());
        assert_eq!(c[0].claimant, Some(2));
        assert!(c[0].co_apex && !c[0].identified);
        assert_eq!(c[0].n, 2);
        assert_eq!(c[0].n_co_apex, 2);
    }

    #[test]
    fn the_windows_set_the_claimants() {
        let probes = [
            probe(0, 1000.0, 100.0, false),
            probe(1, 1000.0 * (1.0 + 3.0e-6), 100.0, true),
            probe(2, 1000.0, 108.0, true),
        ];
        let narrow = Windows {
            ppm: 1.0,
            seconds: 5.0,
            ..windows().unwrap()
        };
        assert_eq!(assign(&probes, &[0], Some(narrow))[0], Claim::default());
        let wide = Windows {
            ppm: 4.0,
            seconds: 10.0,
            ..narrow
        };
        assert_eq!(assign(&probes, &[0], Some(wide))[0].n, 2);
        assert_eq!(assign(&probes, &[0], None)[0], Claim::default());
    }

    #[test]
    fn charge_mass_and_self_are_excluded() {
        let mut other_charge = probe(1, 1000.0, 100.0, true);
        other_charge.charge = 3;
        let probes = [
            probe(0, 1000.0, 100.0, false),
            other_charge,
            probe(2, 1000.0 * (1.0 + 3.0e-6), 100.0, true),
        ];
        let c = assign(&probes, &[0], windows());
        assert_eq!(c[0], Claim::default());
    }

    #[test]
    fn unfitted_probes_take_no_part() {
        let mut nan = probe(1, 1000.0, f64::NAN, true);
        nan.w = f64::NAN;
        let probes = [probe(0, 1000.0, 100.0, false), nan];
        assert_eq!(
            assign(&probes, &[0, 1], windows()),
            vec![Claim::default(); 2]
        );
    }

    fn run_probes(n: usize) -> Vec<Probe> {
        let mut out = Vec::new();
        let mut state = 12345u64;
        let mut next = move || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for k in 0..n {
            let t = 100.0 + 5000.0 * next();
            let m = 800.0 + 1500.0 * next();
            let (e1, e2) = (next() - 0.5, next() - 0.5);
            let (d1, d2) = (next() - 0.5, next() - 0.5);
            for (c, e, d, z) in [(0u32, e1, d1, 2u8), (1, e2, d2, 3)] {
                out.push(Probe {
                    precursor: (2 * k) as u32 + c,
                    charge: z,
                    mass: m * f64::from(z) / 2.0 + m * 1e-6 * e,
                    t0: t + d,
                    w: 4.0,
                    identified: true,
                    peptide: k as u32,
                    mass_err_ppm: e,
                });
            }
        }
        out
    }

    #[test]
    fn windows_follow_the_same_compound_spread() {
        let w = learn_windows(&run_probes(400)).expect("enough pairs");
        assert!(w.sd_ppm > 0.2 && w.sd_ppm < 0.6, "{w:?}");
        assert!(w.sd_s > 0.2 && w.sd_s < 0.6, "{w:?}");
        assert!(w.ppm > 3.0 * w.sd_ppm && w.ppm <= SEARCH_PPM, "{w:?}");
        assert!(w.seconds > 3.0 * w.sd_s && w.seconds <= SEARCH_S, "{w:?}");
        assert_eq!(w.pairs, 400);
        let mut loose = run_probes(400);
        for p in &mut loose {
            p.mass_err_ppm *= 2.0;
        }
        let w2 = learn_windows(&loose).expect("enough pairs");
        assert!(w2.sd_ppm > 1.5 * w.sd_ppm && w2.ppm > w.ppm, "{w2:?} {w:?}");
    }

    #[test]
    fn a_run_without_pairs_has_no_windows() {
        let probes: Vec<Probe> = (0..40)
            .map(|i| probe(i, 1000.0 + f64::from(i), 100.0, true))
            .collect();
        assert_eq!(learn_windows(&probes), None);
    }

    #[test]
    fn exact_agreement_gives_a_root_mean_square_spread() {
        let mut x = vec![0.0; 80];
        x.extend([3.0, -3.0, 6.0]);
        let sd = robust_sd(&mut x, 60.0);
        assert!((sd - ((9.0 + 9.0 + 36.0) / 83.0f64).sqrt()).abs() < 1e-12);
    }
}
