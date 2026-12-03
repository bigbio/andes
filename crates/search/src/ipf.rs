use model::mass::{H2O, PROTON};
use model::modification::{ModLocation, Modification};
use model::peptide::Peptide;

pub const MAX_PLACEMENTS: usize = 1024;

pub fn placements_with(
    peptide: &Peptide,
    declared: &[&'static Modification],
) -> (Vec<Peptide>, bool) {
    let n = peptide.residues.len();
    let movable: Vec<&'static Modification> = peptide
        .residues
        .iter()
        .filter_map(|a| a.mod_.filter(|m| is_movable(m)))
        .collect();
    if movable.is_empty() {
        return (vec![peptide.clone()], false);
    }
    let base: Vec<_> = peptide
        .residues
        .iter()
        .map(|a| {
            let mut a = a.clone();
            if a.mod_.is_some_and(is_movable) {
                a.mod_ = None;
            }
            a
        })
        .collect();
    let free: Vec<usize> = (0..n).filter(|&i| base[i].mod_.is_none()).collect();
    let sites: Vec<Vec<(usize, &'static Modification)>> = movable
        .iter()
        .map(|&m| {
            free.iter()
                .filter_map(|&i| {
                    let r = base[i].residue;
                    if m.applies_to(r, ModLocation::Anywhere) {
                        return Some((i, m));
                    }
                    declared
                        .iter()
                        .copied()
                        .find(|d| {
                            is_movable(d)
                                && d.name == m.name
                                && (d.mass_delta - m.mass_delta).abs() < 1e-6
                                && d.applies_to(r, ModLocation::Anywhere)
                        })
                        .map(|d| (i, d))
                })
                .collect()
        })
        .collect();
    let same_sites = |a: &[(usize, &'static Modification)],
                      b: &[(usize, &'static Modification)]| {
        a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(x, y)| x.0 == y.0 && std::ptr::eq(x.1, y.1))
    };
    let same_as_prev: Vec<bool> = (0..sites.len())
        .map(|k| k > 0 && same_sites(&sites[k], &sites[k - 1]))
        .collect();
    let input_sites: Vec<usize> = (0..n)
        .filter(|&i| peptide.residues[i].mod_.is_some_and(is_movable))
        .collect();
    let run = |max_displacement: usize| {
        let mut e = Enum {
            sites: &sites,
            same_as_prev: &same_as_prev,
            base: &base,
            peptide,
            input_sites: &input_sites,
            max_displacement,
            chosen: movable.iter().map(|&m| (usize::MAX, m)).collect(),
            seen: std::collections::HashSet::new(),
            out: Vec::new(),
            truncated: false,
        };
        e.rec(0, 0);
        (e.out, e.truncated)
    };
    let (mut out, truncated) = run(usize::MAX);
    if truncated {
        let widest = n * movable.len();
        out = Vec::new();
        for d in 0..=widest {
            let (o, cut) = run(d);
            if cut {
                break;
            }
            out = o;
        }
    }
    if !out.iter().any(|p| same_form(p, peptide)) {
        out.push(peptide.clone());
    }
    (out, truncated)
}

struct Enum<'a> {
    sites: &'a [Vec<(usize, &'static Modification)>],
    same_as_prev: &'a [bool],
    base: &'a [model::amino_acid::AminoAcid],
    peptide: &'a Peptide,
    input_sites: &'a [usize],
    max_displacement: usize,
    chosen: Vec<(usize, &'static Modification)>,
    seen: std::collections::HashSet<Vec<(usize, u64)>>,
    out: Vec<Peptide>,
    truncated: bool,
}

impl Enum<'_> {
    fn rec(&mut self, k: usize, displacement: usize) {
        if self.out.len() >= MAX_PLACEMENTS {
            self.truncated = true;
            return;
        }
        if k == self.sites.len() {
            let mut key: Vec<(usize, u64)> = self
                .chosen
                .iter()
                .map(|&(s, m)| (s, m.mass_delta.to_bits()))
                .collect();
            key.sort_unstable();
            if self.seen.insert(key) {
                let mut res = self.base.to_vec();
                for &(s, m) in &self.chosen {
                    res[s].mod_ = Some(m);
                }
                let mut p = Peptide::new(res, self.peptide.pre, self.peptide.post);
                p.charge = self.peptide.charge;
                self.out.push(p);
            }
            return;
        }
        for &(s, m) in &self.sites[k] {
            if self.chosen[..k].iter().any(|c| c.0 == s)
                || (self.same_as_prev[k] && s < self.chosen[k - 1].0)
            {
                continue;
            }
            let d = displacement + s.abs_diff(self.input_sites[k]);
            if d > self.max_displacement {
                continue;
            }
            self.chosen[k] = (s, m);
            self.rec(k + 1, d);
        }
        self.chosen[k].0 = usize::MAX;
    }
}

fn is_movable(m: &Modification) -> bool {
    !m.fixed && m.location == ModLocation::Anywhere && m.annotated_site_mass.is_none()
}

pub fn same_form(a: &Peptide, b: &Peptide) -> bool {
    a.residues.len() == b.residues.len()
        && a.residues.iter().zip(&b.residues).all(|(x, y)| {
            x.residue == y.residue
                && x.mod_.map(|m| m.mass_delta.to_bits()) == y.mod_.map(|m| m.mass_delta.to_bits())
        })
}

pub fn modified_sites(p: &Peptide) -> Vec<usize> {
    p.residues
        .iter()
        .enumerate()
        .filter(|(_, a)| a.mod_.is_some_and(is_movable))
        .map(|(i, _)| i)
        .collect()
}

#[derive(Debug, Clone, PartialEq)]
pub struct SiteIon {
    pub mz: f64,
    pub kind: u8,
    pub number: u16,
    pub forms: Vec<u32>,
}

fn by_ions(p: &Peptide, precursor_charge: u8, mut emit: impl FnMut(f64, u8, u16)) {
    let n = p.residues.len();
    if n < 2 {
        return;
    }
    let losses_at = |i: usize| -> &[f64] {
        p.residues[i]
            .mod_
            .filter(|m| !m.fixed)
            .map_or(&[][..], |m| &m.neutral_losses[..])
    };
    fn add(set: &mut Vec<f64>, losses: &[f64]) {
        for &l in losses {
            if !set.iter().any(|x| (x - l).abs() < 1e-6) {
                set.push(l);
            }
        }
    }
    let mut y_losses: Vec<Vec<f64>> = vec![Vec::new(); n];
    for i in (0..n - 1).rev() {
        let mut s = y_losses[i + 1].clone();
        add(&mut s, losses_at(i + 1));
        y_losses[i] = s;
    }
    let mut emit_all = |m: f64, kind: u8, num: u16, losses: &[f64]| {
        for shift in std::iter::once(0.0).chain(losses.iter().map(|l| -l)) {
            emit(m + shift, kind, num);
            if precursor_charge >= 3 {
                emit((m + shift + PROTON) / 2.0, kind, num);
            }
        }
    };
    let total: f64 = p
        .residues
        .iter()
        .map(|a| a.mass + a.mod_.map_or(0.0, |m| m.mass_delta))
        .sum();
    let mut prefix = 0.0;
    let mut b_losses: Vec<f64> = Vec::new();
    for (i, (a, y_loss)) in p.residues.iter().zip(&y_losses).take(n - 1).enumerate() {
        prefix += a.mass + a.mod_.map_or(0.0, |m| m.mass_delta);
        add(&mut b_losses, losses_at(i));
        emit_all(prefix + PROTON, b'b', (i + 1) as u16, &b_losses);
        emit_all(
            total - prefix + H2O + PROTON,
            b'y',
            (n - i - 1) as u16,
            y_loss,
        );
    }
}

pub fn site_ions(
    forms: &[Peptide],
    precursor_charge: u8,
    tol_da: impl Fn(f64) -> f64,
) -> Vec<SiteIon> {
    let mut all: Vec<(f64, u8, u16, u32)> = Vec::new();
    for (f, p) in forms.iter().enumerate() {
        by_ions(p, precursor_charge, |mz, k, num| {
            all.push((mz, k, num, f as u32))
        });
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out: Vec<SiteIon> = Vec::new();
    for (mz, kind, number, f) in all {
        match out.last_mut() {
            Some(last) if mz - last.mz <= tol_da(mz) => {
                if !last.forms.contains(&f) {
                    last.forms.push(f);
                }
            }
            _ => out.push(SiteIon {
                mz,
                kind,
                number,
                forms: vec![f],
            }),
        }
    }
    let n = forms.len();
    out.retain(|ion| ion.forms.len() < n);
    out
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct FormSet(Box<[u64]>);

impl FormSet {
    pub fn from_indices(n_forms: usize, idx: &[u32]) -> Self {
        let mut w = vec![0u64; n_forms.div_ceil(64)];
        for &i in idx {
            w[i as usize / 64] |= 1 << (i % 64);
        }
        FormSet(w.into_boxed_slice())
    }
    pub fn contains(&self, i: u32) -> bool {
        self.0
            .get(i as usize / 64)
            .is_some_and(|w| w & (1 << (i % 64)) != 0)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct IonMatch {
    pub forms: FormSet,
    pub tier: Option<u8>,
    /// Co-elution of the ion's trace with its peak group (Pearson correlation), `None` for
    /// single-scan evidence or an ion without a peak at the peak group's centre.
    pub coelution: Option<f32>,
    /// The ion's highest trace value next to the peak group's centre over the profile's,
    /// `None` for single-scan evidence.
    pub height: Option<f32>,
}

impl IonMatch {
    /// Whether the ion has a peak: an intensity tier, or a peak at the peak group's centre.
    pub fn matched(&self) -> bool {
        self.tier.is_some() || self.coelution.is_some()
    }
}

#[derive(Debug, Clone, Default)]
pub struct IpfEvidence {
    pub forms: Vec<Vec<u16>>,
    pub mods: Vec<Vec<&'static Modification>>,
    pub observed: u32,
    pub truncated: bool,
    pub ions: Vec<IonMatch>,
    pub form_scores: Vec<f32>,
}

pub const TIERS: u8 = 4;

pub fn peak_tiers(peaks: &[(f64, f32)]) -> Vec<u8> {
    let mut order: Vec<usize> = (0..peaks.len()).collect();
    order.sort_by(|&a, &b| peaks[b].1.total_cmp(&peaks[a].1));
    let mut tier = vec![0u8; peaks.len()];
    let n = peaks.len().max(1);
    for (rank, &i) in order.iter().enumerate() {
        tier[i] = ((rank * TIERS as usize) / n) as u8;
    }
    tier
}

fn match_tier(peaks: &[(f64, f32)], tiers: &[u8], mz: f64, tol: f64) -> Option<u8> {
    let i = peaks.partition_point(|p| p.0 < mz - tol);
    peaks[i..]
        .iter()
        .zip(&tiers[i..])
        .take_while(|(p, _)| p.0 <= mz + tol)
        .map(|(_, &t)| t)
        .min()
}

pub fn psm_evidence(
    peaks: &[(f64, f32)],
    tiers: &[u8],
    peptide: &Peptide,
    precursor_charge: u8,
    tol_da: impl Fn(f64) -> f64 + Copy,
    declared: &[&'static Modification],
    score: Option<&dyn Fn(&Peptide) -> f32>,
) -> Option<IpfEvidence> {
    let (forms, truncated) = placements_with(peptide, declared);
    if forms.len() < 2 {
        return None;
    }
    let observed = forms.iter().position(|p| same_form(p, peptide))? as u32;
    let ions = site_ions(&forms, precursor_charge, tol_da)
        .iter()
        .map(|ion| IonMatch {
            forms: FormSet::from_indices(forms.len(), &ion.forms),
            tier: match_tier(peaks, tiers, ion.mz, tol_da(ion.mz)),
            coelution: None,
            height: None,
        })
        .collect();
    Some(IpfEvidence {
        form_scores: score.map_or_else(Vec::new, |s| forms.iter().map(s).collect()),
        forms: forms
            .iter()
            .map(|p| modified_sites(p).into_iter().map(|i| i as u16).collect())
            .collect(),
        mods: forms
            .iter()
            .map(|p| {
                modified_sites(p)
                    .into_iter()
                    .filter_map(|i| p.residues[i].mod_)
                    .collect()
            })
            .collect(),
        observed,
        truncated,
        ions,
    })
}

/// The highest peak of `peaks` within `tol` of `mz`, 0 without one.
fn peak_height(peaks: &[(f64, f32)], mz: f64, tol: f64) -> f64 {
    let i = peaks.partition_point(|p| p.0 < mz - tol);
    peaks[i..]
        .iter()
        .take_while(|p| p.0 <= mz + tol)
        .fold(0.0, |m, p| f64::max(m, p.1 as f64))
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        sab += (x - ma) * (y - mb);
        saa += (x - ma) * (x - ma);
        sbb += (y - mb) * (y - mb);
    }
    if saa <= 0.0 || sbb <= 0.0 {
        0.0
    } else {
        sab / (saa * sbb).sqrt()
    }
}

/// The fewest scans [`peak_group_evidence`] correlates traces over: a Pearson correlation of
/// fewer points does not measure co-elution.
pub const MIN_PEAK_GROUP_SCANS: usize = 3;

/// [`psm_evidence`] over a DIA peak group instead of one spectrum.
///
/// `scans` are the peaks of the MS2 scans of the PSM's isolation window around its own scan,
/// in retention-time order, with the PSM's scan at `centre`. The peak group's profile is the
/// summed trace of the observed peptidoform's fragment ions that every placement shares (a
/// trace holds an ion's highest peak within tolerance in each scan). A site ion without a peak
/// in the PSM's scan or its two neighbours is unmatched; a matched ion's `coelution` is the
/// Pearson correlation of its trace with the profile, which the ion PEP model maps to a PEP
/// ([`IonPepModel::fit_labelled`]). `None` as for [`psm_evidence`], or with fewer than three
/// scans.
pub fn peak_group_evidence(
    scans: &[&[(f64, f32)]],
    centre: usize,
    peptide: &Peptide,
    precursor_charge: u8,
    tol_da: impl Fn(f64) -> f64 + Copy,
    declared: &[&'static Modification],
    score: Option<&dyn Fn(&Peptide) -> f32>,
) -> Option<IpfEvidence> {
    if scans.len() < MIN_PEAK_GROUP_SCANS || centre >= scans.len() {
        return None;
    }
    let (forms, truncated) = placements_with(peptide, declared);
    if forms.len() < 2 {
        return None;
    }
    let observed = forms.iter().position(|p| same_form(p, peptide))? as u32;
    let site = site_ions(&forms, precursor_charge, tol_da);
    let mut shared: Vec<f64> = Vec::new();
    by_ions(peptide, precursor_charge, |mz, _, _| {
        if !site.iter().any(|s| (s.mz - mz).abs() <= tol_da(s.mz) + tol_da(mz)) {
            shared.push(mz);
        }
    });
    let trace = |mz: f64| -> Vec<f64> {
        scans
            .iter()
            .map(|peaks| peak_height(peaks, mz, tol_da(mz)))
            .collect()
    };
    let mut profile = vec![0.0f64; scans.len()];
    for &mz in &shared {
        for (p, h) in profile.iter_mut().zip(trace(mz)) {
            *p += h;
        }
    }
    let near = centre.saturating_sub(1)..(centre + 2).min(scans.len());
    let top = |t: &[f64]| t[near.clone()].iter().copied().fold(0.0, f64::max);
    let profile_top = top(&profile);
    let ions = site
        .iter()
        .map(|ion| {
            let t = trace(ion.mz);
            let coelution = t[near.clone()]
                .iter()
                .any(|&h| h > 0.0)
                .then(|| pearson(&t, &profile) as f32);
            IonMatch {
                forms: FormSet::from_indices(forms.len(), &ion.forms),
                tier: None,
                coelution,
                height: (profile_top > 0.0).then(|| (top(&t) / profile_top) as f32),
            }
        })
        .collect();
    Some(IpfEvidence {
        form_scores: score.map_or_else(Vec::new, |s| forms.iter().map(s).collect()),
        forms: forms
            .iter()
            .map(|p| modified_sites(p).into_iter().map(|i| i as u16).collect())
            .collect(),
        mods: forms
            .iter()
            .map(|p| {
                modified_sites(p)
                    .into_iter()
                    .filter_map(|i| p.residues[i].mod_)
                    .collect()
            })
            .collect(),
        observed,
        truncated,
        ions,
    })
}

#[derive(Debug, Clone, PartialEq)]
pub struct IonPepModel {
    pub matched: [f64; TIERS as usize],
    pub unmatched: f64,
    /// The PEP of a matched peak-group ion by its co-elution: `(upper co-elution, PEP)` steps
    /// in increasing co-elution order, empty without peak-group evidence.
    pub coelution: Vec<(f32, f64)>,
}

impl IonPepModel {
    pub fn fit<'a>(evidence: impl IntoIterator<Item = &'a IpfEvidence>) -> Self {
        Self::fit_labelled(evidence.into_iter().map(|e| (e, e.observed)))
    }

    /// Fits the ion PEP of single-spectrum ions by intensity tier and of peak-group ions by
    /// co-elution, from site ions labelled by whether they belong to the placement `label`.
    /// The co-elution PEP is an isotonic (pool adjacent violators) fit of how often an ion is
    /// the label's at each co-elution, so it needs no bins and falls as co-elution rises.
    pub fn fit_labelled<'a>(evidence: impl IntoIterator<Item = (&'a IpfEvidence, u32)>) -> Self {
        let bins = TIERS as usize + 1;
        let bin = |t: Option<u8>| t.map_or(bins - 1, |x| x as usize);
        let (mut own, mut other) = (vec![1.0f64; bins], vec![1.0f64; bins]);
        let mut by_coelution: Vec<(f32, bool)> = Vec::new();
        for (e, label) in evidence {
            for ion in &e.ions {
                let is_own = ion.forms.contains(label);
                match ion.coelution {
                    Some(c) => by_coelution.push((c, is_own)),
                    None if is_own => own[bin(ion.tier)] += 1.0,
                    None => other[bin(ion.tier)] += 1.0,
                }
            }
        }
        let n_coel_own = by_coelution.iter().filter(|c| c.1).count() as f64;
        let n_coel_other = by_coelution.len() as f64 - n_coel_own;
        let (so, sx): (f64, f64) = (
            own.iter().sum::<f64>() + n_coel_own,
            other.iter().sum::<f64>() + n_coel_other,
        );
        let pep_of_lr = |lr: f64| (1.0 / (1.0 + lr)).clamp(1e-6, 1.0 - 1e-6);
        let pep = |k: usize| pep_of_lr((own[k] / so) / (other[k] / sx));
        let mut matched = [0.0; TIERS as usize];
        for (k, m) in matched.iter_mut().enumerate() {
            *m = pep(k);
        }
        for k in 1..matched.len() {
            matched[k] = matched[k].max(matched[k - 1]);
        }
        by_coelution.sort_by(|a, b| a.0.total_cmp(&b.0));
        let coelution = isotonic_steps(&by_coelution)
            .into_iter()
            .map(|(c, f)| {
                let f = f.clamp(1e-4, 1.0 - 1e-4);
                (c, pep_of_lr(f / (1.0 - f) * sx / so))
            })
            .collect();
        IonPepModel {
            matched,
            unmatched: pep(bins - 1),
            coelution,
        }
    }

    pub fn ion_pep(&self, ion: &IonMatch) -> f64 {
        match (ion.coelution, self.coelution.last()) {
            (Some(c), Some(&(_, top))) => {
                let k = self.coelution.partition_point(|s| s.0 < c);
                self.coelution.get(k).map_or(top, |s| s.1)
            }
            _ => ion
                .tier
                .map_or(self.unmatched, |t| self.matched[t as usize]),
        }
    }
}

/// The non-decreasing least-squares fit of the labels of `points` (sorted by value) as steps
/// `(largest value of the step, fitted share of true labels)`. Points with equal values are
/// pooled first, so the fit does not depend on their order.
fn isotonic_steps(points: &[(f32, bool)]) -> Vec<(f32, f64)> {
    let mut pooled: Vec<(f32, f64, f64)> = Vec::new();
    for &(c, y) in points {
        let y = if y { 1.0 } else { 0.0 };
        match pooled.last_mut() {
            Some(last) if last.0 == c => {
                last.1 += y;
                last.2 += 1.0;
            }
            _ => pooled.push((c, y, 1.0)),
        }
    }
    let mut steps: Vec<(f32, f64, f64)> = Vec::new();
    for (c, sum, n) in pooled {
        steps.push((c, sum / n, n));
        while let [.., (_, m0, n0), (c1, m1, n1)] = steps[..] {
            if m0 < m1 {
                break;
            }
            steps.pop();
            let k = steps.len() - 1;
            steps[k] = (c1, (m0 * n0 + m1 * n1) / (n0 + n1), n0 + n1);
        }
    }
    steps.into_iter().map(|(c, m, _)| (c, m)).collect()
}

#[derive(Debug, Clone, PartialEq)]
pub struct Localization {
    pub best: u32,
    pub forms: Vec<f64>,
    pub pep: f64,
    pub best_prob: f64,
}

pub const SEARCH_SCORE_WEIGHT: f64 = 0.237;

pub fn placement_prior(e: &IpfEvidence) -> Vec<f64> {
    let n = e.forms.len();
    if e.form_scores.len() != n || e.form_scores.iter().any(|s| !s.is_finite()) {
        return vec![1.0 / n as f64; n];
    }
    let m = e
        .form_scores
        .iter()
        .copied()
        .fold(f32::NEG_INFINITY, f32::max) as f64;
    let ex: Vec<f64> = e
        .form_scores
        .iter()
        .map(|&s| (SEARCH_SCORE_WEIGHT * (s as f64 - m)).exp())
        .collect();
    let sum: f64 = ex.iter().sum();
    ex.into_iter().map(|x| x / sum).collect()
}

pub fn localize(psm_pep: f64, e: &IpfEvidence, model: &IonPepModel) -> Localization {
    let post = log_posterior(
        psm_pep,
        &placement_prior(e),
        e.ions.iter().map(|ion| (model.ion_pep(ion), ion)),
        |ion, h| ion.forms.contains(h),
        0.0,
    );
    let best = (0..post.forms.len())
        .max_by(|&a, &b| {
            post.forms[a]
                .total_cmp(&post.forms[b])
                .then_with(|| e.forms[b].cmp(&e.forms[a]))
        })
        .unwrap_or(0);
    let total: f64 = post.forms.iter().sum();
    Localization {
        best: best as u32,
        pep: 1.0 - post.forms[best],
        best_prob: if total > 0.0 {
            post.forms[best] / total
        } else {
            0.0
        },
        forms: post.forms,
    }
}

pub fn evidence_posterior(e: &IpfEvidence, model: &IonPepModel) -> Posterior {
    let n = e.forms.len();
    log_posterior(
        0.0,
        &vec![1.0 / n as f64; n],
        e.ions.iter().map(|ion| (model.ion_pep(ion), ion)),
        |ion, h| ion.forms.contains(h),
        0.0,
    )
}

#[derive(Debug, Clone)]
pub struct Evidence {
    pub pep: f64,
    pub forms: Vec<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Posterior {
    pub forms: Vec<f64>,
    pub h0: f64,
}

pub fn posterior(psm_pep: f64, n_forms: usize, evidence: &[Evidence], epsilon: f64) -> Posterior {
    assert!(n_forms > 0, "a PSM has at least its own peptidoform");
    log_posterior(
        psm_pep,
        &vec![1.0 / n_forms as f64; n_forms],
        evidence.iter().map(|e| (e.pep, e)),
        |e, h| e.forms.contains(&h),
        epsilon,
    )
}

fn log_posterior<T>(
    psm_pep: f64,
    prior: &[f64],
    evidence: impl Iterator<Item = (f64, T)>,
    maps: impl Fn(&T, u32) -> bool,
    epsilon: f64,
) -> Posterior {
    let n_forms = prior.len();
    assert!(n_forms > 0, "a PSM has at least its own peptidoform");
    let clip = |e: f64| {
        if epsilon > 0.0 {
            e.clamp(epsilon, 1.0 - epsilon)
        } else {
            e
        }
    };
    let ln = |x: f64| if x > 0.0 { x.ln() } else { f64::NEG_INFINITY };
    let psm_pep = psm_pep.clamp(0.0, 1.0);
    let mut l: Vec<f64> = prior.iter().map(|p| ln((1.0 - psm_pep) * p)).collect();
    l.push(ln(psm_pep));
    for (pep, item) in evidence {
        let (for_, against) = (ln(clip(1.0 - pep)), ln(clip(pep)));
        for (h, lh) in l[..n_forms].iter_mut().enumerate() {
            *lh += if maps(&item, h as u32) { for_ } else { against };
        }
        l[n_forms] += against;
    }
    let mx = l.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !mx.is_finite() {
        return Posterior {
            forms: vec![0.0; n_forms],
            h0: 0.0,
        };
    }
    for x in &mut l {
        *x = (*x - mx).exp();
    }
    let z: f64 = l.iter().sum();
    let h0 = l.pop().unwrap() / z;
    for x in &mut l {
        *x /= z;
    }
    Posterior { forms: l, h0 }
}

/// One PSM of a DIA peak group: its precursor (an index the caller assigns to one run, isolation
/// window, charge, sequence and modification composition), its scan's cycle within the window,
/// its search score and its placement probabilities given the PSM is right.
#[derive(Debug, Clone)]
pub struct GroupMember<K> {
    pub precursor: usize,
    pub cycle: u32,
    pub score: f64,
    pub placements: Vec<(K, f64)>,
}

/// The placement call of one peak group: every placement seen in the group's apex scans with its
/// probability, the best one, and whether the group is its precursor's reported (top) group.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupCall<K> {
    pub placements: Vec<(K, f64)>,
    pub best: usize,
    pub reported: bool,
}

impl<K> GroupCall<K> {
    /// The best placement's probability given the PSM is right.
    pub fn best_prob(&self) -> f64 {
        self.placements.get(self.best).map_or(0.0, |p| p.1)
    }

    /// The PEP of the group's call for a member PSM with PEP `psm_pep`.
    pub fn pep(&self, psm_pep: f64) -> f64 {
        1.0 - (1.0 - psm_pep.clamp(0.0, 1.0)) * self.best_prob()
    }
}

/// The floor of a placement probability in a peak group's geometric mean, so one scan that
/// rules a placement out does not veto the others.
const POOL_FLOOR: f64 = 1e-12;

/// Splits each precursor's `members` into peak groups where consecutive cycles are more than
/// `gap_cycles` apart and calls one placement per group: the normalized geometric mean of the
/// placement probabilities of the members within one cycle of the group's best-scoring member.
/// The group with the best-scoring member of a precursor is its reported group, as PyProphet
/// IPF assesses only the top peak group of a precursor. Returns the calls and the call of each
/// member. Ties in score go to the earlier member.
pub fn pool_peak_groups<K: Ord + Clone>(
    members: &[GroupMember<K>],
    gap_cycles: u32,
) -> (Vec<GroupCall<K>>, Vec<usize>) {
    let mut by_precursor: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
    for (m, member) in members.iter().enumerate() {
        by_precursor.entry(member.precursor).or_default().push(m);
    }
    let better = |a: usize, b: usize| {
        members[a]
            .score
            .total_cmp(&members[b].score)
            .then(b.cmp(&a))
            .is_gt()
    };
    let apex_of = |c: &[usize]| c.iter().copied().reduce(|a, b| if better(b, a) { b } else { a });
    let mut calls: Vec<GroupCall<K>> = Vec::new();
    let mut call_of = vec![0usize; members.len()];
    for mut m in by_precursor.into_values() {
        m.sort_by_key(|&i| (members[i].cycle, i));
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut last: Option<u32> = None;
        for i in m {
            let cycle = members[i].cycle;
            match groups.last_mut() {
                Some(g) if last.is_some_and(|l| cycle - l <= gap_cycles) => g.push(i),
                _ => groups.push(vec![i]),
            }
            last = Some(cycle);
        }
        let apexes: Vec<Option<usize>> = groups.iter().map(|g| apex_of(g)).collect();
        let top = apex_of(&apexes.iter().flatten().copied().collect::<Vec<_>>());
        for (g, apex) in groups.iter().zip(apexes) {
            let Some(apex) = apex else { continue };
            let core: Vec<&GroupMember<K>> = g
                .iter()
                .map(|&i| &members[i])
                .filter(|x| x.cycle.abs_diff(members[apex].cycle) <= 1)
                .collect();
            let index: Vec<std::collections::BTreeMap<&K, f64>> = core
                .iter()
                .map(|x| x.placements.iter().map(|(k, w)| (k, *w)).collect())
                .collect();
            let mut mean: std::collections::BTreeMap<&K, f64> = Default::default();
            for k in index.iter().flat_map(|ix| ix.keys()) {
                mean.entry(*k).or_insert(0.0);
            }
            for (k, v) in mean.iter_mut() {
                for ix in &index {
                    let w = ix.get(k).copied().unwrap_or(0.0);
                    *v += w.max(POOL_FLOOR).ln() / core.len() as f64;
                }
            }
            let mx = mean.values().copied().fold(f64::NEG_INFINITY, f64::max);
            let z: f64 = mean.values().map(|v| (v - mx).exp()).sum();
            let placements: Vec<(K, f64)> = mean
                .into_iter()
                .map(|(k, v)| (k.clone(), (v - mx).exp() / z))
                .collect();
            let best = (0..placements.len())
                .reduce(|a, b| if placements[b].1 > placements[a].1 { b } else { a })
                .unwrap_or(0);
            for &i in g {
                call_of[i] = calls.len();
            }
            calls.push(GroupCall {
                placements,
                best,
                reported: top == Some(apex),
            });
        }
    }
    (calls, call_of)
}

pub fn model_fdr(peps: &[f64]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..peps.len()).collect();
    order.sort_by(|&a, &b| peps[a].total_cmp(&peps[b]));
    let mut cum = Vec::with_capacity(peps.len());
    let mut s = 0.0;
    for &i in &order {
        s += peps[i];
        cum.push(s);
    }
    let mut q = vec![0.0; peps.len()];
    let mut start = 0;
    while start < order.len() {
        let mut end = start;
        while end + 1 < order.len() && peps[order[end + 1]] == peps[order[start]] {
            end += 1;
        }
        let v = cum[end] / (end + 1) as f64;
        for &i in &order[start..=end] {
            q[i] = v;
        }
        start = end + 1;
    }
    q
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::amino_acid::AminoAcid;
    use model::modification::ResidueSpec;

    fn placements(peptide: &Peptide) -> (Vec<Peptide>, bool) {
        placements_with(peptide, &[])
    }

    fn phospho(r: u8) -> &'static Modification {
        Box::leak(Box::new(Modification {
            name: "Phospho".into(),
            mass_delta: 79.966331,
            residue: ResidueSpec::Specific(r),
            location: ModLocation::Anywhere,
            fixed: false,
            accession: None,
            neutral_losses: vec![],
            loss_class: 0,
            annotated_site_mass: None,
            blocks_cleavage: false,
            diagnostic_ions: vec![],
            parts: Vec::new(),
        }))
    }

    fn pep(seq: &str, ph: &[usize]) -> Peptide {
        let res = seq
            .bytes()
            .enumerate()
            .map(|(i, r)| {
                let mut a = AminoAcid::standard(r).unwrap();
                if ph.contains(&i) {
                    a.mod_ = Some(phospho(r));
                }
                a
            })
            .collect();
        Peptide::new(res, b'K', b'A')
    }

    #[test]
    fn over_the_cap_keeps_a_displacement_neighbourhood_of_the_input() {
        let input = pep(&"S".repeat(24), &[8, 10, 12, 14]);
        let (forms, cut) = placements(&input);
        assert!(cut);
        assert!(forms.len() <= MAX_PLACEMENTS && forms.len() > 1);
        assert!(forms.iter().any(|p| same_form(p, &input)));
        let disp = |sites: &[usize]| -> usize {
            sites.iter().zip([8usize, 10, 12, 14]).map(|(s, o)| s.abs_diff(o)).sum()
        };
        let kept: std::collections::HashSet<Vec<usize>> =
            forms.iter().map(modified_sites).collect();
        let bound = kept.iter().map(|s| disp(s)).max().unwrap();
        let mut within = 0;
        for a in 0..24 {
            for b in a + 1..24 {
                for c in b + 1..24 {
                    for d in c + 1..24 {
                        let s = [a, b, c, d];
                        if disp(&s) <= bound {
                            within += 1;
                            assert!(kept.contains(s.as_slice()), "{s:?} missing");
                        }
                    }
                }
            }
        }
        assert_eq!(within, kept.len());
        assert!(kept.iter().any(|s| s[0] < 8));
        assert!(kept.iter().any(|s| s[3] > 14));
    }

    #[test]
    fn placements_enumerate_every_site_once() {
        let (forms, cut) = placements(&pep("ASATSK", &[1]));
        assert!(!cut);
        let mut sites: Vec<Vec<usize>> = forms.iter().map(modified_sites).collect();
        sites.sort();
        assert_eq!(sites, vec![vec![1], vec![4]]);
        let (forms, _) = placements(&pep("SASAS", &[0, 2]));
        assert_eq!(forms.len(), 3);
        assert_eq!(placements(&pep("PEPTIDE", &[])).0.len(), 1);
        let mut annotated = pep("ASATSK", &[1]);
        let mut m = phospho(b'S').clone();
        m.annotated_site_mass = Some(m.mass_delta);
        annotated.residues[1].mod_ = Some(Box::leak(Box::new(m)));
        assert_eq!(placements(&annotated).0.len(), 1);
        let input = pep("SSASSASS", &[0, 4, 7]);
        let (forms, cut) = placements(&input);
        assert!(!cut);
        let mut sites: Vec<Vec<usize>> = forms.iter().map(modified_sites).collect();
        sites.sort();
        sites.dedup();
        assert_eq!((forms.len(), sites.len()), (20, 20));
        assert!(forms.iter().any(|p| same_form(p, &input)));
    }

    #[test]
    fn search_scores_set_the_placement_prior() {
        let mut e = IpfEvidence {
            forms: vec![vec![1], vec![4]],
            ..Default::default()
        };
        assert_eq!(placement_prior(&e), vec![0.5, 0.5]);
        e.form_scores = vec![10.0, 14.0];
        let p = placement_prior(&e);
        assert!((p.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        let want = 1.0 / (1.0 + (-SEARCH_SCORE_WEIGHT * 4.0).exp());
        assert!((p[1] - want).abs() < 1e-12, "{p:?}");
        let model = IonPepModel::fit([&e]);
        let loc = localize(0.0, &e, &model);
        assert_eq!(loc.best, 1);
        assert!((loc.best_prob - want).abs() < 1e-9);
    }

    #[test]
    fn declared_siblings_extend_sites_to_other_residues() {
        let declared = [phospho(b'S'), phospho(b'T'), phospho(b'Y')];
        let (forms, _) = placements_with(&pep("ASATYK", &[1]), &declared);
        let mut sites: Vec<Vec<usize>> = forms.iter().map(modified_sites).collect();
        sites.sort();
        assert_eq!(sites, vec![vec![1], vec![3], vec![4]]);
        let y = forms.iter().find(|p| modified_sites(p) == [4]).unwrap();
        assert!(y.residues[4]
            .mod_
            .unwrap()
            .applies_to(b'Y', ModLocation::Anywhere));
    }

    #[test]
    fn neutral_loss_ions_add_site_evidence() {
        let lossy: &'static Modification = Box::leak(Box::new(Modification {
            neutral_losses: vec![97.976896],
            ..phospho(b'S').clone()
        }));
        let with = |i: usize| {
            let res = "ASATSK"
                .bytes()
                .enumerate()
                .map(|(k, r)| {
                    let mut a = AminoAcid::standard(r).unwrap();
                    if k == i {
                        a.mod_ = Some(lossy);
                    }
                    a
                })
                .collect();
            Peptide::new(res, b'K', b'A')
        };
        let (forms, _) = placements(&with(1));
        let plain = site_ions(&placements(&pep("ASATSK", &[1])).0, 2, |_| 0.01).len();
        let lossy_n = site_ions(&forms, 2, |_| 0.01).len();
        assert!(lossy_n > plain, "{lossy_n} <= {plain}");
        assert!(!site_ions(&forms, 2, |_| 0.01)
            .iter()
            .any(|i| i.kind == b'y' && i.number == 1));
    }

    #[test]
    fn site_ions_drop_shared_ions() {
        let (forms, _) = placements(&pep("ASATSK", &[1]));
        let ions = site_ions(&forms, 2, |_| 0.01);
        assert!(!ions.is_empty());
        assert!(ions.iter().all(|i| i.forms.len() == 1));
        assert!(!ions.iter().any(|i| i.kind == b'b' && i.number == 1));
    }

    #[test]
    fn localize_recovers_the_true_site_from_a_simulated_spectrum() {
        let truth = pep("ASATSKSAPEK", &[4]);
        let reported = pep("ASATSKSAPEK", &[1]);
        let mut peaks: Vec<(f64, f32)> = Vec::new();
        by_ions(&truth, 2, |mz, _, _| peaks.push((mz, 100.0)));
        let mut x = 0.123_f64;
        for _ in 0..200 {
            x = (x * 9301.0 + 49297.0) % 233280.0;
            peaks.push((150.0 + 1200.0 * x / 233280.0, 5.0));
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let tol = |mz: f64| mz * 10e-6;
        let tiers = peak_tiers(&peaks);
        let e = psm_evidence(&peaks, &tiers, &reported, 2, tol, &[], None).unwrap();
        assert_eq!(e.forms.len(), 3);
        assert_eq!(e.forms[e.observed as usize], vec![1]);
        let right = psm_evidence(&peaks, &tiers, &truth, 2, tol, &[], None).unwrap();
        let mut train = vec![&right; 45];
        train.extend(std::iter::repeat_n(&e, 5));
        let model = IonPepModel::fit(train);
        assert!(model.matched[0] < 0.2, "{model:?}");
        let loc = localize(0.01, &e, &model);
        assert_eq!(e.forms[loc.best as usize], vec![4], "{loc:?}");
        assert!(loc.best_prob > 0.9, "{loc:?}");
    }

    #[test]
    fn peak_group_evidence_prefers_the_site_ions_that_co_elute() {
        let truth = pep("ASATSKSAPEK", &[4]);
        let reported = pep("ASATSKSAPEK", &[1]);
        let profile = [1.0f32, 4.0, 9.0, 16.0, 9.0, 4.0, 1.0];
        let mut truth_ions: Vec<f64> = Vec::new();
        by_ions(&truth, 2, |mz, _, _| truth_ions.push(mz));
        let mut reported_ions: Vec<f64> = Vec::new();
        by_ions(&reported, 2, |mz, _, _| reported_ions.push(mz));
        let scans: Vec<Vec<(f64, f32)>> = profile
            .iter()
            .enumerate()
            .map(|(s, &h)| {
                let mut peaks: Vec<(f64, f32)> =
                    truth_ions.iter().map(|&mz| (mz, 100.0 * h)).collect();
                for &mz in &reported_ions {
                    if !truth_ions.iter().any(|t| (t - mz).abs() < 0.02) {
                        peaks.push((mz, if s % 2 == 0 { 300.0 } else { 0.0 }));
                    }
                }
                peaks.retain(|p| p.1 > 0.0);
                peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
                peaks
            })
            .collect();
        let refs: Vec<&[(f64, f32)]> = scans.iter().map(|v| &v[..]).collect();
        let tol = |mz: f64| mz * 10e-6;
        let e = peak_group_evidence(&refs, 3, &reported, 2, tol, &[], None).unwrap();
        let own = e.forms.iter().position(|f| f == &vec![4]).unwrap() as u32;
        let reported_form = e.observed;
        let only = |yes: u32, no: u32| -> Vec<f32> {
            e.ions
                .iter()
                .filter(|i| i.forms.contains(yes) && !i.forms.contains(no))
                .filter_map(|i| i.coelution)
                .collect()
        };
        let (true_ions, wrong_ions) = (only(own, reported_form), only(reported_form, own));
        assert!(!true_ions.is_empty() && true_ions.iter().all(|&c| c > 0.99), "{true_ions:?}");
        assert!(wrong_ions.iter().all(|&c| c < 0.5), "{wrong_ions:?}");
        let train: Vec<IpfEvidence> = vec![e.clone(); 20];
        let labelled: Vec<(&IpfEvidence, u32)> = train.iter().map(|t| (t, own)).collect();
        let model = IonPepModel::fit_labelled(labelled);
        let loc = localize(0.01, &e, &model);
        assert_eq!(e.forms[loc.best as usize], vec![4], "{loc:?}");
    }

    #[test]
    fn coelution_pep_falls_as_coelution_rises() {
        let ion = |c: Option<f32>, own: bool| IonMatch {
            forms: FormSet::from_indices(2, &[if own { 0 } else { 1 }]),
            tier: None,
            coelution: c,
            height: None,
        };
        let e = IpfEvidence {
            ions: [
                (0.95, true),
                (0.9, true),
                (0.85, false),
                (0.8, true),
                (0.4, true),
                (0.3, false),
                (0.2, false),
                (0.1, false),
            ]
            .iter()
            .map(|&(c, own)| ion(Some(c), own))
            .chain([ion(None, true), ion(None, false), ion(None, false)])
            .collect(),
            forms: vec![vec![0], vec![1]],
            ..Default::default()
        };
        let model = IonPepModel::fit_labelled([(&e, 0)]);
        let at = |c: Option<f32>| model.ion_pep(&ion(c, true));
        let peps: Vec<f64> = [0.0, 0.2, 0.35, 0.5, 0.82, 0.92, 1.0]
            .iter()
            .map(|&c| at(Some(c)))
            .collect();
        assert!(peps.windows(2).all(|w| w[0] >= w[1]), "{peps:?}");
        assert!(peps[0] > 0.9 && peps[6] < 0.1, "{peps:?}");
        assert!((at(None) - model.unmatched).abs() < 1e-12);
        assert_eq!(isotonic_steps(&[(0.1, true), (0.2, false), (0.3, true)]).len(), 2);
        let tied = isotonic_steps(&[(0.2, true), (0.9, false), (0.9, true)]);
        assert_eq!(tied, isotonic_steps(&[(0.2, true), (0.9, true), (0.9, false)]));
        assert_eq!(tied, vec![(0.9, 2.0 / 3.0)]);
    }

    #[test]
    fn every_member_of_a_peak_group_takes_its_call_even_without_that_placement() {
        let member = |cycle: u32, score: f64, placements: Vec<(u8, f64)>| GroupMember {
            precursor: 0,
            cycle,
            score,
            placements,
        };
        let members = [
            member(10, 5.0, vec![(1, 0.9), (2, 0.1)]),
            member(11, 4.0, vec![(1, 0.8), (2, 0.2)]),
            member(13, 1.0, vec![(3, 0.6), (4, 0.4)]),
            member(40, 2.0, vec![(2, 0.9), (1, 0.1)]),
        ];
        let (calls, call_of) = pool_peak_groups(&members, 5);
        assert_eq!(calls.len(), 2);
        assert_eq!(call_of[0], call_of[2]);
        let top = &calls[call_of[2]];
        assert!(top.reported);
        assert_eq!(top.placements[top.best].0, 1);
        assert!(!calls[call_of[3]].reported);
        assert!((top.pep(0.0) - (1.0 - top.best_prob())).abs() < 1e-12);
    }

    #[test]
    fn posterior_matches_pyprophet_arithmetic() {
        let e = [Evidence {
            pep: 0.2,
            forms: vec![0],
        }];
        let p = posterior(0.1, 2, &e, 0.0);
        let (f0, f1, h0) = (0.45 * 0.8, 0.45 * 0.2, 0.1 * 0.2);
        let z = f0 + f1 + h0;
        assert!((p.forms[0] - f0 / z).abs() < 1e-12);
        assert!((p.forms[1] - f1 / z).abs() < 1e-12);
        assert!((p.h0 - h0 / z).abs() < 1e-12);
    }

    #[test]
    fn no_evidence_gives_the_prior() {
        let p = posterior(0.2, 4, &[], 0.0);
        for f in &p.forms {
            assert!((f - 0.2).abs() < 1e-12);
        }
        assert!((p.h0 - 0.2).abs() < 1e-12);
    }

    #[test]
    fn model_fdr_matches_pyprophet() {
        let q = model_fdr(&[0.1, 0.3, 0.1, 0.5]);
        let want = [0.1, 0.5 / 3.0, 0.1, 0.25];
        for (a, b) in q.iter().zip(want) {
            assert!((a - b).abs() < 1e-12, "{q:?}");
        }
    }
}
