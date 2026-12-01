use super::*;
use model::amino_acid::AminoAcid;
use model::mass::PROTON;
use model::spectrum::Spectrum;
use xl::sites::LinkSite;

const PARTNER_DA: f64 = 900.0;

fn pep(seq: &[u8]) -> Peptide {
    let residues: Vec<AminoAcid> = seq
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    Peptide::new(residues, b'K', b'A')
}

/// `seq` with the intact link to a partner of `PARTNER_DA` (partner and linker) on residue
/// `site`, as `with_link_mass` places it.
fn linked(seq: &[u8], site: usize) -> Peptide {
    let mut p = pep(seq);
    p.residues[site].mass += PARTNER_DA;
    Peptide::new(p.residues, b'K', b'A')
}

fn residue(r: u8) -> f64 {
    AminoAcid::standard(r).unwrap().mass
}

fn spectrum(mut peaks: Vec<(f64, f32)>) -> Spectrum {
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    peaks.dedup_by(|a, b| a.0.to_bits() == b.0.to_bits());
    Spectrum {
        precursor_mz: 800.0,
        precursor_charge: Some(4),
        peaks,
        ..Default::default()
    }
}

fn hit(site: usize) -> PeptideHit {
    PeptideHit {
        pep: 0,
        site: LinkSite {
            pos: site,
            n_term: false,
            c_term: false,
        },
        form: LinkForm::Intact,
        score: 0.0,
        form_scores: Default::default(),
        n_sites: 1,
        site_margin: None,
        gap_next: None,
        mass_err_ppm: 0.0,
        ms3: None,
    }
}

const DA: MatchTol = MatchTol {
    value: 0.01,
    is_ppm: false,
};

const PPM_20: MatchTol = MatchTol {
    value: 20.0,
    is_ppm: true,
};

fn charges(ions: &[PredictedIon], kind: IonKind, position: u32) -> Vec<u8> {
    ions.iter()
        .filter(|i| i.kind == kind && i.position == position)
        .map(|i| i.charge)
        .collect()
}

#[test]
fn only_the_fragments_that_carry_the_intact_link_are_predicted_above_1_plus() {
    let p = linked(b"GAKLVR", 2);
    let ions = xl_ions(&p, 2, LinkForm::Intact, 4, false);
    for k in [1, 2] {
        assert_eq!(charges(&ions, IonKind::B, k), vec![1], "b{k}");
    }
    for k in [1, 2, 3] {
        assert_eq!(charges(&ions, IonKind::Y, k), vec![1], "y{k}");
    }
    for k in [3, 4, 5] {
        assert_eq!(charges(&ions, IonKind::B, k), vec![1, 2, 3], "b{k}");
    }
    for k in [4, 5] {
        assert_eq!(charges(&ions, IonKind::Y, k), vec![1, 2, 3], "y{k}");
    }
    assert_eq!(ions.len(), 5 + 5 * 3);
    let b3 = residue(b'G') + residue(b'A') + residue(b'K') + PARTNER_DA;
    let y4 = residue(b'K')
        + residue(b'L')
        + residue(b'V')
        + residue(b'R')
        + PARTNER_DA
        + model::mass::H2O;
    for i in ions.iter().filter(|i| i.charge > 1) {
        let z = f64::from(i.charge);
        let neutral = match (i.kind, i.position) {
            (IonKind::B, 3) => b3,
            (IonKind::Y, 4) => y4,
            _ => continue,
        };
        assert!((i.mz - (neutral + z * PROTON) / z).abs() < 1e-9, "{i:?}");
    }
}

#[test]
fn a_stub_fragment_and_a_triply_charged_precursor_cap_the_charges() {
    let p = pep(b"GAKLVR");
    let stub = xl_ions(&p, 2, LinkForm::Stub(0), 4, false);
    assert!(stub.iter().all(|i| i.charge == 1));
    assert_eq!(stub.len(), 10);
    let p = linked(b"GAKLVR", 2);
    let z3 = xl_ions(&p, 2, LinkForm::Intact, 3, false);
    assert_eq!(charges(&z3, IonKind::B, 3), vec![1, 2]);
    assert_eq!(charges(&z3, IonKind::Y, 1), vec![1]);
}

#[test]
fn a_terminal_link_site_puts_the_link_on_every_fragment_of_one_series() {
    let n_term = xl_ions(&linked(b"KALVR", 0), 0, LinkForm::Intact, 3, false);
    for k in 1..5 {
        assert_eq!(charges(&n_term, IonKind::B, k), vec![1, 2], "b{k}");
        assert_eq!(charges(&n_term, IonKind::Y, k), vec![1], "y{k}");
    }
    let c_term = xl_ions(&linked(b"GALVK", 4), 4, LinkForm::Intact, 3, false);
    for k in 1..5 {
        assert_eq!(charges(&c_term, IonKind::B, k), vec![1], "b{k}");
        assert_eq!(charges(&c_term, IonKind::Y, k), vec![1, 2], "y{k}");
    }
}

/// A peak at every 1+ ion of `p` (`linked_peaks`: also those that carry the link), with
/// distinct intensities.
fn peaks_of(p: &Peptide, site: usize, linked_peaks: bool) -> Vec<(f64, f32)> {
    let n = p.length() as u32;
    predict_by_ions_with_losses(p, 1..=1, false)
        .iter()
        .filter(|i| linked_peaks || !ion_is_shifted(i.kind, i.position, site as u32 + 1, n))
        .enumerate()
        .map(|(k, i)| (i.mz, 100.0 + k as f32))
        .collect()
}

fn features_of(p: &Peptide, site: usize, spec: &Spectrum, tol: MatchTol) -> PeptideFragFeatures {
    let ss = ScoredSpectrum::new_without_filtering(spec);
    let ions = xl_ions(p, site, LinkForm::Intact, 4, false);
    let own = theoretical_fragment_ions(&ions);
    peptide_features(&ss, &ions, p.length(), site, tol, &own, &[]).0
}

#[test]
fn a_full_ladder_matches_every_position_and_every_linked_fragment() {
    let p = linked(b"GAKLVR", 2);
    let spec = spectrum(peaks_of(&p, 2, true));
    let f = features_of(&p, 2, &spec, DA);
    assert_eq!(f.matched, 10.0 / 6.0);
    assert_eq!(f.linked, 1.0);
    assert_eq!(f.ladder, 5.0 / 6.0);
    assert_eq!(f.ion_current, 1.0);
    assert_eq!(f.unique, 1.0);
    assert!((f.mean_rank - 5.5).abs() < 1e-6);
    assert!(f.abs_ppm < 1e-3 && f.rel_ppm.abs() < 1e-3);

    let unlinked = spectrum(peaks_of(&p, 2, false));
    let g = features_of(&p, 2, &unlinked, DA);
    assert_eq!(g.linked, 0.0);
    assert_eq!(g.matched, 5.0 / 6.0);
    assert_eq!(g.ion_current, 1.0);
}

#[test]
fn a_peak_both_peptides_explain_counts_once() {
    let alpha = linked(b"GAKLVR", 2);
    let beta = linked(b"GAPKEK", 3);
    let mut peaks = peaks_of(&alpha, 2, true);
    peaks.extend(peaks_of(&beta, 3, true));
    let spec = spectrum(peaks);
    let ss = ScoredSpectrum::new_without_filtering(&spec);
    let ions_a = xl_ions(&alpha, 2, LinkForm::Intact, 4, false);
    let ions_b = xl_ions(&beta, 3, LinkForm::Intact, 4, false);
    let (theo_a, theo_b) = (
        theoretical_fragment_ions(&ions_a),
        theoretical_fragment_ions(&ions_b),
    );
    let (fa, pa) = peptide_features(&ss, &ions_a, 6, 2, DA, &theo_a, &theo_b);
    let (fb, pb) = peptide_features(&ss, &ions_b, 6, 3, DA, &theo_b, &theo_a);
    let (union, shared) = union_and_shared(&pa, &pb);
    let total = ss.total_intensity();
    assert!(
        ((union / total) - 1.0).abs() < 1e-9,
        "every peak is one of theirs"
    );
    assert!(union < (fa.ion_current + fb.ion_current) as f64 * total - 1.0);
    let b1_b2: f64 = spec
        .peaks
        .iter()
        .filter(|&&(mz, _)| {
            let b1 = residue(b'G') + PROTON;
            let b2 = b1 + residue(b'A');
            mz.to_bits() == b1.to_bits() || mz.to_bits() == b2.to_bits()
        })
        .map(|p| f64::from(p.1))
        .sum();
    assert!(b1_b2 > 0.0);
    assert_eq!(shared, b1_b2);
    assert!(fa.unique < 1.0 && fb.unique < 1.0);
}

#[test]
fn a_spectrum_without_fragments_fills_every_feature_without_nan() {
    let alpha = linked(b"GAKLVR", 2);
    let spec = spectrum(vec![(50.0, 10.0)]);
    let f = features_of(&alpha, 2, &spec, PPM_20);
    assert_eq!(f.matched, 0.0);
    assert_eq!(f.linked, 0.0);
    assert_eq!(f.ion_current, 0.0);
    assert_eq!(f.unique, 0.0);
    assert_eq!(f.abs_ppm, 20.0);
    assert_eq!(f.rel_ppm, 0.0);
    assert_eq!(f.mean_rank, 2.0);

    let empty = spectrum(Vec::new());
    let ss = ScoredSpectrum::new_without_filtering(&empty);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let beta = linked(b"GAKPEK", 2);
    let c = csm_frag_features(&ss, &scorer, 4, (&alpha, &hit(2)), (&beta, &hit(2)));
    assert_eq!(c.pair_ion_current, 0.0);
    assert_eq!(c.shared_ion_current, 0.0);
    for p in [c.alpha, c.beta] {
        let v = [
            p.matched,
            p.linked,
            p.ion_current,
            p.ladder,
            p.unique,
            p.mean_rank,
            p.abs_ppm,
            p.rel_ppm,
        ];
        assert!(v.iter().all(|x| x.is_finite()), "{p:?}");
        assert_eq!(p.mean_rank, 1.0);
    }
}

#[test]
fn a_da_tolerance_fills_the_ppm_error_with_its_mean_over_the_ions() {
    let ions = xl_ions(&linked(b"GAKLVR", 2), 2, LinkForm::Intact, 2, false);
    let expected = ions.iter().map(|i| 0.01 / i.mz * 1e6).sum::<f64>() / ions.len() as f64;
    assert!((f64::from(DA.ppm_over(&ions)) - expected).abs() < 1e-3);
    assert_eq!(PPM_20.ppm_over(&ions), 20.0);
}

#[test]
fn a_ppm_shift_of_one_peptide_shows_in_its_signed_error() {
    let alpha = linked(b"GAKLVR", 2);
    let beta = linked(b"SEDFWK", 5);
    let mut peaks = peaks_of(&alpha, 2, true);
    peaks.extend(
        peaks_of(&beta, 5, true)
            .into_iter()
            .map(|(mz, i)| (mz * (1.0 + 5e-6), i)),
    );
    let spec = spectrum(peaks);
    let fa = features_of(&alpha, 2, &spec, PPM_20);
    let fb = features_of(&beta, 5, &spec, PPM_20);
    assert!(fa.rel_ppm.abs() < 0.1, "{fa:?}");
    assert!((fb.rel_ppm - 5.0).abs() < 0.1, "{fb:?}");
    assert!(((fa.rel_ppm - fb.rel_ppm).abs() - 5.0).abs() < 0.1);
}
