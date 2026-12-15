use super::*;
use model::amino_acid::AminoAcid;
use model::modification::ResidueSpec;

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

fn tol(mz: f64) -> f64 {
    mz * 10e-6
}

fn sorted(e: &IpfEvidence) -> Vec<Vec<u16>> {
    let mut s = e.forms.clone();
    s.sort();
    s
}

#[test]
fn declared_siblings_extend_sites_to_other_residues() {
    let declared = [phospho(b'S'), phospho(b'T'), phospho(b'Y')];
    let e = psm_evidence(&[], &[], &pep("ASATYK", &[1]), 2, tol, &declared, None).unwrap();
    assert_eq!(sorted(&e), vec![vec![1], vec![3], vec![4]]);
    let y = e.forms.iter().position(|f| f == &vec![4]).unwrap();
    assert!(e.mods[y][0].applies_to(b'Y', ModLocation::Anywhere));
    assert_eq!(e.forms[e.observed as usize], vec![1]);
    assert!(psm_evidence(&[], &[], &pep("ASATYK", &[1]), 2, tol, &[], None).is_none());
}

#[test]
fn a_mod_tied_to_an_annotated_site_does_not_move() {
    let mut annotated = pep("ASATSK", &[1]);
    let mut m = phospho(b'S').clone();
    m.annotated_site_mass = Some(m.mass_delta);
    annotated.residues[1].mod_ = Some(Box::leak(Box::new(m)));
    assert!(psm_evidence(&[], &[], &annotated, 2, tol, &[], None).is_none());
    assert!(psm_evidence(&[], &[], &pep("PEPTIDE", &[]), 2, tol, &[], None).is_none());
}

#[test]
fn each_placement_is_scored_as_an_andes_peptide() {
    let input = pep("SASAS", &[0, 2]);
    let score = |p: &Peptide| -> f32 {
        assert_eq!((p.pre, p.post, p.length()), (b'K', b'A', 5));
        assert!((p.mass() - input.mass()).abs() < 1e-9);
        p.residues
            .iter()
            .enumerate()
            .filter(|(_, a)| a.mod_.is_some())
            .map(|(i, _)| i as f32)
            .sum()
    };
    let e = psm_evidence(&[], &[], &input, 2, tol, &[], Some(&score)).unwrap();
    assert_eq!(e.forms.len(), 3);
    assert_eq!(e.form_scores.len(), e.forms.len());
    for (sites, s) in e.forms.iter().zip(&e.form_scores) {
        assert_eq!(sites.iter().map(|&x| x as f32).sum::<f32>(), *s);
    }
    assert!(e.mods.iter().flatten().all(|m| m.name == "Phospho"));
}

#[test]
fn localize_recovers_the_true_site_from_a_simulated_spectrum() {
    let truth = pep("ASATSKSAPEK", &[4]);
    let reported = pep("ASATSKSAPEK", &[1]);
    let h = Hypotheses::new(&truth, &[]);
    let mut peaks: Vec<(f64, f32)> = Vec::new();
    onsite_core::ipf::by_ions(&h.placements.input, &masses(&h.specs), 2, |mz, _, _| {
        peaks.push((mz, 100.0))
    });
    let mut x = 0.123_f64;
    for _ in 0..200 {
        x = (x * 9301.0 + 49297.0) % 233280.0;
        peaks.push((150.0 + 1200.0 * x / 233280.0, 5.0));
    }
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let tiers = peak_tiers(&peaks);
    let e = psm_evidence(&peaks, &tiers, &reported, 2, tol, &[], None).unwrap();
    let right = psm_evidence(&peaks, &tiers, &truth, 2, tol, &[], None).unwrap();
    let mut train = vec![&right; 45];
    train.extend(std::iter::repeat_n(&e, 5));
    let model = IonPepModel::fit(train);
    let loc = localize(0.01, &e, &model);
    assert_eq!(e.forms[loc.best as usize], vec![4], "{loc:?}");
    assert!(loc.best_prob > 0.9, "{loc:?}");
}

#[test]
fn the_ion_ladder_uses_the_search_masses() {
    let p = pep("SAK", &[0]);
    let h = Hypotheses::new(&p, &[]);
    let mut ions: Vec<(f64, u8, u16)> = Vec::new();
    onsite_core::ipf::by_ions(&h.placements.input, &masses(&h.specs), 2, |mz, k, n| {
        ions.push((mz, k, n))
    });
    let r = |i: usize| p.residues[i].mass + p.residues[i].mod_.map_or(0.0, |m| m.mass_delta);
    let total = r(0) + r(1) + r(2);
    assert_eq!(ions[0], (r(0) + PROTON, b'b', 1));
    assert_eq!(ions[1], (total - r(0) + H2O + PROTON, b'y', 2));
}

#[test]
fn a_peak_group_needs_three_scans() {
    let s: &[(f64, f32)] = &[];
    let p = pep("ASATSK", &[1]);
    assert!(peak_group_evidence(&[s, s], 1, &p, 2, tol, &[], None).is_none());
    assert!(peak_group_evidence(&[s, s, s], 3, &p, 2, tol, &[], None).is_none());
    assert!(peak_group_evidence(&[s, s, s], 1, &p, 2, tol, &[], None).is_some());
}
