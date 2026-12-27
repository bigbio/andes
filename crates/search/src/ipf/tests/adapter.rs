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

/// `seq` as a TMT search holds it, with the tag fixed on K and on the peptide N-terminus and
/// `Phospho` on the residues `ph`, and the modifications that search declares.
fn tagged(seq: &str, ph: &[usize]) -> (Peptide, Vec<&'static Modification>) {
    let list = |s: &str, fixed| model::modification::spec::parse_mod_list(s, fixed).unwrap();
    let set = model::AminoAcidSetBuilder::new_standard()
        .add_mods(list("TMT6plex (K), TMT6plex (N-term)", true))
        .add_mods(list("Phospho (STY)", false))
        .build()
        .unwrap();
    let last = seq.len() - 1;
    let residues = seq
        .bytes()
        .enumerate()
        .map(|(i, r)| {
            let n = model::Terminus::at(i == 0, false);
            let c = model::Terminus::at(i == last, false);
            let phospho = |a: &&AminoAcid| a.mod_.is_some_and(|m| m.name.contains("Phospho"));
            let forms = set.forms(r, n, c);
            forms
                .iter()
                .find(|a| phospho(a) == ph.contains(&i))
                .unwrap()
                .clone()
        })
        .collect();
    (Peptide::new(residues, b'K', b'A'), set.distinct_mods())
}

#[test]
fn the_first_residue_is_a_site_under_a_fixed_n_terminal_label() {
    const TMT: f64 = 229.162932;
    const PHOSPHO: f64 = 79.966331;
    let serine = AminoAcid::standard(b'S').unwrap().mass;
    for at in [0, 3, 5] {
        let free = pep("SAASASK", &[at]);
        let e = psm_evidence(&[], &[], &free, 2, tol, &[], None).unwrap();
        assert_eq!(sorted(&e), vec![vec![0], vec![3], vec![5]]);

        let (input, declared) = tagged("SAASASK", &[at]);
        let first = |p: &Peptide| p.residues[0].mass + p.residues[0].mod_.unwrap().mass_delta;
        assert!(at != 0 || (first(&input) - serine - TMT - PHOSPHO).abs() < 1e-5);
        let score = |p: &Peptide| -> f32 {
            assert!((p.mass() - input.mass()).abs() < 1e-9);
            p.residues[0].mass as f32 + p.residues[0].mod_.map_or(0.0, |m| m.mass_delta as f32)
        };
        let e = psm_evidence(&[], &[], &input, 2, tol, &declared, Some(&score)).unwrap();
        assert_eq!(sorted(&e), vec![vec![0], vec![3], vec![5]]);
        assert_eq!(e.forms[e.observed as usize], vec![at as u16]);
        assert!(e.mods.iter().flatten().all(|m| m.name == "Phospho"));
        for (sites, &s) in e.forms.iter().zip(&e.form_scores) {
            let own = if sites[0] == 0 { PHOSPHO } else { 0.0 };
            assert!(
                (f64::from(s) - serine - TMT - own).abs() < 1e-3,
                "{sites:?} {s}"
            );
        }

        let h = Hypotheses::new(&input, &declared);
        for form in &h.placements.forms {
            let mut b1 = None;
            onsite_core::ipf::by_ions(form, &masses(&h.specs), 2, |mz, kind, number| {
                if (kind, number) == (b'b', 1) && b1.is_none() {
                    b1 = Some(mz);
                }
            });
            let on_first = h.peptide(form, &input).residues[0]
                .mod_
                .is_some_and(|m| m.name.contains("Phospho"));
            let own = if on_first { PHOSPHO } else { 0.0 };
            assert!((b1.unwrap() - serine - TMT - own - PROTON).abs() < 1e-5);
        }
    }
}

#[test]
fn a_residue_whose_side_chain_holds_a_fixed_label_is_not_a_site() {
    let (input, mut declared) = tagged("KSASK", &[1]);
    declared.push(phospho(b'K'));
    let e = psm_evidence(&[], &[], &input, 2, tol, &declared, None).unwrap();
    assert_eq!(sorted(&e), vec![vec![1], vec![3]]);
}
