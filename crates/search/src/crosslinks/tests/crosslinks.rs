use super::evidence::{by_ions, without_peaks};
use super::*;
use model::isotope::max_isolated_isotope;

pub(crate) fn linker(spec: &str) -> Crosslinker {
    xl::spec::XlDecl::parse(spec)
        .and_then(|d| d.resolve(model::unimod::bundled()))
        .unwrap()
}

fn pep(seq: &[u8]) -> Peptide {
    let residues: Vec<AminoAcid> = seq
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    Peptide::new(residues, b'K', b'A')
}

#[test]
fn a_peptide_of_two_proteins_lists_both_whatever_its_flanks() {
    use model::amino_acid::set::AminoAcidSetBuilder;
    use model::protein::{Protein, ProteinDb};
    let prot = |acc: &str, seq: &[u8]| Protein {
        accession: acc.into(),
        description: String::new(),
        sequence: seq.to_vec(),
        annotation: None,
    };
    let db = ProteinDb {
        proteins: vec![
            prot("CETN2", b"MSEKAFKLFDDDETGKISFKNLK"),
            prot("CETN1", b"MSEKAFRLFDDDETGKISFKNLK"),
        ],
    };
    let idx = crate::index::SearchIndex::from_target_db(&db, "XXX_");
    let aa = AminoAcidSetBuilder::new_standard().build().unwrap();
    let params = crate::params::SearchParams::default_tryptic(aa);
    let cands: Vec<Candidate> =
        crate::candidates::enumerate_candidates(&idx, &params, "XXX_").collect();
    let table = XlCandidates::from_candidates(cands, &linker("DSSO"));
    let shared = |t: &XlCandidates| {
        t.peptides()
            .iter()
            .find(|p| p.bare() == b"LFDDDETGKISFK" && !p.is_decoy)
            .map(|p| p.proteins.clone())
            .unwrap()
    };
    assert_eq!(shared(&table).len(), 2);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX_").unwrap();
    let table = XlCandidates::from_index(&prepared, &linker("DSSO"));
    assert_eq!(shared(&table).len(), 2, "{:?}", shared(&table));
}

#[test]
fn only_the_doublets_in_excess_of_chance_are_paired() {
    let mass = |m: f64, i: f64| DoubletMass {
        mass: m,
        intensity: i,
        n_charges: 1,
        isotope_confirmed: false,
        min_charge: 2,
    };
    let summary = |n: usize, chance: f32| {
        let mut d = DoubletSummary {
            masses: (0..n)
                .map(|k| mass(500.0 + k as f64, (n - k) as f64))
                .collect(),
            ..Default::default()
        };
        d.probe[0][0] = [n as f32, chance];
        d
    };
    let clean = summary(30, 0.0);
    assert_eq!(paired_masses(&clean).len(), 30);
    let noisy = summary(540, 500.5);
    let kept = paired_masses(&noisy);
    assert_eq!(kept.len(), 40);
    assert!(kept
        .iter()
        .all(|m| m.intensity >= noisy.masses[39].intensity));
    assert_eq!(
        paired_masses(&summary(300, 299.0)).len(),
        MIN_PAIRED_DOUBLET_MASSES
    );
    assert_eq!(paired_masses(&summary(5, 9.0)).len(), 5);
}

#[test]
fn an_ms3_precursor_matches_its_stub_peptide_at_its_charge() {
    let dsso = linker("DSSO");
    let alkene = dsso.cleavage.as_ref().unwrap().stubs[0].mass;
    let stub_peptide = 1000.5 + alkene;
    let mz2 = stub_peptide / 2.0 + PROTON;
    assert!(ms3_precursor_matches(
        mz2,
        2,
        stub_peptide,
        max_isolated_isotope(stub_peptide)
    ));
    assert!(ms3_precursor_matches(
        mz2 + 0.009,
        2,
        stub_peptide,
        max_isolated_isotope(stub_peptide)
    ));
    assert!(!ms3_precursor_matches(
        mz2 + 0.02,
        2,
        stub_peptide,
        max_isolated_isotope(stub_peptide)
    ));
    assert!(!ms3_precursor_matches(
        mz2,
        3,
        stub_peptide,
        max_isolated_isotope(stub_peptide)
    ));
    assert!(!ms3_precursor_matches(
        mz2,
        0,
        stub_peptide,
        max_isolated_isotope(stub_peptide)
    ));
    let heavy = 2496.2496 + alkene;
    let m1 = (heavy + ISOTOPE_SPACING) / 2.0 + PROTON;
    assert!(
        ms3_precursor_matches(m1, 2, heavy, max_isolated_isotope(heavy)),
        "M+1 of a 2.5 kDa stub peptide"
    );
    assert!(!ms3_precursor_matches(
        m1 + 0.02,
        2,
        heavy,
        max_isolated_isotope(heavy)
    ));
    let light = 600.0 + alkene;
    let far = (light + 3.0 * ISOTOPE_SPACING) / 2.0 + PROTON;
    assert!(
        !ms3_precursor_matches(far, 2, light, max_isolated_isotope(light)),
        "M+3 of a small stub peptide"
    );
    let s = ms3_spectrum(&ProductScan {
        id: "scan=9".into(),
        precursor_mz: mz2,
        peaks: vec![(300.0, 1.0), (200.0, 2.0)],
        ..Default::default()
    });
    assert_eq!(s.peaks, vec![(200.0, 2.0), (300.0, 1.0)]);
    assert_eq!(s.precursor_charge, None);
}

#[test]
fn by_ions_and_peak_removal() {
    let p = pep(b"GAK");
    let ions = by_ions(&p, 1);
    let g = AminoAcid::standard(b'G').unwrap().mass;
    let k = AminoAcid::standard(b'K').unwrap().mass;
    assert!(ions.iter().any(|&m| (m - (g + PROTON)).abs() < 1e-9));
    assert!(ions
        .iter()
        .any(|&m| (m - (k + model::mass::H2O + PROTON)).abs() < 1e-9));
    assert_eq!(ions.len(), 4);
    let spec = Spectrum {
        title: "t".into(),
        precursor_mz: 0.0,
        precursor_intensity: None,
        precursor_charge: Some(3),
        rt_seconds: None,
        scan: None,
        peaks: vec![(g + PROTON + 0.001, 1.0), (500.0, 2.0)],
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    };
    let kept = without_peaks(&spec, &ions, model::Tolerance::Da(0.01));
    assert_eq!(kept.peaks, vec![(500.0, 2.0)]);
}

/// The two peaks 0.1 Da from an ion of the partner are other ions on a high-resolution scan and
/// the partner's own on a low-resolution one.
#[test]
fn a_partners_peaks_are_removed_within_the_tolerance_of_the_scans() {
    let spec = Spectrum {
        title: "t".into(),
        precursor_mz: 0.0,
        precursor_intensity: None,
        precursor_charge: Some(3),
        rt_seconds: None,
        scan: None,
        peaks: vec![(499.9, 1.0), (500.005, 2.0), (500.1, 3.0), (700.0, 4.0)],
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
        faims_cv: None,
    };
    let kept = |tolerance| without_peaks(&spec, &[500.0], tolerance).peaks;
    assert_eq!(
        kept(model::Tolerance::Ppm(20.0)),
        [(499.9, 1.0), (500.1, 3.0), (700.0, 4.0)]
    );
    assert_eq!(kept(model::Tolerance::Da(0.5)), [(700.0, 4.0)]);
}

#[test]
fn the_csm_score_adds_a_share_of_the_gap_to_the_next_pair() {
    assert_eq!(combined_pair_score(40.0, None), 40.0);
    assert!(
        (combined_pair_score(40.0, Some(30.0)) - (40.0 + PAIR_DELTA_WEIGHT * 10.0)).abs() < 1e-6
    );
    assert_eq!(combined_pair_score(40.0, Some(45.0)), 40.0);
    assert!(combined_pair_score(40.0, Some(10.0)) > combined_pair_score(40.0, Some(39.0)));
}

fn trial(z: u8, pair: &str, score: f32, second: Option<(&str, f32)>) -> XlSpectrumResult {
    let key = |p: &str| [p.as_bytes().to_vec(), b"PEPTIDEK".to_vec()];
    let hit = PeptideHit {
        pep: 0,
        site: xl::sites::LinkSite {
            pos: 0,
            n_term: false,
            c_term: false,
        },
        form: xl::crosslinker::LinkForm::Intact,
        score,
        form_scores: Default::default(),
        n_sites: 1,
        site_margin: None,
        gap_next: None,
        mass_err_ppm: 0.0,
        ms3: None,
    };
    let scored = |p: &str, score: f32| ScoredPair {
        key: key(p),
        score,
        class: PairClass::TT,
    };
    let mut pairs = vec![scored(pair, score)];
    pairs.extend(second.map(|(p, s)| scored(p, s)));
    XlSpectrumResult {
        spec_idx: 0,
        charge: z,
        precursor_mass: 0.0,
        doublets: Default::default(),
        csm: Some(Csm {
            alpha: hit,
            beta: hit,
            pair_key: key(pair),
            pair_score: score,
            second_pair_score: second.map(|(_, s)| s),
            second_pair: None,
            kind: PairKind::Full,
            iso: 0,
            class: PairClass::TT,
            intra: true,
            homotypic: false,
            precursor_err_ppm: 0.0,
            b_stub_ions: 0,
            n_mass_pairs: 1,
            alpha_doublet: None,
            beta_doublet: None,
            rescores: Default::default(),
            frag: Default::default(),
            charge: z,
        }),
        oracle: None,
        linker: 0,
        pairs,
    }
}

#[test]
fn an_uncharged_spectrum_keeps_the_runner_up_of_its_chosen_charge() {
    // Charge 3 (100 / 50, combined 115) beats charge 4 (110 / 109, combined 110.3).
    let trials = || {
        [
            trial(3, "AK", 100.0, Some(("BK", 50.0))),
            trial(4, "CK", 110.0, Some(("DK", 109.0))),
        ]
        .into_iter()
    };
    // Several linkers: the charge of the best pair score (110 at charge 4).
    let r = choose_charge(trials(), true).unwrap();
    assert_eq!((r.charge, r.csm.as_ref().unwrap().pair_score), (4, 110.0));
    let r = choose_charge(trials(), false).unwrap();
    let c = r.csm.as_ref().unwrap();
    assert_eq!(
        (r.charge, c.pair_score, c.second_pair_score),
        (3, 100.0, Some(50.0))
    );
    // Every charge's pairs stay for a merge over several linkers.
    assert_eq!(r.pairs.len(), 4);
    assert_eq!(runner_up(&r.pairs, &c.pair_key), Some(110.0));
}

#[test]
fn a_half_pair_of_a_triply_charged_precursor_pays_a_penalty() {
    assert_eq!(
        half_pair_penalty(PairKind::Half, 3),
        LOW_CHARGE_HALF_PAIR_PENALTY
    );
    assert_eq!(half_pair_penalty(PairKind::Half, 4), 0.0);
    assert_eq!(half_pair_penalty(PairKind::Full, 3), 0.0);
    assert_eq!(half_pair_penalty(PairKind::Open, 3), 0.0);
}

#[test]
fn link_mass_is_on_the_site_and_in_the_peptide_mass() {
    let x = Crosslinker::dsso();
    let mods = StubMods::new(&x);
    let p = pep(b"PEPKTIDE");
    let stub = LinkForm::Stub(0).delta(&x, 0.0).unwrap();
    let q = with_link_mass(&p, 3, LinkForm::Stub(0), stub, &mods);
    assert_eq!(q.residues[3].mod_.unwrap().name, "XL:alkene");
    assert!((q.mass() - p.mass() - stub).abs() < 1e-9);
    assert!((q.residues[3].mod_.unwrap().mass_delta - stub).abs() < 1e-12);
    let r = with_link_mass(&p, 3, LinkForm::Stub(0), stub, &mods);
    assert!(std::ptr::eq(
        q.residues[3].mod_.unwrap(),
        r.residues[3].mod_.unwrap()
    ));
    let intact = LinkForm::Intact.delta(&x, 1000.0).unwrap();
    let s = with_link_mass(&p, 3, LinkForm::Intact, intact, &mods);
    assert!((s.mass() - p.mass() - intact).abs() < 1e-9);
    assert!(s.residues[3].mod_.is_none());
    assert_eq!(
        s.nominal_residue_mass(),
        model::mass::nominal_from(s.mass() - model::mass::H2O)
    );
}

#[test]
fn a_terminal_site_is_reported_only_where_the_peptide_is_terminal() {
    let cand = |protein: usize, start: usize, n_term: bool| Candidate {
        peptide: pep(b"AKR"),
        protein_index: protein,
        start_offset_in_protein: start,
        is_decoy: false,
        is_protein_n_term: n_term,
        is_protein_c_term: false,
    };
    let t = XlCandidates::from_candidates(
        vec![cand(0, 0, true), cand(1, 7, false)],
        &Crosslinker::dsso(),
    );
    assert_eq!(t.peptides().len(), 1);
    let p = &t.peptides()[0];
    let n = p.sites.iter().find(|s| s.n_term).unwrap();
    let k = p.sites.iter().find(|s| !s.n_term).unwrap();
    assert_eq!(p.occurrences_at(n), &[(0, 0)]);
    assert_eq!(p.occurrences_at(k), &[(0, 0), (1, 7)]);
}

/// One candidate of `seq` in `protein` at `start`, its decoy flag cleared as the search clears it
/// on a decoy equal to a target.
fn relabelled(seq: &[u8], protein: usize, start: usize, n_term: bool, c_term: bool) -> Candidate {
    Candidate {
        peptide: pep(seq),
        protein_index: protein,
        start_offset_in_protein: start,
        is_decoy: false,
        is_protein_n_term: n_term,
        is_protein_c_term: c_term,
    }
}

#[test]
fn a_link_site_only_a_decoy_protein_carries_stays_a_decoy() {
    let decoy_protein = |c: &Candidate| c.protein_index == 9;
    let t = XlCandidates::from_candidates_with(
        vec![
            relabelled(b"LAKMR", 1, 7, false, false),
            relabelled(b"LAKMR", 9, 0, true, false),
        ],
        &Crosslinker::dsso(),
        decoy_protein,
    );
    assert_eq!(t.peptides().len(), 1);
    let p = &t.peptides()[0];
    let n = p.sites.iter().find(|s| s.n_term).unwrap();
    let k = p.sites.iter().find(|s| !s.n_term).unwrap();
    assert!(
        p.is_decoy_at(n),
        "only the decoy protein has the N-terminus"
    );
    assert!(!p.is_decoy_at(k));
    assert!(!p.is_decoy);
    let only_decoy = XlCandidates::from_candidates_with(
        vec![relabelled(b"LAKMR", 9, 0, true, false)],
        &Crosslinker::dsso(),
        decoy_protein,
    );
    let p = &only_decoy.peptides()[0];
    assert!(p.is_decoy);
    assert!(p.sites.iter().all(|s| p.is_decoy_at(s)));
    let both = XlCandidates::from_candidates_with(
        vec![
            relabelled(b"LAKMR", 1, 0, true, false),
            relabelled(b"LAKMR", 9, 0, true, false),
        ],
        &Crosslinker::dsso(),
        decoy_protein,
    );
    let p = &both.peptides()[0];
    assert!(p.target_sites.is_none());
    assert!(p.sites.iter().all(|s| !p.is_decoy_at(s)));
}

#[test]
fn the_oracle_classes_its_pair_at_the_sites_it_won_at() {
    let t = XlCandidates::from_candidates_with(
        vec![
            relabelled(b"LAKMR", 1, 7, false, false),
            relabelled(b"LAKMR", 9, 0, true, false),
            relabelled(b"GGKGGR", 2, 4, false, false),
        ],
        &Crosslinker::dsso(),
        |c: &Candidate| c.protein_index == 9,
    );
    let idx = |seq: &[u8]| t.peptides().iter().position(|p| p.bare() == seq).unwrap() as u32;
    let (mixed, target) = (idx(b"LAKMR"), idx(b"GGKGGR"));
    let site = |k: u32, n_term: bool| {
        t.peptides()[k as usize]
            .sites
            .iter()
            .find(|s| s.n_term == n_term)
            .copied()
    };
    let partner = (target, site(target, false));
    assert_eq!(
        oracle_class(&t, (mixed, site(mixed, true)), partner),
        PairClass::TD,
        "only the decoy protein starts with LAKMR"
    );
    assert_eq!(
        oracle_class(&t, (mixed, site(mixed, false)), partner),
        PairClass::TT
    );
}

#[test]
fn the_oracle_keeps_a_scored_site_when_its_partner_did_not_score() {
    let site = |pos: usize| LinkSite {
        pos,
        n_term: false,
        c_term: false,
    };
    let inf = f32::NEG_INFINITY;
    assert_eq!(
        best_assignment([(inf, (Some(site(2)), None)), (inf, (None, Some(site(4))))].into_iter()),
        (inf, (Some(site(2)), None)),
        "an unscored pair keeps the first assignment's scored site"
    );
    assert_eq!(
        best_assignment(
            [
                (3.0, (Some(site(2)), Some(site(1)))),
                (5.0, (Some(site(0)), Some(site(4))))
            ]
            .into_iter()
        ),
        (5.0, (Some(site(0)), Some(site(4))))
    );
}

#[test]
fn a_link_on_the_last_residue_is_reported_only_where_the_peptide_ends_the_protein() {
    let cand = |protein: usize, start: usize, c_term: bool| Candidate {
        peptide: pep(b"AKLLK"),
        protein_index: protein,
        start_offset_in_protein: start,
        is_decoy: false,
        is_protein_n_term: false,
        is_protein_c_term: c_term,
    };
    let t = XlCandidates::from_candidates(
        vec![cand(0, 20, true), cand(1, 7, false)],
        &Crosslinker::dsso(),
    );
    assert_eq!(t.peptides().len(), 1);
    let p = &t.peptides()[0];
    let at = |pos: usize| p.sites.iter().find(|s| s.pos == pos && !s.n_term).unwrap();
    assert_eq!(
        p.occurrences_at(at(4)),
        &[(0, 20)],
        "K5 links only at P0's C-terminus"
    );
    assert_eq!(p.occurrences_at(at(1)), &[(0, 20), (1, 7)]);
}

#[test]
fn a_link_is_intra_only_in_a_protein_that_can_hold_both_links() {
    let names = ["P0", "P1", "P2"];
    let family = |p: u32| names[p as usize];
    let cand = |seq: &[u8], protein: usize, start: usize, n_term: bool, c_term: bool| Candidate {
        peptide: pep(seq),
        protein_index: protein,
        start_offset_in_protein: start,
        is_decoy: false,
        is_protein_n_term: n_term,
        is_protein_c_term: c_term,
    };
    let x = Crosslinker::dsso();
    let t = XlCandidates::from_candidates(
        vec![
            cand(b"AKLLK", 0, 20, false, true),
            cand(b"AKLLK", 1, 7, false, false),
            cand(b"GGKGGR", 1, 30, false, false),
        ],
        &x,
    );
    let row = |seq: &[u8]| {
        t.peptides()
            .iter()
            .find(|p| bare(p) == seq.to_vec())
            .unwrap()
    };
    let (a, b) = (row(b"AKLLK"), row(b"GGKGGR"));
    let at =
        |p: &XlPeptide, pos: usize| *p.sites.iter().find(|s| s.pos == pos && !s.n_term).unwrap();
    let k_b = at(b, 2);
    assert!(
        !linked_in_one_protein(a, &at(a, 4), b, &k_b, family),
        "K5 of AKLLK links only in P0, which lacks GGKGGR"
    );
    assert!(linked_in_one_protein(a, &at(a, 1), b, &k_b, family));
    let t = XlCandidates::from_candidates(
        vec![
            cand(b"MAGR", 0, 0, true, false),
            cand(b"MAGR", 2, 12, false, false),
            cand(b"GGKGGR", 2, 30, false, false),
        ],
        &x,
    );
    let row = |seq: &[u8]| {
        t.peptides()
            .iter()
            .find(|p| bare(p) == seq.to_vec())
            .unwrap()
    };
    let (n, b) = (row(b"MAGR"), row(b"GGKGGR"));
    let n_site = *n.sites.iter().find(|s| s.n_term).unwrap();
    assert!(
        !linked_in_one_protein(n, &n_site, b, &at(b, 2), family),
        "the N-terminus of MAGR is a protein N-terminus only in P0"
    );
}

#[test]
fn defaults_search_two_missing_isotopes_and_credit_stub_ions() {
    let cfg = XlConfig::new(Crosslinker::dsso());
    assert_eq!(cfg.isotope_offsets, 0..=2);
    assert_eq!(cfg.stub_weight, STUB_ION_WEIGHT);
    assert_eq!(cfg.secondary_site_penalty, SECONDARY_SITE_PENALTY);
}

#[test]
fn s_t_y_sites_of_an_nhs_ester_pay_the_secondary_site_penalty() {
    let x = crate::crosslinks::tests::linker("DSSO (K, S, T, Y, Protein N-term)");
    let p = pep(b"SAKTY");
    let at = |pos: usize, n_term: bool| LinkSite {
        pos,
        n_term,
        c_term: false,
    };
    assert_eq!(site_penalty(12.0, &p, &at(2, false), &x, 0), 0.0);
    assert_eq!(site_penalty(12.0, &p, &at(0, false), &x, 0), 12.0);
    assert_eq!(site_penalty(12.0, &p, &at(3, false), &x, 0), 12.0);
    assert_eq!(site_penalty(12.0, &p, &at(0, true), &x, 0), 0.0);
    assert_eq!(site_penalty(0.0, &p, &at(0, false), &x, 0), 0.0);
    let sda = crate::crosslinks::tests::linker("SDA");
    let any_end = (0..2).find(|&e| sda.ends[e].reacts_with(b'G')).unwrap();
    assert_eq!(site_penalty(12.0, &p, &at(0, false), &sda, any_end), 0.0);
}

#[test]
fn mass_pairs_find_full_and_half_pairs() {
    let cfg = XlConfig::new(Crosslinker::dsso());
    let thiol = cfg.linker.cleavage.as_ref().unwrap().stubs[1].mass;
    let (ma, mb) = (1500.0, 900.0);
    let prec = ma + mb + cfg.linker.intact;
    let dm = |m: f64| DoubletMass {
        mass: m,
        intensity: 1.0,
        n_charges: 1,
        isotope_confirmed: false,
        min_charge: 1,
    };
    let full = mass_pairs(&[], &[dm(ma), dm(mb)], prec, 0.01, 4, &cfg);
    assert_eq!(full.len(), 1);
    assert_eq!(full[0].kind, PairKind::Full);
    assert_eq!(full[0].b_stub_ions, 3);
    assert!((full[0].a_mass - ma).abs() < 1e-9 && (full[0].b_mass - mb).abs() < 1e-9);
    assert!(mass_pairs(&[], &[dm(ma)], prec, 0.01, 4, &cfg).is_empty());
    let stub_peak = [((mb + thiol) / 2.0 + PROTON, 10.0_f32)];
    let half = mass_pairs(&stub_peak, &[dm(ma)], prec, 0.01, 4, &cfg);
    assert_eq!(half.len(), 1);
    assert_eq!(half[0].kind, PairKind::Half);
    assert_eq!(half[0].iso, 0);
    assert_eq!(half[0].b_stub_ions, 1);
}

#[test]
fn two_peptides_linked_at_the_same_or_the_next_residue_of_one_protein_are_flagged() {
    use model::amino_acid::set::AminoAcidSetBuilder;
    use model::protein::{Protein, ProteinDb};
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: String::new(),
            sequence: b"MSEKAFKLFDDDETGKISFKNLKGSTPEDLRK".to_vec(),
            annotation: None,
        }],
    };
    let idx = crate::index::SearchIndex::from_target_db(&db, "XXX_");
    let aa = AminoAcidSetBuilder::new_standard().build().unwrap();
    let params = crate::params::SearchParams::default_tryptic(aa);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX_").unwrap();
    let table = XlCandidates::from_index(&prepared, &linker("DSS"));
    let sited: Vec<(&XlPeptide, LinkSite, i64)> = table
        .peptides()
        .iter()
        .filter(|p| !p.is_decoy)
        .flat_map(|p| {
            p.sites.iter().flat_map(move |s| {
                p.occurrences_at(s)
                    .iter()
                    .map(move |&(_, start)| (p, *s, start as i64 + s.pos as i64))
            })
        })
        .collect();
    let find = |want: &dyn Fn(i64) -> bool| {
        sited.iter().enumerate().find_map(|(i, a)| {
            sited[i + 1..]
                .iter()
                .find(|b| a.0.bare() != b.0.bare() && want(a.2 - b.2))
                .map(|b| (a, b))
        })
    };
    let (a, b) = find(&|d| d == 0).expect("two peptides sharing a linkable residue");
    assert!(link_sites_adjacent(&prepared, a.0, &a.1, b.0, &b.1));
    let (a, b) = find(&|d| d.abs() >= 2).expect("two peptides with distant sites");
    assert!(!link_sites_adjacent(&prepared, a.0, &a.1, b.0, &b.1));
}

#[test]
fn the_site_margin_is_the_lead_of_the_chosen_site_over_the_best_other_one() {
    let site = |pos: usize| xl::sites::LinkSite {
        pos,
        n_term: false,
        c_term: false,
    };
    let sites = [site(1), site(4), site(7)];
    assert_eq!(
        site_margin(&[30.0, 22.0, 25.0], &sites, &site(1)),
        Some(5.0)
    );
    assert_eq!(
        site_margin(&[30.0, 30.0, 25.0], &sites, &site(1)),
        Some(0.0),
        "a tie places nothing"
    );
    assert_eq!(
        site_margin(&[30.0], &sites[..1], &site(1)),
        None,
        "one link site"
    );
    assert_eq!(
        site_margin(&[30.0, f32::NEG_INFINITY], &sites[..2], &site(1)),
        None,
        "the other site was never scored"
    );
    let terminus = xl::sites::LinkSite {
        pos: 1,
        n_term: true,
        c_term: false,
    };
    let same_position = [site(1), terminus, site(7)];
    assert_eq!(
        site_margin(&[30.0, 30.0, 22.0], &same_position, &site(1)),
        Some(8.0),
        "a terminus on the linked residue is the same position"
    );
    assert_eq!(
        site_margin(&[30.0, 30.0], &same_position[..2], &terminus),
        None
    );
}

fn tie_table(n: usize) -> (XlCandidates, Vec<(u32, u32)>) {
    let residues = b"ADEGHLNQSTVY";
    let seq = |i: usize| -> Vec<u8> {
        let mut s = Vec::new();
        let mut x = i;
        for _ in 0..6 {
            s.push(residues[x % residues.len()]);
            x /= residues.len();
        }
        s.insert(3, b'K');
        s.push(b'R');
        s
    };
    let cand = |s: &[u8], protein: usize, is_decoy: bool| Candidate {
        peptide: pep(s),
        protein_index: protein,
        start_offset_in_protein: 0,
        is_decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    };
    let mut cands: Vec<Candidate> = (0..n).map(|i| cand(&seq(i), i, false)).collect();
    cands.extend((0..n).map(|i| {
        let mut d = seq(i);
        let last = d.len() - 1;
        d[..last].reverse();
        cand(&d, n + i, true)
    }));
    let table = XlCandidates::from_candidates(cands, &linker("DSSO"));
    let index_of = |s: &[u8]| table.peptides().iter().position(|p| p.bare() == s).unwrap() as u32;
    let pairs = (0..n)
        .map(|i| {
            let mut d = seq(i);
            let last = d.len() - 1;
            d[..last].reverse();
            (index_of(&seq(i)), index_of(&d))
        })
        .collect();
    (table, pairs)
}

fn tied_hit(pep: u32, score: f32) -> PeptideHit {
    PeptideHit {
        pep,
        site: xl::sites::LinkSite {
            pos: 3,
            n_term: false,
            c_term: false,
        },
        form: xl::crosslinker::LinkForm::Intact,
        score,
        form_scores: Default::default(),
        n_sites: 1,
        site_margin: None,
        gap_next: None,
        mass_err_ppm: 0.0,
        ms3: None,
    }
}

#[test]
fn a_tie_between_a_target_and_a_decoy_pair_is_not_settled_by_database_order() {
    let (table, pairs) = tie_table(200);
    let partner = tied_hit(pairs[0].0, 30.0);
    let mass_pair = MassPair {
        a_mass: 0.0,
        a_tol: 0.0,
        b_mass: 0.0,
        b_tol: 0.0,
        kind: PairKind::Half,
        iso: 0,
        b_stub_ions: 1,
    };
    let decoy_wins = pairs[1..]
        .iter()
        .filter(|&&(t, d)| {
            let target = PairCand {
                a: partner,
                b: tied_hit(t, 20.0),
                score: 20.0,
                pair: mass_pair,
            };
            let decoy = PairCand {
                a: partner,
                b: tied_hit(d, 20.0),
                score: 20.0,
                pair: mass_pair,
            };
            let a = pair_order(&table, &target, &decoy);
            let b = pair_order(&table, &decoy, &target);
            assert_eq!(a, b.reverse());
            a == std::cmp::Ordering::Less
        })
        .count();
    let share = decoy_wins as f64 / (pairs.len() - 1) as f64;
    assert!(
        (0.3..=0.7).contains(&share),
        "decoys win {share} of tied pairs"
    );
}

#[test]
fn the_stronger_peptide_settles_a_tie_of_pair_scores() {
    let (table, pairs) = tie_table(4);
    let weak = tied_hit(pairs[0].0, 20.0);
    let mass_pair = MassPair {
        a_mass: 0.0,
        a_tol: 0.0,
        b_mass: 0.0,
        b_tol: 0.0,
        kind: PairKind::Half,
        iso: 0,
        b_stub_ions: 1,
    };
    let strong = PairCand {
        a: weak,
        b: tied_hit(pairs[1].1, 45.0),
        score: 20.0,
        pair: mass_pair,
    };
    let plain = PairCand {
        a: weak,
        b: tied_hit(pairs[2].0, 25.0),
        score: 20.0,
        pair: mass_pair,
    };
    assert_eq!(
        pair_order(&table, &strong, &plain),
        std::cmp::Ordering::Greater
    );
}

#[test]
fn ties_at_the_per_mass_cut_keep_decoys_as_often_as_targets() {
    let (table, pairs) = tie_table(200);
    let decoys_kept = pairs
        .iter()
        .filter(|&&(t, d)| {
            let kept = rank_hits(vec![tied_hit(t, 12.0), tied_hit(d, 12.0)], &table, 1);
            kept[0].pep == d
        })
        .count();
    let share = decoys_kept as f64 / pairs.len() as f64;
    assert!(
        (0.3..=0.7).contains(&share),
        "decoys kept {share} of tied cuts"
    );
}

fn il_cand(seq: &[u8], protein: usize, decoy: bool) -> Candidate {
    Candidate {
        peptide: pep(seq),
        protein_index: protein,
        start_offset_in_protein: 3,
        is_decoy: decoy,
        is_protein_n_term: false,
        is_protein_c_term: false,
    }
}

fn bare(p: &XlPeptide) -> Vec<u8> {
    p.peptide.residues.iter().map(|aa| aa.residue).collect()
}

#[test]
fn peptides_that_differ_only_by_i_and_l_are_one_candidate_of_both_proteins() {
    for (a, b) in [
        (il_cand(b"LAKR", 0, false), il_cand(b"IAKR", 1, false)),
        (il_cand(b"IAKR", 1, false), il_cand(b"LAKR", 0, false)),
    ] {
        let t = XlCandidates::from_candidates(vec![a, b], &Crosslinker::dsso());
        assert_eq!(t.peptides().len(), 1);
        let p = &t.peptides()[0];
        assert_eq!(p.proteins, vec![0, 1]);
        assert_eq!(p.occurrences, vec![(0, 3), (1, 3)]);
        let k = p.sites.iter().find(|s| !s.n_term).unwrap();
        assert_eq!(p.occurrences_at(k), &[(0, 3), (1, 3)]);
        assert_eq!(bare(p), b"IAKR".to_vec());
        assert!(!p.is_decoy);
    }
}

#[test]
fn i_and_l_stay_apart_when_a_linker_end_reacts_with_only_one_of_them() {
    let kl = linker("DSS (K, L)");
    assert!(!folds_il(&kl));
    assert!(folds_il(&Crosslinker::dsso()));
    for (target, decoy) in [(b"AIKR", b"ALKR"), (b"ALKR", b"AIKR")] {
        let t = XlCandidates::from_candidates(
            vec![il_cand(target, 0, false), il_cand(decoy, 1, true)],
            &kl,
        );
        assert_eq!(t.peptides().len(), 2, "{target:?} and {decoy:?}");
        for p in t.peptides() {
            let seq = bare(p);
            let from_decoy = seq == decoy.to_vec();
            assert_eq!(p.proteins, vec![u32::from(from_decoy)]);
            let mut pos: Vec<usize> = p
                .sites
                .iter()
                .filter(|s| !s.n_term)
                .map(|s| s.pos)
                .collect();
            pos.sort_unstable();
            let want: Vec<usize> = if seq == b"ALKR".to_vec() {
                vec![1, 2]
            } else {
                vec![2]
            };
            assert_eq!(pos, want, "{seq:?}");
            for s in p.sites.iter().filter(|s| !s.n_term) {
                let twin_has_it = s.pos == 2;
                assert_eq!(
                    p.is_decoy_at(s),
                    from_decoy && !twin_has_it,
                    "{seq:?} at {}",
                    s.pos
                );
            }
        }
    }
    let pick = candidate_key(&pep(b"AIKR"), folds_il(&kl));
    assert_ne!(pick, candidate_key(&pep(b"ALKR"), folds_il(&kl)));
}

#[test]
fn the_reported_twin_does_not_depend_on_target_or_decoy_origin() {
    let pick = |a: Candidate, b: Candidate| {
        let t = XlCandidates::from_candidates(vec![a, b], &Crosslinker::dsso());
        assert_eq!(t.peptides().len(), 1);
        (bare(&t.peptides()[0]), t.peptides()[0].is_decoy)
    };
    assert_eq!(
        pick(il_cand(b"LAKR", 0, false), il_cand(b"IAKR", 1, true)),
        (b"IAKR".to_vec(), false)
    );
    assert_eq!(
        pick(il_cand(b"LAKR", 0, true), il_cand(b"IAKR", 1, false)),
        (b"IAKR".to_vec(), false)
    );
    assert_eq!(
        pick(il_cand(b"LAKR", 0, true), il_cand(b"IAKR", 1, true)),
        (b"IAKR".to_vec(), true)
    );
}

#[test]
fn the_open_index_finds_both_i_l_twins_under_their_merged_row() {
    use model::amino_acid::set::AminoAcidSetBuilder;
    use model::protein::{Protein, ProteinDb};
    let prot = |acc: &str, seq: &[u8]| Protein {
        accession: acc.into(),
        description: String::new(),
        sequence: seq.to_vec(),
        annotation: None,
    };
    let db = ProteinDb {
        proteins: vec![
            prot("P1", b"MSEKAFKLFDDDETGKISFKNLK"),
            prot("P2", b"MSEKAFKIFDDDETGKISFKNLK"),
        ],
    };
    let idx = crate::index::SearchIndex::from_target_db(&db, "XXX_");
    let aa = AminoAcidSetBuilder::new_standard().build().unwrap();
    let params = crate::params::SearchParams::default_tryptic(aa);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX_").unwrap();
    let table = XlCandidates::from_index(&prepared, &linker("DSS"));
    let twins: Vec<&XlPeptide> = table
        .peptides()
        .iter()
        .filter(|p| !p.is_decoy && matches!(bare(p).as_slice(), b"AFKLFDDDETGK" | b"AFKIFDDDETGK"))
        .collect();
    assert_eq!(twins.len(), 1, "one candidate for the I/L twins");
    assert_eq!(twins[0].proteins.len(), 2);
    let open = table.open.as_ref().unwrap();
    let row = open
        .row_of
        .get(&candidate_key(&twins[0].peptide, true))
        .copied();
    assert!(row.is_some());
    for seq in [b"AFKLFDDDETGK".as_slice(), b"AFKIFDDDETGK"] {
        assert_eq!(
            open.row_of.get(&candidate_key(&pep(seq), true)).copied(),
            row
        );
    }

    let table = XlCandidates::from_index(&prepared, &linker("DSS (K, L)"));
    let open = table.open.as_ref().unwrap();
    assert!(!open.fold_il);
    let mut rows = Vec::new();
    for seq in [b"AFKLFDDDETGK".as_slice(), b"AFKIFDDDETGK"] {
        let r = open
            .row_of
            .get(&candidate_key(&pep(seq), false))
            .copied()
            .unwrap();
        let p = &table.peptides()[r as usize];
        assert_eq!(bare(p), seq.to_vec());
        assert_eq!(p.proteins.len(), 1);
        rows.push(r);
    }
    assert_ne!(rows[0], rows[1], "a K,L end keeps the I/L twins apart");
}

#[test]
fn the_order_key_tells_apart_a_modification_at_another_residue() {
    use model::modification::{ModLocation, Modification, ResidueSpec};
    let ox: &'static Modification = Box::leak(Box::new(Modification {
        name: "Oxidation".into(),
        mass_delta: 15.994915,
        residue: ResidueSpec::Specific(b'M'),
        location: ModLocation::Anywhere,
        fixed: false,
        accession: None,
        neutral_losses: Vec::new(),
        loss_class: 0,
        annotated_site_mass: None,
        blocks_cleavage: false,
        diagnostic_ions: Vec::new(),
        parts: Vec::new(),
    }));
    let oxidised_at = |i: usize| {
        let mut p = pep(b"MAMKR");
        p.residues[i] = p.residues[i].clone().with_mod(ox);
        Candidate {
            peptide: p,
            ..il_cand(b"MAMKR", i, false)
        }
    };
    let table =
        XlCandidates::from_candidates(vec![oxidised_at(0), oxidised_at(2)], &Crosslinker::dsso());
    assert_eq!(table.peptides().len(), 2);
    let keys: Vec<u64> = (0..2)
        .map(|i| hit_order_key(&table, &tied_hit(i, 20.0)))
        .collect();
    assert_ne!(keys[0], keys[1]);
}

#[test]
fn a_table_kept_for_its_results_reads_the_same_peptides_by_their_new_ids() {
    let (mut table, pairs) = tie_table(20);
    let with_csm = |a: u32, b: u32| {
        let mut r = trial(3, "PEPTIDEK", 10.0, None);
        if let Some(c) = r.csm.as_mut() {
            c.alpha.pep = a;
            c.beta.pep = b;
        }
        r
    };
    let mut oracle_only = trial(3, "PEPTIDEK", 10.0, None);
    oracle_only.csm = None;
    oracle_only.oracle = Some(OracleResult {
        n_pairs: 1,
        csm_pair: None,
        best: Some((pairs[10].0, pairs[2].1, 5.0)),
        class: None,
        doublet_support: (false, false),
    });
    let mut results = vec![
        with_csm(pairs[5].0, pairs[3].1),
        oracle_only,
        with_csm(pairs[5].0, pairs[5].0),
        with_csm(pairs[17].1, pairs[0].0),
    ];
    let ids = |rs: &[XlSpectrumResult]| -> Vec<u32> {
        rs.iter()
            .flat_map(|r| {
                let csm = r.csm.iter().flat_map(|c| [c.alpha.pep, c.beta.pep]);
                let oracle = r.oracle.iter().filter_map(|o| o.best);
                csm.chain(oracle.flat_map(|(i, j, _)| [i, j]))
            })
            .collect()
    };
    let read = |t: &XlCandidates, rs: &[XlSpectrumResult]| -> Vec<(String, bool, Vec<u32>)> {
        ids(rs)
            .into_iter()
            .map(|i| {
                let p = &t.peptides()[i as usize];
                (p.peptide.to_proforma(), p.is_decoy, p.proteins.clone())
            })
            .collect()
    };
    let before_ids = ids(&results);
    let before = read(&table, &results);
    let mut distinct = before_ids.clone();
    distinct.sort_unstable();
    distinct.dedup();
    assert!(table.peptides().len() > 20);
    table.retain_for(&mut results);
    assert_eq!(read(&table, &results), before);
    assert_eq!(table.peptides().len(), distinct.len());
    let moved: Vec<(u32, u32)> = before_ids.into_iter().zip(ids(&results)).collect();
    for &(a, x) in &moved {
        for &(b, y) in &moved {
            assert_eq!(
                a.cmp(&b),
                x.cmp(&y),
                "the new ids keep the order of the old"
            );
        }
    }
    assert!(!table.has_open_index());
    for (i, p) in table.peptides().iter().enumerate() {
        assert_eq!(table.index().mass(i as u32), p.peptide.mass());
    }
}
