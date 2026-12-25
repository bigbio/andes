//! Unit tests of the memory-budget split of a chunk: a chunk whose fragment index does not
//! fit is searched as pieces by precursor mass, with the PSMs of the unsplit search.

use super::*;
use crate::params::ScoreMode;
use model::{AminoAcid, AminoAcidSetBuilder, Protein, ProteinDb};
use scoring_crate::psm::ions::predict_by_ions;

fn peptide(residues: &[u8]) -> Peptide {
    let aas: Vec<AminoAcid> = residues
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    Peptide::new(aas, b'K', b'K')
}

fn spectrum(precursor_mz: f64, charge: i32, peptides: &[&Peptide]) -> Spectrum {
    let mut peaks: Vec<(f64, f32)> = peptides
        .iter()
        .flat_map(|p| predict_by_ions(p, 1..=1))
        .map(|ion| (ion.mz, 100.0_f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    Spectrum {
        title: "split".into(),
        precursor_mz,
        precursor_intensity: None,
        precursor_charge: Some(charge),
        rt_seconds: None,
        scan: None,
        peaks,
        activation_method: None,
        isolation_lower_offset: None,
        isolation_upper_offset: None,
        isolation_target_mz: None,
        mobility_window: None,
    }
}

fn precursor_mz(p: &Peptide, charge: i32) -> f64 {
    (p.mass() + f64::from(charge) * PROTON) / f64::from(charge)
}

fn database() -> SearchIndex {
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: "".into(),
            sequence: b"GKDAFLGSFLYEYSRKSAFLWEYSPLLTNNGVRKLVNELTEFAKTVVADESHAGAEK".to_vec(),
            annotation: None,
        }],
    };
    SearchIndex::from_target_db(&db, "XXX")
}

fn nothing_fits() -> Option<u64> {
    Some(0)
}

fn ample_budget() -> Option<u64> {
    Some(1 << 40)
}

type Key = (usize, u8, u32, u32, i32, (String, bool), Vec<(String, bool)>);

fn keys(s: &PreparedSearch, queues: Vec<TopNQueue>) -> Vec<Vec<Key>> {
    let candidate = |i: u32| (s.candidate_peptide(i).to_string(), s.candidate_is_decoy(i));
    queues
        .into_iter()
        .map(|q| {
            let mut v: Vec<Key> = q
                .into_sorted_vec()
                .iter()
                .map(|p| {
                    let mut all: Vec<_> = p.candidate_idxs.iter().map(|&i| candidate(i)).collect();
                    all.sort_unstable();
                    (
                        p.spectrum_idx,
                        p.charge_used,
                        p.score.to_bits(),
                        p.rank_score.to_bits(),
                        p.edge_score,
                        candidate(p.primary_candidate_idx()),
                        all,
                    )
                })
                .collect();
            v.sort_unstable();
            v
        })
        .collect()
}

#[test]
fn a_chunk_that_does_not_fit_is_searched_in_pieces_with_the_same_psms() {
    let idx = database();
    let a = peptide(b"LVNELTEFAK");
    let b = peptide(b"TVVADESHAGAEK");
    let c = peptide(b"DAFLGSFLYEYSR");
    let d = peptide(b"SAFLWEYSPLLTNNGVR");
    let in_mass_order = [
        spectrum(precursor_mz(&a, 2), 2, &[&a]),
        spectrum(precursor_mz(&b, 2), 2, &[&b]),
        spectrum(precursor_mz(&c, 3), 3, &[&c, &d]),
        spectrum(precursor_mz(&d, 2), 2, &[&d]),
    ];
    let shuffled = [
        in_mass_order[2].clone(),
        in_mass_order[0].clone(),
        in_mass_order[3].clone(),
        in_mass_order[1].clone(),
    ];
    for spectra in [&in_mass_order, &shuffled] {
        for (mode, top_k) in [
            (ScoreMode::Rank, 1),
            (ScoreMode::Rank, 100),
            (ScoreMode::Strong, 1),
        ] {
            let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
            let mut params = SearchParams::default_tryptic(aa_set);
            params.charge_range = 2..=4;
            params.fragment_index_top_k = top_k;
            params.score_mode = mode;
            let scorer = crate::engine::coisolation::tests::tiny_scorer();
            let mut whole =
                PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
            whole.set_index_budget(None);
            let mut pieces =
                PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
            pieces.set_index_budget(Some(nothing_fits));

            let unsplit = keys(&whole, whole.run_chunk(spectra, 3));
            let split = keys(&pieces, pieces.run_chunk(spectra, 3));

            assert_eq!(whole.index_splits(), 0);
            assert_eq!(
                (pieces.index_splits(), pieces.index_split_pieces()),
                (1, 4),
                "four spectra far apart in mass are cut into one spectrum each in one split"
            );
            assert!(unsplit.iter().any(|q| !q.is_empty()), "{mode:?} {top_k}");
            assert_eq!(unsplit, split, "{mode:?} top_k {top_k}");
            for (i, q) in split.iter().enumerate() {
                assert!(q.iter().all(|k| k.0 == 3 + i), "spectrum {i}");
            }
        }
    }
}

#[test]
fn a_chunk_under_twice_the_floor_is_built_whatever_the_budget() {
    let idx = database();
    let c = peptide(b"DAFLGSFLYEYSR");
    let mz = precursor_mz(&c, 3);
    let width_da = 2.0 * crate::fragments::index::INDEX_SLICE_MIN_DA - 0.5;
    let spectra = [
        spectrum(mz, 3, &[&c]),
        spectrum(mz + width_da / 6.0, 3, &[&c]),
        spectrum(mz + width_da / 3.0, 3, &[&c]),
    ];
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.fragment_index_top_k = 1;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    prepared.set_index_budget(Some(nothing_fits));
    let queues = prepared.run_chunk(&spectra, 0);
    assert_eq!(prepared.index_splits(), 0);
    assert_eq!(prepared.index_split_pieces(), 0);
    assert_eq!(queues.len(), 3);
    assert!(!queues[0].is_empty());
}

#[test]
fn the_pieces_of_a_split_are_capped_by_the_floor() {
    let idx = database();
    let c = peptide(b"DAFLGSFLYEYSR");
    let mz = precursor_mz(&c, 3);
    let step_mz = 1.2 * crate::fragments::index::INDEX_SLICE_MIN_DA / 3.0;
    let spectra: Vec<Spectrum> = (0..4)
        .map(|i| spectrum(mz + f64::from(i) * step_mz, 3, &[&c]))
        .collect();
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.fragment_index_top_k = 1;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut whole = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    whole.set_index_budget(None);
    let mut pieces =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    pieces.set_index_budget(Some(nothing_fits));
    let unsplit = keys(&whole, whole.run_chunk(&spectra, 0));
    let split = keys(&pieces, pieces.run_chunk(&spectra, 0));
    assert_eq!(
        (pieces.index_splits(), pieces.index_split_pieces()),
        (1, 3),
        "a 36 Da chunk holds three pieces of 10 Da, and its 12 Da last piece is not split again"
    );
    assert!(!unsplit[0].is_empty());
    assert_eq!(unsplit, split);
}

#[test]
fn open_shortlists_sliced_and_unsliced_match() {
    let idx = database();
    let a = peptide(b"LVNELTEFAK");
    let b = peptide(b"TVVADESHAGAEK");
    let c = peptide(b"DAFLGSFLYEYSR");
    let spectra = [
        spectrum(precursor_mz(&a, 2), 2, &[&a]),
        spectrum(precursor_mz(&b, 2), 2, &[&b]),
        spectrum(precursor_mz(&c, 3), 3, &[&c]),
    ];
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    let open = crate::params::OpenSearch {
        delta_min: -100.0,
        delta_max: 300.0,
        top_k: 10,
    };
    params.precursor_tolerance = open.precursor_tolerance();
    params.open_search = Some(open);
    params.isotope_error_range = 0..=2;
    params.max_variable_mods_per_peptide = 0;
    params.fragment_index_top_k = 10;
    params.charge_range = 2..=4;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let mut prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    prepared.set_index_budget(Some(ample_budget));

    let one = prepared
        .open_shortlists_with_target(&spectra, &params, u64::MAX)
        .unwrap();
    let many = prepared
        .open_shortlists_with_target(&spectra, &params, 1)
        .unwrap();
    let mut no_cache =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    no_cache.set_index_budget(Some(nothing_fits));
    let fallback = no_cache
        .open_shortlists_with_target(&spectra, &params, 1)
        .unwrap();
    for z in 2..=4u8 {
        for (a, b) in one.iter().zip(&many) {
            let fa: Vec<OpenFormRef> = a
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            let fb: Vec<OpenFormRef> = b
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            assert_eq!(fa, fb, "charge {z}");
        }
        for (a, b) in many.iter().zip(&fallback) {
            let fa: Vec<OpenFormRef> = a
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            let fb: Vec<OpenFormRef> = b
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            assert_eq!(fa, fb, "fallback charge {z}");
        }
    }
    assert!(
        one.iter().any(|s| (2..=4u8).any(|z| s.forms_for(z).is_some_and(|f| !f.is_empty()))),
        "the open shortlist found candidates"
    );
    let one_queues = prepared.run_chunk_open(&spectra, 0, &one, &params);
    let many_queues = prepared.run_chunk_open(&spectra, 0, &many, &params);
    assert_eq!(keys(&prepared, one_queues), keys(&prepared, many_queues));
}

#[test]
fn open_shortlists_with_variable_mods_sliced_and_unsliced_match() {
    let idx = database();
    let a = peptide(b"LVNELTEFAK");
    let b = peptide(b"TVVADESHAGAEK");
    let c = peptide(b"DAFLGSFLYEYSR");
    let spectra = [
        spectrum(precursor_mz(&a, 2), 2, &[&a]),
        spectrum(precursor_mz(&b, 2), 2, &[&b]),
        spectrum(precursor_mz(&c, 3), 3, &[&c]),
    ];
    let phospho = model::Modification::new(
        "Phospho",
        79.966331,
        model::ResidueSpec::Specific(b'S'),
        model::ModLocation::Anywhere,
        false,
    );
    let aa_set = AminoAcidSetBuilder::new_standard()
        .add_variable_mod(phospho)
        .build()
        .unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    let open = crate::params::OpenSearch {
        delta_min: -100.0,
        delta_max: 300.0,
        top_k: 10,
    };
    params.precursor_tolerance = open.precursor_tolerance();
    params.open_search = Some(open);
    params.isotope_error_range = 0..=2;
    params.max_variable_mods_per_peptide = 1;
    params.fragment_index_top_k = 10;
    params.charge_range = 2..=4;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared =
        PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();

    let one = prepared
        .open_shortlists_with_target(&spectra, &params, u64::MAX)
        .unwrap();
    let many = prepared
        .open_shortlists_with_target(&spectra, &params, 1)
        .unwrap();
    for z in 2..=4u8 {
        for (a, b) in one.iter().zip(&many) {
            let fa: Vec<OpenFormRef> = a
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            let fb: Vec<OpenFormRef> = b
                .forms_for(z)
                .map(|f| f.to_vec())
                .unwrap_or_default();
            assert_eq!(fa, fb, "charge {z}");
        }
    }
    assert!(
        one.iter().any(|s| (2..=4u8).any(|z| s.forms_for(z).is_some_and(|f| !f.is_empty()))),
        "the open shortlist found candidates"
    );
    let one_queues = prepared.run_chunk_open(&spectra, 0, &one, &params);
    let many_queues = prepared.run_chunk_open(&spectra, 0, &many, &params);
    assert_eq!(keys(&prepared, one_queues), keys(&prepared, many_queues));
}

/// Pseudo-random numbers for the streamed search's test, the same on every run.
struct Draw(u64);

impl Draw {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) % n
    }
}

fn random_database(draw: &mut Draw, proteins: usize) -> SearchIndex {
    let residues = b"AAGGLLLIVSSTTPEEDDKKRRNQFYWMCH";
    let proteins = (0..proteins)
        .map(|i| Protein {
            accession: format!("P{i}"),
            description: "".into(),
            sequence: (0..300).map(|_| residues[draw.below(residues.len() as u64) as usize]).collect(),
            annotation: None,
        })
        .collect();
    SearchIndex::from_target_db(&ProteinDb { proteins }, "XXX")
}

fn random_spectrum(draw: &mut Draw, i: u64) -> Spectrum {
    let k = peptide(b"LVNELTEFAK");
    let charge = 2 + (i % 3) as i32;
    let mut s = spectrum(350.0 + draw.below(700_000) as f64 / 1000.0, charge, &[&k]);
    s.peaks = (0..40 + draw.below(260))
        .map(|_| (100.0 + draw.below(1_500_000) as f64 / 1000.0, (1 + draw.below(9)) as f32 * 0.1))
        .collect();
    s.peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    if i % 7 == 0 {
        s.precursor_charge = None;
    }
    s
}

#[test]
fn streaming_the_database_past_the_spectra_gives_the_shortlists_of_the_fragment_index() {
    let mut draw = Draw(7);
    let idx = random_database(&mut draw, 40);
    let spectra: Vec<Spectrum> = (0..1500).map(|i| random_spectrum(&mut draw, i)).collect();
    let variable = |name: &str, mass, residue, location| {
        model::Modification::new(name, mass, residue, location, false)
    };
    let any = model::ModLocation::Anywhere;
    let plain = AminoAcidSetBuilder::new_standard().build().unwrap();
    let modified = AminoAcidSetBuilder::new_standard()
        .add_variable_mod(variable("Oxidation", 15.994915, model::ResidueSpec::Specific(b'M'), any))
        .add_variable_mod(variable("Water loss", -18.010565, model::ResidueSpec::Specific(b'E'), any))
        .build()
        .unwrap();
    for (aa_set, max_mods, tolerance) in [(plain.clone(), 0, 0.02), (modified, 2, 0.02), (plain, 0, 0.5)] {
        let mut params = SearchParams::default_tryptic(aa_set);
        let open = crate::params::OpenSearch { delta_min: -150.0, delta_max: 500.0, top_k: 25 };
        params.precursor_tolerance = open.precursor_tolerance();
        params.open_search = Some(open);
        params.isotope_error_range = 0..=2;
        params.max_variable_mods_per_peptide = max_mods;
        params.fragment_index_top_k = 25;
        params.charge_range = 2..=4;
        let scorer = crate::engine::coisolation::tests::tiny_scorer();
        let prepared =
            PreparedSearch::prepare_in_memory(&idx, &params, &scorer, tolerance, "XXX").unwrap();
        let indexed = prepared.open_shortlists_with_target(&spectra, &params, u64::MAX).unwrap();
        let mut full = 0;
        for bytes in [u64::MAX, 2_000_000, 1] {
            if bytes == 1 && max_mods > 0 {
                continue;
            }
            let few = if bytes == 1 { 40 } else { spectra.len() };
            let streamed = prepared.open_shortlists_within(&spectra[..few], &params, bytes);
            for (i, (a, b)) in streamed.iter().zip(&indexed).enumerate() {
                for z in 2..=4u8 {
                    assert_eq!(a.forms_for(z), b.forms_for(z), "spectrum {i}, charge {z}, {bytes} bytes");
                    full += usize::from(a.forms_for(z).is_some_and(|f| f.len() == 25));
                }
            }
        }
        assert!(full > 1000, "the cut to the best forms is exercised: {full}");
    }
}
