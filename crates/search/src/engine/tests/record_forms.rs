use super::*;
use model::{AminoAcidSetBuilder, Protein, ProteinDb};

#[test]
fn the_forms_in_a_window_are_the_ones_a_scan_of_every_form_finds_in_the_same_order() {
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: "".into(),
            sequence: b"MKWVTFISLLRKDAFLGSFLYEYSRKMPEPTMDEKAMMPLEKTWQRGTMLK".to_vec(),
            annotation: None,
        }],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let params = SearchParams::default_tryptic(aa_set);
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    let mut cands = prepared.candidates_where(|_, _| true);
    cands.reverse();
    let masses: Vec<i32> = cands
        .iter()
        .map(|c| c.peptide.nominal_residue_mass())
        .collect();
    let forms = RecordForms::new(cands);
    let (lo, hi) = (
        masses.iter().copied().min().unwrap_or(0),
        masses.iter().copied().max().unwrap_or(0),
    );
    assert!(hi > lo);
    let mut picked = Vec::new();
    for start in (lo - 3..=hi + 3).step_by(7) {
        for windows in [
            vec![(start, start + 4)],
            vec![(start, start + 40), (start + 20, start + 90)],
            vec![(start + 50, start + 60), (start, start + 2)],
            vec![(start + 5, start)],
        ] {
            let scan: Vec<u32> = (0..masses.len() as u32)
                .filter(|&i| {
                    let m = masses[i as usize];
                    windows.iter().any(|&(a, b)| m >= a && m <= b)
                })
                .collect();
            forms.in_windows(&windows, &mut picked);
            assert_eq!(picked, scan, "windows {windows:?}");
        }
    }
}

fn spectrum_of(peptide: &[u8], charge: i32) -> (Spectrum, Peptide) {
    use model::AminoAcid;
    use scoring_crate::psm::ions::predict_by_ions;
    let aas: Vec<AminoAcid> = peptide
        .iter()
        .map(|&r| AminoAcid::standard(r).unwrap())
        .collect();
    let p = Peptide::new(aas, b'K', b'K');
    let mut peaks: Vec<(f64, f32)> = predict_by_ions(&p, 1..=1)
        .into_iter()
        .map(|ion| (ion.mz, 100.0_f32))
        .collect();
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let z = f64::from(charge);
    let spectrum = Spectrum {
        title: String::from_utf8_lossy(peptide).into_owned(),
        precursor_mz: (p.mass() + z * PROTON) / z,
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
        faims_cv: None,
    };
    (spectrum, p)
}

#[test]
fn a_spectrum_finds_the_same_matches_whatever_the_other_spectra_of_its_chunk() {
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: "".into(),
            sequence: b"GKDAFLGSFLYEYSRKSAFLWEYSPLLTNNGVRKLVNELTEFAKTCVADESHAGCEKMPEPTMDEK"
                .to_vec(),
            annotation: None,
        }],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let aa_set = AminoAcidSetBuilder::new_standard().build().unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.fragment_index_top_k = 0;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let spectra: Vec<Spectrum> = [
        (&b"DAFLGSFLYEYSR"[..], 2),
        (&b"SAFLWEYSPLLTNNGVR"[..], 3),
        (&b"LVNELTEFAK"[..], 2),
        (&b"TCVADESHAGCEK"[..], 2),
        (&b"MPEPTMDEK"[..], 2),
    ]
    .into_iter()
    .map(|(p, z)| spectrum_of(p, z).0)
    .collect();
    type Top = Option<(u8, u32, u32, String, bool)>;
    let top = |s: &PreparedSearch, q: &TopNQueue| -> Top {
        q.peek_top().map(|p| {
            let i = p.primary_candidate_idx();
            (
                p.charge_used,
                p.score.to_bits(),
                p.rank_score.to_bits(),
                s.candidate_peptide(i).to_string(),
                s.candidate_is_decoy(i),
            )
        })
    };
    let alone: Vec<Top> = spectra
        .iter()
        .map(|spec| {
            let s = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
            let q = s.run_chunk_for_top(std::slice::from_ref(spec), 0, &params);
            top(&s, &q[0])
        })
        .collect();
    assert!(alone.iter().all(Option::is_some));
    let together = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    let reversed: Vec<Spectrum> = spectra.iter().rev().cloned().collect();
    let mut found: Vec<Top> = together
        .run_chunk_for_top(&reversed, 0, &params)
        .iter()
        .map(|q| top(&together, q))
        .collect();
    found.reverse();
    assert_eq!(found, alone);
}

#[test]
fn a_window_left_out_of_the_chunk_cache_gives_the_same_candidates_as_a_cached_one() {
    let db = ProteinDb {
        proteins: vec![Protein {
            accession: "P1".into(),
            description: "".into(),
            sequence: b"GKDAFLGSFLYEYSRKSAFLWEYSPLLTNNGVRKLVNELTEFAKTCVADESHAGCEKMPEPTMDEKMMPLEK"
                .to_vec(),
            annotation: None,
        }],
    };
    let idx = SearchIndex::from_target_db(&db, "XXX");
    let mods = model::modification::spec::parse_mod_list("Oxidation (M)", false).unwrap();
    let aa_set = AminoAcidSetBuilder::new_standard()
        .add_mods(mods)
        .build()
        .unwrap();
    let mut params = SearchParams::default_tryptic(aa_set);
    params.fragment_index_top_k = 0;
    let scorer = crate::engine::coisolation::tests::tiny_scorer();
    let prepared = PreparedSearch::prepare_in_memory(&idx, &params, &scorer, 0.02, "XXX").unwrap();
    let keys: Vec<MmapWindowKey> = [
        (&b"DAFLGSFLYEYSR"[..], 2),
        (&b"SAFLWEYSPLLTNNGVR"[..], 3),
        (&b"LVNELTEFAK"[..], 2),
        (&b"MPEPTMDEK"[..], 2),
        (&b"MMPLEK"[..], 1),
    ]
    .into_iter()
    .map(|(p, z)| mmap_window_key(&spectrum_of(p, z).0, &params))
    .collect();
    let mut windows: Vec<(i32, i32)> = keys.iter().flatten().copied().collect();
    windows.sort_unstable();
    windows.dedup();
    let mi = &prepared.mmap_index;
    let (records, all) = super::run::chunk_window_records(mi, &params, &windows, usize::MAX);
    let total: usize = all.values().map(Vec::len).sum();
    assert_eq!(all.len(), windows.len());
    let largest = all.values().map(Vec::len).max().unwrap_or(0);
    assert!(largest > 0 && total > largest);
    let (none_records, none) = super::run::chunk_window_records(mi, &params, &windows, 0);
    assert!(none.values().all(Vec::is_empty));
    let mut a: Vec<BaseRecordKey> = records.keys().copied().collect();
    let mut b: Vec<BaseRecordKey> = none_records.keys().copied().collect();
    a.sort_unstable();
    b.sort_unstable();
    assert_eq!(a, b);
    let (_, some) = super::run::chunk_window_records(mi, &params, &windows, largest);
    assert!(!some.is_empty() && some.len() < windows.len());
    assert!(some.values().map(Vec::len).sum::<usize>() <= largest);
    let forms = |records: &FxHashMap<BaseRecordKey, IndexRecord>| {
        records
            .iter()
            .map(|(&k, rec)| (k, RecordForms::new(expand_base_record(&idx, &params, rec))))
            .collect::<FxHashMap<_, _>>()
    };
    let caches = [
        MmapRecordCache {
            windows: all,
            forms: forms(&records),
        },
        MmapRecordCache {
            windows: some,
            forms: forms(&records),
        },
        MmapRecordCache {
            windows: none,
            forms: FxHashMap::default(),
        },
    ];
    let listed = |cands: Vec<Candidate>| -> Vec<String> {
        cands
            .iter()
            .map(|c| {
                format!(
                    "{} {} {} {}",
                    c.peptide, c.protein_index, c.start_offset_in_protein, c.is_decoy
                )
            })
            .collect()
    };
    for key in &keys {
        let alone = listed(prepared.expand_mmap_window_candidates(&params, key, None));
        assert!(!alone.is_empty());
        for cache in &caches {
            let found = prepared.expand_mmap_window_candidates(&params, key, Some(cache));
            assert_eq!(listed(found), alone, "windows {key:?}");
        }
    }
}
