use super::*;
use onnx_infer::predictors::form::parse_peptide;

#[test]
fn interference_removes_the_lower_coeluting_sharer_only() {
    let (_, m) = parse_peptide("K.PEPTIDEK.L").unwrap();
    let (_, other) = parse_peptide("K.WWHHWWR.L").unwrap();
    let f = fragment_bins(&m, 2);
    assert_eq!(f.len(), 14);
    assert_eq!(fragment_bins(&m, 3).len(), 28);
    let p = |key, score, rt, mob, frags: &Vec<i64>| Coeluting {
        key,
        score,
        rt,
        mob,
        seq: format!("S{key}"),
        frags: frags.clone(),
    };
    let g = fragment_bins(&other, 2);
    let mut ps = vec![
        p(0, 5.0, 100.0, (10, 30), &f),
        p(1, 4.0, 101.0, (20, 40), &f),
        p(2, 3.0, 110.0, (20, 40), &f),
        p(3, 2.0, 100.0, (30, 50), &f),
        p(4, 1.0, 100.5, (10, 30), &g),
    ];
    let hit = interfered(&mut ps, (0.5, 4.0));
    let by_key: Vec<bool> = (0..5)
        .map(|k| hit[ps.iter().position(|x| x.key == k).unwrap()])
        .collect();
    // 1 is beaten by 0 (1 s apart, slices overlap); 2 is 9 s from 1 and 10 s from 0; 3 only
    // touches 0's slice edge but overlaps 1; 4 shares no fragment with any.
    assert_eq!(by_key, [false, true, false, true, false]);
    let mut touching = vec![p(0, 5.0, 100.0, (10, 30), &f), p(1, 4.0, 100.0, (30, 50), &f)];
    assert_eq!(interfered(&mut touching, (0.5, 4.0)), [false, false], "touching slices");
}

#[test]
fn interference_estimate_finds_the_coelution_scale_and_a_safe_share() {
    // Chance pairs over 0-200 s: shares 0..0.3 spread evenly (the null). Co-eluting pairs within
    // 2 s: share 0.6. The excess fades at 2 s; 0.3 is the null's top, so F is the first grid
    // value above it.
    let null = |n: usize| -> Vec<(f64, f64)> {
        (0..n)
            .map(|i| (i as f64 * 200.0 / n as f64, (i % 300) as f64 / 1000.0))
            .collect()
    };
    let mut pairs = null(40_000);
    pairs.extend((0..400).map(|i| (i as f64 * 2.0 / 400.0, 0.6)));
    let e = estimate_from_pairs(&pairs);
    let (f, drt) = e.rule.unwrap_or_else(|| panic!("{e}"));
    assert_eq!(drt, 2.0, "{e}");
    assert!((0.3..=0.35).contains(&f), "{e}");
    // Too few pairs: off.
    assert!(estimate_from_pairs(&pairs[..500]).rule.is_none());
    // Co-eluting pairs no likelier to share than chance (no excess at 0 s): off.
    assert!(estimate_from_pairs(&null(40_000)).rule.is_none());
    // Two forms of one sequence 100 s apart are no null pair; two sequences are.
    let (_, m) = parse_peptide("K.PEPTIDEK.L").unwrap();
    let c = |key, rt, seq: &str| Coeluting {
        key,
        score: 1.0,
        rt,
        mob: (0, 10),
        seq: seq.to_string(),
        frags: fragment_bins(&m, 2),
    };
    let null_pairs = |b: &str| {
        let w = HashMap::from([((0, 0), vec![c(0, 0.0, "PEPTIDEK"), c(1, 100.0, b)])]);
        estimate_interference(&w).null_pairs
    };
    assert_eq!(null_pairs("PEPTIDEK"), 0);
    assert_eq!(null_pairs("PEPTLDEK"), 1);
}

#[test]
fn interference_never_removes_a_form_of_the_same_sequence() {
    let (_, m) = parse_peptide("K.PEPTIDEK.L").unwrap();
    let f = fragment_bins(&m, 2);
    let p = |key, score, seq: &str| Coeluting {
        key,
        score,
        rt: 100.0,
        mob: (10, 30),
        seq: seq.to_string(),
        frags: f.clone(),
    };
    let mut same = vec![p(0, 5.0, "PEPTIDEK"), p(1, 4.0, "PEPTIDEK")];
    assert_eq!(interfered(&mut same, (0.5, 4.0)), [false, false]);
    let mut other = vec![p(0, 5.0, "PEPTIDEK"), p(1, 4.0, "PEPTLDEK")];
    let hit = interfered(&mut other, (0.5, 4.0));
    assert!(hit[other.iter().position(|x| x.key == 1).unwrap()]);
}

fn pool_entry(key: usize, score: f64, rt: f64, pep: &str) -> Coeluting {
    let (form, m) = parse_peptide(pep).unwrap();
    Coeluting {
        key,
        score,
        rt,
        mob: (0, u32::MAX),
        seq: form.seq.to_string(),
        frags: fragment_bins(&m, 2),
    }
}

#[test]
fn neighbours_are_one_residue_apart_or_rearranged_never_il_forms_or_other_lengths() {
    let peps = [
        "K.QEYDESGPSIVHR.K",
        "K.AEYDESGPSLVHR.K",
        "K.AEYDESGPSIVHR.K",
        "K.TLVEHAR.K",
        "K.AHVETLR.K",
        "K.DESGPSIVHR.K",
        "K.QEYDESGPSLVHR.K",
    ];
    let pool: Vec<Coeluting> = peps
        .iter()
        .enumerate()
        .map(|(i, p)| pool_entry(i, 1.0, 100.0, p))
        .collect();
    let refs: Vec<&Coeluting> = pool.iter().collect();
    assert_eq!(
        neighbour_pairs(&refs),
        [(0, 1), (0, 2), (1, 6), (2, 6), (3, 4)],
        "Q/A one residue apart, TLVEHAR/AHVETLR rearranged; with I and L alike 0 ~ 6 and 1 ~ 2 \
         are one signal; a nested sequence is no neighbour"
    );
}

#[test]
fn cycle_is_the_median_gap_within_one_isolation_window() {
    let s = |rt: f64, target: f64| Spectrum {
        rt_seconds: Some(rt),
        isolation_target_mz: Some(target),
        ..Default::default()
    };
    let spectra: Vec<Spectrum> = (0..10)
        .flat_map(|c| [s(c as f64 * 2.0, 500.0), s(c as f64 * 2.0 + 0.7, 600.0)])
        .collect();
    assert_eq!(cycle_seconds(&spectra), Some(2.0));
    let wide = |rt: f64| Spectrum {
        isolation_lower_offset: Some(12.5),
        isolation_upper_offset: Some(12.5),
        ..s(rt, 500.0)
    };
    let mixed: Vec<Spectrum> = (0..10)
        .flat_map(|c| [s(c as f64 * 2.0, 500.0), wide(c as f64 * 2.0 + 0.7)])
        .collect();
    assert_eq!(
        cycle_seconds(&mixed),
        Some(2.0),
        "one centre, two widths: two windows"
    );
    assert_eq!(cycle_seconds(&spectra[..1]), None);
}

#[test]
fn neighbour_estimate_finds_the_coelution_window_and_stays_off_without_excess() {
    let residues = b"ACDEFGHKMNPQRSTVWY";
    let mut state = 42u64;
    let mut residue = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        residues[((state >> 33) % residues.len() as u64) as usize] as char
    };
    let mut pool: Vec<Coeluting> = (0..3000)
        .map(|i| {
            let seq: String = (0..10).map(|_| residue()).collect();
            pool_entry(i, 1.0, i as f64 * 1.2, &format!("K.{seq}K.L"))
        })
        .collect();
    let base = pool.len();
    for n in 0..40 {
        let p = &pool[n * 50];
        let mut seq = p.seq.clone().into_bytes();
        seq[2] = if seq[2] == b'W' { b'Y' } else { b'W' };
        let seq = String::from_utf8(seq).unwrap();
        let (key, rt) = (base + n, p.rt + 0.5);
        pool.push(pool_entry(key, 0.5, rt, &format!("K.{seq}.L")));
    }
    pool.sort_by(|a, b| a.rt.total_cmp(&b.rt));
    let refs: Vec<&Coeluting> = pool.iter().collect();
    let pairs = neighbour_pairs(&refs);
    let e = estimate_neighbours(&refs, &pairs, Some(2.0));
    assert_eq!(e.drt, Some(2.0), "{e}");
    let hit = neighbour_removed(&refs, &pairs, 2.0, &[]);
    assert_eq!(hit.len(), 40, "{e}");
    assert!(
        hit.iter().all(|&k| k >= base),
        "the lower one of each pair leaves"
    );
    assert!(estimate_neighbours(&refs, &pairs, None).drt.is_none());
    let apart: Vec<Coeluting> = pool
        .iter()
        .map(|p| Coeluting {
            rt: if p.key >= base { p.rt + 100.0 } else { p.rt },
            ..pool_entry(p.key, p.score, p.rt, &format!("K.{}.L", p.seq))
        })
        .collect();
    let mut apart: Vec<&Coeluting> = apart.iter().collect();
    apart.sort_by(|a, b| a.rt.total_cmp(&b.rt));
    let e = estimate_neighbours(&apart, &neighbour_pairs(&apart), Some(2.0));
    assert!(e.drt.is_none(), "neighbours 100 s apart are chance: {e}");
}

#[test]
fn a_spurious_tiny_cycle_turns_the_neighbour_estimate_off_before_binning() {
    let pool: Vec<Coeluting> = (0..50)
        .map(|i| pool_entry(i, 1.0, 100.0 + i as f64, "K.QEYDESGPSIVHR.K"))
        .collect();
    let refs: Vec<&Coeluting> = pool.iter().collect();
    let pairs = neighbour_pairs(&refs);
    let e = estimate_neighbours(&refs, &pairs, Some(1e-6));
    assert!(e.drt.is_none());
    assert!(e.off.as_deref().is_some_and(|o| o.contains("acquisition cycle")), "{e}");
    let in_budget = 1.01 * DRT_SPAN / MAX_NEIGHBOUR_DRT_BINS as f64;
    let e = estimate_neighbours(&refs, &pairs, Some(in_budget));
    assert!(
        e.off.as_deref().is_none_or(|o| !o.contains("acquisition cycle")),
        "a cycle within the bin budget is binned: {e}"
    );
}

#[test]
fn pair_counts_keep_only_pairs_in_overlapping_mobility_slices() {
    let slices = [(0u32, 10u32), (5, 15), (20, 30)];
    let pool: Vec<Coeluting> = (0..40)
        .map(|i| {
            let rt = 100.0 + 0.5 * ((i * 7) % 23) as f64 + if i % 5 == 0 { 70.0 } else { 0.0 };
            Coeluting {
                mob: slices[i % 3],
                ..pool_entry(i, 1.0, rt, "K.PEPTIDEK.L")
            }
        })
        .collect();
    let mut refs: Vec<&Coeluting> = pool.iter().collect();
    refs.sort_by(|a, b| a.rt.total_cmp(&b.rt));
    let (cycle, nb) = (2.0, 10);
    let (mut all, mut null) = (vec![0usize; nb], 0usize);
    for (i, a) in refs.iter().enumerate() {
        for b in &refs[i + 1..] {
            if !mobility_overlap(a, b) {
                continue;
            }
            let (t, u) = (a.rt.min(b.rt), a.rt.max(b.rt));
            if let Some(k) = (0..nb)
                .find(|&k| u >= t + k as f64 * cycle && u < t + (k + 1) as f64 * cycle)
            {
                all[k] += 1;
            }
            null += usize::from(u >= t + NULL_MIN_DRT && u < t + NULL_MAX_DRT);
        }
    }
    assert!(all[0] > 0 && null > 0);
    assert_eq!(overlapping_pair_counts(&refs, cycle, nb), (all, null));
    let one: Vec<Coeluting> = pool
        .iter()
        .map(|p| Coeluting { mob: (0, u32::MAX), ..pool_entry(p.key, 1.0, p.rt, "K.PEPTIDEK.L") })
        .collect();
    let mut one: Vec<&Coeluting> = one.iter().collect();
    one.sort_by(|a, b| a.rt.total_cmp(&b.rt));
    let (all_one, _) = overlapping_pair_counts(&one, cycle, nb);
    let (all_split, _) = overlapping_pair_counts(&refs, cycle, nb);
    assert!(all_one.iter().sum::<usize>() > all_split.iter().sum::<usize>());
}

#[test]
fn neighbours_in_disjoint_mobility_slices_give_no_evidence() {
    let residues = b"ACDEFGHKMNPQRSTVWY";
    let mut state = 42u64;
    let mut residue = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        residues[((state >> 33) % residues.len() as u64) as usize] as char
    };
    let base: Vec<Coeluting> = (0..3000)
        .map(|i| {
            let seq: String = (0..10).map(|_| residue()).collect();
            Coeluting {
                mob: (10, 20),
                ..pool_entry(i, 1.0, i as f64 * 1.2, &format!("K.{seq}K.L"))
            }
        })
        .collect();
    let variants = |mob: (u32, u32)| -> Vec<Coeluting> {
        (0..40)
            .map(|n| {
                let p = &base[n * 50];
                let mut seq = p.seq.clone().into_bytes();
                seq[2] = if seq[2] == b'W' { b'Y' } else { b'W' };
                let seq = String::from_utf8(seq).unwrap();
                Coeluting {
                    mob,
                    ..pool_entry(base.len() + n, 0.5, p.rt + 0.5, &format!("K.{seq}.L"))
                }
            })
            .collect()
    };
    for (mob, competes) in [((12, 18), true), ((30, 40), false)] {
        let extra = variants(mob);
        let mut pool: Vec<&Coeluting> = base.iter().chain(&extra).collect();
        pool.sort_by(|a, b| a.rt.total_cmp(&b.rt));
        let pairs = neighbour_pairs(&pool);
        let e = estimate_neighbours(&pool, &pairs, Some(2.0));
        if competes {
            assert_eq!(e.drt, Some(2.0), "{e}");
        } else {
            assert!(e.drt.is_none(), "variants in another mobility slice cannot compete: {e}");
            assert!(neighbour_removed(&pool, &pairs, 2.0, &[]).is_empty());
        }
    }
}

#[test]
fn neighbour_removal_is_greedy_label_blind_and_needs_coelution_and_mobility() {
    let real = pool_entry(0, 5.0, 100.0, "K.QEYDESGPSIVHR.K");
    let variant = pool_entry(1, 3.0, 101.0, "K.AEYDESGPSIVHR.K");
    let second = pool_entry(2, 2.0, 100.5, "K.AEYDESGPSIVHK.K");
    let late = pool_entry(3, 1.0, 160.0, "K.SEYDESGPSIVHR.K");
    let mut apart = pool_entry(4, 0.5, 100.0, "K.NEYDESGPSIVHR.K");
    apart.mob = (0, 0);
    let pool = [&real, &variant, &second, &late, &apart];
    let pairs = neighbour_pairs(&pool);
    let mut hit = neighbour_removed(&pool, &pairs, 4.0, &[]);
    hit.sort_unstable();
    assert_eq!(
        hit,
        [1],
        "1 leaves to 0; 2 neighbours only 1, which left; 3 elutes 60 s later; 4 has no overlapping \
         mobility slice"
    );
    let pool = [&real, &variant, &second];
    let pairs = neighbour_pairs(&pool);
    assert_eq!(
        neighbour_removed(&pool, &pairs, 4.0, &[true]),
        [2],
        "0 left before this step: it removes nothing, 1 stays and takes out 2"
    );
    assert!(
        neighbour_removed(&pool, &pairs, 4.0, &[false, true]).is_empty(),
        "1 left before this step and is not reported again; 2 neighbours only 1"
    );
    let low_real = pool_entry(9, 1.0, 100.0, "K.QEYDESGPSIVHR.K");
    let pool = [&low_real, &variant];
    assert_eq!(neighbour_removed(&pool, &neighbour_pairs(&pool), 4.0, &[]), [9]);
}

#[test]
fn pool_ends_where_decoys_reach_half_the_targets_of_a_block() {
    let mut best: Vec<(f64, bool, f64)> = Vec::new();
    let mut score = 1000.0;
    let mut push = |decoy: bool, best: &mut Vec<(f64, bool, f64)>| {
        score -= 1.0;
        best.push((score, decoy, 0.0));
    };
    for _ in 0..2 * POOL_BLOCK_DECOYS {
        for _ in 0..9 {
            push(false, &mut best);
        }
        push(true, &mut best);
    }
    let clean = best.len();
    for _ in 0..2 * POOL_BLOCK_DECOYS {
        push(false, &mut best);
        push(true, &mut best);
    }
    let cut = pool_cut(best.clone());
    assert_eq!(cut.size, clean);
    assert_eq!(cut.floor, best[clean - 1].0);
    let all = pool_cut(best[..clean].to_vec());
    assert_eq!(all.floor, f64::NEG_INFINITY);
    assert_eq!(all.size, clean);
    let few = pool_cut(best[clean..clean + POOL_BLOCK_DECOYS].to_vec());
    assert_eq!(few.floor, f64::NEG_INFINITY);
    let mut flipped = best.clone();
    flipped.iter_mut().for_each(|p| p.1 = !p.1);
    assert!(pool_cut(flipped).size < clean / 2);
}

#[test]
fn pool_never_admits_a_rejected_block_through_a_tied_score() {
    let mut best: Vec<(f64, bool, f64)> = (0..101).map(|_| (11.0, false, 0.0)).collect();
    best.extend((0..100).map(|_| (10.0, true, 0.0)));
    let cut = pool_cut(best);
    assert_eq!(cut.size, 101);
    assert_eq!(cut.floor, 11.0);
}
