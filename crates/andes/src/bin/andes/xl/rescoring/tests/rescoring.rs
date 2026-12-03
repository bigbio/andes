use super::*;
use xl::decoy::PairClass::{DD, TD, TT};
use xl::rollup::LinkClass::{Homotypic, Inter, InterAmbiguous, Intra};

struct Row {
    table: usize,
    spec_id: String,
    class: PairClass,
    link: LinkClass,
    pair: f64,
    score: f64,
    source: &'static str,
    peptides: [Vec<u8>; 2],
    proteins: [Vec<String>; 2],
}

impl Rescorable for Row {
    fn key(&self) -> (usize, &str) {
        (self.table, &self.spec_id)
    }
    fn link(&self) -> LinkClass {
        self.link
    }
    fn set_link(&mut self, link: LinkClass) {
        self.link = link;
    }
    fn class(&self) -> PairClass {
        self.class
    }
    fn sides(&self) -> [(&[u8], &[String]); 2] {
        [
            (&self.peptides[0], &self.proteins[0]),
            (&self.peptides[1], &self.proteins[1]),
        ]
    }
    fn set(&mut self, score: f64) {
        self.score = score;
        self.source = PERCOLATOR_SOURCE;
    }
}

/// A peptide of residues spelling `i`, so every row has its own sequence.
fn peptide(i: usize) -> String {
    let digits: String = i
        .to_string()
        .bytes()
        .map(|d| (b'A' + (d - b'0')) as char)
        .collect();
    format!("-.PEP{digits}K.-")
}

/// One synthetic CSM: its table, class, link class, the uninformative pair score and the
/// informative feature, the file and scan of its spectrum.
struct Csm {
    table: usize,
    class: PairClass,
    link: LinkClass,
    pair: f64,
    good: f64,
    file: &'static str,
    scan: usize,
}

/// Writes the PINs of `csms` into `dir`, one per table, and returns them with the rows.
fn pins_of(dir: &Path, csms: &[Csm], tables: usize) -> (Vec<PathBuf>, Vec<Row>) {
    let pins: Vec<PathBuf> = (0..tables)
        .map(|k| dir.join(format!("t{k}.xl.pin")))
        .collect();
    let mut text: Vec<String> = vec![
        "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tpair_score\tgood\tPeptide\tProteins\n"
            .to_string();
        tables
    ];
    let mut rows = Vec::new();
    for (i, c) in csms.iter().enumerate() {
        let spec_id = format!("xl{i}");
        let label = if c.class == TT { 1 } else { -1 };
        text[c.table].push_str(&format!(
            "{spec_id}\t{label}\t{}\t2000.0\t2000.0\t{}\t{:.3}\t{:.3}\t{}\tP1\n",
            c.scan,
            c.file,
            c.pair,
            c.good,
            peptide(i)
        ));
        rows.push(Row {
            table: c.table,
            spec_id,
            class: c.class,
            link: c.link,
            pair: c.pair,
            score: c.pair,
            source: PAIR_SOURCE,
            peptides: [Vec::new(), Vec::new()],
            proteins: [Vec::new(), Vec::new()],
        });
    }
    for (p, t) in pins.iter().zip(&text) {
        std::fs::write(p, t).unwrap();
    }
    (pins, rows)
}

/// 240 true intra TT with the feature above every decoy, 60 false intra TT and 60 decoys
/// with it in the decoys' range, 10 homotypic TT; the pair score says nothing. Rows spread
/// over `tables` tables, two spectrum files per table, scan numbers repeating within each.
fn separable(tables: usize) -> Vec<Csm> {
    let mut v = Vec::new();
    let mut add = |class, link, good: f64, i: usize| {
        v.push(Csm {
            table: i % tables,
            class,
            link,
            pair: ((i * 7) % 13) as f64,
            good,
            file: if i % 2 == 0 { "a" } else { "b" },
            scan: i % 10,
        })
    };
    for i in 0..240 {
        add(TT, Intra, 3.0 + (i % 40) as f64 * 0.05, i);
    }
    for i in 0..60 {
        add(TT, Intra, (i % 30) as f64 * 0.1 + 0.05, 240 + i);
    }
    for i in 0..60 {
        add(
            if i % 3 == 0 { DD } else { TD },
            Intra,
            (i % 30) as f64 * 0.1,
            300 + i,
        );
    }
    for i in 0..10 {
        add(TT, Homotypic, 4.0, 360 + i);
    }
    v
}

fn native(dir: &Path) -> output::PercolatorBackend {
    output::PercolatorBackend::Native {
        memory: crate::memory::rescore_memory(Some(1), dir.to_path_buf()),
    }
}

fn run_models(pins: &[PathBuf], rows: &mut [Row], models: &[ClassModel], dir: &Path) {
    let backend = native(dir);
    let extra = ["--num-threads".to_string(), "2".to_string()];
    rescore_classes(
        pins,
        rows,
        models,
        &RescoreRun {
            backend: &backend,
            extra: &extra,
            seed: crate::dia::score::percolator_seed(&[]),
            dir,
            target: "xl",
            remedy: "",
        },
    )
    .unwrap();
}

/// The pooled `SpecId` of every row of the pooled PIN `pin`, and whether its header has `col`.
fn pooled(pin: &Path, col: &str) -> (Vec<String>, bool) {
    let text = std::fs::read_to_string(pin).unwrap();
    let mut lines = text.lines();
    let has = lines.next().unwrap().split('\t').any(|c| c == col);
    let ids = lines
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect();
    (ids, has)
}

/// The row index `i` of the pooled `SpecId` `k|xl{i}`.
fn row_of(id: &str) -> f64 {
    id.rsplit("|xl").next().unwrap().parse().unwrap()
}

/// Runs `models` on `pins` with `member` in place of the engine, from the base seed `seed`.
fn run_stub<F>(
    pins: &[PathBuf],
    rows: &mut [Row],
    models: &[ClassModel],
    dir: &Path,
    seed: u64,
    member: &mut F,
) where
    F: FnMut(&Path, u64) -> Result<HashMap<String, f64>, String>,
{
    let backend = native(dir);
    rescore_classes_with(
        pins,
        rows,
        models,
        &RescoreRun {
            backend: &backend,
            extra: &[],
            seed,
            dir,
            target: "xl",
            remedy: "",
        },
        member,
    )
    .unwrap();
}

/// The `RESCORE_ENSEMBLE_SIZE` seeds from `base` on, as numbers.
fn seeds_from(base: u64) -> Vec<u64> {
    (base..base + RESCORE_ENSEMBLE_SIZE as u64).collect()
}

/// Intra TT CSMs at a class-wise q-value <= 1 %, ranked by `score`.
fn accepted(rows: &[Row], score: impl Fn(&Row) -> f64) -> usize {
    let items: Vec<xl::rollup::Item> = rows
        .iter()
        .map(|r| xl::rollup::Item {
            key: r.spec_id.clone(),
            score: score(r),
            class: r.class,
            link: r.link,
            n_csms: 1,
        })
        .collect();
    let ppi = rows.iter().map(|r| r.spec_id.clone()).collect();
    let levels = crate::xl::fdr::levels_of(items, ppi, (0..rows.len()).collect());
    levels
        .csm_items
        .iter()
        .zip(&levels.csm_q)
        .filter(|(it, q)| it.link == Intra && it.class == TT && q.is_some_and(|q| q <= 0.01))
        .count()
}

#[test]
fn a_model_on_an_informative_feature_accepts_more_than_the_pair_score() {
    let t = tempfile::tempdir().unwrap();
    let (pins, mut rows) = pins_of(t.path(), &separable(1), 1);
    let before = accepted(&rows, |r| r.pair);
    run_models(
        &pins,
        &mut rows,
        &class_models(&pins, true).unwrap(),
        t.path(),
    );
    for r in &rows {
        match r.link {
            Intra => assert!(
                r.source == PERCOLATOR_SOURCE && r.score.is_finite(),
                "{} {}",
                r.spec_id,
                r.score
            ),
            _ => assert_eq!((r.source, r.score), (PAIR_SOURCE, r.pair)),
        }
    }
    let after = accepted(&rows, |r| r.score);
    assert!(after > before && after >= 200, "{before} -> {after}");
}

#[test]
fn spectra_with_the_same_scan_in_other_files_and_tables_are_all_scored() {
    let t = tempfile::tempdir().unwrap();
    let (pins, mut rows) = pins_of(t.path(), &separable(3), 3);
    run_models(
        &pins,
        &mut rows,
        &class_models(&pins, false).unwrap(),
        t.path(),
    );
    let unscored: Vec<&str> = rows
        .iter()
        .filter(|r| r.link == Intra && !(r.source == PERCOLATOR_SOURCE && r.score.is_finite()))
        .map(|r| r.spec_id.as_str())
        .collect();
    assert!(unscored.is_empty(), "{unscored:?}");
}

#[test]
fn a_pool_with_too_few_decoys_keeps_the_pair_score_without_running_the_engine() {
    let t = tempfile::tempdir().unwrap();
    let mut csms = separable(1);
    let mut decoys = 0;
    csms.retain(|c| {
        if c.class == TT {
            return true;
        }
        decoys += 1;
        decoys < MIN_POOL_DECOYS
    });
    let (pins, mut rows) = pins_of(t.path(), &csms, 1);
    let mut calls = 0usize;
    run_stub(
        &pins,
        &mut rows,
        &class_models(&pins, true).unwrap(),
        t.path(),
        7,
        &mut |_, _| {
            calls += 1;
            Err("the engine ran".to_string())
        },
    );
    assert_eq!(
        calls, 0,
        "a pool with too few decoys never reaches the engine"
    );
    assert!(rows
        .iter()
        .all(|r| (r.source, r.score) == (PAIR_SOURCE, r.pair)));
}

#[test]
fn a_class_without_target_target_rows_keeps_the_pair_score() {
    let t = tempfile::tempdir().unwrap();
    let mut csms = separable(1);
    for (i, c) in csms.iter_mut().enumerate() {
        if c.class != TT && i % 2 == 0 {
            c.link = Inter;
        }
    }
    let (pins, mut rows) = pins_of(t.path(), &csms, 1);
    run_models(
        &pins,
        &mut rows,
        &class_models(&pins, true).unwrap(),
        t.path(),
    );
    assert!(rows
        .iter()
        .filter(|r| r.link == Inter)
        .all(|r| r.source == PAIR_SOURCE));
    assert!(rows
        .iter()
        .filter(|r| r.link == Intra)
        .all(|r| r.source == PERCOLATOR_SOURCE));
}

#[test]
fn an_engine_that_cannot_train_leaves_the_pair_score() {
    let t = tempfile::tempdir().unwrap();
    let mut csms = separable(1);
    csms.retain(|c| c.class == TT && c.good >= 3.0);
    let n = csms.len();
    csms.extend((0..250).map(|i| Csm {
        table: 0,
        class: if i % 3 == 0 { DD } else { TD },
        link: Intra,
        pair: ((i * 5) % 11) as f64,
        good: (i % 50) as f64 * 0.05,
        file: "a",
        scan: n + i,
    }));
    let (pins, mut rows) = pins_of(t.path(), &csms, 1);
    run_models(
        &pins,
        &mut rows,
        &class_models(&pins, true).unwrap(),
        t.path(),
    );
    assert!(
        rows.iter()
            .all(|r| r.source == PAIR_SOURCE && r.score == r.pair),
        "every target above all of 250 decoys: Percolator stops on the too good separation"
    );
}

#[test]
fn a_missing_pin_keeps_the_pair_score() {
    let t = tempfile::tempdir().unwrap();
    let (mut pins, mut rows) = pins_of(t.path(), &separable(1), 1);
    pins.push(t.path().join("absent.xl.pin"));
    run_models(
        &pins,
        &mut rows,
        &class_models(&pins, true).unwrap(),
        t.path(),
    );
    assert!(rows.iter().all(|r| r.source == PAIR_SOURCE));
}

#[test]
fn the_models_are_intra_then_inter_without_the_gap_all_on_the_fragment_evidence() {
    let t = tempfile::tempdir().unwrap();
    let pin = t.path().join("A.r1.xl.pin");
    let mut head = vec!["SpecId", "Label", "ScanNr", "pair_score"];
    head.extend(crate::xl::fdr::GAP_FEATURES);
    std::fs::write(&pin, format!("{}\tPeptide\tProteins\n", head.join("\t"))).unwrap();
    let pins = [pin.clone()];
    let intra = ClassModel {
        classes: vec![Intra],
        dropped: Vec::new(),
        what: "intra-protein links",
    };
    let gap = crate::xl::fdr::GAP_FEATURES.to_vec();
    assert_eq!(class_models(&pins, false).unwrap(), vec![intra.clone()]);
    let models = class_models(&pins, true).unwrap();
    assert_eq!(
        models,
        vec![
            intra.clone(),
            ClassModel {
                classes: vec![Inter, InterAmbiguous],
                dropped: gap.clone(),
                what: "inter-links",
            }
        ]
    );
    assert!(models.iter().all(|m| !m.classes.contains(&Homotypic)));
    assert!(models.iter().all(|m| crate::xl::fragments::FEATURES
        .iter()
        .all(|f| !m.dropped.contains(f))));
    head.extend(crate::xl::ms2::FEATURES);
    let other = t.path().join("B.r1.xl.pin");
    std::fs::write(&other, format!("{}\tPeptide\tProteins\n", head.join("\t"))).unwrap();
    let mut without = gap.clone();
    without.extend(crate::xl::ms2::FEATURES);
    assert_eq!(
        class_models(&[pin, other], true).unwrap(),
        vec![
            intra,
            ClassModel {
                classes: vec![Inter],
                dropped: gap.clone(),
                what: "inter-links",
            },
            ClassModel {
                classes: vec![InterAmbiguous],
                dropped: without,
                what: "ambiguous inter-links",
            },
        ],
        "one PIN with the fragment-intensity columns splits the inter models"
    );
}

#[test]
fn a_pin_without_the_fragment_intensity_columns_joins_a_cohort_that_has_them_as_missing() {
    let s = |v: &[&str]| v.iter().map(|c| c.to_string()).collect::<Vec<String>>();
    let mut with = vec!["SpecId", "Label", "ScanNr", "pair_score"];
    with.extend(crate::xl::ms2::FEATURES);
    with.extend(["Peptide", "Proteins"]);
    let without = s(&[
        "SpecId",
        "Label",
        "ScanNr",
        "pair_score",
        "Peptide",
        "Proteins",
    ]);
    let reference = pin_reference(&[without.clone(), s(&with)]);
    assert_eq!(reference, s(&with));
    let same = pin_columns(&reference, &s(&with)).unwrap();
    assert!(same.iter().enumerate().all(|(i, c)| *c == PinColumn::At(i)));
    let filled = pin_columns(&reference, &without).unwrap();
    assert_eq!(filled[3], PinColumn::At(3));
    for (k, f) in crate::xl::ms2::FEATURES.iter().enumerate() {
        let i = reference.iter().position(|c| c == f).unwrap();
        assert_eq!(filled[i], PinColumn::Fill(crate::xl::ms2::MISSING[k]));
    }
    assert_eq!(filled[reference.len() - 1], PinColumn::At(5));
    let other = s(&[
        "SpecId",
        "Label",
        "ScanNr",
        "other_score",
        "Peptide",
        "Proteins",
    ]);
    assert!(pin_columns(&reference, &other).is_none());
    assert_eq!(pin_reference(&[without.clone(), without.clone()]), without);
}

#[test]
fn the_pooled_pin_keeps_files_and_masses_apart_and_numbers_each_spectrum() {
    let t = tempfile::tempdir().unwrap();
    let csms: Vec<Csm> = (0..4)
        .map(|i| Csm {
            table: i / 2,
            class: if i % 2 == 0 { TT } else { TD },
            link: Intra,
            pair: 1.0,
            good: 1.0,
            file: "a",
            scan: 7,
        })
        .collect();
    let (pins, _) = pins_of(t.path(), &csms, 2);
    let layout = pool_layout(&pins).unwrap();
    let out = t.path().join("pooled.pin");
    let pooled = pool_pins(&pins, &layout, &["good"], &out).unwrap();
    assert_eq!((pooled.rows, pooled.decoys), (4, 2));
    assert_eq!(pooled.key_of["1|xl3"], (1, "xl3".to_string()));
    let text = std::fs::read_to_string(&out).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(
        lines[0],
        "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tpair_score\tPeptide\tProteins"
    );
    assert!(lines[1].starts_with("0|xl0\t1\t1\t2000.0\t2000.0\t0|a\t"));
    assert!(lines[4].starts_with("1|xl3\t-1\t4\t2000.0\t2000.0\t1|a\t"));
}

#[test]
fn inter_links_with_a_near_copy_are_moved_to_ambiguous() {
    let row = |p: &str, listed: &str, link| Row {
        table: 0,
        spec_id: String::new(),
        class: TT,
        link,
        pair: 0.0,
        score: 0.0,
        source: PAIR_SOURCE,
        peptides: [p.as_bytes().to_vec(), b"AAAAWWWK".to_vec()],
        proteins: [vec![listed.to_string()], vec!["P3".to_string()]],
    };
    let mut rows = vec![
        row("TLDEAGHSK", "P1", Inter),
        row("GGGGYYYK", "P4", Inter),
        row("TLDEAGHSK", "P1", Intra),
    ];
    let proteins = [
        ("P1", b"MKTLDEAGHSKR".as_slice()),
        ("P2", b"AKTIDEAGNSKR".as_slice()),
        ("P3", b"MKAAAAWWWKR".as_slice()),
        ("P4", b"MKGGGGYYYKR".as_slice()),
    ];
    let n = flag_ambiguous(
        &mut rows,
        |p, cap| Ok(crate::xl::ambiguity::near_copies_in(proteins, p, cap)),
        "the test proteins",
        "xl",
    )
    .unwrap();
    assert_eq!(n, 1);
    let links: Vec<LinkClass> = rows.iter().map(|r| r.link).collect();
    assert_eq!(links, [InterAmbiguous, Inter, Intra]);
}

#[test]
fn an_unlisted_near_copy_is_found_when_a_side_lists_more_proteins_than_the_cap() {
    let listed: Vec<String> = (0..NEAR_COPY_CAP).map(|i| format!("L{i}")).collect();
    let mut proteins: Vec<(&str, &[u8])> = listed
        .iter()
        .map(|a| (a.as_str(), b"MKTLDEAGHSKR".as_slice()))
        .collect();
    proteins.push(("P2", b"AKTIDEAGNSKR".as_slice()));
    proteins.push(("P3", b"MKAAAAWWWKR".as_slice()));
    let mut rows = vec![Row {
        table: 0,
        spec_id: String::new(),
        class: TT,
        link: Inter,
        pair: 0.0,
        score: 0.0,
        source: PAIR_SOURCE,
        peptides: [b"TLDEAGHSK".to_vec(), b"AAAAWWWK".to_vec()],
        proteins: [listed.clone(), vec!["P3".to_string()]],
    }];
    let n = flag_ambiguous(
        &mut rows,
        |p, cap| {
            Ok(crate::xl::ambiguity::near_copies_in(
                proteins.iter().copied(),
                p,
                cap,
            ))
        },
        "the test proteins",
        "xl",
    )
    .unwrap();
    assert_eq!(
        (n, rows[0].link),
        (1, InterAmbiguous),
        "P2 holds a one-substitution copy after the {NEAR_COPY_CAP} listed proteins"
    );
}

fn result_with(spec_idx: usize, pair_score: Option<f32>) -> XlSpectrumResult {
    use search::crosslinks::{Csm, PeptideHit};
    use xl::crosslinker::LinkForm;
    use xl::sites::LinkSite;
    let hit = PeptideHit {
        pep: 0,
        site: LinkSite {
            pos: 0,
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
    };
    XlSpectrumResult {
        spec_idx,
        charge: 3,
        precursor_mass: 0.0,
        doublets: Default::default(),
        csm: pair_score.map(|score| Csm {
            alpha: hit,
            beta: hit,
            pair_key: [b"PEPTIDEK".to_vec(), b"PEPTIDEK".to_vec()],
            pair_score: score,
            second_pair_score: None,
            second_pair: None,
            kind: search::crosslinks::PairKind::Full,
            iso: 0,
            class: TT,
            intra: false,
            homotypic: false,
            precursor_err_ppm: 0.0,
            b_stub_ions: 0,
            n_mass_pairs: 1,
            alpha_doublet: None,
            beta_doublet: None,
            rescores: Default::default(),
            frag: Default::default(),
            charge: 3,
        }),
        oracle: None,
        linker: 0,
        pairs: Vec::new(),
    }
}

fn search_row(row: usize, link: LinkClass, rescored: Option<f64>) -> SearchRow {
    SearchRow {
        row,
        spec_id: format!("xl{row}"),
        class: TT,
        link,
        peptides: [Vec::new(), Vec::new()],
        proteins: [Vec::new(), Vec::new()],
        rescored,
    }
}

#[test]
fn a_rescored_row_writes_the_model_score_and_keeps_the_pair_score_as_search_score() {
    let results = [
        result_with(0, Some(12.0)),
        result_with(1, Some(7.0)),
        result_with(2, None),
    ];
    let pair = |i: usize| results[i].csm.as_ref().unwrap().score() as f64;
    let mut scores = CsmScores::of_pairs(&results);
    assert_eq!(scores.link[..2], [Inter; 2]);
    scores.merge(vec![
        search_row(0, InterAmbiguous, Some(1.5)),
        search_row(1, Inter, None),
    ]);
    assert_eq!(
        scores.columns(0),
        [
            "1.5".to_string(),
            PERCOLATOR_SOURCE.to_string(),
            pair(0).to_string()
        ],
        "a rescored row: the model score, its source, and the pair score it was searched with"
    );
    assert_eq!(
        scores.columns(1),
        [
            pair(1).to_string(),
            PAIR_SOURCE.to_string(),
            pair(1).to_string()
        ]
    );
    assert_eq!(
        scores.columns(2),
        ["NA", PAIR_SOURCE, "NA"].map(str::to_string)
    );
    assert_eq!(scores.link[..2], [InterAmbiguous, Inter]);
    assert_eq!(
        scores.search_score,
        [Some(pair(0)), Some(pair(1)), None],
        "--xl --lfq and the cohort read the pair score, never the model's"
    );
}

#[test]
fn a_pin_from_before_the_fragment_evidence_cannot_join_a_pool_that_has_it() {
    let t = tempfile::tempdir().unwrap();
    let write = |name: &str, frag: bool, ms2: bool| {
        let mut head = vec!["SpecId", "Label", "ScanNr", "pair_score"];
        if frag {
            head.extend(crate::xl::fragments::FEATURES);
        }
        if ms2 {
            head.extend(crate::xl::ms2::FEATURES);
        }
        head.extend(["Peptide", "Proteins"]);
        let pin = t.path().join(name);
        std::fs::write(&pin, format!("{}\n", head.join("\t"))).unwrap();
        pin
    };
    let new_ms2 = write("new_ms2.xl.pin", true, true);
    let new_plain = write("new_plain.xl.pin", true, false);
    let old = write("old.xl.pin", false, false);
    let old_ms2 = write("old_ms2.xl.pin", false, true);

    let layout = pool_layout(&[new_plain.clone(), new_ms2.clone()]).unwrap();
    assert_eq!(layout.filled, 1, "the run without ms2 fills those columns");
    for c in crate::xl::fragments::FEATURES {
        assert!(layout.reference.iter().any(|r| r == c));
    }

    for (pins, older) in [
        (vec![new_plain.clone(), old.clone()], &old),
        (vec![old.clone(), new_plain.clone()], &old),
        (vec![new_ms2.clone(), old.clone()], &old),
        (vec![new_plain.clone(), old_ms2.clone()], &old_ms2),
    ] {
        let Some(e) = pool_layout(&pins).err() else {
            panic!("{pins:?} pooled");
        };
        let e = e.to_string();
        assert!(
            e.starts_with(&older.display().to_string()) && e.contains("search that run again"),
            "{e}"
        );
    }
    assert!(
        pool_layout(&[old.clone(), old_ms2]).is_ok(),
        "old runs pool among themselves"
    );
}

#[test]
fn the_members_train_with_the_seeds_from_the_base_on_and_a_row_gets_the_mean_of_their_scores() {
    let t = tempfile::tempdir().unwrap();
    let (pins, mut rows) = pins_of(t.path(), &separable(1), 1);
    let mut seeds = Vec::new();
    run_stub(
        &pins,
        &mut rows,
        &class_models(&pins, false).unwrap(),
        t.path(),
        7,
        &mut |pin, seed| {
            seeds.push(seed);
            Ok(pooled(pin, "")
                .0
                .into_iter()
                .map(|id| {
                    let s = row_of(&id) * seed as f64;
                    (id, s)
                })
                .collect())
        },
    );
    assert_eq!(seeds, seeds_from(7));
    let mean_seed = seeds_from(7).iter().sum::<u64>() as f64 / RESCORE_ENSEMBLE_SIZE as f64;
    for (i, r) in rows.iter().enumerate() {
        if r.link == Intra {
            assert_eq!(r.source, PERCOLATOR_SOURCE);
            assert!(
                (r.score - i as f64 * mean_seed).abs() < 1e-9,
                "{} {}",
                r.spec_id,
                r.score
            );
        } else {
            assert_eq!((r.source, r.score), (PAIR_SOURCE, r.pair));
        }
    }
}

#[test]
fn the_member_seeds_wrap_into_the_seeds_the_engine_accepts() {
    let max = output::PERCOLATOR_MAX_SEED;
    assert_eq!(member_seeds(42).collect::<Vec<_>>(), seeds_from(42));
    let wrapped: Vec<u64> = member_seeds(max - 2).collect();
    assert_eq!(wrapped.len(), RESCORE_ENSEMBLE_SIZE);
    assert_eq!(wrapped[..4], [max - 2, max - 1, max, 1]);
    assert!(wrapped.iter().all(|s| (1..=max).contains(s)));
    assert_eq!(member_seeds(max).collect::<Vec<_>>()[..2], [max, 1]);
}

#[test]
fn the_log_names_the_member_seeds_as_runs_of_consecutive_seeds() {
    assert_eq!(seed_runs(&member_seeds(42).collect::<Vec<_>>()), "42..51");
    assert_eq!(
        seed_runs(&member_seeds(19_995).collect::<Vec<_>>()),
        "19995..20000, 1..4"
    );
    assert_eq!(
        seed_runs(&member_seeds(output::PERCOLATOR_MAX_SEED).collect::<Vec<_>>()),
        "20000, 1..9"
    );
}

#[test]
fn a_failing_member_keeps_the_pair_score_for_the_classes_of_its_model_only() {
    let t = tempfile::tempdir().unwrap();
    let mut csms = separable(1);
    for (i, c) in csms.iter_mut().enumerate() {
        if c.link == Intra && i % 3 == 0 {
            c.link = Inter;
        }
    }
    let (pins, mut rows) = pins_of(t.path(), &csms, 1);
    let models = [
        ClassModel {
            classes: vec![Intra],
            dropped: Vec::new(),
            what: "intra-protein links",
        },
        ClassModel {
            classes: vec![Inter],
            dropped: vec!["good"],
            what: "inter-links",
        },
    ];
    let mut inter_seeds = Vec::new();
    run_stub(&pins, &mut rows, &models, t.path(), 7, &mut |pin, seed| {
        let (ids, with_good) = pooled(pin, "good");
        if !with_good {
            inter_seeds.push(seed);
            if seed == 10 {
                return Err("no model".to_string());
            }
        }
        Ok(ids.into_iter().map(|id| (id, 1.0)).collect())
    });
    assert_eq!(
        inter_seeds,
        [7, 8, 9, 10],
        "the ensemble stops at the first failing member"
    );
    assert!(rows.iter().any(|r| r.link == Inter));
    for r in &rows {
        match r.link {
            Intra => assert_eq!((r.source, r.score), (PERCOLATOR_SOURCE, 1.0)),
            _ => assert_eq!((r.source, r.score), (PAIR_SOURCE, r.pair)),
        }
    }
}

#[test]
fn a_row_one_member_left_unscored_is_ranked_last() {
    let t = tempfile::tempdir().unwrap();
    let (pins, mut rows) = pins_of(t.path(), &separable(1), 1);
    run_stub(
        &pins,
        &mut rows,
        &class_models(&pins, false).unwrap(),
        t.path(),
        7,
        &mut |pin, seed| {
            Ok(pooled(pin, "")
                .0
                .into_iter()
                .filter(|id| !(seed == 9 && id == "0|xl5"))
                .map(|id| (id, 2.0))
                .collect())
        },
    );
    assert_eq!(rows[5].link, Intra);
    assert_eq!(rows[5].source, PERCOLATOR_SOURCE);
    assert_eq!(rows[5].score, f64::NEG_INFINITY);
    assert!(rows
        .iter()
        .enumerate()
        .filter(|(i, r)| *i != 5 && r.link == Intra)
        .all(|(_, r)| r.score == 2.0));
}

#[test]
fn a_search_passes_no_seed_to_the_engine_and_starts_the_members_at_its_seed() {
    let none: Vec<String> = Vec::new();
    assert_eq!(
        search_engine_args("", 4).unwrap(),
        (
            vec!["--num-threads".to_string(), "4".to_string()],
            crate::dia::score::percolator_seed(&none)
        )
    );
    let (extra, seed) = search_engine_args("--seed 7 --trainFDR 0.05 -S 9", 4).unwrap();
    assert_eq!(extra, ["--num-threads", "4", "--trainFDR", "0.05"]);
    assert_eq!(seed, 7);
    let (extra, seed) = search_engine_args("--seed=7 --trainFDR 0.05", 4).unwrap();
    assert_eq!(extra, ["--num-threads", "4", "--trainFDR", "0.05"]);
    assert_eq!(seed, 7);
    let (extra, seed) = search_engine_args("-S 20000", 4).unwrap();
    assert_eq!(extra, ["--num-threads", "4"]);
    assert_eq!(seed, output::PERCOLATOR_MAX_SEED);
}

#[test]
fn a_search_seed_the_engine_would_reject_is_an_error_naming_percolator_args() {
    for bad in [
        "--seed foo",
        "--seed 0",
        "--seed 30000",
        "--seed=0",
        "-S -1",
        "--seed",
        "--seed 7 -S --trainFDR=0.05",
        "--seed 7 -S --trainFDR 0.05",
        "--seed=7 -S foo",
        "-S 9 --seed",
    ] {
        let e = search_engine_args(bad, 4).unwrap_err();
        assert!(
            e.starts_with("--percolator-args: --seed must be an integer from 1 to 20000"),
            "{bad}: {e}"
        );
    }
}

#[test]
fn each_member_passes_exactly_its_own_seed_and_every_other_argument_to_the_engine() {
    let extra: Vec<String> = [
        "--num-threads",
        "4",
        "--seed=7",
        "--trainFDR",
        "0.05",
        "-S",
        "9",
    ]
    .iter()
    .map(|a| a.to_string())
    .collect();
    for seed in member_seeds(19_995) {
        let args = member_args(&extra, seed);
        assert_eq!(
            args,
            [
                "--num-threads",
                "4",
                "--trainFDR",
                "0.05",
                "--seed",
                &seed.to_string()
            ]
        );
        assert_eq!(crate::dia::score::percolator_seed(&args), seed);
    }
}
