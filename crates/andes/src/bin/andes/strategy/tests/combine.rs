use super::*;

fn psm(id: &str, q: f64, peptide: &str, proteins: &str) -> (String, PercolatorPsm) {
    (
        id.to_string(),
        PercolatorPsm {
            psm_id: id.to_string(),
            q_value: q,
            pooled_q_value: None,
            pep: q,
            score: None,
            peptide: peptide.to_string(),
            proteins: proteins.to_string(),
        },
    )
}

const HEADER: &str = "SpecId\tLabel\tScanNr\tExpMass\tCalcMass\tFileName\tisotope_error\n";

fn pin(dir: &Path, name: &str, rows: &[&str]) -> std::path::PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, format!("{HEADER}{}\n", rows.join("\n"))).unwrap();
    path
}

#[test]
fn the_spectrum_key_drops_the_rank_and_row_suffixes() {
    assert_eq!(
        spectrum_key("run/controllerType=0 scan=71975_71975_1_0", "71975"),
        "run/controllerType=0 scan=71975_71975"
    );
    assert_eq!(
        spectrum_key("run/controllerType=0 scan=71975_71975_1", "71975"),
        "run/controllerType=0 scan=71975_71975"
    );
    assert_eq!(spectrum_key("title_12_12_3_1", "12"), "title_12_12");
    assert_eq!(spectrum_key("r/scan=1_1_1_0", "1"), "r/scan=1_1");
    assert_eq!(spectrum_key("r/scan=1_1_1", "1"), "r/scan=1_1");
    assert_eq!(spectrum_key("r/scan=2_2_1_2", "2"), "r/scan=2_2");
}

#[test]
fn the_precursor_error_removes_the_isotope_offset() {
    let calc = 1000.0;
    let exp = calc + ISOTOPE + calc * 5.0 / PPM;
    assert!((error_ppm(exp, calc, 1.0) - 5.0).abs() < 1e-6);
    assert!((error_ppm(calc, calc, 0.0)).abs() < 1e-12);
}

#[test]
fn stages_are_joined_per_spectrum_and_combined_with_decoys() {
    let dir = tempfile::tempdir().unwrap();
    let main = pin(
        dir.path(),
        "main.pin",
        &[
            "r/scan=1_1_1\t1\t1\t1000.0\t1000.0\tr\t0",
            "r/scan=2_2_1\t1\t2\t1000.0\t1000.0\tr\t0",
            "r/scan=3_3_1\t-1\t3\t1000.0\t1000.0\tr\t0",
        ],
    );
    let wide = pin(
        dir.path(),
        "wide.pin",
        &[
            "r/scan=1_1_1_0\t1\t1\t1000.0\t1000.0\tr\t0",
            "r/scan=2_2_1_0\t1\t2\t1000.0\t1000.0\tr\t0",
            "r/scan=4_4_1\t1\t4\t1000.0\t1000.0\tr\t0",
        ],
    );
    let mut scans = Scans::default();
    let main_rows = stage_rows(
        "main",
        &main,
        (
            &HashMap::from([
                psm("r/scan=1_1_1", 0.001, "K.PEPTIDE.R", "P1"),
                psm("r/scan=2_2_1", 0.002, "K.PEPTLDE.R", "P2"),
            ]),
            &HashMap::from([psm("r/scan=3_3_1", 0.5, "K.EDITPEP.R", "rev_P1")]),
        ),
        &mut scans,
    )
    .unwrap();
    let wide_rows = stage_rows(
        "wide",
        &wide,
        (
            &HashMap::from([
                psm("r/scan=1_1_1_0", 0.0005, "K.PEPTIDE.R", "P1"),
                psm("r/scan=2_2_1_0", 0.003, "K.OTHERSEQ.R", "P3"),
                psm("r/scan=4_4_1", 0.004, "K.NEWPEP.R", "P4"),
            ]),
            &HashMap::new(),
        ),
        &mut scans,
    )
    .unwrap();
    assert_eq!(main_rows.rows.len(), 3);
    assert_eq!(
        main_rows.rows[0].scan, wide_rows.rows[0].scan,
        "scan 1 is one spectrum in both stages"
    );
    let out = dir.path().join("combined.tsv");
    let combined = write_combined(&out, &[main_rows, wide_rows], 1.0).unwrap();
    let text = std::fs::read_to_string(&out).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "#psm-fdr\t1");
    assert!(lines[1].starts_with("PSMId\tStage\tLabel\tConflict"));
    assert!(lines[2].starts_with("r/scan=1_1_1_0\twide\t1\t0"), "{text}");
    assert!(
        text.contains("r/scan=2_2_1\tmain\t1\t1\t"),
        "a sequence conflict keeps its lowest-q winner, flagged: {text}"
    );
    assert!(!text.contains("r/scan=2_2_1_0"), "{text}");
    assert!(text.contains("r/scan=4_4_1\twide"), "{text}");
    assert!(text.contains("r/scan=3_3_1\tmain\t-1"), "{text}");
    assert_eq!(combined.accepted, 3);
}

#[test]
fn a_rescored_psm_missing_from_the_pin_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let main = pin(
        dir.path(),
        "main.pin",
        &["r/scan=1_1_1\t1\t1\t1000.0\t1000.0\tr\t0"],
    );
    let err = stage_rows(
        "main",
        &main,
        (
            &HashMap::from([psm("r/scan=9_9_1", 0.001, "K.PEPTIDE.R", "P1")]),
            &HashMap::new(),
        ),
        &mut Scans::default(),
    )
    .err()
    .unwrap();
    assert!(err.contains("is not in"), "{err}");
}

#[test]
fn co_isolated_precursors_of_one_scan_are_not_conflicts() {
    let dir = tempfile::tempdir().unwrap();
    let rows = [
        "r/scan=5_5_1_0\t1\t5\t1000.0\t1000.0\tr\t0",
        "r/scan=5_5_1_1\t1\t5\t1500.0\t1500.0\tr\t0",
    ];
    let a = pin(dir.path(), "a.pin", &rows);
    let b = pin(dir.path(), "b.pin", &rows);
    let rescored = HashMap::from([
        psm("r/scan=5_5_1_0", 0.001, "K.PEPTIDE.R", "P1"),
        psm("r/scan=5_5_1_1", 0.002, "K.OTHERSEQ.R", "P2"),
    ]);
    let mut scans = Scans::default();
    let decoys = HashMap::new();
    let first = stage_rows("a", &a, (&rescored, &decoys), &mut scans).unwrap();
    let second = stage_rows("b", &b, (&rescored, &decoys), &mut scans).unwrap();
    assert_ne!(
        first.rows[0].scan, first.rows[1].scan,
        "two precursors of one spectrum"
    );
    let out = dir.path().join("combined.tsv");
    let combined = write_combined(&out, &[first, second], 1.0).unwrap();
    let text = std::fs::read_to_string(&out).unwrap();
    assert_eq!(combined.accepted, 2, "both co-isolated PSMs are kept: {text}");
    assert!(
        text.contains("K.PEPTIDE.R") && text.contains("K.OTHERSEQ.R"),
        "{text}"
    );
}

#[test]
fn a_monoisotopic_correction_in_another_stage_is_the_same_precursor() {
    let mut scans = Scans::default();
    let main = scans.number("r\t7", 1001.003355, "main");
    assert_eq!(scans.number("r\t7", 1000.0, "open"), main);
    assert_eq!(scans.number("r\t7", 1001.003355, "open"), main);
    assert_ne!(scans.number("r\t7", 1500.0, "open"), main);
    assert_ne!(scans.number("r\t8", 1000.0, "open"), main);
}

#[test]
fn an_isotope_apart_within_one_stage_is_a_co_isolated_precursor() {
    let mut scans = Scans::default();
    let first = scans.number("r\t7", 1000.0, "main");
    let second = scans.number("r\t7", 1000.0 + ISOTOPE, "main");
    assert_ne!(first, second);
    assert_eq!(scans.number("r\t7", 1000.0, "main"), first);
}

#[test]
fn masses_a_hundredth_apart_within_one_stage_are_two_precursors() {
    let mut scans = Scans::default();
    let first = scans.number("r\t7", 1000.0, "main");
    let second = scans.number("r\t7", 1000.01, "main");
    assert_ne!(first, second);
    assert_eq!(scans.number("r\t7", 1000.01, "main"), second);
}

#[test]
fn an_equal_mass_in_another_stage_wins_over_a_nearby_one() {
    let mut scans = Scans::default();
    let first = scans.number("r\t7", 1000.0, "main");
    let second = scans.number("r\t7", 1000.01, "main");
    assert_eq!(scans.number("r\t7", 1000.01, "widen"), second);
    assert_eq!(scans.number("r\t7", 1000.0, "widen"), first);
    assert_eq!(scans.number("r\t7", 1000.005, "open"), first);
}

#[test]
fn an_exact_match_wins_over_an_isotope_shifted_one() {
    let mut scans = Scans::default();
    let shifted = scans.number("r\t7", 1001.003355, "main");
    let exact = scans.number("r\t7", 1000.0, "open");
    assert_eq!(exact, shifted);
    let mut scans = Scans::default();
    let low = scans.number("r\t7", 1000.0, "main");
    let high = scans.number("r\t7", 1001.003355, "main");
    assert_ne!(low, high);
    assert_eq!(scans.number("r\t7", 1001.003355, "open"), high);
    assert_eq!(scans.number("r\t7", 1000.0, "open"), low);
}

#[test]
fn a_title_ending_in_the_scan_number_is_one_spectrum_per_run_and_scan() {
    assert_eq!(spectrum_of("r/title_12_12_1", "r", "12"), "r\t12");
    assert_eq!(spectrum_of("r/title_12_12_1_0", "r", "12"), "r\t12");
    assert_eq!(spectrum_of("scan=7_7_1_0", "", "7"), "scan=7_7");
}
