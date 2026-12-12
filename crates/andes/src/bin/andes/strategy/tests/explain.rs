use super::*;

#[test]
fn the_stage_table_counts_the_winners_of_each_stage() {
    let dir = tempfile::tempdir().unwrap();
    let tsv = dir.path().join("run.strategy.tsv");
    std::fs::write(
        &tsv,
        "PSMId\tStage\tLabel\tstage-q-value\tq-value\tpeptide\tproteinIds\n\
         a\tsemi\t1\t0.001\t0.001\tK.PEPTIDE.R\tP1\n\
         b\tmain\t1\t0.002\t0.002\tK.PEPTLDE.R\tP2\n\
         c\tmain\t-1\t0.003\t0.003\tK.EDITPEP.R\trev_P2\n\
         d\tmain\t1\t0.2\t0.2\tK.OTHER.R\tP3\n",
    )
    .unwrap();
    let counts = stage_counts(&tsv, 0.01).unwrap();
    assert_eq!(counts[0].0, "semi");
    assert_eq!(
        counts[1],
        (
            "main".to_string(),
            StageCount {
                targets: 1,
                decoys: 1,
                rows: 3
            }
        )
    );
    let lines = explain(&tsv, 0.01).unwrap();
    assert!(lines[0].contains("2 target PSMs"), "{lines:?}");
    assert!(lines.last().unwrap().contains("no tune stage"), "{lines:?}");
    std::fs::write(
        dir.path().join("run.strategy.yaml"),
        "strategy:\n  stages: [main]\n",
    )
    .unwrap();
    let lines = explain(&tsv, 0.01).unwrap();
    assert!(
        lines.iter().any(|l| l.contains("stages: [main]")),
        "{lines:?}"
    );
}
