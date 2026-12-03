//! Tests of the sample of each run.

use super::*;

#[test]
fn runs_of_one_source_name_share_a_sample_and_an_unlisted_run_is_its_own() {
    let sources: BTreeMap<String, String> = [
        ("a1", "HSA 0.1x"),
        ("b1", "HSA 1x"),
        ("a2", "HSA 0.1x"),
        ("b2", "HSA 1x"),
    ]
    .into_iter()
    .map(|(r, s)| (r.to_string(), s.to_string()))
    .collect();
    let samples = index_runs(&sources, &["b1", "a1", "x", "a2", "b2", "y"]);
    assert_eq!(samples.of_run, vec![0, 1, 2, 1, 0, 3]);
    assert_eq!(samples.names, ["HSA 1x", "HSA 0.1x", "x", "y"]);
}

#[test]
fn without_an_sdrf_there_is_no_sample() {
    assert_eq!(of_runs(None, &["a", "b"]), Ok(Samples::default()));
}

#[test]
fn the_samples_are_read_from_the_source_names_of_the_sdrf() {
    let dir = tempfile::tempdir().expect("tempdir");
    let path = dir.path().join("d.sdrf.tsv");
    std::fs::write(
        &path,
        "source name\tcomment[label]\tcomment[data file]\n\
         s1\tlabel free sample\tr1.raw\n\
         s2\tlabel free sample\tr2.raw\n\
         s1\tlabel free sample\tr3.raw\n",
    )
    .expect("write");
    let samples = of_runs(Some(&path), &["r1", "r2", "r3"]).expect("samples");
    assert_eq!(samples.of_run, vec![0, 1, 0]);
    assert_eq!(samples.names, ["s1", "s2"]);
}
