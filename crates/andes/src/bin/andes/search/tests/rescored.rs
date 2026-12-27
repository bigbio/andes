//! Tests of the post-processing of the rescored PSMs.

use std::collections::HashMap;

use super::apply_offset_group_fdr;

#[test]
fn the_offset_group_fdr_stops_on_a_pin_it_cannot_read() {
    let dir = tempfile::tempdir().unwrap();
    let pin = dir.path().join("gone.pin");
    let error = apply_offset_group_fdr(&pin, &mut HashMap::new(), &HashMap::new(), 0.01)
        .expect_err("the q-values asked for cannot be computed");
    assert!(error.contains("--open-search-fdr offset"), "{error}");
    assert!(error.contains("gone.pin"), "{error}");
}
