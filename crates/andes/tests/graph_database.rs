use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;

use arrow::array::{ArrayRef, Float64Array, RecordBatch, StringArray, UInt32Array, UInt8Array};
use arrow::datatypes::{DataType, Field, Schema};
use input::graph::{load_graph, GraphLoadOptions};
use model::{EntryKind, PriorTier};
use parquet::arrow::ArrowWriter;
use search::candidates::enumerate_candidates;
use search::decoy::DecoyStrategy;
use search::{SearchIndex, SearchParams};
use tempfile::tempdir;

fn field(name: &str, data_type: DataType, nullable: bool) -> Field {
    Field::new(name, data_type, nullable)
}

fn write_table(path: &Path, fields: Vec<Field>, columns: Vec<ArrayRef>) {
    let schema = Arc::new(Schema::new(fields));
    let batch = RecordBatch::try_new(schema.clone(), columns).expect("record batch");
    let file = File::create(path).expect("create parquet");
    let mut writer = ArrowWriter::try_new(file, schema, None).expect("arrow writer");
    writer.write(&batch).expect("write batch");
    writer.close().expect("close writer");
}

fn write_metadata(dir: &Path, schema_version: u32) {
    std::fs::write(
        dir.join("metadata.json"),
        format!(
            "{{\"schema_version\":{schema_version},\"pgatk_version\":\"test\",\
             \"reference_proteome_md5\":\"\",\"settings\":{{}}}}"
        ),
    )
    .expect("metadata");
}

fn write_graph(dir: &Path, schema_version: u32) {
    write_metadata(dir, schema_version);
    write_table(
        &dir.join("proteins.parquet"),
        vec![
            field("protein_id", DataType::Utf8, false),
            field("accession", DataType::Utf8, false),
            field("gene", DataType::Utf8, true),
            field("transcript", DataType::Utf8, true),
            field("sequence", DataType::Utf8, false),
            field("sequence_md5", DataType::Utf8, false),
        ],
        vec![
            Arc::new(StringArray::from(vec!["P1", "P2"])),
            Arc::new(StringArray::from(vec!["ACC1", "ACC2"])),
            Arc::new(StringArray::from(vec![Some("G1"), None])),
            Arc::new(StringArray::from(vec![Some("T1"), None])),
            Arc::new(StringArray::from(vec!["MPEPTIDEK", "MAAAAAAAK"])),
            Arc::new(StringArray::from(vec!["", ""])),
        ],
    );
    write_table(
        &dir.join("alterations.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("protein_id", DataType::Utf8, false),
            field("start", DataType::UInt32, false),
            field("end", DataType::UInt32, false),
            field("ref_aa", DataType::Utf8, false),
            field("alt_aa", DataType::Utf8, false),
            field("kind", DataType::Utf8, false),
            field("consequence", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(vec!["alt1", "alt2", "alt4", "identity"])),
            Arc::new(StringArray::from(vec!["P1", "P1", "P2", "P1"])),
            Arc::new(UInt32Array::from(vec![1u32, 8, 1, 0])),
            Arc::new(UInt32Array::from(vec![2u32, 9, 2, 0])),
            Arc::new(StringArray::from(vec!["P", "K", "A", ""])),
            Arc::new(StringArray::from(vec!["A", "R", "D", ""])),
            Arc::new(StringArray::from(vec![
                "substitution",
                "substitution",
                "substitution",
                "identity",
            ])),
            Arc::new(StringArray::from(vec![
                Some("missense_variant"),
                Some("missense_variant"),
                Some("missense_variant"),
                None,
            ])),
        ],
    );
    write_table(
        &dir.join("origins.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("ordinal", DataType::UInt32, false),
            field("fasta_header", DataType::Utf8, false),
            field("source_database", DataType::Utf8, true),
            field("population_af", DataType::Float64, true),
            field("evidence", DataType::Utf8, true),
            field("clinical_significance", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(vec!["alt1", "alt2", "alt4"])),
            Arc::new(UInt32Array::from(vec![1u32, 2, 3])),
            Arc::new(StringArray::from(vec!["v1", "v2", "v4"])),
            Arc::new(StringArray::from(vec![
                Some("VCF"),
                Some("ClinVar"),
                Some("COSMIC"),
            ])),
            Arc::new(Float64Array::from(vec![Some(0.02), None, None])),
            Arc::new(StringArray::from(vec![None, Some("curated"), None])),
            Arc::new(StringArray::from(vec![None, Some("pathogenic"), None])),
        ],
    );
    write_table(
        &dir.join("samples.parquet"),
        vec![
            field("sample_id", DataType::Utf8, false),
            field("cohort", DataType::Utf8, true),
            field("ancestry", DataType::Utf8, true),
            field("metadata_json", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(vec!["S1"])),
            Arc::new(StringArray::from(vec![Some("C1")])),
            Arc::new(StringArray::from(vec![Option::<&str>::None])),
            Arc::new(StringArray::from(vec![Option::<&str>::None])),
        ],
    );
    write_table(
        &dir.join("carriers.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("sample_id", DataType::Utf8, false),
            field("genotype", DataType::Utf8, true),
            field("phase_set", DataType::Utf8, true),
            field("haplotype", DataType::UInt8, true),
        ],
        vec![
            Arc::new(StringArray::from(vec!["alt1", "alt2"])),
            Arc::new(StringArray::from(vec!["S1", "S1"])),
            Arc::new(StringArray::from(vec![Some("0|1"), Some("0|1")])),
            Arc::new(StringArray::from(vec![Some("PS1"), Some("PS1")])),
            Arc::new(UInt8Array::from(vec![Some(0u8), Some(0u8)])),
        ],
    );
    write_table(
        &dir.join("sites.parquet"),
        vec![
            field("protein_id", DataType::Utf8, false),
            field("position", DataType::UInt32, false),
            field("modification", DataType::Utf8, false),
            field("source", DataType::Utf8, true),
            field("evidence", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(Vec::<&str>::new())),
            Arc::new(UInt32Array::from(Vec::<u32>::new())),
            Arc::new(StringArray::from(Vec::<&str>::new())),
            Arc::new(StringArray::from(Vec::<Option<&str>>::new())),
            Arc::new(StringArray::from(Vec::<Option<&str>>::new())),
        ],
    );
}

fn graph_md5(sequence: &str) -> String {
    input::sequence_md5(sequence.as_bytes())
}

type TestProtein<'a> = (&'a str, &'a str, String);
type TestAlteration<'a> = (
    &'a str,
    &'a str,
    u32,
    u32,
    &'a str,
    &'a str,
    &'a str,
    Option<&'a str>,
);
type TestOrigin<'a> = (
    &'a str,
    Option<&'a str>,
    Option<f64>,
    Option<&'a str>,
    Option<&'a str>,
);
type TestCarrier<'a> = (
    &'a str,
    &'a str,
    Option<&'a str>,
    Option<&'a str>,
    Option<u8>,
);

fn write_graph_rows(
    dir: &Path,
    schema_version: u32,
    proteins: &[TestProtein],
    alterations: &[TestAlteration],
    origins: &[TestOrigin],
    carriers: &[TestCarrier],
) {
    write_metadata(dir, schema_version);
    let n = proteins.len();
    write_table(
        &dir.join("proteins.parquet"),
        vec![
            field("protein_id", DataType::Utf8, false),
            field("accession", DataType::Utf8, false),
            field("gene", DataType::Utf8, true),
            field("transcript", DataType::Utf8, true),
            field("sequence", DataType::Utf8, false),
            field("sequence_md5", DataType::Utf8, false),
        ],
        vec![
            Arc::new(StringArray::from(
                proteins.iter().map(|p| p.0).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                proteins.iter().map(|p| p.0).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(vec![None::<&str>; n])),
            Arc::new(StringArray::from(vec![None::<&str>; n])),
            Arc::new(StringArray::from(
                proteins.iter().map(|p| p.1).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                proteins.iter().map(|p| p.2.as_str()).collect::<Vec<_>>(),
            )),
        ],
    );
    write_table(
        &dir.join("alterations.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("protein_id", DataType::Utf8, false),
            field("start", DataType::UInt32, false),
            field("end", DataType::UInt32, false),
            field("ref_aa", DataType::Utf8, false),
            field("alt_aa", DataType::Utf8, false),
            field("kind", DataType::Utf8, false),
            field("consequence", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.0).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.1).collect::<Vec<_>>(),
            )),
            Arc::new(UInt32Array::from(
                alterations.iter().map(|a| a.2).collect::<Vec<_>>(),
            )),
            Arc::new(UInt32Array::from(
                alterations.iter().map(|a| a.3).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.4).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.5).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.6).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                alterations.iter().map(|a| a.7).collect::<Vec<_>>(),
            )),
        ],
    );
    write_table(
        &dir.join("origins.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("ordinal", DataType::UInt32, false),
            field("fasta_header", DataType::Utf8, false),
            field("source_database", DataType::Utf8, true),
            field("population_af", DataType::Float64, true),
            field("evidence", DataType::Utf8, true),
            field("clinical_significance", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(
                origins.iter().map(|o| o.0).collect::<Vec<_>>(),
            )),
            Arc::new(UInt32Array::from(
                (0..origins.len() as u32).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(vec![""; origins.len()])),
            Arc::new(StringArray::from(
                origins.iter().map(|o| o.1).collect::<Vec<_>>(),
            )),
            Arc::new(Float64Array::from(
                origins.iter().map(|o| o.2).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                origins.iter().map(|o| o.3).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                origins.iter().map(|o| o.4).collect::<Vec<_>>(),
            )),
        ],
    );
    write_table(
        &dir.join("samples.parquet"),
        vec![
            field("sample_id", DataType::Utf8, false),
            field("cohort", DataType::Utf8, true),
            field("ancestry", DataType::Utf8, true),
            field("metadata_json", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(vec!["S1"])),
            Arc::new(StringArray::from(vec![None::<&str>])),
            Arc::new(StringArray::from(vec![None::<&str>])),
            Arc::new(StringArray::from(vec![None::<&str>])),
        ],
    );
    write_table(
        &dir.join("carriers.parquet"),
        vec![
            field("alteration_id", DataType::Utf8, false),
            field("sample_id", DataType::Utf8, false),
            field("genotype", DataType::Utf8, true),
            field("phase_set", DataType::Utf8, true),
            field("haplotype", DataType::UInt8, true),
        ],
        vec![
            Arc::new(StringArray::from(
                carriers.iter().map(|c| c.0).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                carriers.iter().map(|c| c.1).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                carriers.iter().map(|c| c.2).collect::<Vec<_>>(),
            )),
            Arc::new(StringArray::from(
                carriers.iter().map(|c| c.3).collect::<Vec<_>>(),
            )),
            Arc::new(UInt8Array::from(
                carriers.iter().map(|c| c.4).collect::<Vec<_>>(),
            )),
        ],
    );
    write_table(
        &dir.join("sites.parquet"),
        vec![
            field("protein_id", DataType::Utf8, false),
            field("position", DataType::UInt32, false),
            field("modification", DataType::Utf8, false),
            field("source", DataType::Utf8, true),
            field("evidence", DataType::Utf8, true),
        ],
        vec![
            Arc::new(StringArray::from(Vec::<&str>::new())),
            Arc::new(UInt32Array::from(Vec::<u32>::new())),
            Arc::new(StringArray::from(Vec::<&str>::new())),
            Arc::new(StringArray::from(Vec::<Option<&str>>::new())),
            Arc::new(StringArray::from(Vec::<Option<&str>>::new())),
        ],
    );
}

fn graph_dir(version: u32) -> (tempfile::TempDir, PathBuf) {
    let dir = tempdir().expect("tempdir");
    write_graph(dir.path(), version);
    let path = dir.path().to_path_buf();
    (dir, path)
}

fn peptide_text(peptide: &model::Peptide) -> String {
    peptide.residues.iter().map(|a| a.residue as char).collect()
}

#[test]
fn reader_materialises_variants_and_phased_combinations() {
    let (_temp, dir) = graph_dir(1);
    let (db, stats) = load_graph(
        &dir,
        GraphLoadOptions {
            max_alterations: 2,
            knockoffs: None,
        },
    )
    .expect("load graph");

    assert_eq!(stats.proteins, 2);
    assert_eq!(stats.alterations, 4);
    assert_eq!(stats.combinations, 1);
    assert_eq!(stats.identity_alterations, 1);
    assert_eq!(db.proteins.len(), 2 + 3 + 1);

    let reference = db
        .proteins
        .iter()
        .find(|p| p.accession == "P1")
        .expect("P1");
    assert_eq!(reference.entry_kind(), EntryKind::Reference);
    assert_eq!(reference.sequence.as_slice(), b"MPEPTIDEK");

    let variant = db
        .proteins
        .iter()
        .find(|p| p.origin().is_some_and(|o| o.feature.as_ref() == "alt1"))
        .expect("alt1");
    assert_eq!(variant.entry_kind(), EntryKind::Variant);
    assert_eq!(variant.sequence.as_slice(), b"MAEPTIDEK");
    let origin = variant.origin().expect("origin");
    assert_eq!(origin.family.as_ref(), "P1");
    assert_eq!(origin.tier, PriorTier::Sample);
    assert!(origin.source.as_deref().is_some_and(|s| s.contains("S1")));
    assert!(!variant.variant_parts().is_empty());

    assert!(db.proteins.iter().any(|p| p.sequence == b"MAEPTIDER"));
}

#[test]
fn graph_search_generates_each_pgatk_decoy_strategy() {
    let (_temp, dir) = graph_dir(1);
    let (db, _) = load_graph(
        &dir,
        GraphLoadOptions {
            max_alterations: 2,
            knockoffs: None,
        },
    )
    .expect("load graph");
    for strategy in [
        DecoyStrategy::ProteinReverse,
        DecoyStrategy::ProteinShuffle,
        DecoyStrategy::DecoyPyrat,
        DecoyStrategy::Pgdbdeep,
    ] {
        let index = SearchIndex::from_target_db_with_strategy(&db, "DECOY", None, strategy, 42);
        assert_eq!(
            index.db.proteins.len(),
            2 * db.proteins.len(),
            "{strategy:?} must add one decoy per materialised graph protein"
        );
        assert!(
            index
                .db
                .proteins
                .iter()
                .filter(|p| index.is_decoy_accession(&p.accession))
                .count()
                == db.proteins.len(),
            "{strategy:?} decoy accessions"
        );
    }
}

#[test]
fn peptide_generation_keeps_reference_and_variant_peptides() {
    let (_temp, dir) = graph_dir(1);
    let (db, _) = load_graph(
        &dir,
        GraphLoadOptions {
            max_alterations: 1,
            knockoffs: None,
        },
    )
    .expect("load graph");
    let index = SearchIndex::from_target_db(&db, "XXX_");
    let aa_set = model::amino_acid::set::AminoAcidSetBuilder::new_standard()
        .build()
        .expect("amino acids");
    let mut params = SearchParams::default_tryptic(aa_set);
    params.min_length = 5;
    params.max_length = 20;
    params.max_missed_cleavages = 0;
    let candidates: Vec<_> = enumerate_candidates(&index, &params, "XXX_").collect();

    let reference_peptide = candidates.iter().any(|c| {
        peptide_text(&c.peptide) == "MPEPTIDEK"
            && index.db.proteins[c.protein_index].entry_kind() == EntryKind::Reference
    });
    let variant_peptide = candidates.iter().any(|c| {
        peptide_text(&c.peptide) == "MAEPTIDEK"
            && index.db.proteins[c.protein_index].entry_kind() == EntryKind::Variant
    });
    assert!(reference_peptide);
    assert!(variant_peptide);
}

#[test]
fn variant_peptide_infers_into_the_canonical_family() {
    let (_temp, dir) = graph_dir(1);
    let (db, _) = load_graph(
        &dir,
        GraphLoadOptions {
            max_alterations: 1,
            knockoffs: None,
        },
    )
    .expect("load graph");
    let index = SearchIndex::from_target_db(&db, "XXX_");
    let variant = db
        .proteins
        .iter()
        .find(|p| p.origin().is_some_and(|o| o.feature.as_ref() == "alt1"))
        .expect("alt1");
    let psm = output::PercolatorPsm {
        psm_id: "1".into(),
        q_value: 0.001,
        pooled_q_value: None,
        pep: 0.001,
        score: Some(10.0),
        peptide: "MAEPTIDEK".into(),
        proteins: variant.accession.clone(),
    };
    let mut targets = HashMap::new();
    targets.insert("1".to_string(), psm);
    let inference = output::infer_protein_groups(&targets, &HashMap::new(), &index, |_| true);
    assert!(!inference.groups.is_empty());
    assert!(inference
        .groups
        .iter()
        .any(|group| group.families.iter().any(|family| family == "P1")));
}

#[test]
fn unsupported_schema_is_rejected() {
    let (_temp, dir) = graph_dir(2);
    let error = load_graph(&dir, GraphLoadOptions::default()).expect_err("schema 2");
    assert!(error.to_string().contains("not supported"));
}

#[test]
fn canonical_entries_have_no_unused_annotation_but_variants_do() {
    let (_temp, dir) = graph_dir(1);
    let (db, _) = load_graph(&dir, GraphLoadOptions::default()).expect("load graph");
    let reference = db
        .proteins
        .iter()
        .find(|p| p.accession == "P2")
        .expect("P2");
    assert!(reference.annotation.is_none());
    assert_eq!(reference.sequence.as_slice(), b"MAAAAAAAK");
}

fn fixture(rel: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
}

#[test]
fn cli_accepts_a_graph_directory_as_database() {
    let (_temp, dir) = graph_dir(1);
    let out_dir = tempdir().expect("output tempdir");
    let pin = out_dir.path().join("graph.pin");
    let output = Command::new(env!("CARGO_BIN_EXE_andes"))
        .arg("--spectrum")
        .arg(fixture("test-fixtures/test.mgf.gz"))
        .arg("--database")
        .arg(&dir)
        .arg("--graph-max-alterations")
        .arg("1")
        .arg("--decoy-strategy")
        .arg("protein-reverse")
        .arg("--uniprot-variants")
        .arg("--output-pin")
        .arg(&pin)
        .output()
        .expect("run andes");
    assert!(
        output.status.success(),
        "andes failed on a graph database:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(pin.is_file(), "no PIN written");
    let text = std::fs::read_to_string(&pin).expect("read PIN");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let variant_col = header
        .iter()
        .position(|c| *c == "IsVariant")
        .expect("IsVariant column");
    let variants: Vec<&str> = lines
        .filter_map(|line| line.split('\t').nth(variant_col))
        .collect();
    assert!(
        variants.contains(&"1") && variants.contains(&"0"),
        "the PIN must keep both reference and variant explanations for rescoring"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Loaded protein graph") || stderr.contains("protein graph"),
        "graph load was not reported:\n{stderr}"
    );
    assert!(
        stderr.contains("--uniprot-variants needs a UniProt XML database")
            && stderr.contains("is a pgatk protein graph"),
        "the UniProt-only flag warning must name the graph format:\n{stderr}"
    );
}

#[test]
fn real_pgatk_graph_normalizes_trailing_stops_and_keeps_stop_edits() {
    let dir = tempdir().expect("tempdir");
    let raw = "MPEPTIDEA*";
    write_graph_rows(
        dir.path(),
        1,
        &[("P1", raw, graph_md5(raw))],
        &[
            ("stop_gain", "P1", 8, 9, "A", "*", "substitution", None),
            ("stop_loss", "P1", 9, 10, "*", "Q", "stop_lost", None),
            ("frameshift", "P1", 4, 5, "T", "Q*", "frameshift", None),
        ],
        &[],
        &[],
    );
    let (db, stats) = load_graph(
        dir.path(),
        GraphLoadOptions {
            max_alterations: 1,
            knockoffs: None,
        },
    )
    .expect("load graph");
    assert_eq!(stats.proteins, 1);
    assert_eq!(stats.alterations, 3);
    assert_eq!(stats.annotations.variant_entries, 3);
    assert!(
        stats.annotations.dropped.is_empty(),
        "{:?}",
        stats.annotations.dropped
    );
    assert_eq!(
        db.proteins.len(),
        4,
        "reference plus three stop/frameshift variants"
    );
    let reference = db
        .proteins
        .iter()
        .find(|p| p.accession == "P1")
        .expect("P1");
    assert_eq!(reference.sequence.as_slice(), b"MPEPTIDEA");
    assert!(db.proteins.iter().any(|p| p.sequence == b"MPEPTIDE"));
    assert!(db.proteins.iter().any(|p| p.sequence == b"MPEPTIDEAQ"));
    assert!(db.proteins.iter().any(|p| p.sequence == b"MPEPQ"));

    let index = SearchIndex::from_target_db(&db, "XXX_");
    let aa_set = model::amino_acid::set::AminoAcidSetBuilder::new_standard()
        .build()
        .expect("amino acids");
    let mut params = SearchParams::default_tryptic(aa_set);
    params.min_length = 5;
    params.max_length = 20;
    params.max_missed_cleavages = 0;
    let candidates: Vec<_> = enumerate_candidates(&index, &params, "XXX_").collect();
    assert!(
        candidates.iter().any(|c| {
            peptide_text(&c.peptide) == "MPEPTIDEA"
                && index.db.proteins[c.protein_index].entry_kind() == EntryKind::Reference
        }),
        "the C-terminal peptide of the normalized canonical protein must be digested"
    );
}

#[test]
fn graph_sequence_md5_mismatch_is_rejected() {
    let dir = tempdir().expect("tempdir");
    write_graph_rows(
        dir.path(),
        1,
        &[("P1", "MPEPTIDEA*", "not-the-md5".to_string())],
        &[],
        &[],
        &[],
    );
    let error = load_graph(dir.path(), GraphLoadOptions::default()).expect_err("bad md5");
    let text = error.to_string();
    assert!(
        text.contains("sequence_md5") && text.contains("P1"),
        "{text}"
    );
}

#[test]
fn genotypes_filter_provenance_and_phased_combinations() {
    let dir = tempdir().expect("tempdir");
    let raw = "MPEPTIDEK";
    write_graph_rows(
        dir.path(),
        1,
        &[("P1", raw, graph_md5(raw))],
        &[
            ("alt1", "P1", 1, 2, "P", "A", "substitution", None),
            ("alt2", "P1", 3, 4, "P", "V", "substitution", None),
            ("alt3", "P1", 8, 9, "K", "R", "substitution", None),
        ],
        &[],
        &[
            ("alt1", "S0", Some("0/0"), Some("PS1"), Some(0)),
            ("alt2", "S0", None, Some("PS1"), Some(0)),
            ("alt3", "S0", Some("0|1"), Some("PS1"), Some(0)),
        ],
    );
    let (db, stats) = load_graph(
        dir.path(),
        GraphLoadOptions {
            max_alterations: 2,
            knockoffs: None,
        },
    )
    .expect("load graph");
    assert_eq!(stats.carriers, 3);
    assert_eq!(
        stats.combinations, 1,
        "only alt2+alt3 are carriers on the haplotype"
    );
    assert_eq!(
        db.proteins.len(),
        5,
        "reference, three single variants and one combination"
    );

    let find = |feature: &str| {
        db.proteins
            .iter()
            .find(|p| p.origin().is_some_and(|o| o.feature.as_ref() == feature))
            .unwrap_or_else(|| panic!("variant {feature}"))
    };
    let non_carrier = find("alt1").origin().expect("alt1 origin");
    assert_eq!(non_carrier.tier, PriorTier::Catalogue);
    assert!(
        !non_carrier
            .source
            .as_deref()
            .unwrap_or_default()
            .contains("S0"),
        "a 0/0 carrier must not name the sample: {:?}",
        non_carrier.source
    );
    for feature in ["alt2", "alt3"] {
        let origin = find(feature).origin().expect("variant origin");
        assert_eq!(origin.tier, PriorTier::Sample);
        assert!(
            origin.source.as_deref().unwrap_or_default().contains("S0"),
            "a carrier (including a null genotype) names the sample: {:?}",
            origin.source
        );
    }
    assert!(db.proteins.iter().any(|p| p.sequence == b"MPEVTIDER"));
    assert!(
        !db.proteins
            .iter()
            .any(|p| p.sequence == b"MAEVTIDEK" || p.sequence == b"MAEPTIDER"),
        "the 0/0 carrier must not enter phased combinations"
    );
}

#[test]
fn phased_combinations_skip_distant_alterations() {
    let dir = tempdir().expect("tempdir");
    let raw = format!("M{}K", "A".repeat(98));
    write_graph_rows(
        dir.path(),
        1,
        &[("P1", raw.as_str(), graph_md5(&raw))],
        &[
            ("near1", "P1", 2, 3, "A", "G", "substitution", None),
            ("near2", "P1", 20, 21, "A", "V", "substitution", None),
            ("far", "P1", 80, 81, "A", "L", "substitution", None),
        ],
        &[],
        &[
            ("near1", "S1", Some("0|1"), Some("PS1"), Some(0)),
            ("near2", "S1", Some("0|1"), Some("PS1"), Some(0)),
            ("far", "S1", Some("0|1"), Some("PS1"), Some(0)),
        ],
    );
    let (db, stats) = load_graph(
        dir.path(),
        GraphLoadOptions {
            max_alterations: 2,
            knockoffs: None,
        },
    )
    .expect("load graph");
    assert_eq!(
        stats.combinations, 1,
        "only the nearby pair fits one peptide"
    );
    assert_eq!(db.proteins.len(), 5);
}

fn standard_residue_mass(aa: u8) -> f64 {
    match aa {
        b'G' => 57.021464,
        b'A' => 71.037114,
        b'S' => 87.032028,
        b'P' => 97.052764,
        b'V' => 99.068414,
        b'T' => 101.047679,
        b'C' => 103.009185,
        b'L' | b'I' => 113.084064,
        b'N' => 114.042927,
        b'D' => 115.026943,
        b'Q' => 128.058578,
        b'K' => 128.094963,
        b'E' => 129.042593,
        b'M' => 131.040485,
        b'H' => 137.058912,
        b'F' => 147.068414,
        b'R' => 156.101111,
        b'Y' => 163.063329,
        b'W' => 186.079313,
        _ => panic!("residue {} not in the table", aa as char),
    }
}

fn synthetic_peptide_mgf(entries: &[(&str, &str)]) -> String {
    const PROTON: f64 = 1.007276466;
    const H2O: f64 = 18.010564684;
    let mut mgf = String::new();
    for (i, (title, peptide)) in entries.iter().enumerate() {
        let residues: Vec<f64> = peptide.bytes().map(standard_residue_mass).collect();
        let neutral: f64 = residues.iter().sum::<f64>() + H2O;
        let mz = (neutral + 2.0 * PROTON) / 2.0;
        mgf.push_str(&format!(
            "BEGIN IONS\nTITLE={title}\nSCANS={}\nPEPMASS={mz:.6}\nCHARGE=2+\n",
            i + 1
        ));
        for i in 1..residues.len() {
            let b: f64 = residues[..i].iter().sum::<f64>() + PROTON;
            let y: f64 = residues[i..].iter().sum::<f64>() + H2O + PROTON;
            mgf.push_str(&format!("{b:.5} 1000.0\n{y:.5} 1000.0\n"));
        }
        mgf.push_str("END IONS\n");
    }
    mgf
}

fn graph_rescore_fixture(dir: &Path) -> (PathBuf, PathBuf) {
    let graph = dir.join("graph");
    std::fs::create_dir(&graph).expect("graph dir");
    let raw = "MPEPTIDEK*";
    write_graph_rows(
        &graph,
        1,
        &[("P1", raw, graph_md5(raw))],
        &[
            (
                "alt1",
                "P1",
                1,
                2,
                "P",
                "E",
                "substitution",
                Some("missense_variant"),
            ),
            (
                "alt2",
                "P1",
                2,
                3,
                "E",
                "P",
                "substitution",
                Some("missense_variant"),
            ),
            (
                "delP",
                "P1",
                1,
                2,
                "P",
                "",
                "deletion",
                Some("inframe_deletion"),
            ),
        ],
        &[],
        &[
            ("alt1", "S1", Some("0|1"), Some("PS1"), Some(0)),
            ("alt2", "S1", Some("0|1"), Some("PS1"), Some(0)),
            ("delP", "S1", Some("0|1"), None, None),
        ],
    );
    let spectra = dir.join("spectra.mgf");
    let entries: Vec<(&str, &str)> = vec![
        ("ref1", "MPEPTIDEK"),
        ("ref2", "MPEPTIDEK"),
        ("ref3", "MPEPTIDEK"),
        ("ref4", "MPEPTIDEK"),
        ("combo1", "MEPPTIDEK"),
        ("combo2", "MEPPTIDEK"),
        ("combo3", "MEPPTIDEK"),
        ("combo4", "MEPPTIDEK"),
        ("indel1", "MEPTIDEK"),
        ("indel2", "MEPTIDEK"),
        ("indel3", "MEPTIDEK"),
        ("indel4", "MEPTIDEK"),
    ];
    std::fs::write(&spectra, synthetic_peptide_mgf(&entries)).expect("write MGF");
    (graph, spectra)
}

fn pin_table(path: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    let text = std::fs::read_to_string(path).expect("read PIN");
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()
        .expect("PIN header")
        .split('\t')
        .map(str::to_string)
        .collect();
    let rows: Vec<Vec<String>> = lines
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    (header, rows)
}

fn filtered_peptides(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path).expect("read filtered TSV");
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().expect("TSV header").split('\t').collect();
    let peptide = header
        .iter()
        .position(|h| *h == "peptide")
        .expect("peptide column");
    lines
        .filter_map(|line| line.split('\t').nth(peptide))
        .map(str::to_string)
        .collect()
}

#[test]
fn graph_rescore_keeps_reference_and_variant_explanations_and_applies_knockoffs() {
    let dir = tempdir().expect("tempdir");
    let (graph, spectra) = graph_rescore_fixture(dir.path());

    let run = |tag: &str, knockoffs: Option<&str>| -> (std::process::Output, PathBuf) {
        let pin = dir.path().join(format!("{tag}.pin"));
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_andes"));
        cmd.arg("--spectrum")
            .arg(&spectra)
            .arg("--database")
            .arg(&graph)
            .arg("--graph-max-alterations")
            .arg("2")
            .arg("--rescore")
            .arg("--psm-fdr")
            .arg("0.99")
            .arg("--proteoform-fdr")
            .arg("0.99")
            .arg("--predict")
            .arg("none")
            .arg("--fragmentation")
            .arg("HCD")
            .arg("--fragment-tol-ppm")
            .arg("20")
            .arg("--fragment-index")
            .arg("off")
            .arg("--decoy-strategy")
            .arg("protein-reverse")
            .arg("--decoy-prefix")
            .arg("XXX_")
            .arg("--output-pin")
            .arg(&pin);
        if let Some(n) = knockoffs {
            cmd.arg("--knockoffs").arg(n);
        }
        let out = cmd.output().expect("run andes");
        if !out.status.success() {
            let pin_text = std::fs::read_to_string(&pin).unwrap_or_default();
            panic!(
                "andes {tag} failed:\n{}\nPIN:\n{pin_text}",
                String::from_utf8_lossy(&out.stderr)
            );
        }
        (out, pin)
    };

    let (default_out, default_pin) = run("default", None);
    let default_stderr = String::from_utf8_lossy(&default_out.stderr);
    assert!(
        default_stderr.contains("Loaded protein graph"),
        "graph load not reported:\n{default_stderr}"
    );
    assert!(
        default_stderr.contains("3 single claims, 0 alterations skipped"),
        "the graph log must count single claims separately from combinations:\n{default_stderr}"
    );

    let (header, rows) = pin_table(&default_pin);
    let col = |name: &str| {
        header
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("missing PIN column {name}: {header:?}"))
    };
    let (scan, exp_mass, peptide, variant) = (
        col("ScanNr"),
        col("ExpMass"),
        col("Peptide"),
        col("IsVariant"),
    );
    let mut reference_and_combo_scan = false;
    for row in &rows {
        let (p, z) = (row[peptide].as_str(), row[variant].as_str());
        if p.contains("MEPPTIDEK") && z == "1" {
            let combo_mass: f64 = row[exp_mass].parse().expect("combo ExpMass");
            reference_and_combo_scan = rows.iter().any(|other| {
                other[scan] == row[scan]
                    && other[peptide].contains("MPEPTIDEK")
                    && other[variant] == "0"
                    && (other[exp_mass].parse::<f64>().expect("ref ExpMass") - combo_mass).abs()
                        < 1e-4
            });
        }
    }
    assert!(
        reference_and_combo_scan,
        "reference and phased combination must be in the PIN as competing explanations of one scan/mass"
    );
    assert!(
        rows.iter()
            .any(|r| r[peptide].contains("MEPTIDEK") && r[variant] == "1"),
        "the deletion variant must be in the PIN"
    );

    let q_tag = dir.path().join("default.q0p99.tsv");
    let default_accepted = filtered_peptides(&q_tag);
    assert!(
        default_accepted.iter().any(|p| p.contains("MPEPTIDEK")),
        "the reference peptide must still be accepted with knockoffs on: {default_accepted:?}"
    );
    assert!(
        !default_accepted.iter().any(|p| p.contains("MEPPTIDEK")),
        "with knockoffs enabled an untested combination variant must not be accepted: {default_accepted:?}"
    );
    assert!(
        !default_accepted.iter().any(|p| p.contains("MEPTIDEK")),
        "with knockoffs enabled an untested indel must not be accepted: {default_accepted:?}"
    );
    assert!(
        default_stderr.contains("have no knockoff") && default_stderr.contains("--knockoffs 0"),
        "the log must explain the untested-variant rejection:\n{default_stderr}"
    );

    let (_, off_pin) = run("knockoffs0", Some("0"));
    let _ = off_pin;
    let off_accepted = filtered_peptides(&dir.path().join("knockoffs0.q0p99.tsv"));
    assert!(
        off_accepted.iter().any(|p| p.contains("MPEPTIDEK")),
        "the reference peptide stays accepted: {off_accepted:?}"
    );
    assert!(
        off_accepted.iter().any(|p| p.contains("MEPPTIDEK")),
        "--knockoffs 0 leaves the phased combination to the class FDR: {off_accepted:?}"
    );
    assert!(
        off_accepted.iter().any(|p| p.contains("MEPTIDEK")),
        "--knockoffs 0 leaves the deletion variant to the class FDR: {off_accepted:?}"
    );
}
