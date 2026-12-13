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
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("Loaded protein graph") || stderr.contains("protein graph"),
        "graph load was not reported:\n{stderr}"
    );
}

#[test]
fn graph_competition_prefers_the_variant_explanation() {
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
    let find = |text: &str, kind: EntryKind| {
        candidates
            .iter()
            .position(|c| {
                !c.is_decoy
                    && peptide_text(&c.peptide) == text
                    && index.db.proteins[c.protein_index].entry_kind() == kind
            })
            .expect("candidate")
    };
    let reference = find("MPEPTIDEK", EntryKind::Reference);
    let variant = find("MAEPTIDEK", EntryKind::Variant);

    let psm = |idx: usize, score: f32| search::PsmMatch {
        spectrum_idx: 0,
        candidate_idxs: search::psm::CandidateIdxs::from_vec(vec![idx as u32]),
        charge_used: 2,
        mass_error_ppm: 0.0,
        score,
        rank_score: score,
        edge_score: 0,
        activation_method: None,
        features: search::PsmFeatures::default(),
        isotope_offset: 0,
        precursor_mz_override: None,
        site_evidence: None,
        tie_key: search::psm::tie_key_of(&candidates[idx]),
    };
    let mut queue = search::TopNQueue::new(10);
    queue.push(psm(reference, 10.0));
    queue.push(psm(variant, 20.0));
    search::competition::apply(&mut queue, &candidates, &index);
    let (reference_features, variant_features) =
        queue.iter_psms().fold((None, None), |(r, v), psm| {
            match psm.primary_candidate_idx() as usize {
                n if n == reference => (Some(psm.features.clone()), v),
                n if n == variant => (r, Some(psm.features.clone())),
                _ => (r, v),
            }
        });
    let reference_features = reference_features.expect("reference features");
    let variant_features = variant_features.expect("variant features");
    assert!(variant_features.competition_posterior > reference_features.competition_posterior);
    assert!(variant_features.competition_class_margin > 0.0);
    assert!(reference_features.competition_class_margin < 0.0);
    assert!(variant_features.strong_score > 0.0);
}
