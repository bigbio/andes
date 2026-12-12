//! The cross-link feature table (`<base>.xl.features.parquet`): one row per quantified
//! cross-linked precursor, run and channel, with the evidence it rests on, its MS1 quantity
//! and the quality of its feature. A precursor is one charge of one elution group of a
//! cross-linked peptide pair; the group says whether its link sites are resolved. A channel is
//! one form of an isotope-labelled reagent family; a label-free run has one row per precursor
//! and run, and its channel columns are null.

use std::path::Path;
use std::sync::Arc;

use arrow::array::{ArrayRef, BooleanArray, Float64Array, Int32Array, StringArray, UInt32Array};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::versioned::{read_table, write_table, ReadTable, TableVersion, BATCH_ROWS};

const TABLE: TableVersion = TableVersion {
    key: "andes.xl_features.schema",
    version: "1.3",
    major: 1,
    what: "cross-link feature table",
};

/// One cross-linked precursor in one run.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct XlFeatureRow {
    pub run: String,
    /// The precursor key: linker, both peptides with their modifications and link sites,
    /// charge, and `#n` for the n-th elution group of a peptide pair that has several.
    pub precursor: String,
    /// The residue pair of the link sites the elution group is reported with.
    pub residue_pair: String,
    pub protein_pair: String,
    pub link: String,
    pub crosslinker: String,
    /// The 1-based position of the elution group among those of its peptide pair.
    pub elution_group: u32,
    /// Whether the matches of the elution group agree on the link sites and no other group
    /// of the peptide pair has more support for them. Only then does the row enter the
    /// quantity of `residue_pair`.
    pub site_resolved: bool,
    /// The residue pairs that the matches of the elution group name, the best supported
    /// first, joined by ` | `.
    pub site_candidates: String,
    /// The bare sequence, the peptide with its modifications, the 1-based link site and the
    /// kind of site (`nterm`, `cterm` or the linked residue) of each peptide. The two
    /// peptides are in sorted order, as in the keys, not the alpha and beta of the search.
    pub alpha_peptide: String,
    pub alpha_peptidoform: String,
    pub alpha_site: u32,
    pub alpha_site_kind: String,
    pub beta_peptide: String,
    pub beta_peptidoform: String,
    pub beta_site: u32,
    pub beta_site_kind: String,
    pub charge: u32,
    pub mono_mz: f64,
    /// `identified` (a cross-link spectrum match in this run) or `transferred` (measured at
    /// the retention time the alignment predicts, without one).
    pub evidence: String,
    /// Whether the value is reported as a quantity: an identification whose isotope pattern
    /// fits, or a transfer at or below the transfer q-value threshold, and in either case a
    /// peak that no other elution group has the better claim on.
    pub accepted: bool,
    /// The elution group (`elution_group` of the same peptide pair) that has the peak of this
    /// row's feature, when another row of the ion in the run has the better claim on it; such
    /// a row is not accepted. Null otherwise.
    pub claimed_by: Option<u32>,
    /// The MS1 area over the whole isotope envelope; null without a feature. In a labelled
    /// reagent family it is the channel's area in the joint fit of the cross-link's whole
    /// envelope (amplitude · peak width · √(2π), proportional to the number of ions of all the
    /// channel's isotopologues): comparable between the channels of one precursor and run, not
    /// with a label-free quantity, and null for a channel without an identification.
    pub quantity: Option<f64>,
    /// The q-value of the feature against the feature at its shifted decoy mass.
    pub quant_q: Option<f64>,
    pub feature_score: Option<f64>,
    /// Where the feature was looked for: the retention time of the identification, or the
    /// predicted one of a transfer with its standard deviation, in seconds. With a labelled
    /// reagent family it is on the time of the first channel: an identification in a later
    /// channel is moved by that channel's retention-time shift.
    pub anchor_rt_s: f64,
    pub anchor_sd_s: f64,
    pub apex_rt_s: Option<f64>,
    pub rt_start_s: Option<f64>,
    pub rt_stop_s: Option<f64>,
    pub apex_intensity: Option<f64>,
    /// The height of the strongest isotope at the apex over the detection limit of the apex
    /// scan (the lowest intensity that scan records); null without a feature.
    pub apex_to_limit: Option<f64>,
    /// The fitted height of the strongest isotope at the apex over the run's detection
    /// threshold there: at 1 the run records that isotope at the apex half of the time, below
    /// 1 the feature is below the run's detection; null without a feature.
    pub apex_to_threshold: Option<f64>,
    pub cosine: Option<f64>,
    pub n_isotopes: u32,
    pub n_isotopes_found: u32,
    pub scan: i32,
    pub csm_score: Option<f64>,
    pub n_csms: u32,
    pub residue_pair_q: f64,
    /// The elution group, unique in the table: the sites it is reported with, and `#n` for
    /// the n-th group of a peptide pair that has several. Its precursors are this key with
    /// their charge. An elution group that is not site-resolved is its own entity, a group of
    /// site isomers that the matches could not tell apart. Rows with one key are one elution
    /// peak. Groups are formed among runs aligned together, so runs that are not aligned
    /// together never share a key: there a cross-link is the same by its `residue_pair` and
    /// peptides when it is site-resolved, and cannot be told otherwise.
    pub elution_group_key: String,
    /// The q-value of `protein_pair` for an inter-protein link that has one; null otherwise.
    pub protein_pair_q: Option<f64>,
    /// Whether the sites the elution group stands for (its reported sites when it is
    /// site-resolved, else every candidate) are all inter-protein links of `protein_pair`.
    /// A row counts toward its protein pair when it is `accepted`, this is true and
    /// `protein_pair_q` is at or below the threshold the consumer chooses.
    pub protein_pair_unambiguous: bool,
    /// The 1-based channel of a labelled reagent family, lightest first; null label-free.
    pub channel: Option<u32>,
    /// The reagent form of `channel` (for example `BS3-d4`); null label-free.
    pub label: Option<String>,
    /// `identified` (a cross-link spectrum match of the run identifies this channel and the
    /// joint fit gives its quantity, which can be 0) or `not_quantifiable` (identified, but
    /// there is no joint fit or the channel's envelope does not match its expected isotope
    /// pattern); null for a channel without an identification and label-free.
    pub channel_status: Option<String>,
    /// The q-value of a channel quantified without an identification of its own (match
    /// between channels); null for every other row. No row is quantified that way yet, so it
    /// is always null.
    pub channel_q: Option<f64>,
    /// The standard error of `quantity` from the joint fit; null label-free and where
    /// `quantity` is null.
    pub quantity_se: Option<f64>,
    /// The log2 of `quantity` over channel 1's in the same precursor and run, without
    /// normalisation. Null on channel 1, label-free, and unless both channels are
    /// `identified` with a quantity above 0.
    pub log2_ratio: Option<f64>,
    /// The standard error of `log2_ratio`, with the covariance between the two channels of
    /// the joint fit; null where `log2_ratio` is.
    pub log2_ratio_se: Option<f64>,
    /// The seconds from channel 1's apex to this channel's that the joint fit assumed; null on
    /// channel 1, label-free, and on a row that was not fitted.
    pub rt_shift_s: Option<f64>,
    /// Where `rt_shift_s` was learnt: `ion` (from this precursor's own channels), `run` (the
    /// median of the run's links), `pooled` (the median of the links of every run) or `none`
    /// (0, learnt nowhere); null where `rt_shift_s` is.
    pub rt_shift_level: Option<String>,
}

fn schema() -> Schema {
    let text = |name: &str| Field::new(name, DataType::Utf8, false);
    let count = |name: &str| Field::new(name, DataType::UInt32, false);
    let number = |name: &str| Field::new(name, DataType::Float64, false);
    let maybe = |name: &str| Field::new(name, DataType::Float64, true);
    Schema::new(vec![
        text("run"),
        text("precursor"),
        text("residue_pair"),
        text("protein_pair"),
        text("link"),
        text("crosslinker"),
        count("elution_group"),
        Field::new("site_resolved", DataType::Boolean, false),
        text("site_candidates"),
        text("alpha_peptide"),
        text("alpha_peptidoform"),
        count("alpha_site"),
        text("alpha_site_kind"),
        text("beta_peptide"),
        text("beta_peptidoform"),
        count("beta_site"),
        text("beta_site_kind"),
        count("charge"),
        number("mono_mz"),
        text("evidence"),
        Field::new("accepted", DataType::Boolean, false),
        Field::new("claimed_by", DataType::UInt32, true),
        maybe("quantity"),
        maybe("quant_q"),
        maybe("feature_score"),
        number("anchor_rt_s"),
        number("anchor_sd_s"),
        maybe("apex_rt_s"),
        maybe("rt_start_s"),
        maybe("rt_stop_s"),
        maybe("apex_intensity"),
        maybe("apex_to_limit"),
        maybe("apex_to_threshold"),
        maybe("cosine"),
        count("n_isotopes"),
        count("n_isotopes_found"),
        Field::new("scan", DataType::Int32, false),
        maybe("csm_score"),
        count("n_csms"),
        number("residue_pair_q"),
        text("elution_group_key"),
        maybe("protein_pair_q"),
        Field::new("protein_pair_unambiguous", DataType::Boolean, false),
        Field::new("channel", DataType::UInt32, true),
        Field::new("label", DataType::Utf8, true),
        Field::new("channel_status", DataType::Utf8, true),
        maybe("channel_q"),
        maybe("quantity_se"),
        maybe("log2_ratio"),
        maybe("log2_ratio_se"),
        maybe("rt_shift_s"),
        Field::new("rt_shift_level", DataType::Utf8, true),
    ])
}

fn batch(schema: &Arc<Schema>, rows: &[XlFeatureRow]) -> Result<RecordBatch, String> {
    let text = |f: &dyn Fn(&XlFeatureRow) -> &str| -> ArrayRef {
        Arc::new(StringArray::from_iter_values(rows.iter().map(f)))
    };
    let count = |f: &dyn Fn(&XlFeatureRow) -> u32| -> ArrayRef {
        Arc::new(UInt32Array::from_iter_values(rows.iter().map(f)))
    };
    let number = |f: &dyn Fn(&XlFeatureRow) -> f64| -> ArrayRef {
        Arc::new(Float64Array::from_iter_values(rows.iter().map(f)))
    };
    let maybe = |f: &dyn Fn(&XlFeatureRow) -> Option<f64>| -> ArrayRef {
        Arc::new(rows.iter().map(f).collect::<Float64Array>())
    };
    let maybe_text = |f: &dyn Fn(&XlFeatureRow) -> Option<&str>| -> ArrayRef {
        Arc::new(rows.iter().map(f).collect::<StringArray>())
    };
    let cols: Vec<ArrayRef> = vec![
        text(&|r| &r.run),
        text(&|r| &r.precursor),
        text(&|r| &r.residue_pair),
        text(&|r| &r.protein_pair),
        text(&|r| &r.link),
        text(&|r| &r.crosslinker),
        count(&|r| r.elution_group),
        Arc::new(BooleanArray::from_iter(
            rows.iter().map(|r| Some(r.site_resolved)),
        )),
        text(&|r| &r.site_candidates),
        text(&|r| &r.alpha_peptide),
        text(&|r| &r.alpha_peptidoform),
        count(&|r| r.alpha_site),
        text(&|r| &r.alpha_site_kind),
        text(&|r| &r.beta_peptide),
        text(&|r| &r.beta_peptidoform),
        count(&|r| r.beta_site),
        text(&|r| &r.beta_site_kind),
        count(&|r| r.charge),
        number(&|r| r.mono_mz),
        text(&|r| &r.evidence),
        Arc::new(BooleanArray::from_iter(
            rows.iter().map(|r| Some(r.accepted)),
        )),
        Arc::new(rows.iter().map(|r| r.claimed_by).collect::<UInt32Array>()),
        maybe(&|r| r.quantity),
        maybe(&|r| r.quant_q),
        maybe(&|r| r.feature_score),
        number(&|r| r.anchor_rt_s),
        number(&|r| r.anchor_sd_s),
        maybe(&|r| r.apex_rt_s),
        maybe(&|r| r.rt_start_s),
        maybe(&|r| r.rt_stop_s),
        maybe(&|r| r.apex_intensity),
        maybe(&|r| r.apex_to_limit),
        maybe(&|r| r.apex_to_threshold),
        maybe(&|r| r.cosine),
        count(&|r| r.n_isotopes),
        count(&|r| r.n_isotopes_found),
        Arc::new(Int32Array::from_iter_values(rows.iter().map(|r| r.scan))),
        maybe(&|r| r.csm_score),
        count(&|r| r.n_csms),
        number(&|r| r.residue_pair_q),
        text(&|r| &r.elution_group_key),
        maybe(&|r| r.protein_pair_q),
        Arc::new(BooleanArray::from_iter(
            rows.iter().map(|r| Some(r.protein_pair_unambiguous)),
        )),
        Arc::new(rows.iter().map(|r| r.channel).collect::<UInt32Array>()),
        maybe_text(&|r| r.label.as_deref()),
        maybe_text(&|r| r.channel_status.as_deref()),
        maybe(&|r| r.channel_q),
        maybe(&|r| r.quantity_se),
        maybe(&|r| r.log2_ratio),
        maybe(&|r| r.log2_ratio_se),
        maybe(&|r| r.rt_shift_s),
        maybe_text(&|r| r.rt_shift_level.as_deref()),
    ];
    RecordBatch::try_new(schema.clone(), cols).map_err(|e| e.to_string())
}

/// Writes the feature table with `extra` key-value pairs in its Parquet metadata.
pub fn write_xl_features(
    path: &Path,
    rows: &[XlFeatureRow],
    extra: &[(&str, String)],
) -> Result<(), String> {
    let schema = Arc::new(schema());
    let batches = rows.chunks(BATCH_ROWS).map(|c| batch(&schema, c));
    write_table(path, &TABLE, TABLE.version, schema.clone(), batches, extra)
}

pub fn read_xl_features(path: &Path) -> Result<ReadTable, String> {
    read_table(path, &TABLE)
}

#[cfg(test)]
mod tests {
    use arrow::array::Array;

    use super::*;
    use crate::versioned::column;

    #[test]
    fn channel_columns_round_trip_set_and_null_with_the_metadata() {
        let t = tempfile::tempdir().unwrap();
        let p = t.path().join("c.xl.features.parquet");
        let labelled = XlFeatureRow {
            run: "run1".into(),
            precursor: "BS3|AAK@3|CCK@3/4".into(),
            evidence: "identified".into(),
            quantity: Some(1.5e7),
            channel: Some(2),
            label: Some("BS3-d4".into()),
            channel_status: Some("identified".into()),
            channel_q: Some(0.002),
            quantity_se: Some(4.0e5),
            log2_ratio: Some(-1.25),
            log2_ratio_se: Some(0.04),
            rt_shift_s: Some(-14.5),
            rt_shift_level: Some("pooled".into()),
            ..XlFeatureRow::default()
        };
        let label_free = XlFeatureRow {
            run: "run2".into(),
            ..XlFeatureRow::default()
        };
        let extra = [(
            "andes.xl_features.channels",
            "1: BS3\n2: BS3-d4".to_string(),
        )];
        write_xl_features(&p, &[labelled, label_free], &extra).unwrap();
        let back = read_xl_features(&p).unwrap();
        assert_eq!(back.meta.get(TABLE.key).map(String::as_str), Some("1.3"));
        assert_eq!(
            back.meta
                .get("andes.xl_features.channels")
                .map(String::as_str),
            Some("1: BS3\n2: BS3-d4")
        );
        let b = &back.batches[0];
        let channel = column::<UInt32Array>(b, "channel", &p).unwrap();
        let label = column::<StringArray>(b, "label", &p).unwrap();
        let status = column::<StringArray>(b, "channel_status", &p).unwrap();
        assert_eq!(channel.value(0), 2);
        assert_eq!(label.value(0), "BS3-d4");
        assert_eq!(status.value(0), "identified");
        assert!(channel.is_null(1) && label.is_null(1) && status.is_null(1));
        let level = column::<StringArray>(b, "rt_shift_level", &p).unwrap();
        assert_eq!(level.value(0), "pooled");
        assert!(level.is_null(1));
        for (name, value) in [
            ("channel_q", 0.002),
            ("quantity_se", 4.0e5),
            ("log2_ratio", -1.25),
            ("log2_ratio_se", 0.04),
            ("rt_shift_s", -14.5),
        ] {
            let c = column::<Float64Array>(b, name, &p).unwrap();
            assert_eq!(c.value(0), value, "{name}");
            assert!(c.is_null(1), "{name}");
        }
    }

    #[test]
    fn rows_round_trip_with_nulls_and_the_schema_version() {
        let t = tempfile::tempdir().unwrap();
        let p = t.path().join("c.xl.features.parquet");
        let found = XlFeatureRow {
            run: "run1".into(),
            precursor: "BS3|AAK@3|CCK@3/4".into(),
            residue_pair: "P1:10 -- P1:40".into(),
            evidence: "identified".into(),
            accepted: true,
            quantity: Some(1.5e7),
            quant_q: Some(0.0),
            charge: 4,
            n_isotopes: 7,
            elution_group: 2,
            site_resolved: true,
            site_candidates: "P1:10 -- P1:40".into(),
            elution_group_key: "BS3|AAK@3|CCK@3#2".into(),
            protein_pair_q: Some(0.003),
            protein_pair_unambiguous: true,
            ..XlFeatureRow::default()
        };
        let missing = XlFeatureRow {
            run: "run2".into(),
            evidence: "transferred".into(),
            ..found.clone()
        };
        let missing = XlFeatureRow {
            accepted: false,
            claimed_by: Some(1),
            quantity: None,
            quant_q: None,
            site_resolved: false,
            site_candidates: "P1:10 -- P1:40 | P1:12 -- P1:40".into(),
            protein_pair_q: None,
            protein_pair_unambiguous: false,
            ..missing
        };
        write_xl_features(&p, &[found, missing], &[]).unwrap();
        let back = read_xl_features(&p).unwrap();
        assert_eq!(back.meta.get(TABLE.key).map(String::as_str), Some("1.3"));
        let b = &back.batches[0];
        assert_eq!(b.num_rows(), 2);
        let evidence = column::<StringArray>(b, "evidence", &p).unwrap();
        let quantity = column::<Float64Array>(b, "quantity", &p).unwrap();
        let accepted = column::<BooleanArray>(b, "accepted", &p).unwrap();
        assert_eq!(
            (evidence.value(0), evidence.value(1)),
            ("identified", "transferred")
        );
        assert_eq!(quantity.value(0), 1.5e7);
        assert!(quantity.is_null(1));
        assert!(accepted.value(0) && !accepted.value(1));
        let group = column::<UInt32Array>(b, "elution_group", &p).unwrap();
        let resolved = column::<BooleanArray>(b, "site_resolved", &p).unwrap();
        let candidates = column::<StringArray>(b, "site_candidates", &p).unwrap();
        assert_eq!((group.value(0), group.value(1)), (2, 2));
        let claimed = column::<UInt32Array>(b, "claimed_by", &p).unwrap();
        assert!(claimed.is_null(0));
        assert_eq!(claimed.value(1), 1);
        assert!(resolved.value(0) && !resolved.value(1));
        assert_eq!(candidates.value(1), "P1:10 -- P1:40 | P1:12 -- P1:40");
        let key = column::<StringArray>(b, "elution_group_key", &p).unwrap();
        let ppi_q = column::<Float64Array>(b, "protein_pair_q", &p).unwrap();
        let unambiguous = column::<BooleanArray>(b, "protein_pair_unambiguous", &p).unwrap();
        assert_eq!(key.value(1), "BS3|AAK@3|CCK@3#2");
        assert_eq!(ppi_q.value(0), 0.003);
        assert!(ppi_q.is_null(1));
        assert!(unambiguous.value(0) && !unambiguous.value(1));
    }
}
