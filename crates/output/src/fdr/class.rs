use std::collections::{HashMap, HashSet};

use model::fdr::{ranked_q, Counts, Eval};
use model::EntryKind;
use rayon::prelude::*;
use search::SearchIndex;

use crate::percolator::PercolatorPsm;

#[derive(Debug, Clone, PartialEq)]
pub struct ClassCount {
    pub class: String,
    pub targets: usize,
    pub decoys: usize,
    pub method: ClassMethod,
    pub pi0: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClassMethod {
    PooledNull,
    ClassTdc,
    Global,
}

impl ClassMethod {
    pub fn name(self) -> &'static str {
        match self {
            ClassMethod::PooledNull => "pooled-null",
            ClassMethod::ClassTdc => "class-TDC",
            ClassMethod::Global => "global q",
        }
    }
}

pub fn class_of(proteins: &str, kinds: &HashMap<&str, EntryKind>) -> String {
    let (mut isoform, mut variant, mut chain) = (false, false, false);
    for acc in proteins.split(';').filter(|a| !a.is_empty()) {
        match kinds.get(acc).copied().unwrap_or(EntryKind::Reference) {
            EntryKind::Reference => return "canonical".to_string(),
            EntryKind::Isoform => isoform = true,
            EntryKind::Variant => variant = true,
            EntryKind::Chain => chain = true,
        }
    }
    let parts: Vec<&str> = [(chain, "chain"), (isoform, "isoform"), (variant, "variant")]
        .into_iter()
        .filter_map(|(on, name)| on.then_some(name))
        .collect();
    if parts.is_empty() {
        "canonical".to_string()
    } else {
        parts.join("+")
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Cutoffs {
    pub fdr: f64,
    pub proteoform_fdr: f64,
    variant_rows: HashSet<String>,
}

impl Cutoffs {
    pub fn uniform(fdr: f64) -> Self {
        Cutoffs {
            fdr,
            proteoform_fdr: fdr,
            variant_rows: HashSet::new(),
        }
    }

    pub fn new(
        targets: &HashMap<String, PercolatorPsm>,
        idx: &SearchIndex,
        fdr: f64,
        proteoform_fdr: f64,
    ) -> Self {
        let kinds: HashMap<&str, EntryKind> = idx
            .db
            .proteins
            .iter()
            .map(|p| (p.accession.as_str(), p.entry_kind()))
            .collect();
        let variant_rows = targets
            .par_iter()
            .filter(|(_, p)| class_of(&p.proteins, &kinds) == "variant")
            .map(|(id, _)| id.clone())
            .collect();
        Cutoffs {
            fdr,
            proteoform_fdr,
            variant_rows,
        }
    }

    pub fn count_passing(
        &self,
        rows: &HashMap<String, PercolatorPsm>,
        pep_cap: Option<f64>,
    ) -> usize {
        rows.iter()
            .filter(|(id, p)| p.q_value <= self.of(id) && pep_cap.is_none_or(|t| p.pep <= t))
            .count()
    }

    pub fn of(&self, id: &str) -> f64 {
        self.or(id, self.fdr)
    }

    pub fn or(&self, id: &str, base: f64) -> f64 {
        if self.variant_rows.contains(id) {
            self.proteoform_fdr
        } else {
            base
        }
    }
}

type ClassRows = (Vec<(f64, usize)>, Vec<f64>);

const MIN_GUARD_DECOYS: usize = 20;

/// PSMs classified in one parallel pass, so the transient class labels cover one pass and not
/// every PSM of the study.
const CLASS_PER_PASS: usize = 1 << 16;

pub fn apply_class_fdr(
    targets: &mut HashMap<String, PercolatorPsm>,
    decoys: &HashMap<String, PercolatorPsm>,
    idx: &SearchIndex,
) -> Vec<ClassCount> {
    let kinds: HashMap<&str, EntryKind> = idx
        .db
        .proteins
        .iter()
        .map(|p| (p.accession.as_str(), p.entry_kind()))
        .collect();
    let rank = |p: &PercolatorPsm| p.score.unwrap_or(-p.q_value);
    let classes = |rows: &HashMap<String, PercolatorPsm>, sink: &mut dyn FnMut(String, f64)| {
        let mut psms = rows.values();
        loop {
            let chunk: Vec<&PercolatorPsm> = psms.by_ref().take(CLASS_PER_PASS).collect();
            if chunk.is_empty() {
                break;
            }
            let found: Vec<(String, f64)> = chunk
                .par_iter()
                .map(|p| (class_of(&p.proteins, &kinds), rank(p)))
                .collect();
            for (class, r) in found {
                sink(class, r);
            }
        }
    };
    let mut by_class: HashMap<String, ClassRows> = HashMap::new();
    let mut i = 0;
    classes(targets, &mut |class, r| {
        by_class.entry(class).or_default().0.push((r, i));
        i += 1;
    });
    classes(decoys, &mut |class, r| {
        by_class.entry(class).or_default().1.push(r);
    });
    let single = by_class.len() < 2;
    let mut pooled: Vec<f64> = decoys.values().map(rank).collect();
    pooled.par_sort_unstable_by(f64::total_cmp);
    let n = pooled.len();
    let p_of = |s: f64| -> f64 {
        let ge = n - pooled.partition_point(|&x| x < s);
        (ge + 1) as f64 / (n + 1) as f64
    };
    let mut raised = vec![f64::NEG_INFINITY; if single { 0 } else { targets.len() }];
    let mut counts = Vec::with_capacity(by_class.len());
    for (class, (ts, ds)) in by_class.iter_mut() {
        let method = if ds.len() < MIN_GUARD_DECOYS || heavier_than_pool(ds, &p_of) {
            ClassMethod::ClassTdc
        } else {
            ClassMethod::PooledNull
        };
        let mut pi0 = 1.0;
        if !single {
            let q: Vec<f64> = match method {
                ClassMethod::PooledNull => {
                    let p: Vec<f64> = ts.iter().map(|t| p_of(t.0)).collect();
                    let (q, est) = storey_q(&p);
                    pi0 = est;
                    q
                }
                ClassMethod::ClassTdc => class_tdc_q(ts, ds),
                ClassMethod::Global => vec![f64::NEG_INFINITY; ts.len()],
            };
            for (t, qv) in ts.iter().zip(q) {
                raised[t.1] = qv;
            }
        }
        counts.push(ClassCount {
            class: class.clone(),
            targets: ts.len(),
            decoys: ds.len(),
            method,
            pi0,
        });
    }
    if !single {
        for (p, qv) in targets.values_mut().zip(raised) {
            p.q_value = p.q_value.max(qv);
        }
    }
    counts.sort_by(|a, b| b.targets.cmp(&a.targets).then(a.class.cmp(&b.class)));
    counts
}

fn heavier_than_pool(ds: &[f64], p_of: &impl Fn(f64) -> f64) -> bool {
    let m = ds.len() as f64;
    let k = ds.iter().filter(|&&s| p_of(s) <= 0.05).count() as f64;
    let expected = 0.05 * m;
    (k - expected) / (m * 0.05 * 0.95).sqrt() > 2.33
}

/// Storey q-values of p-values and the null fraction they use: the p-values above 0.5, plus one,
/// over the number expected there if every row were null. The added one is the finite-sample
/// correction of Storey, Taylor and Siegmund [cite:storey2004_fdr_conservative]: without it a
/// class too small to have a p-value above 0.5 gets a null fraction, and every q-value, of 0.
fn storey_q(p: &[f64]) -> (Vec<f64>, f64) {
    let m = p.len();
    if m == 0 {
        return (Vec::new(), 1.0);
    }
    let above = p.iter().filter(|&&x| x > 0.5).count();
    let pi0 = ((above + 1) as f64 / (0.5 * m as f64)).min(1.0);
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
    let mut q = vec![1.0; m];
    let mut running = 1.0f64;
    for (r, &i) in order.iter().enumerate().rev() {
        running = running.min(pi0 * p[i] * m as f64 / (r + 1) as f64);
        q[i] = running.min(1.0);
    }
    (q, pi0)
}

pub(crate) fn class_tdc_q<T>(ts: &[(f64, T)], ds: &[f64]) -> Vec<f64> {
    let mut rows: Vec<(f64, bool, usize)> = ts
        .iter()
        .enumerate()
        .map(|(i, t)| (t.0, true, i))
        .chain(ds.iter().map(|&s| (s, false, usize::MAX)))
        .collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let q = ranked_q::<Counts>(
        rows.len(),
        |c, rank| c.add(!rows[rank].1),
        |_, _| false,
        Eval::PerRow,
        Counts::ratio_plus_one,
        1.0,
    );
    let mut out = vec![1.0; ts.len()];
    for (r, qv) in rows.iter().zip(q) {
        if r.1 {
            out[r.2] = qv;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use model::protein::{EntryOrigin, Protein, ProteinAnnotation, ProteinDb};
    use std::sync::Arc;

    fn protein(acc: &str, kind: EntryKind) -> Protein {
        let annotation = (kind != EntryKind::Reference).then(|| {
            Arc::new(
                ProteinAnnotation::new(Vec::new(), None).with_origin(Some(EntryOrigin {
                    kind,
                    family: Arc::from("P1"),
                    feature: Arc::from("F"),
                    variant_delta_da: 0.0,
                    knockoff_of: None,
                    source: None,
                    tier: model::PriorTier::Catalogue,
                })),
            )
        });
        Protein {
            accession: acc.into(),
            description: String::new(),
            sequence: b"PEPTIDEK".to_vec(),
            annotation,
        }
    }

    fn index() -> SearchIndex {
        let target = ProteinDb {
            proteins: vec![
                protein("sp|P1|A", EntryKind::Reference),
                protein("sp|P1-2|A", EntryKind::Isoform),
                protein("sp|P1_VAR_1|A", EntryKind::Variant),
            ],
        };
        SearchIndex::from_target_db(&target, "XXX")
    }

    #[test]
    fn count_passing_uses_the_class_cutoff_and_the_pep_cap() {
        let idx = index();
        let mut decoys: HashMap<String, PercolatorPsm> = [
            psm("canon", 1.0, 0.03, "XXX_sp|P1|A"),
            psm("variant", 1.0, 0.03, "XXX_sp|P1_VAR_1|A"),
            psm("variant_low", 1.0, 0.004, "XXX_sp|P1_VAR_1|A"),
            psm("canon_low", 1.0, 0.004, "XXX_sp|P1|A"),
        ]
        .into_iter()
        .collect();
        decoys.get_mut("canon_low").unwrap().pep = 0.5;
        let cutoffs = Cutoffs::new(&decoys, &idx, 0.01, 0.05);
        assert_eq!(cutoffs.count_passing(&decoys, None), 3);
        assert_eq!(cutoffs.count_passing(&decoys, Some(0.1)), 2);
        assert_eq!(Cutoffs::uniform(0.01).count_passing(&decoys, None), 2);
    }

    fn psm(id: &str, score: f64, q: f64, proteins: &str) -> (String, PercolatorPsm) {
        (
            id.to_string(),
            PercolatorPsm {
                pooled_q_value: None,
                psm_id: id.to_string(),
                q_value: q,
                pep: 0.0,
                score: Some(score),
                peptide: "K.PEPTIDEK.A".into(),
                proteins: proteins.into(),
            },
        )
    }

    fn kinds(idx: &SearchIndex) -> HashMap<&str, EntryKind> {
        idx.db
            .proteins
            .iter()
            .map(|p| (p.accession.as_str(), p.entry_kind()))
            .collect()
    }

    #[test]
    fn class_follows_the_most_canonical_protein() {
        let idx = index();
        let k = kinds(&idx);
        assert_eq!(class_of("sp|P1|A;sp|P1-2|A", &k), "canonical");
        assert_eq!(class_of("sp|P1-2|A", &k), "isoform");
        assert_eq!(class_of("sp|P1_VAR_1|A;sp|P1-2|A", &k), "isoform+variant");
        assert_eq!(
            class_of("XXX_sp|P1-2|A", &k),
            "isoform",
            "decoys keep the class"
        );
        assert_eq!(class_of("unknown", &k), "canonical");
    }

    #[test]
    fn variant_class_rows_take_the_variant_cutoff() {
        let idx = index();
        let t: HashMap<_, _> = [
            psm("v", 5.0, 0.03, "sp|P1_VAR_1|A"),
            psm("c", 5.0, 0.03, "sp|P1|A;sp|P1_VAR_1|A"),
            psm("i", 5.0, 0.03, "sp|P1_VAR_1|A;sp|P1-2|A"),
        ]
        .into_iter()
        .collect();
        let c = Cutoffs::new(&t, &idx, 0.01, 0.05);
        assert_eq!(c.of("v"), 0.05);
        assert_eq!(c.of("c"), 0.01, "a canonical row");
        assert_eq!(c.of("i"), 0.01, "an isoform+variant row");
        assert_eq!(c.or("v", 0.02), 0.05);
        assert_eq!(c.or("c", 0.02), 0.02);
        assert_eq!(Cutoffs::uniform(0.01).of("v"), 0.01);
    }

    #[test]
    fn one_class_leaves_q_values_alone() {
        let idx = index();
        let mut t: HashMap<_, _> = (0..20)
            .map(|i| psm(&format!("t{i}"), 10.0 - i as f64, 0.001, "sp|P1|A"))
            .collect();
        let d: HashMap<_, _> = [psm("d0", 9.5, 0.5, "XXX_sp|P1|A")].into_iter().collect();
        let before = t.clone();
        let counts = apply_class_fdr(&mut t, &d, &idx);
        assert_eq!(t, before);
        assert_eq!(counts.len(), 1);
    }

    fn spread(n: usize, lo: f64, hi: f64) -> Vec<f64> {
        (0..n)
            .map(|i| lo + (hi - lo) * i as f64 / n.max(2) as f64)
            .collect()
    }

    #[test]
    fn pooled_null_gives_a_small_class_power() {
        let idx = index();
        let mut t: HashMap<_, _> = spread(2000, 10.0, 20.0)
            .into_iter()
            .enumerate()
            .map(|(i, s)| psm(&format!("c{i}"), s, 0.001, "sp|P1|A"))
            .chain(
                spread(20, 6.0, 7.0)
                    .into_iter()
                    .enumerate()
                    .map(|(i, s)| psm(&format!("i{i}"), s, 0.001, "sp|P1-2|A")),
            )
            .chain(
                spread(80, 0.0, 2.0)
                    .into_iter()
                    .enumerate()
                    .map(|(i, s)| psm(&format!("n{i}"), s, 0.5, "sp|P1-2|A")),
            )
            .collect();
        let d: HashMap<_, _> = spread(1000, 0.0, 5.0)
            .into_iter()
            .enumerate()
            .map(|(i, s)| psm(&format!("dc{i}"), s, 0.5, "XXX_sp|P1|A"))
            .chain(
                spread(1000, 0.0, 2.0)
                    .into_iter()
                    .enumerate()
                    .map(|(i, s)| psm(&format!("di{i}"), s, 0.5, "XXX_sp|P1-2|A")),
            )
            .collect();
        let counts = apply_class_fdr(&mut t, &d, &idx);
        let iso = counts.iter().find(|c| c.class == "isoform").unwrap();
        assert_eq!(iso.method, ClassMethod::PooledNull);
        for k in 0..20 {
            let q = t[&format!("i{k}")].q_value;
            assert!(q <= 0.01, "i{k}: {q}");
        }
        assert!(t["n0"].q_value > 0.01);
    }

    /// Classes of 5 right targets, each above every pooled decoy, and 2 wrong ones, whose p-values
    /// are uniform: the mean false share of the targets accepted at 1 % over many such classes.
    #[test]
    fn storey_q_controls_the_fdr_of_a_tiny_class() {
        const CLASSES: usize = 20_000;
        const ALPHA: f64 = 0.01;
        const RIGHT: usize = 5;
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut uniform = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut false_share = 0.0;
        let mut right_accepted = 0usize;
        for _ in 0..CLASSES {
            let mut p = vec![0.0005; RIGHT];
            p.extend([uniform(), uniform()]);
            let (q, pi0) = storey_q(&p);
            assert!(
                pi0 > 0.0,
                "a null fraction of 0 accepts every target: {p:?}"
            );
            let wrong = q[RIGHT..].iter().filter(|&&q| q <= ALPHA).count();
            let right = q[..RIGHT].iter().filter(|&&q| q <= ALPHA).count();
            false_share += wrong as f64 / (wrong + right).max(1) as f64;
            right_accepted += right;
        }
        let fdr = false_share / CLASSES as f64;
        assert!(fdr <= ALPHA, "realised FDR {fdr}");
        assert_eq!(
            right_accepted,
            RIGHT * CLASSES,
            "the right targets stay accepted"
        );
    }

    #[test]
    fn a_class_whose_decoys_score_higher_uses_its_own_competition() {
        let idx = index();
        let mut t: HashMap<_, _> = spread(2000, 10.0, 20.0)
            .into_iter()
            .enumerate()
            .map(|(i, s)| psm(&format!("c{i}"), s, 0.001, "sp|P1|A"))
            .chain(
                spread(20, 7.0, 8.0)
                    .into_iter()
                    .enumerate()
                    .map(|(i, s)| psm(&format!("i{i}"), s, 0.001, "sp|P1-2|A")),
            )
            .collect();
        let d: HashMap<_, _> = spread(2000, 0.0, 2.0)
            .into_iter()
            .enumerate()
            .map(|(i, s)| psm(&format!("dc{i}"), s, 0.5, "XXX_sp|P1|A"))
            .chain(
                spread(200, 4.0, 6.0)
                    .into_iter()
                    .enumerate()
                    .map(|(i, s)| psm(&format!("di{i}"), s, 0.5, "XXX_sp|P1-2|A")),
            )
            .collect();
        let counts = apply_class_fdr(&mut t, &d, &idx);
        let iso = counts.iter().find(|c| c.class == "isoform").unwrap();
        assert_eq!(iso.method, ClassMethod::ClassTdc);
        let best = (0..20)
            .map(|k| t[&format!("i{k}")].q_value)
            .fold(f64::INFINITY, f64::min);
        assert!((best - 0.05).abs() < 1e-9, "{best}");
    }
}
