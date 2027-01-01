//! Configuring a `PreparedSearch` after it is built: scorers per scan, fragment-error model, RT
//! models, candidate filter, MS1 links, and the counters it reports.

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, RwLock};

use input::Ms1Link;
use model::activation::ActivationMethod;
use model::spectrum::Spectrum;
use scoring_crate::psm::RankScorer;
use smallvec::SmallVec;

use super::dedup::*;
use super::{
    ActivationRoute, CandidateFilter, IpfScoring, PerScanScorers, PreparedSearch, ScorerLoader,
    ScorerSet,
};
use crate::candidates::Candidate;

/// The activations of `spectra` other than the run's, with their number of spectra.
fn other_activations(
    spectra: &[Spectrum],
    run_activation: ActivationMethod,
) -> SmallVec<[(ActivationMethod, u64); 4]> {
    let mut seen: SmallVec<[(ActivationMethod, u64); 4]> = SmallVec::new();
    for a in spectra.iter().filter_map(|s| s.activation_method) {
        if a == run_activation {
            continue;
        }
        match seen.iter_mut().find(|(m, _)| *m == a) {
            Some((_, n)) => *n += 1,
            None => seen.push((a, 1)),
        }
    }
    seen
}

impl<'a> PreparedSearch<'a> {
    /// Installs the per-form RT predictor of the DIA vote cut.
    pub fn set_form_rt_model(&mut self, model: Arc<crate::dia::FormRtModel>) {
        self.form_rt_model = Some(model);
    }

    pub fn form_rt_model(&self) -> Option<&crate::dia::FormRtModel> {
        self.form_rt_model.as_deref()
    }

    /// Sets (or with `None` clears) the run's RT prior; while set, every DIA chunk index
    /// carries calibrated per-form RTs and its vote cut uses the RT term.
    /// Clearing also drops the cached per-form RT predictions.
    pub fn set_dia_rt_prior(&self, prior: Option<crate::dia::DiaRtPrior>) {
        if prior.is_none() {
            self.form_rt_cache.clear();
        }
        *self.dia_rt_prior.write().expect("RT prior lock") = prior.map(Arc::new);
    }

    pub fn with_per_scan_scorers(
        mut self,
        run_activation: ActivationMethod,
        loader: ScorerLoader,
    ) -> Self {
        self.per_scan = Some(PerScanScorers {
            run_activation,
            loader,
            loaded: RwLock::new(Vec::new()),
        });
        self
    }

    pub fn set_fragment_error(&self, m: Option<scoring_crate::psm::FragmentErrorModel>) {
        self.scorer.set_fragment_error(m);
        if let Some(ps) = &self.per_scan {
            for route in ps.loaded.read().unwrap().iter() {
                if let Some(s) = &route.scorer {
                    s.set_fragment_error(m);
                }
            }
        }
    }

    pub fn per_scan_routes(&self) -> Vec<(ActivationMethod, bool, u64)> {
        self.per_scan.as_ref().map_or_else(Vec::new, |ps| {
            ps.loaded
                .read()
                .unwrap()
                .iter()
                .map(|r| {
                    (
                        r.activation,
                        r.scorer.is_some(),
                        r.scans.load(Ordering::Relaxed),
                    )
                })
                .collect()
        })
    }

    /// Adds `spectra` to the scans [`Self::per_scan_routes`] reports. Called once per chunk that
    /// is scored, after its scorers are loaded and not for a chunk that is split first.
    pub(super) fn count_routes(&self, spectra: &[Spectrum]) {
        let Some(ps) = &self.per_scan else {
            return;
        };
        for (a, n) in other_activations(spectra, ps.run_activation) {
            if let Some(r) = ps.loaded.read().unwrap().iter().find(|r| r.activation == a) {
                r.scans.fetch_add(n, Ordering::Relaxed);
            }
        }
    }

    /// The scorers `spectra` are scored with; an activation met for the first time loads its
    /// own.
    pub(crate) fn scorer_set(&self, spectra: &[Spectrum]) -> ScorerSet<'a> {
        let Some(ps) = &self.per_scan else {
            return ScorerSet {
                primary: self.scorer,
                run_activation: None,
                alts: Vec::new(),
            };
        };
        for (a, _) in other_activations(spectra, ps.run_activation) {
            let known = ps.loaded.read().unwrap().iter().any(|r| r.activation == a);
            if !known {
                let mut loaded = ps.loaded.write().unwrap();
                if !loaded.iter().any(|r| r.activation == a) {
                    let scorer = (ps.loader)(a).map(|s| {
                        s.set_fragment_error(self.scorer.fragment_error());
                        Arc::new(s)
                    });
                    loaded.push(ActivationRoute {
                        activation: a,
                        scorer,
                        scans: AtomicU64::new(0),
                    });
                }
            }
        }
        let alts = ps
            .loaded
            .read()
            .unwrap()
            .iter()
            .filter_map(|r| r.scorer.as_ref().map(|s| (r.activation, Arc::clone(s))))
            .collect();
        ScorerSet {
            primary: self.scorer,
            run_activation: Some(ps.run_activation),
            alts,
        }
    }

    pub fn ipf_scoring<'s>(&self, scorer: &'s RankScorer) -> IpfScoring<'s> {
        assert!(
            std::ptr::eq(scorer, self.scorer),
            "ipf_scoring needs the scorer the search was prepared with"
        );
        let set = self.scorer_set(&[]);
        IpfScoring {
            scorers: ScorerSet {
                primary: scorer,
                run_activation: set.run_activation,
                alts: set.alts,
            },
            fragment_tolerance_da: self.fragment_tolerance_da,
            declared: self.params.aa_set.distinct_mods(),
        }
    }

    /// Replaces the budget read before a chunk's fragment index is built (see
    /// [`super::init_index_budget`]); `None` builds every chunk whatever its size.
    pub fn set_index_budget(&mut self, budget: Option<super::IndexBudget>) {
        self.index_budget = budget;
    }

    /// Chunks split so far because their fragment index did not fit the budget; a chunk cut
    /// into several pieces at once counts once.
    pub fn index_splits(&self) -> usize {
        self.index_splits.load(Ordering::Relaxed)
    }

    /// Pieces the chunks counted by [`Self::index_splits`] were cut into.
    pub fn index_split_pieces(&self) -> usize {
        self.index_split_pieces.load(Ordering::Relaxed)
    }

    pub fn chunk_prep_seconds(&self) -> f64 {
        self.chunk_prep_nanos.load(Ordering::Relaxed) as f64 * 1e-9
    }

    pub fn open_search_stats(&self) -> (usize, usize) {
        (
            self.open_rescore_attempts.load(Ordering::Relaxed),
            self.open_rescore_wins.load(Ordering::Relaxed),
        )
    }
    pub fn sync_materialized_candidates(&mut self) {
        let materialized = self.mmap_accum.lock().unwrap().take_all();
        self.candidates = materialized;
    }

    /// Number of candidates materialised so far; the global index the next new one gets.
    pub fn materialized_len(&self) -> usize {
        self.mmap_accum
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .len()
    }

    /// Forgets the candidates materialised after the first `len`, and returns their memory.
    /// Only for a calibration search whose queues are dropped: a PSM that still holds one of
    /// these global indices would read another candidate.
    pub fn truncate_materialized(&self, len: usize) {
        self.mmap_accum
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .truncate(len);
    }

    pub fn with_candidate_filter(mut self, keep: CandidateFilter) -> Self {
        self.target_bare_seqs =
            build_target_bare_seqs_where(&self.mmap_index, self.idx, self.params, &keep);
        self.candidate_filter = Some(keep);
        self
    }

    pub(super) fn keeps(&self, cand: &Candidate) -> bool {
        self.candidate_filter.as_ref().is_none_or(|keep| keep(cand))
    }

    pub fn with_ms1_link(mut self, ms1_link: Option<Ms1Link>) -> Self {
        self.ms1_link = ms1_link;
        self
    }
}
