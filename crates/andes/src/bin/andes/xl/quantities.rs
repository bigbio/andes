//! Label-free MS1 quantification of cross-linked peptide pairs (`--xl --lfq`): the ions of
//! the accepted cross-link spectrum matches, their features in the runs that identified
//! them, the elution groups those features form across the runs, the transfer of each group
//! into the runs that lack it (`--mbr`) and the tables.
//!
//! When the declared linkers are the forms of one isotope-labelled reagent (`BS3; BS3-d4`),
//! they are the channels of one cross-link (`family`): the library keys each pair by the
//! reagent, each ion holds its values in every channel, each match is measured with the
//! values of its own channel, and each run learns the retention-time shift of every channel
//! from the first (`labelled`).

mod accept;
mod align;
mod claims;
mod competition;
mod family;
mod groups;
mod labelled;
mod library;
mod measure;
mod samples;
mod tables;
mod voltages;

use std::collections::BTreeMap;
use std::path::Path;

use model::spectrum::Spectrum;
use model::stats::{median_mut, Even};
use model::Tolerance;
use output::statistics::thousands;
use quant::label::ChannelStatus;
use quant::lfq::{FeatureQuant, LfqParams};
use quant::tdc::{picked_competitions_by, Competition, Pair};
use search::crosslinks::XlSpectrumResult;
use search::PreparedSearch;

use crate::cli::Cli;
use crate::quant::run::RunMs1;
use crate::xl::fdr::{Levels, XlRun};

/// Share of the isotope envelope the traced isotopes hold.
const ISOTOPE_COVERAGE: f64 = 0.95;
/// Fewest and most isotopes traced for one ion.
const MIN_ISOTOPES: usize = 4;
const MAX_ISOTOPES: usize = 14;
/// Isotopes computed before the envelope is cut to its coverage.
const ENVELOPE_ISOTOPES: usize = 28;
/// The m/z tolerance of the extraction without `--lfq-tol`, in ppm.
const DEFAULT_TOL_PPM: f64 = 10.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Evidence {
    Identified,
    Transferred,
}

impl Evidence {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Evidence::Identified => "identified",
            Evidence::Transferred => "transferred",
        }
    }
}

/// Where the feature of an ion is looked for in a run.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Spot {
    pub(crate) ion: usize,
    pub(crate) run: usize,
    pub(crate) evidence: Evidence,
    /// The FAIMS voltage the match, or the donor of a transfer, was acquired at.
    pub(crate) voltage: Option<f32>,
    /// The retention time of the match, or the predicted one of a transfer, in seconds.
    pub(crate) rt: f64,
    /// The standard deviation of the prior on the apex around `rt`, in seconds.
    pub(crate) sd_s: f64,
    /// The retention-time half-window that is extracted around `rt`, in seconds.
    pub(crate) window_s: f64,
}

/// One ion of an elution group in one run: where it was looked for and what was found there.
#[derive(Debug, Clone)]
pub(crate) struct Row {
    pub(crate) group: usize,
    pub(crate) spot: Spot,
    /// The scan and score of the best match behind an identification, and the number of
    /// matches of the ion in the run that lie in the group.
    pub(crate) scan: i32,
    pub(crate) csm_score: f64,
    pub(crate) n_csms: u32,
    pub(crate) feature: Option<FeatureQuant>,
    /// The retention-time shift of the channel `feature` was measured in, at its apex
    /// (`labelled::RunTime::shift`), in seconds: `feature` less this lies on the time of the
    /// first channel of a labelled reagent family, where its elution group was formed. 0
    /// without a family, in the first channel, and for a transfer, which is measured in the
    /// first channel.
    pub(crate) shift_s: f64,
    /// The channel of the labelled reagent family `feature` was measured in, at its m/z: 0
    /// without a family and for a transfer.
    pub(crate) channel: usize,
    pub(crate) decoy: Option<FeatureQuant>,
    pub(crate) score: Option<f32>,
    pub(crate) q: Option<f64>,
    /// The elution group that has the peak of this row's feature, when another row of the
    /// ion in the run has the better claim on it (`claims`).
    pub(crate) lost_to: Option<usize>,
    /// The height of the feature over the detection limit of its apex scan.
    pub(crate) apex_to_limit: Option<f64>,
    /// The fitted height of the feature over the run's detection threshold at its apex.
    pub(crate) apex_to_threshold: Option<f64>,
}

pub(crate) struct Settings {
    /// The extraction settings that do not depend on the run: `rt_window_s` and
    /// `max_apex_climb` are set per run from the width of its elution peaks, as is
    /// `gaussian_width_s` unless `--lfq-gaussian-width` gives it.
    pub(crate) params: LfqParams,
    /// `--lfq-rt-window`: the half-window around a match, in seconds.
    pub(crate) rt_window_s: Option<f64>,
    pub(crate) xl_fdr: f64,
    pub(crate) transfer_fdr: f64,
    pub(crate) mbr: bool,
    /// The sample of each run, by run index, from the `source name` of `--sdrf`
    /// (`samples::of_runs`): the runs of one sample share their transfer competition
    /// (`score_rows`). Empty without an SDRF, and then each run competes alone.
    pub(crate) sample_of: Vec<usize>,
    /// The labelled reagent family whose forms are the channels of each cross-link; `None`
    /// for label-free quantification.
    pub(crate) family: Option<family::Family>,
}

impl Settings {
    fn from_cli(cli: &Cli) -> Self {
        Self {
            params: LfqParams {
                tol: cli.lfq_tol.unwrap_or(Tolerance::Ppm(DEFAULT_TOL_PPM)),
                gaussian_width_s: cli.lfq_gaussian_width,
                min_cosine: cli.lfq_min_cosine as f32,
                ..LfqParams::default()
            },
            rt_window_s: cli.lfq_rt_window,
            xl_fdr: cli.xl_fdr,
            transfer_fdr: cli.coarse_transfer_fdr(),
            mbr: cli.mbr,
            sample_of: Vec::new(),
            family: None,
        }
    }

    /// The stratum of `run` in the transfer competition: its sample, or the run itself
    /// without an SDRF.
    fn stratum(&self, run: usize) -> usize {
        self.sample_of.get(run).copied().unwrap_or(run)
    }

    /// Whether the isotope pattern of a feature fits.
    pub(crate) fn fits(&self, f: &FeatureQuant) -> bool {
        f.cosine.is_finite() && f.cosine >= self.params.min_cosine
    }
}

/// Whether a row's feature would be a quantity if it were the only one at its peak: an
/// identification with a feature whose isotope pattern fits, or a transfer at or below the
/// transfer q-value threshold.
pub(crate) fn passes(row: &Row, settings: &Settings) -> bool {
    if row.feature.is_none() {
        return false;
    }
    match row.spot.evidence {
        Evidence::Identified => row.score.is_some(),
        Evidence::Transferred => row.q.is_some_and(|q| q <= settings.transfer_fdr),
    }
}

/// Whether a row's value is reported as a quantity: it passes, and its peak is not that of
/// another elution group with the better claim.
pub(crate) fn accepted(row: &Row, settings: &Settings) -> bool {
    row.lost_to.is_none() && passes(row, settings)
}

/// The score of a feature in the competition with its decoy; `None` when its isotope pattern
/// does not fit. Three things that a feature of the ion has and a chance feature lacks are
/// multiplied: the fit of the isotope areas to the envelope (the cube of their cosine), the
/// agreement of the apex with where it was looked for (the Gaussian prior of the spot at the
/// apex), and signal (the square root of the apex height relative to the largest of `rows`).
fn feature_score(f: &FeatureQuant, spot: &Spot, max_apex: f32, settings: &Settings) -> Option<f32> {
    if !settings.fits(f) {
        return None;
    }
    let cos = f64::from(f.cosine.clamp(0.0, 1.0));
    let z = f.rt_delta_s / spot.sd_s.max(f64::MIN_POSITIVE);
    let height = if max_apex > 0.0 {
        f64::from((f.apex_intensity / max_apex).clamp(0.0, 1.0)).sqrt()
    } else {
        0.0
    };
    let score = (cos * cos * cos * (-0.5 * z * z).exp() * height) as f32;
    score.is_finite().then_some(score)
}

/// The feature score of every row and the q-values of a target-decoy competition between each
/// row's feature and the feature of its decoy, held within each sample (`Settings::stratum`):
/// the q-value of a value says what share of its sample's values at or below it may be false,
/// whatever the runs of other samples hold. Runs of one sample hold the same cross-links, so a
/// weak run is judged with its replicates; without an SDRF each run is a sample of its own.
/// The score's reference height is the largest of all `rows`. Returns the summary of each
/// sample's competition, from the same ranked winners as the q-values.
fn score_rows(rows: &mut [Row], settings: &Settings) -> BTreeMap<usize, Competition> {
    let max_apex = rows
        .iter()
        .flat_map(|r| [r.feature.as_ref(), r.decoy.as_ref()])
        .flatten()
        .map(|f| f.apex_intensity)
        .fold(0.0f32, f32::max);
    let pairs: Vec<Pair> = rows
        .iter()
        .map(|r| {
            let score = |f: &Option<FeatureQuant>| {
                f.as_ref()
                    .and_then(|f| feature_score(f, &r.spot, max_apex, settings))
            };
            Pair {
                target: score(&r.feature),
                decoy: score(&r.decoy),
            }
        })
        .collect();
    let strata: Vec<usize> = rows.iter().map(|r| settings.stratum(r.spot.run)).collect();
    let (q, competitions) = picked_competitions_by(&pairs, &strata);
    for ((row, pair), q) in rows.iter_mut().zip(&pairs).zip(q) {
        row.score = pair.target;
        row.q = q;
    }
    competitions
}

/// The alignment that gives the common time scale: on the linear peptides, or, when they do
/// not align every run, on them and the cross-link features by the sites and charge their
/// matches name, where that aligns more runs.
fn common_time_scale(
    lib: &library::Library,
    peaks: &[groups::Peak],
    linear: &[std::collections::BTreeMap<align::LinearKey, f64>],
    n_runs: usize,
) -> align::Aligned {
    let on_linear = align::fit(&[], linear, n_runs);
    if on_linear.counts.aligned_runs == n_runs {
        return on_linear;
    }
    let with_cross_links = align::fit(&align::identity_apexes(peaks, lib), linear, n_runs);
    if with_cross_links.counts.aligned_runs > on_linear.counts.aligned_runs {
        log::info!(
            target: "xl-mbr",
            "the linear peptides without a variable modification align {} of {n_runs} runs \
             ({} shared); with the cross-link features as anchors too, {} runs are aligned",
            on_linear.counts.aligned_runs,
            on_linear.counts.linear_anchors,
            with_cross_links.counts.aligned_runs
        );
        return with_cross_links;
    }
    on_linear
}

/// The shift of match `m` with its feature's apex at `apex_rt` (`labelled::RunTime::shift`),
/// in seconds: 0 without a labelled reagent family and in the first channel.
fn shift_at(matched: &measure::Matched, m: &library::Match, apex_rt: f64) -> f64 {
    labelled::RunTime::of(matched, m.run)
        .shift(m.ion, m.channel, apex_rt)
        .shift_s
}

/// The features of the matches whose isotope pattern fits, each apex on the time of the first
/// channel of its run less the shift of the match at that apex (`labelled::RunTime::shift`: the
/// ion's own where the apex lies on the elution peak it was profiled at, else the run's or the
/// pooled one), kept with the peak (`Peak::shift`) so the fit of its row uses the same shift;
/// their place on the common time scale is set once the runs are aligned.
fn peaks_of(
    lib: &library::Library,
    matched: &measure::Matched,
    settings: &Settings,
) -> Vec<groups::Peak> {
    lib.matches
        .iter()
        .zip(&matched.features)
        .enumerate()
        .filter_map(|(i, (m, (feature, _)))| {
            let f = feature.as_ref().filter(|f| settings.fits(f))?;
            let shift = labelled::RunTime::of(matched, m.run).shift(m.ion, m.channel, f.apex_rt);
            Some(groups::Peak {
                matched: i,
                ion: m.ion,
                run: m.run,
                rt: f.apex_rt - shift.shift_s,
                shift,
                time: None,
                component: None,
                area: f.area,
            })
        })
        .collect()
}

/// The rows of the identifications: of every elution group, one per ion and run with a
/// feature, with the best of the matches behind it.
fn identified_rows(
    lib: &library::Library,
    matched: &measure::Matched,
    peaks: &[groups::Peak],
    groups: &[groups::Group],
) -> Vec<Row> {
    let mut rows = Vec::new();
    for (g, group) in groups.iter().enumerate() {
        let mut behind: BTreeMap<(usize, usize), (usize, u32)> = BTreeMap::new();
        for &i in &group.peaks {
            let p = &peaks[i];
            let score = |k: usize| lib.matches[k].score;
            behind
                .entry((p.ion, p.run))
                .and_modify(|kept| {
                    kept.1 += 1;
                    if score(p.matched) > score(kept.0) {
                        kept.0 = p.matched;
                    }
                })
                .or_insert((p.matched, 1));
        }
        for &i in &group.members {
            let p = &peaks[i];
            let (feature, decoy) = matched.features[p.matched].clone();
            let shift_s = feature.as_ref().map_or(0.0, |f| {
                shift_at(matched, &lib.matches[p.matched], f.apex_rt)
            });
            let (best, n_csms) = behind
                .get(&(p.ion, p.run))
                .copied()
                .unwrap_or((p.matched, 1));
            rows.push(Row {
                group: g,
                spot: matched.spots[p.matched].clone(),
                scan: lib.matches[best].scan,
                csm_score: lib.matches[best].score,
                n_csms,
                feature,
                shift_s,
                channel: lib.matches[p.matched].channel,
                decoy,
                score: None,
                q: None,
                lost_to: None,
                apex_to_limit: matched.apex_to_limit[p.matched],
                apex_to_threshold: matched.apex_to_threshold[p.matched],
            });
        }
    }
    rows
}

/// The line that says match-between-runs is off, for a search of several runs without `--mbr`;
/// `None` for one run, and for a labelled reagent family, which `--mbr` does not support
/// (`family::Family::of`).
fn mbr_off_hint(settings: &Settings, several: bool) -> Option<&'static str> {
    (several && !settings.mbr && settings.family.is_none()).then_some(
        "match-between-runs is off; pass --mbr to measure each cross-link in the runs that did \
         not identify it",
    )
}

/// What the cross-link search hands to quantification.
pub(crate) struct Search<'a> {
    pub(crate) spectra: &'a [Spectrum],
    pub(crate) results: &'a [XlSpectrumResult],
    /// The search's own score of each result row, the pair score, never a rescoring model's:
    /// it picks the best match of a peptide pair and breaks ties between site groups, which
    /// must not depend on the scale a model puts a link class on (`--rescore` scores classes
    /// with separate models and leaves homotypic links on the pair score).
    pub(crate) search_score: &'a [Option<f64>],
    pub(crate) levels: &'a Levels,
    pub(crate) linkers: &'a [XlRun],
    pub(crate) prepared: &'a PreparedSearch<'a>,
}

fn log_settings(settings: &Settings, cohort: bool) {
    log::info!(
        target: "xl-quant",
        "cross-linked peptide pairs from MS1 (matches and residue pairs at q <= {}{}, tol {}, rt \
         window {}, {MIN_ISOTOPES}-{MAX_ISOTOPES} isotopes, min cosine {}, transfer FDR {})",
        settings.xl_fdr,
        if cohort { " of --xl-cohort-fdr" } else { "" },
        match settings.params.tol {
            Tolerance::Ppm(v) => format!("{v} ppm"),
            Tolerance::Da(v) => format!("{v} Da"),
        },
        match settings.rt_window_s {
            Some(v) => format!("±{v} s"),
            None => "from the elution peak width of each run".to_string(),
        },
        settings.params.min_cosine,
        settings.transfer_fdr
    );
}

/// Logs what the joint fits of the rows (`fits`) give as the `values` of their channels (by
/// row).
fn log_channel_values(fits: &[labelled::RowFit], values: &[Vec<labelled::ChannelValue>]) {
    let n = |keep: &dyn Fn(&labelled::ChannelValue) -> bool| {
        values.iter().flatten().filter(|v| keep(v)).count()
    };
    let count = |keep: &dyn Fn(&labelled::ChannelValue) -> bool| thousands(n(keep));
    let withheld = n(&|v| v.ratio_withheld);
    let withheld = if withheld > 0 {
        format!(
            " ({} more written without a ratio, as no RT shift of their channel was learnt)",
            thousands(withheld)
        )
    } else {
        String::new()
    };
    log::info!(
        target: "xl-quant",
        "{} labelled precursor values fitted jointly; channel values: {} identified, {} \
         quantified ({} not quantifiable), {} ratios to channel 1{withheld}; {} channels \
         without an identification written without a value",
        thousands(fits.iter().filter(|f| f.fit.is_some()).count()),
        count(&|v| v.status.is_some()),
        count(&|v| v.status == Some(ChannelStatus::Identified)
            && v.quantity.is_some_and(|q| q > 0.0)),
        count(&|v| v.status == Some(ChannelStatus::NotQuantifiable)),
        count(&|v| v.log2_ratio.is_some()),
        count(&|v| v.status.is_none())
    );
}

/// The linear peptide anchors of every run (see `align::linear_peptides`), with one line on
/// what their search found and took.
fn linear_anchors(search: &Search<'_>, runs: &[RunMs1<'_>]) -> Vec<Vec<align::LinearAnchor>> {
    let t = std::time::Instant::now();
    let mut searched = 0;
    let anchors: Vec<Vec<align::LinearAnchor>> = runs
        .iter()
        .map(|run| {
            let (found, n) = align::linear_peptides(search, run);
            searched += n;
            found
        })
        .collect();
    let per_run: Vec<usize> = anchors.iter().map(Vec::len).collect();
    log::info!(
        target: "xl-quant",
        "linear peptide anchors for the alignment: {} spectra of {} runs searched, {} to {} \
         anchors per run [{:.2} s]",
        thousands(searched),
        runs.len(),
        thousands(per_run.iter().copied().min().unwrap_or(0)),
        thousands(per_run.iter().copied().max().unwrap_or(0)),
        t.elapsed().as_secs_f64()
    );
    anchors
}

pub(crate) fn run(
    report_base: &Path,
    search: &Search<'_>,
    runs: &[RunMs1<'_>],
    cli: &Cli,
) -> Result<(), String> {
    let run_names: Vec<&str> = runs.iter().map(|r| r.stem).collect();
    let mut settings = Settings::from_cli(cli);
    settings.family = family::Family::of(search.linkers, cli)?;
    let samples = samples::of_runs(cli.sdrf.as_deref(), &run_names)?;
    settings.sample_of = samples.of_run;
    let cohort = match &cli.xl_cohort_fdr {
        Some(base) => Some(accept::CohortFdr::read(base)?),
        None => None,
    };
    log_settings(&settings, cohort.is_some());
    let lib = library::build(search, cohort.as_ref(), runs, &settings);
    if lib.matches.is_empty() {
        log::warn!(
            target: "xl-quant",
            "nothing to quantify: no target cross-link spectrum match with a retention time \
             has a q-value and a residue-pair q-value at or below {}, so the quantity tables \
             hold no rows. --xl-fdr sets the threshold",
            settings.xl_fdr
        );
        tables::write(&tables::Tables {
            report_base,
            lib: &lib,
            groups: &[],
            rows: &[],
            runs: &run_names,
            settings: &settings,
            labelled: None,
        })?;
        return Ok(());
    }
    let several = runs.len() > 1;
    let anchors = if several {
        linear_anchors(search, runs)
    } else {
        Vec::new()
    };
    let matched = measure::matched(&lib, &anchors, runs, &settings)?;
    drop(anchors);
    let mut peaks = peaks_of(&lib, &matched, &settings);
    let on_linear = several.then(|| common_time_scale(&lib, &peaks, &matched.linear, runs.len()));
    if let Some(aligned) = &on_linear {
        for p in &mut peaks {
            p.time = aligned.time(p.run, p.rt);
            p.component = p.time.and(aligned.component(p.run));
        }
    }
    let mut widths: Vec<f64> = matched.scales.iter().flatten().map(|s| s.sd_s).collect();
    let peak_sd_s = median_mut(&mut widths, Even::Upper).unwrap_or(0.0);
    let align_sd_s = on_linear
        .as_ref()
        .map_or(0.0, align::Aligned::residual_sd_s);
    let gap_s = groups::gap_s(peak_sd_s, align_sd_s);
    let groups = groups::cluster(&peaks, &lib, gap_s);
    let mut rows = identified_rows(&lib, &matched, &peaks, &groups);
    score_rows(&mut rows, &settings);
    log::info!(
        target: "xl-quant",
        "{} matches of {} peptide pairs ({} ions) form {} elution groups ({} with resolved \
         link sites); features closer than {gap_s:.0} s on the aligned time scale are one group \
         (elution peak sd {peak_sd_s:.1} s, alignment sd {align_sd_s:.1} s)",
        thousands(lib.matches.len()),
        thousands(lib.pairs.len()),
        thousands(lib.ions.len()),
        thousands(groups.len()),
        thousands(groups.iter().filter(|g| g.resolved).count())
    );
    if settings.mbr && several {
        let aligned = align::fit(
            &align::group_apexes(&groups, &peaks),
            &matched.linear,
            runs.len(),
        );
        let targets = align::transfers(&groups, &peaks, &aligned, runs.len());
        let mut transferred =
            measure::transferred(&lib, &targets, &matched.scales, runs, &settings)?;
        let competitions = score_rows(&mut transferred, &settings);
        let strata = competition::strata(
            &transferred,
            &competitions,
            &settings,
            &run_names,
            &samples.names,
        );
        let measured = transferred.iter().filter(|r| r.feature.is_some()).count();
        let passed = transferred.iter().filter(|r| passes(r, &settings)).count();
        rows.append(&mut transferred);
        let lost = claims::resolve(&mut rows, &settings);
        log::info!(
            target: "xl-mbr",
            "{} of {} runs aligned on {} linear peptides and {} elution groups in two or more \
             runs; {} transfers attempted, {} measured, {} at q <= {}; {} values are the peak \
             of another elution group and are not counted",
            aligned.counts.aligned_runs,
            runs.len(),
            thousands(aligned.counts.linear_anchors),
            thousands(aligned.counts.xl_anchors),
            thousands(targets.len()),
            thousands(measured),
            thousands(passed),
            settings.transfer_fdr,
            thousands(lost)
        );
        competition::report(&strata, &settings, cli.sdrf.is_some());
        if aligned.counts.line_runs > 0 {
            log::info!(
                target: "xl-mbr",
                "{} of the aligned runs have fewer than {} anchors and are placed by a straight \
                 line through theirs",
                aligned.counts.line_runs,
                align::MIN_ANCHORS
            );
        }
        if aligned.counts.aligned_runs < runs.len() {
            log::warn!(
                target: "xl-mbr",
                "{} of {} runs could not be put on the time scale of the others (they share \
                 too few linear peptides and cross-links with them; a run needs {} anchors, or \
                 {} for a straight line); nothing is transferred into or out of these runs. \
                 Runs of different samples cannot be matched",
                runs.len() - aligned.counts.aligned_runs,
                runs.len(),
                align::MIN_ANCHORS,
                align::MIN_LINE_ANCHORS
            );
        }
    } else {
        let lost = claims::resolve(&mut rows, &settings);
        if lost > 0 {
            log::info!(
                target: "xl-quant",
                "{} identified values are the peak of another elution group and are not counted",
                thousands(lost)
            );
        }
        if settings.mbr {
            log::info!(target: "xl-mbr", "--mbr needs two or more runs; nothing to transfer");
        } else if let Some(hint) = mbr_off_hint(&settings, several) {
            log::info!(target: "xl-mbr", "{hint}");
        }
    }
    let fits = settings
        .family
        .as_ref()
        .map(|_| {
            let input = labelled::RowInputs {
                lib: &lib,
                matched: &matched,
                peaks: &peaks,
                groups: &groups,
                rows: &rows,
            };
            labelled::fit_rows(&input, runs, &settings)
        })
        .transpose()?;
    let written = tables::write(&tables::Tables {
        report_base,
        lib: &lib,
        groups: &groups,
        rows: &rows,
        runs: &run_names,
        settings: &settings,
        labelled: fits.as_deref().map(|f| (f, &matched)),
    })?;
    let values: Option<Vec<Vec<labelled::ChannelValue>>> = fits.as_ref().map(|fits| {
        rows.iter()
            .zip(fits)
            .map(|(row, fit)| labelled::channel_values(row, fit, &settings))
            .collect()
    });
    if let (Some(fits), Some(values)) = (&fits, &values) {
        log_channel_values(fits, values);
    }
    let n = |evidence: Evidence| match &values {
        Some(values) => rows
            .iter()
            .zip(values)
            .filter(|(r, _)| r.spot.evidence == evidence)
            .map(|(_, v)| v.iter().filter(|v| v.accepted).count())
            .sum(),
        None => rows
            .iter()
            .filter(|r| r.spot.evidence == evidence && accepted(r, &settings))
            .count(),
    };
    log::info!(
        target: "xl-quant",
        "{} residue pairs with a site-resolved elution group; {} values accepted ({} \
         identified, {} transferred) across {} runs; wrote {}",
        thousands(written.residue_pairs),
        thousands(n(Evidence::Identified) + n(Evidence::Transferred)),
        thousands(n(Evidence::Identified)),
        thousands(n(Evidence::Transferred)),
        runs.len(),
        written.features.display()
    );
    Ok(())
}

#[cfg(test)]
#[path = "quantities/tests/quantities.rs"]
mod tests;
