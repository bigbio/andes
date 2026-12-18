//! Post-processing of the rescored PSMs: FDR within each variant class, knockoff q-values, site
//! claims and IPF localization.

use std::path::Path;

use model::Spectrum;
use search::TopNQueue;

use super::calibrate::FragmentErrorMeasurer;
use super::RescoredOutputs;
use crate::cli::Cli;

/// What the post-processing of the rescored PSMs reads: the flags, the PIN candidates and their
/// index, the decoy PSMs and row scores, the searched spectra and queues, the site-claim inputs, the
/// IPF scorer and the per-file fragment errors.
#[derive(Clone, Copy)]
pub(super) struct RescoredInputs<'a, 'b> {
    pub(super) cli: &'a Cli,
    pub(super) pin_index: &'a search::SearchIndex,
    pub(super) pin_candidates: &'a [search::candidates::Candidate],
    pub(super) rescore_decoy_psms: &'a std::collections::HashMap<String, output::PercolatorPsm>,
    pub(super) row_scores: &'a Option<output::RowScores>,
    pub(super) queues: &'a [TopNQueue],
    pub(super) spectra: &'a [Spectrum],
    pub(super) restricted_site_masses: &'a [f64],
    pub(super) fixed_terminal_mods: &'a [(model::ModLocation, f64)],
    pub(super) report_base: &'a Path,
    pub(super) output_pin_path: &'a Path,
    pub(super) ipf_scoring: &'a Option<search::engine::IpfScoring<'b>>,
    pub(super) run_ends: &'a [usize],
    pub(super) measurer: &'a FragmentErrorMeasurer,
    pub(super) fdr_threshold: f64,
    pub(super) proteoform_fdr: f64,
}

/// FDR within each variant class, knockoff q-values, site claims (written to `.sites.tsv`) and, with
/// `--localize ipf`, site localization (`.ipf.tsv`) of the rescored PSMs in `map`. Returns the
/// knockoff rows and the IPF table for the QPX output.
pub(super) fn refine_rescored(
    inputs: &RescoredInputs<'_, '_>,
    map: &mut std::collections::HashMap<String, output::PercolatorPsm>,
) -> Result<RescoredOutputs, Box<dyn std::error::Error>> {
    let RescoredInputs {
        cli,
        output_pin_path,
        pin_index,
        pin_candidates,
        rescore_decoy_psms,
        row_scores,
        queues,
        spectra,
        restricted_site_masses,
        fixed_terminal_mods,
        report_base,
        ipf_scoring,
        run_ends,
        measurer,
        fdr_threshold,
        proteoform_fdr,
    } = *inputs;
    let mut ipf_qpx: Option<std::collections::HashMap<String, output::ipf::IpfQpx>> = None;
    if pin_index.has_alternative_entries {
        let shared =
            output::share_isobaric_references(map, pin_index, fdr_threshold.max(proteoform_fdr));
        if shared > 0 {
            log::info!(
                target: "rescore",
                "{shared} variant-class PSMs share their peptide with a reference \
                 protein once I and L are taken as equal; they now name it"
            );
        }
    }
    let counts = output::apply_class_fdr(map, rescore_decoy_psms, pin_index);
    if counts.len() > 1 {
        let line: Vec<String> = counts
            .iter()
            .map(|c| {
                format!(
                    "{} {}/{} {} pi0 {:.2}",
                    c.class,
                    c.targets,
                    c.decoys,
                    c.method.name(),
                    c.pi0
                )
            })
            .collect();
        log::info!(
            target: "rescore",
            "FDR within each class (targets/decoys, method, pi0): {}",
            line.join(", ")
        );
    }
    if cli.strategy.open() && cli.open_search_fdr == crate::cli::OpenFdrMode::Offset {
        apply_offset_group_fdr(cli, output_pin_path, map, rescore_decoy_psms, fdr_threshold);
    }
    let outcome = output::apply_knockoff_fdr(map, pin_index, proteoform_fdr, cli.db.knockoffs > 0);
    let mut knockoff_rows = outcome.knockoff_rows;
    let untested: usize = outcome
        .counts
        .iter()
        .map(|c| c.real_before - c.tested_before)
        .sum();
    if untested > 0 {
        log::warn!(
            "{untested} variant PSMs at q <= {proteoform_fdr} have no knockoff \
             (the enzyme or the variant kind leaves no position for one) and are not \
             accepted; --knockoffs 0 leaves variants to the class FDR alone"
        );
    }
    if !outcome.counts.is_empty() {
        let line: Vec<String> = outcome
            .counts
            .iter()
            .map(|c| {
                format!(
                    "{} {} -> {} ({} tested; knockoffs {:.1}, false share {:.2})",
                    c.stratum,
                    c.real_before,
                    c.real_after,
                    c.tested_before,
                    c.knockoff_weighted,
                    c.false_share()
                )
            })
            .collect();
        log::info!(
            target: "rescore",
            "variant PSMs at q<={proteoform_fdr} per substitution class, before -> \
             after knockoff q-values: {}",
            line.join(", ")
        );
    }
    let posteriors = row_scores.as_ref().map(|(target_scores, decoy_scores)| {
        let rows: std::collections::HashMap<String, output::fdr::identity::RowEvidence> = queues
            .iter()
            .enumerate()
            .filter(|(_, q)| q.iter_psms().any(|p| p.site_evidence.is_some()))
            .flat_map(|(i, q)| {
                output::emitted_row_evidence(&spectra[i], q, pin_candidates)
                    .into_iter()
                    .map(move |(id, isotope_offset, evidence)| {
                        (
                            id,
                            output::fdr::identity::RowEvidence {
                                spectrum: i as u32,
                                isotope_offset,
                                evidence,
                            },
                        )
                    })
            })
            .collect();
        output::fdr::identity::row_posteriors(target_scores, decoy_scores, &rows)
    });
    let sites = output::site_claims(
        map,
        pin_index,
        fdr_threshold,
        proteoform_fdr,
        restricted_site_masses,
        posteriors.as_ref(),
        fixed_terminal_mods,
    );
    knockoff_rows.extend(sites.knockoff_rows.iter().cloned());
    if !sites.counts.is_empty() {
        let line: Vec<String> = sites
            .counts
            .iter()
            .map(|c| {
                format!(
                    "{} {} -> {} ({} tested; knockoffs {:.1})",
                    c.stratum, c.claims, c.accepted, c.tested, c.knockoff_weighted
                )
            })
            .collect();
        log::info!(
            target: "rescore",
            "site-claim PSMs at q<={fdr_threshold} per modification and residue, \
             before -> after site q<={proteoform_fdr}: {}",
            line.join(", ")
        );
        let stem = report_base
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| "andes".to_string());
        let dir = report_base.parent().unwrap_or_else(|| Path::new("."));
        let path = dir.join(format!("{stem}.sites.tsv"));
        match output::write_sites_tsv(&path, &sites.rows) {
            Ok(()) => log::info!(
                target: "output",
                "Wrote site claims: {} ({} sites)",
                path.display(),
                sites.rows.len()
            ),
            Err(e) => log::warn!(target: "output", "could not write {}: {e}", path.display()),
        }
    }
    if let Some(scoring) = ipf_scoring.as_ref() {
        use rayon::prelude::*;
        let t_ipf = std::time::Instant::now();
        let map_ref: &std::collections::HashMap<String, output::percolator::PercolatorPsm> = map;
        let cutoffs = output::Cutoffs::new(map_ref, pin_index, fdr_threshold, proteoform_fdr);
        let searched_with = scoring.fragment_error();
        let mut evidence: std::collections::HashMap<String, search::ipf::IpfEvidence> =
            std::collections::HashMap::new();
        let peak_groups = cli.dia.then(|| crate::dia::windows(spectra, run_ends));
        let mut cycles = output::ipf::PeakGroups {
            of: std::collections::HashMap::new(),
            gap_cycles: crate::dia::HALF_CYCLES as u32,
        };
        let mut lo = 0usize;
        for (f, &hi) in run_ends.iter().enumerate() {
            scoring.set_fragment_error(measurer.per_file.get(f).copied().flatten());
            let part: Vec<(String, usize, u8, search::ipf::IpfEvidence)> = queues[lo..hi]
                .par_iter()
                .enumerate()
                .map(|(j, q)| (lo + j, q))
                .flat_map_iter(|(i, q)| {
                    let rows: Vec<(String, u32, u8)> =
                        output::emitted_row_candidates(&spectra[i], q, pin_candidates)
                            .into_iter()
                            .filter(|(id, c, _)| {
                                !pin_candidates[*c as usize].is_decoy
                                    && !knockoff_rows.contains(id)
                                    && map_ref.get(id).is_some_and(|p| p.q_value <= cutoffs.of(id))
                            })
                            .collect();
                    let peptides: Vec<(&model::peptide::Peptide, u8)> = rows
                        .iter()
                        .map(|(_, c, z)| (&pin_candidates[*c as usize].peptide, *z))
                        .collect();
                    let found = match &peak_groups {
                        _ if peptides.is_empty() => Vec::new(),
                        Some((slot, windows)) => {
                            let (group, centre) = crate::dia::neighbours(slot, windows, i);
                            if group.len() < search::ipf::MIN_PEAK_GROUP_SCANS {
                                scoring.evidence(&spectra[i], &peptides)
                            } else {
                                let scans: Vec<&model::Spectrum> =
                                    group.iter().map(|&j| &spectra[j as usize]).collect();
                                scoring.peak_group_evidence(&scans, centre, &peptides)
                            }
                        }
                        None => scoring.evidence(&spectra[i], &peptides),
                    };
                    rows.into_iter()
                        .zip(found)
                        .filter_map(|((id, _, z), e)| e.map(|e| (id, i, z, e)))
                        .collect::<Vec<_>>()
                })
                .collect();
            for (id, i, charge, e) in part {
                if let Some((slot, _)) = &peak_groups {
                    let at = output::ipf::ScanCycle {
                        run: f as u32,
                        window: slot[i].0,
                        charge,
                        cycle: slot[i].1,
                    };
                    cycles.of.insert(id.clone(), at);
                }
                evidence.insert(id, e);
            }
            lo = hi;
        }
        scoring.set_fragment_error(searched_with);
        let (rows, model) = output::ipf::localize_psms(
            map_ref,
            &evidence,
            peak_groups.is_some().then_some(&cycles),
            cli.ipf_debug,
        );
        write_ipf(report_base, &rows, &model, t_ipf)?;
        if cli.output_parquet.is_some() {
            ipf_qpx = Some(output::ipf::qpx_map(&rows));
        }
    }
    Ok((knockoff_rows, ipf_qpx))
}

/// Writes `{report_base stem}.ipf.tsv` and logs the IPF summary with the ion PEP `model`.
fn write_ipf(
    report_base: &Path,
    rows: &[output::ipf::IpfRow],
    model: &search::ipf::IonPepModel,
    t_ipf: std::time::Instant,
) -> Result<(), String> {
    let stem = report_base
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "andes".to_string());
    let dir = report_base.parent().unwrap_or_else(|| Path::new("."));
    let path = dir.join(format!("{stem}.ipf.tsv"));
    output::ipf::write_ipf_tsv(&path, rows)
        .map_err(|e| format!("could not write {}: {e}", path.display()))?;
    if rows.is_empty() {
        log::warn!(
            "--localize ipf: no identified target PSM has a variable \
             modification with more than one possible site; {} is empty",
            path.display()
        );
    }
    let truncated = rows.iter().filter(|r| r.truncated).count();
    let round = |p: f64| (p * 1000.0).round() / 1000.0;
    let ion_pep = if model.coelution.is_empty() {
        format!("by intensity quartile {:?}", model.matched.map(round))
    } else {
        let at = |c: f32| {
            round(model.ion_pep(&search::ipf::IonMatch {
                forms: Default::default(),
                tier: None,
                coelution: Some(c),
                height: None,
            }))
        };
        format!("at co-elution 0/0.5/0.9 {}/{}/{}", at(0.0), at(0.5), at(0.9))
    };
    log::info!(
        target: "output",
        "Wrote IPF localization: {} ({} PSMs, {} with placements limited to the \
         {} nearest the search's; ion PEP {ion_pep}, unmatched {:.3}) [{:.2}s]",
        path.display(),
        rows.len(),
        truncated,
        search::ipf::MAX_PLACEMENTS,
        model.unmatched,
        t_ipf.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Offset groups named in the run log; the rest are summarized by their count.
const LOGGED_OFFSET_GROUPS: usize = 8;

/// `--open-search-fdr offset`: recompute q within each mass-offset group. A failure to read the
/// PIN leaves the global q-values in place.
fn apply_offset_group_fdr(
    _cli: &Cli,
    output_pin_path: &Path,
    map: &mut std::collections::HashMap<String, output::PercolatorPsm>,
    decoys: &std::collections::HashMap<String, output::PercolatorPsm>,
    fdr: f64,
) {
    match output::offset_fdr::groups_from_pin(output_pin_path, map, decoys, fdr) {
        Ok(groups) => {
            let counts = output::offset_fdr::apply_offset_fdr(map, decoys, &groups);
            let mut line: Vec<String> = counts
                .iter()
                .take(LOGGED_OFFSET_GROUPS)
                .map(|c| format!("{} {}/{} {}", c.class, c.targets, c.decoys, c.method.name()))
                .collect();
            if counts.len() > LOGGED_OFFSET_GROUPS {
                line.push(format!(
                    "and {} more",
                    counts.len() - LOGGED_OFFSET_GROUPS
                ));
            }
            log::info!(
                target: "rescore",
                "FDR within each offset group: {} peaks, precision {:.4} Da; {}",
                groups.peaks,
                groups.precision,
                line.join(", ")
            );
        }
        Err(e) => log::warn!(
            target: "rescore",
            "could not read the offsets for --open-search-fdr offset ({e}); \
             the run keeps the global q-values"
        ),
    }
}
