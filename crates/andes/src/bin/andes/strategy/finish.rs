//! The run's own outputs over the combined rows of every stage.
//!
//! The main stage writes its outputs at the end of its own search, when no later stage has run
//! yet, so they describe the main stage alone. Once the stages are combined this module writes
//! them again from the combined selection, so that the filtered PSM table and the protein groups
//! of a run with stages cover every stage the run accepted a PSM from.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use output::statistics::thousands;
use output::PercolatorPsm;

use super::combine::{Combined, StageRows};
use crate::cli::Cli;

/// The PSMs of the combined selection, by stage, as the writers and protein inference read them.
struct CombinedPsms {
    targets: HashMap<String, PercolatorPsm>,
    decoys: HashMap<String, PercolatorPsm>,
    /// The stage each target PSM won in, for the counts the run reports per stage.
    stage_of: HashMap<String, String>,
}

/// Every winner of the combined table as a [`PercolatorPsm`] carrying the combined q-value, which
/// is the one the run accepts on. Targets and decoys are kept apart, as protein inference competes
/// the two.
fn combined_psms(stages: &[StageRows], kept: &Combined) -> CombinedPsms {
    let mut targets = HashMap::new();
    let mut decoys = HashMap::new();
    let mut stage_of = HashMap::new();
    for (w, q) in &kept.kept {
        let stage = &stages[w.arm];
        let row = &stage.rows[w.row];
        let psm = &stage.ids[w.row];
        let built = PercolatorPsm {
            psm_id: psm.id.clone(),
            q_value: *q,
            pooled_q_value: None,
            pep: psm.pep,
            score: psm.score,
            peptide: row.peptide.clone(),
            proteins: psm.proteins.clone(),
        };
        if w.is_target {
            stage_of.insert(psm.id.clone(), stage.name.clone());
            targets.insert(psm.id.clone(), built);
        } else {
            decoys.insert(psm.id.clone(), built);
        }
    }
    CombinedPsms {
        targets,
        decoys,
        stage_of,
    }
}

/// How many PSMs each stage contributes to a set, as the log reports it.
fn by_stage(ids: impl Iterator<Item = String>, stage_of: &HashMap<String, String>) -> String {
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for id in ids {
        if let Some(stage) = stage_of.get(&id) {
            *counts.entry(stage.as_str()).or_default() += 1;
        }
    }
    let mut named: Vec<(&str, usize)> = counts.into_iter().collect();
    named.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    named
        .iter()
        .map(|(stage, n)| format!("{stage} {}", thousands(*n)))
        .collect::<Vec<_>>()
        .join(", ")
}

/// Writes the run's filtered PSM table and protein groups over the combined rows of `stages`,
/// replacing the main stage's, which were written before the later stages ran.
///
/// An accepted PSM that names no protein of the run's database is held out of protein inference
/// ([`split_unassigned`]) rather than inferred as a protein of its own, and keeps its place in the
/// filtered table with no group. It is left out only when `--protein-fdr` asks for a table of PSMs
/// whose proteins pass a cutoff, which a PSM with no protein cannot meet. Either way the run says
/// how many there were and which stages they came from, and the combined table holds them all.
pub(super) fn write_run_outputs(
    base: &Cli,
    main_pin: &Path,
    stages: &[StageRows],
    kept: &Combined,
    records: super::driver::StageRecords,
) -> Result<(), Box<dyn std::error::Error>> {
    let fdr = base.psm_fdr();
    let database = base
        .database
        .clone()
        .ok_or("the combined outputs need the run's database")?;
    let index = crate::search::resolve::database::target_index(base, &database)?;
    let known: HashSet<&str> = index
        .db
        .proteins
        .iter()
        .map(|p| p.accession.as_str())
        .collect();
    let mut psms = combined_psms(stages, kept);
    let unassigned = split_unassigned(&mut psms, &known);
    let accepted = |id: &str| {
        psms.targets
            .get(id)
            .is_some_and(|p| p.q_value <= fdr && p.pep <= base.pep.unwrap_or(f64::INFINITY))
    };
    let inference = output::infer_protein_groups(&psms.targets, &psms.decoys, &index, accepted);

    let quantified = write_feature_bundle(base, &inference, &accepted, (records, &psms.stage_of))?;

    let (stem, dir) = crate::search::finish::report_stem(main_pin);
    let groups_path = dir.join(format!("{stem}.protein_groups.tsv"));
    output::write_protein_groups_tsv(&groups_path, &inference)
        .map_err(|e| format!("cannot write {}: {e}", groups_path.display()))?;
    let at = |q: f64| inference.groups.iter().filter(|g| g.q_value <= q).count();
    log::info!(
        target: "output",
        "Wrote the protein groups of {} stages: {} ({} groups; {} at protein q<=0.01, {} at \
         q<=0.05)",
        stages.len(),
        groups_path.display(),
        thousands(inference.groups.len()),
        thousands(at(0.01)),
        thousands(at(0.05))
    );

    let mut table: Vec<&PercolatorPsm> = Vec::new();
    let mut grouped = 0usize;
    let mut lost: Vec<String> = Vec::new();
    for (id, psm) in &psms.targets {
        if !accepted(id) {
            continue;
        }
        match inference.group_of(psm) {
            Some(group) => {
                grouped += 1;
                if base.protein_fdr.is_none_or(|t| group.q_value <= t) {
                    table.push(psm);
                }
            }
            None => lost.push(id.clone()),
        }
    }
    let mut outside: Vec<String> = Vec::new();
    for (id, psm) in &unassigned {
        if psm.q_value > fdr || psm.pep > base.pep.unwrap_or(f64::INFINITY) {
            continue;
        }
        outside.push(id.clone());
        if base.protein_fdr.is_none() {
            table.push(psm);
        }
    }
    table.sort_by(|a, b| a.report_cmp(b));
    let q_tag = format!("{fdr}").replace('.', "p");
    let filtered_path = dir.join(format!("{stem}.q{q_tag}.tsv"));
    crate::search::outputs::write_filtered_tsv(&filtered_path, &table, Some(&inference))
        .map_err(|e| format!("cannot write {}: {e}", filtered_path.display()))?;
    log::info!(
        target: "output",
        "Wrote the filtered PSMs of {} stages: {} ({} PSMs at q<={fdr}{})",
        stages.len(),
        filtered_path.display(),
        thousands(table.len()),
        protein_note(base)
    );
    if !outside.is_empty() {
        log_outside(base, &outside, &psms.stage_of, grouped);
    }
    if !lost.is_empty() {
        log::warn!(
            target: "output",
            "{} accepted PSMs name a protein of the run's database but join no inferred group \
             ({}); they are left out of {}. Protein inference should place every accepted \
             peptide, so this is a defect in it rather than a property of the data",
            thousands(lost.len()),
            by_stage(lost.iter().cloned(), &psms.stage_of),
            filtered_path.display()
        );
    }

    let group_q = base.protein_fdr.unwrap_or(fdr);
    let groups_at_cut = Some((
        group_q,
        inference
            .groups
            .iter()
            .filter(|g| g.q_value <= group_q)
            .count(),
    ));
    let counts = combined_counts(stages, kept, fdr, (groups_at_cut, outside.len()));
    let coverage = quant_coverage(quantified, &counts);
    let block = render_combined(&counts, fdr, coverage.as_ref());
    log::info!(target: "summary", "{block}");
    let (stats_path, _, _) = crate::search::finish::report_files(main_pin);
    append_block(&stats_path, &block)?;
    Ok(())
}

/// Adds the combined block to the statistics log the main stage's search wrote, which holds the
/// identification summary of that stage. A run whose main stage wrote no statistics log has
/// nothing to add it to, and the block has already been logged, so that is not an error.
fn append_block(path: &Path, block: &str) -> Result<(), String> {
    use std::io::Write;
    let cannot = |e: std::io::Error| {
        format!(
            "cannot add the combined summary to {}: {e}",
            path.display()
        )
    };
    let mut file = match std::fs::OpenOptions::new().append(true).open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(e) => return Err(cannot(e)),
    };
    write!(file, "\n{block}").map_err(cannot)
}

/// What the combined identification block reports, all of it counted from the combined selection
/// and the inference over it.
pub(super) struct CombinedCounts {
    pub(super) stages: Vec<(String, usize)>,
    pub(super) psms: usize,
    pub(super) peptidoforms: usize,
    pub(super) sequences: usize,
    pub(super) decoys_at_cut: usize,
    pub(super) protein_groups: Option<(f64, usize)>,
    pub(super) without_protein: usize,
}

/// The counts of the combined selection: the accepted targets, the distinct peptidoforms and
/// reduced sequences among them, the decoys at the same cut, and what each stage accepted on its
/// own prefix of the stages, as [`super::driver`] logs it per stage.
fn combined_counts(
    stages: &[StageRows],
    kept: &Combined,
    fdr: f64,
    (protein_groups, without_protein): (Option<(f64, usize)>, usize),
) -> CombinedCounts {
    let mut peptidoforms = HashSet::new();
    let mut sequences = HashSet::new();
    let mut psms = 0usize;
    let mut decoys_at_cut = 0usize;
    for (w, q) in &kept.kept {
        if *q > fdr {
            continue;
        }
        if !w.is_target {
            decoys_at_cut += 1;
            continue;
        }
        psms += 1;
        let peptide = &stages[w.arm].rows[w.row].peptide;
        peptidoforms.insert(peptide.as_str());
        sequences.insert(crate::strategy::arms::sequence(peptide));
    }
    let per_stage = stages
        .iter()
        .enumerate()
        .map(|(k, stage)| {
            let sets: Vec<&[crate::strategy::arms::ArmRow]> =
                stages[..=k].iter().map(|s| s.rows.as_slice()).collect();
            (
                stage.name.clone(),
                crate::strategy::arms::select(&sets, fdr).accepted,
            )
        })
        .collect();
    CombinedCounts {
        stages: per_stage,
        psms,
        peptidoforms: peptidoforms.len(),
        sequences: sequences.len(),
        decoys_at_cut,
        protein_groups,
        without_protein,
    }
}

/// How much of the combined selection carries an intensity: the rows the run's feature bundle
/// holds against the rows it accepted. Every stage quantifies its own identifications, so a row
/// without an intensity is one whose scan held no quantifiable signal, not one a stage left
/// unmeasured.
pub(super) struct QuantCoverage {
    pub(super) quantified: usize,
    pub(super) accepted: usize,
}

/// The coverage of `counts` when the run wrote a feature bundle, else `None`: a run that
/// quantifies nothing, or writes no bundle, has nothing to state here.
pub(super) fn quant_coverage(written: Option<usize>, counts: &CombinedCounts) -> Option<QuantCoverage> {
    let quantified = written?;
    Some(QuantCoverage {
        quantified,
        accepted: counts.psms,
    })
}

/// The combined identification block, in the shape of the identification summary the main stage
/// writes above it, holding only what the combined selection states exactly. The counts a stage's
/// search owns and drops (spectra searched, charge, missed cleavages, the PTM report) are not
/// restated here rather than estimated.
pub(super) fn render_combined(
    counts: &CombinedCounts,
    fdr: f64,
    coverage: Option<&QuantCoverage>,
) -> String {
    const LABEL_W: usize = 27;
    let line = |label: &str, value: String| format!("  {label:<LABEL_W$}: {value}\n");
    let mut s = format!(
        "──────── andes combined identification summary ({} stages, combined q ≤ {fdr}) \
         ────────\n",
        counts.stages.len()
    );
    s.push_str(&line("Identified PSMs", thousands(counts.psms)));
    s.push_str(&line(
        "Peptidoforms / sequences",
        format!(
            "{} / {}",
            thousands(counts.peptidoforms),
            thousands(counts.sequences)
        ),
    ));
    if let Some((q, n)) = counts.protein_groups {
        s.push_str(&line(&format!("Protein groups (q ≤ {q})"), thousands(n)));
    }
    s.push_str(&line("Decoys at the cut", thousands(counts.decoys_at_cut)));
    if counts.without_protein > 0 {
        s.push_str(&line(
            "PSMs naming no protein",
            thousands(counts.without_protein),
        ));
    }
    s.push_str(&format!("  PSMs by stage (q ≤ {fdr}), each over the stages up to it:\n"));
    for (name, accepted) in &counts.stages {
        s.push_str(&format!("    {name:<14}{:>12}\n", thousands(*accepted)));
    }
    if let Some(c) = coverage {
        let share = 100.0 * c.quantified as f64 / c.accepted.max(1) as f64;
        s.push_str(&line(
            "Quantified PSMs",
            format!(
                "{} of {} ({share:.1} %)",
                thousands(c.quantified),
                thousands(c.accepted)
            ),
        ));
        let missing = c.accepted.saturating_sub(c.quantified);
        if missing > 0 {
            s.push_str(&line(
                "PSMs with no intensity",
                format!("{} (their scan held no quantifiable signal)", thousands(missing)),
            ));
        }
    }
    s.push_str(
        "  The identification summary above covers the main stage, whose search wrote it before\n\
         \x20 the later stages ran. This block covers the run.\n",
    );
    s
}

/// The cut beyond the PSM q-value, as the filtered table's log line names it.
fn protein_note(base: &Cli) -> String {
    match base.protein_fdr {
        Some(t) => format!(", protein groups at q<={t}"),
        None => String::new(),
    }
}

/// Says how many accepted PSMs name no protein of the run's database and what became of them, so
/// that a filtered table smaller than the combined one is never a silent loss.
fn log_outside(base: &Cli, outside: &[String], stage_of: &HashMap<String, String>, grouped: usize) {
    let per_stage = by_stage(outside.iter().cloned(), stage_of);
    let fate = if base.protein_fdr.is_some() {
        "left out of the filtered table: --protein-fdr asks for PSMs whose proteins pass a cutoff, \
         which a PSM with no protein cannot"
    } else {
        "kept in the filtered table with no protein group"
    };
    log::info!(
        target: "output",
        "{} of {} accepted PSMs name no protein of the run's database ({per_stage}); they are \
         {fate}, and the combined table holds them either way",
        thousands(outside.len()),
        thousands(grouped + outside.len())
    );
}

/// Whether any accession of a PSM is an entry of the run's database, and so carries protein
/// evidence the run can infer a group from. A de novo candidate names the database it was searched
/// against, which holds sequences a spectrum proposed rather than proteins, so it names none: were
/// it inferred, each candidate would become a protein of its own with one peptide.
fn names_a_known_protein(proteins: &str, known: &HashSet<&str>) -> bool {
    proteins
        .split(';')
        .filter(|a| !a.is_empty())
        .any(|a| known.contains(a))
}

/// Takes the target PSMs that name no protein of the run's database out of `psms`, so that
/// inference sees only rows it can place. An unknown accession is its own protein family to the
/// inference, so leaving them in would turn each de novo candidate into a protein group.
fn split_unassigned(
    psms: &mut CombinedPsms,
    known: &HashSet<&str>,
) -> HashMap<String, PercolatorPsm> {
    let outside: Vec<String> = psms
        .targets
        .iter()
        .filter(|(_, p)| !names_a_known_protein(&p.proteins, known))
        .map(|(id, _)| id.clone())
        .collect();
    outside
        .into_iter()
        .filter_map(|id| psms.targets.remove_entry(&id))
        .collect()
}

/// The records of `measured` that the run's feature bundle holds: for each PSM the combined
/// selection accepts, the record of the stage it accepted that PSM from.
///
/// Every stage measures each scan it explains, so one accepted scan carries as many records as
/// there are stages that won a PSM on it, all under the same spectrum id. Keeping them all would
/// write the same feature more than once, which the parquet writer refuses; keeping any one of
/// them would attribute the intensity to whichever stage measured it last, and on a scan the
/// stages read as different peptides that is not the peptide the run reports. The stage the
/// combined selection names is therefore what selects the record.
fn bundle_records(
    measured: super::driver::StageRecords,
    accepted: &impl Fn(&str) -> bool,
    stage_of: &HashMap<String, String>,
) -> Vec<output::FeatureRecord> {
    measured
        .into_iter()
        .filter(|(stage, spec_id, _)| {
            accepted(spec_id) && stage_of.get(spec_id).is_some_and(|won| won == stage)
        })
        .map(|(_, _, record)| record)
        .collect()
}

/// Writes the run's feature bundle over the records every stage held back, keeping those of
/// [`bundle_records`] and attributing them to the combined protein groups. A run without
/// `--output-parquet` writes none, and a stage wrote none of its own.
fn write_feature_bundle(
    base: &Cli,
    inference: &output::Inference,
    accepted: &impl Fn(&str) -> bool,
    (records, stage_of): (super::driver::StageRecords, &HashMap<String, String>),
) -> Result<Option<usize>, Box<dyn std::error::Error>> {
    let Some(pdir) = base.output_parquet.as_deref() else {
        return Ok(None);
    };
    let measured = records.len();
    let kept = bundle_records(records, accepted, stage_of);
    let groups = crate::quant::ProteinGroups {
        inf: inference,
        max_q: base.protein_fdr.unwrap_or(0.01),
    };
    let written = kept.len();
    crate::quant::run::write_records(pdir, Some(&groups), kept)?;
    log::info!(
        target: "quant",
        "Wrote the feature bundle of the run's stages: {} of {} measured PSMs, those the combined \
         selection accepts from the stage that measured them",
        thousands(written),
        thousands(measured)
    );
    Ok(Some(written))
}

#[cfg(test)]
#[path = "tests/finish.rs"]
mod tests;
