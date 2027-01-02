//! The run's own outputs over the combined rows of every stage.
//!
//! The main stage writes its outputs at the end of its own search, when no later stage has run
//! yet, so they describe the main stage alone. Once the stages are combined this module writes
//! them again from the combined selection, so that the filtered PSM table, the protein groups and
//! the entrapment estimates of a run with stages cover every stage the run accepted a PSM from.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use output::statistics::thousands;
use output::PercolatorPsm;

use super::combine::{Combined, StageRows};
use crate::cli::Cli;

/// The PSMs of the combined selection by their [`psm_key`], as the writers and protein inference
/// read them.
struct CombinedPsms {
    targets: HashMap<String, PercolatorPsm>,
    decoys: HashMap<String, PercolatorPsm>,
    /// The stage each target PSM won in, for the counts the run reports per stage.
    stage_of: HashMap<String, String>,
}

/// The key of a PSM of `stage` among those of every stage. Each stage numbers the PSMs of a
/// co-isolated spectrum on its own, so two stages can give two of its precursors one PSM id.
fn psm_key(stage: &str, id: &str) -> String {
    format!("{stage}\t{id}")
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
        let key = psm_key(&stage.name, &psm.id);
        if w.is_target {
            stage_of.insert(key.clone(), stage.name.clone());
            targets.insert(key, built);
        } else {
            decoys.insert(key, built);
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
///
/// `records` holds the feature records every stage held back, which the run writes as one bundle
/// ([`write_feature_bundle`]).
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
    let affixes = (index.decoy_prefix.as_str(), index.decoy_suffix.as_deref());
    let unassigned = split_unassigned(&mut psms, &known, affixes);
    let accepted = |id: &str| {
        psms.targets
            .get(id)
            .is_some_and(|p| p.q_value <= fdr && p.pep <= base.pep.unwrap_or(f64::INFINITY))
    };
    let inference = output::infer_protein_groups(&psms.targets, &psms.decoys, &index, accepted);

    let quantified = write_feature_bundle(base, &inference, &accepted, records)?;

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

    let mut table: Vec<(&PercolatorPsm, &str)> = Vec::new();
    let stage_of = |id: &str| psms.stage_of.get(id).map_or("", String::as_str);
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
                    table.push((psm, stage_of(id)));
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
            table.push((psm, stage_of(id)));
        }
    }
    table.sort_by(|(a, x), (b, y)| {
        a.report_cmp(b)
            .then_with(|| a.peptide.cmp(&b.peptide))
            .then_with(|| x.cmp(y))
    });
    let (table, table_stages): (Vec<_>, Vec<_>) = table.into_iter().unzip();
    let q_tag = format!("{fdr}").replace('.', "p");
    let filtered_path = dir.join(format!("{stem}.q{q_tag}.tsv"));
    crate::search::outputs::write_filtered_tsv(
        &filtered_path,
        &table,
        Some(&inference),
        Some(&table_stages),
    )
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
    let counts = combined_counts(
        stages,
        kept,
        (fdr, base.pep.unwrap_or(f64::INFINITY)),
        (groups_at_cut, outside.len()),
    );
    let coverage = quant_coverage(quantified, &counts);
    let mut block = render_combined(&counts, fdr, coverage.as_ref());
    if base.add_entrapment {
        let (rows, charges) = ranked_targets(stages, kept, &psms.targets);
        let estimates = crate::search::entrapment::report(crate::search::entrapment::Inputs {
            cli: base,
            index: &index,
            digest: &crate::search::resolve::database::digest_of(base)?,
            rows: Some(&rows),
            groups: Some(&inference),
            base: main_pin,
            pin: main_pin,
            true_charges: &charges,
            precursor_pin: false,
        })?;
        block.push_str(&estimates.unwrap_or_default());
    }
    log::info!(target: "summary", "{block}");
    let (stats_path, _, _) = crate::search::finish::report_files(main_pin);
    append_block(&stats_path, &block)?;
    Ok(())
}

/// The combined `targets` and the charge of each, as the entrapment estimates read them. The
/// scores of two stages are not on one scale, so a PSM's score is minus its rank in the combined
/// order: by the q-value in its stage, then by the rescorer's score, equal PSMs on one rank.
fn ranked_targets(
    stages: &[StageRows],
    kept: &Combined,
    targets: &HashMap<String, PercolatorPsm>,
) -> (HashMap<String, PercolatorPsm>, HashMap<String, u8>) {
    let mut order: Vec<(f64, f64, String, Option<u8>)> = kept
        .kept
        .iter()
        .filter(|(w, _)| w.is_target)
        .map(|(w, _)| {
            let stage = &stages[w.arm];
            let psm = &stage.ids[w.row];
            let score = psm.score.unwrap_or(f64::NEG_INFINITY);
            (w.q, score, psm_key(&stage.name, &psm.id), psm.charge)
        })
        .collect();
    order.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then(b.1.total_cmp(&a.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut rows = HashMap::with_capacity(order.len());
    let mut charges = HashMap::with_capacity(order.len());
    let mut rank = 0usize;
    let mut last = None;
    for (q, score, key, charge) in order {
        if last.replace((q, score)).is_some_and(|l| l != (q, score)) {
            rank += 1;
        }
        let Some(psm) = targets.get(&key) else {
            continue;
        };
        rows.insert(
            key.clone(),
            PercolatorPsm {
                score: Some(-(rank as f64)),
                ..psm.clone()
            },
        );
        if let Some(charge) = charge {
            charges.insert(key, charge);
        }
    }
    (rows, charges)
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
    (fdr, pep): (f64, f64),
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
        if stages[w.arm].ids[w.row].pep > pep {
            continue;
        }
        psms += 1;
        let peptide = &stages[w.arm].rows[w.row].peptide;
        peptidoforms.insert(peptide.as_str());
        sequences.insert(crate::strategy::arms::sequence(peptide));
    }
    let per_stage = stages
        .iter()
        .map(|stage| (stage.name.clone(), stage.reached.accepted))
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
/// holds against the rows it accepted.
pub(super) struct QuantCoverage {
    pub(super) quantified: usize,
    pub(super) accepted: usize,
}

/// What the run's bundle holds against what it accepted, as [`QuantCoverage`] states it.
///
/// The remainder is not one thing, and the run does not claim it is: a scan can hold no
/// quantifiable signal, a record's sequence can join no protein group that passes `--protein-fdr`,
/// and a stage quantifies the rank-1 PSM of each spectrum it explains, so a second co-isolated
/// precursor the selection accepts from that stage was never measured.

/// The coverage of `counts` when the run wrote a feature bundle, else `None`: a run that
/// quantifies nothing, or writes no bundle, has nothing to state here.
pub(super) fn quant_coverage(
    written: Option<usize>,
    counts: &CombinedCounts,
) -> Option<QuantCoverage> {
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
            s.push_str(&line("PSMs with no intensity", thousands(missing)));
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

/// Takes the target PSMs that name no protein of the run's database out of `psms` and returns them,
/// so that inference sees only rows it can place. An unknown accession is its own protein family to
/// the inference, so leaving them in would turn each de novo candidate into a protein group. The
/// decoys of those candidates go with them: a decoy without its target wins its family unopposed
/// and would count as a false protein of the database. `affixes` are the decoy prefix and suffix
/// of the run's accessions.
fn split_unassigned(
    psms: &mut CombinedPsms,
    known: &HashSet<&str>,
    (prefix, suffix): (&str, Option<&str>),
) -> HashMap<String, PercolatorPsm> {
    psms.decoys.retain(|_, p| {
        !p.proteins
            .split(';')
            .map(|a| search::decoy::target_accession(a, prefix, suffix))
            .all(|a| super::novo::is_candidate(a) && !known.contains(a))
    });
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
/// there are stages that won a PSM on it. Keeping them all would write the same feature more than
/// once, which the parquet writer refuses; keeping any one of them would attribute the intensity
/// to whichever stage measured it last, and on a scan the stages read as different peptides that
/// is not the peptide the run reports. A record is therefore looked up under its own stage's
/// [`psm_key`], which the combined selection holds only for the stage it accepted the PSM from.
///
/// A match-between-runs transfer carries no PSM id, because it has no identification in this run:
/// the quantification step accepted it from a donor run, and no stage of the selection can stand
/// for it. Such a record is kept as the step that made it left it.
///
/// `psm_ids` index the rows of the PSM view its own search wrote, and the run's PSM view is the
/// main search's: every other stage numbers its rows from zero over a PIN the run does not keep.
/// The link is therefore cleared on the records of the stages after main, so that a reader finds
/// no link rather than one that points at another stage's row.
fn bundle_records(
    measured: super::driver::StageRecords,
    accepted: &impl Fn(&str) -> bool,
) -> Vec<output::FeatureRecord> {
    measured
        .into_iter()
        .filter(|(stage, psm_id, _)| match psm_id {
            Some(id) => accepted(&psm_key(stage, id)),
            None => true,
        })
        .map(|(stage, _, mut record)| {
            if stage != "main" {
                record.psm_ids.clear();
            }
            record
        })
        .collect()
}

/// Writes the run's feature bundle over the records every stage handed back, keeping those of
/// [`bundle_records`] and attributing them to the combined protein groups. Returns the rows
/// written, which is fewer than the rows kept when a record's sequence joins no group that passes
/// `--protein-fdr`.
///
/// Writes nothing, and reports none, for a run without `--output-parquet`, for one that quantifies
/// nothing, and for one whose stages handed back no record: in that last case the main search's own
/// bundle is the run's, and replacing it with an empty one would lose it. A run whose stages did
/// measure rows writes what the combined selection accepts of them, zero rows included, and reports
/// that count: a bundle of no rows is the truth about such a run, and reporting it is what shows a
/// selection whose keys stopped matching the records.
fn write_feature_bundle(
    base: &Cli,
    inference: &output::Inference,
    accepted: &impl Fn(&str) -> bool,
    records: super::driver::StageRecords,
) -> Result<Option<usize>, Box<dyn std::error::Error>> {
    let Some(pdir) = base.output_parquet.as_deref() else {
        return Ok(None);
    };
    if !crate::quant::run::QuantSettings::quantifies(base) {
        return Ok(None);
    }
    if records.is_empty() {
        return Ok(None);
    }
    let measured = records.len();
    let kept = bundle_records(records, accepted);
    let groups = crate::quant::ProteinGroups {
        inf: inference,
        max_q: base.protein_fdr.unwrap_or(0.01),
    };
    let written = crate::quant::run::write_records(pdir, Some(&groups), kept)?;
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
