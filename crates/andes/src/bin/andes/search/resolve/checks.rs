//! Checks of the search flags before anything runs: incompatible combinations, MBR arguments,
//! and warnings for deuterated tags, restricted artefact masses and other risky settings.

use std::path::PathBuf;

use super::set_flags;
use crate::cli::Cli;
use crate::spectra::{input_format_flags, title_run};
use xl::crosslinker::Crosslinker;

/// Resolves `--predict` and `--predictor` into the run's [`crate::cli::PredictPlan`], once,
/// before [`check_flag_combinations`] and the rest of the run read it.
pub(crate) fn resolve_predict_plan(cli: &mut Cli) -> Result<(), String> {
    cli.predict_plan = crate::cli::PredictPlan::resolve(&cli.predict, &cli.predictor)?;
    Ok(())
}

/// The flags the open search is not combined with; `Err` names the first one set.
pub(crate) fn check_open_search(cli: &Cli) -> Result<(), String> {
    if cli.glyco {
        return Err("--strategy open is not supported with --glyco".into());
    }
    if cli.chimeric.is_some() {
        return Err("--strategy open is not combined with --chimeric".into());
    }
    if cli.label.is_some() {
        return Err("--strategy open is not combined with --label".into());
    }
    if cli.tmt.is_some() {
        return Err("--strategy open is not combined with --tmt".into());
    }
    if cli.lfq || cli.mbr {
        return Err("--strategy open is not combined with --lfq or --mbr".into());
    }
    if cli.xl.is_some() {
        return Err("--strategy open is not combined with --xl".into());
    }
    if cli.isotope_error.is_some() {
        return Err(
            "--strategy open chooses the isotope offset from the fragments (range 0..=2); \
             remove --isotope-error"
                .into(),
        );
    }
    Ok(())
}

/// Rejects two inputs whose spectra would share their titles' run name ([`title_run`]): files of one
/// name in different folders, or one file given twice. Their rows could not be told apart in the
/// PIN.
pub(super) fn check_run_names(paths: &[PathBuf]) -> Result<(), String> {
    let mut seen: std::collections::HashMap<&str, &PathBuf> = std::collections::HashMap::new();
    for path in paths {
        let run = title_run(path);
        if let Some(first) = seen.insert(run, path) {
            return Err(format!(
                "inputs {} and {} share the run name {run:?}, which names their spectra in every \
                 output; rename one of the files, or give a file listed twice once",
                first.display(),
                path.display()
            ));
        }
    }
    Ok(())
}

/// Rejects a de novo stage or `--predict novo` whose decoder is not there to be read.
///
/// Both read the decoder late: the stage after the main and widen searches, `--predict novo` after
/// the whole search. A missing `--predictor-models`, or a directory without the exported decoder,
/// would otherwise be found only then, so a run of hours ends with the requested work undone. The
/// directory is checked, not loaded: loading is the stage's own job and costs a session.
fn check_novo_is_runnable(cli: &Cli) -> Result<(), String> {
    let stage = cli.strategy.novo().is_some();
    if !stage && !cli.predict_plan.novo {
        return Ok(());
    }
    let asked = if stage { "a novo stage" } else { "--predict novo" };
    if stage && cli.add_entrapment {
        return Err(
            "a novo stage and --add-entrapment cannot be combined: the stage's candidates come \
             from the spectra, so no entrapment entry can be hit by a wrong one and the \
             entrapment FDP of the combined table would read lower than it is"
                .to_string(),
        );
    }
    let Some(dir) = cli.predictor_models.as_deref() else {
        return Err(format!(
            "{asked} reads an exported de novo decoder: pass --predictor-models DIR, a directory \
             holding {}/", crate::search::novo::MODEL_DIR
        ));
    };
    let novo = dir.join(crate::search::novo::MODEL_DIR);
    if !novo.is_dir() {
        return Err(format!(
            "{asked} reads an exported de novo decoder, and --predictor-models {} holds no \
             {}/ directory",
            dir.display(),
            crate::search::novo::MODEL_DIR
        ));
    }
    Ok(())
}

/// Rejects what `--chimeric=window` cannot search: glycopeptides, and inputs without MS1 scans.
fn check_window_search(cli: &Cli) -> Result<(), String> {
    if cli.glyco {
        return Err(
            "--chimeric=window and --glyco cannot be combined: the glycopeptide search has no \
             isolation-window or MS1 gate"
                .into(),
        );
    }
    match cli.spectrum.iter().find(|p| input_format_flags(p).3) {
        Some(mgf) => Err(format!(
            "--chimeric=window needs mzML, Thermo .raw, Bruker .d or SCIEX .wiff input (isolation \
             windows and MS1), got {}",
            mgf.display()
        )),
        None => Ok(()),
    }
}

/// Rejects flag combinations that cannot work, using the flags alone and the resolved
/// prediction plan.
pub(crate) fn check_flag_combinations(cli: &Cli) -> Result<(), String> {
    if cli.top_n == Some(0) {
        return Err("--top-n must be at least 1".into());
    }
    if cli.dia_mobility_slices == 0 {
        return Err("--dia-mobility-slices must be at least 1".into());
    }
    if !cli.dia_ms1_tol_ppm.is_finite() || cli.dia_ms1_tol_ppm <= 0.0 {
        return Err("--dia-ms1-tol-ppm must be a positive number".into());
    }
    if cli.dia && cli.predict_plan.novo {
        return Err(
            "--predict novo scores the DDA PIN; the DIA PIN has no column for it yet".into(),
        );
    }
    check_novo_is_runnable(cli)?;
    if !cli.dia && cli.predict_plan.im.is_some() {
        return Err("--predict im scores DIA runs: add --dia".into());
    }
    if cli.dia && cli.predict_plan.im.is_some() {
        let plan = &cli.predict_plan;
        let andes_rt = plan.rt == Some(crate::cli::RtModel::Andes);
        let andes_ms2 = plan.ms2 == Some(crate::cli::Ms2Model::Andes);
        let pool_or_more = cli.top_n.is_some_and(|n| n >= crate::dia::RERANK_POOL);
        if !andes_rt || !andes_ms2 || pool_or_more {
            return Err(format!(
                "--predict im places DIA pass-2 precursors, which needs --predict rt,ms2 with the \
                 andes models and --top-n below {}",
                crate::dia::RERANK_POOL
            ));
        }
    }
    if cli.localize.is_some() && !cli.rescore {
        return Err("--localize ipf needs --rescore".into());
    }
    if cli.dia {
        if cli.chimeric.is_some() {
            return Err("--dia and --chimeric cannot be combined: --dia searches every scan across its whole window".into());
        }
        if cli.strategy.open() {
            return Err("--dia and --strategy open cannot be combined: a DIA scan has no selected precursor to offset from".into());
        }
        if cli.strategy.chemistry().is_some() {
            return Err(
                "--dia and a chemistry stage cannot be combined: the chemistry pass has no MS1 gate".into(),
            );
        }
        if cli.glyco {
            return Err("--dia and --glyco cannot be combined: the glycopeptide search has no isolation-window or MS1 gate".into());
        }
        if cli.xl.is_some() {
            return Err("--dia and --xl cannot be combined: the cross-link search has no isolation-window or MS1 gate".into());
        }
    }
    if cli.window_search() {
        check_window_search(cli)?;
    }
    if cli.add_entrapment {
        let unsupported = set_flags(&[
            (cli.glyco, "--glyco"),
            (cli.xl.is_some(), "--xl"),
            (cli.strategy.open(), "--strategy open"),
            (
                cli.decoy_strategy == search::decoy::DecoyStrategy::None,
                "--decoy-strategy none",
            ),
        ]);
        if !unsupported.is_empty() {
            return Err(format!(
                "--add-entrapment is not combined with {}: these modes write their own results \
                 and FDR, or omit the generated decoys required for entrapment rescoring",
                unsupported.join(", ")
            ));
        }
        if !cli.rescore {
            log::warn!(target: "entrapment",
                "--add-entrapment without --rescore: the entrapment proteins are searched and \
                 written to the PIN, but no FDP is estimated (it needs the rescored q-values)"
            );
        }
    }
    if cli.glyco_index_sequon_only && !cli.glyco {
        return Err(
            "--glyco-index-sequon-only requires --glyco (the standard peptide \
                    search scores every candidate)"
                .into(),
        );
    }
    if cli.strategy.open() {
        check_open_search(cli)?;
    }
    if cli.xl.is_some() {
        let unsupported = set_flags(&[
            (cli.output_tsv.is_some(), "--output-tsv"),
            (cli.output_parquet.is_some(), "--output-parquet"),
            (cli.strategy.chemistry().is_some(), "a chemistry stage"),
            (cli.psm_fdr.is_some(), "--psm-fdr"),
            (cli.pep.is_some(), "--pep"),
            (cli.quant_dir.is_some(), "--quant-dir"),
            (cli.chimeric.is_some(), "--chimeric"),
            (cli.localize.is_some(), "--localize"),
            (cli.tmt.is_some(), "--tmt"),
            (cli.label.is_some(), "--label"),
        ]);
        if !unsupported.is_empty() {
            return Err(format!(
                "--xl does not support: {} (crosslink mode writes its own .xl.pin and \
                 tables, scored by the pair score or, with --rescore, by Percolator, with \
                 q-values from each link class's target and decoy counts; its quantification \
                 is --xl --lfq, with --mbr for match between runs)",
                unsupported.join(", ")
            ));
        }
        if cli.mbr && !cli.lfq {
            return Err(
                "--xl --mbr needs --lfq: match-between-runs measures the identified \
                 cross-links in the runs that did not identify them"
                    .into(),
            );
        }
        check_xl_family(cli)?;
    }
    if cli.glyco {
        let unsupported = set_flags(&[
            (cli.output_tsv.is_some(), "--output-tsv"),
            (cli.output_parquet.is_some(), "--output-parquet"),
            (cli.strategy.chemistry().is_some(), "a chemistry stage"),
            (cli.pep.is_some(), "--pep"),
        ]);
        if !unsupported.is_empty() {
            return Err(format!(
                "--glyco does not support: {} (glyco mode writes a standalone \
                 .glyco.pin and, with --rescore, its PSMs at --psm-fdr, instead of the \
                 standard PIN, TSV and Parquet outputs)",
                unsupported.join(", ")
            ));
        }
        if cli.debug_glyco && cli.rescore {
            return Err(
                "--debug-glyco and --rescore cannot be combined: the diagnostic PIN holds every \
                 candidate of a scan, so Percolator's q-values on it would be wrong"
                    .into(),
            );
        }
        if cli.mbr && !cli.lfq {
            return Err(
                "--glyco --mbr needs --lfq: match-between-runs transfers the identified intact \
                 glycopeptides into the other runs"
                    .into(),
            );
        }
        if cli.lfq && !cli.rescore {
            return Err(
                "--glyco --lfq needs --rescore: only glycopeptides identified at --psm-fdr are \
                 quantified, and Percolator gives their q-values"
                    .into(),
            );
        }
    }
    for (on, flag) in [
        (cli.dia, "--dia"),
        (cli.glyco, "--glyco"),
        (cli.xl.is_some(), "--xl"),
        (cli.window_search(), "--chimeric=window"),
    ] {
        let extra = cli.strategy.extra_stages();
        if on && !extra.is_empty() {
            return Err(format!(
                "{flag} runs the main search alone: strategy {} adds {}",
                cli.strategy.source,
                extra.join(", ")
            ));
        }
    }
    Ok(())
}

/// The closest two forms of one reagent family may lie, in isotope spacings, for the isotope
/// envelopes of their channels to be told apart.
const MIN_CHANNEL_SPACING_ISOTOPES: f64 = 0.5;

/// Refuses an `--xl --lfq` run whose declared linkers include a labelled reagent family that
/// cannot be quantified as the channels of one cross-link. Each refusal names its flag.
pub(super) fn check_xl_family(cli: &Cli) -> Result<(), String> {
    let (true, Some(x)) = (cli.lfq, &cli.xl) else {
        return Ok(());
    };
    let linkers = &x.0;
    check_label_chains(linkers)?;
    let families = xl::crosslinker::label_families(linkers);
    let Some(family) = families.first() else {
        return Ok(());
    };
    let members: Vec<&Crosslinker> = family.members.iter().map(|&i| &linkers[i]).collect();
    if families.len() > 1 {
        let all: Vec<String> = families
            .iter()
            .map(|f| {
                let ms: Vec<_> = f.members.iter().map(|&i| &linkers[i]).collect();
                format!("{} ({})", f.name, names(&ms))
            })
            .collect();
        return Err(format!(
            "--xl --lfq: the declared linkers hold {} labelled reagent families, {}; labelled \
             quantification takes the forms of one reagent alone: declare one family in --xl, \
             or search without --lfq",
            families.len(),
            all.join(" and ")
        ));
    }
    if members.len() != linkers.len() {
        let others: Vec<&str> = (0..linkers.len())
            .filter(|i| !family.members.contains(i))
            .map(|i| linkers[i].name.as_str())
            .collect();
        return Err(format!(
            "--xl --lfq: {} {} not a form of {}, whose forms {} are quantified as labelled \
             channels; declare the forms of one reagent alone in --xl, or search without --lfq",
            others.join(", "),
            if others.len() == 1 { "is" } else { "are" },
            family.name,
            names(&members)
        ));
    }
    if cli.mbr {
        return Err(format!(
            "--xl --lfq --mbr: match between runs is not supported for the labelled reagent \
             family {} ({}); search without --mbr",
            family.name,
            names(&members)
        ));
    }
    if members.len() > quant::label::MAX_CHANNELS {
        return Err(format!(
            "--xl --lfq: {} has {} forms ({}), more than the {} channels labelled \
             quantification fits; declare at most {} of them in --xl",
            family.name,
            members.len(),
            names(&members),
            quant::label::MAX_CHANNELS,
            quant::label::MAX_CHANNELS
        ));
    }
    check_family_compositions(&members)?;
    check_family_spacing(cli, &members)?;
    if let Some(model::Tolerance::Da(_)) = cli.lfq_tol {
        return Err("--xl --lfq: labelled cross-link quantification needs --lfq-tol in ppm".into());
    }
    check_sdrf_split(cli, &family.name, &members)
}

/// Refuses an SDRF file that declares some but not all of the family's forms: such a file
/// does not hold the labelled channels of one sample. A file that declares none of them says
/// nothing about the family. A member is declared by a file when it answers to a name, alias
/// or XLMOD accession of one of the file's cross-linkers, or when both name the same reagent
/// of the bundled table, as a custom entry named `BS3` and the SDRF's `NT=BS3` do.
fn check_sdrf_split(cli: &Cli, family: &str, members: &[&Crosslinker]) -> Result<(), String> {
    let declares = |f: &Crosslinker, m: &Crosslinker| {
        f.identifiers().any(|n| m.answers_to(n))
            || f.bundled_reagents()
                .any(|r| m.bundled_reagents().any(|q| q.name == r.name))
    };
    let held = |forms: &[Crosslinker]| -> Vec<&str> {
        members
            .iter()
            .filter(|m| forms.iter().any(|f| declares(f, m)))
            .map(|m| m.name.as_str())
            .collect()
    };
    let short: Vec<(&str, Vec<&str>)> = cli
        .sdrf_xl_files
        .iter()
        .map(|(file, forms)| (file.as_str(), held(forms)))
        .filter(|(_, held)| !held.is_empty() && held.len() < members.len())
        .collect();
    let Some((file, forms)) = short.first() else {
        return Ok(());
    };
    Err(format!(
        "--sdrf with --lfq: `comment[cross-linker]` of {file} declares only {} of {}, the forms \
         of {family}{}: a file that lacks a form does not hold the labelled channels of one \
         sample; search the files of each form with that form alone in --xl, or search \
         without --lfq",
        forms.join(", "),
        names(members),
        match short.len() {
            1 => String::new(),
            n => format!(" ({} more files lack a form)", n - 1),
        }
    ))
}

/// The names of `linkers`, comma-separated.
fn names(linkers: &[&Crosslinker]) -> String {
    linkers
        .iter()
        .map(|m| m.name.as_str())
        .collect::<Vec<_>>()
        .join(", ")
}

/// The light reagent `y` is a labelled form of (`Crosslinker::label_of`), unless that is its
/// own name.
fn light_of(y: &Crosslinker) -> Option<&str> {
    y.label_of
        .as_deref()
        .filter(|g| !g.eq_ignore_ascii_case(&y.name))
}

/// Refuses a declared linker that is a labelled form of another labelled form, declared (named
/// by its name, an alias or an XLMOD accession) or in the bundled reagent table: the forms of
/// one reagent must all name the light reagent. A declared labelled form of the same light
/// reagent that also answers to that name is a sibling, not the parent, and a declared entry
/// that is no labelled form is taken before one that is.
fn check_label_chains(linkers: &[Crosslinker]) -> Result<(), String> {
    let table = model::crosslinkers::bundled();
    for (i, m) in linkers.iter().enumerate() {
        let Some(l) = light_of(m) else {
            continue;
        };
        let declared = linkers
            .iter()
            .enumerate()
            .filter(|&(j, y)| {
                j != i && y.answers_to(l) && !light_of(y).is_some_and(|g| g.eq_ignore_ascii_case(l))
            })
            .min_by_key(|&(_, y)| light_of(y).is_some());
        let parent = match declared {
            Some((_, p)) => Some((p.name.as_str(), p.label_of.as_deref())),
            None => table
                .find(l)
                .or_else(|| table.find_xlmod(l))
                .map(|r| (r.name.as_str(), r.label_of.as_deref())),
        };
        if let Some((p, Some(grand))) = parent {
            if !grand.eq_ignore_ascii_case(p) {
                return Err(format!(
                    "--xl --lfq: {} is a labelled form of {p}, itself a labelled form of {grand}; \
                     declare the forms of one light reagent in --xl (--config)",
                    m.name
                ));
            }
        }
    }
    Ok(())
}

/// Refuses a family member whose channel envelope cannot be built from its composition: none
/// given, an 18O label, a heavy isotope removed, or atoms other than the first member's.
fn check_family_compositions(members: &[&Crosslinker]) -> Result<(), String> {
    let mut first: Option<(&Crosslinker, model::crosslinkers::Elements)> = None;
    for m in members {
        let Some(c) = m.composition else {
            return Err(format!(
                "--xl --lfq: {} is defined by a mass alone; labelled quantification builds each \
                 channel's isotope envelope from the reagent's element composition: give it \
                 one (--config), or search without --lfq",
                m.name
            ));
        };
        if c.o18 != 0 {
            return Err(format!(
                "--xl --lfq: {} carries 18O, whose enrichment labelled quantification does not \
                 model; search it without --lfq",
                m.name
            ));
        }
        if c.h2 < 0 || c.c13 < 0 || c.n15 < 0 {
            return Err(format!(
                "--xl --lfq: the composition of {} removes heavy isotopes; labelled \
                 quantification needs each form to add them (--config)",
                m.name
            ));
        }
        match first {
            None => first = Some((m, c)),
            Some((f, fc)) if fc.natural() != c.natural() => {
                return Err(format!(
                    "--xl --lfq: {} and {} differ in more than their isotopes: counting each \
                     heavy isotope as its element, their compositions are not the same atoms, \
                     so they are not forms of one reagent; correct the composition or \
                     `label_of` (--config), or search without --lfq",
                    f.name, m.name
                ));
            }
            Some(_) => {}
        }
    }
    Ok(())
}

/// Refuses a family whose channels lie too far apart for one envelope, too close to be told
/// apart, or `k` isotope spacings apart where two isotope offsets the search tries differ by
/// `k`, or where `k` or `-k` is itself an offset the search tries: a precursor of the lighter
/// channel picked at the higher offset would also match the heavier channel's linker at the
/// lower one, and a monoisotopic precursor of one channel would match the other channel's
/// linker at offset `+k` or `-k`.
fn check_family_spacing(cli: &Cli, members: &[&Crosslinker]) -> Result<(), String> {
    use model::mass::ISOTOPE;
    let first = members[0];
    for m in &members[1..] {
        let spacings = ((m.intact - first.intact) / ISOTOPE).ceil();
        if spacings > f64::from(quant::label::MAX_DELTA_ISOTOPES) {
            return Err(format!(
                "--xl --lfq: {} lies {spacings} isotope spacings above {}, more than the {} \
                 one cross-link envelope spans; declare forms closer in mass in --xl",
                m.name,
                first.name,
                quant::label::MAX_DELTA_ISOTOPES
            ));
        }
    }
    let offsets = match cli.isotope_error {
        Some((lo, hi)) => lo..=hi,
        None => search::crosslinks::DEFAULT_ISOTOPE_OFFSETS,
    };
    for (i, a) in members.iter().enumerate() {
        for b in &members[i + 1..] {
            let delta = b.intact - a.intact;
            if delta < MIN_CHANNEL_SPACING_ISOTOPES * ISOTOPE {
                return Err(format!(
                    "--xl --lfq: {} and {} differ by {delta:.3} Da, less than half an isotope \
                     spacing, so their channels cannot be told apart; declare one of them in --xl",
                    a.name, b.name
                ));
            }
            let k = (delta / ISOTOPE).round();
            let (lo, hi) = (*offsets.start(), *offsets.end());
            let tried = |o: f64| offsets.clone().map(f64::from).any(|x| x == o);
            let clash = if k >= 1.0 && k <= f64::from(i16::from(hi) - i16::from(lo)) {
                Some(format!(
                    "a precursor of {} picked at isotope offset {:+} would also match {} at \
                     offset {lo:+}",
                    a.name,
                    f64::from(lo) + k,
                    b.name
                ))
            } else if tried(k) {
                Some(format!(
                    "a precursor of {} picked at its monoisotopic peak would also match {} at \
                     isotope offset {k:+}",
                    b.name, a.name
                ))
            } else if tried(-k) {
                Some(format!(
                    "a precursor of {} picked at its monoisotopic peak would also match {} at \
                     isotope offset {:+}",
                    a.name, b.name, -k
                ))
            } else {
                None
            };
            if let Some(clash) = clash {
                return Err(format!(
                    "{}--isotope-error {lo}..{hi}: {} lies {k} isotope spacings above {}, so \
                     {clash}; give --isotope-error a range whose ends differ by less than {k} \
                     and that holds neither {k} nor -{k}",
                    if cli.isotope_error.is_some() {
                        ""
                    } else {
                        "the --xl default "
                    },
                    b.name,
                    a.name
                ));
            }
        }
    }
    Ok(())
}

/// Logs a pre-formatted warning under the `search` target without its `WARN: ` prefix.
pub(super) fn warn_search(warning: &str) {
    log::warn!(target: "search", "{}", warning.strip_prefix("WARN: ").unwrap_or(warning));
}

const ARTEFACT_MASSES: [f64; 4] = [0.984016, 15.994915, 43.005814, 14.015650];

pub(super) fn warn_restricted_artefacts(aa: &model::AminoAcidSet, variants_on: bool) {
    if !variants_on {
        return;
    }
    for m in aa.distinct_mods() {
        if m.annotated_site_mass.is_some()
            && ARTEFACT_MASSES
                .iter()
                .any(|a| (m.mass_delta - a).abs() <= model::protein::SITE_MASS_TOLERANCE)
        {
            log::warn!(target: "search",
                "{} ({:+.4} Da) is restricted to annotated sites while \
                 --uniprot-variants is on: variants of the same mass lose the \
                 competing explanation at unannotated residues.",
                m.name,
                m.mass_delta
            );
        }
    }
}

pub(super) fn check_mbr_args(cli: &Cli) -> Result<(), String> {
    if cli.spectrum.len() < 2 {
        return Err(format!(
            "--mbr transfers identifications between runs and needs two or more --spectrum inputs (got {})",
            cli.spectrum.len()
        ));
    }
    if !cli.lfq && cli.tmt.is_none() && cli.label.is_none() {
        return Err(
            "--mbr needs --lfq (label-free), --tmt (reporter ions) or --label (labelled pairs)"
                .into(),
        );
    }
    if !cli.rescore {
        return Err(
            "--mbr needs --rescore: the library ranks precursors by the rescored PSM scores".into(),
        );
    }
    if cli.tmt.is_some() {
        if cli.lfq {
            return Err(
                "--mbr transfers either label-free MS1 quantities (--lfq) or reporter ions \
                 (--tmt), not both; run them separately"
                    .into(),
            );
        }
        if cli.tmt_level.is_some_and(|level| level >= 3) {
            return Err(
                "--mbr with --tmt needs the reporter ions in the MS2 scans and does not apply \
                 to SPS-MS3 reporters (--tmt-level 3)"
                    .into(),
            );
        }
        return Ok(());
    }
    crate::quant::evidence_params(cli.lfq_tol)?;
    Ok(())
}

pub(super) fn deuterated_tag_warning(
    plex: Option<quant::Plex>,
    precursor_tol: model::Tolerance,
) -> Option<String> {
    use model::Tolerance;
    let plex = plex.filter(|p| p.has_deuterated_channels())?;
    let shift = 3.0 * quant::isobaric::DEUTERATED_TAG_SHIFT_DA;
    if precursor_tol.as_da(1000.0) >= shift {
        return None;
    }
    let tol = match precursor_tol {
        Tolerance::Ppm(v) => format!("{v}ppm"),
        Tolerance::Da(v) => format!("{v}da"),
    };
    Some(format!(
        "WARN: --tmt {}: each deuterated TMTpro tag is {:.1} mDa heavier than the TMTpro mass \
         (304.2071 Da), so a 1000 Da peptide with three of them sits {:.1} ppm above its \
         candidate, outside --precursor-tol {tol}. Widen it to 10ppm or more, or the \
         deuterated channels' precursors are missed.",
        plex.name(),
        quant::isobaric::DEUTERATED_TAG_SHIFT_DA * 1e3,
        shift / 1000.0 * 1e6,
    ))
}
