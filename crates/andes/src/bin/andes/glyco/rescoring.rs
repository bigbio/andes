//! Rescoring a glycopeptide search: Percolator on the `.glyco.pin` and the table of the
//! glycopeptide PSMs it accepts.

use std::collections::HashMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

use output::PercolatorPsm;

use crate::cli::Cli;

/// `<base>.glyco.q<fdr>.tsv` beside `<base>.glyco.pin`.
fn accepted_path(pin: &Path, fdr: f64) -> PathBuf {
    pin.with_extension(format!("q{}.tsv", fdr.to_string().replace('.', "p")))
}

/// The rescored PSMs of a glycopeptide search by SpecId.
#[derive(Default)]
pub(crate) struct Rescored {
    pub(crate) targets: HashMap<String, PercolatorPsm>,
    pub(crate) decoys: HashMap<String, PercolatorPsm>,
}

/// Whether `pin` holds a row below its header.
fn has_rows(pin: &Path) -> std::io::Result<bool> {
    let mut rows = std::io::BufReader::new(std::fs::File::open(pin)?).lines();
    rows.next().transpose()?;
    rows.next().transpose().map(|row| row.is_some())
}

/// Rescores `pin` in process and writes its target PSMs at `--psm-fdr`; returns every rescored
/// PSM. A PIN without PSMs gives an empty table and a warning. It trains at 5 %: a glycopeptide
/// search has too few positives at 1 % for a stable fit.
pub(super) fn rescore(cli: &Cli, pin: &Path) -> Result<Rescored, String> {
    let fdr = cli.psm_fdr();
    let path = accepted_path(pin, fdr);
    if !has_rows(pin).map_err(|e| format!("reading {}: {e}", pin.display()))? {
        log::warn!(
            target: "glyco",
            "no glycopeptide was found, so there is nothing to rescore: {} holds no PSMs",
            path.display()
        );
        output::percolator::clear_results(pin)
            .map_err(|e| format!("removing the earlier results of {}: {e}", pin.display()))?;
        crate::search::write_filtered_tsv(&path, &[], None, None)
            .map_err(|e| crate::search::unwritten(&path, e))?;
        return Ok(Rescored::default());
    }
    let scratch = crate::cli::dir_or_output_dir(cli.temp_dir.as_deref(), pin);
    let memory = crate::search::engine_memory(cli, &scratch).map_err(|e| e.to_string())?;
    log::info!(
        target: "glyco",
        "Percolator backend = {}",
        output::describe_engine(&memory)
    );
    let mut args = Vec::new();
    crate::dia::default_train_fdr(&mut args);
    let extra = output::percolator_args_with_threads(&args, cli.threads);
    let (targets, _) = output::run_percolator_with_decoys(&memory, pin, &extra, output::QGroups::Run)
        .map_err(|e| format!("rescoring {}: {e}", pin.display()))?;
    let decoy_path = output::decoy_results_path(pin);
    let decoys = std::fs::read_to_string(&decoy_path)
        .map_err(|e| format!("{}: {e}", decoy_path.display()))?;
    let decoys =
        output::parse_psm_results(&decoys).map_err(|e| format!("{}: {e}", decoy_path.display()))?;

    let mut accepted: Vec<&PercolatorPsm> = targets.values().filter(|p| p.q_value <= fdr).collect();
    accepted.sort_by(|a, b| a.report_cmp(b));
    crate::search::write_filtered_tsv(&path, &accepted, None, None)
        .map_err(|e| crate::search::unwritten(&path, e))?;
    log::info!(
        target: "glyco",
        "Wrote glycopeptide PSMs: {} ({} at q<={fdr})",
        path.display(),
        accepted.len()
    );
    Ok(Rescored { targets, decoys })
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;
    use std::fmt::Write;

    #[derive(Parser)]
    struct Wrap {
        #[command(flatten)]
        args: Cli,
    }

    /// 600 target PSMs, of which the first 300 score far above the 300 decoys.
    fn separable_pin() -> String {
        let mut pin = String::from("SpecId\tLabel\tScanNr\tExpMass\tf1\tf2\tPeptide\tProteins\n");
        for i in 0..900_usize {
            let noise = (i * 7919 % 1000) as f64 / 1000.0;
            let score = if i < 300 { 8.0 + noise } else { noise };
            let (label, name) = if i < 600 { (1, "P") } else { (-1, "XXX_P") };
            let _ = writeln!(
                pin,
                "s{i}\t{label}\t{i}\t1000\t{score}\t{}\tK.PEPNGS{i}K.R\t{name}{i}",
                (i * 104_729 % 997) as f64 / 997.0
            );
        }
        pin
    }

    #[test]
    fn the_table_holds_the_target_psms_at_the_psm_fdr() {
        let dir = tempfile::tempdir().unwrap();
        let pin = dir.path().join("run.glyco.pin");
        std::fs::write(&pin, separable_pin()).unwrap();
        let cli = Wrap::try_parse_from(["andes", "--glyco", "--rescore", "--threads", "2"])
            .unwrap_or_else(|e| panic!("{e}"))
            .args;

        let rescored = rescore(&cli, &pin).unwrap();
        assert_eq!(rescored.targets.len(), 600);
        let decoys = &rescored.decoys;
        assert_eq!(decoys.len(), 300);
        assert!(decoys
            .values()
            .all(|p| p.psm_id[1..].parse::<usize>().is_ok_and(|i| i >= 600)));
        assert!(decoys.values().filter(|p| p.q_value <= 0.01).count() <= 4);

        let table = std::fs::read_to_string(dir.path().join("run.glyco.q0p01.tsv")).unwrap();
        let ids: Vec<usize> = table
            .lines()
            .skip(1)
            .map(|l| l.split('\t').next().unwrap()[1..].parse().unwrap())
            .collect();
        assert!(ids.iter().all(|&i| i < 600), "a decoy is in the table");
        assert_eq!(ids.iter().filter(|&&i| i < 300).count(), 300);
        assert!(ids.len() <= 304, "{} PSMs at 1 %", ids.len());
        let at_cut = rescored.targets.values().filter(|p| p.q_value <= 0.01);
        assert_eq!(ids.len(), at_cut.count());
    }

    #[test]
    fn a_pin_without_psms_rescores_to_an_empty_table() {
        let dir = tempfile::tempdir().unwrap();
        let pin = dir.path().join("run.glyco.pin");
        let header = separable_pin().lines().next().unwrap().to_string();
        std::fs::write(&pin, header + "\n").unwrap();
        let table = dir.path().join("run.glyco.q0p01.tsv");
        std::fs::write(&table, "of an earlier run\n").unwrap();
        let earlier = ["target.psms", "decoy.psms", "weights"]
            .map(|kind| dir.path().join(format!("run.glyco.percolator.{kind}.txt")));
        for path in &earlier {
            std::fs::write(path, "of an earlier run\n").unwrap();
        }
        let cli = Wrap::try_parse_from(["andes", "--glyco", "--rescore", "--threads", "2"])
            .unwrap_or_else(|e| panic!("{e}"))
            .args;

        let rescored = rescore(&cli, &pin).unwrap();
        assert!(rescored.targets.is_empty() && rescored.decoys.is_empty());
        let table = std::fs::read_to_string(&table).unwrap();
        assert_eq!(table.lines().count(), 1, "{table}");
        assert!(table.starts_with("PSMId\t"), "{table}");
        for path in &earlier {
            assert!(!path.exists(), "{}", path.display());
        }
    }

    #[test]
    fn the_accepted_table_sits_beside_the_pin_and_names_its_cut() {
        assert_eq!(
            accepted_path(Path::new("/d/run.glyco.pin"), 0.01),
            PathBuf::from("/d/run.glyco.q0p01.tsv")
        );
    }
}
