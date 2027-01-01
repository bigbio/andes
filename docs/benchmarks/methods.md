# Benchmark methods

## Verdicts

Every compared measure carries a verdict for andes against each other tool, set by one rule. The
ratio is the worse value over the better one, in the direction of the metric (more PSMs or
precursors is better; less error, CV, false calls, time or memory is better).

| verdict | ratio between andes and the other tool |
|---|---|
| 🟢 well ahead / 🔴 well behind | 1.5x or more |
| 🟢 ahead / 🔴 behind | 1.1x up to 1.5x |
| 🟡 on par | under 1.1x, or the other value lies inside andes's seed or draw range, or both are counts below 10 |
| ⚪ not compared / not tested | no other tool measured, no common denominator, or no decision was made |

- **Ranges and noise.** A range over seeds, draws, runs or sets is judged at its end nearest the
  other tool, so a verdict holds for the whole range. A single run (marked ¹) has no measured
  spread; the 1.1x floor is wider than the andes seed spread of PSM counts (under 1.2%), so a gap
  under 10% is never called a lead or a loss.
- **Shares of a reference** (glyco spectra confirmed): the ratio is 100% over the confirmed share.
- **Rates with 95% intervals** (TMT match between runs): 🟡 on par when the intervals overlap,
  otherwise ahead or behind; no "well".
- **Error control** (entrapment-estimated FDP at nominal 1%; a reading is one database or draw with one
  Percolator seed): 🟢 on target when every reading is at or below 1.1%, 🟡 near nominal when the range crosses 1.1%, 🔴 above nominal when every reading
  is above it. Natural entrapments with hits on conserved homologs are context (⚪), not a reading.
- Several sets or tools in one row get one verdict each. Caveats (depth at which an error is
  measured, opt-in modes, unmatched settings) go in the note and do not change the verdict.

## Error level of every comparison

Protein counts, and any comparison between tools that reports proteins or quantities, use 1% protein FDR
after protein inference for every tool, on top of 1% PSM FDR. For andes, and for Comet, that is
`andes inference` on one Percolator result over all runs of the set (timsTOF, whose counts are given per
run: one result per run): parsimony groups, picked competition
of target and decoy groups, and `global_qvalue ≤ 0.01`. MaxQuant, FragPipe and quantms apply their
own 1% protein filter. PSM and peptide counts "at `q ≤ 0.01`" are before the protein cut; the cut
removes 0.5–2.5% of andes's PSMs on the benchmark sets and 1.0–2.9% of Comet's. Sets not yet at this level are
listed in [Known gaps](gaps.md).

## Measurement conditions

Identification counts and error rates (glyco excepted) and the ProteoBench rows were measured on
2026-12-27 at `42142e22`; their protein groups and all Comet identification counts on 2026-12-28, the groups of both engines with `andes inference` of
`42142e22`; other label-free quantification rows on 2026-11-05 at `09e1c00d`, TMT rows at
`0cfa03cc`, the TMT groups against FragPipe and TMT match between runs at `00aadab8` (2026-12-29), the TMT known ratios on the merge of
#740 (`36a4e2ef`) and #745 (`bfe02b51`) on 2026-12-31. A row says so when it differs. andes wall time and memory of Astral, TMT and phospho come
from the benchmark VM (8 threads) at `2051616b` (2026-10-23), those of UPS1 and timsTOF from a cluster
node at `2ee76dd6` (2026-11-07 and 2026-11-09); they were not re-measured. PSM counts of Astral, TMT
and phospho use the plain databases the Comet rows used. entrapment-estimated FDP and all other
rows come from a cluster node (8 threads) with an entrapment component added to the database
(rules under [Method notes](#method-notes)). Percolator 3.7.1 `-Y --num-threads 8`, seeds 42, 1 and 2 unless a setup
line says otherwise. "At an entrapment-estimated FDP of 1%" means the deepest score-sorted list whose
entrapment-estimated FDP stays at or below 1%. "Peptides" are rows of Percolator's peptide-level list;
"peptide sequences" are the distinct unmodified sequences of the accepted PSMs. T/E depends on the
digest: values quoted here are for 2 missed cleavages unless a row says otherwise.

## Method notes

- **Entrapment-estimated FDP by entrapment.** FDP = (entrapment hits / accepted) × (1 + T/E), with T/E the ratio of
  searchable target to entrapment peptides, measured for each database. A PSM is an entrapment hit
  only when all its proteins are entrapment and its peptide, with I folded to L, occurs in no target
  protein. `entrap_common.py` holds this rule for `run.sh`, `build_databases.sh` and the glyco
  evaluators. A natural entrapment (a foreign proteome) can be contaminated by conserved homologs;
  the shuffle is the primary reading.
- **Scope of the (1 + T/E) estimator.** It assumes a wrong match can land on any peptide of the real
  database in proportion to its share of the searchable peptides. That holds for PSMs and peptides,
  where a wrong match to a present protein's peptide is still wrong. It does not hold for protein
  groups: a wrong match to a peptide of a present protein is absorbed into that protein's group and
  is never a false group, so the real-database half of the false groups is smaller than
  N_entrapment × T/E and the estimate is an upper bound. Measured on 33 runs with peptide-shuffle
  entrapment (UPS1, four plasma timsTOF runs, Astral and phospho, three draws each), estimated
  false hits divided by decoy hits at the same cut: PSMs 1.08 (q ≤ 0.01) and 1.06 (q ≤ 0.05),
  peptides 1.06 and 1.06, picked protein groups 1.26 and 1.28 (entrapment-estimated FDP read 1.24% and 6.39%).
  Within the entrapment families picked competition is symmetric (622 entrapment target groups
  against 608 decoy groups of entrapment families at q ≤ 0.01; 3,564 against 3,384 at 0.05), and
  taking the false groups of the real database from the observed decoy groups of real families
  gives 1.00% and 5.2%. So protein-group FDP figures from the (1 + T/E) estimator are upper bounds
  (about 1.25 times the decoy-based value on these sets); PSM- and peptide-level figures are
  unbiased within about 6%. The two groups-level rows of DOCS.md (protein inference) and the
  protein-group figure of the website are upper bounds; the larger the share of the real proteome
  that is present (a small database such as UPS1 in yeast), the larger the excess.
- **Paired estimator for protein groups.** Peptide-level shuffles give every sample protein an entrapment
  partner, so the FDP of a list is estimated from the pairs (Wen et al., Nat. Methods 2025):
  (N_E + N(E ≥ s > T) + 2 × N(E > T ≥ s)) / N, with N groups accepted at score s, N_E of them entrapment, and
  the last two counts the accepted entrapment groups whose sample partner T scores below s, or passes but scores
  lower. It needs no T/E and is the figure given for protein groups; the (1 + T/E) value was
  higher on every benchmark list. [`paired_fdp.py`](paired_fdp.py) computes it. Natural and foreign entrapments have no pairs and give no group FDP.
- **Entrapment designs.** Peptide-level shuffles ([`build_shuffled_entrap.py`](build_shuffled_entrap.py);
  each tryptic peptide shuffled with its C-terminal residue fixed, after Wen et al., Nat. Methods
  2025) give every entrapment peptide a target of the same composition and mass. Three realisations
  (seeds 1, 2, 3) for Astral, phospho and glyco; one for UPS1, TMT, TKO and timsTOF. The earlier
  whole-protein shuffle left 89.6% of entrapment peptides on the HYE database without a
  same-composition target, and read 0.81% on Astral where peptide-level databases read 0.92–1.02% and
  *Arabidopsis* (T/E 2.228 at 1 missed cleavage) 0.99% (#225); on phospho it agreed (1.05% against 0.95–1.04%). FDPs marked
  "whole-protein shuffle" may read low.
- **Conserved-protein filter.** An `ENTRAP_` protein is conserved when its best local alignment
  (BLOSUM62, gap open 11, extend 1, against target proteins preselected by shared 4-mers) covers at
  least 60% of it at 40% identity or more. For UPS1, 269 of 4,531 *E. coli* proteins qualify (719 at
  30% / 50%; 23 at 60% / 60%); the cut was fixed in advance. Hit counts were not re-run at the other
  cuts; T/E without those proteins is 2.872 at 30% / 50% and 2.456 at 60% / 60%.
- **Percolator.** Version 3.7.1, `--seed 42 -Y`, for every engine on the same host. Each engine makes its own
  decoys from the same FASTA: andes permuted (`XXX_`), Comet reversed (`DECOY_`, its internal search),
  FragPipe reversed (`rev_`). A difference in error rate between engines can therefore come partly from
  the decoys. The q-value has a floor of 1 / (number of top targets), so small or sparse
  runs return few identifications at 1%; pool glyco fractions for this reason.
- **ProteoBench terms.** "Min runs" is the number of the six runs in which a precursor
  (peptidoform and charge) must be quantified. Epsilon is the measured log2 A/B ratio minus the
  expected one; the headline is its median absolute value. CV is the median within-condition
  coefficient of variation, averaged over the two conditions. A transfer q-value scores the peak a
  precursor is matched to in a run where it was not identified; it is not an identification FDR.
- **Truth-design evaluation.** Every tool's table is reduced to raw precursor-by-run intensities, then:
  per-run median normalisation over precursors quantified in all runs, Tukey median polish per
  protein, proteins with ≥ 2 precursors tested with a moderated t, Benjamini–Hochberg 5% per
  condition pair. A true positive is a significant protein of a changing species with the expected
  sign; a false call is a significant protein of a constant species (yeast in UPS1 sets, human in the
  mixtures) or one of a changing species with the wrong sign. DE is scored on the common-tested family
  (rows that andes, MaxQuant and FragPipe all test; PXD030780: andes and FragPipe). Earlier versions
  tested each arm on its own proteins (4,699 against MaxQuant's 4,312 on QE) and counted wrong-sign
  calls as true positives; both are corrected. normalisation and roll-up are the same code for all
  tools. Accuracy is scored on cells every listed tool identifies, against the replicate-based
  expectation. UPS1 detection counts a precursor at a level when one value is within 2x of its own
  high-level reference.
- **Absence classes.** For a precursor, d is the median log2 intensity over runs that contain yeast
  minus that over human-only runs, normalised on human proteins. It is *enriched* when d exceeds a
  boundary learned from human control precursors by the number of human-only runs the precursor is
  seen in (6.67, 5.62, 3.94, 1.07 log2 for 1, 2–4, 5–9, 10 or more runs), *not specific* otherwise,
  *only absent* when seen in human-only runs only, and *no reference* when andes's table of every row
  (2,892,797 rows) lacks it. Enriched-only is a lower bound of species-specific errors.
- **Masked wrong-peak rate** (results in [ADDITIONAL_BENCHMARKS.md](ADDITIONAL_BENCHMARKS.md#masked-wrong-peak-rate-andes-only)). 5% of identified precursor-run pairs are removed from the library,
  quantified again as transfers, and counted when the apex lies further from the original apex than
  that fit's peak width, at `quant_q ≤ 0.01`.
- **TMT known ratios.** [`tmt_ratios.py`](tmt_ratios.py) reads the protein table that each tool writes itself (for andes the
  mokume table made from its feature file). FragPipe's table has one row per gene, so the gene is the unit for every tool: an
  accession takes the gene name of its database entry, and of several rows of one gene the one with the most values stands for
  it, of equals the most intense. The scorer centres all tables the same way: each protein on its own mean, each channel on the
  median of the background species. The *ratio error* of a changed protein is the root mean square difference between its
  measured and true log2 values over the scored channels; two tools are compared by the median error on the changed proteins
  both quantify. *Changed proteins found* counts the changed proteins whose shift passes the cut at which 1, 2, 3, 4 and 5% of the
  background proteins pass (mean of the five). The percentage refers to the background proteins that any of the tools reports
  for the acquisition, not to the tool's own, so every tool is allowed the same number of false changes, set on the data and
  not by its own test. A *protein value* is a protein with a value at every amount of the set (PXD036799: a protein in one plex).
  *Share of the true ratio kept* is the median slope of measured on true log2 values; under 1 is ratio compression. Ratios
  andes / tool are geometric means over five andes decoy seeds and carry a 95% interval from 1,000 resamplings of proteins; the
  verdict follows the seed range. The true amounts of every channel are in
  [`configs/tmt_ratios.json`](configs/tmt_ratios.json).
- **TMT knockout layout.** MET6 (P05694) is knocked out in 126–128N, HIS4 (P00815) in 128C–130N and
  URA2 (P07259) in 130C–132N; 132C–134N is the parental strain. For each PSM of those proteins, divide
  the mean of its knockout channels by the mean of the other channels in `<stem>.tmt.parquet` (rows
  with `purity ≥ 0.7`), report the median over the rows with a reporter signal above 0, and
  repeat on PSMs with `purity ≥ 0.9`. No scan has to be looked up in the mzML: andes writes no row for a
  scan whose stated scan window (not its precursor isolation window) does not cover all reporter ions.
  The MBR evaluation reads `run.tmt.parquet` (`evidence_type`,
  `quant_q`, `accepted`, channel columns).
- **TMT background CV.** On the rows of `<stem>.tmt.parquet` with `purity ≥ 0.7` and a reporter
  signal above 0, knockout proteins included, divide each channel by its median over the rows (values
  above 0) relative to the mean of these medians. For each PSM of no knockout
  protein, divide the standard deviation over the 16 channels (over n) by their mean, and report the
  median over these PSMs. For the values with `--tmt-unmix on`, do the same with the `unmix_`
  channels; the knockout ratios given next to a background CV use these scaled channels too.
- **Comparisons.** Identification comparisons are runs on the same host with matched parameters and the
  same rescoring; ProteoBench comparisons are public leaderboard submissions. Wall times compare only
  within one host and session; counts are portable.
