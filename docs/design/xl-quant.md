# Design: label-free quantification of non-cleavable cross-links

Status: P0 to P3 are implemented (`--xl --lfq`, `--mbr`), and of P4 the residue-pair matrix
of site-resolved quantities. §5a lists what was built, where it departs from the plan below
and what the data showed. The roll-up, statistics and export of D6 to D8 are open.

Decided: label-free MS1 quantification with match-between-runs comes first. Isotope-labelled
linkers, TMT and DIA come later (§7).

This page is the plan the implementation PRs refer to. Each PR records its measurements in
its own description.

## 1. Goal

Quantify cross-links made with non-cleavable linkers (DSS/BS3, BS2G, EGS, sulfo-SDA,
EDC/DMTMM, PhoX, …) across runs and conditions. Report quantities and changes at four
levels: cross-link precursor, cross-linked peptide pair, residue pair and protein pair (PPI).

Error is controlled at every step:

- the identification FDR of each level;
- a measured false-transfer rate for match-between-runs;
- the false-discovery proportion (FDP) of differential calls.

MS1 quantification does not depend on how the linker fragments, so cleavable linkers get the
same label-free path.

## 2. Where andes stood

This section describes the code before P0; §5a describes what was built and how it differs
from §4.

### Cross-link search

Code: `crates/xl`, `crates/search/src/crosslinks.rs`, `crates/andes/src/bin/andes/xl.rs` and
`xl/`.

- **Search.** Non-cleavable linkers are searched by open-mass retrieval on a second fragment
  index. The partner peptide is found by the remaining precursor mass, at isotope offsets
  0..2.
- **FDR.** Target-target, target-decoy and decoy-decoy counts, split into intra, inter and
  homotypic links and computed per level (`crates/xl/src/fdr.rs`, `rollup.rs`). This is the
  xiFDR scheme. Residue pairs and protein pairs are rolled up by maximum score. Protein-pair
  q-values exist for inter links only.
- **Missing for quantification.** A cross-link spectrum match (`Csm`, `XlSpectrumResult` in
  `crates/search/src/crosslinks.rs`) carries:
  - no retention time;
  - no precursor m/z, only the neutral mass, the charge and the isotope offset;
  - no elemental composition.

  `Crosslinker` keeps only the intact mass, although `resources/crosslinkers.yaml` has the
  compositions.
- **Linear search skipped.** `--xl` runs without the linear search
  (`crates/andes/src/bin/andes/search/files.rs`, `search/finish.rs`).
- **Quant flags rejected.** `--xl` rejects `--lfq`, `--mbr`, `--quant-dir`, `--tmt` and
  `--label` (`crates/andes/src/bin/andes/search/resolve/checks.rs`).
- **Cohort.** Cross-link runs get only the `xl-fdr` stage, and their quantification setting
  is cleared (`crates/andes/src/bin/andes/cohort.rs`). Outside the isobaric `RunDesign`
  there is no notion of sample or condition.

### Quantification stack

`crates/quant` works on any precursor; nothing in it assumes a linear peptide:

- `LfqTarget` (`lfq.rs`) holds a monoisotopic m/z, a charge, an anchor retention time and an
  isotope envelope.
- `evidence.rs` measures with a Gaussian template, with M−1 and interference checks.
- `align.rs` fits a monotone piecewise-linear alignment.
- `decoys.rs` makes the transfer decoy probes: mass shift, retention-time shift and random
  retention time. The binary scores transfers with a bagged gradient-boosted model and
  k-decoy q-values (`crates/andes/src/bin/andes/transfers.rs`).
- `claims.rs` detects a peak claimed by another precursor; `normalize.rs` normalises
  RT-locally.

The linear-peptide assumptions live in the binary: peptidoform keys, the Percolator join and
the b/y ladders used for MS2 support. Glyco quantification
(`crates/andes/src/bin/andes/glyco/quantities.rs` and `quantities/`) already reuses
`quant::lfq` for a precursor that is not a linear peptide, with its own targets, transfers and
tables. It is the template to follow.

Gaps:

- `quant::formula::Formula` has C, H, N, O and S only. PhoX/DSPP (phosphorus) cannot be
  modelled.
- Protein roll-up is total intensity or Top3. There is no MaxLFQ and no differential testing
  in Rust.

DOCS.md §10 leaves normalisation, roll-up and statistics to quantms/MSstats. Those tools have
no notion of residue pairs or protein pairs, so cross-link roll-up has to live in andes. Glyco's
site and protein tables are the same kind of exception.

## 3. The tools to compete with

| Workflow | Licence | Quantification | Transfer error control | Roll-up | Statistics |
|---|---|---|---|---|---|
| xiSEARCH + xiFDR, then Skyline (MS1 filtering) | Apache-2.0 | label-free MS1, d0/d4 | none; peak boundaries corrected by hand | by hand or spreadsheet | none |
| xiSEARCH or MS Annika, then Spectronaut (DIA) | commercial quantifier | DIA MS1/MS2 | Spectronaut q-values; cross-link decoys and entrapment in Birklbauer et al., bioRxiv 2026 | residue pair by top-N or mean | ANOVA + Benjamini-Hochberg |
| xTract (xQuest/xProphet) | open Perl, unmaintained | label-free, DSS-d0/d12 | mProphet decoy peak groups | sum per cross-link | t-test + Benjamini-Hochberg |
| MaxQuant 1.5.4 quantification-only mode | free, closed | BS3-d0/d4 only, no match-between-runs | none | median per residue pair | none |
| MS Annika 3 + apQuant (Proteome Discoverer) | freeware, closed | label-free MS1 | not documented | spectrum match, residue pair | Proteome Discoverer |
| MaxLynx | free, closed | none: identification only | — | — | — |
| OpenPepXL (OpenMS) | BSD-3 | none (OpenPepXLLF was removed in OpenMS 3.5) | — | — | — |
| iqPIR | BSD-3 | isobaric; cleavable PIR linkers only | identification FDR only | cross-link and protein pair, monolink-normalised | t-test, Bonferroni |

Sources:

- Skyline: its documentation of cross-linked peptide support (skyline.ms).
- DIA cross-link quantification: Müller et al., Mol Cell Proteomics 2019; Birklbauer et al.,
  bioRxiv 2026.
- xTract: Walzthoeni et al., Nat Methods 2015.
- MaxQuant mode: Chen et al., Mol Cell Proteomics 2016.
- MaxLynx: Yılmaz et al., Anal Chem 2022.
- iqPIR: Chavez et al., Anal Chem 2021.

Full references are in §9.

What follows:

1. **No open tool does the whole job.** None identifies, quantifies, transfers between runs
   with a controlled error, rolls up to protein pairs and tests for differences in one run.
2. **Transfer error is unmeasured.** No cross-link match-between-runs false-transfer rate, and
   no FDP for differential cross-links, has been published. andes already controls transfer
   error for linear peptides in the manner of IonQuant (Yu et al., Mol Cell Proteomics 2021).
   Measuring and controlling both for cross-links is the clearest way to come out ahead.
3. **Abundance and interaction change are not separated.** Only iqPIR separates
   protein-abundance change from cross-link change, by monolink normalisation and with its
   own cleavable linkers. andes can do it label-free from the linear peptides of the same
   runs.

## 4. Design (label-free)

### D1. Linear co-search in quantified cross-link runs

When quantification is on, an `--xl` run also searches the same spectra for linear and
monolinked peptides. The path exists already for `--xl-linear-only`. The co-search provides:

- **Alignment anchors.** Thousands of them, where cross-links alone give hundreds.
- **Normalisation** from the same injection.
- **Protein abundances** for D7.
- **Linear precursors in the claims library**, so a cross-link envelope that sits on a
  co-eluting linear peptide's isotopes is detected (D4).

Its cost relative to the cross-link search is measured in P0. The cross-link search's own
time and memory are not documented today.

### D2. Precursor identity

A cross-link precursor is keyed by
`(linker, α peptidoform, α site, β peptidoform, β site, charge)`, in a canonical order.

- **Site isomers.** Two link sites on one peptide pair give isobaric precursors.
  - **When they co-elute, MS1 measures their sum.** No identification of one of them, however
    well localised and however small its q-value, makes that sum a quantity of one site.
  - Example: site A stays at 100 in both conditions while site B goes from 100 to 900. The
    shared precursor goes from 200 to 1000, a five-fold change that is true of neither site.
    A `site_ambiguous` flag on a value attributed to A does not prevent the false call.
- **Site-isomer group.** Such a precursor is quantified as its own entity: the key
  `(linker, α peptidoform, β peptidoform, charge)` and the set of residue pairs it may stand
  for. Its quantity is never assigned to one of those residue pairs.
- **When a precursor is site-resolved.** Only when both of the following hold:
  - each peptide has one linkable residue, or every identification of the feature localises
    the same site by a decisive site margin (below);
  - no identification of another site of the same peptide pair falls inside the feature.

  Otherwise it is a site-isomer group.
- **Site margin.** The score of a peptide's best link site minus the score of its
  second-best site, for the same spectrum.
  - andes does not keep it today. `score_peptide` (`crates/search/src/crosslinks.rs`) scores
    every site of a peptide and keeps only the best one.
  - The existing `gap_next` is not this margin: it is the gap to the best hit with a
    different peptide sequence, so two sites of one peptide never enter it.
  - P1 adds the margin to `PeptideHit` (the scores are already computed) and to the
    spectrum-match table.
  - The margin that counts as decisive is an algorithm constant, set on the peptide-library
    datasets, whose designated link residues give the true site.
- **Identification of a group.** A group claims the peptide pair, not a site. It is admitted
  when at least one of its candidate residue pairs passes `--xl-fdr`. That controls the error
  rate of residue pairs, not of groups: the smallest of several q-values is not a q-value of
  the group, and grouping can raise the error proportion (100 correct residue pairs in one
  group and one wrong one in another are 1 % of the residue pairs but half of the groups).
  The quantified unit is the residue pair of a site-resolved group, at the residue-pair
  error rate; no error rate of groups is claimed.
- **Measured in the reference.** In the published Skyline HSA document, 64 of the 638
  precursors belong to 32 site-isomer sets. For 60 of them, the peak overlaps the peak of
  another site of the set in at least one run (`xlq.published`, in
  `docs/benchmarks/results/xl_quant_hsa_dilution_published.json`).
- **Conflicts between runs.** When runs assign one precursor to different peptide pairs, the
  best-scoring assignment wins, and the conflicts are counted in the log.

### D3. Theoretical envelope

- **Formula.** α formula + β formula + the linker composition from `crosslinkers.yaml`. The
  composition is kept on `Crosslinker`, and `Formula` gains phosphorus.
- **Consistency test.** A chemistry test checks that every reagent's composition mass equals
  the intact mass the search uses.
- **Number of isotopes** is chosen by envelope coverage, as glyco does (4 to 14 isotopes
  covering 95 %). A fixed four is not enough for 3–6 kDa precursors at charge 3 to 7.
- **Monoisotope checks.** `min_mono_share` of `LfqParams` (0.3) is relative to the
  theoretical share of the monoisotopic peak, so it would still apply; it is not used,
  because at these masses that peak holds a few percent of the envelope and its area is
  noise in a weak feature. A wrong monoisotope shows in the cosine over all traced isotopes.
- **m/z used.** The search accepts isotope offsets 0..2, so quantification uses the
  theoretical monoisotopic m/z, never the reported precursor m/z.

### D4. Per-run measurement

- **Targets.** Every accepted cross-link precursor, measured with `lfq::quantify_at` or the
  `evidence.rs` measurement and the D3 envelope.
- **Per-run q-values.** Each run has its own decoys (m/z-shifted traces) and picked
  target-decoy q-values. As implemented, the runs of one sample compete together (see
  per-sample q-values below).
- **Interference.** Linear and cross-link precursors form one library for `claims.rs`.
- **Site isomers.** Isobaric site isomers of one peptide pair whose retention-time windows
  overlap are claims on one feature. `claims.rs` gives them one shared measurement, which
  becomes the quantity of their site-isomer group (D2), and no measurement per site.

### D5. Match between runs

- **Library.** The cross-link precursors whose residue pair passes the identification
  threshold, on the pooled cohort q-values, each with a consensus retention time.
  Site-isomer groups enter by the rule of D2.
- **Alignment.** `align.rs` on the joint anchors (linear and cross-link). Cross-links follow
  the maps the linear peptides define.
- **Transfers.**
  - Measurement: `decoys.rs` probes and the `evidence.rs` measurement with the cross-link
    envelope.
  - Model: the transfer model is trained together with the linear transfers.
  - q-values: stratified by precursor class (cross-link or linear), because cross-link
    precursors are a different population, of higher charge and lower intensity.
  - Fallback: once a run has enough decoys, a cross-link-only competition takes over.
- **Reporting.** Transfers are reported apart from identifications and gated by
  `--quant-transfer-fdr`.

### D6. Roll-up

- **MaxLFQ.** A shared, deterministic `quant::rollup` module, after Cox et al., Mol Cell
  Proteomics 2014: pairwise median log-ratios between runs, solved by least squares. It
  rolls precursors up to residue pairs, and residue pairs up to protein pairs.
- **Top-N baseline.** A top-N value is computed too, as the residue-pair quantity of
  Müller et al. (Mol Cell Proteomics 2019), who compared N from 1 to 10. The benchmark picks
  the default between MaxLFQ and top-N, which is then an algorithm constant.
- **Residue pairs are site-specific.** A residue-pair value is rolled up from site-resolved
  precursors only.
- **Site-isomer groups.** A group keeps its own quantity at its own level. It rolls up only
  into a higher level that all its candidate residue pairs share, never into one of them:
  - **Inter-protein group:** into the protein pair, when every candidate maps to the same
    protein pair and that protein pair passes its own q-value.
  - **Intra-protein group:** into nothing. andes has no intra-protein level above the
    residue pair (protein-pair q-values exist for inter links only), so the group table is
    its last level.
  - **Candidates in different protein pairs:** into nothing.
- **Protein pairs.** A protein-pair value comes from its inter-protein residue pairs and the
  inter-protein site-isomer groups that lie entirely inside it. It carries `n_residue_pairs`, `n_groups`
  and a `heterogeneity` value, the spread of the residue-pair log-ratios. A high spread
  flags interfaces that change differently, which points to a change of conformation rather
  than of abundance.
- **What is quantified.** Only entities that pass their level's identification FDR. Every
  value records how many of its precursors were identified and how many transferred.

### D7. Abundance-aware change

Protein abundances come from the linear co-search. Each residue pair reports:

- `log2fc_xl`, `log2fc_protein_a` and `log2fc_protein_b`;
- an adjusted change:
  - intra link: `xl − A`, a change of conformation or accessibility;
  - inter link: `xl − mean(A, B)`.

Monolinks on the same lysine are an optional normaliser, as in iqPIR; the water monolink is
already searched. Site-isomer groups get the same columns at their own level, never under a
residue pair.

This adjustment is andes's own proposal, not taken from a paper. Above all the inter-link
model is a modelling choice, so the adjusted change is labelled experimental until the
benchmark designs show it helps.

### D8. Statistics and conditions

andes writes an MSstats-format table: residue pair (or protein pair) as `ProteinName`, the
cross-link precursor as `PeptideSequence`. MSstats then handles missing values and testing
unchanged. This matches DOCS.md §10.

The residue-pair export holds site-resolved precursors only. Site-isomer groups are left out
of every site-specific test, the MSstats export included, and stay in their own table (D9).
A group enters a protein-pair export only under the rule of D6. Exporting groups for testing
under their group key would be a later opt-in, never a default.

Native testing is not part of the first phases. The benchmark harness measures the FDP of
differential calls with the shared evaluation in `docs/benchmarks/quant-eval` (median polish,
moderated t-test, Benjamini-Hochberg). SDRF `factor value[...]` columns are passed through to
a `condition` column, which needs a small addition to the cohort's planned run.

### D9. Outputs

New tables are Parquet with a `TableVersion`, written atomically.

- **`<base>.xl.csms.parquet`**, the input contract of quantification, as `RunPsmRow` is for
  linear peptides. Columns: run, scan, `rt_s`, the precursor m/z after the MS1 snap, charge,
  isotope offset, theoretical m/z, the keys, and the spectrum-match, residue-pair and
  protein-pair q-values.
- **`<base>.xl.features.parquet`**, one row per precursor and run. Columns: evidence
  (`identified` or `transfer_ms1`), apex, area, `quantity_normalized`, envelope cosine,
  feature q-value, `quant_q`, `site_resolved`, and the site-isomer group key when not
  resolved.
- **`<base>.xl.residue_pairs.quant.parquet`** and **`<base>.xl.ppi.quant.parquet`**, long
  format. Columns: entity, run, condition, quantity (MaxLFQ and top-N), `n_precursors`,
  `n_identified`, `n_transferred`, the protein log2 fold changes and the adjusted change.
  Residue pairs come from site-resolved precursors only.
- **`<base>.xl.site_groups.quant.parquet`**, the site-isomer groups: group key, candidate
  residue pairs, run, condition, quantity and the same counts.
- **Wide TSV matrices**, as glyco's `.matrix.tsv` already does, and `<base>.xl.msstats.csv`.
- **A `statistics.log` section:**
  - quantified counts per level, identified against transferred, share missing, CV per
    condition;
  - every inferred value (retention-time shift, tolerance), with the amount of evidence
    behind it.

### D10. Command line and cohort

- **Flags allowed with `--xl`.** `checks.rs` stops rejecting `--lfq`, `--mbr`, `--quant-dir`,
  `--quant-fdr` and `--quant-transfer-fdr`.
  - `--xl … --lfq` quantifies per run, with the linear co-search.
  - `--mbr` adds match between runs.
- **New parameter: `--xl-fdr`.** The identification threshold of the quantification library
  encodes the user's intent, so it is a parameter: residue-pair level, default 0.01, as in
  the cross-link benchmark. It is the only new flag.
- **Staged path.** The staged `andes quant` path accepts cross-link rows.
- **Cohort.** Cross-link runs get `xl-fdr`, then `xl-quant`, when their SDRF label is
  `label free sample` or the configuration turns on label-free quantification.

## 5. Phases

There is one reviewable PR per phase, and each is measured on the benchmark before merge.

| # | Change | Results changed? | Measured on |
|---|---|---|---|
| P0 | Benchmark harness in `docs/benchmarks/xl/quant`: dataset manifest, fetch, the long-table contract every tool's output is brought to, a Skyline reader, the §6 metrics, tests in CI; the published xiSEARCH + xiFDR + Skyline results scored, with their tables generated by `render.py`; wall time, CPU time and peak memory of each cross-link search in `docs/benchmarks/xl/run.py`. Still open: running the reference workflow again where its areas are not published. | no | — |
| P1 | Retention time, MS1-snapped precursor m/z, run, theoretical m/z and the site margin (D2) on spectrum matches; `.xl.csms.parquet`; linker composition on `Crosslinker`; phosphorus in `Formula`; the composition test. | no; columns added | tests |
| P2 | Linear co-search in quantified runs; per-run cross-link quantification (D3, D4); `.xl.features.parquet`; `--xl --lfq` allowed. | new outputs | replicate CV and completeness |
| P3 | Match between runs (D5): joint library and alignment, class-stratified transfer q-values, `--mbr`, the staged `andes quant` path, the cohort `xl-quant` stage. | new outputs | false-transfer rate (§6) |
| P4 | Roll-up and reporting (D6 to D9): `quant::rollup`, residue-pair, site-isomer-group and protein-pair tables, protein fold changes, MSstats export, SDRF condition, `statistics.log`, DOCS.md. The harness gains a `site_group` column and applies the same rule to every arm, the Skyline reference included. | new outputs | dilution accuracy, FDP of differential calls, the site-isomer counterexample (§6) |
| P5 | andes numbers next to the reference in the generated tables of `docs/benchmarks/xl/quant/README.md`; README row. | docs | — |

## 5a. What was built, and what the data changed

`crates/quant/src/envelope.rs` and `crates/andes/src/bin/andes/xl/quantities*` implement P1
to P3. Where they differ from §4, the measurement on the HSA dilution series decided it.

- **Elution groups carry D2.** The unit of measurement is not a precursor with sites but a
  peptide pair at one charge. The features of all matches of a peptide pair, whatever sites
  and charge they name, are grouped on the common time scale of the aligned runs; features
  of another alignment component, or of a run that is not aligned, are grouped apart. A
  group is measured once per charge and run.
  - Reason: after alignment, 30 % of the cross-run pairs of one identified precursor (with
    sites) lay more than a minute apart, and 36 of 385 precursors shared a peak with a site
    isomer in some run. One key covered several peaks and one peak had several keys.
  - Only matches with a decisive site margin vote on sites: the lead of a peptide's best
    link site over its best other site, which `PeptideHit::site_margin` keeps and the CSM
    table writes; a match below it neither confirms nor contradicts. A group is
    site-resolved when at least one of its decisive matches exists, all of them name one
    pair of sites, and no other group of the peptide pair on its time scale has more support
    for those sites (runs with a decisive match, then all runs, then the best decisive
    score); two groups with equal support both stay unresolved, and a match below the margin
    does not break the tie. Groups of two alignment components, or of a run that is not
    aligned, hold disjoint runs and do not compete. Only site-resolved groups enter a residue pair. Decisive is 4 score
    points, from the Matzinger DSSO library searched with K, S, T, Y and the N-terminus: the
    14 of 2,765 matches below it named the designated residue in 71 % of cases, those above
    it in 99 %.
  - The margin is read from the score that chooses the site, which includes the search's
    secondary-site penalty (12 points on S, T and Y for an amine-selective linker). In the
    library runs of the mixed-library design, 1,346 of 3,562 sides of target matches at 5 %
    that placed a lysine whose only other sites are S, T or Y (38 %) led by 4 to 16 points:
    the penalty, not the spectrum, made them decisive. The library's designated residues are
    lysines, so it cannot measure how often that choice is wrong; a search with lysine as
    the only site makes the same assumption without saying so.
- **Measurement.** A feature finder of its own (`quant::envelope`) instead of
  `lfq::quantify_at` or `evidence.rs`, whose four fixed isotopes hold about two thirds of a
  5 kDa envelope. It traces the isotopes of 95 % coverage, finds the peak on a pattern
  signal, integrates every feature of a run over the same width, and takes the envelope
  amplitude as the weighted median of the isotope ratios.
  - Bounds read from each feature's own half-widths made the area of a weak feature fall
    faster than its amount: the step from 0.1× to 0.3× read 1.74 log2 against 1.58 expected,
    and 1.56 with bounds of one full width at half maximum of the run's peaks.
  - A least-squares amplitude without the isotopes in excess trims on one side, so noise
    pulls it down. The weighted median gave the same level steps and a CV of 17 % instead of
    21 % at 0.1×.
  - An isotope's area is a censored (Tobit) fit of a Gaussian of the run's peak width, in
    which a scan without a centroid is an intensity below the run's detection curve. That
    curve is measured per run: the strongest isotope of an identified feature predicts the
    weak ones of its scan, and a log-normal threshold with a floor is fitted to the share
    recorded. As zeros, the unrecorded flanks made weak features read low and stretched the
    middle steps of the series by +0.27 log2 each; left out, they made noise read high. With
    the censored areas the middle steps are within 0.2 log2, and the errors against the 0.9×
    level at 0.1×, 0.3× and 0.5× fall from 0.88, 0.84 and 0.48 to about 0.45, 0.53 and 0.40.
    The isotope pattern is still checked on the recorded areas.
- **No chromatography parameter.** The peak width of a run is estimated from the
  autocorrelation of its pattern traces (3.6 to 5.7 s standard deviation over the 15 runs,
  with MS1 scans 0.4 s apart) and sets smoothing, apex prior and window. The first version
  used the linear defaults (five-point smoothing, a climb of 12 scans, ±60 s) and cut the
  peaks to 7-14 s; its median absolute error at the tenfold dilution was 1.46 log2.
- **Anchors (D1, D5).** Linear peptides are anchors only without a variable modification,
  and with the apex of the largest feature around any of their matches.
  - With every confident linear peptide and the feature at its best match, 28 % of the
    anchors of two replicate injections differed by more than 30 s after a local fit, and
    two charges of one peptide in one run by a median of 115 s. A peptide that carries the
    linker's mono-link has positional isomers of one mass, as a cross-link has.
  - Without modified peptides: 2 to 4 % outliers between replicates, 0.8 s between charges,
    6 to 9 s residual standard deviation. About 100 anchors a run remain on this sample.
  - A run with fewer than the 50 anchors of the joint fit is placed by a robust straight
    line through 10 or more anchors. On the Matzinger loading series the 10 and 25 ng runs
    had 2 and 22 identified values; unaligned, they got neither transfers nor residue-pair
    values, and placed, they hold 62 and 100.
- **Decoys (D5).** A transfer competes with the stronger of two decoys: the same envelope at a
  shifted mass (the null of an unrelated ion at the transfer's m/z, as likely as at a random
  one) and its own isotope traces read through the envelope with the shares reordered (first,
  last, second, …; the null of noise the envelope fits by chance). An identified feature
  competes with the shifted mass. Against the shifted mass alone nearly every transfer
  passed, since it rarely holds a feature; the reordered envelope alone is not exchangeable
  with an absent ion where an unrelated ion sits at the transfer's m/z, whose own isotope
  pattern fits the true envelope better (a synthetic test with such ions accepts 20 of 40
  absent transfers against it, none against the stronger of the two). The same mass at a shifted retention time, the second decoy of the linear path, finds
  real features of site isomers; with it no transfer had a q-value below 0.04.
- **Claims (D4).** One peak of an ion in a run belongs to one elution group: an
  identification before a transfer, then the higher score, then the closer apex.
  - Without the rule, 444 pairs of accepted values on the dilution series were one peak
    under two groups, each with a transfer among the two.
  - `claims.rs` of `crates/quant`, which the design names, assigns features between
    precursors of different mass; here the claimants have one mass, so the rule is its own.
- **Transfer model (D5).** The transfers are not scored by the linear transfer model. The
  score is the cube of the envelope cosine, times the retention-time prior at the apex,
  times the square root of the relative height; the picked target-decoy competition gives
  `quant_q`. The class-stratified joint model remains the plan.
- **Per-sample q-values (D4).** The competition is held within each sample: the runs of
  one SDRF `source name`, or each run alone without an SDRF. An experiment-wide competition,
  the first implementation, let the absent candidates of a run of another sample raise the
  q-values of every run: on the runs of another linker of the benchmark it accepted no
  transfer at 0.05. One competition per run fixed that, but a weak run then reached no low
  q-value on its own ((d+1)/t with few candidates); the runs of one sample share their
  cross-links, so they compete together.
- **`--xl-cohort-fdr` (D10).** A second new flag. The pair score alone accepts 109 residue
  pairs at 5 % on the 15 runs, the rescored cohort list 166, so the cohort stage has to run
  between search and quantification until it is a stage of `andes cohort`.
- **Tables (D9).** `<base>.xl.features.parquet` and `<base>.xl.residue_pairs.quant.parquet`
  are written, the second in long format with the counts of identified and transferred
  values, and its quantities again as a matrix in a TSV. The quantity of a residue pair is
  the sum over the charges of its site-resolved elution group; MaxLFQ and top-N are open.
- **Open from P1 to P3:** `.xl.csms.parquet`, linear precursors in the
  claims library, the staged `andes quant` path and the cohort `xl-quant` stage.

## 6. Benchmarks and acceptance targets

The rules are those of `docs/dev/fdr-validation.md` and
`docs/dev/benchmark-reproducibility.md`:

- several datasets, with tuning and held-out sets kept apart;
- seed ranges reported;
- full commands, versions, wall time and peak memory recorded;
- negative results kept.

| Dataset | Linker | Design | Measures | Role |
|---|---|---|---|---|
| PXD011036 | BS3 | HSA, DDA dilution at 0.1, 0.3, 0.5, 0.9 and 1×, three injections each (the seven-protein series of this project is DIA only) | ratio accuracy and compression, CV, share quantified, true positives of differential calls | tuning |
| PXD007250 | BS3 | HSA, 10 reaction and 10 injection replicates (every ratio is 1) | CV, completeness; every differential call is false | held out |
| Clasen batches (in `docs/benchmarks/xl`) | DSSO | recombinant interaction groups defined per batch | false transfers: a cross-link transferred into a run of a batch whose interaction groups do not contain its protein pair | false-transfer truth |
| Matzinger library and library in HEK (in `docs/benchmarks/xl`) | DSSO | library alone and library spiked into HEK; the HEK background carries no cross-links, so in both runs anything outside the library is false | wrong identities among transfers: transferred values whose peptide pair is not a library pair | identification errors carried by transfers |
| PXD059096 | PhoX | Cas9 dilution, Orbitrap Astral | accuracy and CV, once the data are public; needs phosphorus in `Formula` | held out |

The reference results come with the data: the authors of both HSA sets deposited their xiFDR
and Skyline outputs. Scored by the harness (`docs/benchmarks/xl/quant/README.md`):

- **PXD011036.** 90 residue pairs, each with a value in every run, but the ratios are
  compressed to a slope of 0.38. 90 % of the values come from runs without an identification
  of that precursor. With Skyline's isotope dot product of at least 0.9, the slope is 0.84 and
  54 residue pairs have values at every level.
- **PXD007250.** The published reports give median CVs of 13.8 % (injection) and 33.0 %
  (reaction). The paper reports 14 % and 32 %. The areas behind them are not published.

The two transfer designs measure different things:

- **Clasen** is the only design where real cross-links are absent from a run. It measures
  false transfers in the usual sense: a real precursor placed in a sample that lacks it. It
  would give the first measured false-transfer rate for cross-link match-between-runs.
- **Matzinger** has no real cross-link that one run contains and the other lacks. It
  measures how many transferred values carry a wrong identity, that is identification
  errors that match-between-runs spreads to other runs.

Both use cleavable linkers, but an MS1 transfer does not depend on the linker's chemistry.

No public two-proteome spike-in exists for a non-cleavable linker (for example
DSS-crosslinked *E. coli* spiked 1:1, 1:2 and 1:4 into HEK). It would be the decisive
benchmark, and it needs a wet lab.

**Site-isomer counterexample (P4 regression test and benchmark check).**

- **Setup.** Two link sites A and B of one peptide pair share a co-eluting precursor. A is at
  100 in both conditions; B goes from 100 to 900. The shared precursor reads 200 in one
  condition and 1000 in the other. The test feeds this to the roll-up and the exports, both
  as an andes unit test and as a synthetic harness table.
- **Required outcome:**
  - no residue-pair value for A or B comes from the shared precursor;
  - the group quantity (200 → 1000) appears only in the site-isomer group table;
  - neither A nor B is called changed, and the MSstats export carries no row of the group;
  - the protein-pair value includes the group when A and B are inter-protein links of one
    protein pair, and not otherwise (an intra-protein group rolls up into nothing).
- **The same check on real data.** On the peptide-library datasets the true link residues
  are known. Measured there: the share of quantified residue pairs whose site is wrong, and
  how many precursors end up in site-isomer groups.

Targets, to be measured and not promised:

- **Coverage.** At least as many quantified residue pairs as xiSEARCH + xiFDR + Skyline, at
  the same residue-pair FDR, on every dataset.
- **Precision.** Median CV no higher than the Skyline workflow on PXD007250.
- **Accuracy.** On PXD011036, a slope closer to 1 and a smaller median absolute log2 error than
  the best Skyline view at every level, on no fewer residue pairs.
- **Transfer error.** Measured false-transfer rate at or below `--quant-transfer-fdr` on the
  Clasen design, and a share of wrong identities among transfers on the Matzinger design no
  higher than among identified values. Transfers are always counted separately.
- **Differential calls.** FDP at or below the nominal 5 % on PXD007250 and on the known
  designs.

## 7. Later

- **Isotope-labelled linkers (BS3-d4, DSS-d12, BS2G-d4).**
  - Reagents: YAML entries with a ²H composition and `label_of`. A light reagent listed
    together with its label (`--xl "BS3; BS3-d4"`) is searched as two channels of one
    reagent, not as competitors.
  - Quantification: the `label/fit.rs` joint fit (`GroupProbe`, `ChannelEnvelope` with 4 or
    12 ²H). `learn_rt_shifts` learns the deuterium shift from the data.
  - Why a joint fit: with d4 the light M+4 isotope sits on the heavy monoisotope, which is
    where separate integration lost accuracy (Fischer et al., J Proteomics 2013; Chen et
    al., Mol Cell Proteomics 2016).
  - Benchmarks: PXD004107 (HSA, d0:d4 at 1:1, 1:2, 1:4) and PXD001675 (C3 against C3b,
    curated residue pairs).
- **MS2-supported transfers.** An MS2 scan at a transfer's apex scored with the cross-link
  pair scorer.
- **TMT reporters on cross-link spectra**, reusing `isobaric.rs`.
- **DIA**, with a library from cross-link identifications or predicted spectra (Prosit-XL,
  Kalhor et al., Nat Commun 2025), and the cross-link decoy design of Birklbauer et al.,
  bioRxiv 2026.

## 8. Risks

- **Alignment and normalisation anchors too sparse:** handled by the linear co-search (D1).
- **Global normalisation can be wrong.** In a pure dilution series, normalising on all
  peptides removes the signal. Raw and normalised quantities are both written, and each
  evaluation uses the one its design calls for.
- **Cross-link transfers miscalibrated** by a model trained mostly on linear transfers:
  handled by class-stratified q-values, a cross-link-only competition when there are enough
  decoys, and the measured false-transfer rate.
- **High charge and chimeric spectra** cause monoisotope errors and interference: handled by
  the coverage-based envelope, the M−1 check and joint claims.
- **Co-eluting site isomers make false site-specific changes:** handled by site-isomer
  groups that never enter a residue-pair value or test (D2, D6, D8), with the counterexample
  of §6 as a regression test.
- **Constants fitted to small benchmarks** (seven proteins, HSA): handled by keeping tuning
  and held-out sets apart.
- **Pooled cohort q-values do not control each project's share** (DOCS.md, "Crosslink FDR
  over a cohort"). The library uses pooled q-values, and that is documented.

## 9. References

- Birklbauer et al., bioRxiv 2026. A DIA-based quantitative cross-linking MS framework, with
  a four-state target/decoy library and entrapment.
  [doi:10.64898/2026.06.16.732730](https://doi.org/10.64898/2026.06.16.732730)
- Chavez et al., Anal Chem 2021. Six-plex isobaric quantitative protein interaction reporter
  (iqPIR). [doi:10.1021/acs.analchem.1c02209](https://doi.org/10.1021/acs.analchem.1c02209)
- Chen et al., Mol Cell Proteomics 2016. Quantitative cross-linking/MS with isotope-labelled
  cross-linkers and MaxQuant.
  [doi:10.1074/mcp.M115.056481](https://doi.org/10.1074/mcp.M115.056481)
- Cox et al., Mol Cell Proteomics 2014. MaxLFQ: delayed normalisation and maximal peptide
  ratio extraction. [doi:10.1074/mcp.M113.031591](https://doi.org/10.1074/mcp.M113.031591)
- Fischer et al., J Proteomics 2013. Quantitative cross-linking/MS with isotope-labelled
  cross-linkers (XiQ). [doi:10.1016/j.jprot.2013.03.005](https://doi.org/10.1016/j.jprot.2013.03.005)
- Kalhor et al., Nat Commun 2025. Prosit-XL: fragment-intensity prediction for cross-linked
  peptides.
  [doi:10.1038/s41467-025-61203-4](https://doi.org/10.1038/s41467-025-61203-4)
- Lenz et al., Nat Commun 2021. Protein-protein interaction FDR in cross-linking MS (xiFDR).
  [doi:10.1038/s41467-021-23666-z](https://doi.org/10.1038/s41467-021-23666-z)
- Müller et al., J Am Soc Mass Spectrom 2018. Reproducibility of label-free quantitative
  cross-linking/MS. [doi:10.1007/s13361-017-1837-2](https://doi.org/10.1007/s13361-017-1837-2)
- Müller et al., Mol Cell Proteomics 2019. DIA improves quantitative cross-linking/MS.
  [doi:10.1074/mcp.TIR118.001276](https://doi.org/10.1074/mcp.TIR118.001276)
- Walzthoeni et al., Nat Methods 2015. xTract: quantitative cross-linking MS of conformational
  changes. [doi:10.1038/nmeth.3631](https://doi.org/10.1038/nmeth.3631)
- Yılmaz et al., Anal Chem 2022. MaxLynx: cross-link identification in MaxQuant.
  [doi:10.1021/acs.analchem.1c03688](https://doi.org/10.1021/acs.analchem.1c03688)
- Yu et al., Mol Cell Proteomics 2021. IonQuant match-between-runs with FDR control.
  [doi:10.1016/j.mcpro.2021.100077](https://doi.org/10.1016/j.mcpro.2021.100077)

The method references go into `docs/citations.yaml`, with citation markers, in the PRs that
implement those methods.
