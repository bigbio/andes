# Cross-link quantification benchmark

The benchmark of [`docs/design/xl-quant.md`](../../../design/xl-quant.md). The harness reads
finished quantification tables of cross-links and scores them against designs with a known
answer. `xlq.andes` produces the andes table (`andes --xl --lfq --mbr`); the reference is the
published result of xiSEARCH + xiFDR + Skyline, which the authors of two of the datasets
deposited with their raw files.

- [andes against the reference](#andes-against-the-reference) on the HSA dilution series;
- [the reference alone](#reference-published-xisearch--xifdr--skyline-results), with what its
  Skyline document holds;
- [labelled reagents](#labelled-reagents-bs3-d0-against-bs3-d4): the light and heavy forms of
  BS3 mixed at known ratios, quantified against each other within each run.

## Datasets

`datasets.json` lists the runs, their design and the published reference outputs.

| Name | Data | Linker | Design | Scored |
|---|---|---|---|---|
| `hsa_dilution` | PXD011036, 15 DDA runs, Orbitrap Fusion Lumos | BS3 | cross-linked HSA at 0.1, 0.3, 0.5, 0.9 and 1×, three injections each | log2 ratio of each level against 1× against the expected one, slope, replicate CV, completeness, residue pairs called changed |
| `hsa_replicates` | PXD007250, 20 DDA runs, Orbitrap Fusion Lumos | BS3 | HSA: 10 injections of one reaction, and 10 separate reactions | CV and completeness per group; differential calls between two halves of a group, all of them false |
| `loading_matzinger` | PXD029252, 8 DDA runs, Orbitrap Exploris 480 | DSSO | a synthetic library of cross-linked peptides of known composition, 10, 25, 50, 100, 200, 400, 600 and 800 ng on the column, one injection each | the steps between neighbouring loads and their spread over residue pairs, next to the published MS Annika + apQuant values and on the peaks both measure; values of cross-links outside the library |
| `transfer_clasen` | `cla_b1` and `cla_b4` of [`../datasets.json`](../datasets.json) | DSSO | recombinant interaction groups defined per batch, so each run lacks the other batch's cross-links | false-transfer rate: transferred values of cross-links the run's batch does not contain |
| `transfer_matzinger` | `mat_dsso` and `mat_dsso_hek` of [`../datasets.json`](../datasets.json) | DSSO | peptide library alone, and the library spiked into HEK lysate, same day and instrument | wrong identities among transfers: transferred values whose peptide pair is not a library pair |
| `transfer_linkers_matzinger` | PXD029252, 6 DDA runs, Q Exactive HF-X | DSSO | the synthetic library cross-linked with DSSO (3 runs) and with DSBU (3 runs), five of the six runs on one instrument and LC system, searched for DSSO: the DSBU runs hold none of the searched cross-links, yet their linear library peptides align them with the DSSO runs | false transfers on real absence: every transfer into a DSBU run, and transfers outside the library; per transfer threshold and over the scored transfers at q-value limits |
| `transfer_cdi_matzinger` | PXD029252, 6 DDA runs, Q Exactive HF-X | DSSO | the same three DSSO runs and three runs of the library cross-linked with CDI, held out: fetched and run only after the transfer competition was changed on `transfer_linkers_matzinger` | as `transfer_linkers_matzinger` |
| `label_fischer` | PXD004107, 9 DDA runs, LTQ Orbitrap Velos, CID MS2 in the Orbitrap | BS3-d0 and BS3-d4 | HSA cross-linked with BS3-d0:BS3-d4 at 1:1, 1:2 and 1:4 (d4 constant), three runs each; searched against HSA plus the *E. coli* proteome as entrapment | log2(d4/d0) within each run against 0, 1, 2; replicate spread; channel status; the d12 form as a null control |
| `transfer_libraries_matzinger` | PXD029252, 6 DDA runs, Q Exactive HF-X | DSSO | three runs of the main library and three of the enrichable library, which share 212 of their linked pairs: each run holds some of the cross-links of the others and lacks the rest; held out | false peaks (pairs of the other library only) and wrong identities (pairs of neither), per transfer threshold and over the scored transfers at q-value limits |

Notes on the data:

- **PXD011036 contains two dilution series.** The seven-protein series is DIA only, so the DDA
  series is the HSA one.
- **Diluent not stated.** The published Skyline document names the runs `..._HSA_BS3_10_90_DDA_...`
  for 0.1×, which suggests 10 parts cross-linked HSA in 90 parts of a diluent. The PRIDE record
  does not say what the diluent was, so `normalise` is off and the ratios are read from raw
  quantities.
- **Enzyme.** The community SDRF files of both projects say Lys-C, but the cross-linked peptides
  are tryptic, and the published Skyline document is set to trypsin. The manifest follows the
  document. (The PXD011036 SDRF also gives the organism as horse.)
- **Run order.** The runs of `hsa_replicates` are listed in injection order (the sequence
  numbers in their file names), which the null-call test relies on.
- **The loading series does not deliver its nominal amounts.** The MS1 signal of its runs
  (`xlq.signal`, which no quantification enters) falls faster than the load below 100 ng and
  flattens above 200 ng ([below](#a-second-dilution-the-matzinger-loading-series)), as peptides
  are lost to surfaces at low loads and the source saturates at high ones. Its ratios are
  therefore not scored against the nominal ones alone: the spread of the step ratios over
  residue pairs needs no truth about the amount, since every cross-link of a run changes by
  the same factor.
- **The two transfer designs measure different things.**
  - **Clasen:** the two runs hold different real cross-links, so a transferred value of a
    cross-link from the other batch is a false transfer in the usual sense.
  - **Matzinger:** the HEK background carries no cross-links. The truth of the existing
    benchmark is the library in both runs, and no real cross-link is in one run and missing
    from the other. A transferred value outside the library is therefore an identification
    error that match-between-runs carried into another run.
  - Both use cleavable linkers. An MS1 transfer does not depend on how the linker fragments.

## Running

```bash
cd docs/benchmarks/xl/quant
python3 -m xlq.fetch "$XLBENCH_DATA" --only hsa_dilution,hsa_replicates   # 35 raw files, about 92 GB
python3 -m xlq.fetch "$XLBENCH_DATA" --only loading_matzinger             # 8 raw files, 6 GB
python3 -m xlq.fetch "$XLBENCH_DATA" --references-only                    # FASTA and published outputs, 560 MB
python3 -m xlq.andes --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --andes /path/to/andes --tag andes                                    # search, cohort FDR, quantification
python3 -m xlq.evaluate --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --arm skyline:skyline:ref/HSA_BS3_DDA_dilution.sky \
    --arm andes:table:results/andes/hsa_dilution/quant.xl.features.parquet \
    --out hsa_dilution.json
python3 -m xlq.published --dataset hsa_replicates --data "$XLBENCH_DATA" --out hsa_replicates_published.json
python3 tests/test_xlq.py                                                 # unit tests, seconds
```

`xlq.fetch` checks a raw file against the SHA-1 that PRIDE lists for it when the run's entry
in `datasets.json` has a `sha1`; the runs that `transfer_matzinger` and `transfer_clasen` take
from [`../datasets.json`](../datasets.json) have none and are not checked. `xlq.andes`
needs an andes built with `--features thermo` and the .NET 8 runtime for the raw files; it
writes its outputs and `run.json` (commands, wall time, CPU time, peak memory, host, commit)
to `$XLBENCH_DATA/results/<tag>/<dataset>/`.

The transfer designs read the raw files, FASTAs and truth tables that
[`../fetch.py`](../fetch.py) downloads into the same `$XLBENCH_DATA`. Needs Python 3 with numpy,
pandas, scipy and pyarrow, and openpyxl for the truth tables of the transfer designs. The
statistics come from [`../../quant-eval`](../../quant-eval).

## Input: one long table per tool

`xlq/table.py` defines the table every tool's output is brought to. It has one row per
precursor and run:

- **Required:** `run`, `precursor`, `residue_pair` (andes form, `ACC:pos -- ACC:pos`), `quantity`
  (raw) and `evidence` (`identified` or `transferred`).
- **Optional:** `quant_q`, `accepted`, `site_resolved`, and the bare peptides and 1-based link
  sites (`alpha_peptide`, `alpha_site`, `beta_peptide`, `beta_site`) that the peptide-library
  truth needs.
- **`accepted`.** A table with this column lists every attempt of the tool, also the features
  it measured and then rejected; andes keeps their value in `<base>.xl.features.parquet`. Only
  the accepted rows are the tool's quantities, and only they are scored.
- **`site_resolved`.** A table with this column also lists values whose link sites the tool
  could not place. Link-site isomers of one peptide pair have one mass, and a peak they share
  is their sum: if site A stays at 100 and site B goes from 100 to 900, the peak goes from
  200 to 1000, a change that is true of neither. Such a row names a representative residue
  pair, but it is dropped before anything is rolled up, matched between arms or scored, and
  the result counts the rows and the residue pairs that only such rows name.

An arm is `NAME:KIND:PATH`:

- **Kinds.** `table` is the long table, read as the tool's site-specific quantities: its
  accepted, site-resolved rows. Two more kinds read the same table for diagnosis, and neither
  is a result of the tool at the residue-pair level: `table-any-site` keeps the accepted rows
  whose sites are not resolved, under the residue pair they name as representative, and
  `table-attempts` keeps every row with a value. `skyline` is a Skyline document whose
  cross-links are
  pseudo-peptides: peptide A, a spacer residue carrying the linker mass, then peptide B, the
  encoding used before Skyline's native cross-link support. A peak with an area of zero has no
  log2 value and is read as missing; the result counts these peaks.
- **Filters** follow the kind after `?`, joined by `&`:
  - `evidence=identified`: identified rows only;
  - `min_COL=X` and `max_COL=X`: rows whose column `COL` is at least or at most `X`. An
    identified row without a value in `COL` is kept (an identification has no `quant_q`); a
    transferred row without one is not (a transfer without a q-value lost to its decoy).
  - Example: `skyline?min_isotope_dotp=0.9`.

How rows are matched:

- **Runs.** Run names are compared without directory, extension, case, `-` and `_`.
  - Two run names of a table that stand for one run of the design are an error, and so is an
    arm that keeps no row.
  - Runs the design does not have, and runs of the design without a row, are named on stderr
    and in the result (`runs_dropped`, `runs_without_rows`).
- **Residue pairs.** Keys are compared with UniProt identifiers reduced to their accession.
  - **An arm's keys are never changed.** Its own scores and its truth read the positions and
    proteins it reported, so they do not depend on which other arms are scored with it.
  - **Matching is for the `common` view only.** Tools can list different protein positions
    for one peptide: andes lists the positions of the peptide's digestion occurrences, the
    Skyline reader every substring occurrence. Keys of different arms are treated as one
    residue pair when all of the following hold:
    - they share a pair of positions;
    - no arm has two keys in the set;
    - one pair of positions is common to every key of the set. Overlap that only chains
      (A with B, B with C, but A and C share nothing) is not a match.
  - The result says how many sets were matched and how many were ambiguous (`key_matching`).
    Ambiguous sets are not treated as shared.

## Metrics

Every arm goes through the same steps:

- **Roll-up.** Precursors become residue pairs by Tukey median polish of log2 quantities, the
  protein roll-up of quant-eval; `--rollup sum` sums them instead.
- **Normalisation:** only where the dataset allows it (`normalise`). The runs are then centred
  by the rule of quant-eval's `normalise`: run medians over the residue pairs with a value in
  every run, or in at least 90 % of the runs when fewer than 200 have all.
- **Statistics:** quant-eval's moderated t and Benjamini-Hochberg at 5 %.

Each arm is scored on its own residue pairs (`own`) and, with several arms, on the residue pairs
all of them quantify (`common`). The `own` scores of an arm are the same whatever other arms are
given.

- **Dilution.** For a residue pair with at least two values at a level and at 1×, the observed
  log2 ratio is the difference of the replicate means. A reference level without runs, or a
  level with fewer than two runs, is an error. The table reports:
  - its error against log2(level), as the median, the median absolute error and the share
    within 2×;
  - the least-squares slope of observed on expected. 1 means no compression; a shift common
    to every level goes into the intercept, not the slope;
  - the residue pairs called changed with the expected sign;
  - per step between neighbouring levels, the same errors and their *spread*: the median
    absolute deviation of the residue pairs' step errors from their median, with a 95 %
    bootstrap interval. Every cross-link of a level changes by the same factor, so a level
    that delivered more or less than its nominal amount moves the median but not the spread:
    the spread is an error that needs no truth about the amount.

  `other_reference_levels` in the manifest adds the same errors against another level
  (`dilution_against`), for a design whose top level did not deliver its amount. The
  identified rows of each run (`identified_per_run`) are counted next to it: they do not
  depend on the quantities, so they show such a level independently of any quantifier.
  `injections_per_level: 1` scores a design with one run per level (the loading series):
  a ratio is then of two single values, and nothing is tested for a change. Where the runs
  of a dilution carry a truth (`truth` in the manifest), the values of cross-links outside it
  are counted as for the transfer designs (`identities`).
- **Precision.** Per group of replicate runs:
  - CV on the linear scale, over residue pairs with a value in every run and over those with at
    least two;
  - completeness: the share of residue pairs with a value in every run.

  Both are given at residue-pair and at precursor level.
- **Run offsets.** Per group of replicate runs, the offset of each injection: the median, over
  the precursors, of the run's log2 value minus the precursor's mean over the group. A large
  spread names an injection that differs from its replicates. For replicate designs the
  precursor CV is also given with these offsets subtracted (`precision_precursor_centred`):
  separate reactions differ in overall yield, and published replicate CVs are often taken
  after such a normalisation.
- **Null calls.** The runs of a replicate group are split into two halves, 1st, 4th, 5th,
  8th, … against 2nd, 3rd, 6th, 7th, …. A drift that is linear in the injection order cancels
  between them (exactly for a multiple of four runs; a fifth of one injection step remains for
  ten). Every residue pair called changed is a false call.
- **Transfers.** The rate is the transferred rows of residue pairs that the truth excludes
  from a run, divided by all transferred rows in the runs with a truth. The truth is that of
  [`../eval.py`](../eval.py):
  - Clasen run: anything outside that batch's interaction groups;
  - Matzinger run: anything that is not a library pair linked at its designated residues.

  Identified rows of such residue pairs are identification errors and are counted apart. With
  a `quant_q` column the rate is also given at quant_q ≤ 0.01 and ≤ 0.05.

## andes against the reference

`andes --xl --lfq --mbr` on the 15 runs of the HSA dilution, scored next to the published
Skyline document.

- **Run.** [`xlq.andes`](xlq/andes.py), three steps: the cross-link search of all runs, the
  cohort FDR over them, and the search again with quantification and match between runs.
  Default settings but for the two the dataset fixes: the linker with the sites xiSEARCH
  searched (`BS3 (K, S, T, Y, Protein N-term)`) and the residue-pair FDR of the published
  result, 5 % (`--xl-fdr 0.05`).
- **Version.** andes at 02a50ae: censored isotope areas against each run's detection curve
  (with its dropout rate), the pattern checked on the recorded areas, the
  `apex_to_threshold` column, transfers that compete with the stronger of two decoys (a
  shifted mass and their own traces read through a reordered envelope) within their sample
  (the runs of one SDRF `source name`, here the three injections of a level, from the SDRF
  the harness writes), thin runs placed by a straight line on the times of their component, site margins
  that see the other end assignment of a heterobifunctional linker, and elution groups that
  compete for their sites only on one time scale, with no tie broken by a match below the
  decisive margin. Of the fixes after 0662ff7 only that tie rule changes a number on this
  page: in the HSA replicates, five elution groups that share their sites with another
  group of equal decisive support are no longer site-resolved, which takes 8 of 3,841
  injection values and 35 of 3,714 reaction values out of the residue pairs. Elsewhere some
  measured areas move in their last digits. The competition per sample (02a50ae) changes no
  identification: the identified rows of the dilution are those of c499f3c.
- **Record.** [`xl_quant_hsa_dilution_andes_run.json`](../../results/xl_quant_hsa_dilution_andes_run.json)
  holds the commands, commit, date, host and the hashes of the binary and of the feature
  table; [`xl_quant_hsa_dilution_andes.json`](../../results/xl_quant_hsa_dilution_andes.json)
  the scores. Commands: [`../../reproduce.md`](../../reproduce.md#cross-link-quantification-commands-harness-tested-on-synthetic-data).
- **The andes rows.**
  - *site-resolved elution groups*: the quantities andes assigns to a residue pair, as in
    `<base>.xl.residue_pairs.quant.tsv`;
  - *the same without transfers*: only the values from runs that identified the group;
  - *transfers the run detects*: every identified value, and the transfers whose fitted
    height at the apex reaches the run's measured detection threshold (`apex_to_threshold`
    ≥ 1, where the run records the ion half of the time). The threshold is measured per run,
    so this view needs no chosen number;
  - *above the quantification limit*: only values whose strongest isotope at the apex is at
    least 6.8 times the detection limit of the apex scan (`apex_to_limit`); below that more
    than 5 % of a Gaussian peak's area within one full width at half maximum falls under the
    limit. A user's filter, shown here because it isolates the effect of noise-level values;
  - *every elution group*: the diagnostic kind `table-any-site`, which also keeps the groups
    whose link sites the spectra do not place, under the residue pair their matches name
    most. These are not site-specific quantities; the row is here because the published
    Skyline document counts its site isomers the same way.
- **The Skyline rows** are those of the [reference section](#hsa-dilution): every peak, the
  best of its filtered views, and the identified peaks, each without the values of link-site
  isomers whose peaks overlap in a run, which andes too keeps out of a residue pair.

Each row on its own residue pairs. Errors are in log2 against the 1× level.

<!-- BEGIN generated: xl-quant-hsa-andes (docs/benchmarks/render.py) -->
| values | residue pairs | values | without identification | at every level | slope | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 0.9× | within 2× at 0.1× | CV at 0.1× | CV at 1× | changed at 0.1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak with resolved sites | 90 | 8,546 | 90 % | 90 | 0.41 | 2.34 | 1.47 | 1.48 | 1.47 | 29 % | 34 % | 74 % | 27 of 90 |
| Skyline, isotope dot product ≥ 0.8 | 89 | 5,139 | 85 % | 70 | 0.79 | 1.16 | 0.86 | 0.81 | 1.00 | 48 % | 39 % | 41 % | 48 of 75 |
| Skyline, isotope dot product ≥ 0.9 | 89 | 3,198 | 82 % | 51 | 0.85 | 0.91 | 0.86 | 0.53 | 0.62 | 53 % | 36 % | 32 % | 40 of 53 |
| Skyline, identified peaks only | 90 | 861 | 0 % | 0 | 1.13 | — | 1.48 | 0.90 | 0.54 | — | 21 % | 35 % | 0 of 0 |
| andes, site-resolved elution groups | 126 | 2,734 | 47 % | 38 | 0.91 | 0.83 | 0.71 | 0.83 | 0.85 | 68 % | 12 % | 18 % | 34 of 38 |
| andes, the same without transfers | 126 | 1,448 | 0 % | 19 | 0.96 | 0.74 | 0.59 | 0.77 | 0.75 | 68 % | 8 % | 14 % | 17 of 19 |
| andes, every elution group (diagnostic) | 142 | 4,813 | 56 % | 46 | 0.87 | 0.83 | 0.71 | 0.94 | 0.86 | 65 % | 13 % | 15 % | 38 of 46 |
| andes, transfers the run detects | 126 | 2,459 | 41 % | 29 | 0.91 | 0.77 | 0.71 | 0.74 | 0.81 | 72 % | 11 % | 18 % | 26 of 29 |
| andes, above the quantification limit | 99 | 1,532 | 38 % | 18 | 0.89 | 0.90 | 0.68 | 0.70 | 0.70 | 78 % | 9 % | 11 % | 16 of 18 |
<!-- END generated: xl-quant-hsa-andes -->

The same on the residue pairs that every row has:

<!-- BEGIN generated: xl-quant-hsa-andes-common (docs/benchmarks/render.py) -->
| values | residue pairs | values | without identification | at every level | slope | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 0.9× | within 2× at 0.1× | CV at 0.1× | CV at 1× | changed at 0.1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak with resolved sites | 56 | 5,247 | 90 % | 56 | 0.54 | 1.51 | 1.35 | 1.32 | 1.19 | 39 % | 30 % | 74 % | 22 of 56 |
| Skyline, isotope dot product ≥ 0.8 | 56 | 3,307 | 86 % | 43 | 0.88 | 1.18 | 0.73 | 0.70 | 1.01 | 46 % | 40 % | 30 % | 35 of 48 |
| Skyline, isotope dot product ≥ 0.9 | 56 | 2,164 | 82 % | 34 | 0.97 | 0.89 | 0.83 | 0.52 | 0.59 | 56 % | 37 % | 30 % | 31 of 36 |
| Skyline, identified peaks only | 56 | 533 | 0 % | 0 | 1.18 | — | 1.39 | 0.94 | 0.51 | — | 41 % | 35 % | 0 of 0 |
| andes, site-resolved elution groups | 56 | 2,044 | 42 % | 31 | 0.99 | 0.83 | 0.71 | 0.80 | 0.79 | 74 % | 11 % | 15 % | 29 of 31 |
| andes, the same without transfers | 56 | 1,183 | 0 % | 18 | 0.97 | 0.83 | 0.60 | 0.77 | 0.76 | 67 % | 8 % | 14 % | 16 of 18 |
| andes, every elution group (diagnostic) | 56 | 3,413 | 51 % | 34 | 1.00 | 0.81 | 0.71 | 0.87 | 0.88 | 79 % | 12 % | 11 % | 31 of 34 |
| andes, transfers the run detects | 56 | 1,859 | 36 % | 23 | 1.04 | 0.76 | 0.66 | 0.72 | 0.80 | 78 % | 8 % | 15 % | 23 of 23 |
| andes, above the quantification limit | 56 | 1,230 | 32 % | 16 | 0.95 | 0.90 | 0.63 | 0.65 | 0.69 | 81 % | 11 % | 9 % | 15 of 16 |
<!-- END generated: xl-quant-hsa-andes-common -->

The error of the log2 ratio between neighbouring levels, as median with its 95 % bootstrap
interval over residue pairs and their number (residue pairs with values at both levels). A
level that reads low as a whole shows here in the steps that touch it, whereas as the
reference it shifts every error of the tables above:

<!-- BEGIN generated: xl-quant-hsa-andes-steps (docs/benchmarks/render.py) -->
| values | 0.1× to 0.3× (expected +1.58) | 0.3× to 0.5× (expected +0.74) | 0.5× to 0.9× (expected +0.85) | 0.9× to 1× (expected +0.15) |
|---|---:|---:|---:|---:|
| Skyline, every peak with resolved sites | -0.75 [-1.02, -0.47] (90) | -0.59 [-0.91, -0.27] (90) | +0.03 [-0.34, +0.40] (90) | -0.88 [-1.37, -0.54] (90) |
| Skyline, isotope dot product ≥ 0.8 | -0.16 [-0.46, -0.02] (74) | +0.08 [-0.20, +0.41] (79) | +0.08 [-0.38, +0.33] (79) | -0.62 [-1.01, -0.50] (82) |
| Skyline, isotope dot product ≥ 0.9 | -0.17 [-0.32, -0.04] (57) | +0.03 [-0.24, +0.24] (67) | +0.08 [-0.15, +0.26] (68) | -0.51 [-0.59, -0.15] (67) |
| andes, site-resolved elution groups | -0.16 [-0.25, -0.08] (40) | +0.07 [+0.01, +0.17] (68) | -0.00 [-0.10, +0.05] (71) | -0.82 [-1.06, -0.70] (95) |
| andes, the same without transfers | -0.16 [-0.23, -0.00] (21) | +0.00 [-0.07, +0.25] (35) | -0.01 [-0.10, +0.06] (38) | -0.73 [-0.82, -0.60] (50) |
| andes, transfers the run detects | -0.18 [-0.28, -0.02] (32) | +0.05 [-0.01, +0.16] (57) | -0.02 [-0.12, +0.04] (65) | -0.78 [-0.90, -0.68] (89) |
| andes, above the quantification limit | -0.22 [-0.28, -0.08] (20) | +0.03 [-0.07, +0.13] (39) | -0.04 [-0.13, +0.07] (45) | -0.70 [-0.82, -0.61] (55) |
<!-- END generated: xl-quant-hsa-andes-steps -->

The spread of the same step errors over residue pairs, with its 95 % bootstrap interval: the
median distance of a residue pair's step from the median step. It needs no truth about how much
of each level reached the instrument, so the 1× level that delivered less does not enter it:

<!-- BEGIN generated: xl-quant-hsa-andes-spread (docs/benchmarks/render.py) -->
| values | 0.1× to 0.3× | 0.3× to 0.5× | 0.5× to 0.9× | 0.9× to 1× |
|---|---:|---:|---:|---:|
| Skyline, every peak with resolved sites | 0.73 [0.58, 1.00] | 0.77 [0.57, 1.06] | 1.02 [0.73, 1.27] | 1.25 [0.84, 1.65] |
| Skyline, isotope dot product ≥ 0.8 | 0.59 [0.40, 0.78] | 0.66 [0.44, 0.80] | 0.57 [0.44, 0.86] | 0.79 [0.55, 1.02] |
| Skyline, isotope dot product ≥ 0.9 | 0.57 [0.23, 0.87] | 0.66 [0.44, 0.81] | 0.57 [0.35, 0.78] | 0.59 [0.43, 0.77] |
| andes, site-resolved elution groups | 0.17 [0.10, 0.25] | 0.24 [0.16, 0.33] | 0.24 [0.13, 0.32] | 0.36 [0.28, 0.45] |
| andes, the same without transfers | 0.17 [0.07, 0.23] | 0.21 [0.09, 0.32] | 0.15 [0.09, 0.23] | 0.19 [0.13, 0.27] |
| andes, transfers the run detects | 0.17 [0.12, 0.31] | 0.21 [0.14, 0.30] | 0.22 [0.12, 0.30] | 0.33 [0.20, 0.42] |
| andes, above the quantification limit | 0.15 [0.04, 0.31] | 0.19 [0.11, 0.33] | 0.23 [0.13, 0.29] | 0.19 [0.12, 0.30] |
<!-- END generated: xl-quant-hsa-andes-spread -->

The intervals above are each of one arm's own residue pairs and do not compare two tools. The
differences, andes minus Skyline, on the residue pairs both have, with intervals of a bootstrap
that resamples those residue pairs jointly (`--contrast`; of these runs, not of independent
dilution experiments):

<!-- BEGIN generated: xl-quant-hsa-contrast (docs/benchmarks/render.py) -->
| step | andes − Skyline ≥ 0.8: residue pairs | difference of the median step | difference of the spread | andes − Skyline ≥ 0.9: residue pairs | difference of the median step | difference of the spread |
|---|---:|---:|---:|---:|---:|---:|
| 0.1× to 0.3× | 29 | -0.10 [-0.29, +0.06] | -0.10 [-0.38, +0.04] | 23 | -0.08 [-0.31, +0.13] | -0.16 [-0.61, +0.01] |
| 0.3× to 0.5× | 43 | +0.02 [-0.30, +0.47] | -0.35 [-0.55, -0.15] | 38 | +0.06 [-0.40, +0.36] | -0.46 [-0.63, -0.22] |
| 0.5× to 0.9× | 47 | -0.16 [-0.44, +0.30] | -0.34 [-0.70, -0.09] | 42 | -0.05 [-0.28, +0.30] | -0.29 [-0.64, -0.05] |
| 0.9× to 1× | 49 | -0.18 [-0.54, +0.33] | -0.51 [-0.89, -0.17] | 41 | -0.19 [-0.49, -0.06] | -0.24 [-0.51, +0.01] |
<!-- END generated: xl-quant-hsa-contrast -->

The errors against the 0.9× level instead of 1×, each row on its own residue pairs; the
[1× level](#the-1-level) delivered less than the 0.9× level, so the errors against it carry
that level:

<!-- BEGIN generated: xl-quant-hsa-andes-against-top (docs/benchmarks/render.py) -->
| values | error 0.1× | error 0.3× | error 0.5× | error 1× | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 1× | within 2× at 0.1× | within 2× at 0.3× | within 2× at 0.5× | within 2× at 1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak with resolved sites | +1.38 | +0.68 | -0.03 | -0.88 | 1.49 | 1.11 | 1.02 | 1.47 | 33 % | 41 % | 49 % | 38 % |
| Skyline, isotope dot product ≥ 0.8 | +0.12 | +0.03 | -0.08 | -0.62 | 0.93 | 0.72 | 0.61 | 1.00 | 57 % | 60 % | 67 % | 50 % |
| Skyline, isotope dot product ≥ 0.9 | -0.01 | +0.03 | -0.08 | -0.51 | 0.93 | 0.68 | 0.58 | 0.62 | 53 % | 64 % | 72 % | 63 % |
| Skyline, identified peaks only | +3.37 | +0.72 | +0.36 | -0.47 | 3.37 | 0.72 | 0.66 | 0.54 | 0 % | 57 % | 67 % | 65 % |
| andes, site-resolved elution groups | +0.09 | -0.16 | +0.00 | -0.82 | 0.35 | 0.37 | 0.25 | 0.85 | 87 % | 86 % | 90 % | 55 % |
| andes, the same without transfers | +0.06 | -0.05 | +0.01 | -0.73 | 0.17 | 0.20 | 0.15 | 0.75 | 95 % | 100 % | 97 % | 76 % |
| andes, every elution group (diagnostic) | +0.12 | -0.05 | +0.01 | -0.85 | 0.44 | 0.35 | 0.22 | 0.86 | 78 % | 87 % | 89 % | 58 % |
| andes, transfers the run detects | +0.09 | -0.18 | +0.02 | -0.78 | 0.31 | 0.31 | 0.24 | 0.81 | 80 % | 84 % | 91 % | 63 % |
| andes, above the quantification limit | +0.29 | -0.11 | +0.04 | -0.70 | 0.31 | 0.30 | 0.21 | 0.70 | 84 % | 89 % | 96 % | 73 % |
<!-- END generated: xl-quant-hsa-andes-against-top -->

**On the same peaks.** Where both tools measure one peak (the same peptides, link sites and
charge in the same run, each with one value there, and the apex of andes within Skyline's
peak bounds), the difference between them is one of measurement alone, not of which values
each reports. The steps of each tool on those values, with 95 % bootstrap intervals:

<!-- BEGIN generated: xl-quant-hsa-same-peak (docs/benchmarks/render.py) -->
| step (expected) | andes, peaks shared with every Skyline value (104 precursors) | Skyline on the same peaks | andes − Skyline (paired) | andes, peaks shared with Skyline at an isotope dot product ≥ 0.9 (88 precursors) | Skyline on the same peaks | andes − Skyline (paired) |
|---|---:|---:|---:|---:|---:|---:|
| 0.1× to 0.3× (+1.58) | -0.15 [-0.28, -0.04] (21) | -0.02 [-0.17, +0.44] (21) | -0.13 [-0.56, -0.01] | -0.15 [-0.27, -0.05] (20) | -0.05 [-0.17, +0.31] (20) | -0.10 [-0.44, -0.00] |
| 0.3× to 0.5× (+0.74) | -0.00 [-0.05, +0.22] (22) | +0.15 [+0.00, +0.31] (22) | -0.16 [-0.23, +0.01] | -0.03 [-0.13, +0.18] (19) | +0.07 [-0.06, +0.19] (19) | -0.11 [-0.17, +0.03] |
| 0.5× to 0.9× (+0.85) | +0.07 [-0.08, +0.10] (15) | +0.12 [+0.04, +0.39] (15) | -0.05 [-0.30, +0.04] | +0.07 [-0.08, +0.09] (14) | +0.14 [+0.06, +0.39] (14) | -0.07 [-0.34, +0.00] |
| 0.9× to 1× (+0.15) | -0.64 [-0.74, -0.62] (18) | -0.68 [-0.70, -0.61] (18) | +0.04 [-0.06, +0.06] | -0.63 [-0.71, -0.61] (15) | -0.62 [-0.69, -0.53] (15) | -0.00 [-0.09, +0.06] |
<!-- END generated: xl-quant-hsa-same-peak -->

A step is between neighbouring levels, so one tool's local mistake on one step can be undone
by the next. The error of each level against the 0.9× level on the same peaks shows how far
each level is off across the range:

<!-- BEGIN generated: xl-quant-hsa-same-peak-against (docs/benchmarks/render.py) -->
| level | andes, peaks shared with every Skyline value | Skyline on the same peaks | andes − Skyline (paired) | andes, peaks shared with Skyline at an isotope dot product ≥ 0.9 | Skyline on the same peaks | andes − Skyline (paired) |
|---|---:|---:|---:|---:|---:|---:|
| 0.1× to 0.9× | -0.19 [-0.36, +0.03] (8) | +0.27 [-0.26, +1.20] (8) | -0.46 [-1.20, -0.11] | -0.25 [-0.46, +0.06] (7) | -0.01 [-0.26, +0.87] (7) | -0.24 [-0.87, -0.01] |
| 0.3× to 0.9× | +0.01 [-0.12, +0.18] (13) | +0.18 [+0.03, +0.34] (13) | -0.17 [-0.34, -0.02] | +0.01 [-0.12, +0.18] (13) | +0.18 [+0.03, +0.34] (13) | -0.17 [-0.34, -0.02] |
| 0.5× to 0.9× | +0.07 [-0.08, +0.10] (15) | +0.12 [+0.04, +0.39] (15) | -0.05 [-0.30, +0.04] | +0.07 [-0.08, +0.09] (14) | +0.14 [+0.06, +0.39] (14) | -0.07 [-0.34, +0.00] |
| 0.9× to 1× | -0.64 [-0.74, -0.62] (18) | -0.68 [-0.70, -0.61] (18) | +0.04 [-0.06, +0.06] | -0.63 [-0.71, -0.61] (15) | -0.62 [-0.69, -0.53] (15) | -0.00 [-0.09, +0.06] |
<!-- END generated: xl-quant-hsa-same-peak-against -->

- A pair needs the same precursor m/z in both tools (within 10 ppm): pairs of another
  modified form of the same peptides, sites and charge are left out (686 with every Skyline
  value, 282 at a dot product of 0.9). The earlier join without this check paired such
  forms: on the feature table of ab80a62 it read the first step −0.05 for andes and +0.37 for
  Skyline, and matched by m/z the same tables read −0.12 and +0.16.
- The middle steps: andes holds zero on both (−0.00 and +0.07), Skyline reads both too large
  (+0.15 [+0.00, +0.31] and +0.12 [+0.04, +0.39]); the paired differences are −0.16 [−0.23,
  +0.01] and −0.05 [−0.30, +0.04].
- The first step, 0.1× to 0.3×: andes reads it 0.15 log2 too small, an interval that excludes
  zero, Skyline −0.02; paired, andes is lower by 0.13 [0.01, 0.56]. Every andes view reads
  this step small (−0.16 to −0.22, the identified values included).
- Across the range the picture turns. Against 0.9×, andes holds zero at every level below
  it: +0.01 at 0.3× and +0.07 at 0.5×, and −0.19 [−0.36, +0.03] at 0.1× on the 8 precursors
  measured there by both. Skyline reads 0.3× and 0.5× against 0.9× too large on the same
  peaks (+0.18 [+0.03, +0.34] and +0.12 [+0.04, +0.39]); paired at 0.3×, andes is closer by
  0.17 [0.02, 0.34]. At 0.1× the few shared precursors decide nothing: Skyline's values read
  +0.27 [−0.26, +1.20], those at a dot product of 0.9 −0.01 [−0.26, +0.87] on 7, and each
  tool's interval holds zero. The
  first-step error of andes is mostly the step from 0.3× to 0.9× being exact while 0.1× is
  within its interval of it.
- The drop from 0.9× to 1× is the same in both tools on the same peaks (−0.64 and −0.68,
  paired +0.04 [−0.06, +0.06]): it is in the runs, not in either quantification ([the 1×
  level](#the-1-level)).

**At the same completeness.** Skyline's filtered views are points on a curve that trades
residue pairs with a value at every level against accuracy; andes has such a curve too, from its
transfers kept only above a feature score to its transfers accepted up to a looser transfer
q-value, one quantification run per threshold of `--quant-transfer-fdr`
([`xl_quant_hsa_dilution_curve.json`](../../results/xl_quant_hsa_dilution_curve.json)). Rows of
both tools, sorted by completeness:

<!-- BEGIN generated: xl-quant-hsa-curve (docs/benchmarks/render.py) -->
| values | at every level | step 0.1× to 0.3× (expected +1.58) | step 0.3× to 0.5× (expected +0.74) | step 0.5× to 0.9× (expected +0.85) | step 0.9× to 1× (expected +0.15) | abs. error 0.1× against 0.9× | abs. error 0.3× against 0.9× | abs. error 0.5× against 0.9× | CV at 0.1× | CV at 1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, isotope dot product ≥ 0.5 | 86 | -0.37 | -0.23 | -0.13 | -0.68 | 1.07 | 1.00 | 1.00 | 34 % | 68 % |
| Skyline, isotope dot product ≥ 0.6 | 81 | -0.34 | -0.38 | +0.06 | -0.80 | 1.10 | 0.89 | 0.87 | 32 % | 61 % |
| Skyline, isotope dot product ≥ 0.7 | 78 | -0.35 | -0.12 | +0.00 | -0.68 | 1.05 | 0.76 | 0.75 | 33 % | 47 % |
| andes, transfers at a q-value ≤ 0.5 | 77 | -0.33 | +0.07 | +0.09 | -0.85 | 0.53 | 0.53 | 0.33 | 18 % | 23 % |
| Skyline, isotope dot product ≥ 0.8 | 70 | -0.16 | +0.08 | +0.08 | -0.62 | 0.93 | 0.72 | 0.61 | 39 % | 41 % |
| andes, transfers at a q-value ≤ 0.2 | 70 | -0.24 | +0.07 | +0.09 | -0.85 | 0.46 | 0.53 | 0.33 | 17 % | 22 % |
| Skyline, isotope dot product ≥ 0.85 | 64 | -0.15 | +0.03 | +0.07 | -0.67 | 0.95 | 0.70 | 0.64 | 33 % | 40 % |
| andes, transfers at a q-value ≤ 0.1 | 63 | -0.24 | +0.10 | +0.06 | -0.85 | 0.38 | 0.50 | 0.29 | 14 % | 22 % |
| Skyline, isotope dot product ≥ 0.9 | 51 | -0.17 | +0.03 | +0.08 | -0.51 | 0.93 | 0.68 | 0.58 | 36 % | 32 % |
| andes, every accepted value | 38 | -0.16 | +0.07 | -0.00 | -0.82 | 0.35 | 0.37 | 0.25 | 12 % | 18 % |
| andes, transfers at a feature score ≥ 0.004 | 38 | -0.16 | +0.07 | -0.00 | -0.82 | 0.35 | 0.37 | 0.25 | 12 % | 18 % |
| andes, transfers at a feature score ≥ 0.007 | 38 | -0.16 | +0.05 | -0.04 | -0.81 | 0.35 | 0.37 | 0.25 | 12 % | 17 % |
| andes, transfers at a feature score ≥ 0.012 | 36 | -0.16 | +0.04 | -0.00 | -0.76 | 0.35 | 0.36 | 0.25 | 12 % | 15 % |
| andes, transfers at a feature score ≥ 0.017 | 33 | -0.17 | +0.04 | -0.03 | -0.74 | 0.28 | 0.32 | 0.20 | 12 % | 15 % |
| andes, transfers the run detects (`apex_to_threshold` ≥ 1) | 29 | -0.18 | +0.05 | -0.02 | -0.78 | 0.31 | 0.31 | 0.24 | 11 % | 18 % |
| andes, transfers at a feature score ≥ 0.022 | 27 | -0.17 | +0.03 | -0.04 | -0.67 | 0.24 | 0.26 | 0.25 | 11 % | 14 % |
| Skyline, isotope dot product ≥ 0.95 | 25 | -0.13 | +0.06 | +0.08 | -0.50 | 0.44 | 0.52 | 0.43 | 36 % | 18 % |
| andes, transfers at a feature score ≥ 0.036 | 23 | -0.18 | +0.03 | -0.04 | -0.71 | 0.24 | 0.29 | 0.19 | 11 % | 14 % |
<!-- END generated: xl-quant-hsa-curve -->

- At every completeness, andes has the smaller absolute errors against 0.9× and a third to
  about half the CV at 0.1×.
- The default (every accepted value, at a transfer q-value of 0.05) has 38 residue pairs at
  every level: between Skyline's views at 0.9 (51) and at 0.95 (25). Its absolute
  errors against 0.9× (0.35, 0.37 and 0.25) are below those of both (0.93, 0.68 and 0.58 at
  0.9; 0.44, 0.52 and 0.43 at 0.95), its CV at 0.1× is 12 % against 36 %, and its steps from
  0.1× to 0.9× are within 0.10 log2 of those of the view at 0.9.
- **A looser transfer q-value reaches Skyline's depth.** At 0.1 andes has 63 residue pairs at
  every level, more than Skyline's view at 0.9 (51) and about as many as the view at 0.85
  (64), with absolute errors against 0.9× of 0.38, 0.50 and 0.29 against 0.95, 0.70 and
  0.64; at 0.2 it has 70, as many as the view at 0.8, with absolute errors of 0.46, 0.53 and
  0.33 against 0.93, 0.72 and 0.61 and a CV at 0.1× of 17 % against 39 %; at 0.5 it has 77,
  one fewer than the view at 0.7 (absolute errors 0.53, 0.53 and 0.33 against 1.05, 0.76 and
  0.75). What the looser threshold costs is the first step: the weak 0.1× values it admits
  read high, and the step from 0.1× to 0.3× falls from −0.16 to −0.24 at 0.1 and 0.2 and to
  −0.33 at 0.5, against −0.16 in the view at 0.8. Unlike Skyline's filter, the threshold says
  what share of what it admits may be false, and the runs that lack a cross-link measure it:
  at a threshold of 0.2, 3.5 % and 3.2 % of the reported transfers are false in the designs
  with runs of [another linker](#runs-of-another-linker), none of them into those runs, and
  10.0 % are false peaks in the design of [another
  library](#runs-of-another-library-some-cross-links-present-others-absent), each below the
  20 % the threshold allows.
- The conservative transfer decoy and a competition that a sample of absent cross-links
  cannot raise ([what was tried](#what-was-tried)) cost depth here: with the reordered
  envelope alone and one competition over the experiment, 64 residue pairs had a value at
  every level.
- The step from 0.9× to 1× is a drop at every point of both curves ([the 1×
  level](#the-1-level)).
- **Where the values are missing.** For the residue pairs that lack a value in one to three
  of the 15 runs, the missing values of andes are at 0.1×. Nearly all are transfers that andes
  measured but that miss a q-value of 5 % in the competition of their sample, the three 0.1×
  runs, whose smallest transfer q-value is 0.043 (42 of the 50); five fail the pattern check,
  two find no signal and one is the peak of another elution group. Those of Skyline's
  filtered views are spread over every level, where its dot-product filter drops a peak it
  placed:

<!-- BEGIN generated: xl-quant-hsa-missing (docs/benchmarks/render.py) -->
| values | residue pairs in all 15 runs | missing 1 to 3 runs | missing at 0.1× | missing at 0.3× | missing at 0.5× | missing at 0.9× | missing at 1× |
|---|---:|---:|---:|---:|---:|---:|---:|
| Skyline, isotope dot product ≥ 0.8 | 51 | 21 | 6 | 4 | 12 | 4 | 9 |
| Skyline, isotope dot product ≥ 0.9 | 23 | 33 | 20 | 5 | 12 | 8 | 15 |
| andes, site-resolved elution groups | 27 | 25 | 50 | 1 | 1 | 0 | 1 |
| andes, the same without transfers | 13 | 11 | 16 | 0 | 1 | 1 | 6 |
<!-- END generated: xl-quant-hsa-missing -->

  The residue pairs Skyline completes and andes does not are therefore completed at 0.1×,
  the level where Skyline's absolute error is largest (0.93 at a dot product of 0.9, against
  0.35 for andes); from 0.3× to 0.9× andes misses two values of these residue pairs. With a
  competition per run (c499f3c) one of the three 0.1× runs reached no transfer q-value below
  0.082 and received no transfer; in the competition of its sample it receives 25, and 27
  residue pairs have a value in all 15 runs, against 19.
- The scores swept are not defaults: the transfer score has no unit of its own (its height
  term is relative to the largest feature of the experiment), and these thresholds are set
  on this dataset. Nor are the looser q-values: they show where the curve goes. The default
  stays every accepted value, at a transfer q-value of 5 %.

What andes measured, and what it cost on four cores:

<!-- BEGIN generated: xl-quant-hsa-andes-depth (docs/benchmarks/render.py) -->
| | count |
|---|---:|
| features measured (a charge of an elution group in a run) | 8,119 |
| of these, rejected by andes and not scored | 3,306 |
| accepted values, every elution group | 4,813 |
| of these, from a run without an identification of the group | 2,694 |
| of the accepted values, of groups whose link sites are not resolved (not scored) | 2,079 |
| accepted values of site-resolved elution groups | 2,734 |
| residue pairs with a site-resolved elution group | 126 |
| residue pairs that only unresolved groups name (not scored) | 16 |
<!-- END generated: xl-quant-hsa-andes-depth -->

<!-- BEGIN generated: xl-quant-hsa-andes-run (docs/benchmarks/render.py) -->
| step | wall (min) | CPU (min) | peak memory (GB) |
|---|---:|---:|---:|
| cross-link search | 13.3 | 13.3 | 3.4 |
| cohort FDR (`andes cohort xl-fdr`) | 0.1 | 0.2 | 0.5 |
| the search again, with quantification and match between runs | 6.9 | 17.8 | 4.7 |
| the same at `--quant-transfer-fdr 0.1`, for the curve | 6.9 | 18.6 | 4.4 |
| the same at `--quant-transfer-fdr 0.2`, for the curve | 7.0 | 18.3 | 4.6 |
| the same at `--quant-transfer-fdr 0.5`, for the curve | 6.9 | 18.6 | 4.8 |
<!-- END generated: xl-quant-hsa-andes-run -->

Reading the tables:

- **Depth.** andes has 40 % more residue pairs than the document at the same residue-pair
  FDR, counting only those whose link sites the spectra place. 38 of them have a value at
  every level: 13 fewer than Skyline's view at an isotope dot product of 0.9 and 13 more than
  its view at 0.95 ([reference table](#hsa-dilution)); at a transfer q-value of 0.2, 70, as
  many as its view at 0.8 ([at the same completeness](#andes-against-the-reference)). The
  every-peak view is complete by construction: Skyline places a peak for every precursor in
  every run and controls none of them.
- **Precision.** The CV of andes is a third of that of Skyline's filtered views at 0.1× and
  about half at 1×, with and without transfers. Skyline's strictest view (dot product ≥ 0.95)
  reaches 18 % at 1×, on 25 residue pairs with a value at every level.
- **Accuracy, against the 0.9× level.** andes has the smaller absolute error at 0.1×, 0.3×
  and 0.5× (0.35, 0.37 and 0.25 against 0.93, 0.68 and 0.58 in the better of Skyline's
  filtered views) and a larger share of residue pairs within 2× at each; its median errors
  are +0.09, −0.16 and +0.00 log2. The
  identified values of andes have a median absolute error of 0.2 log2 or less at every
  level.
- **Accuracy, against the 1× level** (the first tables), the errors of every row carry the
  1× level, which reads low ([below](#the-1-level)); a row whose low levels read low too
  gets smaller errors there for it.
- **Steps.** On the two middle steps andes is within 0.07 and 0.00 log2 of the expected ratio
  and Skyline's filtered views within 0.08 and 0.08; from 0.1× to 0.3× the error is −0.16
  against −0.16 and −0.17. On the residue pairs both have, the paired differences of the
  median steps hold zero on these three steps. The step from 0.9× to 1× is a drop in every
  row, where +0.15 is expected: −0.82 in andes, −0.62 in Skyline's view at 0.8 and −0.51 in
  its view at 0.9; paired, andes reads it larger than the view at 0.9 by 0.19 [0.06, 0.49].
- **Spread.** The steps of single residue pairs scatter around the median step by 0.17 to
  0.36 log2 in andes and by 0.57 to 0.79 in Skyline's filtered views. On the residue pairs
  both have, the spread of andes is smaller on the three steps from 0.3× up, by 0.34 to 0.51
  against the view at 0.8 and by 0.24 to 0.46 against the view at 0.9, each paired interval
  below zero but that of the drop to 1× against the view at 0.9 (−0.24 [−0.51, +0.01]); on
  the first step both paired intervals hold zero. Without transfers the
  spread of andes is 0.15 to 0.21. Unlike the errors, the spread does not depend on the 1×
  level.
- **Values near the detection limit.** The median apex is 5.7 to 7.7 times the detection
  limit from 0.1× to 0.5× and 10.3 times at 0.9×, so the flanks of many peaks in the lower
  half of the series go unrecorded. The isotope areas are censored fits for that reason ([what was
  tried](#what-was-tried)): before, the middle steps were stretched by +0.27 log2 each. Above
  the quantification limit the absolute errors against 0.9× are 0.21 to 0.31 log2, on 18
  residue pairs with a value at every level: the trade Skyline's dot-product filter makes.
- **Transfers are counted apart.** The row without transfers has the same residue pairs but
  few with values at every level: match between runs is what makes the series complete.
  A transfer is a quantity only at a q-value of 5 % against the stronger of its two decoys,
  in the competition of its sample, and when its peak is not that of another elution group;
  the counts table gives the features that were measured and rejected.
  Its false-transfer rate is not measured here, where every cross-link is in every run
  ([below](#two-samples-that-share-no-cross-link)). No tool compared on this page gives an
  error rate for a value placed without an identification: Skyline places a peak in every
  run (its `aligned` and `false` peaks) and filters them only by peak quality, and the
  published apQuant values of the loading series are identifications alone. The transfer
  q-value of andes is measured on real absence on the
  [runs of another linker](#runs-of-another-linker): a run that lacks every searched
  cross-link receives no transfer at 0.05, in the design that motivated a competition that
  such runs cannot raise and in a held-out one.
- **Site isomers.** Of the residue pairs of andes, the ones that only unresolved groups name
  are not in the first row. The Skyline rows include their counterpart: 60 of the 638
  precursors of the document share a peak with another site of the same peptide pair.
- **One protein.** These are 15 runs of one protein on one instrument;
  [the replicates](#replicates-of-one-sample) are the same protein, of another year.

### The 1× level

The identifications of each run, counted before any MS1 measurement (`xlq.identified`: the
peaks the published document marks identified, whatever their area, and the cross-link matches
of the andes cohort table at the residue-pair FDR of the comparison), fall from the 0.9× runs to
the 1× runs in both, although the 1× runs hold 11 % more of the cross-linked protein. The
accepted identified values of andes, which do depend on its measurement, are next to them
([`xl_quant_hsa_dilution_identified.json`](../../results/xl_quant_hsa_dilution_identified.json)):

<!-- BEGIN generated: xl-quant-hsa-andes-identified (docs/benchmarks/render.py) -->
| level | Skyline document: identified peaks per run, any area | andes: cross-link matches per run at 5 % | andes: accepted identified values per run (after measurement) |
|---|---:|---:|---:|
| 0.1× | 14, 3, 10 | 112, 108, 109 | 40, 38, 43 |
| 0.3× | 26, 20, 25 | 178, 179, 167 | 65, 67, 69 |
| 0.5× | 44, 33, 44 | 263, 250, 303 | 93, 97, 94 |
| 0.9× | 142, 169, 150 | 481, 483, 463 | 163, 164, 150 |
| 1× | 84, 85, 51 | 372, 320, 271 | 135, 115, 115 |
<!-- END generated: xl-quant-hsa-andes-identified -->

- **The 1× runs delivered less signal than the 0.9× runs.** Fewer cross-links were identified
  there, by xiSEARCH as by andes (271 to 372 matches a run against 463 to 483), and every
  quantity reads the step from 0.9× to 1× as a drop. The errors against 1× therefore measure that level as much as the quantification;
  the table against 0.9× and the steps between the other levels do not.
- **andes reads the drop larger than Skyline's view at 0.9**, −0.78 [−1.02, −0.65] against
  −0.51 [−0.62, −0.24], by 0.18 [0.05, 0.50] on the residue pairs both have; Skyline's view
  at 0.8 reads −0.62 [−0.98, −0.50].
  On the peaks both measure the two tools read the same drop (−0.64 and −0.68, [above](#andes-against-the-reference)):
  the difference between the views is one of which values each keeps in the weaker 1× runs,
  not of measurement. All are drops where a rise is expected.

### What was tried

Measured on the 15 dilution runs, each against the version before it changed one thing; the
fit and the re-measurement were run with the build of the fit, the others without it. The
censored areas were measured with the quantification step alone, on the cohort q-values of
the site-margin run. The absolute error at 0.1× is against the 1× level, which reads low
([below](#the-1-level)): a change that stops the low levels from reading low raises it.

| change | middle steps (0.3× to 0.5×, 0.5× to 0.9×) | step 0.1× to 0.3× | abs. error 0.1× | at every level | kept |
|---|---:|---:|---:|---:|---|
| none (the version before the site margin, at 02c8c46) | +0.25, +0.27 | +0.01 | 0.62 | 76 | |
| isotope area from a Gaussian fit to the recorded scans only | −0.11, −0.04 | −0.66 | 1.37 | 68 | no |
| identified values measured like transfers, around the group's predicted time (on top of the fit) | unchanged | unchanged | 1.35 → 1.32 | +1 | no |
| transfers only at an isotope cosine of at least 0.8 | +0.19, +0.24 | −0.01 | 0.55 | 66 | no |
| decisive site margin for the link sites of a group | +0.27, +0.27 | +0.01 | 0.55 | 71 | yes |
| censored isotope areas, threshold and noise assumed at one detection limit | +0.13, +0.08 | −0.02 | 0.67 | 63 | no |
| the same with the noise at half the limit | +0.02, −0.02 | −0.29 | 0.85 | 62 | no |
| the same with the noise at twice the limit | +0.12, +0.08 | −0.05 | 0.53 | 46 | no |
| censored isotope areas against each run's measured detection curve | +0.06, +0.14 | −0.25 | 0.80 | 74 | yes |
| the isotope pattern checked on the recorded areas, not the censored ones | +0.03, +0.17 | −0.25 | 0.83 | 72 | yes |
| a dropout rate in the detection curve | +0.08, +0.04 | −0.26 | 0.87 | 72 | yes |
| transfers compete with their own traces read through a reordered envelope | +0.10, +0.08 | −0.24 | 0.85 | 64 | replaced (below) |
| transfers compete with the stronger of that and the shifted mass (with the search and placement changes of ebe7627, full run) | +0.05, +0.00 | −0.17 | 0.82 | 39 | yes |
| the transfer competition held within each run, not over the experiment (0662ff7, full run) | +0.07, −0.02 | −0.15 | 0.85 | 37 | replaced (below) |
| the transfer competition held within each sample, the runs of one SDRF source name: here the three injections of a level (02a50ae, full run) | +0.07, −0.00 | −0.16 | 0.83 | 38 | yes |

- **The fit** leaves out the scans where an isotope was not recorded, so that the missing flanks
  of a weak peak do not pull its area down. It fixes the middle of the series and breaks the
  bottom: there the remaining points are noise, and without the zeros they read high.
- **The same measurement for every run** of an elution group changes nothing: the bias of the
  transfers does not depend on where their apex lies, only on the isotope cosine.
- **The site margin** is kept for what it does to the site attribution: 128 of the matches at
  5 % are exact ties between two positions (S1 and T4 of SLHTLFGDK…). It costs 11 residue
  pairs and does not change accuracy, which in a dilution series it cannot: every cross-link
  changes alike, so a wrongly attributed site isomer leaves no error to see.
- **Censored isotope areas** take a scan without a centroid as an intensity below what the
  instrument records, not as zero and not as missing (a Tobit fit of a Gaussian of the run's
  peak width). With the threshold and the noise assumed at one detection limit, the result
  depends on that assumption: half or twice the noise moves the steps by up to 0.3 log2 and
  the residue pairs at every level by 17. The runs say how they record instead: where the
  strongest isotope of an identified feature is high, it predicts the weak isotopes of the
  same scan, and the share recorded rises slowly, from about a quarter at one detection limit
  (other ions within the tolerance) to half at about 2.7 and nearly all at 10. Fitted per
  run, this log-normal curve sets the censored fit with nothing assumed; it is the one kept.
- **The dropout rate.** Among strong isotopes the share recorded tops out at 96 to 99 %, not
  100 %. Without a term for that, every missed scan of a strong peak was an intensity below
  the threshold to the censored fit, and the transfers, whose peaks miss more scans, read
  low. Fitted per run with the rest of the curve, it narrows the step from 0.5× to 0.9×
  from +0.17 to +0.04.
- **The isotope pattern** is checked on the recorded areas. Checked on the censored ones, it
  saw a weak isotope with a few centroids as a whole peak just below the threshold, and on
  the [Clasen runs](#two-samples-that-share-no-cross-link), in a complex background, 6 % of
  the identified features failed it. On the dilution it changes little.
- **A transfer decoy at the same mass at another time**, clear of the windows of the other
  elution groups of the peptide pair (its site isomers), was tried on the reaction
  replicates against the decoy at a shifted mass. In a digest of one protein the m/z of a
  cross-link at a random time holds even less than a shifted mass: the transfer q-values fell
  (median 0.014 against 0.022), 7 % more transfers were accepted and the centred CV rose from
  25.5 % to 26.8 % (at 4c5a440). Not kept.
- **A transfer decoy that reads the transfer's own traces.** The decoy at a shifted mass
  rarely finds a feature, so nearly every transfer passed its competition. The decoy kept
  instead measures the transfer's own isotope traces, at the same m/z and time, with the
  shares of the envelope reordered (first, last, second, second to last, …): noise fits that
  envelope as well as the true one, the ion's signal does not. It accepts fewer transfers
  (residue pairs at every level 72 → 64) and better ones: at the same completeness, 64, the
  feature-score sweep of the version before reads the 0.1× level against 0.9× with an
  absolute error of 0.49 and a CV of 15 %, the reordered decoy with 0.38 and 13 %. On the
  injection replicates the precursors in every run fell from 245 to 234 and their CV from
  12.5 % to 11.5 %; on the [loading series](#a-second-dilution-the-matzinger-loading-series),
  which no setting was chosen on, the spread of the step from 50 to 100 ng fell from 1.50 to
  1.08 log2. Measured with the quantification step alone, like the rows above.
- **But the reordered envelope alone is no null for an absent ion.** An unrelated ion at the
  transfer's m/z has an isotope pattern of its own, which fits the true envelope better than
  the reordered one, so such a transfer wins its competition however absent the cross-link
  is (found in review). A synthetic test transfers 40 absent ions into a run where an
  unrelated ion of peptide-like pattern sits at the transfer's m/z, at its shifted-mass
  decoy's, at both or at neither: against the reordered envelope alone 20 are accepted at a
  q-value of 0.05. A transfer now competes with the stronger of the two decoys, the shifted
  mass for unrelated ions (as likely at a random m/z as at the transfer's) and the reordered
  envelope for noise; in the test none is accepted. On the loading series the second decoy
  costs 20 of 1,276 accepted transfers and moves no step or spread by more than 0.03 log2.
  On the HSA dilution it costs much more: 2,920 transfers at q ≤ 0.05 against 4,305, and 39
  residue pairs at every level against 64. The digest of one protein fills the m/z space
  with its own ions, so the shifted mass often meets one, as the transfer's own m/z can. What
  is left is more accurate: absolute errors against 0.9× of 0.28, 0.35 and 0.24 against 0.38,
  0.45 and 0.29, the median errors within 0.05 of zero at every level below 0.9× (−0.23 at
  0.3× before), and the CV at 0.1× 10 % against 13 %: the transfers it removes were biased,
  as values read off another ion would be.
- **The transfer competition within each run.** One competition over every transfer of the
  experiment let a run's transfers be judged by the decoys of all runs. Where a run lacks
  the cross-links of the others, its absent candidates raised the q-values of every run: on
  the [runs of another linker](#runs-of-another-linker) no transfer passed 0.05. Within each
  run, as the design planned (D4), a run's q-values are its own. On this dilution, where
  every run holds every cross-link, it costs 2 residue pairs at every level (37 against 39)
  and moves the median errors against 0.9× at 0.1× and 0.3× from +0.00 and −0.05 to +0.13
  and −0.16 (absolute errors 0.33 and 0.38 against 0.28 and 0.35); the spread of the first
  step falls from 0.18 to 0.13. On the loading series it removes the weak transfers of the
  low loads (44 values at 25 ng against 98) and halves the spread of the step from 50 to
  100 ng.
- **The transfer competition within each sample.** Alone, a weak run reaches no low q-value:
  with few candidates its q-values, (d + 1)/t, move in coarse steps, and on this dilution one
  of the three 0.1× runs reached nothing below 0.082 and received no transfer. The runs of one sample hold the same cross-links, so a run of another sample
  still cannot raise their q-values when the runs of each sample compete together. The
  sample is the SDRF's `source name`; without an SDRF each run is its own. On this dilution,
  with each level a sample, the weak run receives 25 transfers, the residue pairs with a
  value in all 15 runs rise from 19 to 27 and those at every level from 37 to 38, and the
  absolute errors against 0.9× move by 0.02 or less (0.35, 0.37 and 0.25). On the
  [replicates](#replicates-of-one-sample) the precursors in every run rise from 168 to 199
  (injections) and from 116 to 161 (reactions) at CVs within 0.4 points. On the runs of
  [another linker](#runs-of-another-linker) none receives a transfer at any threshold up to
  0.5, and at 0.05 the counts are within 2 % of those per run; at 0.01, where the DSSO runs
  pass more transfers (481 against 244, and 405 against 369), the wrong identities carried
  into them are 3.3 % in the DSBU design (1.6 % per run) and 1.2 % in the CDI design (2.7 %). On the [two
  libraries](#runs-of-another-library-some-cross-links-present-others-absent) the
  main-library runs lose their transfers at 0.05 (none, against 154 into one of them) and the
  enrichable-library runs gain (454 against 377); from 0.1 up the two competitions report
  within 3 % of each other. No setting of the change was chosen on any of these runs.
- **The mass error of a transfer** was measured as a term for the transfer score: the
  intensity-weighted deviation of a feature's centroids from the m/z they were looked for at.
  On this dilution it does not tell a transfer from its decoy: the robust standard deviation
  around each run's median is 3.8 ppm for the transfers and 3.6 ppm for their decoys, and 46 %
  and 44 % lie more than 3 ppm from it, the transfers at a q-value below 0.01 included. Only
  strong identified features are accurate to about 1 ppm; transfers are weak, and at their
  intensities the centroids are no more accurate than those at the decoy's m/z. Not kept.
- **What else could tell the weak 0.1× transfers from their decoys** was looked for in the
  runs at c499f3c, with a competition per run, and nothing was found to use. In the 0.1× run
  that reached no transfer q-value below 0.082, 8 of the 40 best scores are decoys, about half at a shifted mass and half the
  reordered envelope. A feature on the peak of an identified linear peptide would be neither
  the transfer's nor its decoy's, but the 117 linear peptides that anchor the alignment hold
  none of the features measured. A spectrum match of the transfer's peptide pair and charge
  below the threshold, inside its peak, would support it, but of the 645 site-resolved
  transfers with a feature in the 0.1× runs 3 have one at a match q-value from 0.05 to 0.2
  and 11 from 0.2 to 0.5: the weak precursors of these runs were rarely fragmented. Nor does
  it help to let the charges of an elution group compete together, their scores and those of
  their decoys summed (simulated on the feature table): four in five transferred groups have
  one charge, and with fewer competitors per run the one added decoy of the q-value weighs
  more, so two of the three 0.1× runs accept no transfer and 23 residue pairs have a value at
  every level, against 37. A weak run needs more competitors, not fewer: those of the other
  runs of its sample (above).
- Centring the replicate runs is in the [replicates](#replicates-of-one-sample) section.

### Replicates of one sample

`hsa_replicates` is a second set of runs of cross-linked HSA, of another year: ten injections
of one digest and ten separate cross-linking reactions. Each group is run as an experiment of
its own (`xlq.andes --group`, 31 GB of raw files a group), with the settings of the dilution
series, by andes at 02a50ae, the version of the dilution numbers above, the ten runs of a group
one sample of the SDRF the harness writes. The
reference is Skyline's published CV report of the same runs.
Its areas are not published, so only the CVs can be set next to each other, and they are not
the same quantity: the report gives the CV of the monoisotopic peak of every precursor of the
document, with a peak placed in every run; andes gives the CV of its envelope quantity over
the precursors it has in every run.

<!-- BEGIN generated: xl-quant-hsa-replicates-andes (docs/benchmarks/render.py) -->
| replicates | runs | Skyline report: precursors | median CV | andes: precursors in every run | median CV | median CV, runs centred | without transfers | median CV | every elution group (diagnostic) | median CV | residue pairs in every run | share of its residue pairs | median CV | residue pairs called changed between halves |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| injection | 10 | 518 | 13.8 % | 199 | 10.5 % | 10.0 % | 21 | 7.5 % | 381 | 13.8 % | 91 | 61 % | 8.9 % | 0 of 123 |
| reaction | 10 | 533 | 33.0 % | 161 | 37.5 % | 22.3 % | 41 | 37.5 % | 242 | 37.5 % | 73 | 40 % | 33.8 % | 0 of 133 |
<!-- END generated: xl-quant-hsa-replicates-andes -->

- **Injection replicates.** The site-resolved precursors that andes has in all ten runs have a
  lower median CV than the report's (10.5 % against 13.8 %), and there are fewer than half as
  many of them (199 against 518). With the groups whose sites are not resolved (the report
  counts site isomers as precursors too), there are 381 at 13.8 %.
- **Match between runs makes the set complete.** Without transfers, few precursors have a
  value in every run. The transfers of the ten runs of a group compete together, as the runs
  of one sample: 199 precursors are in every injection run and 161 in every reaction run.
  Held within each run, the weaker runs kept fewer transfers (168 and 116, at c499f3c); with
  one competition over the experiment, as at first, there were 199 and 164. The CVs move by
  0.5 points or less between the three.
- **No false differential call.** Between two halves of the ten injections, split so that a
  drift over the injection order cancels, no residue pair is called changed.
- **Reaction replicates.** As measured, andes has the higher CV, 37.5 % against the report's
  33.0 %. The ten reactions differ in overall signal: the offset of each run from the group
  spans 1.1 log2 in the andes values (−0.49 to +0.63; 0.18 among the injections), which alone
  makes a CV of 26 %. The paper gives its replicate areas "after integration and
  normalization" (Müller et al., J. Am. Soc. Mass Spectrom. 2018, Fig. 2) without naming the
  method, and the report does not say which areas its CVs are of.
- **The offsets are signal, not error.** They follow the cross-link matches of each run at
  5 %, counted before any MS1 measurement
  ([`xl_quant_hsa_replicates_identified.json`](../../results/xl_quant_hsa_replicates_identified.json)):

<!-- BEGIN generated: xl-quant-hsa-replicates-offsets (docs/benchmarks/render.py) -->
| replicates | offset of each run (log2, in run order) | cross-link matches of each run (before measurement) | correlation | CV of the offsets alone |
|---|---|---|---:|---:|
| injection | +0.06, +0.08, +0.06, +0.09, +0.02, +0.01, +0.03, -0.01, -0.07, -0.09 | 405, 418, 395, 398, 419, 438, 433, 421, 387, 374 | 0.40 | 4 % |
| reaction | -0.38, +0.23, +0.06, -0.38, +0.36, +0.02, -0.49, +0.37, +0.63, -0.22 | 363, 533, 500, 444, 566, 523, 405, 579, 612, 473 | 0.95 | 26 % |
<!-- END generated: xl-quant-hsa-replicates-offsets -->

  Every tool's raw areas carry them. Added in quadrature, the CV of the offsets (26 %), the
  injection CV of the report (13.8 %) and the variation of single cross-links from reaction
  to reaction (about 20 %: andes's centred reaction CV of 22.3 % beside its centred injection
  CV of 10.0 %, a property of the reactions, not of a tool) give about 36 % for raw areas:
  close to what andes reads raw (37.5 %), and not far above the report's 33.0 %. The
  quadrature alone does not settle which areas the report's CVs are of; the paper's statement
  that its replicate areas are normalised does.
- **With the runs centred** (each run shifted by its offset, the median deviation of its
  precursors from their group means; column "runs centred"), the CV of andes is 22.3 % for
  the reactions and 10.0 % for the injections, which the shift barely changes. Against a
  normalised report, andes is the more precise in both groups; were the report's reaction CV
  of raw areas, andes's raw CV would be 4.5 points above it.
- Result files: [`xl_quant_hsa_replicates_andes.json`](../../results/xl_quant_hsa_replicates_andes.json)
  and the run record of each group, `xl_quant_hsa_replicates_<group>_andes_run.json`.

### A second dilution: the Matzinger loading series

`loading_matzinger` is a dataset that no setting of andes was chosen on (andes at c499f3c; its
runs are each a sample of their own, so the competition per sample of 02a50ae, the version of
the other andes numbers on this page, is the competition per run there): a synthetic library of
DSSO cross-linked peptides of known composition (Matzinger et al., Anal. Chem. 2022), loaded at
eight amounts from 10 to 800 ng on an Orbitrap Exploris 480, one injection each. It differs
from the HSA dilution in lab, instrument, linker (MS-cleavable) and sample. andes ran with
default settings and the linker (`DSSO`), at the default residue-pair FDR of 1 %
([`xl_quant_loading_matzinger_andes.json`](../../results/xl_quant_loading_matzinger_andes.json),
[run record](../../results/xl_quant_loading_matzinger_andes_run.json),
[MS1 signal](../../results/xl_quant_loading_matzinger_signal.json)). The reference is what the
authors published with the runs: Proteome Discoverer results of MS Annika with apQuant
label-free quantification, one `.pdResult` per run, each run processed on its own (read by
`xlq.pdresult`: target cross-links at MS Annika's High confidence, 1 % FDR, and the apQuant areas
of their matches).

<!-- BEGIN generated: xl-quant-loading-runs (docs/benchmarks/render.py) -->
| load | nominal log2 against 800 ng | MS1 signal, log2 against 800 ng | MS Annika + apQuant: values | andes: identified values | andes: values with transfers |
|---|---:|---:|---:|---:|---:|
| 10 ng | -6.32 | -7.42 | 0 | 2 | 55 |
| 25 ng | -5.00 | -5.84 | 8 | 22 | 44 |
| 50 ng | -4.00 | -4.65 | 16 | 53 | 53 |
| 100 ng | -3.00 | -3.27 | 272 | 259 | 497 |
| 200 ng | -2.00 | -1.82 | 469 | 414 | 607 |
| 400 ng | -1.00 | -0.54 | 631 | 471 | 650 |
| 600 ng | -0.41 | -0.09 | 681 | 511 | 657 |
| 800 ng | +0.00 | +0.00 | 673 | 520 | 660 |
<!-- END generated: xl-quant-loading-runs -->

- **The loads are not what reached the instrument.** The MS1 signal of the runs, the median
  summed intensity of a scan over the elution window (`xlq.signal`, which no quantification
  enters), falls faster than the load below 100 ng and flattens above 200 ng. The identified
  values follow it. The nominal ratios are therefore no truth here, and the steps below are
  read by their spread.
- **The two lowest loads are thin.** With 2 and 22 identified cross-link values they have
  fewer than the 50 anchors of the joint alignment. They are placed afterwards by a straight
  line through their anchors, and the 10 ng run takes the peak width and detection curve of
  all runs together. Without these two fallbacks the 10 ng run was not measured at all, and
  neither run had a residue-pair value: no transfer went into them, and their own features,
  off the common time scale, lost the link sites to the groups of the other runs. Now they
  hold 55 and 44 values, and 17 residue pairs have a value at all eight loads (24 with one
  transfer competition over the experiment, which let the weak transfers of these runs
  through on the strength of the others).

The steps between neighbouring loads, with the error of the median step against the nominal
ratio and the spread of the residue pairs' steps around it, as in the HSA tables, each row on
its own residue pairs:

<!-- BEGIN generated: xl-quant-loading-steps (docs/benchmarks/render.py) -->
| step | nominal log2 ratio | MS1 signal: error of the step | MS Annika + apQuant (published, each run on its own): error of the median step | spread | andes, site-resolved elution groups: error of the median step | spread | andes, the same without transfers: error of the median step | spread | andes, transfers the run detects: error of the median step | spread |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 to 25 ng | +1.32 | +0.26 | — | — | +0.83 [+0.64, +0.88] (17) | 0.09 [0.04, 0.34] | +0.00 [-0.66, +0.66] (2) | 0.66 [0.00, 0.66] | +0.83 [+0.64, +0.88] (17) | 0.09 [0.04, 0.32] |
| 25 to 50 ng | +1.00 | +0.19 | +0.64 [-0.13, +2.10] (3) | 0.76 [0.00, 0.76] | +0.65 [+0.48, +0.80] (18) | 0.18 [0.09, 0.49] | +0.63 [+0.51, +0.77] (15) | 0.16 [0.02, 0.25] | +0.65 [+0.48, +0.80] (18) | 0.18 [0.09, 0.49] |
| 50 to 100 ng | +1.00 | +0.38 | +0.57 [-0.82, +0.76] (9) | 0.34 [0.01, 1.49] | +0.40 [+0.09, +0.98] (25) | 0.55 [0.28, 1.40] | +0.54 [+0.13, +1.11] (25) | 0.68 [0.32, 1.40] | +0.40 [+0.09, +0.98] (25) | 0.55 [0.28, 1.40] |
| 100 to 200 ng | +1.00 | +0.45 | +0.83 [+0.66, +0.99] (149) | 0.40 [0.33, 0.54] | +1.09 [+1.05, +1.17] (206) | 0.28 [0.21, 0.34] | +1.06 [+1.00, +1.16] (144) | 0.30 [0.23, 0.35] | +1.07 [+1.03, +1.13] (202) | 0.28 [0.23, 0.34] |
| 200 to 400 ng | +1.00 | +0.27 | +0.63 [+0.54, +0.70] (253) | 0.39 [0.32, 0.46] | +0.76 [+0.70, +0.82] (229) | 0.26 [0.21, 0.30] | +0.73 [+0.65, +0.78] (194) | 0.26 [0.20, 0.33] | +0.73 [+0.69, +0.80] (223) | 0.24 [0.20, 0.31] |
| 400 to 600 ng | +0.58 | -0.13 | +0.03 [-0.02, +0.07] (318) | 0.35 [0.30, 0.41] | +0.07 [+0.02, +0.15] (233) | 0.28 [0.24, 0.31] | +0.07 [+0.02, +0.13] (215) | 0.26 [0.22, 0.29] | +0.08 [+0.02, +0.16] (231) | 0.29 [0.25, 0.31] |
| 600 to 800 ng | +0.41 | -0.32 | -0.31 [-0.35, -0.28] (324) | 0.23 [0.19, 0.27] | -0.26 [-0.30, -0.21] (234) | 0.17 [0.14, 0.21] | -0.26 [-0.31, -0.24] (222) | 0.18 [0.15, 0.22] | -0.25 [-0.29, -0.21] (233) | 0.16 [0.14, 0.20] |
<!-- END generated: xl-quant-loading-steps -->

andes minus the published values on the residue pairs both have, with paired bootstrap
intervals:

<!-- BEGIN generated: xl-quant-loading-contrast (docs/benchmarks/render.py) -->
| step | andes − MS Annika + apQuant: residue pairs | difference of the median step | difference of the spread |
|---|---:|---:|---:|
| 10 to 25 ng | 0 | — | — |
| 25 to 50 ng | 1 | +0.04 [+0.04, +0.04] | +0.00 [+0.00, +0.00] |
| 50 to 100 ng | 5 | -0.27 [-0.38, -0.08] | +0.18 [+0.00, +0.24] |
| 100 to 200 ng | 73 | +0.24 [+0.00, +0.50] | -0.28 [-0.42, -0.06] |
| 200 to 400 ng | 110 | +0.06 [-0.10, +0.16] | -0.18 [-0.33, -0.08] |
| 400 to 600 ng | 132 | +0.03 [-0.12, +0.10] | -0.17 [-0.31, -0.06] |
| 600 to 800 ng | 138 | +0.01 [-0.05, +0.09] | -0.06 [-0.12, +0.02] |
<!-- END generated: xl-quant-loading-contrast -->

- **From 100 ng up, the spread is that of the HSA dilution.** The residue pairs' steps scatter
  around the median step by 0.16 to 0.30 log2 (HSA: 0.23 to 0.38), with and without
  transfers alike, and the median steps of the three views agree within 0.03.
- **Below 50 ng, the cross-links seen are the strong ones.** The steps from 10 to 25 and from
  25 to 50 ng spread by 0.09 and 0.18 log2 over 17 and 18 residue pairs, nearly all of them
  transfers into the two thin runs.
- **The steps follow the MS1 signal, larger.** Where the signal steps exceed the nominal ratio
  (10 to 400 ng) the steps of andes exceed it more, by 0.5 to 0.6 log2 (50 to 100 ng: by
  0.02); where the signal flattens (400 to 800 ng) they agree with it within 0.2. The summed MS1 signal also holds
  ions that do not scale with the load (contaminants, solvent), which flatten its steps where
  the library is weak, so it gives the direction of the delivery but not its size.
- **50 to 100 ng is the noisy step.** It spreads by 0.68 log2 on 25 identified residue pairs
  and by 0.55 with transfers (1.12 with one transfer competition over the experiment, 1.50
  with the decoy at a shifted mass alone, [what was tried](#what-was-tried)).
- **The published values** have no step below 50 ng that more than a few residue pairs reach,
  since each run keeps only its own identifications. On the residue pairs both tools have,
  the spread of andes is smaller by 0.17 to 0.28 log2 on the steps from 100 to 600 ng, each
  paired interval below zero, and by 0.06 [−0.12, +0.02] from 600 to 800 ng. The median
  steps differ by +0.24 [+0.00, +0.50] from 100 to 200 ng and by at most 0.06 above.

**On the same peaks** (the same peptides, link sites and charge in the same run, one value of
each tool, the andes apex within apQuant's peak bounds), the two quantifications agree:

<!-- BEGIN generated: xl-quant-loading-same-peak (docs/benchmarks/render.py) -->
| step (nominal) | andes (364 precursors): error of the median step | spread | MS Annika + apQuant, same peaks: error of the median step | spread | andes − apQuant: median step (paired) | spread (paired) |
|---|---:|---:|---:|---:|---:|---:|
| 25 to 50 ng (+1.00) | +0.52 [+0.52, +0.52] (1) | 0.00 [0.00, 0.00] | +0.64 [+0.64, +0.64] (1) | 0.00 [0.00, 0.00] | -0.12 [-0.12, -0.12] | +0.00 [+0.00, +0.00] |
| 50 to 100 ng (+1.00) | +0.65 [-1.14, +1.01] (6) | 0.36 [0.00, 1.04] | +0.73 [-0.82, +1.06] (6) | 0.34 [0.00, 0.87] | -0.08 [-0.32, -0.05] | +0.02 [-0.05, +0.17] |
| 100 to 200 ng (+1.00) | +1.06 [+0.85, +1.22] (55) | 0.32 [0.23, 0.43] | +1.08 [+0.89, +1.16] (55) | 0.34 [0.21, 0.45] | -0.03 [-0.14, +0.12] | -0.02 [-0.11, +0.10] |
| 200 to 400 ng (+1.00) | +0.71 [+0.65, +0.80] (91) | 0.21 [0.17, 0.30] | +0.74 [+0.67, +0.82] (91) | 0.23 [0.19, 0.32] | -0.03 [-0.10, +0.04] | -0.02 [-0.10, +0.04] |
| 400 to 600 ng (+0.58) | +0.03 [-0.03, +0.11] (103) | 0.29 [0.20, 0.36] | +0.00 [-0.09, +0.08] (103) | 0.27 [0.19, 0.33] | +0.03 [-0.02, +0.10] | +0.02 [-0.05, +0.09] |
| 600 to 800 ng (+0.41) | -0.26 [-0.32, -0.21] (112) | 0.18 [0.13, 0.22] | -0.28 [-0.31, -0.23] (112) | 0.14 [0.11, 0.19] | +0.02 [-0.04, +0.06] | +0.03 [-0.03, +0.07] |
<!-- END generated: xl-quant-loading-same-peak -->

- On the four steps from 100 ng up (55 to 112 precursors), the paired differences of the
  median steps and of the spreads are within 0.03 log2, and every one of their intervals holds
  zero. Precursors of another modified form, with the same peptides, sites and charge but
  another m/z, are not paired (450 pairs left out).
- The difference between the views of each tool's own values is therefore one of which values
  each reports, not of measurement: the published values include the identifications of every
  run at its own FDR, andes the site-resolved groups of the experiment at one FDR, and the
  transfers.
- Both tools read the steps from 100 to 400 ng larger than the MS1 signal, so that excess is in
  the runs.

Values of cross-links outside the library, which are identification errors whether
identified in a run or transferred into it:

<!-- BEGIN generated: xl-quant-loading-identities (docs/benchmarks/render.py) -->
| values | identified | outside the library | share | transferred | outside the library | share |
|---|---:|---:|---:|---:|---:|---:|
| MS Annika + apQuant (published) | 2,750 | 75 | 2.7 % | 0 | 0 | — |
| andes, site-resolved elution groups | 2,252 | 26 | 1.2 % | 971 | 22 | 2.3 % |
| andes, every elution group | 2,353 | 26 | 1.1 % | 1,097 | 22 | 2.0 % |
<!-- END generated: xl-quant-loading-identities -->

- **Identified values:** 1.2 % outside the library for andes, at a residue-pair FDR of 1 %
  over the experiment; 2.7 % for the published values, at MS Annika's 1 % in each run on its
  own, whose errors add up over eight runs.
- **Transfers:** 2.3 %. A wrong identification of one run is measured in every other run, so
  the transfers carry the identification errors at a higher share. The transfer q-value
  competes a transfer's peak against its decoy and does not see whether the identification
  behind it was right; that is the residue-pair FDR's to control.

### Two samples that share no cross-link

The two Clasen runs (`transfer_clasen`) hold recombinant interaction groups of different
batches, so a value transferred from one into the other would be false. andes with default
settings, residue pairs at 1 %
([`xl_quant_transfer_clasen_andes.json`](../../results/xl_quant_transfer_clasen_andes.json),
[run record](../../results/xl_quant_transfer_clasen_andes_run.json)):

<!-- BEGIN generated: xl-quant-clasen-andes (docs/benchmarks/render.py) -->
| | count |
|---|---:|
| runs with a truth | 2 |
| residue pairs quantified (site-resolved) | 1,071 |
| values from an identification in the run | 1,781 |
| of these, of a residue pair outside the run's interaction groups | 0 |
| values transferred between the runs | 0 |
| of these, false | 0 |
<!-- END generated: xl-quant-clasen-andes -->

- **Nothing is transferred.** The runs share one linear peptide without a variable
  modification and no cross-link, so andes cannot put them on one time scale, and without a
  common time scale it does not look for a cross-link in the other run. This is the outcome
  the design wants for unrelated samples; it is not a measured false-transfer rate.
- **A rate needs runs that share some cross-links and lack others.** The dilution runs share
  all, these two share none; the [runs of another linker](#runs-of-another-linker) below
  are of that kind.

### Runs of another linker

PXD029252 holds the same synthetic peptide library cross-linked with DSSO and with other
linkers, measured on Q Exactive HF-X instruments. Two designs take three DSSO runs and three runs
of another linker each: DSBU (`transfer_linkers_matzinger`) and CDI (`transfer_cdi_matzinger`);
five of the six runs of each are on one instrument and LC system. Searched for DSSO, the runs of
the other linker hold none of the searched cross-links: their precursors differ by the linker's
mass. Yet the linear library peptides are those of the DSSO runs, so andes aligns all six runs
and looks for every DSSO cross-link in the other runs too. Every transfer into such a run is
false for certain. Residue pairs at 1 %, one quantification run per transfer threshold, since
acceptance and the claims of one peak by two elution groups depend on it
([`xl_quant_transfer_linkers_matzinger_andes.json`](../../results/xl_quant_transfer_linkers_matzinger_andes.json),
[run record](../../results/xl_quant_transfer_linkers_matzinger_andes_run.json);
[`xl_quant_transfer_cdi_matzinger_andes.json`](../../results/xl_quant_transfer_cdi_matzinger_andes.json),
[run record](../../results/xl_quant_transfer_cdi_matzinger_andes_run.json)).

The DSBU design decided how transfers compete. With one competition over every transfer of the
experiment, the first implementation, it accepted no transfer at the default 0.05: the absent
candidates of the DSBU runs, and the decoys that meet the unrelated ions there, set the
q-values of the transfers into the DSSO runs too (smallest q-value 0.08; at a threshold of
0.1, 457 transfers, 45 of them false for certain). The competition was then held within each
run, as the design planned (D4). The CDI design is the check on data that took no part in
that decision: its runs were fetched and measured only after the change was committed. Since
02a50ae the runs of one sample, the SDRF's source name, compete together, here the three runs
of each linker; nothing of that change was chosen on these runs.

The transfers andes reports, site-resolved, at each threshold, DSBU design:

<!-- BEGIN generated: xl-quant-linker-reported (docs/benchmarks/render.py) -->
| `--quant-transfer-fdr` of the run | transfers into DSSO runs | of these, outside the library | transfers into DSBU runs | all transfers | false for certain | share |
|---|---:|---:|---:|---:|---:|---:|
| 0.01 | 481 | 16 | 0 | 481 | 16 | 3.3 % |
| 0.05 | 639 | 22 | 0 | 639 | 22 | 3.4 % |
| 0.1 | 774 | 24 | 0 | 774 | 24 | 3.1 % |
| 0.2 | 794 | 28 | 0 | 794 | 28 | 3.5 % |
| 0.5 | 794 | 28 | 0 | 794 | 28 | 3.5 % |
<!-- END generated: xl-quant-linker-reported -->

CDI design, held out:

<!-- BEGIN generated: xl-quant-cdi-reported (docs/benchmarks/render.py) -->
| `--quant-transfer-fdr` of the run | transfers into DSSO runs | of these, outside the library | transfers into CDI runs | all transfers | false for certain | share |
|---|---:|---:|---:|---:|---:|---:|
| 0.01 | 405 | 5 | 0 | 405 | 5 | 1.2 % |
| 0.05 | 673 | 19 | 0 | 673 | 19 | 2.8 % |
| 0.1 | 762 | 22 | 0 | 762 | 22 | 2.9 % |
| 0.2 | 789 | 25 | 0 | 789 | 25 | 3.2 % |
| 0.5 | 789 | 25 | 0 | 789 | 25 | 3.2 % |
<!-- END generated: xl-quant-cdi-reported -->

Every transfer andes scored, before acceptance and peak claims, at limits of its q-value
(`table-attempts`). These are the transfers the q-value is computed over. A transfer into a run
of the other linker is a false peak; one of a cross-link outside the library is a wrong
identification carried into a DSSO run, which the transfer q-value does not judge. A row whose
link sites are not resolved counts as outside the library only when its peptide pair is a
library pair at none of their positions. DSBU design:

<!-- BEGIN generated: xl-quant-linker-calibration (docs/benchmarks/render.py) -->
| `quant_q` at most | scored transfers | into DSBU runs | share | outside the library, in DSSO runs | share of both |
|---|---:|---:|---:|---:|---:|
| 0.01 | 505 | 0 | 0.0 % | 16 | 3.2 % |
| 0.05 | 703 | 0 | 0.0 % | 23 | 3.3 % |
| 0.1 | 896 | 0 | 0.0 % | 26 | 2.9 % |
| 0.2 | 922 | 0 | 0.0 % | 31 | 3.4 % |
| 0.3 | 922 | 0 | 0.0 % | 31 | 3.4 % |
| 0.5 | 922 | 0 | 0.0 % | 31 | 3.4 % |
| 1 | 1,354 | 432 | 31.9 % | 31 | 34.2 % |
<!-- END generated: xl-quant-linker-calibration -->

CDI design:

<!-- BEGIN generated: xl-quant-cdi-calibration (docs/benchmarks/render.py) -->
| `quant_q` at most | scored transfers | into CDI runs | share | outside the library, in DSSO runs | share of both |
|---|---:|---:|---:|---:|---:|
| 0.01 | 413 | 0 | 0.0 % | 5 | 1.2 % |
| 0.05 | 704 | 0 | 0.0 % | 19 | 2.7 % |
| 0.1 | 821 | 0 | 0.0 % | 24 | 2.9 % |
| 0.2 | 862 | 0 | 0.0 % | 28 | 3.2 % |
| 0.3 | 862 | 0 | 0.0 % | 28 | 3.2 % |
| 0.5 | 862 | 0 | 0.0 % | 28 | 3.2 % |
| 1 | 1,026 | 164 | 16.0 % | 28 | 18.7 % |
<!-- END generated: xl-quant-cdi-calibration -->

Per run at the default threshold 0.05, DSBU design:

<!-- BEGIN generated: xl-quant-linker-runs (docs/benchmarks/render.py) -->
| run | linker | identified | of these, cannot be in the run | transferred | of these, cannot be in the run |
|---|---|---:|---:|---:|---:|
| `20210203_QExHFX3_RSLC10_DSSO_mainlib_rep1` | DSSO | 701 | 10 | 197 | 5 |
| `20210319_QExHFX2_RSLC3_DSSO_mainlib_rep3` | DSSO | 853 | 12 | 182 | 7 |
| `20210409_QExHFX2_RSLC3_DSSO_mainlib_rep2` | DSSO | 726 | 5 | 260 | 10 |
| `20210122_QExHFX2_RSLC3_DSBU_mainlib_rep1` | DSBU | 0 | 0 | 0 | 0 |
| `20210315_QExHFX2_RSLC3__DSBU_mainlib_rep2` | DSBU | 1 | 1 | 0 | 0 |
| `20210319_QExHFX2_RSLC3__DSBU_mainlib_rep3` | DSBU | 0 | 0 | 0 | 0 |
<!-- END generated: xl-quant-linker-runs -->

CDI design:

<!-- BEGIN generated: xl-quant-cdi-runs (docs/benchmarks/render.py) -->
| run | linker | identified | of these, cannot be in the run | transferred | of these, cannot be in the run |
|---|---|---:|---:|---:|---:|
| `20210203_QExHFX3_RSLC10_DSSO_mainlib_rep1` | DSSO | 694 | 9 | 207 | 4 |
| `20210319_QExHFX2_RSLC3_DSSO_mainlib_rep3` | DSSO | 849 | 11 | 195 | 7 |
| `20210409_QExHFX2_RSLC3_DSSO_mainlib_rep2` | DSSO | 725 | 5 | 271 | 8 |
| `20210122_QExHFX2_RSLC3_CDI_mainlib_rep1` | CDI | 0 | 0 | 0 | 0 |
| `20210315_QExHFX2_RSLC3_CDI_mainlib_rep2` | CDI | 0 | 0 | 0 | 0 |
| `20210319_QExHFX2_RSLC3_CDI_mainlib_rep3` | CDI | 0 | 0 | 0 | 0 |
<!-- END generated: xl-quant-cdi-runs -->

- **A run that lacks every cross-link receives no transfer.** Among absent candidates the
  decoys win as often as the targets, so the q-values of a sample of such runs stay high: no
  transfer into a run of the other linker has a q-value of 0.5 or less, in either design.
  With a competition per run (c499f3c), two transfers entered a DSBU run at 0.5.
- **The DSSO runs get their transfers.** 639 at the default 0.05 in the DSBU design and 673 in
  the held-out CDI design, where the competition over the experiment gave none (648 and 666
  with a competition per run). At 0.01 the three DSSO runs together pass 481 and 405, against
  244 and 369 per run.
- **What these designs do not measure.** They test runs that lack all of the searched
  cross-links. A run that holds some and lacks others, where absent and present candidates
  compete in one run, is the [design of two libraries](#runs-of-another-library-some-cross-links-present-others-absent)
  below.
- **Wrong identities.** About 3 % of the transfers into DSSO runs are of cross-links outside
  the library (22 of 639 and 19 of 673 at 0.05), against 1.2 % of the identified values (27 of
  2,281 in the DSBU design, and one DSSO cross-link identified in a DSBU run). A wrong
  identification of one run is measured in the others; the transfer q-value judges the peak,
  not the identification, which is the residue-pair FDR's to control. At 0.01 the share is
  3.3 % in the DSBU design (16 of 481; 1.6 % with a competition per run, 4 of 244) and 1.2 %
  in the CDI design (5 of 405; 2.7 %, 10 of 369): none of these is a false peak, and the two
  designs move in opposite directions.

### Runs of another library: some cross-links present, others absent

The designs above test runs that lack every searched cross-link. A run that holds some of the
cross-links of the other runs and lacks the rest, where present and absent candidates compete in
one run, needs runs of partly overlapping samples. PXD029252 holds two synthetic libraries
cross-linked with DSSO: the main library (100 peptides, 1,017 linked pairs) and the enrichable
library (64 of the same peptides in other groups, 512 pairs, 212 of them also main-library
pairs). `transfer_libraries_matzinger` takes three DSSO runs of each; each run's truth is its
own library. A transfer of a pair that only the other library holds is a false peak; one of a
pair of neither library is a wrong identification. The runs were fetched and measured after
every change on this page, with the settings of the other designs
([`xl_quant_transfer_libraries_matzinger_andes.json`](../../results/xl_quant_transfer_libraries_matzinger_andes.json),
[run record](../../results/xl_quant_transfer_libraries_matzinger_andes_run.json)).

The transfers andes reports, site-resolved, at each threshold:

<!-- BEGIN generated: xl-quant-libraries-reported (docs/benchmarks/render.py) -->
| `--quant-transfer-fdr` of the run | into main-library runs | false peaks | wrong identities | into enrichable-library runs | false peaks | wrong identities | all transfers | false peaks | wrong identities |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | — | — |
| 0.05 | 0 | 0 | 0 | 454 | 16 | 2 | 454 | 3.5 % | 0.4 % |
| 0.1 | 471 | 19 | 7 | 548 | 45 | 3 | 1,019 | 6.3 % | 1.0 % |
| 0.2 | 703 | 55 | 9 | 659 | 81 | 4 | 1,362 | 10.0 % | 1.0 % |
| 0.5 | 972 | 175 | 10 | 940 | 293 | 6 | 1,912 | 24.5 % | 0.8 % |
<!-- END generated: xl-quant-libraries-reported -->

Every transfer andes scored, before acceptance and peak claims, at limits of its q-value:

<!-- BEGIN generated: xl-quant-libraries-calibration (docs/benchmarks/render.py) -->
| `quant_q` at most | scored transfers | false peaks | share | wrong identities | share of both |
|---|---:|---:|---:|---:|---:|
| 0.01 | 0 | 0 | — | 0 | — |
| 0.05 | 480 | 19 | 4.0 % | 2 | 4.4 % |
| 0.1 | 1,098 | 71 | 6.5 % | 10 | 7.4 % |
| 0.2 | 1,525 | 154 | 10.1 % | 13 | 11.0 % |
| 0.3 | 1,804 | 251 | 13.9 % | 13 | 14.6 % |
| 0.5 | 2,341 | 528 | 22.6 % | 19 | 23.4 % |
| 1 | 2,546 | 650 | 25.5 % | 24 | 26.5 % |
<!-- END generated: xl-quant-libraries-calibration -->

Per run at the default threshold 0.05:

<!-- BEGIN generated: xl-quant-libraries-runs (docs/benchmarks/render.py) -->
| run | library | identified | of these, not of the run's library | transferred | false peaks | wrong identities |
|---|---|---:|---:|---:|---:|---:|
| `20210203_QExHFX3_RSLC10_DSSO_mainlib_rep1` | main | 539 | 4 | 0 | 0 | 0 |
| `20210319_QExHFX2_RSLC3_DSSO_mainlib_rep3` | main | 644 | 5 | 0 | 0 | 0 |
| `20210409_QExHFX2_RSLC3_DSSO_mainlib_rep2` | main | 536 | 4 | 0 | 0 | 0 |
| `20210409_QExHFX2_RSLC3_DSSO_enrichable-lib_rep1` | enrichable | 683 | 3 | 135 | 5 | 1 |
| `20210412_QExHFX2_RSLC3_DSSO_enrichable-lib_rep2` | enrichable | 614 | 7 | 172 | 6 | 0 |
| `20210509_QExHFX2_RSLC3_DSSO_enrichable-lib_rep3` | enrichable | 549 | 6 | 147 | 5 | 1 |
<!-- END generated: xl-quant-libraries-runs -->

- **The share of false peaks stays below the q-value in runs of mixed content.** Among the
  scored transfers it is 4.0 % at q ≤ 0.05, 6.5 % at 0.1, 10.1 % at 0.2, 13.9 % at 0.3 and
  22.6 % at 0.5. The bound is close here: a pair of a run's own library is in its sample, so
  only a peak read off another ion at such a pair goes uncounted. One experiment's false share
  may still exceed an FDR that holds in expectation; this is evidence, not proof.
- **Reported values.** 454 transfers at the default 0.05, with 16 false peaks (3.5 %) and 2
  wrong identities (0.4 %); 1,019 at 0.1, with 6.3 % false peaks.
- **Not every sample reaches 0.05.** The three runs of each library compete together. The
  enrichable-library runs receive 454 transfers at 0.05; the main-library runs receive none.
  With a competition per run (c499f3c) one main-library run received 154 and the other two,
  whose smallest q-values were 0.067 and 0.083, none, and the enrichable-library runs 377. A
  sample's q-values depend on the mix of present and absent candidates of all its runs; at
  0.1 and above the two competitions report within 3 % of each other.
- **Wrong identities** are about 1 % of the transfers and 0.5 to 1.1 % of the identified
  values, at a residue-pair FDR of 1 %.

## Labelled reagents: BS3-d0 against BS3-d4

`andes --xl "BS3; BS3-d4" --lfq` on the design of [cite:fischer2013_quantitative_xl]: HSA
cross-linked with a mix of BS3-d0 and BS3-d4 at molar d0:d4 1:1, 1:2 and 1:4, the d4 amount
the same in every mix, three runs per mix. The expected log2(d4/d0) is 0, 1 and 2. andes fits
both forms of a cross-link jointly within a run (their envelopes overlap: the d4 monoisotope
lies about 4 ppm from the d0 M+4) and writes one row per channel; ratios are not normalised.
This is v1 of labelled cross-link quantification, measured on this one dataset; nothing was
tuned on these results.

- **Searches.** One search per arm over all nine runs, at d12d88c4 for the published numbers
  of `L`, `Liso` and `N12` (round 7) and at 743d8125 for the search-only arms `L_norescore`,
  `Liso_norescore` (round 1) and `L_rescore_q01` (round 2)
  ([`xl_quant_label_fischer_andes_run.json`](../../results/xl_quant_label_fischer_andes_run.json),
  commands in [`../../reproduce.md`](../../reproduce.md#cross-link-quantification-commands-harness-tested-on-synthetic-data)).
  Beside `--rescore` (a column of the table below), the arms differ from the defaults in these
  ways:
  - **`--model hcd_qexactive_tryp`, a former workaround.** Rounds 1 to 6 passed it, the
    search-only arms included: before the model routing of #653, andes selected the ion-trap
    CID model for these CID spectra with FTMS MS2 and identified almost nothing. andes now
    selects `hcd_qexactive_tryp` itself: in round 6, `L_auto`, `L` without `--model`, wrote
    output files byte-identical to those of `L`. Round 7 runs without it.
  - **`--xl-fdr 0.1` instead of 0.01** in `L`, `Liso` and `N12`, because of the negative
    finding below.
  - `Liso` is a **tuned** arm: it adds `--isotope-error=-1..2` (the cross-link default is
    0..2), chosen after the first round showed monoisotope errors in the data. Offsets that
    reach −4 would alias the d0 and d4 forms and are never used with this family.
  - `N12` is a **null control**: `--xl "BS3; BS3-d12"`, a form these samples do not hold.
  - `--threads 2` on a 15.7 GB host: before 8c37ba0e the same searches were killed for memory.
- **Scores.** [`xl_quant_label_fischer_andes.json`](../../results/xl_quant_label_fischer_andes.json),
  written by [`xlq.labelled`](xlq/labelled.py). It holds the harness scores of the labelled
  design (`xlq.evaluate` on the feature table: accepted, site-resolved rows, ratios taken
  within one precursor and run) and andes-specific checks of the channel rows.

<!-- BEGIN generated: xl-quant-label-runs (docs/benchmarks/render.py) -->
| round | commit | arm | arm kind | `--rescore` | `--xl-fdr` | threads | exit | wall (min) | CPU (min) | peak memory (GB) | outcome |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| 1 | 743d8125 | `L_t4_oom` | default | no | 0.01 | 4 | -9 | 4.3 | 15.2 | 13.3 | OOM-killed (SIGKILL) in the DSS-d4 search at --threads 4; session memory limit about 13.35 GiB |
| 1 | 743d8125 | `L_norescore` | default | no | 0.01 | 2 | 0 | 8.0 | 15.1 | 12.4 | completed; xl-quant warned nothing to quantify (no residue pair at q <= 0.01) |
| 1 | 743d8125 | `Liso_norescore` | tuned | no | 0.01 | 2 | 0 | 8.5 | 16.2 | 12.5 | completed (tuned arm); nothing to quantify |
| 1 | 743d8125 | `N12_r1_stopped` | null control | — | — | — | — | — | — | — | stopped by hand before it produced output (no directory kept) |
| 2 | 743d8125 | `L_rescore_q01` | default | yes | 0.01 | 2 | 0 | 8.2 | 14.8 | 12.5 | completed; CSM level fine but every intra residue pair has q = 2/31 = 0.0645, so xl-quant warned nothing to quantify; led to --xl-fdr 0.1 from round 3 on |
| 3 | 6ac0b497 | `L_r3_t2_oom` | default | yes | 0.1 | 2 | -9 | 14.1 | 20.8 | 13.3 | OOM-killed (SIGKILL) in xl-quant at --threads 2: both linkers' candidate tables stayed allocated through quantification (fixed by 8c37ba0e) |
| 3 | 6ac0b497 | `L_r3_t1_killed` | default | yes | 0.1 | 1 | -9 | 40.9 | 40.1 | 13.3 | OOM-killed (SIGKILL) in xl-quant at --threads 1 after 2453 s |
| 3 | 6ac0b497 | `L_r3_t1b_stopped` | default | — | — | — | — | — | — | — | stopped by hand |
| 3 | 6ac0b497 | `Liso_r3_stopped` | tuned | yes | 0.1 | 2 | 143 | 0.2 | 0.3 | 0.3 | stopped by hand after 10 s |
| 3b | uncommitted | `L_r3b` | default | yes | 0.1 | 2 | 0 | 17.1 | 31.2 | 7.6 | completed; first nine-raw L run after the memory fix; superseded by round 4 |
| 4 | 5e711d66 | `L` | default | yes | 0.1 | 2 | 0 | 19.0 | 34.8 | 7.6 | completed (exit 0); 307 labelled precursor values, 378 quantified channel values, 102 ratios; DSS-d4 shift -13.76 s pooled (93 links) |
| 4 | 5e711d66 | `Liso` | tuned | yes | 0.1 | 2 | 0 | 19.3 | 35.7 | 7.7 | completed (exit 0); 313 labelled precursor values, 352 quantified channel values, 92 ratios; DSS-d4 shift -13.96 s pooled (86 links) |
| 4 | 5e711d66 | `N12` | null control | yes | 0.1 | 2 | 0 | 17.5 | 32.0 | 7.5 | completed (exit 0); 127 precursor values, all on channel 1 (DSS); 0 DSS-d12 channels identified, 0 ratios (null control behaves as expected in quant) |
| 5 | 00d9a54a | `L` | default | yes | 0.1 | 2 | 0 | 29.2 | 49.7 | 7.6 | completed (exit 0); 307 labelled precursor values, 377 quantified channel values, 102 ratios; DSS-d4 shift -13.76 s pooled (93 links) |
| 5 | 00d9a54a | `Liso` | tuned | yes | 0.1 | 2 | 0 | 29.5 | 55.6 | 7.7 | completed (exit 0); 313 labelled precursor values, 357 quantified channel values, 95 ratios; DSS-d4 shift -14.04 s pooled (85 links) |
| 5 | 00d9a54a | `N12` | null control | yes | 0.1 | 2 | 0 | 25.3 | 47.4 | 7.6 | completed (exit 0); 127 precursor values, all on channel 1 (DSS); 0 DSS-d12 channels identified, 0 ratios (null control behaves as expected in quant) |
| 6 | 090fe3e4 | `L` | default | yes | 0.1 | 2 | 0 | 23.2 | 38.3 | 7.6 | completed (exit 0); 307 labelled precursor values, 377 quantified channel values, 102 ratios; DSS-d4 shift -13.76 s pooled (93 links) |
| 6 | 090fe3e4 | `Liso` | tuned | yes | 0.1 | 2 | 0 | 20.7 | 38.6 | 7.6 | completed (exit 0); 313 labelled precursor values, 357 quantified channel values, 95 ratios; DSS-d4 shift -14.04 s pooled (85 links) |
| 6 | 090fe3e4 | `N12` | null control | yes | 0.1 | 2 | 0 | 21.9 | 40.6 | 7.6 | completed (exit 0); 127 precursor values, all on channel 1 (DSS); 0 DSS-d12 channels identified, 0 ratios (null control behaves as expected in quant) |
| 6 | 090fe3e4 | `L_auto` | default | yes | 0.1 | 2 | 0 | 21.0 | 39.0 | 7.6 | completed (exit 0); model hcd_qexactive_tryp selected from the store for CID with Orbitrap MS2; every output file byte-identical to L |
| 7 | d12d88c4 | `L` | default | yes | 0.1 | 2 | 0 | 19.9 | 37.3 | 7.6 | completed (exit 0); 307 labelled precursor values, 377 quantified channel values, 102 ratios; DSS-d4 shift -13.76 s pooled (93 links) |
| 7 | d12d88c4 | `Liso` | tuned | yes | 0.1 | 2 | 0 | 20.3 | 38.2 | 7.5 | completed (exit 0); 313 labelled precursor values, 354 quantified channel values, 93 ratios; DSS-d4 shift -14.04 s pooled (85 links) |
| 7 | d12d88c4 | `N12` | null control | yes | 0.1 | 2 | 0 | 17.3 | 32.6 | 7.5 | completed (exit 0); 127 precursor values, all on channel 1 (DSS); 0 DSS-d12 channels identified, 0 ratios (null control behaves as expected in quant) |
<!-- END generated: xl-quant-label-runs -->

### Negative finding: nothing is quantified at the default `--xl-fdr`

The first two rounds (743d8125; `L_norescore`, `Liso_norescore` without `--rescore`, and
`L_rescore_q01` with it) identify cross-links well at the match level, but quantify nothing.
The residue-pair q-value of this design cannot fall below about 0.065. The estimator counts
at least two false target pairs (`MIN_FALSE`) and takes the minimum over the ranks below, and
HSA alone gives 43 target intra residue pairs: the first target-decoy pair ranks 31st, so the
lowest q-value is 2/31 = 0.0645 with rescoring (2/28 = 0.0714 without). The quantification
gate needs both the match and the residue pair at or below `--xl-fdr`, so at 0.01 or 0.05 it
has nothing to measure. This is the case of one protein with few cross-links that
`andes cohort xl-fdr` and `--xl-cohort-fdr` exist for; the arms here use `--xl-fdr 0.1`
instead, set from this evidence and not from the quantification results. At 0.065 the 31 pairs
above the floor pass, and the quantification changes little (last row of the checks below).

<!-- BEGIN generated: xl-quant-label-identification (docs/benchmarks/render.py) -->
| arm | intra CSMs at q ≤ 1 % (TT / TD / DD) | per form at q ≤ 1 % | intra CSMs at q ≤ 5 % | target intra residue pairs | their lowest q | at q ≤ 0.01 | at q ≤ 0.065 | at q ≤ 0.1 | E. coli CSMs at q ≤ 1 % | at q ≤ 5 % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `L` | 788 / 6 / 0 | DSS: 340 / 6 / 0; DSS-d4: 448 / 0 / 0 | 814 / 30 / 4 | 43 | 0.0645 | 0 | 31 | 39 | 0 of 788 | 1 of 814 |
| `Liso` | 937 / 8 / 0 | DSS: 394 / 8 / 0; DSS-d4: 543 / 0 / 0 | 960 / 28 / 4 | 51 | 0.0541 | 0 | 37 | 43 | 0 of 937 | 5 of 960 |
| `N12` | 246 / 1 / 0 | DSS: 245 / 1 / 0; DSS-d12: 1 / 0 / 0 | 282 / 15 / 2 | 36 | 0.0714 | 0 | 0 | 28 | 0 of 246 | 1 of 282 |
| `L_norescore` | 760 / 6 / 0 | DSS: 327 / 6 / 0; DSS-d4: 433 / 0 / 0 | 814 / 30 / 4 | 43 | 0.0714 | 0 | 0 | 36 | 1 of 760 | 1 of 814 |
| `Liso_norescore` | 910 / 8 / 0 | DSS: 380 / 7 / 0; DSS-d4: 530 / 1 / 0 | 960 / 28 / 4 | 51 | 0.0667 | 0 | 0 | 38 | 2 of 910 | 5 of 960 |
| `L_rescore_q01` | 788 / 6 / 0 | DSS: 340 / 6 / 0; DSS-d4: 448 / 0 / 0 | 814 / 30 / 4 | 43 | 0.0645 | 0 | 31 | 39 | 0 of 788 | 1 of 814 |
<!-- END generated: xl-quant-label-identification -->

- **Per-form decoys with `--rescore`.** The decoys of intra matches fall mostly on the light
  form: at q ≤ 1 % all six target-decoy matches are DSS (340 targets) and none is DSS-d4
  (448). The counts at 5 % are the same with and without `--rescore`, because the pooled 5 %
  cut keeps all 848 intra matches; rescoring moves the best DSS decoy from rank 313 to rank
  590, while the DSS-d4 decoys stay among the last. The light form is the best match of about
  three times as many spectra (38,514 against 12,074), which is a likely, not a tested, reason.
  `statistics.log` reports the per-form estimate (DSS 2.1 % at a pooled 1 %).
- **Entrapment.** No intra match at q ≤ 1 % of the rescored arms involves an *E. coli*
  protein; at 5 %, one of 814 (`L`) and five of 960 (`Liso`). No quantified value does.
- **Null control.** One DSS-d12 match passes q ≤ 1 %; its residue pair is HSA 93–106, the
  third most abundant cross-link of `L` (summed quantity), at −18.6 ppm: most likely a
  spectrum of the d0 or d4 form matched to the d12 form. No d12 channel is identified in the quantification, so no d12 value and no ratio is
  written.

### Ratios

Median log2(d4/d0) per mix, with the interquartile range, the count of values and the range of
the three replicate runs' medians. *Every accepted ratio* is the feature table's
`log2_ratio` where both channels are accepted; the harness rows keep the site-resolved
elution groups, and its residue pairs are the median of their precursors' ratios in a run.
The paper's medians are those of its manual reading, XiQ and MaxQuant.

<!-- BEGIN generated: xl-quant-label-ratios (docs/benchmarks/render.py) -->
| arm | values | d0:d4 1:1 (expected 0) | d0:d4 1:2 (expected 1) | d0:d4 1:4 (expected 2) | slope on expected | intercept |
|---|---|---:|---:|---:|---:|---:|
| `L` | every accepted ratio | -0.44 [-0.63, -0.17] (n 30; replicates -0.44 to -0.27) | +0.72 [+0.52, +1.00] (n 29; replicates +0.61 to +0.79) | +1.91 [+1.77, +2.14] (n 43; replicates +1.79 to +2.09) | 1.17 | -0.44 |
| `L` | harness: site-resolved precursors | -0.44 [-0.61, -0.27] (n 21; replicates -0.50 to -0.44) | +0.71 [+0.57, +0.98] (n 24; replicates +0.66 to +0.75) | +1.91 [+1.77, +2.15] (n 38; replicates +1.80 to +2.05) | 1.18 | -0.45 |
| `L` | harness: residue pairs | -0.45 [-0.65, -0.28] (n 16; replicates -0.56 to -0.44) | +0.72 [+0.60, +0.87] (n 19; replicates +0.64 to +0.79) | +1.90 [+1.80, +2.12] (n 26; replicates +1.80 to +2.09) | 1.17 | -0.45 |
| `L` | residue-pair table, labels on the same number of values | -0.43 [-0.54, -0.28] (n 7; replicates -0.64 to -0.38) | +0.75 [+0.55, +1.06] (n 10; replicates +0.50 to +0.93) | +1.83 [+1.82, +1.99] (n 9; replicates +1.82 to +2.11) | 1.13 | -0.42 |
| `L` | residue-pair table, every quotient | -0.62 [-1.13, -0.36] (n 16; replicates -0.75 to -0.43) | +1.06 [+0.71, +2.03] (n 20; replicates +0.92 to +2.27) | +2.04 [+1.83, +3.00] (n 27; replicates +1.86 to +2.46) | 1.33 | -0.50 |
| `Liso` (tuned) | every accepted ratio | -0.44 [-0.65, -0.18] (n 31; replicates -0.44 to -0.27) | +0.72 [+0.52, +0.97] (n 24; replicates +0.64 to +0.77) | +1.89 [+1.73, +2.11] (n 38; replicates +1.79 to +2.00) | 1.17 | -0.44 |
| `Liso` (tuned) | harness: site-resolved precursors | -0.44 [-0.64, -0.27] (n 21; replicates -0.50 to -0.44) | +0.72 [+0.54, +0.99] (n 22; replicates +0.66 to +0.77) | +1.89 [+1.68, +2.12] (n 35; replicates +1.80 to +2.04) | 1.17 | -0.44 |
| `Liso` (tuned) | harness: residue pairs | -0.44 [-0.68, -0.29] (n 16; replicates -0.56 to -0.44) | +0.72 [+0.59, +0.94] (n 17; replicates +0.64 to +0.77) | +1.88 [+1.73, +2.08] (n 24; replicates +1.80 to +2.08) | 1.16 | -0.44 |
| `Liso` (tuned) | residue-pair table, labels on the same number of values | -0.43 [-0.70, -0.22] (n 10; replicates -0.97 to -0.38) | +0.69 [+0.47, +0.77] (n 9; replicates +0.47 to +0.77) | +1.85 [+1.76, +1.98] (n 12; replicates +1.71 to +2.10) | 1.14 | -0.44 |
| `Liso` (tuned) | residue-pair table, every quotient | -0.62 [-0.97, -0.29] (n 18; replicates -0.75 to -0.43) | +0.77 [+0.51, +1.31] (n 17; replicates +0.49 to +1.18) | +2.21 [+1.86, +3.22] (n 24; replicates +1.88 to +2.94) | 1.42 | -0.63 |
| paper: manual | published medians | -0.27 | +0.99 | +1.96 | 1.11 | -0.22 |
| paper: XiQ | published medians | -0.36 | +0.75 | +1.81 | 1.08 | -0.35 |
| paper: MaxQuant | published medians | -0.74 | +0.15 | +1.19 | 0.96 | -0.77 |
<!-- END generated: xl-quant-label-ratios -->

- **Accuracy.** The 1:1 mix reads −0.44, about 26 % less d4 than nominal, and the steps
  between the mixes are 1.16 and 2.35 against 1 and 2 (slope 1.17): an offset with slightly
  stretched, not compressed, ratios. A common offset is what unequal amounts of the two
  reagent stocks give, and the paper's own manual reading has one too (−0.27 at 1:1, slope
  1.11), so the offset need not come from the quantifier. andes is close to XiQ at 1:1 and
  1:2 and to the manual reading at 1:4, and far closer to the expected values than MaxQuant.
- **Precision.** The replicate medians of a level lie within 0.17 (1:1), 0.18 (1:2) and
  0.30 (1:4) of each other.
- **The residue-pair table is not for ratios.** Each label of
  `<base>.xl.residue_pairs.quant.parquet` sums the charges in which that label was identified,
  as DOCS.md says; quotients of those sums spread far wider (slope 1.33). Where both labels
  rest on the same number of values they agree with the feature table.
- **The tuned arm** finds 19 % more intra matches at 1 %, but fewer ratios (93 against 102)
  and more heavy channels that are not quantifiable (49 against 30), with the same medians.

<!-- BEGIN generated: xl-quant-label-per-run (docs/benchmarks/render.py) -->
| arm | residue pairs | d0:d4 1:1, runs I, II, III | d0:d4 1:2, runs I, II, III | d0:d4 1:4, runs I, II, III | all runs |
|---|---|---:|---:|---:|---:|
| `L` | with an accepted value | 12, 16, 14 | 14, 15, 16 | 23, 20, 21 | 29 |
| `L` | with an accepted ratio | 5, 8, 8 | 8, 7, 8 | 11, 10, 9 | 16 |
| `Liso` (tuned) | with an accepted value | 12, 16, 14 | 14, 14, 14 | 23, 20, 21 | 29 |
| `Liso` (tuned) | with an accepted ratio | 5, 8, 9 | 6, 5, 8 | 10, 8, 9 | 15 |
| paper (Xi, FDR not reported) | unique cross-links | 17, 22, 13 | 18, 18, 21 | 26, 34, 35 | 43 |
<!-- END generated: xl-quant-label-per-run -->

The paper's counts are of unique cross-links found by Xi per run, with no FDR stated, so they
are not comparable with residue pairs at a residue-pair q-value of 0.1. Every quantified
residue pair here is an HSA pair.

### Channels

Status of each channel, the ratios written, and the retention-time shift of the heavy form.

<!-- BEGIN generated: xl-quant-label-channels (docs/benchmarks/render.py) -->
| arm | precursor values (precursor, run) | light: identified / not quantifiable / none | heavy: identified / not quantifiable / none | ratios | heavy shift per run (level) | shift level of identified heavy channels | shift learnt per ion: median [IQR] |
|---|---:|---|---|---:|---|---|---|
| `L` | 307 | DSS: 157 / 4 / 146 | DSS-d4: 222 / 30 / 55 | 102 (83 site-resolved) | -13.76 s from 93 links (pooled) | ion 83, pooled 139 | -14.0 s [-16.1, -11.1] |
| `Liso` | 313 | DSS: 147 / 11 / 155 | DSS-d4: 209 / 49 / 55 | 93 (78 site-resolved) | -14.04 s from 85 links (pooled) | ion 76, pooled 133 | -14.1 s [-17.1, -10.9] |
| `N12` | 127 | DSS: 119 / 8 / 0 | DSS-d12: 0 / 0 / 127 | 0 | +0.00 s from 0 links (none) | — | — |
<!-- END generated: xl-quant-label-channels -->

- **Shift.** No run has the 20 links identified in both channels that a run's own shift
  needs (93 over the nine runs), so the heavy form is placed by the shift pooled over the nine runs,
  −13.8 s, unless the precursor's own channels give one (`ion`). The per-ion shifts have about
  the same median, −14.0 s.
- **Identification follows abundance.** The light channel is identified in 73 of 81 rows of
  `L` at 1:1 and 47 of 134 at 1:4, the heavy one in 34 of 81 and 117 of 134; a channel without an
  identification has no value, and a ratio needs both channels identified: 102 of 307 rows in
  `L`, each with a ratio (106 rows have a value in both channels, 4 of them a not-quantifiable one).
- **Null control.** No DSS-d12 channel is identified and no ratio is written; the shift of
  the d12 form is learnt nowhere (level `none`).

### Checks

<!-- BEGIN generated: xl-quant-label-checks (docs/benchmarks/render.py) -->
| arm | check | result |
|---|---|---|
| `L` | ratio SE: replicate SD over median reported SE (precursors with a ratio in all 3 runs of a level) | median 8.1 [IQR 5.0–10.7], pooled 7.7; 12 precursor-levels, replicate SD median 0.206, SE median 0.033 |
| `L` | heavy channels not quantifiable | 30 of 252 (light 4 of 161); by level 0: 6 of 40, 1: 12 of 83, 2: 12 of 129; heavy M+0 4.0 ppm from the light M+4 (range 2.2–6.9) |
| `L` | light M+3 on the heavy M−1, were it not modelled (heavy channels with both quantities) | 106 channels; above 0.3: 61, of them 4 not quantifiable; at or below: 45, of them 0 |
| `L` | the same at the design's ratio, every heavy channel | above 0.3: 29 of 130 not quantifiable; at or below: 1 of 122 |
| `L` | elution groups: gap that joins features | 493 s = peak width from SD 9.2 s + 3·√2 × alignment SD 111 s; 58–73 linear anchors per run |
| `L` | elution groups holding separate peaks of one run | 7 of 48 groups (29 group-runs; matches more than 92 s apart), 1 of them of different sites; 1 group with several site candidates |
| `L` | cross-link apexes against the reference run, robust line per run | residual robust SD 12, 16, 20, 41, 54, 60, 503, 1089 s (8 runs) |
| `L` | entrapment among quantified values | 0 of 377 accepted values, 0 of 29 residue pairs with an accepted value |
| `L` | at a residue-pair q ≤ 0.065 instead of 0.1 | 27 of 29 residue pairs with an accepted value, 373 values, 102 of 102 ratios |
| `Liso` | ratio SE: replicate SD over median reported SE (precursors with a ratio in all 3 runs of a level) | median 7.0 [IQR 5.0–10.1], pooled 7.8; 9 precursor-levels, replicate SD median 0.204, SE median 0.030 |
| `Liso` | heavy channels not quantifiable | 49 of 258 (light 11 of 158); by level 0: 9 of 46, 1: 21 of 83, 2: 19 of 129; heavy M+0 4.0 ppm from the light M+4 (range 2.2–6.9) |
| `Liso` | light M+3 on the heavy M−1, were it not modelled (heavy channels with both quantities) | 103 channels; above 0.3: 67, of them 8 not quantifiable; at or below: 36, of them 0 |
| `Liso` | the same at the design's ratio, every heavy channel | above 0.3: 44 of 140 not quantifiable; at or below: 5 of 118 |
| `Liso` | elution groups: gap that joins features | 482 s = peak width from SD 9.2 s + 3·√2 × alignment SD 108.6 s; 58–73 linear anchors per run |
| `Liso` | elution groups holding separate peaks of one run | 7 of 50 groups (34 group-runs; matches more than 92 s apart), 1 of them of different sites; 1 group with several site candidates |
| `Liso` | cross-link apexes against the reference run, robust line per run | residual robust SD 11, 21, 22, 49, 89, 105, 528, 1061 s (8 runs) |
| `Liso` | entrapment among quantified values | 0 of 354 accepted values, 0 of 29 residue pairs with an accepted value |
| `Liso` | at a residue-pair q ≤ 0.065 instead of 0.1 | 28 of 29 residue pairs with an accepted value, 352 values, 93 of 93 ratios |
<!-- END generated: xl-quant-label-checks -->

- **The ratio SE is about 8 times too small.** For precursors with a ratio in all three runs
  of a level, the SD of the three ratios is a median 8 times the median `log2_ratio_se` the
  fit reports (0.21 against 0.03 in log2). DOCS.md describes the SE as conditional on the
  fitted apex and width and as a lower bound (4 times too small on synthetic data with
  relative noise); on these runs the gap is larger. Use the replicate scatter, not the SE.
- **Heavy channels that are not quantifiable sit under the light envelope.** The heavy
  monoisotope lies 2 to 7 ppm from the light M+4 and the heavy M−1 on the light M+3, inside
  the 10 ppm tolerance. 30 heavy channels of `L` are not quantifiable against 4 light ones.
  Were the light envelope not modelled, its M+3 at the design's ratio would put more than 0.3
  of the heavy monoisotope's height on the heavy M−1 (the limit of the M−1 test of `--label`)
  for 130 heavy channels; 29 of the 30 are among them, and 1 of the other 122. The joint fit
  subtracts the light channel before that test, so what remains is the misfit of the light
  envelope under the heavy one, on large cross-links (whose M+3 is high) and at low d4
  excess. The status thresholds are those of `--label`, set on peptides; they are not
  re-tuned on this data.
- **Elution groups join peaks up to 493 s apart.** The gap is the peak width plus 3·√2 times
  the alignment SD, 111 s, from 58 to 73 linear anchors per run. In five runs the cross-link
  apexes themselves agree far better: against the run with the most of them (1:4-III), a
  straight line leaves a robust SD of 12 to 54 s. Three runs (1:1-I, 1:1-III, 1:2-II) are
  distorted: early cross-links elute as in the others, late ones up to 46 minutes later (the
  d4 form of HSA 212–351 at charge 3 at 9,153, 9,606 and 8,717 s against 7,065 to 7,217 s),
  which no straight line follows (robust SD 503 and 1,089 s in 1:1-I and 1:1-III; in 1:2-II
  the line follows the early ones, robust SD 60 s, and misses the late ones by up to
  1,423 s). With the alignment SD that sets the gap, 7 of 48 groups
  hold matches of one run more than 92 s apart (29 group-runs): HSA 212–351 has a second peak
  about 400 to 700 s after the first in three runs, and the group of HSA 1–12 and 12–4 joins
  the two site isomers, about 390 s apart, so it is not site-resolved. A group measures one
  peak per ion and run (the largest), so such a group's value in a run can come from either
  peak. Not changed here; the alignment of distorted runs and the gap are for a separate change.

## Reference: published xiSEARCH + xiFDR + Skyline results

Computed on 2026-11-28 from the published files with the commands in
[`../../reproduce.md`](../../reproduce.md#cross-link-quantification-commands-harness-tested-on-synthetic-data).
The result files, which hold the SHA-256 hashes of their inputs, are in
[`../../results/`](../../results): `xl_quant_hsa_dilution.json`,
`xl_quant_hsa_dilution_published.json` and `xl_quant_hsa_replicates_published.json`. The tables
below are generated from them by [`../../render.py`](../../render.py).

### HSA dilution

Median polish, no normalisation, each arm on its own residue pairs. The document is
`HSA_BS3_DDA_dilution.sky` (Skyline 4.2). Errors are in log2; the expected log2 ratios are
−3.32 (0.1×), −1.74 (0.3×), −1.00 (0.5×) and −0.15 (0.9×).

<!-- BEGIN generated: xl-quant-hsa-dilution (docs/benchmarks/render.py) -->
| Skyline values | residue pairs | values | without identification | at every level | slope | error 0.1× | error 0.3× | error 0.5× | error 0.9× | CV at 1× | changed at 0.1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| every peak (as published) | 90 | 8,912 | 90 % | 90 | 0.38 | +2.20 | +1.51 | +1.06 | +0.88 | 69 % | 29 of 90 |
| every peak with resolved sites | 90 | 8,546 | 90 % | 90 | 0.41 | +2.23 | +1.42 | +0.97 | +0.88 | 74 % | 27 of 90 |
| isotope dot product ≥ 0.7 | 90 | 6,122 | 87 % | 78 | 0.74 | +1.04 | +0.76 | +0.67 | +0.68 | 47 % | 45 of 80 |
| isotope dot product ≥ 0.9 | 89 | 3,198 | 82 % | 51 | 0.85 | +0.21 | +0.45 | +0.40 | +0.51 | 32 % | 40 of 53 |
| isotope dot product ≥ 0.95 | 88 | 2,024 | 80 % | 25 | 0.83 | +0.60 | +0.46 | +0.40 | +0.50 | 18 % | 25 of 33 |
| identified peaks only | 90 | 861 | 0 % | 0 | 1.13 | — | +0.83 | +0.77 | +0.47 | 35 % | 0 of 0 |
<!-- END generated: xl-quant-hsa-dilution -->

- **Every peak, as published.** Every residue pair has a value in every run, but the slope is
  far below 1.
  - Nine in ten values come from runs where that precursor was not identified (Skyline's
    `aligned` or `false` peaks). Skyline places these peaks without controlling their error,
    and filtering them by peak quality brings the slope closer to 1 (next point).
- **Every peak with resolved sites.** The second row and those below it leave out the values
  of link-site isomers whose peaks overlap in a run (next table), as andes keeps its
  unresolved elution groups out of a residue pair: 366 of the 8,912 values. The slope moves
  from 0.38 to 0.41.
- **Isotope dot-product filter.** A filter on Skyline's isotope dot product trades depth for
  accuracy: the slope rises, and the residue pairs with values at every level fall by two
  fifths at 0.9 and by more than two thirds at 0.95.
- **Identified values alone** are too sparse for this design. No residue pair has two at 0.1×,
  and the slope rests on 6, 9 and 20 residue pairs at 0.3×, 0.5× and 0.9×.
- **Positive error at every level, including 0.9×.** An error above +0.15 at 0.9× means the
  0.9× runs read higher than the 1× runs, and they do in every view.
  - This is not one injection that went wrong: the injections of a level agree within a few
    tenths of a log2 (table below).
  - The 1× level as a whole reads low, which shifts every ratio by the same amount. Such a
    shift goes into the intercept of the fit, not into the slope.

<!-- BEGIN generated: xl-quant-hsa-injections (docs/benchmarks/render.py) -->
| level | offsets of its injections (log2) | spread |
|---|---|---:|
| 0.1× | -0.04, +0.17, -0.02 | 0.21 |
| 0.3× | -0.02, +0.21, -0.01 | 0.23 |
| 0.5× | +0.15, +0.18, +0.06 | 0.12 |
| 0.9× | +0.29, -0.02, -0.06 | 0.35 |
| 1× | +0.10, +0.05, -0.05 | 0.15 |
<!-- END generated: xl-quant-hsa-injections -->

What the document holds, and two checks of the reader:

<!-- BEGIN generated: xl-quant-hsa-document (docs/benchmarks/render.py) -->
| | count |
|---|---:|
| cross-linked pseudo-peptides | 447 |
| precursors | 638 |
| peaks | 9,516 |
| peaks with an area of zero (read as missing) | 604 |
| residue pairs in the document | 90 |
| residue pairs of the target-target matches of the xiFDR file | 90 |
| residue pairs in both | 90 |
| site-isomer sets | 32 |
| precursors in site-isomer sets | 64 |
| of these, with a peak that overlaps another site's peak in a run | 60 |
<!-- END generated: xl-quant-hsa-document -->

- **Mapping check.** The residue pairs mapped from the Skyline pseudo-peptides to protein
  positions are exactly those of the target-target matches of the published xiFDR PSM file
  (5 % residue-pair FDR).
- **Site isomers.** Precursors with the same two peptides, modifications and charge but another
  link site are isobaric. Where their peaks overlap in a run, MS1 measures one sum, yet each
  gets it as its own value. The first row of the reference counts such values under their
  residue pairs, as the document does; the other Skyline rows, here and next to andes, leave
  them out. andes measures such a peak once and keeps it out of a residue pair when its
  sites are not resolved (design D2).

### HSA replicates

The published CV reports, per Skyline transition. The paper reports 14 % and 32 %
(Müller et al., J Am Soc Mass Spectrom 2018). The areas behind these CVs are not published.

<!-- BEGIN generated: xl-quant-hsa-replicates (docs/benchmarks/render.py) -->
| replicates | precursors | median CV, monoisotopic peak | M+1 | M+2 |
|---|---:|---:|---:|---:|
| injection | 518 | 13.8 % | 12.6 % | 11.9 % |
| reaction | 533 | 33.0 % | 32.0 % | 30.6 % |
<!-- END generated: xl-quant-hsa-replicates -->

What andes has to beat is therefore depth close to the every-peak view, accuracy at least that
of the filtered views, and transfers that are counted and error-controlled. The
[comparison](#andes-against-the-reference) is above.

## Still to do

- **Labelled reagents.** A second labelled dataset; a residue-pair FDR that a single protein
  can pass at 1 % (or the cohort FDR for such designs); an alignment that follows the distorted
  runs, and a group gap that does not take its width from them; the status of heavy channels
  under a large light envelope; a calibrated ratio SE.

- **Reference workflow runs.** Run xiSEARCH + xiFDR + a current Skyline for `hsa_replicates`
  (its areas are not published) and for the transfer designs, from the raw files. Skyline
  runs on Windows, or in its Docker image under Wine.
- **Site-isomer rule for the reference arm.** andes applies it in its own table
  (`site_resolved`). For a Skyline document the harness only counts the affected precursors;
  it does not take them out of the residue pairs.
- **A second dilution with replicate injections.** The loading series has one injection per
  load and does not deliver its nominal amounts; the only public label-free dilution of
  cross-links with replicates and a DDA acquisition found so far is the HSA one (the
  seven-protein series of PXD011036 is DIA only).
