# Cross-link quantification benchmark

The benchmark of [`docs/design/xl-quant.md`](../../../design/xl-quant.md). The harness reads
finished quantification tables of cross-links and scores them against designs with a known
answer. `xlq.andes` produces the andes table (`andes --xl --lfq --mbr`); the reference is the
published result of xiSEARCH + xiFDR + Skyline, which the authors of two of the datasets
deposited with their raw files.

- [andes against the reference](#andes-against-the-reference) on the HSA dilution series;
- [the reference alone](#reference-published-xisearch--xifdr--skyline-results), with what its
  Skyline document holds.

## Datasets

`datasets.json` lists the runs, their design and the published reference outputs.

| Name | Data | Linker | Design | Scored |
|---|---|---|---|---|
| `hsa_dilution` | PXD011036, 15 DDA runs, Orbitrap Fusion Lumos | BS3 | cross-linked HSA at 0.1, 0.3, 0.5, 0.9 and 1×, three injections each | log2 ratio of each level against 1× against the expected one, slope, replicate CV, completeness, residue pairs called changed |
| `hsa_replicates` | PXD007250, 20 DDA runs, Orbitrap Fusion Lumos | BS3 | HSA: 10 injections of one reaction, and 10 separate reactions | CV and completeness per group; differential calls between two halves of a group, all of them false |
| `transfer_clasen` | `cla_b1` and `cla_b4` of [`../datasets.json`](../datasets.json) | DSSO | recombinant interaction groups defined per batch, so each run lacks the other batch's cross-links | false-transfer rate: transferred values of cross-links the run's batch does not contain |
| `transfer_matzinger` | `mat_dsso` and `mat_dsso_hek` of [`../datasets.json`](../datasets.json) | DSSO | peptide library alone, and the library spiked into HEK lysate, same day and instrument | wrong identities among transfers: transferred values whose peptide pair is not a library pair |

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
python3 -m xlq.fetch "$XLBENCH_DATA" --references-only                    # FASTA and published outputs, 14 MB
python3 -m xlq.andes --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --andes /path/to/andes --tag andes                                    # search, cohort FDR, quantification
python3 -m xlq.evaluate --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --arm skyline:skyline:ref/HSA_BS3_DDA_dilution.sky \
    --arm andes:table:results/andes/hsa_dilution/quant.xl.features.parquet \
    --out hsa_dilution.json
python3 -m xlq.published --dataset hsa_replicates --data "$XLBENCH_DATA" --out hsa_replicates_published.json
python3 tests/test_xlq.py                                                 # unit tests, seconds
```

`xlq.fetch` checks every raw file against the SHA-1 that PRIDE lists for it. `xlq.andes`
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
  - the residue pairs called changed with the expected sign.

  `other_reference_levels` in the manifest adds the same errors against another level
  (`dilution_against`), for a design whose top level did not deliver its amount. The
  identified rows of each run (`identified_per_run`) are counted next to it: they do not
  depend on the quantities, so they show such a level independently of any quantifier.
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
- **Version.** andes at eb69169: censored isotope areas against each run's detection curve
  (with its dropout rate), the pattern checked on the recorded areas, and the
  `apex_to_threshold` column.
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
    most. These are not site-specific quantities; the row is here because the Skyline
    document counts its site isomers the same way.
- **The Skyline rows** are those of the [reference section](#hsa-dilution): every peak, the
  best of its filtered views, and the identified peaks.

Each row on its own residue pairs. Errors are in log2 against the 1× level.

<!-- BEGIN generated: xl-quant-hsa-andes (docs/benchmarks/render.py) -->
| values | residue pairs | values | without identification | at every level | slope | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 0.9× | within 2× at 0.1× | CV at 0.1× | CV at 1× | changed at 0.1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak (as published) | 90 | 8,912 | 90 % | 90 | 0.38 | 2.33 | 1.58 | 1.50 | 1.41 | 28 % | 31 % | 69 % | 29 of 90 |
| Skyline, isotope dot product ≥ 0.8 | 89 | 5,422 | 85 % | 73 | 0.78 | 1.18 | 0.71 | 0.85 | 0.87 | 46 % | 33 % | 40 % | 52 of 78 |
| Skyline, isotope dot product ≥ 0.9 | 89 | 3,405 | 82 % | 54 | 0.84 | 0.91 | 0.82 | 0.53 | 0.59 | 53 % | 34 % | 30 % | 43 of 57 |
| Skyline, identified peaks only | 90 | 900 | 0 % | 0 | 1.02 | — | 1.57 | 0.97 | 0.51 | — | 41 % | 31 % | 0 of 0 |
| andes, site-resolved elution groups | 126 | 3,443 | 58 % | 72 | 0.82 | 0.87 | 0.67 | 0.80 | 0.87 | 58 % | 15 % | 18 % | 60 of 73 |
| andes, the same without transfers | 126 | 1,448 | 0 % | 19 | 0.96 | 0.74 | 0.59 | 0.77 | 0.75 | 68 % | 8 % | 14 % | 17 of 19 |
| andes, every elution group (diagnostic) | 142 | 6,244 | 66 % | 84 | 0.88 | 0.90 | 0.64 | 0.80 | 0.84 | 57 % | 16 % | 16 % | 72 of 86 |
| andes, transfers the run detects | 126 | 2,654 | 45 % | 39 | 0.90 | 0.78 | 0.71 | 0.74 | 0.78 | 68 % | 13 % | 18 % | 34 of 40 |
| andes, above the quantification limit | 100 | 1,562 | 39 % | 19 | 0.88 | 0.90 | 0.68 | 0.72 | 0.70 | 74 % | 11 % | 11 % | 17 of 19 |
<!-- END generated: xl-quant-hsa-andes -->

The same on the residue pairs that every row has:

<!-- BEGIN generated: xl-quant-hsa-andes-common (docs/benchmarks/render.py) -->
| values | residue pairs | values | without identification | at every level | slope | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 0.9× | within 2× at 0.1× | CV at 0.1× | CV at 1× | changed at 0.1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak (as published) | 56 | 5,385 | 90 % | 56 | 0.52 | 1.67 | 1.35 | 1.39 | 1.17 | 36 % | 29 % | 66 % | 22 of 56 |
| Skyline, isotope dot product ≥ 0.8 | 56 | 3,403 | 86 % | 43 | 0.88 | 1.16 | 0.72 | 0.70 | 0.91 | 46 % | 37 % | 30 % | 36 of 48 |
| Skyline, isotope dot product ≥ 0.9 | 56 | 2,223 | 82 % | 34 | 0.97 | 0.89 | 0.83 | 0.50 | 0.59 | 56 % | 38 % | 28 % | 31 of 36 |
| Skyline, identified peaks only | 56 | 545 | 0 % | 0 | 1.04 | — | 1.48 | 1.02 | 0.50 | — | 41 % | 31 % | 0 of 0 |
| andes, site-resolved elution groups | 56 | 2,424 | 51 % | 44 | 0.97 | 0.81 | 0.65 | 0.77 | 0.82 | 73 % | 13 % | 13 % | 41 of 44 |
| andes, the same without transfers | 56 | 1,183 | 0 % | 18 | 0.97 | 0.83 | 0.60 | 0.77 | 0.76 | 67 % | 8 % | 14 % | 16 of 18 |
| andes, every elution group (diagnostic) | 56 | 4,180 | 60 % | 47 | 1.01 | 0.77 | 0.61 | 0.75 | 0.89 | 74 % | 13 % | 12 % | 44 of 47 |
| andes, transfers the run detects | 56 | 1,957 | 40 % | 28 | 1.01 | 0.77 | 0.66 | 0.70 | 0.80 | 75 % | 12 % | 14 % | 27 of 28 |
| andes, above the quantification limit | 56 | 1,246 | 33 % | 17 | 0.93 | 0.90 | 0.63 | 0.69 | 0.70 | 76 % | 12 % | 9 % | 16 of 17 |
<!-- END generated: xl-quant-hsa-andes-common -->

The error of the log2 ratio between neighbouring levels, as median with its 95 % bootstrap
interval over residue pairs and their number (residue pairs with values at both levels). A
level that reads low as a whole shows here in the steps that touch it, whereas as the
reference it shifts every error of the tables above:

<!-- BEGIN generated: xl-quant-hsa-andes-steps (docs/benchmarks/render.py) -->
| values | 0.1× to 0.3× (expected +1.58) | 0.3× to 0.5× (expected +0.74) | 0.5× to 0.9× (expected +0.85) | 0.9× to 1× (expected +0.15) |
|---|---:|---:|---:|---:|
| Skyline, every peak (as published) | -0.75 [-1.09, -0.50] (90) | -0.61 [-1.02, -0.40] (90) | +0.03 [-0.46, +0.43] (90) | -0.88 [-1.21, -0.53] (90) |
| Skyline, isotope dot product ≥ 0.8 | -0.19 [-0.47, -0.05] (78) | +0.09 [-0.14, +0.41] (80) | -0.00 [-0.39, +0.33] (80) | -0.62 [-0.98, -0.50] (83) |
| Skyline, isotope dot product ≥ 0.9 | -0.17 [-0.32, -0.06] (60) | +0.02 [-0.24, +0.25] (69) | +0.07 [-0.21, +0.20] (70) | -0.51 [-0.62, -0.24] (69) |
| andes, site-resolved elution groups | -0.26 [-0.36, -0.20] (73) | +0.08 [-0.04, +0.16] (91) | +0.04 [-0.04, +0.15] (106) | -0.85 [-1.09, -0.68] (108) |
| andes, the same without transfers | -0.16 [-0.23, -0.00] (21) | +0.00 [-0.07, +0.25] (35) | -0.01 [-0.10, +0.06] (38) | -0.73 [-0.82, -0.60] (50) |
| andes, transfers the run detects | -0.20 [-0.28, -0.09] (42) | +0.05 [-0.04, +0.16] (62) | -0.00 [-0.11, +0.08] (75) | -0.78 [-0.88, -0.65] (95) |
| andes, above the quantification limit | -0.23 [-0.28, -0.09] (21) | +0.04 [-0.06, +0.18] (40) | -0.03 [-0.18, +0.04] (46) | -0.70 [-0.82, -0.61] (56) |
<!-- END generated: xl-quant-hsa-andes-steps -->

The errors against the 0.9× level instead of 1×, each row on its own residue pairs; the
[1× level](#the-1-level) delivered less than the 0.9× level, so the errors against it carry
that level:

<!-- BEGIN generated: xl-quant-hsa-andes-against-top (docs/benchmarks/render.py) -->
| values | error 0.1× | error 0.3× | error 0.5× | error 1× | abs. error 0.1× | abs. error 0.3× | abs. error 0.5× | abs. error 1× | within 2× at 0.1× | within 2× at 0.3× | within 2× at 0.5× | within 2× at 1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, every peak (as published) | +1.33 | +0.65 | -0.03 | -0.88 | 1.41 | 1.09 | 0.99 | 1.41 | 36 % | 43 % | 50 % | 39 % |
| Skyline, isotope dot product ≥ 0.8 | +0.38 | +0.03 | +0.00 | -0.62 | 0.96 | 0.61 | 0.67 | 0.87 | 54 % | 65 % | 68 % | 54 % |
| Skyline, isotope dot product ≥ 0.9 | +0.05 | +0.03 | -0.07 | -0.51 | 0.84 | 0.61 | 0.58 | 0.59 | 55 % | 64 % | 76 % | 64 % |
| Skyline, identified peaks only | +3.37 | +1.07 | +0.36 | -0.48 | 3.37 | 1.07 | 0.59 | 0.51 | 0 % | 50 % | 67 % | 67 % |
| andes, site-resolved elution groups | +0.10 | -0.23 | -0.04 | -0.85 | 0.47 | 0.50 | 0.31 | 0.87 | 78 % | 77 % | 80 % | 55 % |
| andes, the same without transfers | +0.06 | -0.05 | +0.01 | -0.73 | 0.17 | 0.20 | 0.15 | 0.75 | 95 % | 100 % | 97 % | 76 % |
| andes, every elution group (diagnostic) | +0.08 | -0.21 | -0.05 | -0.82 | 0.38 | 0.45 | 0.29 | 0.84 | 81 % | 81 % | 86 % | 59 % |
| andes, transfers the run detects | +0.04 | -0.17 | +0.00 | -0.78 | 0.35 | 0.35 | 0.26 | 0.78 | 78 % | 86 % | 88 % | 65 % |
| andes, above the quantification limit | +0.30 | -0.07 | +0.03 | -0.70 | 0.33 | 0.29 | 0.21 | 0.70 | 80 % | 90 % | 93 % | 73 % |
<!-- END generated: xl-quant-hsa-andes-against-top -->

**On the same peaks.** Where both tools measure one peak (the same peptides, link sites and
charge in the same run, each with one value there, and the apex of andes within Skyline's
peak bounds), the difference between them is one of measurement alone, not of which values
each reports. The steps of each tool on those values, with 95 % bootstrap intervals:

<!-- BEGIN generated: xl-quant-hsa-same-peak (docs/benchmarks/render.py) -->
| step (expected) | andes, peaks shared with every Skyline value (81 precursors) | Skyline on the same peaks | andes, peaks shared with Skyline at an isotope dot product ≥ 0.9 (82 precursors) | Skyline on the same peaks |
|---|---:|---:|---:|---:|
| 0.1× to 0.3× (+1.58) | -0.05 [-0.15, +0.01] (20) | +0.37 [+0.02, +0.88] (20) | -0.13 [-0.20, -0.04] (16) | +0.18 [-0.10, +0.56] (16) |
| 0.3× to 0.5× (+0.74) | -0.03 [-0.13, +0.16] (22) | +0.13 [-0.02, +0.35] (22) | -0.05 [-0.16, +0.10] (18) | +0.02 [-0.09, +0.15] (18) |
| 0.5× to 0.9× (+0.85) | +0.04 [-0.08, +0.10] (16) | +0.10 [+0.04, +0.26] (16) | +0.01 [-0.08, +0.09] (13) | +0.12 [+0.04, +0.26] (13) |
| 0.9× to 1× (+0.15) | -0.65 [-0.74, -0.63] (14) | -0.68 [-0.70, -0.59] (14) | -0.63 [-0.71, -0.63] (13) | -0.67 [-0.70, -0.59] (13) |
<!-- END generated: xl-quant-hsa-same-peak -->

- On the peaks it shares with every Skyline value, andes reads the steps from 0.1× to 0.9×
  within 0.05 log2 of the expected ratios (−0.05, −0.03, +0.04), and each of its intervals
  holds zero. Skyline's values on the same peaks read all three steps too large (+0.37,
  +0.13, +0.10), with intervals that exclude zero on the first and the third; on the first
  step the intervals of the two tools are apart. On the peaks shared with Skyline's values at
  a dot product of 0.9 the picture is the same, with andes at −0.13 on the first step.
- The drop from 0.9× to 1× is the same in both tools on the same peaks (−0.65 and −0.68): it
  is in the runs, not in either quantification ([the 1× level](#the-1-level)).

**At the same completeness.** Skyline's filtered views are points on a curve that trades
residue pairs with a value at every level against accuracy; andes has such a curve too, when
its transfers are kept only above a feature score
([`xl_quant_hsa_dilution_curve.json`](../../results/xl_quant_hsa_dilution_curve.json)). Rows of
both tools, sorted by completeness:

<!-- BEGIN generated: xl-quant-hsa-curve (docs/benchmarks/render.py) -->
| values | at every level | step 0.1× to 0.3× (expected +1.58) | step 0.3× to 0.5× (expected +0.74) | step 0.5× to 0.9× (expected +0.85) | step 0.9× to 1× (expected +0.15) | abs. error 0.1× against 0.9× | abs. error 0.3× against 0.9× | abs. error 0.5× against 0.9× | CV at 0.1× | CV at 1× |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Skyline, isotope dot product ≥ 0.5 | 86 | -0.36 | -0.28 | -0.07 | -0.71 | 1.04 | 0.96 | 0.89 | 33 % | 65 % |
| Skyline, isotope dot product ≥ 0.6 | 81 | -0.31 | -0.27 | +0.06 | -0.85 | 1.12 | 0.82 | 0.75 | 31 % | 59 % |
| Skyline, isotope dot product ≥ 0.7 | 79 | -0.33 | -0.11 | -0.02 | -0.68 | 1.06 | 0.75 | 0.74 | 30 % | 44 % |
| Skyline, isotope dot product ≥ 0.8 | 73 | -0.19 | +0.09 | -0.00 | -0.62 | 0.96 | 0.61 | 0.67 | 33 % | 40 % |
| andes, every accepted value | 72 | -0.26 | +0.08 | +0.04 | -0.85 | 0.47 | 0.50 | 0.31 | 15 % | 18 % |
| Skyline, isotope dot product ≥ 0.85 | 69 | -0.14 | +0.08 | +0.09 | -0.67 | 0.89 | 0.59 | 0.59 | 31 % | 37 % |
| andes, transfers at a feature score ≥ 0.004 | 64 | -0.28 | +0.10 | +0.03 | -0.80 | 0.49 | 0.46 | 0.29 | 15 % | 18 % |
| Skyline, isotope dot product ≥ 0.9 | 54 | -0.17 | +0.02 | +0.07 | -0.51 | 0.84 | 0.61 | 0.58 | 34 % | 30 % |
| andes, transfers at a feature score ≥ 0.007 | 46 | -0.21 | +0.13 | +0.01 | -0.78 | 0.32 | 0.37 | 0.29 | 15 % | 17 % |
| andes, transfers the run detects (`apex_to_threshold` ≥ 1) | 39 | -0.20 | +0.05 | -0.00 | -0.78 | 0.35 | 0.35 | 0.26 | 13 % | 18 % |
| andes, transfers at a feature score ≥ 0.012 | 37 | -0.17 | +0.04 | -0.02 | -0.74 | 0.34 | 0.35 | 0.25 | 12 % | 15 % |
| andes, transfers at a feature score ≥ 0.017 | 33 | -0.17 | +0.04 | -0.05 | -0.73 | 0.28 | 0.32 | 0.24 | 12 % | 15 % |
| andes, transfers at a feature score ≥ 0.022 | 27 | -0.17 | +0.03 | -0.04 | -0.66 | 0.24 | 0.26 | 0.25 | 11 % | 14 % |
| Skyline, isotope dot product ≥ 0.95 | 26 | -0.13 | +0.05 | +0.07 | -0.51 | 0.37 | 0.54 | 0.44 | 34 % | 19 % |
| andes, transfers at a feature score ≥ 0.036 | 23 | -0.18 | +0.03 | -0.04 | -0.71 | 0.24 | 0.29 | 0.19 | 11 % | 14 % |
<!-- END generated: xl-quant-hsa-curve -->

- At every completeness, andes has the smaller absolute errors against 0.9× and about half
  the CV.
- The default (every accepted value) is the deepest point of the andes curve. At the depth
  of Skyline's view at 0.8 (73 residue pairs at every level against 72), its middle steps are
  as close to the expected ratios (+0.08 and +0.04 against +0.09 and −0.00), with half the
  errors and the CV.
- The view without a chosen number, transfers the run detects (39), has steps from 0.1× to
  0.9× within 0.07 log2 of Skyline's view at 0.9 (54), with less than half its errors and
  CV.
- The step from 0.9× to 1× is a drop at every point of both curves ([the 1×
  level](#the-1-level)).
- The scores swept are not defaults: the transfer score has no unit of its own (its height
  term is relative to the largest feature of the experiment), and these thresholds are set
  on this dataset. The default stays every accepted value, at a transfer q-value of 5 %.

What andes measured, and what it cost on four cores:

<!-- BEGIN generated: xl-quant-hsa-andes-depth (docs/benchmarks/render.py) -->
| | count |
|---|---:|
| features measured (a charge of an elution group in a run) | 8,119 |
| of these, rejected by andes and not scored | 1,875 |
| accepted values, every elution group | 6,244 |
| of these, from a run without an identification of the group | 4,125 |
| of the accepted values, of groups whose link sites are not resolved (not scored) | 2,801 |
| accepted values of site-resolved elution groups | 3,443 |
| residue pairs with a site-resolved elution group | 126 |
| residue pairs that only unresolved groups name (not scored) | 16 |
<!-- END generated: xl-quant-hsa-andes-depth -->

<!-- BEGIN generated: xl-quant-hsa-andes-run (docs/benchmarks/render.py) -->
| step | wall (min) | CPU (min) | peak memory (GB) |
|---|---:|---:|---:|
| cross-link search | 3.7 | 10.5 | 3.3 |
| cohort FDR (`andes cohort xl-fdr`) | 0.1 | 0.1 | 0.5 |
| the search again, with quantification and match between runs | 4.6 | 12.4 | 4.7 |
<!-- END generated: xl-quant-hsa-andes-run -->

Reading the tables:

- **Depth.** andes has 40 % more residue pairs than the document at the same residue-pair
  FDR, counting only those whose link sites the spectra place. 72 of them have a value at
  every level: 18 more than Skyline's view at an isotope dot product of 0.9, and 7 fewer
  than its view at 0.7, whose slope is 0.74 ([reference table](#hsa-dilution)). The
  every-peak view is complete by construction: Skyline places a peak for every precursor in
  every run and controls none of them.
- **Precision.** The CV of andes is about half that of Skyline's filtered view at both ends
  of the series, with and without transfers. Skyline's strictest view (dot product ≥ 0.95)
  reaches 19 % at 1×, on 26 residue pairs with a value at every level.
- **Accuracy, against the 0.9× level.** andes has the smaller absolute error at 0.1×, 0.3×
  and 0.5× (0.47, 0.50 and 0.31 against 0.84, 0.61 and 0.58) and more residue pairs within
  2× at each. The identified values of andes have a median absolute error of 0.2 log2 or
  less at every level. The median error of Skyline's filtered view is closer to zero at
  0.3×, where andes reads low by 0.23 log2 (without transfers by 0.05).
- **Accuracy, against the 1× level** (the first tables), the errors of every row carry the
  1× level, which reads low ([below](#the-1-level)); a row whose low levels read low too
  gets smaller errors there for it.
- **Steps.** On the two middle steps andes is within 0.08 and 0.04 log2 of the expected
  ratio and Skyline's filtered views within 0.09 and 0.07; without transfers andes is within
  0.01. From 0.1× to 0.3× the error is −0.26 against −0.17 and −0.19. On none of these three
  steps do the 95 % intervals of andes and of Skyline's views at 0.8 and 0.9 separate, and
  those of andes are two to three times narrower. The step from 0.9× to 1× is a drop in
  every row, where +0.15 is expected: −0.85 in andes, −0.62 in Skyline's view of the same
  depth (0.8, intervals overlapping) and −0.51 in its view at 0.9 (intervals apart).
- **Values near the detection limit.** The median apex is 1.5 times the detection limit at
  0.1× and 9.5 times at 0.9×, so the flanks of most peaks in the lower half of the series go
  unrecorded. The isotope areas are censored fits for that reason ([what was
  tried](#what-was-tried)): before, the middle steps were stretched by +0.27 log2 each. Above
  the quantification limit the absolute errors against 0.9× are 0.2 to 0.3 log2, on 19
  residue pairs with a value at every level: the trade Skyline's dot-product filter makes.
- **Transfers are counted apart.** The row without transfers has the same residue pairs but
  few with values at every level: match between runs is what makes the series complete.
  A transfer is a quantity only at a q-value of 5 % against its decoy and when its peak is
  not that of another elution group; the counts table gives the features that were measured
  and rejected.
  Its false-transfer rate is not measured here, where every cross-link is in every run
  ([below](#two-samples-that-share-no-cross-link)).
- **Site isomers.** Of the residue pairs of andes, the ones that only unresolved groups name
  are not in the first row. The Skyline rows include their counterpart: 60 of the 638
  precursors of the document share a peak with another site of the same peptide pair.
- **One protein.** These are 15 runs of one protein on one instrument;
  [the replicates](#replicates-of-one-sample) are the same protein, of another year.

### The 1× level

The values identified in each run, which do not depend on any quantity, fall from the 0.9×
runs to the 1× runs, in the published document as in andes, although the 1× runs hold 11 %
more of the cross-linked protein:

<!-- BEGIN generated: xl-quant-hsa-andes-identified (docs/benchmarks/render.py) -->
| level | Skyline document: identified peaks per run | andes: identified values per run |
|---|---:|---:|
| 0.1× | 14, 3, 10 | 40, 38, 43 |
| 0.3× | 26, 20, 25 | 65, 67, 69 |
| 0.5× | 44, 33, 44 | 93, 97, 94 |
| 0.9× | 142, 169, 150 | 163, 164, 150 |
| 1× | 84, 85, 51 | 135, 115, 115 |
<!-- END generated: xl-quant-hsa-andes-identified -->

- **The 1× runs delivered less signal than the 0.9× runs.** Fewer precursors were identified
  there, by xiSEARCH as by andes, and every quantity reads the step from 0.9× to 1× as a
  drop. The errors against 1× therefore measure that level as much as the quantification;
  the table against 0.9× and the steps between the other levels do not.
- **andes reads the drop larger than Skyline's view at 0.9**, −0.85 [−1.09, −0.68] against
  −0.51 [−0.62, −0.24]; Skyline's view of the same depth (0.8) reads −0.62 [−0.98, −0.50].
  On the peaks both measure the two tools read the same drop (−0.65 and −0.68, [above](#andes-against-the-reference)):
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
- Centring the replicate runs is in the [replicates](#replicates-of-one-sample) section.

### Replicates of one sample

`hsa_replicates` is a second set of runs of cross-linked HSA, of another year: ten injections
of one digest and ten separate cross-linking reactions. Each group is run as an experiment of
its own (`xlq.andes --group`, 31 GB of raw files a group), with the settings of the dilution
series, by andes at eb69169, the version of the dilution numbers above. The
reference is Skyline's published CV report of the same runs.
Its areas are not published, so only the CVs can be set next to each other, and they are not
the same quantity: the report gives the CV of the monoisotopic peak of every precursor of the
document, with a peak placed in every run; andes gives the CV of its envelope quantity over
the precursors it has in every run.

<!-- BEGIN generated: xl-quant-hsa-replicates-andes (docs/benchmarks/render.py) -->
| replicates | runs | Skyline report: precursors | median CV | andes: precursors in every run | median CV | median CV, runs centred | without transfers | median CV | every elution group (diagnostic) | median CV | residue pairs in every run | share of its residue pairs | median CV | residue pairs called changed between halves |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| injection | 10 | 518 | 13.8 % | 245 | 12.5 % | 11.7 % | 21 | 7.5 % | 453 | 14.8 % | 102 | 69 % | 11.4 % | 0 of 135 |
| reaction | 10 | 533 | 33.0 % | 237 | 38.2 % | 25.4 % | 41 | 37.5 % | 409 | 40.1 % | 101 | 55 % | 36.4 % | 0 of 165 |
<!-- END generated: xl-quant-hsa-replicates-andes -->

- **Injection replicates.** The site-resolved precursors that andes has in all ten runs have a
  lower median CV than the report's, and there are half as many of them. With the groups whose
  sites are not resolved (the report counts site isomers as precursors too), the number is
  close to the report's and the CV 1.0 point higher.
- **Match between runs makes the set complete.** Without transfers, few precursors have a
  value in every run.
- **No false differential call.** Between two halves of the ten injections, split so that a
  drift over the injection order cancels, no residue pair is called changed.
- **Reaction replicates.** As measured, andes has the higher CV, 38.2 % against the report's
  33.0 %. The ten reactions differ in overall signal: the offset of each run from the group
  spans 1.2 log2 in the andes values (−0.51 to +0.67; 0.18 among the injections), which alone
  makes a CV of 28 %. The paper gives its replicate areas "after integration and
  normalization" (Müller et al., J. Am. Soc. Mass Spectrom. 2018, Fig. 2) without naming the
  method, and the report does not say which areas its CVs are of.
- **The offsets are signal, not error.** They follow the values identified in each run, which
  no quantity enters:

<!-- BEGIN generated: xl-quant-hsa-replicates-offsets (docs/benchmarks/render.py) -->
| replicates | offset of each run (log2, in run order) | identified values of each run | correlation | CV of the offsets alone |
|---|---|---|---:|---:|
| injection | +0.07, +0.09, +0.07, +0.09, +0.01, +0.01, +0.03, -0.00, -0.07, -0.09 | 200, 207, 201, 205, 89, 208, 217, 201, 191, 189 | 0.19 | 4 % |
| reaction | -0.44, +0.26, +0.08, -0.35, +0.41, +0.04, -0.51, +0.42, +0.67, -0.21 | 162, 183, 224, 197, 235, 227, 170, 234, 235, 196 | 0.80 | 28 % |
<!-- END generated: xl-quant-hsa-replicates-offsets -->

  Every tool's raw areas carry them. Added in quadrature, the CV of the offsets (28 %), the
  injection CV of the report (13.8 %) and the variation of single cross-links from reaction
  to reaction (about 23 %: andes's centred reaction CV of 25.4 % beside its injection CV of
  11.7 %, a property of the reactions, not of a tool) give about 39 % for raw areas, which is
  close to what andes reads raw (38.2 %). A raw report at 33.0 % would need far less of that variation than
  the chemistry has; the report's CVs are of normalised areas, as the paper says of its
  replicate areas.
- **With the runs centred** (each run shifted by its offset, the median deviation of its
  precursors from their group means; column "runs centred"), the CV of andes is 25.4 % for
  the reactions and 11.7 % for the injections, which the shift barely changes: against the
  normalised report, andes is the more precise in both groups.
- Result files: [`xl_quant_hsa_replicates_andes.json`](../../results/xl_quant_hsa_replicates_andes.json)
  and the run record of each group, `xl_quant_hsa_replicates_<group>_andes_run.json`.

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
- **A rate needs runs that share some cross-links and lack others.** None of the four
  datasets is of that kind: the dilution runs share all, these two share none.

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
| isotope dot product ≥ 0.7 | 90 | 6,435 | 87 % | 79 | 0.74 | +1.04 | +0.74 | +0.75 | +0.68 | 44 % | 47 of 81 |
| isotope dot product ≥ 0.9 | 89 | 3,405 | 82 % | 54 | 0.84 | +0.38 | +0.48 | +0.41 | +0.51 | 30 % | 43 of 57 |
| isotope dot product ≥ 0.95 | 88 | 2,169 | 80 % | 26 | 0.80 | +0.57 | +0.48 | +0.40 | +0.51 | 19 % | 28 of 36 |
| identified peaks only | 90 | 900 | 0 % | 0 | 1.02 | — | +1.39 | +0.77 | +0.48 | 31 % | 0 of 0 |
<!-- END generated: xl-quant-hsa-dilution -->

- **Every peak, as published.** Every residue pair has a value in every run, but the slope is
  far below 1.
  - Nine in ten values come from runs where that precursor was not identified (Skyline's
    `aligned` or `false` peaks). Skyline places these peaks without controlling their error,
    and filtering them by peak quality brings the slope closer to 1 (next point).
- **Isotope dot-product filter.** A filter on Skyline's isotope dot product trades depth for
  accuracy: the slope rises, and the residue pairs with values at every level fall by two
  fifths at 0.9 and by more than two thirds at 0.95.
- **Identified values alone** are too sparse for this design. No residue pair has two at 0.1×,
  and the slope rests on 7, 9 and 21 residue pairs at 0.3×, 0.5× and 0.9×.
- **Positive error at every level, including 0.9×.** An error above +0.15 at 0.9× means the
  0.9× runs read higher than the 1× runs, and they do in every view.
  - This is not one injection that went wrong: the injections of a level agree within a few
    tenths of a log2 (table below).
  - The 1× level as a whole reads low, which shifts every ratio by the same amount. Such a
    shift goes into the intercept of the fit, not into the slope.

<!-- BEGIN generated: xl-quant-hsa-injections (docs/benchmarks/render.py) -->
| level | offsets of its injections (log2) | spread |
|---|---|---:|
| 0.1× | -0.03, +0.16, -0.02 | 0.19 |
| 0.3× | -0.02, +0.20, +0.00 | 0.22 |
| 0.5× | +0.17, +0.17, +0.08 | 0.10 |
| 0.9× | +0.31, -0.02, -0.06 | 0.38 |
| 1× | +0.10, +0.06, -0.05 | 0.16 |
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
  gets it as its own value. The reference numbers still count such values under their
  residue pairs. andes measures such a peak once and keeps it out of a residue pair when its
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

- **Reference workflow runs.** Run xiSEARCH + xiFDR + a current Skyline for `hsa_replicates`
  (its areas are not published) and for the transfer designs, from the raw files. Skyline
  runs on Windows, or in its Docker image under Wine.
- **Site-isomer rule for the reference arm.** andes applies it in its own table
  (`site_resolved`). For a Skyline document the harness only counts the affected precursors;
  it does not take them out of the residue pairs.
