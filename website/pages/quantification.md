# Quantification

andes is a search engine **and** a quantification engine. Identification and quantification share
one run, one index and one error model, so a quantity always knows which identification supports
it.

```mermaid
flowchart TD
    S["Search"] --> PIN["PSMs"]
    PIN --> PC["Percolator q-values"]
    PC --> L{"Label type"}
    L -->|"TMT / iTRAQ"| T["--tmt<br/>reporter ions per PSM<br/>impurity correction<br/>purity, S/N, interference<br/>--tmt-unmix"]
    L -->|"label-free"| F["--lfq<br/>MS1 features per precursor<br/>isotope-envelope matching"]
    L -->|"SILAC / dimethyl"| LP["--label<br/>joint fit of every channel<br/>match between channels"]
    LP --> O
    F --> M["--mbr<br/>library + RT alignment across runs<br/>transfers with their own q-values"]
    T --> O["QPX feature view<br/>(Parquet)"]
    M --> O
    O --> P["Protein inference and<br/>protein quantification"]
```

| Mode | Flag | What you get |
|---|---|---|
| Reporter ions | `--tmt` | per-PSM reporter intensities (TMT/iTRAQ), isotope-impurity corrected, with the purity, signal-to-noise and interference of each scan |
| Interference removal | `--tmt-unmix` | per-scan co-isolation estimate and unmixed channels; [details](features/tmt-unmix.md) |
| Label-free | `--lfq` | MS1 feature quantities per precursor and run |
| Labelled pairs | `--label silac2\|silac3\|dimethyl2\|dimethyl3` | every channel of a SILAC or dimethyl peptide from one joint MS1 fit (shared elution, overlapping channels unmixed, deuterium RT offsets learned), unidentified channels matched with their own q-values, log-ratios to a reference channel; with `--mbr`, transfers between runs |
| Match between runs | `--mbr` | quantities in runs without an identification, each with an evidence type and its own q-value; [details](features/mbr.md) |
| Cluster scale | `andes quant library / extract / finalize` | the same MBR split into per-run steps for many runs on a cluster |

## Label-free accuracy on ProteoBench

Median |ε| is the median absolute error of the measured log-ratio against the known mixture
ratio (lower is better); the x axis is the number of precursors quantified in at least 3 runs. Each
point is one leaderboard submission (public snapshot of 2026-07-16); andes is the default
setting at transfer q 0.01 (2026-12-27, `42142e22`).

![Precursors quantified against median ratio error, every submission on two ProteoBench modules](figures/quant_accuracy.svg)

The points of the figure:

<!-- BEGIN generated: proteobench-plotted (docs/benchmarks/render.py) -->
| module | submission | precursors in ≥ 3 runs | median \|ε\| | CV |
|---|---|---:|---:|---:|
| QExactive (PXD028735) | **andes** | 64,956 | 0.160 | 0.112 |
| | FragPipe 23.0 (most) | 63,701 | 0.200 | 0.156 |
| | FragPipe 23.0 (lowest ε) | 54,374 | 0.190 | 0.154 |
| | MaxQuant 1.5.3 | 44,299 | 0.210 | 0.219 |
| | MaxQuant 2.4.13 | 29,737 | 0.192 | 0.199 |
| | i2MassChroQ 1.0.16 | 74,697 | 0.222 | 0.132 |
| | i2MassChroQ 1.2.0 | 49,433 | 0.198 | 0.120 |
| | AlphaPept 0.5.0 | 37,760 | 0.219 | 0.165 |
| | AlphaPept 0.5.3 | 36,176 | 0.214 | 0.165 |
| | Sage 0.15.0-beta.2 | 81,933 | 0.388 | 0.393 |
| Astral (PXD070049) | **andes** | 37,382 | 0.171 | 0.093 |
| | FragPipe 23.0 | 39,057 | 0.212 | 0.127 |
| | FragPipe 22.1 | 29,105 | 0.181 | 0.078 |
| | MaxQuant 2.6.7 | 20,283 | 0.160 | 0.092 |
| | i2MassChroQ 1.2.6 | 36,469 | 0.197 | 0.095 |
| | i2MassChroQ 1.2.9 | 24,803 | 0.178 | 0.077 |
| | Sage 0.14.6 | 30,319 | 0.167 | 0.070 |
| | DIA-NN 2.6.0 (most) | 93,237 | 0.277 | 0.159 |
| | DIA-NN 2.6.0 (lowest ε) | 16,363 | 0.123 | 0.079 |
<!-- END generated: proteobench-plotted -->

Read the figure with its conditions:

- **Q Exactive module** (6 runs, human/yeast/*E. coli*): without transfers andes has 52,166
  precursors at 0.154 and CV 0.105. The submissions with more precursors than andes all have a
  higher median error; Sage's transferred values are not error-controlled.
- **Astral module** (6 runs): several submissions have a lower median error than andes, mostly at
  fewer precursors; andes's CV is above most submissions. Without transfers andes has 31,739
  precursors at the same median error.
- Error control on transferred values differs between submissions; the
  [benchmark report](benchmarks/additional.md#against-the-proteobench-leaderboard) lists what each one checks.
- andes error control: PSM FDP 0.84–0.85% and entrapment-only quantified precursors 0.20–0.21% on
  the Q Exactive set; not measured on Astral.

Cost: 6.2k CPU-seconds for the 6 Q Exactive runs, 5.9k for the 6 Astral runs.

## Match between runs on and off

Eight truth designs (UPS1 in yeast at several levels, human/yeast/*E. coli* mixtures, an absence
design and a blank run) are quantified by andes, MaxQuant 2.7.0.0 and FragPipe (IonQuant, match
between runs on, normalisation off) and read through one evaluation of the raw intensities of every
tool (andes at `09e1c00d`, 2026-11-05). With match between runs on, andes reports 1.1 to 1.6 times
as many cells as without it. Differential expression is scored on the proteins that andes, MaxQuant and
FragPipe all test, with the expected sign required (wrong-sign calls count as false). On that basis andes's
true positives rise from 1,068 to 1,300 (UPS1 in yeast, PXD009740), 1,007 to 1,047 (Q Exactive mixture) and
640 to 685 (Astral mixture); MaxQuant's rise from 1,047 to 1,304, 824 to 857 and 465 to 650 on the same sets.
andes is ahead on the Q Exactive mixture (1,047 against 857 for MaxQuant and 946 for FragPipe) and ties on the
others, with more false calls than MaxQuant on all of them (305 against 129 on PXD009740, 110 against 37 on
the Q Exactive mixture). MaxQuant also has the lower gross errors on the identified cells; andes has the lower
protein CV and more precursors on every set (its search used chimeric spectra, the secondary-modification pass (the chemistry stage) and
PSM-level FDR, the other tools a protein-level 1% FDR, so depth is not settings-matched; with matched settings andes' precursors fall 31% on the two UPS1 sets, to the tools' level, and 6-12% on QE and Astral, while its DE true positives do not change). On a design where
yeast is absent from 20 runs, 0.20% of andes's transferred rows are yeast (0.08% at `quant_q ≤ 0.01`) against
0.09% for FragPipe; on yeast-enriched rows only it is 0.052% against 0.010%, and 0.052% against 0.072% when rows
with no reference are counted. The tables, settings and rules are in
the [benchmark report](benchmarks/lfq.md#truth-designs).

## TMT

- Reporter extraction and impurity correction match OpenMS IsobaricAnalyzer exactly on the same
  scans.
- Known ratios (nine datasets, 45 acquisitions in 16 sets, TMT10 to TMTpro 18-plex, reporters in MS2 and MS3), every tool at 1%
  protein FDR and read from its own protein table, andes with [mokume](https://github.com/bigbio/mokume): the protein ratio error is
  **11% below** FragPipe 21.1's and 4% below MaxQuant 2.7.0.0's, andes finds 12% and 29% more of the changed proteins at the same share
  of false changes, and quantifies 4% and 32% more protein values. MaxQuant has the lower error on one set and finds more changes on
  another. The [report](benchmarks/tmt.md#known-ratios-nine-datasets) has every set, the settings and the limits.
- Knockout interference (PXD017803): 0.062 on SPS-MS3, 0.027 on RTS-MS3 and 0.192 on hrMS2 against MaxQuant's 0.054, 0.038 and 0.156; details on the
  [unmixing page](features/tmt-unmix.md).
- Match between runs for reporter ions is opt-in (`--tmt --mbr`, hrMS2 only). On PXD014750 it adds
  299 and 169 transfers at `quant_q ≤ 0.01` (two entrapment databases; 193,965 and 194,527 identified rows). Their
  wrong-value rate is 0.10 and 0.40 points below that of the identified values (95% intervals −0.86 to
  +1.05 and −1.23 to +0.97). The channel ratios of the yeast transfers are compressed: the slope of their
  log2 channel profile is 0.92 and 0.55 (medians of 15 and 10 transfers) of the slope of the same peptide
  identified in other runs, where 1 means no compression.
  MaxQuant's isobaric match between runs transfers 7,499 cells at +1.53 points and SIMSI-Transfer
  16,511 at +0.40.

## At scale

A 500-run study (PXD042233: Q Exactive HF/HF-X and Exploris 480) gives 243,895 precursors in at
least 3 runs and 9,208 protein groups at transfer, precursor and protein q ≤ 0.01, for 146 CPU-hours
end to end. See the [benchmark report](benchmarks/lfq.md#large-study-pxd042233-500-runs) for the conditions, and
[§10 of the reference](reference.md#10-quantification) for every parameter.
