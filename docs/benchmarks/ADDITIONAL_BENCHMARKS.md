# andes benchmarks: supplementary tables

Tables behind the rows of the [benchmark pages](README.md) that most readers do not need: per-run and per-level
breakdowns, the full ProteoBench leaderboard, and diagnostics that only andes exposes. Builds,
settings and verdicts are those of the matching section.

## timsTOF per run

From [Identification, timsTOF DDA-PASEF](identification.md#timstof-dda-pasef-4-runs).

Per run (mean over six draws; andes `42142e22`, its wall time and memory at `2ee76dd6`; Comet 2026-12-28, its
wall time and memory 2026-11-09; peptides are distinct sequences; protein groups at 1% protein FDR with
their FDP by the paired estimator):

| run | tool | PSMs | entrapment-estimated FDP | PSMs at 1% | peptides | protein groups | group FDP | wall | memory |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PXD053748 `..._4363` (plasma, 30 min) | andes | 15,800 | 0.77% | 16,119 | 3,918 | 288 | 1.03% | 55 s | 2.4 GB |
| | Comet | 13,741 | 1.09% | 13,667 | 3,350 | 275 | 0.77% | 159 s | 6.2 GB |
| PXD053748 `..._4367` (plasma, 50 min) | andes | 19,071 | 0.79% | 19,448 | 3,867 | 238 (278–296 on five draws, 0 on one) | 0.70% (five draws) | 56 s | 2.5 GB |
| | Comet | 15,722 | 1.18% | 15,437 | 3,268 | 266 | 1.24% | 176 s | 6.4 GB |
| PXD064202 `..._2442` (astrocytes) | andes | 37,159 | 0.99% | 37,173 | 15,101 | 2,546 | 0.91% | 54 s | 2.3 GB |
| | Comet | 30,602 | 1.35% | 29,647 | 13,144 | 2,243 | 1.66% | 186 s | 6.0 GB |
| PXD064202 `..._2403` (astrocytes) | andes | 60,119 | 0.93% | 60,303 | 24,721 | 3,582 | 1.11% | 62 s | 2.7 GB |
| | Comet | 50,376 | 1.41% | 48,767 | 21,783 | 3,242 | 1.87% | 222 s | 6.1 GB |

andes alone, one shuffle draw and the natural yeast design (`42142e22`; 6,067 yeast proteins). "No
conserved" is the entrapment-estimated FDP without hits on yeast proteins with a human homolog at 40% identity over 60%
length; it was measured at `2ee76dd6` with 6,733 yeast proteins, 907 of them conserved, and not repeated:

| run | shuffle PSMs | shuffle entrapment-estimated FDP | shuffle PSMs at 1% | natural PSMs / entrapment-estimated FDP / PSMs at 1% | no conserved (`2ee76dd6`) |
|---|---:|---:|---:|---|---|
| `..._4363` | 15,733–15,766 | 0.81–0.83% | 16,011–16,086 | 16,344–16,434 / 1.07–1.25% / 16,123–16,259 | 0.80–0.95% |
| `..._4367` | 18,871–18,925 | 0.69–0.71% | 19,313–19,465 | 19,685–19,784 / 0.86–0.94% / 19,827–19,931 | 0.79–0.86% |
| `..._2442` | 37,091–37,227 | 0.79–0.94% | 37,331–37,397 | 37,901–37,925 / 1.58–1.70% / 36,463–36,666 | 0.93–1.02% |
| `..._2403` | 60,017–60,082 | 0.94–0.98% | 60,119–60,180 | 61,133–61,259 / 1.23–1.32% / 60,392–60,675 | 0.72–0.78% |

## ProteoBench

From [Label-free quantification, ProteoBench](lfq.md#proteobench).

### andes on the two ProteoBench modules


Setup: "Quant LFQ DDA ion" modules, six runs each: QExactive (PXD028735, Q Exactive HF-X) and
Astral (PXD070049, 15 min, 50 ng); human/yeast/E. coli at known A:B ratios. andes `42142e22`,
2026-12-27, vendor `.raw`, defaults (`--predict rt`), native `--rescore` (seed 42), scored with
`proteobench` 0.18.6 ("Custom" format via [`proteobench/andes_to_proteobench.py`](proteobench/)).
Quantity: `quantity_normalized` (run loading and gradient drift removed) unless a row says raw.
Cells read precursors ≥ 3 runs / median |ε| / E. coli |ε| / CV. Rows marked § are from `09e1c00d`
(2026-11-05, peak-picked mzML, Percolator 3.7.1) and were not repeated. The first five rows hold the precursors
of protein groups at 1% protein FDR over the six runs; the others have no protein filter.

| view | QExactive | Astral |
|---|---|---|
| default: transfer q ≤ 0.01, normalised | 64,956 / 0.160 / 0.260 / 0.112 | 37,382 / 0.171 / 0.240 / 0.093 |
| raw `quantity` (what quantms receives) | 64,956 / 0.223 / 0.302 / 0.242 | 37,382 / 0.188 / 0.234 / 0.094 |
| transfer q ≤ 0.05 | 73,424 / 0.173 / 0.398 / 0.127 | 45,370 / 0.192 / 0.321 / 0.115 |
| identified rows only (no match between runs) | 53,203 / 0.152 / 0.219 / 0.102 | 32,613 / 0.168 / 0.225 / 0.085 |
| precursors in ≥ 1 run / all 6 runs (default) | 79,505 / 37,601 | 48,519 / 20,127 |
| default, without the protein filter | 65,197 / 0.161 / 0.261 / 0.112 | 37,535 / 0.171 / 0.242 / 0.093 |
| by abundance §, quartile Q1 (lowest): \|ε\| / E. coli \|ε\| / CV | 0.279 / 0.461 / 0.195 | 0.319 / 0.406 / 0.194 |
| Q2 § | 0.169 / 0.263 / 0.130 | 0.208 / 0.303 / 0.138 |
| Q3 § | 0.136 / 0.205 / 0.105 | 0.161 / 0.212 / 0.103 |
| Q4 (highest) § | 0.122 / 0.183 / 0.077 | 0.122 / 0.197 / 0.060 |
| opt-in `--predict rt,ms2` / andes-ms2 with both AlphaPeptDeep and DeepLC RT (two RT models, which one run can no longer combine): precursors (default on that build) | 67,906 / 68,077 (65,391) | 34,413 / 33,987 (33,876) |
| CPU-s §, six runs: search + Percolator / library / extract / finalize per threshold | 5.8k / 4 / 0.2k / 0.2k | 5.8k / 4 / 30 / 0.1k |
| wall §: search per run / extract per run / finalize | 3–4 min / 6 s / 34 s | 3–4 min / 2 s / 19 s |
| PSM FDP at `q ≤ 0.01` § (entrapment, T/E 1.075) | 0.84–0.85% | — |
| entrapment-only share of precursors ≥ 3 runs §, transfer q 0.01 / 0.05 | 0.20–0.21% / 0.26–0.27% | — |
| false-donor share of transfers §, entrapment / identity-decoy estimate, q 0.01 | 0.22–0.26% / 0.28–0.29% | — |
| same §, transfer q 0.05 | 0.37–0.40% / 0.42–0.47% | — |

- The error-control rows were measured on QExactive only, seeds 42, 1 and 2, at `09e1c00d`. The
  decoy estimate was above the measured share in all three seeds at both thresholds; three seeds do
  not make it an upper bound. The wrong-peak part has no entrapment check.
- The `--predict` rows are from 2026-10-21 at `a27a72c`, before the extraction change of #240.
- Raw `quantity` is less accurate than most leaderboard submissions; normalisation differs between
  tools, so the |ε| column does not compare extraction alone.

### Native rescoring against Percolator 3.7.1 (2026-12-03)

Setup: both modules re-run on the vendor `.raw` files with the same defaults and seed 42, rescored
by native `--rescore` and, as the control, by Percolator 3.7.1 through the external backend of main
`e5f31b86`; `proteobench` 0.18.6. Cells read precursors ≥ 3 runs / median |ε| / E. coli |ε| / CV.

| view | QExactive, native | QExactive, 3.7.1 | Astral, native | Astral, 3.7.1 |
|---|---|---|---|---|
| default | 63,229 / 0.159 / 0.239 / 0.111 | 63,525 / 0.161 / 0.249 / 0.112 | 36,438 / 0.174 / 0.249 / 0.095 | 36,713 / 0.174 / 0.251 / 0.095 |
| precursors in ≥ 1 run / all 6 runs | 79,226 / 35,567 | 79,271 / 36,002 | 48,307 / 19,310 | 48,480 / 19,545 |

Native views at the same build: raw `quantity` 63,229 / 0.224 / 0.298 / 0.242 (QExactive) and
36,438 / 0.191 / 0.232 / 0.096 (Astral); transfer q ≤ 0.05 72,652 / 0.175 / 0.404 / 0.127 and
44,666 / 0.194 / 0.337 / 0.117; identified rows only 52,192 / 0.152 / 0.204 / 0.102 and
31,608 / 0.169 / 0.232 / 0.086.

- Native rescoring reports 0.5-0.7 % fewer precursors in ≥ 3 runs and 1.2 % fewer in all six runs,
  at equal or lower error on both modules. One seed per arm.
- Precursors in all six runs are lower than at `09e1c00d` (2026-11-05: 41,370 / 24,393) with either
  rescorer, so that drop does not come from the rescoring. The next section gives its main cause.

### Precursors in all six runs and the per-run transfer FDR (2026-12-27)

At `42142e22` precursors in all six runs are 9% (QExactive) and 17% (Astral) below `09e1c00d`. Most of
the drop comes from #370: with 2 to 16 runs, the transfer q-value is stratified by the run that receives
the transfer, so its false rate is estimated from that run's own decoys and shrunk toward the
estimate pooled over all runs, more so where few candidates remain. Before, the strata were set by the share of the other runs in
which the precursor is identified.

Setup: `42142e22` as released and with the earlier strata, `quant finalize` only, on the same searches
and extracts, without the protein filter; seeds 42, 1 and 7; `proteobench` 0.18.6. Cells are the range over seeds.

| view | QExactive, per-run strata (default) | QExactive, earlier strata | Astral, per-run strata (default) | Astral, earlier strata |
|---|---|---|---|---|
| precursors in all 6 runs | 37,596–37,658 | 39,980–40,248 | 20,149–20,346 | 23,613–23,749 |
| precursors in ≥ 3 runs | 65,149–65,197 | 63,562–63,848 | 37,535–37,925 | 36,111–36,875 |
| median \|ε\|, ≥ 3 runs | 0.161 | 0.159 | 0.171–0.172 | 0.168–0.170 |

- The strata account for about two thirds of the drop on QExactive and four fifths on Astral. The rest
  is not assigned to a change.
- The number of quantified precursor-run values differs by less than 1%. The per-run strata spread them
  over more precursors. Of those no longer in all six runs, 86% (QExactive) and 77% (Astral) are still in
  five (seed 42).
- The per-run strata stay the default: they give more precursors in ≥ 3 runs. On the blank run of PXD016921 the earlier strata accept
  39–40 transfers at `quant_q ≤ 0.01`, the per-run strata 5–13 (seeds 42, 1 and 7, build `501796cc`,
  2026-12-03). That test used searches with q-values pooled over the runs, where the blank has 86
  identified precursors. With the per-run q-values of the current workflow the blank is not aligned and
  neither rule transfers into it ([blank run](lfq.md#absence-false-transfers-and-the-blank-run)), so
  the benefit there is not shown at current defaults.

### Against the ProteoBench leaderboard

Setup: public results of both modules (last updated 2026-07-16, read 2026-10-21, scored by
`proteobench` 0.17.0; andes by 0.18.6). Per tool the submission with the most precursors and, when
different, the one with the lowest median |ε|, at ≥ 3 runs. "Transfer control" is what limits the
error of match-between-runs values, from the submission's parameters, comment and output; "not
checked" means the parameter file could not be retrieved. Each submission is one run (n = 1), and
so is each andes row (one Percolator seed).

QExactive:

<!-- BEGIN generated: proteobench-qexactive (docs/benchmarks/render.py) -->
| tool (submission) | MBR | precursors | median \|ε\| | E. coli \|ε\| | CV | transfer control |
|---|---|---:|---:|---:|---:|---|
| andes, default | yes | 64,956 | 0.160 | 0.260 | 0.112 | transfer q ≤ 0.01 |
| andes, transfer q ≤ 0.05 | yes | 73,424 | 0.173 | 0.398 | 0.127 | transfer q ≤ 0.05 |
| andes, raw quantity | yes | 64,956 | 0.223 | 0.302 | 0.242 | as default |
| andes, identified rows only | no | 53,203 | 0.152 | 0.219 | 0.102 | none |
| FragPipe 23.0, most precursors | yes | 63,701 | 0.200 | 0.306 | 0.156 | IonQuant MBR ion FDR 0.01 |
| FragPipe 23.0, lowest \|ε\| | yes | 54,374 | 0.190 | 0.257 | 0.154 | as above |
| MaxQuant 1.5.3.30, most precursors | yes | 44,299 | 0.210 | 0.386 | 0.219 | not checked |
| MaxQuant 2.4.13.0, lowest \|ε\| | no | 29,737 | 0.192 | 0.263 | 0.199 | none |
| i2MassChroQ 1.0.16, most precursors | yes | 74,697 | 0.222 | 0.460 | 0.132 | no transfer setting |
| i2MassChroQ 1.2.0, lowest \|ε\| | no | 49,433 | 0.198 | 0.263 | 0.120 | none |
| AlphaPept 0.5.0, most precursors | yes | 37,760 | 0.219 | 0.281 | 0.165 | not checked |
| AlphaPept 0.5.3, lowest \|ε\| | no | 36,176 | 0.214 | 0.255 | 0.165 | none |
| Sage 0.15.0-beta.2 | yes | 81,933 | 0.388 | 0.877 | 0.393 | peptide q on IDs only; peak q not applied |
| MSAngel 2.2.10 | yes | 60,206 | 0.216 | 0.514 | 0.227 | not checked |
| ProlineStudio 2.3.0-SNAPSHOT | yes | 55,639 | 0.210 | 0.508 | 0.226 | not checked |
| WOMBAT 0.9.11, most precursors | yes | 55,943 | 0.211 | 0.692 | 0.235 | not checked |
| WOMBAT 0.9.11, lowest \|ε\| | yes | 41,016 | 0.195 | 0.394 | 0.213 | not checked |
| PEAKS 13 | no | 72,741 | 0.289 | 0.741 | 0.216 | none |
| quantms v1.3.1dev (OpenMS ProteomicsLFQ) | no | 33,040 | 0.209 | 0.387 | 0.224 | none |
| quantms, our run 2026-10-17, default | no | 34,677 | 0.210 | 0.401 | 0.225 | none |
| quantms, our run, feature-linking MBR | yes | 39,257 | 0.221 | 0.563 | 0.234 | feature quality score |
<!-- END generated: proteobench-qexactive -->

Astral:

<!-- BEGIN generated: proteobench-astral (docs/benchmarks/render.py) -->
| tool (submission) | MBR | precursors | median \|ε\| | E. coli \|ε\| | CV | transfer control |
|---|---|---:|---:|---:|---:|---|
| andes, default | yes | 37,382 | 0.171 | 0.240 | 0.093 | transfer q ≤ 0.01 |
| andes, transfer q ≤ 0.05 | yes | 45,370 | 0.192 | 0.321 | 0.115 | transfer q ≤ 0.05 |
| andes, raw quantity | yes | 37,382 | 0.188 | 0.234 | 0.094 | as default |
| andes, identified rows only | no | 32,613 | 0.168 | 0.225 | 0.085 | none |
| FragPipe 23.0, most precursors | yes | 39,057 | 0.212 | 0.250 | 0.127 | not checked |
| FragPipe 22.1-build02, lowest \|ε\| | yes | 29,105 | 0.181 | 0.405 | 0.078 | not checked |
| MaxQuant 2.6.7.0 | yes | 20,283 | 0.160 | 0.158 | 0.092 | within a condition only; not checked |
| i2MassChroQ 1.2.6, most precursors | yes | 36,469 | 0.197 | 0.417 | 0.095 | not checked |
| i2MassChroQ 1.2.9, lowest \|ε\| | no | 24,803 | 0.178 | 0.245 | 0.077 | none |
| Sage 0.14.6 | yes | 30,319 | 0.167 | 0.338 | 0.070 | peptide q on IDs only; peak q not applied |
| DIA-NN 2.6.0, most precursors | yes | 93,237 | 0.277 | 0.691 | 0.159 | run and global precursor q ≤ 0.01 |
| DIA-NN 2.6.0, lowest \|ε\| | yes | 16,363 | 0.123 | 0.168 | 0.079 | as above plus MS1-level q ≤ 0.01 |
<!-- END generated: proteobench-astral -->

On the precursors andes (`09e1c00d`, not repeated) shares with a submission (default, transfer q 0.01; median |ε| / E. coli |ε|
/ CV; QExactive only, Astral per-submission tables could not be retrieved):

| submission | shared | submission | andes raw | andes normalised | only in the submission |
|---|---:|---|---|---|---|
| FragPipe 23.0, most precursors | 51,722 | 0.189 / 0.274 / 0.155 | 0.207 / 0.276 / 0.241 | 0.147 / 0.225 / 0.108 | 11,979 at 0.272 / 0.708 |
| FragPipe 23.0, lowest \|ε\| | 48,938 | 0.187 / 0.243 / 0.155 | 0.203 / 0.268 / 0.241 | 0.144 / 0.207 / 0.108 | 5,436 at 0.220 / 0.510 |
| i2MassChroQ 1.0.16, most precursors | 50,910 | 0.207 / 0.348 / 0.125 | 0.209 / 0.291 / 0.243 | 0.152 / 0.241 / 0.112 | 23,787 at 0.269 / 0.948 |
| i2MassChroQ 1.2.4, 57,787 precursors | 49,853 | 0.202 / 0.348 / 0.123 | 0.209 / 0.291 / 0.242 | 0.151 / 0.242 / 0.112 | 7,934 at 0.279 / 0.835 |
| Sage 0.15.0-beta.2, our reproduction | 54,633 | 0.309 / 0.613 / 0.319 | 0.215 / 0.291 / 0.245 | 0.156 / 0.246 / 0.114 | 25,724 at 0.683 / 1.364 |

- QExactive: at least six submissions report more precursors than andes (Sage and the largest
  i2MassChroQ and PEAKS submissions among them), at a median |ε| of 0.214–0.388. FragPipe 23.0
  reaches 0.190 at 54,374 precursors; i2MassChroQ 1.2.0 has a CV of 0.120 without match between runs.
- Astral: MaxQuant 2.6.7.0 and Sage 0.14.6 report fewer precursors than andes at lower median
  |ε| (0.160, 0.167); i2MassChroQ 1.2.6 about as many; FragPipe 23.0 more (39,057, 0.212); DIA-NN
  2.6.0 reports 93,237 at 0.277, and its 16,363-precursor submission has the lowest median |ε|
  (0.123). andes's CV (0.112) is above most submissions. Normalisation changes little here.
- Sage's per-submission table was not retrievable; the reproduction (2026-10-21, same version, same
  six mzML files, submission parameters, per-charge output) gives 80,357 precursors, |ε| 0.388,
  E. coli 0.878, CV 0.394 (submission: 81,933, 0.388, 0.877, 0.393). Most Sage precursors that
  andes lacks are charge states Sage never identified or that fail its own peak q-value of 0.01,
  which it reports but does not apply.

## UPS1 per level

From [Label-free quantification, UPS1 detection at the lowest three levels](lfq.md#ups1-detection-at-the-lowest-three-levels).

Per level, MBR on (rows; within 2x; share within 2x; median |log2 error|):

| set | level (amol) | andes | MaxQuant | FragPipe |
|---|---:|---|---|---|
| PXD009740 | 170 | 295; 66; 33.6%; 1.29 | 323; 38; 14.2%; 1.97 | 189; 74; 52.9%; 0.96 |
| | 382 | 467; 153; 59.3%; 0.85 | 532; 127; 35.2%; 1.26 | 345; 133; 67.0%; 0.63 |
| | 859 | 838; 283; 70.3%; 0.72 | 787; 252; 51.6%; 0.99 | 633; 251; 78.8%; 0.58 |
| PXD009815 | 10 | 174; 0; 0.0%; 7.23 | 195; 0; 0.0%; 7.16 | 131; 1; 0.8%; 6.53 |
| | 50 | 194; 3; 2.1%; 4.71 | 189; 4; 2.1%; 4.39 | 140; 19; 17.1%; 3.97 |
| | 100 | 197; 21; 19.8%; 3.03 | 219; 19; 15.5%; 2.94 | 172; 30; 25.6%; 2.26 |

## Masked wrong-peak rate (andes only)

From [Label-free quantification, truth designs](lfq.md#truth-designs).

At `quant_q ≤ 0.01`, pooled over runs; 5% of identified precursor-run pairs are masked from the
library, re-quantified as transfers, and counted when the apex lies further from the identified apex
than the fit's peak width. No other tool exposes this quantity.

| set | seeds 42 / 1 / 7 | MS1-only transfers, seed 42 |
|---|---|---:|
| PXD009740 | 0.50 / 0.50 / 0.49% | 0.82% |
| PXD009815 | 0.55 / 0.55 / 0.60% | 0.92% |
| PXD001819 | 0.46 / 0.41 / 0.43% | 1.01% |
| QE | 0.77 / 0.80 / 0.78% | 1.30% |
| Astral | 0.66 / 0.66 / 0.62% | 0.66% |
| PXD014415 | 0.49 / 0.50 / 0.48% | 1.09% |

- Transfers with MS2 evidence read 0.18–0.65% (seed 42). The blank-run set has 126–130 masked pairs
  and none was wrong. Among runs with at least 200 masked pairs, 0 to 5 per set (of 6 to 40) are
  above 1%.
