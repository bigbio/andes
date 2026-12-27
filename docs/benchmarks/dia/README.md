# DIA (`--dia`) on the ProteoBench Astral entrapment set

Spectrum-centric direct search of each DIA scan across its isolation window ("Phase A" below), with
co-elution, MS1 and neighbouring-cycle features rescored by Percolator (DOCS.md, "DIA"). The rows of
the results table are the steps that were kept, in order; the sections after it record every variant
that was tested and dropped, with its numbers. This is the
dataset and the evaluation OpenDIA uses, so the numbers below compare directly with OpenDIA's and DIA-NN's.

## Data

- ProteoBench `LFQ_Astral_DIA_15min_50ng_Human` runs 01 and 02 (Orbitrap Astral, 300 isolation windows of 2 Th
  over 380–980 m/z, 1.65 s cycle, 292,883 / 292,914 MS2 scans, 2,928 MS1 scans), mzML from OpenMS FileConverter.
- Database: the PAIRLIB FASTA (`pairlib.fasta`, 100,634 one-peptide entries: human targets and their
  `_p_target` entrapment pairs). Its library holds 302,480 target precursors, half of them entrapment (r = 1).
- andes: `--dia --enzyme nocleavage --model hcd_astral_tryp --charge 1..5 --min-length 7 --max-length 35
  --predict rt,ms2`, Carbamidomethyl C fixed, Oxidation M variable (max 1), andes `XXX_` decoys
  ([`run.sh`](run.sh)). `nocleavage` searches each FASTA entry as one peptide, which is
  the library's search space. Percolator 3.7.1 `--seed 42 -Y`, 14 threads.
- DIA-NN 2.2 with its own decoys on the PAIRLIB targets (`diann-pairlib-20261113`, `diann-decoys-20261114/own`).

## Evaluation ([`eval_dia.py`](eval_dia.py))

The same quantities as OpenDIA's `diann-decoys-20261114/evaluate.py`. A precursor is (peptidoform, charge),
scored by its best PSM. The q-value is precursor-level target-decoy competition `(D + 1) / T`. Only precursors
of the PAIRLIB library are counted. Entrapment FDP_c = E (1 + 1/r) / N. N@FDP_c 1 % is the number of IDs at a
true (entrapment) FDP of 1 %, a ranking measure that does not depend on how q-values are calibrated.

## Results (2026-11-15 to 2026-11-16)

| tool | q ≤ 0.01 N, raw01 / raw02 | FDP_c at q ≤ 0.01 | FDP_c at q ≤ 0.05 | N@FDP_c 1 % | N@FDP_c 2 % |
|---|---|---|---|---|---|
| andes `--dia` | 1404 / 1499 | 0.004 / 0.005 | 0.042 / 0.046 | 1559 / 1651 | 1707 / 1691 |
| andes `--dia`, mean of 5 Percolator seeds | 1394 / 1565 | 0.007 / 0.009 | | 1496 / 1594 (1421–1575 / 1524–1651) | 1685 / 1727 |
| andes `--dia`, `--trainFDR 0.05` (default with `--dia --rescore`), mean of 5 seeds | 1493 / 1602 | 0.005 / 0.011 | 0.049 / 0.044 | 1635 / 1611 (1568–1672 / 1557–1647) | 1793 / 1744 |
| andes `--dia` + summed-apex columns, `--trainFDR 0.05`, mean of 5 seeds | 1433 / 1589 | 0.004 / 0.007 | | 1634 / 1687 (1619–1646 / 1620–1725) | 1798 / 1819 |
| andes `--dia --rescore` + two-pass RT refinement, 20 ppm fragments, mean of 5 seeds | 1432 / 1612 | 0.004 / 0.005 | 0.044 / 0.038 | 1666 / 1747 (1627–1688 / 1648–1792) | 1872 / 1884 |
| andes `--dia --rescore` (+ 7 ppm fragments), mean of 5 seeds | 1589 / 1755 | 0.004 / 0.009 | 0.043 / 0.050 | 1801 / 1819 (1733–1828 / 1748–1882) | 1964 / 1962 |
| andes `--dia --rescore`, current (main's UNIMOD masses), mean of 5 seeds | 1606 / 1747 | 0.003 / 0.007 | 0.044 / 0.045 | 1800 / 1821 (1740–1838 / 1791–1853) | 1909 / 1953 |
| andes `--dia --rescore`, + 50-row pool re-ranked by RawScore + andes-ms2 angle, mean of 5 seeds | 1510 / 1791 | 0.003 / 0.006 | 0.047 / 0.046 | 1825 / 1907 (1753–1870 / 1888–1938) | 2029 / 2051 |
| andes `--dia --rescore`, + summed-spectrum and interference-aware columns, mean of 5 seeds | 1939 / 2000 | 0.011 / 0.008 | 0.048 / 0.049 | **1928 / 2050** (1898–1953 / 2018–2088) | 2096 / 2238 |
| andes `--dia`, no MS1 gate | 1425 / 1465 | 0.008 / 0.004 | 0.032 / 0.040 | 1489 / 1569 | 1662 / 1731 |
| DIA-NN 2.2, own decoys | 2361 / 2322 | 0.014 / 0.010 | 0.060 / 0.060 | 2067 / 2301 | 2522 / 2543 |
| OpenDIA arm E (from its RESULT.md) | 1667 / 1457 | 0.010 / 0.007 | | 1694 / 1628 | 1908 / 1903 |

- **Error control**: at 20 ppm andes's q ≤ 0.01 measured 0.4–0.5 % entrapment-estimated FDP (0.7–0.9 % averaged over
  seeds) and q ≤ 0.05 4.2–4.6 %. At 7 ppm with the old mod masses, q ≤ 0.01 averaged 0.4 % on raw01
  and 0.9 % on raw02 (0.6–1.3 %, above 1 % for seed 42). The current build measures 0.3 % / 0.7 %
  (0.1–0.5 % / 0.6–1.0 % per seed) and q ≤ 0.05 4.4 / 4.5 %.
- **Percolator seed noise.** The andes PIN is deterministic (byte-identical across runs), but the
  Percolator seed alone moves N@FDP_c 1 % over a range of about 150 (seeds 42, 1, 2, 3, 7). Seed 42,
  used for the first row and the single-seed comparisons below, is at the top of that range on both
  raws. Compare features on the mean over seeds, paired by seed and by thread count: the same seed
  with `--num-threads` 7 or 10 gave 1483 or 1559 on one raw01 PIN. Averaging the PSM scores of the
  five seeds before precursor competition gives 1482 / 1682, no steadier than one seed.
- **Ranking**: at a matched entrapment-estimated FDP of 1 %, andes reaches 75 % (raw01) and 72 % (raw02) of DIA-NN
  with seed 42, 72 % / 69 % on the seed mean, and 87 % / 79 % with `--trainFDR 0.05`, the
  summed-apex columns, the two-pass RT refinement and 7 ppm fragments, and 88 % / 83 % with per-scan
  re-ranking, and 93 % / 89 % with the summed-spectrum and interference-aware columns; it is above
  OpenDIA arm E (114 % / 126 %).
- **Modification masses.** main now reads modification masses from UNIMOD (Oxidation 15.994915,
  Carbamidomethyl 57.021464, against 15.99491 / 57.02146 in the `mods.txt` the earlier rows used).
  The PIN then writes oxidation as `+15.99492`, which `eval_dia.py` now maps to UniMod:35 as well
  (before the fix, those precursors fell out as "not in library" and the current row read 1777 /
  1797). On the slice, the old build with the UNIMOD masses writes a PIN byte-identical to the
  current build, so the merge and cleanup do not change the search.
- **Fragment tolerance.** andes measures each run's fragment mass error from 100 confident PSMs of a
  3,000-spectrum sample. A DIA scan's best candidate rarely reaches 1 % q (21 of 3,000 on raw01), so
  the measurement never fired and the search kept the 20 ppm default. Mean of 5 seeds, N@FDP_c 1 %
  with `--fragment-tol-ppm` 5 / 7 / 10 / 15 / 20 (retrieval and features): 1567 / 1801 / 1720 / 1695 /
  1666 on raw01, 1685 / 1819 / 1833 / 1731 / 1747 on raw02. 7 ppm is higher than 20 ppm on raw01 for
  5 of 5 seeds and on raw02 for 4 of 5. Measuring on a 30,000-spectrum sample instead (offset −3.3 /
  −2.6 ppm, spread 1.3 ppm, 5 ppm features, 20 ppm retrieval) gave 1747 / 1681, below a flat 7 ppm.
  `--dia` on Orbitrap Astral MS2 now uses 7 ppm unless `--fragment-tol-*` is set (other analyzers keep
  20 ppm: only Astral was measured). Matching the
  co-elution and summed-apex columns at 7 or 12 ppm too (they use 20 and 10 ppm) gave 1817 / 1755 and
  1821 / 1785 with q ≤ 0.01 at 1.0–1.1 % entrapment-estimated FDP on raw02; not kept. At 7 ppm, `--trainFDR` 0.02 /
  0.05 / 0.10 give 1726 / 1801 / 1822 on raw01 and 1703 / 1819 / 1824 on raw02 (0.05 kept: 0.10 is
  inside seed noise), and andes-ms2 at NCE 16 gives 1767 / 1811 (not kept). `--charge 2..4` (DIA-NN's
  IDs are 75 % 2+ and 22 % 3+) gives 1751 / 1826, `--top-n 5` 1722 / 1689 and `--top-n 15` 1711 / 1683
  (q ≤ 0.01 at 1.4 % entrapment-estimated FDP on raw02); none kept, the default 10 rows per scan is best.
- **Percolator training FDR.** A DIA PIN has about ten candidate rows per scan and only ~6.7k PSMs at
  1 %, so Percolator's default `--trainFDR 0.01` trains on few positives. Mean N@FDP_c 1 % over seeds
  1, 2, 3 (10 threads, paired): `--trainFDR` 0.01 / 0.02 / 0.05 / 0.10 give 1449 / 1552 / 1615 / 1633
  on raw01 and 1568 / 1579 / 1609 / 1596 on raw02. Over all 5 seeds 0.05 is higher than the baseline on
  raw01 for 5 of 5 seeds and on raw02 for 3 of 5. Error control is unchanged (q ≤ 0.01 at 0.3–1.3 %
  entrapment-estimated FDP). `--dia --rescore` now passes `--trainFDR 0.05`.
  `--train-best-positive` is worse (3 seeds: 1403 / 1512).
- **MS1 gate** (a candidate is scored only when its monoisotopic m/z has a survey peak within 5 ppm in the
  nearest survey scan or one either side): +70 / +82 at N@FDP_c 1 % and 25–42 % less search time. On the
  slice it keeps the MS1 peak of 93 % of DIA-NN's precursors and of 13 % of random library candidates.
- **Per-scan re-ranking.** Of DIA-NN's precursors that andes finds inside DIA-NN's peak but never
  ranks first in a scan (192 / 172), the winner is a decoy 45 % of the time, and the true peptide's
  andes-ms2 angle beats the winner's in about 80 % of cases (median 0.49 vs 0.17). With
  `--predict ms2`, `--dia` now keeps 50 rows per scan and, after prediction, trims each scan to
  `--top-n` rows by z(RawScore) + z(`andesms2_spectral_angle`), z-scored over the PIN. Mean of 5
  seeds, N@FDP_c 1 %: 1825 / 1907 against 1800 / 1821, higher for 4 of 5 seeds on raw01 and 5 of 5
  on raw02, with q ≤ 0.01 at 0.0–0.5 % / 0.4–0.8 % entrapment-estimated FDP. Offline variants on the same PINs:
  retention pool `STRONG_SCORE_RETENTION_K` 100 (without re-ranking) 1793 / 1836; keep 100, top 10
  by RawScore 1801 / 1861; keep 100, RawScore + angle 1832 / 1867; keep 50, RawScore + angle
  1833 / 1884. Cost: search plus prediction 1.0 → 2.0 min, peak memory 13 → 15 GB per run
  (keeping 100 rows took 49 GB).
- **Pool scores and a pool of 100 rows** (2026-11-18, kept; measured on the full ProteoBench entrapment
  FASTA, not PAIRLIB, in [`pb_full/`](pb_full/README.md)). The pool is now 100 rows per scan, and
  every row carries five fragment-evidence scores (`dia_llr`, `dia_apex_llr`, `dia_llr_greedy`,
  `dia_llr_soft`, `dia_angle_soft`) as Percolator features. N@FDP_c 1 % over 5 seeds: 65055 / 66366 /
  65237 on raw01 / raw02 / raw03 against 57413 / 58167 / 57426 for main, higher on 5 of 5 seeds on each
  raw; peak memory 20.1 → 29.6 GB, search 19.7 → 23.8 min on raw01.

- **Soft MS1 gate** (not kept). Letting a gate-failing candidate through when it has at least *v*
  fragment-index votes (the gate-failing misses match a median of 7 ions at DIA-NN's peak, and for
  about 75 % of them DIA-NN has no MS1 apex either). Slice, with re-ranking, DIA-NN precursors in the
  PIN 425 → 425 / 426 / 428 / 416 at *v* = 12 / 10 / 8 / 6 (at 6: 9 gained, 18 pushed out of the
  50-row pool), N@FDP_c 1 % mean of 3 seeds 277 → 282 / 295 / 262 / 282, inside slice noise. At
  *v* ≥ 8 the PIN gains at most 4 DIA-NN precursors, so the gate is not what keeps them out: the
  gate-failing ones lose the fragment vote too. The
  existing `dia_ms1_found` column already marks rows without a survey peak.
- **Summed-spectrum and interference-aware columns.** The missed low-intensity precursors elute over
  as many scans as found ones (median 8) but match fewer fragments at the apex (5 vs 7) and co-elute
  worse (0.53 vs 0.68), which looks like interference more than missing signal. With `--predict ms2`,
  `--dia` adds five columns computed from the predicted fragment intensities over ±5 cycles of the
  same window: the spectral angle and explained predicted intensity of the apex±1 summed spectrum
  (`dia_sum3_*`), the mean correlation of the top 8 predicted fragments with their median elution
  profile, the share that correlates at ≥ 0.6, and the spectral angle of each fragment's
  baseline-corrected projection on that profile (`dia_pf_corr`, `dia_pf_clean`, `dia_proj_angle`),
  which discounts a fragment whose trace is flat background or does not follow the peak. Mean of 5
  seeds, N@FDP_c 1 %: 1928 / 2050 against 1825 / 1907, higher on every seed (+43 to +183 / +121 to
  +189). q ≤ 0.01 measures 0.9–1.2 % / 0.7–1.0 % entrapment-estimated FDP (seed 42 on raw01 at 1.2 %). The first
  version, which centred the sum on the row's scan and took the upper middle value as the median of
  an even number of fragments, gave 1948 / 2084. Separately (first version):
  the summed-spectrum pair alone 1872 / 2062, the profile trio alone 1942 / 2040. Per raw file at
  14 threads, the prediction stage goes from 22 to 27–30 s; search, prediction, PIN and DIA columns
  together stay at about 2 min of a 6.7–8.0 min wall time; peak memory 16 GB.
- **Cost per run** (as of the 2026-11-16 build, one raw file, 14 threads): andes search 6–7 min wall
  plus 12–15 min of Percolator; DIA-NN 8.8–21 min
  (`diann-decoys-20261114/RESULT.md`).

## Where the gap is

Measured before the MS1 gate. On a 3-minute slice (RT 10–13 min, [`slice.py`](slice.py), [`gap.py`](gap.py)), DIA-NN reports 604 library
precursors at q ≤ 0.01. In andes's PIN:

- **166 (27 %) are never retrieved.** They have no row in any scan. Most are 2+ near the low end of the
  m/z range (median 491 m/z). Raising the fragment-index cap from 100 to 300 and 1,000 candidates per scan
  did not retrieve them (in-PIN 438 → 422 → 417; N@FDP_c 1 % 275 → 238 → 294), so the cap is not the
  limit. The likely cause is spectrum-level matching: in a scan of a 2 Th window holding ~2,700 candidate
  forms, a weak precursor's few fragments do not lift it into the scan's top 10 rows.
- **About 140 more are retrieved but never ranked first in any scan**; Percolator rescues some of them.
- At the scan nearest DIA-NN's apex, the missed precursors still match a median of 5 b/y ions (13 of 166
  match fewer than 3), so they reach the fragment vote and lose the per-scan ranking to other forms of the
  window. The MS1 gate removes most of those competitors: on the slice, DIA-NN precursors in the PIN go
  from 438 to 473 and ranked first somewhere from 295 to 341.

Hypotheses tested on the slice that did not help: `--charge 2..3` or `2..4` instead of `1..5` (within
slice noise). The ranking score matters: `--score auto` picks the strong (fused) score for high-resolution
data, and on the slice it beats `--score rank` by a wide margin (N@FDP_c 1 % 285 vs 206; DIA-NN precursors
in the PIN 473 vs 309), so `--dia` keeps the auto choice.

Tested and rejected on the full raws or the slice:

- **MS1 gate width** (N@FDP_c 1 %, raw01 / raw02): 5 ppm ±1 survey scan (kept) 1559 / 1651; nearest
  survey scan only, 5 ppm, 1490 on raw01; 3 ppm ±1 scan 1618 / 1520, with q ≤ 0.01 at 1.0 / 1.35 % entrapment-estimated
  FDP. The raw01 gain of 3 ppm does not hold on raw02 and its q-values are no longer calibrated.
- **Precursor-level rescoring** (slice): one row per (peptidoform, charge) with its best PSM's features plus
  its number of rows, scans where it ranks first, second-best and top-3 RawScore, and scan span, rescored
  by Percolator: N@FDP_c 1 % 285 → 192. Those aggregates barely separate targets from decoys, because a
  decoy has its target's m/z and passes the MS1 gate in the same scans. Counting spectrum matches is not
  peak-group evidence.

Slice probes (N@FDP_c 1 %): baseline 264; predicted MS2 features (`--predict rt,ms2`) 275; `--top-n 20` 232;
the neighbouring-cycle support columns had no measurable effect.

Both losses come from searching one scan at a time. The natural remedy is a peptide-centric pass that
extracts each library precursor's fragment chromatograms across its elution window and scores the peak
group (DIA-NN, AlphaDIA), instead of asking each spectrum which peptide it holds. That was tried next
and did not close them on this data (below).

## Peptide-centric pass (Phase B, negative result, not in andes)

A DIA-NN / OpenSWATH-style pass was built and measured, then removed; the code is on the
`archive/dia-pc` branch. It wrote a precursor-level PIN from:

- library: every target and decoy peptidoform of the database, at every charge whose m/z is in an
  isolation window (647,382 precursors);
- RT from andes-rt, calibrated on the Phase A identifications; mass calibration of fragments and MS1
  from the apexes of Phase A-identified precursors (−3.3 ppm fragments, +1.4 ppm MS1 on raw01);
- an assay of the 12 most intense andes-ms2 b/y ions; their traces over the precursor's window within
  the RT window; up to 8 local maxima scored, the 3 best by co-elution × spectral agreement kept as rows
  sharing a `ScanNr` so target-decoy competition keeps one per precursor;
- 23 peak-group scores: fragment co-elution (leave-one-out correlation), apex and integrated spectral
  angle against the prediction, matched fragments and their mass error, MS1 co-elution, error and isotope
  fit, RT error, intensities, and sparse-peak scores (fragments peaking at the apex, the top-3 predicted
  present, matched fragments above the window's background, lag of best alignment).

On the slice it does **not** beat the spectrum-centric search (N@FDP_c 1 %, Phase A 285):

| variant | Percolator | best offline rescorer |
|---|---|---|
| first version | 258 | 270 (with Phase A evidence joined) |
| + mass calibration, peak groups chosen by quality | 256 | 284 (gradient boosting) |
| ±3-scan leave-one-out correlation | 241 | 264 (hand-built score) |
| + sparse-peak scores | 244 | 250 (semi-supervised LDA) |
| narrower RT window (2.5 widths) | 131 | 226 |

Combining Phase A and Phase B per precursor (best z-scored score) gives 241. Phase B's IDs are mostly a
subset of Phase A's (372 and 210, 186 shared; Phase A ∪ B holds 272 of DIA-NN's 517 slice precursors,
Phase A alone 256).

Why, from the measurements:

- **Extraction is not the problem.** All 517 DIA-NN precursors of the slice are extracted. At DIA-NN's
  RT their 6 most intense library fragments match 4.7–5.8 peaks against 0.8–1.5 at a random RT, and
  83 target precursors (0 decoys) have peak groups correlating above 0.8.
- **Peaks are too short for chromatographic scores.** DIA-NN's peaks have a 3.3 s FWHM on a 1.65 s
  cycle, so a weak precursor's fragments appear in one to three scans, often not the same ones. The
  median fragment correlation of DIA-NN's true precursors is 0.45, 0.31 in the lowest-intensity
  quartile. That is the scan-level evidence Phase A already scores.
- **The predicted assay is weaker than an empirical one.** 2.46 of andes-ms2's top three fragments are
  present at the best apex, against 2.84 of the DIA-NN library's top three at DIA-NN's apex.
- **The RT prior is broad, for both tools.** The calibrated andes-rt error against DIA-NN's apexes is
  0.42 min robust σ (about 15 cycles), and DIA-NN's own library RT against its apexes is 0.38 min, so
  the generic predictors are about equally broad. `pc_rt_err` has no power here (AUC 0.46) and a
  narrower window loses true peaks. A run-specific refinement narrows it (see "Run-specific RT").

What would close the gap, from the same measurements: an empirical or fine-tuned fragment and RT
library (AlphaDIA-style transfer learning on the run's own identifications), a DIA-NN-style nonlinear
classifier trained per run, and interference handling between co-eluting precursors. Each is a larger
project than this pass. The archived code, with its tests, is the starting point.

## Rescoring and RT tested on the full raws (Phase A PIN)

N@FDP_c 1 %, raw01 / raw02, against Percolator 1559 / 1651 (seed 42; the first three items were run on
that seed only, and differences below about 100 are inside seed noise, see Results):

- **A nonlinear per-run classifier** (semi-supervised gradient boosting on the same 95 features, 3-fold
  cross-validated by precursor, Percolator `-Y` competition): 1553 / 1583 after one round, 1578 / 1561
  after two, 1520 / 1507 after three. It does not beat the linear SVM, so the gap is in the evidence,
  not in the classifier.
- **Run-specific RT.** A residual model of observed minus andes-rt RT, fitted on the run's q ≤ 1 %
  identifications (residue composition, length, oxidation, predicted RT; cross-validated by peptide),
  narrows the RT error from 0.43 to 0.18 min robust σ (95th percentile 1.06 to 0.54 min). As an
  extra PIN column it gives 1510 / 1648: Percolator weights it, but it barely separates DIA-NN's
  precursors that andes misses from decoys of the same score (AUC 0.46, against 0.49 for the
  unrefined RT error). Those precursors are already at the right RT; their spectra are what is weak.
  Re-run under `--trainFDR 0.05` on the summed-apex PINs (5 seeds, paired): N@FDP_c
  1 % 1700 / 1722 against 1634 / 1687 (raw01 higher on 5 of 5 seeds, raw02 on 4 of 5), N@FDP_c 2 %
  1899 / 1853 against 1798 / 1819, q ≤ 0.01 at 0.25 / 0.42 % entrapment-estimated FDP. It helps once Percolator
  trains on enough positives; the seed-42, `--trainFDR 0.01` rejection above was noise. This offline
  model (gradient boosting, anchors from a previous Percolator run) is not yet in andes. Variants
  that andes could compute in one pass, same 5 seeds (N@FDP_c 1 %, raw01 / raw02, against 1634 / 1687):
  ridge on Percolator anchors 1634 / 1753, ridge on anchors from target-decoy competition on
  `RawScore` at q ≤ 1 % 1603 / 1745, boosting on those anchors 1635 / 1722, at q ≤ 5 % 1648 / 1717.
  raw02 gains 30–66 with every variant; raw01 gains only with boosting on Percolator anchors, though
  its RT error is no smaller than ridge's (median 0.24 min for both, against 0.30 unrefined).
  **Shipped as a second Percolator pass** (`dia::refine_rt`, andes's own gradient boosting, depth 3,
  200 rounds, out of fold by peptidoform, anchors = first-pass targets at q ≤ 1 %, column
  `dia_rt_refined_err`): run end to end with `andes --dia --rescore`, then Percolator
  re-scored on its PIN for 5 seeds: 1666 / 1747 against 1634 / 1687 (raw01 higher on 5 of 5 seeds,
  raw02 on 4 of 5), N@FDP_c 2 % 1872 / 1884, q ≤ 0.01 at 0.44 / 0.47 % entrapment-estimated FDP. It adds one
  Percolator run (3–6 min) and ~8 s of fitting per raw. A boosting refit with a ridge on
  hinge-basis RT (spline) gave 1649 / 1745, a little below.
- **Shared-scan interference** is not where the errors are. Of the targets at precursor q ≤ 5 % on
  raw01, 1,884 rank first in their scan (2.0 % entrapment) and 36 rank second (8 %), so a filter on
  rank would remove at most three false IDs.
- **Summed apex.** Three columns per row: of the peptide's b/y ions, how many occur in at least two
  of its scan and the previous and next cycle of the same window, that count as a fraction, and how
  many the neighbours add. On the 3-min slice this lifted N@FDP_c 1 % from 285 to 340 (Python, 10 ppm)
  and 309 / 362 / 268 (in `dia.rs` at 20 / 10 / 5 ppm). On the full raws at 20 ppm, seed 42: 1539 / 1564
  against 1559 / 1651. At 10 ppm, mean over 5 seeds paired with the baseline: N@FDP_c 1 % 1452 / 1681
  against 1496 / 1594 (raw01 lower on 5 of 5 seeds, raw02 higher on 5 of 5), N@FDP_c 2 % 1703 / 1788
  against 1685 / 1727. Mixed under `--trainFDR 0.01`. Under `--trainFDR 0.05` (5 seeds, paired):
  1634 / 1687 against 1635 / 1611 (raw01 neutral, raw02 +76, higher on 4 of 5 seeds), N@FDP_c 2 %
  1798 / 1819 against 1793 / 1744, with the raw01 seed spread narrowing from 104 to 27. Kept
  (`dia_sum_n2`, `dia_sum_frac2`, `dia_sum_gain`, 10 ppm). The slice is too small to rank features
  (±50 IDs between near-identical runs); judge on full raws and several Percolator seeds.
- **andes-ms2 collision energy** (run-specific fragment intensity by conditioning). The run's
  metadata gives NCE 25 (Exploris family). `andes --dia --rescore` output (seed 42) at NCE
  19 / 22 / 25 / 28 / 31: 1652 / 1803, 1633 / 1759, 1622 / 1792, 1543 / 1774, 1580 / 1711; the
  Astral instrument class gave 1628 / 1415. Over 5 seeds paired with NCE 25 (1666 / 1747):
  NCE 16 1694 / 1757 (raw01 higher on 5 of 5, raw02 on 2 of 5), NCE 19 1679 / 1760 (3 / 1 of 5),
  NCE 22 1665 / 1784 (3 / 3 of 5). Agreement with anchor spectra rises as NCE falls (median spectral
  angle 0.721 / 0.750 / 0.770 at NCE 28 / 25 / 22), but the ID gain is at most +28 and inside seed
  noise on raw02. Not shipped; a per-run NCE search on anchor agreement is not worth its cost.
- **Both raws in one run** (`--spectrum raw01 --spectrum raw02`, one pooled Percolator model,
  per-run q-values), 5 seeds, scored per raw: 1632 / 1745 against 1666 / 1747. Pooling does not help.

Where DIA-NN's raw01 IDs sit in andes: 2,195 of 2,361 (93 %) have a row in the PIN, and for 84 % the
best row is inside DIA-NN's chromatographic peak. andes reaches q ≤ 1 % for 25 % of DIA-NN's
lowest-intensity quartile and 80 % of its highest. Against decoys of the same score, the missed ones
differ most in `matchedIonRatio` (AUC 0.75) and the andes-ms2 agreement (0.71), features the PIN
already has. Counting repeats over adjacent scans adds a little on raw02 (above); what is left is
deconvolving the apex scans or an empirical fragment library from the run.

## diaPASEF (timsTOF `.d`)

Summary: the search options below (`--dia-mobility-slices 16`, `--dia-ms1-tol-ppm 8`,
`--peak-filter 100:20` for the filtered vote, MS1 recentring) find about 3,100 / 2,800 precursors
at q ≤ 1%, against about 1,100 for the diaPASEF reader alone and about
4,900 for DIA-NN. With reversed decoys, the measured FDP_c at q ≤ 1% is 4-5%. Near-variant decoys
bring it to about 2%. The FDR of diaPASEF results is not calibrated yet, so andes writes a warning
for `.d` input.

Re-baseline (2026-11-30, origin/main 4a786925, `--decoy-strategy mutate`, 16 slices,
`--peak-filter 100:20`, `--dia-ms1-tol-ppm 8`, Percolator 3.7.1 seeds 42 / 1 / 2, mean [range]):
O4 4,840 [4,783-4,918] and B18 3,664 [3,625-3,695] precursors at q ≤ 1 %, FDP_c 1.59 % and
1.60 %. The timsTOF mobility-calibration commits (b793eb78, 2e25bae8, c949d3c3) change nothing
beyond seed spread against their parent 16a10809 (O4 4,893 / 4,859, B18 3,490 / 3,490). The rows
below used FASTA near-variant decoys and earlier builds, so their counts are not comparable with
these.

Data: two ProteoBench low-input diaPASEF runs (O4, cond B, and B18, cond A), 15 windows (5 window
groups x 3 mobility ranges), searched against HYE plus reviewed Arabidopsis as entrapment
(r = 0.4804). FDP_c is the combined entrapment estimate at andes's q ≤ 0.01. Percolator 3.7.1,
`--trainFDR 0.05`, seed 42 unless the row says 3 seeds (42, 1, 2, mean). DIA-NN 2.2
library-free on the same FASTA: 4,940 / 4,931 precursors at about 1.8% / 1.7% FDP_c.

| Change | O4 precursors / FDP_c | B18 precursors / FDP_c |
|---|---:|---:|
| Baseline, whole window (1 slice), seed 42 | 1,122 / 6.3% | 1,132 / 6.5% |
| Baseline, whole window (1 slice), 3 seeds | 1,162 / 6.5% | 1,091 / 6.6% |
| Baseline, 8 overlapping mobility slices | 2,893 / 5.7% | 2,617 / 5.2% |
| timsTOF-trained model `cid_timstof_tryp` (1 slice) | 1,339 / 7.1% | 1,124 / 4.9% |
| timsTOF-trained model (8 slices) | 2,971 / 5.4% | 2,618 / 5.3% |
| 2D RT x mobility peak-group columns (13 `pg_*`, 1 slice), 3 seeds | 1,222 / 6.3% | 1,058 / 5.8% |
| Shared-fragment filter, F = 0.3 (1 slice), 3 seeds | 1,230 / 5.7% | 998 / 3.1% |
| Shared-fragment filter, F = 0.4 (1 slice), 3 seeds | 1,202 / 4.7% | 1,065 / 4.5% |
| Shared-fragment filter, F = 0.4 (8 slices), 3 seeds | 2,916 / 4.5% | 2,560 / 5.0% |
| Near-variant decoys (FASTA, `--decoy-strategy none`, 1 slice), 3 seeds | 866 / 2.0% | 843 / 2.9% |

Near-variant decoys: each target protein gets a decoy with one random interior substitution per
tryptic segment of length ≥ 7 (no K, R, P, C, M or I as the new residue, mass change > 1.1 Da).
With these decoys, nominal q ≤ 0.01 measures 1.7-4.2% FDP_c instead of 6.3-7.0%. At an entrapment-estimated FDP_c
of 1%, the yield rises from 35 to 81 precursors (O4) and from 62 to 122 (B18), mean of 3 seeds.
That count is small and noisy because one entrapment hit near the top of the list ends it.

### Fragment-index vote on filtered peaks, and mobility slices

A whole-window diaPASEF spectrum has a median of about 10,600 peaks (310 at 8 slices, 67 at 32).
At high resolution every peak votes in the fragment index, and `--peak-filter` applied only at
scoring. So a 1-slice search ran at about 11 spectra/s. The filtered vote uses `--peak-filter
100:20`'s windowed top-K peaks for the fragment-index vote only. Scoring and
the DIA columns keep every peak. All rows: near-variant decoys, `--dia-ms1-tol-ppm 15`,
`--fragment-tol-ppm 15 --peak-filter 100:20`, Percolator 3 seeds (mean).

| Slices | Wall time O4 / B18 | O4: q ≤ 1% / FDP_c | B18: q ≤ 1% / FDP_c | N at FDP_c 1% / 2%, O4 | N at FDP_c 1% / 2%, B18 |
|---:|---|---:|---:|---:|---:|
| 1, unfiltered vote | 22 / 17 min | 866 / 2.0% | 843 / 2.9% | 81 / – | 122 / – |
| 8, unfiltered vote | 74 / 39 min | 2,352 / 2.0% | 2,170 / 2.7% | 1,498 / – | 698 / – |
| 1 | 1.6 / 1.4 min | 1,520 / 2.6% | 1,216 / 1.4% | 846 / 1,377 | 1,006 / 1,396 |
| 2 | 2.7 / 2.8 min | 1,778 / 2.2% | 1,419 / 2.2% | 695 / 1,731 | 473 / 1,169 |
| 4 | 4.5 / 4.3 min | 1,934 / 1.5% | 1,737 / 2.5% | 1,128 / 2,122 | 267 / 1,175 |
| 8 | 7.2 / 6.6 min | 2,515 / 1.9% | 1,925 / 2.8% | 1,162 / 2,666 | 0 / 0 |
| 16 | 11.8 / 11.3 min | 2,594 / 1.9% | 2,174 / 2.3% | 1,266 / 2,745 | 271 / 1,989 |
| 32 | 19.7 / 18.0 min | 2,725 / 2.0% | 1,909 / 2.1% | 1,327 / 2,783 | 360 / 1,972 |
| 1, reversed decoys | 1.5 min | 1,641 / 5.5% | 1,338 / 5.8% | 37 / 37 | 3 / 116 |

- The filtered vote is 10-14x faster and finds more precursors at the same FDP_c. It does not
  fix calibration on its own: with reversed decoys it is still at 5.5-5.8%.
- Slices raise q ≤ 1% counts up to 16 slices (O4 1,520 → 2,594, B18 1,216 → 2,174), at about
  2% FDP_c. 32 slices add little and take 12x longer than 1 slice.
- On B18 one Arabidopsis peptide (`PVQADLIGSKVPSPFLHTVDHGR`) ranks first at 8 slices in every
  seed, so N at FDP_c 1% and 2% is 0 there. The N-at-FDP_c counts are unstable at this sample
  size, and the q ≤ 1% counts are the steadier measure.
- On the Astral set (reversed decoys, 3 seeds), the filtered vote costs precursors: N at FDP_c
  1% falls from 1,914 / 2,059 (no peak filter) and 1,859 / 1,965 (`--peak-filter` at scoring) to
  1,718 / 1,896. Astral spectra are sparse, so the vote filter is a diaPASEF option only.

### m/z calibration, and what still misses DIA-NN's precursors

diaPASEF `.d` runs have no `Precursors` table, so the reader cannot fit its MS1 m/z calibration
and uses the acquisition-range model. On DIA-NN's confident precursors, andes's MS1 peak is a
median 5.0 ppm off (4.1 ppm at m/z 400, 6.2 ppm at m/z 800), and the top fragment ions +3.8 ppm.
`--fragment-tol-ppm 15` also turns off andes's own fragment-error measurement. All rows: 16
slices, filtered vote, near-variant decoys, Percolator 3 seeds (mean).

| Change | O4: q ≤ 1% / FDP_c | B18: q ≤ 1% / FDP_c |
|---|---:|---:|
| `--fragment-tol-ppm 15`, MS1 gate 15 ppm | 2,594 / 1.9% | 2,174 / 2.3% |
| + `--top-n 20` | 2,484 / 2.2% | 2,203 / 2.3% |
| Fragment tolerance measured (offset +3.5 / +5.7 ppm, recentred) | 2,942 / 1.7% | 2,492 / 2.5% |
| + MS1 offset measured on 20k spectra (+5.4 / +8.3 ppm), gate 8 ppm | **3,105 / 1.7%** | **2,928 / 2.3%** |
| same, gate 5 ppm | 3,123 / 1.6% | 2,938 / 2.5% |
| + fragment-index top-K 300 (default 100) | 2,980 / 1.8% | 2,771 / 2.4% |
| + vote filter 100:40 (default 100:20) | 3,103 / 1.6% | 2,668 / 2.0% |
| Gate 8 ppm, after the fix that gives the prepass its own 25 ppm MS1 gate | 3,053 / 1.8% | 2,465 / 2.0% |
| + scoring on every peak (the filter applies to the vote only) | **3,114 / 1.8%** | **2,802 / 1.5%** |
| DIA-NN 2.2 | ~4,900 / 1.8% | ~4,900 / 1.7% |

- The MS1 offset is measured on a first pass over 20,000 mid-mass spectra with a 25 ppm gate:
  the median signed error of the confident PSMs' monoisotopic peaks. Before a review fix, the
  first pass used the configured gate (8 or 5 ppm) instead, so every row above the last andes
  row comes from that build. The fixed build measures the same offsets (+5.5 / +8.2 ppm). On B18
  its q ≤ 1% count is lower (2,465 against 2,928) because that cut is on a steep step of the
  q-value curve. At q ≤ 2% and 5% it finds 3,467 and 4,206 (before: 3,415 and 4,093, seed 42). A
  3,000-spectrum sample had too few confident PSMs on B18 (about 100).
- Until the last row, `--peak-filter` also filtered the peaks for scoring: a peak outside the
  windowed top 20 had no rank, so it could not match a fragment ion. On a FASTA of only the
  DIA-NN precursors that andes never reports plus 300 that it does, every one of them is retrieved
  and ranks first in at least one spectrum. With the filtered scoring they match a median of 4
  b/y ions against 7 for the found ones, and in the full search a stronger candidate wins their
  spectra. With scoring on every peak they match 10 ions against 12, and B18 at q ≤ 1% / 2% / 5%
  rises from 2,454 / 3,467 / 4,206 to 2,814 / 3,662 / 4,456 (seed 42). O4 is +2% at q ≤ 1% and
  +7% at 5%. With reversed decoys FDP_c stays at 5.0% / 5.7% (before: 4.7% / 5.5%). Wall time is
  12-15 min per run, the same as before.
- After calibration andes finds 63% / 60% of DIA-NN's q ≤ 1% count. Of DIA-NN's HYE
  precursors at q ≤ 1%, andes reports 56% / 51% at q ≤ 1%. 24% / 31% never reach the PIN
  (their MS1 area is 0.25-0.3 log10 lower than the ones that do), and the rest are in the PIN
  below the cut (median andes q 0.03-0.04).
- More fragment-index candidates or a looser vote filter do not bring the missing precursors
  in, so candidate retrieval is not the limit.

### Near-variant decoys: which set, and their spread

Same settings as the best row above (16 slices, filtered vote, MS1 recentring, MS1 gate 8 ppm),
Percolator 3 seeds (mean). The decoy set changes from row to row. The targets do not. Each
near-variant FASTA has one decoy per target protein, made as described above, with
`--decoy-strategy none`.

| Decoys | O4: q ≤ 1% / FDP_c | B18: q ≤ 1% / FDP_c |
|---|---:|---:|
| Near-variant FASTA, seed 7 | 3,105 / 1.7% | 2,928 / 2.3% |
| Near-variant FASTA, seed 11 | 3,287 / 2.6% | 2,698 / 2.4% |
| `--decoy-strategy mutate` (default seed) | 3,206 / 2.9% | 3,007 / 3.2% |
| `--decoy-strategy mutate --decoy-seed 7` | 3,163 / 2.2% | 2,995 / 2.7% |
| Near-variant FASTA, 2 substitutions per segment, seed 7 | 3,515 / 3.4% | 3,125 / 4.6% |
| Near-variant FASTA, 2 substitutions per segment, seed 11 | 3,478 / 3.5% | 3,072 / 4.0% |

- One decoy set against another moves FDP_c by up to 1 point at the same q ≤ 1% count, so the
  1.7% / 2.3% of the first row is partly a lucky draw. The built-in `mutate` sets and the FASTA
  sets overlap in that range. Across the four one-substitution sets the mean is 2.3% / 2.7%.
- At andes's top 4,000 precursors, decoys are 1.4-1.5 times the entrapment hits. Decoys that
  modelled entrapment exactly would give 1/r = 2.1, so near-variant decoys still undercount the
  wrong targets by about a third.
- Two substitutions per segment make the decoys less like the wrong targets, not more. They
  share fewer fragments with the co-isolated real peptide, so they score lower. The q ≤ 1% count
  goes up by 10-15% but FDP_c goes up to 3.4-4.6%.

### Near-variant contest (offline test, not in andes)

Label-blind rule: a PSM is removed when a PSM of the same spectrum with a higher score has the
same length and differs at 1 or 2 residues (I = L). The winner can be a target or a decoy.
16 slices, filtered vote, MS1 gate 8 ppm, mean of 3 Percolator seeds.

| Decoys | Contest | O4: q ≤ 1% / FDP_c | B18: q ≤ 1% / FDP_c |
|---|---|---:|---:|
| Reversed | none | 3,531 / 4.3% | 2,794 / 5.0% |
| Reversed | after Percolator | 3,529 / 3.0% | 2,753 / 3.5% |
| Near-variant, 4 sets (mean) | none | 3,163 / 2.0% | 2,879 / 2.2% |
| Near-variant, 4 sets (mean) | after Percolator | 3,318 / 1.8% | 3,006 / 2.0% |
| Near-variant, 4 sets (mean), new Percolator run | none | 3,190 / 2.3% | 2,907 / 2.7% |
| Near-variant, 4 sets (mean), new Percolator run | before Percolator (on the PIN) | 3,238 / 2.3% | 2,929 / 2.5% |

The 4 near-variant sets are the four one-substitution sets above. The "after" rows apply
the rule to Percolator's PSM scores and then compute precursor q-values again. The last two rows
run Percolator on a new PIN, so compare each row with the "none" row above it.

- After Percolator the contest lowers FDP_c by about 30% with reversed decoys and by about 10%
  with near-variant decoys, with no loss of IDs (near-variant: +4-5%).
- Before Percolator it does almost nothing: Percolator relearns the same weights on the smaller
  PIN, and the wrong variants that remain are those that already win their spectrum.
- The contest and the near-variant decoys fix the same error, so their gains do not add up. The
  best combination (near-variant decoys + contest after Percolator) is still at 1.8-2.0%.

### Precursors andes scores in only 1-2 spectra (offline test, B18)

A DIA-NN precursor elutes in a median of 16 andes spectra: its isolation window, its RT peak
(DIA-NN RT.Start..RT.Stop) and the 16-slice mobility slices that hold its IM. In these 16
spectra andes keeps a PIN row for a found precursor in 5 and ranks it first in 1. For a lost
precursor (in the PIN, but not at q ≤ 1%) it keeps a row in 1 and ranks it first in none. For an
absent one it keeps no row. 83% of spectra fill the 10-row limit.

Paired test: every DIA-NN HYE precursor against its own one-residue mutant and its own
pseudo-reverse, read in the same 16 spectra. Share of pairs in which the true precursor has the
higher value (0.5 = no separation), mutant / reverse:

| andes class | most ions in one spectrum | ions in ≥ 3 spectra | trace correlation | co-eluting ions |
|---|---:|---:|---:|---:|
| found (2,297) | 0.97 / 0.99 | 0.95 / 0.98 | 0.79 / 0.90 | 0.93 / 0.98 |
| lost (1,117) | 0.92 / 0.97 | 0.87 / 0.93 | 0.75 / 0.80 | 0.86 / 0.93 |
| absent (1,379) | 0.85 / 0.92 | 0.81 / 0.87 | 0.69 / 0.73 | 0.79 / 0.85 |

- Against its own decoys, the single best spectrum already separates the true precursor best.
  Evidence pooled over the RT x mobility area separates it less well, not better.
- The real competitors are other peptides. In the spectra a lost or absent precursor does not
  win, the winner is a target in 73-76% of cases. Half of these winners are also DIA-NN
  precursors (48% / 61%) and 11-16% are entrapment. Against a winning target, the lost
  precursor ties (most ions in one spectrum: 8 against 8). The absent one loses (8 against 10),
  and it loses on every pooled measure too (co-eluting ions 4 against 6).
- So pooled evidence does not bring these precursors in. Two co-eluting real peptides share the
  same spectra, and andes keeps only the stronger one. DIA-NN reports both. A score per
  spectrum cannot do this. It needs each candidate to be scored on its own fragments after the
  fragments of the stronger peptide are taken out, or a fixed slot per precursor in each
  spectrum instead of a top-10 list.

### Interference removal before the precursor q

This follows DIA-NN's interference removal. A precursor (the best row of a run, peptide form and
charge) leaves the precursor-level target-decoy
competition, and its target rows get q = 1, when a higher-scoring precursor of any label meets
all of these (F and DRT are estimated from each run, below):

- its best row is in the same isolation window;
- its best row is in an overlapping mobility slice;
- its best row is within DRT seconds of RT;
- it holds at least F of the first precursor's b/y m/z (charge 1, plus 2 for z ≥ 3, 0.02 Th
  bins).

The precursors that take part, both as the higher-scoring precursor and as the one removed,
are learned per run: in decreasing best score, in blocks of 50 decoys, the pool ends before the
first block whose decoys reach half its targets, where a new precursor is more likely false than
true. A run with no such block keeps every precursor. The rule never reads labels, so decoys, entrapment and HYE targets are removed by the
same test. Removal always runs, followed by the sequence-neighbour step (below); there is no
option. A run whose estimate shows no excess over chance loses nothing.

**Fixed rules, offline.** An offline sweep replayed the rule on the PINs and Percolator scores of
three control seeds per run, over F in {0.3, 0.4, 0.5, 0.6} and DRT in {2, 4, 8} s. Means of
three seeds, q ≤ 1% precursors / FDP_c:

| F \ DRT | O4 2 s | O4 4 s | O4 8 s | B18 2 s | B18 4 s | B18 8 s |
|---|---:|---:|---:|---:|---:|---:|
| control | 3,740 / 2.22% | | | 3,040 / 2.16% | | |
| 0.3 | 3,958 / 1.84% | 3,952 / 1.82% | 3,970 / 1.96% | 3,377 / 1.79% | 3,373 / 1.83% | 3,395 / 1.91% |
| 0.4 | 3,933 / 1.80% | 3,929 / 1.77% | 3,919 / 1.78% | 3,378 / 1.79% | 3,376 / 1.82% | 3,368 / 1.83% |
| 0.5 | 3,934 / 1.80% | 3,932 / 1.77% | 3,923 / 1.78% | 3,351 / 1.75% | 3,349 / 1.78% | 3,343 / 1.78% |
| 0.6 | 3,795 / 1.92% | 3,793 / 1.89% | 3,792 / 1.90% | 3,196 / 1.90% | 3,193 / 1.90% | 3,192 / 1.90% |

The gain is flat over F 0.3-0.5 and DRT 2-8 s, within about 50 precursors and 0.2 points of
FDP_c. Seed spread is larger than that: each cell's three seeds span 150-165 precursors and
0.3-0.6 points. F 0.6 loses about half the gain. F 0.3 at 8 s removes the most precursors and starts to
raise FDP_c. 0.4:4 sits in the middle of the plateau. It was not chosen as the best cell, and
the sweep cannot tell its neighbours apart. The sweep chose F and DRT on the same two runs it
reports, so the in-tool numbers below are on these runs too. They are not a held-out test.

**A fixed 0.4:4 rule in andes (earlier build).** The rule fixed at 0.4:4 against the same build
without it, Percolator seeds through the then external-Percolator option `--percolator-args "--seed S"`. The table counts andes's own
`<base>.q0p01.tsv` (precursors at q ≤ 1%, PIN charge, entrapment precursors map only to
`_ARATH`).

| seed | O4 control | O4 0.4:4 | B18 control | B18 0.4:4 |
|---|---:|---:|---:|---:|
| 42 | 3,723 / 2.57% | 4,021 / 2.61% | 3,160 / 2.15% | 3,372 / 1.83% |
| 1 | 3,765 / 2.46% | 4,062 / 2.35% | 3,099 / 1.79% | 3,492 / 1.59% |
| 2 | 3,833 / 2.33% | 3,997 / 2.08% | 3,030 / 1.83% | 3,500 / 1.32% |
| mean | 3,774 / 2.45% | 4,027 / 2.35% | 3,096 / 1.92% | 3,455 / 1.58% |

It removes 349-362 precursors on O4 and 414-423 on B18. Recall rises by 253 (6.7%) on O4 and
359 (11.6%) on B18, and mean FDP_c falls on both. Entrapment counts stay at 15-34. On the DIA
probe branch (`wip/dia-pasef-current-rerun`, which adds DIA scoring features `main` does not
have), the same comparison gave +243 / +439 at lower FDP_c. On O4, at the control's q ≤ 1%, the
removed precursors are 12 decoys, 10 entrapment and 44 HYE targets. Each was removed by a
higher-scoring precursor, mostly an HYE target. Removing them takes decoys out of the count in
step with wrong targets. That is why the q ranks improve and FDP_c does not rise. andes stays
about 900 (O4) and 1,500 (B18) precursors short of DIA-NN.

**Held-out diaPASEF: HeLa, no gain.** Two 200 ng HeLa runs on a timsTOF Pro, 24 windows of 25 Th
(a 5.6 min gradient at 200 samples per day, and a 21 min gradient), searched against an
FDRBench-style entrapment FASTA. Each library peptide is paired with a shuffle that keeps K, R
and the C-terminus, so r = 1 and entrapment is the `_p_target` entries. Same flags, the default
reversed decoys. Means of three seeds, q ≤ 1% precursors / FDP_c:

| run | control | 0.4:2 | 0.4:4 |
|---|---:|---:|---:|
| 5.6 min | 19,407 / 1.05% | 19,461 / 1.05% | 19,469 / 1.06% |
| 21 min | 25,089 / 1.09% | 25,110 / 1.09% | 25,134 / 1.12% |

It removes 250-340 precursors and moves recall by 0.1-0.3%, inside seed spread. FDP_c is
already about 1% there. The difference is in what the high-share co-eluting pairs are. On O4 and
B18, 66-68% of the pairs at |dRT| ≤ 4 s that share ≥ 0.4 are the same length and at most two
residues apart (cross-species homologs of the HYE mix, and near-variant decoys of a target).
On HeLa, a single species with reversed decoys, it is 33-40%. Removal acts on co-eluting
near-identical sequences, which a three-species sample with near-variant decoys has and a
single-species sample with reversed decoys mostly does not.

**Estimated from the run.** F and DRT are estimated from each run separately, without labels,
from the pool precursors' pairs in one window with overlapping mobility slices:

- **Null:** pairs 60-200 s apart cannot co-elute. Their 0.999 share quantile is the hit share,
  and their rate of hits is the null rate.
- **DRT:** the hit rate in 0.5 s bins of |dRT|, less the null rate, falls as pairs stop
  co-eluting. DRT is where it first stays at or below 5% of its value at 0 s, for two non-empty
  bins.
- **F:** the smallest F (0.20 to 0.80 by 0.05) at which chance, at the null rate, would explain
  at most 1% of the pairs within DRT that share ≥ F.
- **No excess:** removal does nothing when the hit rate at 0 s is under 5x the null rate (co-eluting pairs
  share fragments little more than chance). It is also off when the excess does not fade
  within 20 s, or with fewer than 1000 null pairs or 20 hits at 0 s.

Pairs of one bare sequence (charge states, modified forms) are left out: they share fragments
at any RT gap, which raised the null's top share and pushed F to 0.55 in a first in-tool run.

In andes, three seeds, q ≤ 1% precursors / FDP_c (means), with the rule each run chose:

| run | control | 0.4:4 | estimated | estimated rule (seeds 42, 1, 2) | removed |
|---|---:|---:|---:|---|---:|
| O4 | 3,774 / 2.45% | 4,027 / 2.35% | 4,030 / 2.34% | 0.4:3, 0.4:3, 0.4:3 | 341-351 |
| B18 | 3,096 / 1.92% | 3,455 / 1.58% | 3,406 / 1.48% | 0.45:4, 0.45:3.5, 0.45:3.5 | 333-345 |
| HeLa 5.6 min | 19,407 / 1.05% | 19,469 / 1.06% | 19,407 / 1.05% | none, none, none | 0 |
| HeLa 21 min | 25,089 / 1.09% | 25,134 / 1.12% | 25,089 / 1.09% | none, none, none | 0 |

On O4, the estimate matches 0.4:4. On B18 it picks F 0.45, removes fewer precursors and keeps 310 of
the 359 gained, at lower FDP_c. On HeLa it removes nothing, from a hit rate at 0 s of
0.0037-0.0056 over a null of 0.0011-0.0014. The numbers equal the control's. The HeLa runs
predate leaving out same-sequence pairs. Replayed offline with the final rule, the six HeLa
control PINs also remove nothing.

**Limits.**

- **Data tested:** four diaPASEF runs from two studies. The gain is on the three-species HYE
  runs only.
- **Narrow windows:** on Orbitrap Astral (2 Th windows) both estimates find no excess over
  chance and remove nothing (table below).
- **Mobility:** without mobility slices (mzML, `.raw`) the mobility test passes for every pair,
  so only window, RT and fragments decide.
- **DRT:** DRT bounds the distance between the best rows, not a peak overlap.
- **Fragment share:** the share counts theoretical b/y m/z, not observed intensities. Two
  peptides that share theoretical fragments but not observed ones can still remove each other.

**Sequence neighbours.** After the shared-fragment step, a precursor also leaves the competition
when a higher-scoring precursor that is its sequence neighbour co-elutes in any isolation window and
an overlapping mobility slice. Neighbours have the same length and are one residue apart or the
same residues in another order (I and L count as equal). The RT window comes from each run, in
units of its acquisition cycle (the median gap between spectra of one isolation window): it is
where neighbour pairs stop co-eluting more often than pairs 60-200 s apart. With fewer than 1,000
pairs 60-200 s apart, fewer than 20 neighbour pairs within one cycle, an excess of less than 5x,
or an excess that does not fade within 20 s, the step removes nothing. Removal is greedy by score
and never reads labels.

The final build against a test build of the same branch with removal disabled; timsTOF at three
Percolator seeds, FDP_c at seed 42.

| Data | no removal | removal | Rule |
|---|---|---|---|
| SCIEX TOF, PXD030304, 3 HeLa runs | — | identical output | both steps off on every run |
| Orbitrap Astral 15 min, 3 runs | — | identical output | both steps off on every run |
| diaPASEF O4, FDP_c / N at 1 % FDP | 1.74 % / 5,068-5,319 | 1.31 % / 5,586-5,794 | shared fragments 0.55 within 13 s, 80 removed; neighbours 16.0 s, 108 removed |
| diaPASEF B18, FDP_c / N at 1 % FDP | 1.95 % / 5,282-5,891 | 1.42 % / 5,707-6,007 | shared fragments off (excess does not fade); neighbours 17.9 s, 184 removed |

The learned pool ends at precursor q 0.041-0.081 on these runs (7,315-8,031 precursors on
diaPASEF). Removal takes out 40 / 36 decoys on O4 / B18, and 19 / 19 entrapment hits, about 59 /
59 false targets (× (1 + 1/r)): false targets leave more often than decoys, which keeps the
precursor q conservative.

Accepted entrapment hits on the two diaPASEF runs fall from 75 to 55 (one-residue variants 16 to
9, same-composition rearrangements 29 to 15). FDP_c stays above 1 % on diaPASEF: the remaining
hits are near-variants of a confident target that a shuffled decoy does not mimic.

- The timsTOF model was trained with `andes train-from-search` on three public ddaPASEF runs of
  a human, yeast and E. coli benchmark set (213,326 labels). On a held-out QC ddaPASEF run of the
  same set it gives 64,685 precursors vs 64,737 for `hcd_qexactive_tryp`, so the seed model
  already fits timsTOF MS2.
- The peak-group columns trace each candidate's b/y ions over ±5 cycles of its window group and
  8-scan mobility bins. They score a 2D median consensus, co-apex, RT and mobility marginal
  correlations, and MS1 2D correlation (a probe example, not in andes).
- The shared-fragment filter removes a PIN row before Percolator when a higher-RawScore row of
  the same spectrum shares ≥ F of its b/y m/z (±0.02 Da). It does not use labels. About half of
  the entrapment winners at q ≤ 0.01 are one-residue variants of a stronger HYE target in the
  same spectrum, against 1-2% of HYE winners. The filter lowers FDP_c by 1-3 points but leaves it
  at 3-5%. Run-to-run spread over seeds is about ±1 point.
- Earlier attempts with no gain: `--trainFDR 0.01`, two other scoring models, an offline
  ion-mobility residual column, and fragment mobility co-apex columns (6.3% → 6.8%).
- Decoys are exchangeable with entrapment hits on every PIN feature (AUC 0.50-0.52). The excess
  FDP comes from target-like wrong peptides, which reversed decoys do not model. Entrapment
  winners share a median 7-18% of their b/y ions with a confident HYE peptide in the same
  spectrum (19% share ≥ 50%), against 0% for HYE winners and for decoys at the cut. Their
  precursor is a median 7 Th from that parent, which a 2 Th Astral window cannot hold but a
  30-75 Th diaPASEF window can. Near-variant decoys share fragments in the same way, so they
  restore most of the calibration (table above).

## Full stack on the full FASTA

The full stack (pass 2, learned score, joint columns, RT-aware cut, study mode and transfer) is
measured on the PB-Astral-full runs, not on this PAIRLIB set. With three replicate Astral runs as
one study, andes reaches 84,271 ± 202 / 85,268 ± 102 / 84,609 ± 113 precursors at a true (entrapment)
FDP of 1 %. DIA-NN 2.3.2 reports 85,127 / 85,238 / 85,158 at its own q ≤ 0.01. Re-run with an uncapped
report (`--qvalue 0.5`, 2026-11-30), DIA-NN's first pass reaches 83,756 / 85,323 / 84,077 at an entrapment-estimated
FDP of 1 %, so andes's full stack is on par with it (+515 / −55 / +532). DIA-NN's second pass
(`--reanalyse`, its empirical library) cannot be read uncapped: a q 0.5 report feeds the library
and lowers it to 76-78k. The capped run's second pass keeps 87,611 / 88,047 / 87,052 at an entrapment-estimated FDP
of about 0.5 %, so at 1 % it is at least 2.4-3.3k (3-4 %) ahead of andes; the exact number needs a
capped library run and an uncapped `--lib` search. Verdicts: on par with DIA-NN's first pass at
matched entrapment-estimated FDP, behind its second pass by at least 3-4 %. Conditions, the
FDP_c table, cost and limits (transferred class 1.28 % on raw01, replicate runs only, diaPASEF
untested, about 36 GB per run): [pb_full/README.md](pb_full/README.md#full-stack-pass-2-learned-score-study-mode-and-transfer).

## Quantification: ProteoBench DIA Astral module

The six-run ProteoBench "Quant LFQ DIA ion" Astral module (human/yeast/E. coli mix), run as one
study and scored with `proteobench` 0.17.6. At ≥ 3 of 6 runs, andes quantifies 115,232 precursors
with a median |ε| of 0.270 and a median CV of 0.164. DIA-NN 2.5.0's leaderboard entry has 103,720,
0.207 and 0.150. With each ion's background subtracted (main) the same study measures 0.236, and
with the 8 best co-eluting ions chosen across the study (2026-11-30) 0.225 at 116k precursors, CV
0.132. Normalising each run along retention time (bins chosen by cross-validation) takes it to
0.212 (seeds 0.2123 / 0.2114 / 0.2116, finalize end to end; official score 0.2123 at 116,055). Fitting
those factors again over the more stable half of the shared precursors, so that the changing
species no longer pull them, takes it to 0.203 (seeds 0.2032 / 0.2020 / 0.2026; official score
0.2032 at 116,055). Centring each run's window on the 8 fragments that co-elute best takes it to
0.201 (seeds 0.2010 / 0.1999 / 0.2003; official score 0.2010 at 116,058). Verdicts: well ahead
on depth, ahead on CV, ahead on ratio accuracy overall (0.201 vs 0.207) and for human (0.184 vs
0.195), behind for yeast (0.236 vs 0.226) and E. coli (0.414 vs 0.327): the changing species
stay compressed. On a held-out study (PXD071205) andes measures 0.187 against 0.182 for DIA-NN
2.5.0 run on the same files. The
fragment quantity is the default; it beat the MS1 quantity on
both error and depth. Details, every arm, cost and limits:
[proteobench_astral/README.md](proteobench_astral/README.md).

## Reproduce

```bash
# mzML (OpenMS FileConverter) of the two raws; B is the OpenDIA benchmark root (PAIRLIB FASTA and
# lib_targets.tsv), ANDES the binary, PY a python with pandas.
export B=/path/to/OpenMS-r1-benchmark ANDES=andes PY=python3
./run.sh full01 raw01.mzML --enzyme nocleavage --model hcd_astral_tryp --predict rt,ms2
./run.sh full02 raw02.mzML --enzyme nocleavage --model hcd_astral_tryp --predict rt,ms2
# slice for iteration
python3 slice.py raw01.mzML slice01.mzML 600 780   # then set spectrumList count to the printed number
```

`run.sh` runs Percolator once at `--trainFDR 0.05`, as the first pass of `--dia --rescore`. The
two-pass numbers in the table (RT refinement) are `andes --dia --rescore` itself: its
`<stem>.pin` and Percolator output feed `eval_dia.py` the same way.
