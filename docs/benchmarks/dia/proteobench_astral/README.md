# ProteoBench DIA Astral quantification (Quant LFQ DIA ion, Astral)

andes `--dia` study mode on the six runs of the ProteoBench "Quant LFQ DIA ion" Astral module,
scored locally with the `proteobench` package and compared with the public DIA-NN entries
(2026-11-21).

**Current status (commit 3a27809c):** 116,055 precursors in at least 3 of 6 runs, median |ε|
0.1985 / 0.1977 / 0.1979 on finalize seeds 42 / 1 / 2, against 0.207 for DIA-NN's leaderboard
entry. See [section (7)](#2026-12-01-7-a-mixture-of-each-windows-raw-peaks) and, for where the
remaining error comes from, [section (8)](#2026-12-01-8-where-the-remaining-error-comes-from).
The sections below are dated and keep the numbers of the commit they name.

## Data and settings

- **Runs:** ProteoBench `LFQ_Astral_DIA_15min_50ng_Condition_{A,B}_REP{1,2,3}.raw`.
  - Orbitrap Astral, 15 min gradient, 50 ng, 300 windows of 2 Th over 380–980 m/z.
  - Condition A vs B, expected log2(A/B): human 0, yeast +1, E. coli −2.
  - Downloaded from the ProteoBench server, read as `.raw`.
- **Database:** `ProteoBenchFASTA_MixedSpecies_HYE.fasta`: human, yeast, E. coli and `Cont_`
  contaminants, 31,889 proteins. andes adds its own `XXX_` decoys.
- **andes:** commit 6759d761 (`dia/09-quant`, stacked on `dia/08-transfer` df04b452).
  - Search: `--dia --model hcd_astral_tryp --predict rt,ms2 --rescore`, `--enzyme trypsin`
    (no proline rule, as Trypsin/P), `--max-missed-cleavages 1`, peptide length 6–30, charge 1–5,
    Carbamidomethyl (C) fixed, Oxidation (M) variable, at most 1 variable mod. 14 threads.
    These match DIA-NN's leaderboard entry where andes has the setting.
  - Study mode: one search per run (`--quant-dir`), `andes quant extract` per run (cross-run
    candidate transfer), then `andes quant finalize --seed {42, 1, 2}`.
  - Reported: rows at class-wise precursor q ≤ 0.01, own and transferred.
  - Commands: [`run.sh`](run.sh).
- **Quantity:** `<base>.dia_quant.parquet`.
  - Fragment arm: summed intensity of up to 6 co-eluting fragments over the apex ± the run's
    learned peak width (± 2 cycles on these runs).
  - MS1 arm: monoisotopic + M+1 over the same span.
  - Each arm is normalised by the same per-run median-level rule ([`arms.py`](arms.py)). The
    Python rule reproduces finalize's `quantity_normalized` exactly on the fragment arm.
- **Scoring:** `proteobench` 0.17.6, the version of the newest DIA-NN entries on the leaderboard,
  with pandas 2.3.3, plotly 6.9.0 and numpy 2.4.6, Custom format
  ([`../../proteobench/andes_to_proteobench.py`](../../proteobench/andes_to_proteobench.py),
  [`score.py`](score.py)). `score.py` reads the public results repository to place the point.
- **Hardware:** 14 cores per job on the EMBL-EBI compute cluster (not the reference VM).

## Results (precursors quantified in at least 3 of 6 runs)

Mean over the three finalize seeds (range in brackets). |ε| is the absolute difference between
the measured and the expected log2(A/B), its median over precursors.

| measure | andes, fragment (default) | andes, MS1 | DIA-NN 2.5.0 (leaderboard) |
|---|---|---|---|
| precursors in ≥ 3 runs | 115,232 (114,847–115,690) | 106,661 (106,449–106,912) | 103,720 |
| median \|ε\|, all | 0.270 (0.269–0.271) | 0.311 (0.310–0.312) | 0.207 |
| median \|ε\|, human | 0.235 (0.234–0.236) | 0.277 | 0.195 |
| median \|ε\|, yeast | 0.376 (0.375–0.379) | 0.384 | 0.226 |
| median \|ε\|, E. coli | 0.763 (0.762–0.765) | 0.803 | 0.327 |
| median CV within condition | 0.164 | 0.145 | 0.150 |
| median log2(A/B): human / yeast / E. coli | −0.059 / +0.67 / −1.27 | −0.064 / +0.85 / −1.60 | +0.01 / +0.99 / −1.76 |

- DIA-NN 2.5.0 is entry `DIA-NN_20260805_082913`: proteobench 0.17.6, match between runs,
  QuantUMS high-precision, RT-dependent normalisation, Trypsin/P, 1 missed cleavage, Ox(M), charge
  1–5. The 20 DIA-NN 2.x entries on the board range over 0.196–0.238 median |ε| and up to 131,900
  precursors.
- Identifications per run (class-wise q ≤ 0.01, seed 42): 106,241–108,263 own plus 7,109–9,036
  transferred precursors. Protein groups at protein q ≤ 0.01 over the 6 runs: 11,175–11,206.
- Seeds move every measure by under 1 %.

### Default arm

Rule: the lower median |ε| at equal or higher depth. The fragment arm has both lower error (0.270
vs 0.311) and more precursors (+8.0 %) on every seed, so it stays the default (`quantity`). The MS1
arm is more precise (CV 0.145 vs 0.164) and compresses ratios less (E. coli −1.60 vs −1.27). It
stays in the table as `quantity_ms1`.

### Against DIA-NN, per measure

- **Precursors quantified (≥ 3 runs):** well ahead, +11 % (115.2k vs 103.7k). Both sides are at
  their own nominal 1 % precursor FDR. On the ProteoBench entrapment set, andes's class-wise q 0.01
  measured 1.03–1.06 % entrapment-estimated FDP ([PB-Astral full](../pb_full/README.md)).
  Against the whole board the picture is mixed: 9 of the 20 DIA-NN 2.x entries report more
  precursors than andes (115.4k–131.9k), with other settings.
- **Median |ε|, all:** well behind (0.270 vs 0.207, +30 %).
- **Human:** behind (0.235 vs 0.195).
- **Yeast:** well behind (0.376 vs 0.226).
- **E. coli:** well behind (0.763 vs 0.327).
- **CV:** slightly behind (0.164 vs 0.150).

### What limits accuracy

- **Ratio compression.** Both andes arms compress the changing species: E. coli measures −1.27
  (fragment) and −1.60 (MS1) against −2, yeast +0.67 and +0.85 against +1. DIA-NN measures −1.76
  and +0.99.
  - The compression is strongest where the analyte is scarce: E. coli in B is at a quarter of A.
  - That pattern fits a quantity that includes background or co-isolated interference. The window
    is summed with no background term, and the fragments are only required to correlate
    positively with the summed trace.
  - Not investigated here: the spec chose between the two arms and left their parameters untuned.
- **Normalisation.** The median-level factor is computed over every shared precursor. In this
  mixture the median is not exactly human: without normalisation the fragment arm has a median
  |ε| of 0.264 and human −0.030, against 0.270 and −0.059 normalised.
- Transferred rows are 6–8 % of a run's reported precursors.

## 2026-11-30: background subtraction and the study's ion choice

Same six runs, settings and scoring, rerun with branch `feat/dia-ion-quant` (commit ede60c47 for
the search and extract, then finalize). Two changes since the table above:

- **Background (main, a06e5bec, not measured here before).** The fragment quantity sums the six
  most intense predicted ions, the same ions in every run, each less its background (its median
  over the cycles beyond one more learned width on each side of the window).
- **Ions chosen across the study (ba7847f3).** Pass 2 now stores each ion's area above
  background, its background and its co-elution correlation (schema 1.2). Finalize sums, in
  every run, the 8 of the 12 top predicted ions with the highest median correlation over the
  precursor's reported runs.

Precursors in at least 3 of 6 runs. The arms were rebuilt offline from one study's pass-2 tables
with [`ion_arms.py`](ion_arms.py); its first arm reproduces finalize's `quantity_frag` to 6e-8,
and the official `proteobench` 0.17.6 score of the seed-42 tables matches its numbers to 1e-4.

| arm | precursors (score.py) | median \|ε\|, seeds 42 / 1 / 2 | human / yeast / E. coli (seed 42) | median log2 H / Y / E | CV |
|---|---|---|---|---|---|
| 6 most intense predicted, above background (main) | 116,059 | 0.2355 / 0.2339 / 0.2350 | 0.217 / 0.278 / 0.401 | −0.064 / +0.84 / −1.80 | 0.140 |
| **8 best co-eluting of 12, chosen across the study (ba7847f3)** | 116,055 | **0.2252 / 0.2238 / 0.2246** | 0.206 / 0.271 / 0.404 | −0.058 / +0.83 / −1.77 | 0.132 |
| DIA-NN 2.5.0 (leaderboard) | 103,720 | 0.207 | 0.195 / 0.226 / 0.327 | +0.01 / +0.99 / −1.76 | 0.150 |

- **Against the table above:** background subtraction alone takes the median |ε| from 0.270 to
  0.236 and E. coli from 0.763 to 0.401 (log2 −1.27 to −1.80); the study's ion choice takes it
  to 0.225 at the same depth, lower on every seed by 0.010, and the CV from 0.140 to 0.132.
- **Against DIA-NN:** ahead on depth (+12 %) and CV, behind on median |ε| by 0.018. The rest of
  the gap is yeast and E. coli (0.27 and 0.40 against 0.23 and 0.33) and a human offset
  (−0.06 against +0.01).

Rejected arms (seed 42, median |ε| / E. coli):

| arm | median \|ε\| | E. coli | note |
|---|---|---|---|
| 3 / 4 / 8 / 12 most intense predicted | 0.258 / 0.246 / 0.231 / 0.224 | 0.39 / 0.38 / 0.43 / 0.50 | more ions: less noise, more compression |
| 3 / 4 / 6 / 10 best co-eluting | 0.265 / 0.246 / 0.231 / 0.225 | 0.39 / 0.38 / 0.38 / 0.42 | 8 is the best of the family |
| 3 / 4 / 6 ions most consistent across runs | 0.273 / 0.256 / 0.238 | 0.45 / 0.43 / 0.41 | |
| fragment-level median ratio over 6 consistent ions | 0.223 | 0.70 | compresses yeast and E. coli |
| 8 / 12 ions weighted by their correlation | 0.232 / 0.227 | 0.37 / 0.38 | 480–780 fewer precursors |
| 8 best co-eluting, background × 1.5 / 2 / 3 | 0.230 / 0.231 / 0.235 | 0.38 / 0.37 / 0.36 | less compression, more noise |
| normalisation by half-sample mode instead of median | 0.235 (base) | 0.40 | human stays at −0.06 |
| no normalisation | 0.232 (base) | 0.41 | not general: equal loads here |

- **Human offset.** Human stays at −0.03 log2 even without normalisation, and the mode of the
  runs' deviations sits where the median does. So the offset is in the quantities, not the
  normalisation: the likely cause is the 4× E. coli in B adding interference to human
  precursors. Rows the run identified itself (no transfer) score 0.219 against 0.225 for all
  rows (106k against 114k precursors); transferred rows are noisier.
  - Revised in section (3): about half of the offset (−0.06 normalised against −0.03 without)
    did come from the normalisation. Fitting the factors on the stable half moves human to
    −0.026. The rest is in the quantities.

## 2026-11-30 (2): retention-time-dependent normalisation

Same study tables and scoring. Finalize (commit c723e74d) now divides each row by its run's
factor at the row's apex retention time (`p2_rtstar`), not by one median-level factor per run:
the median deviation in each of B equal-count RT bins of the precursors quantified in every
run, linearly interpolated. B is chosen by two-fold cross-validation over the shared precursors
(DOCS.md). DIA-NN's leaderboard entry also uses RT-dependent normalisation. Offline with
[`rt_norm.py`](rt_norm.py) on the 8-ion quantities:

| normalisation | median \|ε\|, seeds 42 / 1 / 2 | human / yeast / E. coli (seed 42) | median log2 H / Y / E | CV |
|---|---|---|---|---|
| median-level (one factor per run) | 0.2252 / 0.2238 / 0.2246 | 0.206 / 0.271 / 0.404 | −0.058 / +0.83 / −1.77 | 0.132 |
| **RT bins chosen by cross-validation (12 on every seed)** | **0.2123 / 0.2114 / 0.2116** | 0.194 / 0.256 / 0.395 | −0.071 / +0.84 / −1.75 | 0.132 |
| fixed 3 / 5 / 10 / 20 / 40 bins (seed 42) | 0.2128 / 0.2124 / 0.2123 / 0.2128 / 0.2130 | | | |
| DIA-NN 2.5.0 (leaderboard) | 0.207 | 0.195 / 0.226 / 0.327 | +0.01 / +0.99 / −1.76 | 0.150 |

- Every species improves on every seed, at the same depth and CV. The bin count is on a
  plateau: 3 to 40 bins are within 0.0007 of each other.
- **End to end (commit c723e74d, finalize on the same search and extract tables):** median |ε|
  0.2123 / 0.2114 / 0.2116 on seeds 42 / 1 / 2, the offline numbers to 1e-4; finalize chose 12
  bins on every seed and logged run factors spanning 0.86–1.06 (condition A) and 0.96–1.20
  (B) over retention time. Official `proteobench` 0.17.6 score of seed 42: 116,055 precursors,
  median |ε| 0.2123 (human 0.1935, yeast 0.2557, E. coli 0.3946), CV 0.132. Finalize took
  43–45 min and peaked at 44.8–46.0 GB.
- Binning on the precursor's median apex RT over the runs instead of its own RT in the run
  gives the same numbers to 2e-4.
- Against DIA-NN, human is now on par (0.194 against 0.195). The gap left (0.005) is yeast and
  E. coli: the ratios stay compressed (yeast +0.84 against +1).

**Trace-level arms, rejected.** A throwaway build (branch `exp/ion-traces`, commit 0be11640)
stored every ion's trace over the apex ± 8 cycles; [`ion_traces.py`](ion_traces.py) rebuilt the
quantity from the traces. Its window sums reproduce the stored areas (6,462,680 of 6,462,690
ions within 1e-3). All arms use the 8 best co-eluting ions and median-level normalisation. Seed
42 below; seeds 1 and 2 are within 0.002 on every arm:

| arm | median \|ε\| | E. coli | note |
|---|---|---|---|
| window apex ± 2 cycles (finalize) | 0.225 | 0.40 | |
| window ± 1 / 3 / 4 / 6 / 8 cycles | 0.241 / 0.219 / 0.217 / 0.215 / 0.218 | 0.40 / 0.44 / 0.48 / 0.58 / 0.70 | wider: less noise, more compression |
| ± 2 / 3 / 4 / 6, per-ion sum not floored per cycle | 0.229 / 0.223 / 0.222 / 0.223 | 0.39 / 0.41 / 0.45 / 0.52 | the floor is not the compression |
| each ion capped at its median share of the 8 ions' profile | 0.339 | 0.65 | overexpands (E. coli −2.09) |
| capped at its share of the best ion's profile | 0.302 | 0.48 | |
| per-cycle median over the ions of trace / study share, ± 1 / 2 / 3 | 0.342 / 0.336 / 0.331 | 0.57 / 0.59 / 0.60 | biased low at low signal (E. coli −2.3) |
| ion area capped at 1.5 / 2 / 3 × its study share, ± 2 | 0.240 / 0.234 / 0.228 | 0.41 / 0.40 / 0.39 | |
| the same over ± 4 | 0.223 / 0.219 / 0.217 | 0.40 / 0.41 / 0.43 | |

- Wider windows lower the median |ε| only by lowering human noise, while yeast and E. coli move
  away from their expected ratios. That trades fold-change accuracy for the headline number, so
  the window stays at the learned half-maximum width.
- Robust per-cycle and capped estimators remove interference but are biased low where the
  analyte is scarce, so they overexpand the changing species and add noise.

**Fragment and MS1 combined (open, seed 42, RT-normalised, cross-validated bins).** The
fragment quantity times the MS1 quantity to a weight w (a weighted geometric mean), for
precursors with an MS1 quantity in every reported run; others keep the fragment quantity:

| quantity | precursors | median \|ε\| | human / yeast / E. coli | CV |
|---|---|---|---|---|
| fragment (finalize) | 113,612 | 0.212 | 0.194 / 0.256 / 0.395 | 0.132 |
| MS1 | 103,986 | 0.293 | 0.258 / 0.382 / 0.778 | 0.146 |
| fragment × MS1^w, w = 0.15 / 0.25 / 0.35 | 113,612 | 0.203 / 0.203 / 0.206 | 0.183 / 0.250 / 0.400 (w = 0.15) | 0.120 / 0.115 / 0.114 |
| fragment, only precursors with MS1 in every run | 103,962 | 0.201 | 0.184 / 0.240 / 0.368 | 0.120 |
| fragment^0.75 × MS1^0.25, same precursors | 103,962 | 0.189 | 0.170 / 0.234 / 0.407 | 0.103 |

- The two quantities have partly independent noise: combining them lowers the CV and the human
  error, but MS1 compresses E. coli more. The weight here is tuned on this module; weighting by
  each quantity's dispersion over the shared precursors (its held-out median |deviation|, 0.211
  fragment, 0.229 MS1) would give w of about 0.46, which is worse
  here. Not adopted until a weight that is inferred from the data holds on a held-out study.
- **Depth matters for this metric.** The 9 % of precursors without an MS1 quantity in some run
  are the noisiest. On the 104k precursors that have one, the fragment quantity alone measures
  0.201, against DIA-NN's 0.207 at 104k (different precursors, same count).

## Held-out study: PXD071205 (Astral, "Optimized TE", 15 min, 50 ng)

Every rule above was chosen on the module's six runs, so it is checked on runs it never saw:
PXD071205 `LFQ_Astral_DIA_Optimized_TE_15min_50ng`, conditions A and B, REP1–3. It is the same
mixture design with another acquisition method (A: E. coli 5 %, human 65 %, yeast 30 %; B: 20 /
65 / 15 %; expected log2 A/B −2 / 0 / +1). Same search settings and FASTA as the module. Scored
with the quick metric of [`ion_arms.py`](ion_arms.py), which matches `proteobench` to 1e-4 on
the module. Precursors in at least 3 of 6 runs; seeds 42 / 1 / 2:

| quantity and normalisation | precursors | median \|ε\| | human / yeast / E. coli (seed 42) | CV |
|---|---|---|---|---|
| 6 most intense predicted, median-level (main) | 152,780 | 0.2288 / 0.2289 / 0.2289 | 0.209 / 0.279 / 0.394 | 0.141 |
| 8 best co-eluting, median-level (ba7847f3) | 152,785 | 0.2188 / 0.2189 / 0.2190 | 0.201 / 0.268 / 0.382 | 0.135 |
| the same, RT bins up to 50 (c723e74d, finalize; 50 chosen) | 152,785 | 0.2043 / 0.2046 / 0.2046 | 0.185 / 0.258 / 0.367 | 0.129 |
| the same, RT bins up to the evidence limit (f0b323c7, finalize; 221 / 354 / 354 chosen) | 152,785 | 0.2015 / 0.2019 / 0.2021 | 0.182 / 0.257 / 0.365 | 0.127 |
| fragment × MS1^0.15, RT bins up to 50 (open, offline) | 152,785 | 0.1953 / 0.1953 / 0.1955 | 0.174 / 0.256 / 0.377 | 0.117 |

- Both rules hold on unseen runs, with the same sizes as on the module: the study's ion choice
  −0.010 and RT normalisation −0.015 to −0.017, on every species and seed.
- Here cross-validation wants far more bins than on the module (221–354 against 12): a 50-bin
  cap bound it, so the candidates now grow until a bin would hold fewer than 20 precursors
  (offline the harness picks 200, with 320 and 500 scoring worse). On the module, finalize at
  f0b323c7 chooses 13 / 13 / 34 bins and measures 0.2125 / 0.2116 / 0.2122, the 12-bin numbers
  within 0.0006: the module sits on a plateau.
- The fragment × MS1 weight tuned on the module (0.15) also helps here (−0.009), again at a
  cost on E. coli (0.377 against 0.367). It stays open until its weight comes from the data.

## 2026-11-30 (3): DIA-NN on the same runs, and normalising on the stable half

**DIA-NN reference.** DIA-NN 2.5.0 ran on both studies from the same raw files
([`diann_ref.sh`](diann_ref.sh): ThermoRawFileParser to mzML, then one library-free run with
`--fasta-search --predictor --reanalyse --rt-profiling`, the module's enzyme, lengths, charges
and modifications; 33 min and 18.8 GB on 32 threads). Scored with the same quick metric
([`diann_score.py`](diann_score.py)) at `Q.Value` ≤ 0.01:

| study | quantity | precursors | median \|ε\| | human / yeast / E. coli | median log2 H / Y / E | CV |
|---|---|---|---|---|---|---|
| module | `Precursor.Normalised` | 122,916 | 0.2137 | 0.199 / 0.239 / 0.382 | +0.01 / +0.96 / −1.69 | 0.160 |
| module | `Precursor.Quantity` | 122,916 | 0.2266 | 0.214 / 0.249 / 0.366 | −0.04 / +0.91 / −1.76 | 0.159 |
| PXD071205 | `Precursor.Normalised` | 162,102 | 0.1820 | 0.164 / 0.216 / 0.384 | −0.00 / +0.88 / −1.64 | 0.136 |
| PXD071205 | `Precursor.Quantity` | 162,102 | 0.3157 | 0.313 / 0.278 / 0.662 | +0.28 / +1.17 / −1.34 | 0.143 |

- This run is deeper than the leaderboard entry on the module (123k against 104k precursors,
  with `--reanalyse`) and scores 0.214 against its 0.207: depth costs accuracy on this metric.
- DIA-NN's normalisation does most of its work on PXD071205: its raw quantity is 0.316 there.

**On the same precursors** ([`compare.py`](compare.py); a precursor is its stripped sequence,
its number of oxidations and its charge, quantified in at least 3 runs by both tools; andes at
f0b323c7, seed 42):

| study | precursors (andes / DIA-NN / both) | andes, shared | DIA-NN, shared | andes only | DIA-NN only |
|---|---|---|---|---|---|
| module | 117,875 / 125,767 / 106,685 | 0.2020 (0.185 / 0.241 / 0.370) | 0.1948 (0.184 / 0.213 / 0.340) | 0.365 | 0.393 |
| PXD071205 | 157,844 / 165,633 / 144,018 | 0.1909 (0.172 / 0.242 / 0.337) | 0.1690 (0.155 / 0.196 / 0.345) | 0.398 | 0.327 |

- On shared precursors the gap is in the normalisation and in yeast: andes's median human log2
  ratio is −0.07 on both studies where DIA-NN's is 0.00 to +0.01, so every species is shifted
  by the same 0.07, and the yeast ratio is more compressed (+0.85 against +0.98 / +0.90). E.
  coli is on par (better on PXD071205).
- The −0.07 human offset is the signature of a normalisation pulled by the changing species:
  the median over all shared precursors mixes 65 % unchanged human with yeast and E. coli that
  move in opposite directions by different amounts.

**Normalising on the stable half (commit c8102612).** Finalize now fits the run factors twice:
once over all precursors quantified in every run (as before), then again over the half whose
deviation left by the first fit varies least over the runs, chosen within equal-count RT strata
(as many as the first fit's bins). Offline with [`rt_norm.py`](rt_norm.py), seeds 42 / 1 / 2:

| study | normalisation | median \|ε\| | human / yeast / E. coli (seed 42) | median log2 H / Y / E |
|---|---|---|---|---|
| module | RT bins over all shared (f0b323c7) | 0.2125 / 0.2116 / 0.2119 | 0.194 / 0.256 / 0.396 | −0.071 / +0.84 / −1.75 |
| module | RT bins over the stable half | 0.2028 / 0.2017 / 0.2023 | 0.186 / 0.238 / 0.415 | −0.026 / +0.88 / −1.71 |
| module | the same, stratified by RT | 0.2030 / 0.2020 / 0.2025 | 0.186 / 0.239 / 0.414 | −0.025 / +0.88 / −1.71 |
| module | the most stable quarter | 0.2047 / 0.2036 / 0.2039 | 0.187 / 0.242 / 0.407 | −0.037 / +0.87 / −1.72 |
| PXD071205 | RT bins over all shared (f0b323c7) | 0.2015 / 0.2020 / 0.2021 | 0.182 / 0.257 / 0.364 | −0.074 / +0.84 / −1.79 |
| PXD071205 | RT bins over the stable half | 0.1891 / 0.1895 / 0.1899 | 0.170 / 0.234 / 0.389 | −0.016 / +0.90 / −1.73 |
| PXD071205 | the same, stratified by RT | 0.1890 / 0.1895 / 0.1899 | 0.170 / 0.234 / 0.389 | −0.016 / +0.90 / −1.73 |
| PXD071205 | the most stable quarter | 0.1909 / 0.1914 / 0.1913 | 0.171 / 0.238 / 0.383 | −0.026 / +0.89 / −1.75 |

- The half is the median split, not a tuned fraction; the quarter is worse on both studies.
  Stratifying by RT changes the numbers by at most 3e-4 here but keeps a strong RT drift fitted
  where noise is low (a unit test without strata fails).
- Human and yeast improve on every seed of both studies; E. coli loses 0.019 to 0.025 because
  the human level moves to about 0 and E. coli is the most compressed species: its ratio now
  shows the quantity's own compression (−1.71 against −2), no longer hidden by the offset.

**End to end (commit c8102612, finalize on the same search and extract tables):**

| study | median \|ε\|, seeds 42 / 1 / 2 | human / yeast / E. coli (seed 42) | bins chosen | finalize |
|---|---|---|---|---|
| module | 0.2032 / 0.2020 / 0.2026 | 0.186 / 0.240 / 0.413 | 13 / 21 / 54 | 45–48 min, 45.7–46.7 GB |
| PXD071205 | 0.1891 / 0.1899 / 0.1899 | 0.170 / 0.234 / 0.389 | 354 / 221 / 221 | 47–49 min, 42.5–43.0 GB |

- The offline numbers to 7e-4. The refit uses 43k of 86k shared precursors on the module and
  61k of 122k on PXD071205.
- Official `proteobench` 0.17.6 score of the module, seed 42: **116,055 precursors, median
  |ε| 0.2032** (human 0.1864, yeast 0.2400, E. coli 0.4130), CV 0.132. DIA-NN's leaderboard
  entry: 0.207 at 104k.
- On the precursors both tools quantify (seed 42): module andes 0.1928 against DIA-NN 0.1948
  (human 0.177 / 0.184, yeast 0.225 / 0.213, E. coli 0.388 / 0.340); PXD071205 andes 0.1779
  against 0.1690 (0.160 / 0.155, 0.221 / 0.196, 0.359 / 0.345). Over all precursors
  PXD071205 stays behind DIA-NN's run (0.189 against 0.182). What is left is yeast and E. coli
  compression in the fragment quantity: the median log2 ratios are +0.88 to +0.90 for yeast
  and −1.70 to −1.73 for E. coli over both studies and all seeds, against +1 and −2.

**Where the remaining error sits (seed 42, c8102612).** By intensity quintile of the
precursor's mean log2 quantity, the changing species are compressed most at low intensity
(module, yeast +0.75 in the lowest quintile to +0.94 in the highest, E. coli −1.56 to
−1.83; PXD071205 alike). Precursors missing from some runs carry much of the error: on the
module, |ε| is 0.161 for human precursors in all 6 runs against 0.312 for those in 3 to 5
(E. coli 0.305 against 0.887). Rows the run identified itself score 0.197 against 0.203 for
all rows (106k against 114k precursors).

**Quantifying the missing runs, rejected.** [`fill.py`](fill.py) gives each reported precursor
a quantity in its unreported runs too, from the run's best pass-2 row (own or transferred) with
the study's 8 ions and the run's factor at the row's apex RT:

| arm | module median \|ε\| (E. coli) | PXD071205 median \|ε\| (E. coli) |
|---|---|---|
| reported rows only (finalize) | 0.2032 (0.413) | 0.1891 (0.389) |
| precursors reported in ≥ 4 runs, filled | 0.2068 (0.413) | 0.1923 (0.390) |
| the same, filled rows with p2_llr ≥ 2 only | 0.2041 (0.413) | 0.1893 (0.389) |
| precursors reported in ≥ 3 runs, filled (p2_llr ≥ 2) | 0.2051 (0.425) | 0.1903 (0.400) |
| every reported precursor, filled | 0.2540 (0.635) at 145k | 0.2341 (0.588) at 187k |

- A quantity from a run that did not identify the precursor is noisier than leaving the run
  out, on every arm and both studies. The missing-run error is a property of the precursors
  that are hard to detect, not of the missing values; the reported set stays as it is.

**Fragment × MS1 weight from the data, still open.** The inverse-variance weight of MS1,
estimated from the runs' deviations of the precursors with both quantities in every run (seed
42), depends on which precursors estimate it: 0.28 / 0.34 (module / PXD071205) over all of
them, 0.42 / 0.45 over the half whose two deviations vary least, 0.15 / 0.15 over the half
whose fragment deviation varies least. Variance does not see MS1's extra compression of the
changing species, which is what limits the weight, so no estimate is adopted.

## 2026-11-30 (4): integration boundaries

Where each run's window sits and how wide it is. Arms on the
per-ion traces of the throwaway build ([`ion_bounds.py`](ion_bounds.py), the study's 8 ions,
normalised as finalize does at c8102612 with [`rt_norm.py`](rt_norm.py)). The width arms
scale a per-precursor half-maximum half-width (the median over its runs) by the factor that
keeps a typical row at the learned ± 2 cycles, so the scale is inferred, not tuned. Median |ε|,
seeds 42 / 1 / 2:

| window | module | PXD071205 | E. coli, module / PXD071205 (seed 42) |
|---|---|---|---|
| stored apex ± 2 (c8102612) | 0.2030 / 0.2020 / 0.2025 | 0.1890 / 0.1895 / 0.1899 | 0.414 / 0.389 |
| apex moved onto the run's 8 best co-eluting ions | 0.2010 / 0.2000 / 0.2004 | 0.1868 / 0.1879 / 0.1872 | 0.413 / 0.386 |
| apex moved onto the study's 8 ions | 0.1995 / 0.1986 / 0.1990 | 0.1864 / 0.1861 / 0.1861 | 0.421 / 0.385 |
| apex moved onto all 12 stored ions | 0.2029 / 0.2019 / 0.2023 | 0.1890 / 0.1895 / 0.1898 | 0.414 / 0.391 |
| consensus width over the runs | 0.1985 / 0.1976 / 0.1979 | 0.1865 / 0.1868 / 0.1866 | 0.425 / 0.401 |
| study's 8 ions: moved apex and consensus width | 0.1963 / 0.1952 / 0.1956 | 0.1851 / 0.1857 / 0.1853 | 0.421 / 0.395 |
| run's 8 ions: moved apex, consensus width from nested areas | 0.1971 / 0.1961 / 0.1964 | 0.1859 / 0.1864 / 0.1863 | 0.422 / 0.396 |

Each run's own width (no consensus) is worse: 0.235 against 0.225 on the module and 0.223
against 0.219 on PXD071205, both at median-level normalisation.

- **Adopted (commit 28029350): the apex moved onto the run's 8 best co-eluting ions.** Pass 2
  knows each ion's co-elution correlation, so it moves the window, within one learned width,
  to the largest summed trace above background of the 8 that co-elute best; no schema change.
  Human and yeast improve on both studies, E. coli holds. Moving onto all 12 ions does nothing:
  the first window already sits on their sum, and the interfered ions are what pull it.
- **Not adopted: consensus widths.** They lower the median |ε| further (to 0.196 and 0.185)
  but only by widening the window of broad peaks: E. coli loses 0.006–0.012 on both studies and
  its ratio compresses (−1.71 to −1.69 on the module), the trade rejected for wider windows
  above. They would also need per-ion areas at several widths in the pass-2 table.

**End to end (commit 28029350, extract and finalize on the same search tables):**

| study | median \|ε\|, seeds 42 / 1 / 2 | human / yeast / E. coli (seed 42) | CV | extract per run | finalize |
|---|---|---|---|---|---|
| module | 0.2010 / 0.1999 / 0.2003 | 0.184 / 0.236 / 0.414 | 0.131 | 5.2–5.8 min, 17.9–19.3 GB | 44–47 min, 45.6–46.5 GB |
| PXD071205 | 0.1868 / 0.1880 / 0.1873 | 0.167 / 0.232 / 0.386 | 0.125 | 4.7–5.6 min, 17.9–19.1 GB | 54–58 min, 42.9–43.3 GB |

- The offline numbers to 1e-4. Every seed of both studies improves by 0.0019–0.0026.
- Official `proteobench` 0.17.6 score of the module, seed 42: **116,058 precursors, median
  |ε| 0.2010** (human 0.1844, yeast 0.2361, E. coli 0.4141), CV 0.131.
- On the precursors both tools quantify (seed 42, [`compare.py`](compare.py)): module andes
  0.1910 against DIA-NN 0.1949 (human 0.176 / 0.184, yeast 0.222 / 0.213, E. coli 0.392 /
  0.340); PXD071205 andes 0.1760 against 0.1690 (0.158 / 0.155, 0.218 / 0.196, 0.357 /
  0.345). Over all precursors PXD071205 is at 0.187 against DIA-NN's 0.182.
- Finalize on PXD071205 took 54–58 min against 47–49 min at c8102612; finalize's code is
  unchanged, and the module's finalize took the same time as before (44–47 min). The
  difference is the nodes: both builds' finalize ran together on one node, seed 42, and took
  51:03 (c8102612) and 50:58 (28029350), with the learned-score and Percolator steps of
  every run within 4 % of each other and the same identifications.

**Where the gap to DIA-NN sits, by intensity (commit 28029350, seed 42).**
[`low_intensity.py`](low_intensity.py) takes the precursors both tools quantify in all 6 runs
(111,161 on PXD071205, 79,089 on the module) and splits each species into quintiles of DIA-NN's
mean log2 quantity. Median log2 A/B ratio, median |ε| and median within-condition CV, andes /
DIA-NN:

| study | species | quintile | log2 A/B | \|ε\| | CV |
|---|---|---|---|---|---|
| PXD071205 | yeast | lowest | +0.84 / +0.79 | 0.315 / 0.278 | 0.232 / 0.214 |
| PXD071205 | yeast | 2nd | +0.92 / +0.92 | 0.249 / 0.203 | 0.182 / 0.172 |
| PXD071205 | yeast | highest | +0.94 / +0.95 | 0.100 / 0.102 | 0.058 / 0.073 |
| PXD071205 | E. coli | 2nd | −1.75 / −1.71 | 0.385 / 0.323 | 0.183 / 0.171 |
| PXD071205 | human | lowest | −0.02 / −0.04 | 0.247 / 0.216 | 0.210 / 0.198 |
| PXD071205 | human | highest | −0.02 / +0.00 | 0.076 / 0.087 | 0.054 / 0.069 |
| module | yeast | 2nd | +0.87 / +0.97 | 0.261 / 0.241 | 0.191 / 0.210 |
| module | yeast | 3rd | +0.92 / +1.05 | 0.189 / 0.196 | 0.144 / 0.157 |
| module | E. coli | 2nd | −1.78 / −1.83 | 0.367 / 0.287 | 0.201 / 0.213 |
| module | human | highest | −0.01 / +0.04 | 0.076 / 0.093 | 0.050 / 0.062 |

- **PXD071205: dispersion, not compression.** In the two lowest quintiles the median ratios
  of the two tools agree (andes's yeast is even less compressed in the lowest), but andes's
  ratios scatter more: |ε| is 0.02–0.06 higher for every species (E. coli in the lowest
  quintile is the exception, 0.504 against 0.496). Its replicate CV is higher there too, by
  0.004–0.029. In the top two quintiles andes is the more precise tool (CV 0.058 against 0.073
  for yeast) and as accurate or more.
- **Module: yeast compression at mid intensity.** andes's CV is lower than DIA-NN's in every
  quintile, and |ε| is within 0.02 except E. coli in the 2nd to 4th quintiles (0.03–0.08
  higher). The yeast ratio is 0.10–0.13 more compressed in the 2nd to 4th quintiles, where
  DIA-NN reaches +0.97 to +1.05.
- Within a quintile, the two tools rank the precursors' intensities alike only at the top
  (Spearman 0.72–0.81); below it 0.20–0.44. The two quantities are built from different ions,
  so an andes rule cannot be checked against DIA-NN precursor by precursor at low intensity.
- So the next step for PXD071205 is precision at low signal, not a correction for
  compression; for the module it is interference on mid-intensity yeast precursors. Both point
  to removing what co-elutes inside the window (joint deconvolution), which this branch does
  not do.

## 2026-11-30 (5): what the remaining error is, and five more estimators

**Repeated error against replicate noise** ([`error_parts.py`](error_parts.py), commit 28029350,
seed 42, the precursors both tools quantify in all 6 runs). Replicate k of A is paired with
replicate k of B. The covariance of two pairs' log2 ratio errors over precursors is the error
every pair repeats: precursor-specific, so more replicates do not remove it. Its standard
deviation, andes / DIA-NN, all intensities:

| study | human | yeast | E. coli | one-pair noise, human |
|---|---|---|---|---|
| PXD071205 | 0.189 / 0.150 | 0.243 / 0.172 | 0.483 / 0.284 | 0.421 / 0.351 |
| module | 0.249 / 0.232 | 0.250 / 0.220 | 0.439 / 0.304 | 0.430 / 0.434 |

- The gap to DIA-NN is mostly the repeated part, largest for E. coli: what a co-eluting
  peptide adds to an ion is the same in every replicate of a condition but differs between
  conditions when it comes from a species whose amount changes. PXD071205 also has more
  replicate noise than DIA-NN.

**Five estimators against it, all rejected** (seed 42, finalize's normalisation with
[`rt_norm.py`](rt_norm.py) unless marked; median |ε| and human / yeast / E. coli, CV):

| arm | module | PXD071205 |
|---|---|---|
| finalize (study's 8 ions, re-centred window) | 0.2007 (0.184 / 0.236 / 0.415), 0.131 | 0.1868 (0.168 / 0.232 / 0.386), 0.125 |
| the 7 best co-eluting ions | 0.2037 (0.188 / 0.235 / 0.406), 0.134 | 0.1889 (0.171 / 0.232 / 0.371), 0.128 |
| less the ion that moves the profile most ([`ion_consensus.py`](ion_consensus.py)) | 0.2299 (0.215 / 0.254 / 0.367), 0.162 | 0.2096 (0.194 / 0.243 / 0.333), 0.152 |
| less ions moving it 3 × the median | 0.2259 (0.210 / 0.254 / 0.389), 0.155 | 0.2077 (0.190 / 0.246 / 0.342), 0.147 |
| finalize^(3/4) × (less the most moving ion)^(1/4) | 0.2021 (0.186 / 0.232 / 0.392), 0.134 | 0.1873 (0.169 / 0.228 / 0.368), 0.128 |
| matched filter over ± 3 / 6 ([`ion_mf.py`](ion_mf.py)) | 0.2082 / 0.2053 | 0.2325 / 0.2307 |
| Gaussian through the 3 apex cycles, median-level norm. | 0.2492 (finalize 0.2230) | 0.2263 (finalize 0.2163) |
| per-cycle cap at the other ions' prediction + 2 noise SD | 0.3051 (E. coli 0.614) | 0.2760 (E. coli 0.477) |

- **Removing an interfered ion works on the changing species and costs the rest more.**
  Dropping the ion whose share of the precursor changes most between runs takes E. coli on
  PXD071205 from 0.386 to 0.333 (DIA-NN 0.384) and its ratio from −1.72 to −1.86, but the CV
  rises from 0.125 to 0.152: the dropped ion is usually a strong one and carries signal. The
  human majority sets the median, so every arm of this family loses.
- **The window sum is the most precise estimator at this sampling.** Weighting cycles by the
  precursor's mean profile, or fitting a Gaussian, is noisier: the summed profile's median
  half-maximum half-width is 0.9 cycles on the module and 0.7 on PXD071205, so a peak has 1–2
  cycles above half maximum, and a box over ± 2 captures the area wherever the cycles fall on
  the peak. Matched-filter weights lean on those 1–2 cycles.
- **A noise-aware cap behaves like the plain cap rejected above** (biased low where the analyte
  is scarce: module yeast +1.10, E. coli −2.18). The likely reason is that most cycles
  outside an Astral peak hold no signal, so the MAD noise estimate is near 0.

**Fragment × MS1 on this build: the one remaining lever that holds on both studies** (rt_norm
arm `geoP`: fragment^(1−w) × MS1^w for precursors with an MS1 quantity in every reported run, 79 %
and 81 % of rows; seed 42):

| w | module | PXD071205 |
|---|---|---|
| 0 (finalize) | 0.2007 (0.184 / 0.236 / 0.415), CV 0.131 | 0.1868 (0.168 / 0.232 / 0.386), CV 0.125 |
| 0.15 | **0.1925** (0.175 / 0.230 / 0.422), CV 0.119 | **0.1790** (0.158 / 0.228 / 0.402), CV 0.113 |
| 0.25 | 0.1928 (0.174 / 0.233 / 0.447), CV 0.114 | 0.1813 (0.159 / 0.238 / 0.433), CV 0.109 |
| 0.35 | 0.1971 (0.177 / 0.242 / 0.477), CV 0.113 | 0.1867 (0.163 / 0.254 / 0.469), CV 0.106 |

- w = 0.15 lowers the median |ε| by 4 % on both studies and puts PXD071205 below DIA-NN's 0.182,
  with human and yeast better and E. coli worse by 0.007 / 0.016.
- The weight is not inferred yet. The variance-optimal weight with the two quantities'
  covariance, from replicate noise only (within condition, labels used) or from all runs, is
  0.29–0.39 on both studies: MS1 is noisier but its noise is only weakly correlated with the
  fragment's (0.09–0.18 within condition). Variance does not see that MS1 compresses the
  changing species more (E. coli −1.65 at w = 0.25), which is what makes the accuracy optimum
  lower. A rule needs either MS1 quantities that compress less (its own interference handling)
  or an estimate of each quantity's compression.
- **Taking MS1 above its background, as the fragments are, does not give that rule** (branch
  `exp/ms1-bg`, 4f5eed9b: mono and M+1 areas above the background of the extended window,
  re-extracted, swapped into the seed-42 finalize table). MS1 alone compresses less but is
  noisier, and the combination gets slightly worse:

  | MS1 quantity | module | PXD071205 |
  |---|---|---|
  | raw, MS1 alone | 0.2815, CV 0.144, log2 Y/E 0.910 / −1.552 | 0.2909, CV 0.132, 0.841 / −1.462 |
  | above background, MS1 alone | 0.2999, CV 0.159, 0.948 / −1.655 | 0.2945, CV 0.149, 0.909 / −1.578 |
  | raw, w = 0.15 / 0.25 | 0.1925 / 0.1928 | 0.1790 / 0.1813 |
  | above background, w = 0.15 / 0.25 | 0.1940 / 0.1960 | 0.1804 / 0.1832 |

  The variance-optimal weight with the background-subtracted MS1 is 0.23–0.35 (no, 1 % and 5 %
  winsorising), so variance still points above the accuracy optimum. Not adopted.
- **A label-free weight that counts MS1's repeated error lands at 0.26–0.28 and trades the
  changing species for precision** (`ms1_weight.py`). Splitting the runs into the two groups
  of three with the highest within-group correlation recovers A and B on both studies without
  labels. Within-group deviations give the noise; total minus noise gives the signal. MS1
  compresses little relative to the fragment in that signal (S_FM / S_FF 0.94 module, 0.80
  PXD071205), but it carries error that repeats within a group and is not in the fragment
  (S_MM − S_FM² / S_FF = 0.035 and 0.053, seed 42). Adding it to the noise gives w = 0.26 on
  the module and 0.28 on PXD071205, on every seed:

  | study, seeds 42 / 1 / 2 | fragment (finalize) | fragment × MS1 at the inferred w |
  |---|---|---|
  | module median \|ε\| | 0.2007 / 0.2000 / 0.2003 | 0.1931 / 0.1927 / 0.1926 |
  | module E. coli, CV | 0.413–0.415, 0.130–0.131 | 0.449–0.451, 0.113–0.114 |
  | PXD071205 median \|ε\| | 0.1868 / 0.1879 / 0.1877 | 0.1826 / 0.1829 / 0.1829 |
  | PXD071205 yeast, E. coli, CV | 0.232–0.233, 0.385–0.386, 0.125–0.126 | 0.243–0.244, 0.446–0.449, 0.108 |

  The median falls 3.7 % on the module and 2.5 % on PXD071205 because human, most of the rows,
  gets more precise. E. coli gets worse by 0.036 and 0.060–0.065 and more compressed (log2 −1.70 to
  −1.65 on the module, −1.72 to −1.64 on PXD071205). Not adopted: this is the trade the wider
  windows above were rejected for, at a larger E. coli cost. The weight that minimises error on
  the fragment's scale cannot see the fragment's own compression against the true ratio, which
  is what puts the accuracy optimum lower.
- **No consistency criterion picks the accuracy optimum** (`ms1_snr.py`). The between-group to within-group
  variance ratio of the mix (same groups, no labels) peaks at w = 0.30 on the module (5.41 against
  4.29 at w = 0) and 0.35 on PXD071205 (4.65 against 3.68), seed 42: MS1's error that repeats
  within a condition counts as signal.

**A cross-run model of each ion with a constant interference term confirms the mechanism but
costs more noise than it removes** (`ion_offset.py`, 3 seeds, finalize normalisation). Over a
precursor's runs, ion i's area is fitted as P[r] s[i] + b[i], b[i] ≥ 0 the signal of another
analyte the ion carries in every run:

| arm, seeds 42 / 1 / 2 (range) | module median \|ε\| | H / Y / E | log2 Y / E | CV | PXD071205 median \|ε\| | H / Y / E | log2 Y / E | CV |
|---|---|---|---|---|---|---|---|---|
| finalize (xcorr8) | 0.2000–0.2007 | 0.184 / 0.236 / 0.413–0.415 | 0.88 / −1.70 | 0.130–0.131 | 0.1868–0.1879 | 0.168 / 0.232–0.233 / 0.385–0.386 | 0.90 / −1.72 | 0.125–0.126 |
| areas less b | 0.2947–0.2958 | 0.275–0.276 / 0.340–0.343 / 0.440–0.447 | 1.11 / −2.02 | 0.184–0.185 | 0.2748–0.2749 | 0.253 / 0.307–0.308 / 0.504–0.507 | 1.03 / −2.16 | 0.176 |
| less b / 2 | 0.2302–0.2310 | 0.218–0.219 / 0.250–0.251 / 0.381–0.384 | 0.98 / −1.84 | 0.151–0.152 | 0.2143–0.2145 | 0.198 / 0.245–0.247 / 0.366–0.367 | 0.96 / −1.92 | 0.146 |
| b shrunk, study prior | 0.2426–0.2433 | 0.222–0.223 / 0.286–0.287 / 0.427–0.434 | 1.02 / −1.92 | 0.155 | 0.2253–0.2255 | 0.202 / 0.279–0.280 / 0.422–0.426 | 0.99 / −1.96 | 0.146 |
| b shrunk, precursor's own ions | 0.2328–0.2341 | 0.222–0.223 / 0.247–0.249 / 0.384–0.385 | 0.94 / −1.76 | 0.153 | 0.2155–0.2157 | 0.200–0.201 / 0.247–0.248 / 0.354–0.357 | 0.91 / −1.86 | 0.145 |
| P sum(s), b = 0 | 0.2225–0.2238 | 0.205–0.206 / 0.257–0.259 / 0.406–0.411 | 0.91 / −1.79 | 0.146–0.147 | 0.2056–0.2061 | 0.185–0.186 / 0.254 / 0.395–0.397 | 0.92 / −1.79 | 0.135–0.136 |

- Removing b takes the module's ratios to the expected 1 / −2. That does not show that the
  compression is additive interference: the model does not identify b (review). For any c,
  P + c and b − c s fit the same areas, and the fold change depends on c (P = (1, 2, 3),
  s = (1, 2), b = (1, 2) and P = (2, 3, 4), b = 0 give the same areas, fold changes 3 and 2).
  The bound b ≤ the ion's smallest area does not remove that freedom. The fit's start (P at the
  summed areas, b = 0) picks one solution, so the b of each arm is a convention, not a
  measurement. Only the differences of b / s between the ions of one precursor are identified.
- Every estimate of b, shrunk by its sampling variance or not, adds noise to the human
  precursors (|ε| 0.184 to 0.22). The best arm improves E. coli by 0.03 on both studies and
  loses 0.033 and 0.028 on the median. The study prior (τ² 0.33 module, 0.20 PXD071205) is
  smaller than the median sampling variance of an intercept (0.64 and 0.44); that variance is
  conditional on the fitted P and does not measure the translation freedom above.
- An interference estimate has to come from evidence inside a run, or from an external anchor
  (a fragment known to be clean, a known abundance ratio). The b of the cross-run fit is a
  relative offset under the fit's convention, not interference ground truth, so the diagnostics
  below test whether stored features predict that offset, not whether they predict
  interference.
- **The per-ion evidence the pass-2 table stores barely predicts those offsets**
  (`ion_interf_diag.py`, seed 42). On the ions whose b has a small sampling variance given the
  fitted P (below τ²: 27.6 % and 27.0 % of ions), the Spearman correlation with b / mean area is −0.05 and
  −0.14 for the median co-elution correlation (PXD071205 quintile means 0.45 to 0.21), +0.01 and
  −0.06 for its minimum, −0.02 and 0.00 for the background fraction, +0.05 and 0.00 for the
  predicted-intensity rank, and +0.07 and +0.10 for the cross-run share deviation. The offsets
  are biased up as well: their median is 0.33 and 0.24, and noise in P flattens the fitted
  slope, which raises the intercept (the overshoot of "areas less b" on PXD071205, log2 E
  −2.16). A learned interference model needs richer per-ion evidence (fragments shared with
  co-eluting precursors, the ion's trace against the precursor's consensus shape in each run)
  and labels with an external anchor.
- **Per-run trace features do not predict them either** (`ion_interf_trace.py`, the trace tables
  of the throwaway build, module, seed 42; on PXD071205 the trace tables join only 239 ions to
  that finalize table, so it is not scored). On the 27.3 % of ions with a small sampling variance of b, the
  Spearman correlation with b / mean area is +0.04 for the ion's signal above the other 7 ions'
  profile (apex ± 4), −0.02 for its signal outside the apex ± 2 relative to theirs, and +0.07
  for 1 − its correlation with their trace. These three features track the stored co-elution
  correlation (rank correlation 0.84–0.95 for two of them), so the stored correlation already
  holds what the traces say about shape. A likely reason that none of them predicts b is that
  interference large enough to matter comes from an analyte that co-elutes closely, so its trace
  looks like the precursor's.
  What is left is evidence from other analytes (fragments shared with co-eluting precursors),
  which is the joint-deconvolution route.

## 2026-12-01 (6): fragments shared with co-eluting precursors

A lite joint deconvolution ([`ion_share.py`](ion_share.py)). In a run, ion i of a reported
precursor p is shared when another reported precursor q of the same isolation window, whose
quantity window overlaps p's in retention time, has an ion within twice the fragment trace
tolerance of i (2 × 7 ppm: the two extraction windows overlap). The trace of i then holds q's
signal too. The own share of a shared ion is p's expected part of its area: p's scale (summed
area over summed predicted intensity of its unshared ions) times i's predicted intensity, against
each partner's scale times its matching ion's predicted intensity times the fraction of the
partner's window that overlaps p's.

- 11.1–11.2 % of the reported ions are shared on the module, 12.2–12.3 % on PXD071205; 51 % of
  the precursors have a shared ion among their 8. The own share of a shared ion has median
  0.47 (quartiles 0.14 / 0.82) on the module and 0.46 (0.12 / 0.83) on PXD071205: a quarter of
  them are mostly the partner's signal.

Arms, seeds 42 / 1 / 2 (range), finalize's normalisation ([`rt_norm.py`](rt_norm.py)); the ion
m/z and windows came from a sidecar of the throwaway branch `exp/ion-share` (now in the pass-2
table, schema 1.4):

| arm | module median \|ε\| | H / Y / E | log2 Y / E | CV | PXD071205 median \|ε\| | H / Y / E | log2 Y / E | CV |
|---|---|---|---|---|---|---|---|---|
| xcorr8 (finalize before) | 0.2000–0.2007 | 0.184 / 0.235–0.236 / 0.413–0.415 | 0.88 / −1.70 | 0.130–0.131 | 0.1868–0.1879 | 0.168 / 0.232–0.233 / 0.385–0.386 | 0.90 / −1.72 | 0.125–0.126 |
| excl: never-shared ions first | 0.2008–0.2014 | 0.188 / 0.224–0.225 / 0.351–0.355 | 0.91 / −1.79 | 0.137–0.138 | 0.1875–0.1883 | 0.172–0.173 / 0.220–0.221 / 0.332–0.333 | 0.93 / −1.80 | 0.132 |
| exclall: only never-shared ions | 0.2017–0.2022 | 0.189 / 0.225–0.226 / 0.352–0.355 | 0.91 / −1.79 | 0.138–0.139 | 0.1886–0.1892 | 0.173–0.174 / 0.220–0.222 / 0.330–0.331 | 0.93 / −1.81 | 0.133–0.134 |
| alloc: shared areas split by own share | 0.2009–0.2019 | 0.188–0.189 / 0.224–0.225 / 0.348–0.353 | 0.91 / −1.79 | 0.137 | 0.1878–0.1880 | 0.172 / 0.221–0.222 / 0.326–0.332 | 0.93 / −1.81 | 0.132 |
| **exclmaj: ions with median own share < 1/2 last** | **0.1983–0.1990** | 0.184–0.185 / 0.223–0.224 / 0.373–0.376 | 0.90 / −1.75 | 0.134 | **0.1859–0.1862** | 0.169–0.170 / 0.220–0.221 / 0.344–0.347 | 0.92 / −1.77 | 0.129 |
| exclmaj, then alloc | 0.1994–0.2001 | 0.187 / 0.222–0.223 / 0.351–0.354 | 0.91 / −1.78 | 0.136 | 0.1865–0.1869 | 0.171–0.172 / 0.219–0.220 / 0.327–0.332 | 0.93 / −1.80 | 0.131 |

- Every arm lowers yeast and E. coli error and compresses less: interference from co-eluting
  precursors is part of the repeated error of section (5). Dropping every shared ion costs
  human precision (the replacements co-elute less well), so the median stays flat. Ranking
  last only the ions that are mostly another precursor's signal keeps most of the E. coli gain
  (−0.04 of the −0.06) and lowers the median on all six study × seed pairs. The one-half cut
  is the majority of the expected area, not a tuned value.
- With the fragment × MS1 mix of section (5) (w = 0.15, not adopted), excl gives 0.1915–0.1925
  and 0.1794–0.1798, no better than the mix alone (0.1925 and 0.1790, seed 42).

**Adopted: exclmaj (7f27f44b).** Pass 2 stores each ion's m/z and predicted intensity and
each row's window index and quantity-window RT range (schema 1.4); finalize computes the own
shares per run over the reported rows and ranks those ions last. End to end on a new extract,
seeds 42 / 1 / 2:

| study | before (28029350) | 7f27f44b | E. coli \|ε\| | log2 Y / E | CV |
|---|---|---|---|---|---|
| module | 0.2010 / 0.1999 / 0.2003 | 0.1991 / 0.1983 / 0.1988 | 0.3755 / 0.3703 / 0.3721 | 0.90 / −1.75 | 0.134 |
| PXD071205 | 0.1868 / 0.1880 / 0.1873 | 0.1859 / 0.1865 / 0.1862 | 0.3470 / 0.3444 / 0.3454 | 0.92 / −1.77 | 0.129–0.130 |

- Finalize's quantities equal the harness's exclmaj arm on every row (689,018 of 689,018 on
  the module, 925,772 of 925,772 on PXD071205, seed 42), and xcorr8 on the new extract scores
  as before (0.2007, 0.1868), so the extract is otherwise unchanged.
- Official `proteobench` 0.17.6 score, seed 42: 116,056 precursors, median |ε| 0.1991 (human
  0.1855, yeast 0.2242, E. coli 0.3755), CV 0.134.
- On the precursors both tools quantify ([`compare.py`](compare.py), seed 42): module 0.189
  for andes against 0.195 for DIA-NN (E. coli 0.351 against 0.340), PXD071205 0.175 against
  0.169 (E. coli 0.322 against 0.345). On all its precursors andes measures 0.185 on PXD071205
  against DIA-NN's 0.182.
- The ion choice changed for 42,751–43,190 precursors on the module and 55,552–55,699 on
  PXD071205 (finalize log).
- Cost: extract 4.5–5.7 min and 18.1–19.5 GB per run. Finalize took 44–45 min on the module
  and 47–48 min on PXD071205, at a peak RSS of 47.6–48.5 GB and 44.2–44.9 GB (42.9–46.5 GB
  over both studies before).
- **A joint fit does not help** (`ion_share.py` arms jexcl, jnnls, jnnls_x8, on the 7f27f44b
  extract, seeds 42 / 1 / 2). Rows that share ions form groups (median 3–4 rows, at most 584;
  groups above 400 rows, 0–4 per run, keep the pairwise estimate). Per group, non-negative
  scales of all its precursors are fitted to every ion's area against the predicted
  intensities and RT overlaps (relative residuals, scipy `nnls`), and the own shares follow
  from them.

  | arm | module median \|ε\| | E. coli | CV | PXD071205 median \|ε\| | E. coli | CV |
  |---|---|---|---|---|---|---|
  | exclmaj (adopted) | 0.1983–0.1990 | 0.373–0.376 | 0.134 | 0.1859–0.1862 | 0.344–0.347 | 0.129 |
  | jexcl: exclmaj with joint own shares | 0.1990–0.1999 | 0.377–0.380 | 0.133–0.134 | 0.1862–0.1864 | 0.347–0.348 | 0.129 |
  | jnnls: exclmaj, shared areas split by joint shares | 0.2030–0.2033 | 0.357–0.360 | 0.138–0.139 | 0.1907–0.1909 | 0.336–0.339 | 0.134 |
  | jnnls_x8: xcorr8, shared areas split by joint shares | 0.2055–0.2060 | 0.366–0.369 | 0.139–0.140 | 0.1926–0.1933 | 0.340–0.343 | 0.135 |

  The joint shares choose ions slightly worse than the pairwise ones, and splitting areas
  costs human precision (|ε| +0.005) for a smaller E. coli gain, as alloc did. Not adopted.
  Interference from precursors that are not reported cannot be fitted from the stored areas;
  it needs the traces (a mixture over each window's spectra, as the identification-only
  model of `wip/dia-joint`).

## 2026-12-01 (7): a mixture of each window's raw peaks

Section (6) splits ions only between reported precursors and only from their stored areas.
Here pass 2 fits, per isolation window, a mixture over the raw peaks
([`mixture.rs`](../../../../crates/andes/src/bin/andes/dia/pass2/mixture.rs)). The idea of
separating co-fragmented precursors by a non-negative linear fit of their predicted spectra to
the observed peaks is Specter's (Peckner et al., Nat. Methods 2018,
[doi:10.1038/nmeth.4643](https://doi.org/10.1038/nmeth.4643)); here the fit spans each row's
elution profile. Each candidate
row predicts its amplitude × its ions' predicted intensities × a Gaussian elution profile of
the run's learned width at the centre of its quantity window. Every peak an ion meets in a
cycle is one observation, shared by every candidate whose ion meets the same peak; an ion with
no peak is an observation of 0. The amplitudes are the non-negative least-squares fit
(coordinate descent, 11.9–14.7 sweeps per window on average over the 12 runs, 2.86–3.33 million
target rows per run). A row's deconvolved area of an ion
sums its intensity above background times the row's share of each peak; the ion's own share is
that over its plain area, at most 1.

The experiment ran on the throwaway branch `exp/ion-mix` (7b6934e6, a sidecar of the deconvolved
areas) with [`ion_mix.py`](ion_mix.py), on three candidate sets: every target (`tgt`), the
confident and transferred targets (`conf`; every other target fitted alone) and every row with
decoys (`all`). Arms, seeds 42 / 1 / 2 (range), finalize's normalisation
([`rt_norm.py`](rt_norm.py)):

| arm | module median \|ε\| | H / E | CV | PXD071205 median \|ε\| | H / E | CV |
|---|---|---|---|---|---|---|
| exclmaj (section 6) | 0.1983–0.1990 | 0.184–0.185 / 0.373–0.376 | 0.134 | 0.1859–0.1862 | 0.169–0.170 / 0.344–0.347 | 0.129 |
| conf_area: exclmaj's ions, deconvolved areas | 0.2082–0.2091 | 0.196–0.197 / 0.346–0.349 | 0.146–0.147 | 0.1942–0.1943 | 0.180 / 0.326–0.329 | 0.141 |
| tgt_area | 0.2200–0.2210 | 0.208–0.209 / 0.350–0.352 | 0.154–0.155 | 0.2038–0.2042 | 0.190 / 0.316–0.321 | 0.147 |
| all_area | 0.2381–0.2397 | 0.226–0.228 / 0.376–0.383 | 0.167–0.168 | 0.2197–0.2202 | 0.205–0.206 / 0.333–0.334 | 0.158 |
| conf_amp: the fitted amplitude | 0.2244–0.2253 | 0.210 / 0.381–0.386 | 0.156–0.157 | 0.2242–0.2249 | 0.208–0.209 / 0.350–0.352 | 0.157 |
| conf_sel: exclmaj ranking by the mixture's share | 0.1993–0.1999 | 0.186 / 0.364–0.370 | 0.135 | 0.1859–0.1863 | 0.170 / 0.337–0.340 | 0.130 |
| tgt_med: exclmaj, areas × median share over the runs | 0.1981–0.1990 | 0.186 / 0.345–0.348 | 0.136–0.137 | 0.1855–0.1860 | 0.170–0.171 / 0.323–0.327 | 0.132 |
| **conf_med** | **0.1977–0.1984** | 0.185–0.186 / 0.356–0.359 | 0.135 | **0.1853–0.1858** | 0.170 / 0.336–0.338 | 0.130 |
| all_med | 0.1997–0.2007 | 0.188–0.189 / 0.334–0.337 | 0.139 | 0.1862–0.1868 | 0.171–0.172 / 0.316–0.320 | 0.133 |

- Deconvolved areas and the amplitude move the ratios toward the truth (E. coli log2 −1.89 to
  −1.95 with tgt_area and all_area, against −1.75 to −1.77) but cost human precision (+0.01 to
  +0.08 over the area and amplitude arms of the three sets): the per-run fit is noisy. The median
  share over the runs keeps part of the bias correction without the per-run noise.
- The more rows the fit holds, the more it corrects E. coli and the more it costs human: `all`
  (decoys included) is worst on the median, `tgt` is flat on the module, `conf` lowers the median
  on all six study × seed pairs (−0.0006 / −0.0006 / −0.0007 on the module, −0.0006 / −0.0003 /
  −0.0005 on PXD071205), with E. coli −0.016 to −0.017 and −0.008 to −0.009, human +0.0001 to
  +0.0006 and CV +0.0007 to +0.0011.

**Adopted: conf_med (482eb3e8).** Pass 2 fits the `conf` mixture and stores each ion's own
share (`quant_ion_own`, pass-2 schema 1.5); finalize scales each chosen ion's area by its median
share over the precursor's reported runs. End to end on a new extract, seeds 42 / 1 / 2:

| study | before (7f27f44b) | 482eb3e8 | E. coli \|ε\| | log2 Y / E | CV |
|---|---|---|---|---|---|
| module | 0.1991 / 0.1983 / 0.1988 | 0.1985 / 0.1978 / 0.1980 | 0.3590 / 0.3560 / 0.3569 | 0.91 / −1.76 | 0.135 |
| PXD071205 | 0.1859 / 0.1865 / 0.1862 | 0.1852 / 0.1853 / 0.1854 | 0.3386 / 0.3350 / 0.3371 | 0.92–0.93 / −1.78 | 0.130 |

- Finalize's quantities equal the harness's conf_med arm on every row with a quantity, on all
  six study × seed pairs (689,013 of 689,013 on the module and 925,766 of 925,766 on PXD071205
  for seed 42; largest relative difference 5.1e-7).
- Official `proteobench` 0.17.6 score, seed 42: 116,055 precursors, median |ε| 0.1985 (human
  0.1855, yeast 0.2202, E. coli 0.3590), CV 0.135.
- On the precursors both tools quantify ([`compare.py`](compare.py), seed 42): module 0.189
  for andes against 0.195 for DIA-NN (E. coli 0.340 against 0.340), PXD071205 0.174 against
  0.169 (E. coli 0.316 against 0.345). On all its precursors andes measures 0.184 on PXD071205
  against DIA-NN's 0.182.
- Cost: extract 5.1–5.6 min and 20.3–20.6 GB per run on the module (19.3–19.5 GB at
  7f27f44b), 4.8–5.1 min and 19.0–19.3 GB on PXD071205 (18.1–18.4 GB). Finalize took 46.6–48.4
  min on the module and 48.7–51.6 min on PXD071205, at a peak RSS of 47.8–48.9 GB and 45.9–46.2 GB.
- **Fix (3a27809c, review).** Two ions of one row can meet the same peak (the top ions are not
  deduplicated by m/z, and each looks up its peak in its own 7 ppm window). The coordinate
  descent treated them as two equations, which loses the cross term of the row's summed
  coefficient, so it did not reach the least-squares amplitudes. The fit now has one equation
  per peak. On a new extract it changes the quantity of 2,380 of 689,013 rows on the module and
  3,160 of 925,766 on PXD071205 (seed 42, relative change > 1e-4). Median |ε| 0.1985 / 0.1977 /
  0.1979 and 0.1851 / 0.1853 / 0.1853 (E. coli 0.3589 / 0.3562 / 0.3569 and 0.3385 / 0.3346 /
  0.3366); the official score is unchanged (116,055 precursors, 0.1985, E. coli 0.3589, CV
  0.135). Sweeps per window 11.8–14.7, extract 4.6–5.5 min at 19.2–20.6 GB, finalize
  43.5–45.7 min (module) and 47.4–48.7 min (PXD071205) at 48.0–49.4 GB and 46.1–46.3 GB.

## 2026-12-01 (8): where the remaining error comes from

[`error_budget.py`](error_budget.py) splits each tool's error e (log2 A/B less the expected
ratio, precursors in ≥ 3 runs) by species, intensity fifth and runs quantified: the median of e
(bias: compression, or a normalisation offset for human), and on the precursors with all 6 runs
its robust spread (1.4826 × MAD) into replicate noise (from the within-condition variances) and
a repeated part that the replicates share. 482eb3e8, seed 42 (on 3a27809c the
medians of the table move by at most 0.0003), against DIA-NN 2.5.0 on the
precursors both quantify (102,670 on the module, 138,908 on PXD071205); the intensity fifths are
each tool's own:

| | module andes | module DIA-NN | PXD071205 andes | PXD071205 DIA-NN |
|---|---|---|---|---|
| median \|ε\| | 0.1875 | 0.1925 | 0.1735 | 0.1673 |
| without any species × intensity bias | 0.1847 | 0.1883 | 0.1717 | 0.1622 |
| bias Y / E | −0.084 / +0.218 | −0.018 / +0.245 | −0.064 / +0.197 | −0.098 / +0.310 |
| human, 6 runs: spread / noise / repeated | 0.234 / 0.178 / 0.151 | 0.254 / 0.207 / 0.147 | 0.214 / 0.171 / 0.129 | 0.217 / 0.179 / 0.123 |
| human, 6 runs: noisy tail (variance > 4 × median) | 17.8 % | 15.5 % | 18.2 % | 11.9 % |
| lowest intensity fifth \|ε\| | 0.4222 | 0.3598 | 0.3845 | 0.2919 |
| lowest fifth, human noise / repeated | 0.434 / 0.356 | 0.411 / 0.189 | 0.423 / 0.291 | 0.308 / 0.165 |
| highest fifth \|ε\| | 0.0855 | 0.1039 | 0.0825 | 0.0988 |
| without the wild run of a condition | 0.1858 | 0.1957 | 0.1719 | 0.1690 |

- Bias is a small part of the median: removing every species × intensity bias would lower it by
  0.002–0.003 for andes. It decides the E. coli and yeast errors, where andes is already less
  compressed for E. coli than DIA-NN on both studies.
- On the precursors with all 6 runs, andes's typical spread equals DIA-NN's (human 0.214 against
  0.217 on PXD071205). The PXD071205 gap is the lowest two intensity fifths, where andes has both
  more replicate noise and about 1.8 times the repeated error. andes is better in the highest two.
- andes has a heavier tail of single wild runs. A wild run is one more than 1 log2 from the mean
  of its condition's other two runs while those agree within 0.5. Dropping it, a label-free rule
  that uses only the replicates, lowers andes's median and raises DIA-NN's.
- **A wild run often integrated another peak** ([`outlier_runs.py`](outlier_runs.py), all
  of andes's precursors). Wild runs are 6.1 % and 5.8 % of the conditions with 3 runs; 70 % and
  68 % of them are below their mates. The centre of their quantity window lies more than half a
  window from the precursor's median centre over its runs (after each run's RT drift) in 41.8 %
  and 36.6 % of them, against 13.9 % and 12.4 % of their mates and 6.9 % and 5.1 % of all rows.
  Their ions barely co-elute (median correlation 0.00 and 0.01, all rows 0.41 and 0.59), and
  the MS1 quantity hardly moves (median −0.19 and −0.07 log2 against −1.38 for the fragments),
  so MS1 sees the precursor at its usual level. Transferred rows are not over-represented (15.6 %
  and 19.1 %, mates 14.0 % and 18.6 %).
- Transfers are not the low-intensity problem: within an intensity fifth, precursors with
  transferred rows score like the others in the lowest two fifths (PXD071205 0.408 / 0.391 /
  0.407 for none / some / at least half) and worse only higher up, where they are few.
- When the fragment and MS1 ratios disagree (top quartile, gap > 0.7 log2), the fragment ratio
  is right far more often (median |ε| 0.37 and 0.35 against 0.96 and 1.00 for MS1).

## 2026-12-01 (9): three routes at the remaining error

Section 8 left three places where andes loses to DIA-NN: low-intensity precision, single wild
runs that integrated another peak, and compression from precursors missing in some runs. Each
was tried offline on the pass-2 tables of 3a27809c (`iq12` build), scored by finalize's
normalisation (`rt_norm.py`, median |ε| of precursors in ≥ 3 of 6 runs). Two more PXD071205
studies were added as held-out sets: `TE_5min_50ng` (te5) and `DI_15min_250pg` (di15, 250 pg).

### The layer on new studies

On te5 and di15 the quantities of this PR against the quantities of `main` (same search and
extract, finalize seeds 42 / 1 / 2):

| study | main | this PR | DIA-NN 2.5.0 (own run) |
|---|---|---|---|
| te5, 89,796–89,853 precursors | 0.1956 / 0.1955 / 0.1956 | 0.1645 / 0.1650 / 0.1648 | 0.1696 (104k) |
| di15, 16,110–16,256 precursors | 0.2248 / 0.2233 / 0.2249 | 0.1945 / 0.1916 / 0.1941 | 0.1708 (25k) |

On the precursors both tools quantify (`error_budget.py`, seed 42), andes measures 0.1571
against DIA-NN's 0.1511 on te5 (83,251) and 0.1890 against 0.1375 on di15 (15,581). On di15,
DIA-NN quantifies 14,214 of the shared precursors in all 6 runs and andes 9,650.

### Route 1: low-intensity precision (rejected)

[`quant_lab.py`](quant_lab.py) re-weights the chosen ions by their signal over background
(inverse variance, `ivw8` / `ivw12` / `ivwall`), only where the ions hold less signal than
background (`adapt12` / `adaptall`), or keeps only ions above zero in every reported run
(`cmp8` / `cmp12`). Background is rarely measured where it matters: on PXD071205 A_REP1 the
lowest intensity fifth has a background above zero for 9.1 % of its ions and no area for
59.7 % (highest fifth: 21.4 % and 38.5 %).

| arm | module s42 / s1 / s2 | PXD071205 TE 15 min s42 / s1 / s2 |
|---|---|---|
| base | 0.1985 / 0.1977 / 0.1978 | 0.1853 / 0.1857 / 0.1852 |
| adapt12 | 0.1982 / 0.1975 / 0.1977 | 0.1849 / 0.1855 / 0.1851 |
| adaptall | 0.1982 / 0.1974 / 0.1976 | 0.1850 / 0.1854 / 0.1850 |
| cmp8 | 0.2053 / 0.2048 / 0.2051 | 0.1889 / 0.1892 / n.d. |
| cmp12 | 0.2038 / 0.2032 / 0.2036 | 0.1899 / 0.1901 / n.d. |

The weighted sums over more ions lower CV (module `ivwall` 0.123 against 0.135) but compress
E. coli (quick score E. coli 0.451 against 0.346 on the module, seed 42) and move the quick-score
median by at most 0.0014, so none is adopted. The adaptive arms move the median by at most
0.0004.

### Route 3: quantities in the runs where the precursor is missing (rejected)

[`fill_rt.py`](fill_rt.py) gives a reported precursor finalize's quantity in its unreported runs,
from the run's pass-2 row (`fillall`), or only where that row's quantity window holds the
precursor's expected apex from its reported runs (`fillrt`). About half of the candidates hold
it (module seed 42: 94,186 of 188,084). Both are worse on all four studies:

| arm | module s42 / s1 / s2 | TE 15 min s42 / s1 / s2 | te5 s42 | di15 s42 |
|---|---|---|---|---|
| base | 0.1985 / 0.1977 / 0.1978 | 0.1853 / 0.1857 / 0.1852 | 0.1645 | 0.1946 |
| fillall | 0.2483 / 0.2479 / 0.2478 | 0.2282 / 0.2281 / 0.2286 | n.d. | n.d. |
| fillrt | 0.2195 / 0.2187 / 0.2185 | 0.2024 / 0.2028 / 0.2023 | n.d. | n.d. |

On te5 and di15 (quick score, seed 42), `fillrt` measures 0.1997 and 0.2450 and `fillall`
0.2278 and 0.2884, against 0.1826 and 0.2193 for base. The filled runs add mostly noise: E. coli
rises from 0.3587 to 0.4225 and CV from 0.135 to 0.148 (`fillrt`, module seed 42). This
confirms the earlier rejection of `fill.py`.

### Route 2: a quantity window at the study's anchor

A row's anchor is the precursor's RT in the run expected from its other runs.
[`anchors.py`](anchors.py) builds it (each run's drift from 20 equal-count bins, leave-one-run-out
median), and the experimental branch `exp/anchor-quant` makes extract integrate, for every
anchored target row, also the window reached from the anchor's cycle.
[`anchor_lab.py`](anchor_lab.py) then moves a row whose own window misses the anchor: always
(`off`), or when the ions co-elute better there (`offcorr`: the study's chosen ions' median
correlation; `offc8`: the mean of the row's own 8 best correlations, which extract can compute
without the study).

With anchors from the reported rows' window centres (an identification extract does not have
yet):

| arm | module s42 / s1 / s2 | TE 15 min s42 / s1 / s2 | te5 s42 / s1 | di15 s42 / s1 |
|---|---|---|---|---|
| base | 0.1985 / 0.1977 / 0.1978 | 0.1853 / 0.1857 / 0.1852 | 0.1645 / 0.1649 | 0.1946 / 0.1917 |
| off | 0.1970 / 0.1960 / 0.1962 | 0.1798 / 0.1799 / 0.1804 | 0.1588 / 0.1591 | 0.1863 / 0.1872 |
| offcorr | 0.1953 / 0.1944 / 0.1946 | 0.1819 / 0.1825 / 0.1825 | 0.1602 / 0.1605 | 0.1911 / 0.1896 |
| offc8 | 0.1950 / 0.1944 / 0.1945 | 0.1819 / 0.1823 / 0.1819 | 0.1602 / 0.1609 | 0.1909 / 0.1899 |

What extract can see before identification, `offc8`, seeds 42 / 1:

| anchor source | module | TE 15 min | te5 | di15 |
|---|---|---|---|---|
| none (base) | 0.1985 / 0.1977 | 0.1853 / 0.1857 | 0.1645 / 0.1649 | 0.1946 / 0.1917 |
| every target nominee's apex RT, drift on the confident | 0.1977 / 0.1969 | 0.1852 / 0.1856 | 0.1627 / 0.1629 | 0.1920 / 0.1907 |
| every pass-2 target's `p2_rtstar`, drift on the confident | 0.1960 / 0.1948 | 0.1825 / 0.1827 | 0.1605 / 0.1613 | 0.1915 / 0.1902 |
| pass-2 targets within 1 % run-level FDR only | 0.1974 / 0.1968 | 0.1838 / 0.1839 | 0.1627 / 0.1636 | 0.1937 / 0.1910 |

The pass-2 best-cycle RTs give most of the gain of the reported rows. With nominee apexes more
rows sit off their anchor (module A_REP1 seed 42: 22,503 against 18,688), and the run-level FDR
set anchors only about half the rows (58,440 of 115,161). With pass-2 anchors, human, yeast,
E. coli and CV all improve on every study × seed. Always moving an off row to the pass-2
anchor (`off`) scores better on the three PXD071205 studies (TE 15 min 0.1819 / 0.1812, te5
0.1601 / 0.1604, di15 0.1897 / 0.1887) but worse than base on the module (0.2016 / 0.2005), so
the window moves only where its ions co-elute better (`offc8`).

**Adopted** (4d9905e3 and the schema bump after it, pass-2 schema 1.6). End to end, `quant
extract` with pass-2 anchors on the same search tables, then finalize (`rt_norm` median |ε|,
seeds 42 / 1 / 2):

| study | before | anchored | E. coli before → anchored (seed 42) | CV before → anchored (seed 42) |
|---|---|---|---|---|
| module | 0.1985 / 0.1977 / 0.1979 | 0.1954 / 0.1947 / 0.1948 | 0.3589 → 0.3522 | 0.1352 → 0.1346 |
| TE 15 min | 0.1851 / 0.1853 / 0.1853 | 0.1820 / 0.1820 / 0.1820 | 0.3385 → 0.3305 | 0.1299 → 0.1293 |
| te5 | 0.1645 / 0.1650 / 0.1648 | 0.1606 / 0.1609 / 0.1610 | 0.3278 → 0.3168 | 0.1064 → 0.1054 |
| di15 | 0.1945 / 0.1916 / 0.1941 | 0.1929 / 0.1910 / 0.1927 | 0.3007 → 0.2839 | 0.1544 → 0.1545 |

The median falls on all 12 study × seed pairs and E. coli on all 12. Human is lower on 11 and
0.0001 higher on di15 seed 42. The other losses are on di15: yeast 0.2203 → 0.2234 on seed 1
and CV up by 0.0001–0.0006. Extract moves 20–27 % of the target rows with a quantity window
(module 673,907–690,397 of 3.32–3.33 M per run), most of them never reported. The first port
anchored on confident nominees only (about 48,900 targets per module run) and moved 13–693
rows per run: 0.1980 / 0.1973 / 0.1974 on the module and 0.1849 on TE 15 min.

On the precursors both tools quantify (`error_budget.py`, seed 42; the set before the anchors
differs by at most 8), andes against DIA-NN:

| study | shared | andes before | andes anchored | DIA-NN |
|---|---|---|---|---|
| module | 102,662 | 0.1875 | 0.1848 | 0.1925 |
| TE 15 min | 138,903 | 0.1734 | 0.1708 | 0.1673 |
| te5 | 83,250 | 0.1571 | 0.1531 | 0.1511 |
| di15 | 15,575 | 0.1890 | 0.1888 | 0.1374 |

Cost: extract 5:30–5:39 and 20.3–20.6 GB per module run (4:48–5:44 and 19.0–19.4 GB on
TE 15 min); finalize 43:22–46:39 on the module and 46:45–50:29 on TE 15 min.

### The runs andes misses where DIA-NN reports the precursor

[`missing_runs.py`](missing_runs.py), on the anchored tables (seed 42 profile). A missing run is a
run where finalize did not report a precursor it reports elsewhere; DIA-NN 2.5.0's run-level
report serves as a diagnostic label only.

| | module | TE 15 min | te5 | di15 |
|---|---|---|---|---|
| missing runs DIA-NN reports / does not | 70,295 / 123,675 | 76,102 / 136,849 | 63,139 / 84,850 | 26,271 / 20,156 |
| andes row with a quantity, of those DIA-NN reports | 97 % | 97 % | 98 % | 96 % |
| window holds the expected apex: DIA-NN reports / not | 0.69 / 0.54 | 0.71 / 0.55 | 0.73 / 0.59 | 0.67 / 0.50 |
| median Percolator q: DIA-NN reports / not | 0.035 / 0.094 | 0.033 / 0.083 | 0.037 / 0.093 | 0.064 / 0.359 |

andes nearly always has the row and scores it close to the cut. Filling those runs with andes's
own quantity, scored on the precursors base already scores (a fixed set, `rt_norm` median |ε|,
seeds 42 / 1 / 2):

| arm | module | TE 15 min | te5 | di15 |
|---|---|---|---|---|
| base | 0.1956 / 0.1948 / 0.1951 | 0.1818 / 0.1820 / 0.1818 | 0.1604 / 0.1609 / 0.1608 | 0.1934 / 0.1914 / 0.1927 |
| oracle: every run DIA-NN reports (s42) | 0.1953 | 0.1818 | 0.1605 | 0.1946 |
| oracle, window holding the expected apex | 0.1932 / 0.1925 / 0.1928 | 0.1800 / 0.1799 / 0.1801 | 0.1583 / 0.1586 / 0.1585 | 0.1885 / 0.1857 / 0.1869 |
| fillrt: every window holding the expected apex | 0.1924 / 0.1916 / 0.1918 | 0.1792 / 0.1789 / 0.1791 | 0.1580 / 0.1584 / 0.1579 | 0.1875 / 0.1860 / 0.1869 |
| fill4: fillrt for precursors in ≥ 4 of 6 runs | 0.1938 / 0.1927 / 0.1932 | 0.1802 / 0.1801 / 0.1803 | 0.1592 / 0.1591 / 0.1590 | 0.1885 / 0.1881 / 0.1884 |
| q ≤ 0.05 (s42) | 0.1940 | 0.1804 | 0.1599 | 0.1924 |

- DIA-NN's identification is not what helps: filling every run DIA-NN reports moves the median
  by −0.0003 to +0.0012, and a relaxed q cut helps less than the RT check. What helps is a
  window where the study expects the peptide, with or without DIA-NN's call.
- Fill only where it cannot add precursors: `fill4` adds no precursor to the scored set, so it is
  what a user would get. It lowers the median, human, yeast and E. coli on all 12 study × seed
  pairs, and raises CV by 0.004–0.0065 (e.g. di15 0.1534 → 0.1599, module 0.1336 → 0.1383).
  `fillrt` over every precursor brings new ones into the scored set with 3 runs, and those score
  badly (all precursors, seed 42: module 0.2380 against 0.2159 quick score), as route 3 found.
- The di15 gap to DIA-NN is mostly elsewhere: the best fill lowers di15 by 0.005–0.006, while
  andes trails DIA-NN by 0.051 on the shared precursors.

## Cost (per job, 14 threads)

| step | 6759d761 wall | peak RSS | ede60c47–c8102612 wall | peak RSS |
|---|---|---|---|---|
| search, per run | 24.4–26.3 min | 40.4–41.8 GB | 9.4–12.7 min | 42.1–43.5 GB |
| extract, per run | 11.4–11.8 min | 17.1–17.2 GB | 4.9–5.3 min | 19.1–19.3 GB |
| finalize, 6 runs | 2 h 32 – 2 h 48 | 43.2–43.7 GB | 44.5–48.4 min | 43.8–46.7 GB |

Search and extract ran once, at ede60c47. The stack under this layer changed since 6759d761, so
the two column pairs do not compare the cost of the quantity changes. Finalize (seed 42) took
44.5 min at ede60c47, 44.9 min at c723e74d and 48.4 min at c8102612.

Writing the quantity table takes under 1 s of finalize. Pass 2 spends no measurable extra time on
the quantities.

## Limits

- One acquisition design (Astral, 2 Th windows); diaPASEF waits for pass 2 to be validated on
  timsTOF.
- Depth is compared at nominal q, not at a matched entrapment-estimated FDP: this module has no entrapment.
- The stack below this layer is still changing (precursor-PIN selection, learned-score folds). The
  numbers will be re-scored when it settles; full-size runs should move little.
