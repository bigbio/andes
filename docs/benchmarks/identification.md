# Identification benchmarks

¹ single run: one search with one Percolator seed, or one tool output. andes ranges span seeds,
draws or runs, and so do Comet's. Comet on the timsTOF runs is a mean over six draws; the run count behind the Java
MS-GF+ UPS1 count is not recorded.

Identification counts: andes `42142e22` (2026-12-27; also the `andes inference` behind every protein-group
count of both engines), Comet 2025.01 (searched again on 2026-12-28), plain
databases (UPS1: the entrapment databases below), Percolator seed 42. **‡** Cost was not
re-measured. andes: `2051616b` (2026-10-23, 1 missed cleavage) on the benchmark VM Comet ran on
(8 threads, `/usr/bin/time`), and for UPS1 `2ee76dd6` on a cluster node, which does not compare
with Comet's. Comet: the runs of 2026-10-05 and 2026-10-06 on that VM (phospho with 1 missed
cleavage; the setting of the Astral and TMT cost runs was not recorded).

**Protein groups** are counted at 1% protein FDR after protein inference, with one procedure for both
engines: `andes inference` on the engine's own Percolator target and decoy PSMs (parsimony groups,
picked target-decoy competition, `global_qvalue ≤ 0.01`). "PSMs in those groups" are the PSMs at
`q ≤ 0.01` whose proteins include a protein of a passing group. The entrapment-estimated FDP of the
groups uses the paired estimator ([Methods](methods.md#method-notes)), computed by
[`paired_fdp.py`](paired_fdp.py).

andes searches 2 missed cleavages by default since #300; the Astral, TMT and phospho counts published
before were with 1. With `--max-missed-cleavages 1`, `42142e22` gives 52,230–52,305 PSMs on Astral,
13,902–13,944 on TMT a05058 and 38,522–38,600 on phospho, so the phospho increase comes from the
digest and the TMT increase does not. No verdict changes with either digest.

**Comet settings** (parameter files: [`configs/comet-*.params`](configs/); commands in
[How to reproduce](reproduce.md#comet-commands)). 2 missed cleavages on every set, fully tryptic, isotope error −1 to 3, Comet's
internal reversed decoys, Carbamidomethyl C fixed and Oxidation M variable. Astral and timsTOF:
10 and 20 ppm, fragment bin 0.02, length 7–40, charge 2–4, protein N-terminal Acetyl. TMT and UPS1: 20 ppm,
fragment bin 1.0005 (offset 0.4), length 6–40, no Acetyl. Phospho: 20 ppm, fragment bin 0.02, length 6–50,
charge 2–5, Acetyl and Phospho STY, at most 4 modifications. andes searches Acetyl on every set; with it
Comet finds 14,590–14,641 and 15,174–15,310 PSMs on UPS1, no more than without.

**Against the Comet counts published before** (2026-10-05, 2026-10-06 and 2026-11-09): Astral is
identical (31,435); TMT is 3.6% higher (10,504 before) and the timsTOF means 1–3% lower, for reasons not
found (the earlier outputs were not kept); UPS1 was 14,734 with settings that were not recorded; phospho was 33,984 with 1 missed
cleavage, and 33,904–34,010 now with that setting. Its FDP on the whole-protein shuffle was given as
1.77% and reads 1.22–1.26% now.

<!-- BEGIN generated: engines-cost (docs/benchmarks/render.py) -->
| dataset | engine | PSMs @ q≤0.01 | wall | CPU time | peak memory |
|---|---|---:|---:|---:|---:|
| Astral | andes | 52,570 | 114–117 s ‡ | 569–636 s ‡ | 4.8 GB ‡ |
| | Comet 2025.01 | 31,435¹ | 217 s¹ ‡ | 1,594 s¹ ‡ | 8.1 GB¹ ‡ |
| TMT a05058 | andes | 13,852 | 40–47 s ‡ | 200–216 s ‡ | 1.7 GB ‡ |
| | Comet 2025.01 | 10,885¹ | 77 s¹ ‡ | 568 s¹ ‡ | 2.9 GB¹ ‡ |
| UPS1 | andes | 16,489–16,807 | 13–15 s ‡ | 71–79 s ‡ | 1.4 GB ‡ |
| | Comet 2025.01 | 14,626–15,433 | 42 s¹ ‡ | 309 s¹ ‡ | 2.9 GB¹ ‡ |
| Phospho (PXD007653) | andes | 40,523 | 337 s ‡ | 2,160 s ‡ | 7.9 GB ‡ |
| | Comet 2025.01 | 35,054¹ | 1,096 s¹ ‡ | 8,399 s¹ ‡ | 6.0 GB¹ ‡ |
<!-- END generated: engines-cost -->

![PSMs at q ≤ 0.01 per engine](https://andes.quantms.org/figures/psms.svg)

![Wall time, CPU time and peak memory, andes as a percentage of Comet](https://andes.quantms.org/figures/cost_relative.svg)

![Entrapment-estimated FDP at nominal 1%](https://andes.quantms.org/figures/true_fdp.svg)

Figures: drawn by the site from `website/benchmarks.json`, which `render.py` writes from
[`results/`](results/).

## Astral HCD (PXD070049)

Setup: one 15-minute DDA run of the ProteoBench human/yeast/E. coli sample, HYE FASTA (31,889
entries); andes `42142e22`, 2026-12-27 (2 missed cleavages); Comet 2025.01, same Percolator and seeds,
2026-12-28. Cost: earlier runs of both on one VM.

| metric | andes | Comet 2025.01 | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01` | 52,570–52,624 | 31,435–31,521 | 🟢 well ahead | +67%, at nominal q |
| peptides at `q ≤ 0.01` | 31,317–31,340 | 20,031–20,180 | 🟢 well ahead | +55% |
| protein groups at 1% protein FDR | 4,775–4,783 | 3,492–3,552 | 🟢 ahead | +34% |
| PSMs in those groups | 51,748–51,793 | 30,718–30,753 | 🟢 well ahead | +68%; the protein cut removes 1.6% (andes) and 2.3–2.6% (Comet) |
| entrapment-estimated FDP at nominal 1%, peptide-level entrapment (T/E 1.057; 9 database × seed runs) | 0.85–1.00% | 1.07–1.17% | 🟢 on target | Comet near nominal |
| PSMs at an entrapment-estimated FDP of 1% | 48,865–49,730 | 28,512–28,901 | 🟢 well ahead | +69% |
| peptides at an entrapment-estimated FDP of 1% | 29,456–30,266 | — | ⚪ not compared | |
| protein groups on the same entrapment databases | 4,544–4,604 | 3,374–3,474 | 🟢 ahead | +31% |
| protein-group FDP, paired estimator | 0.88–1.17% | 1.07–1.93% | 🟡 near nominal | Comet above nominal on two of three databases |
| entrapment-estimated FDP, *Arabidopsis* entrapment (T/E 2.181) | 0.88–0.89% (50,900–50,993 PSMs) | — | 🟢 on target | |
| wall time; CPU time; memory | 114–117 s; 569–636 CPU-s; 4.8 GB ‡ | 217 s¹ | 🟢 well ahead | wall 1.9x faster; andes at `2051616b` |

## TMT-labelled, low-res (PXD007683, run a05058)

Setup: one ion-trap CID run of a TMT 10-plex sample; human + yeast reviewed proteins (26,483
sequences); andes `42142e22`; Comet 2025.01, 2026-12-28.

| metric | andes | Comet 2025.01 | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01` | 13,852–13,932 | 10,840–10,885 | 🟢 ahead | +27%, at nominal q |
| peptides at `q ≤ 0.01` | 12,224–12,292 | 9,677–9,729 | 🟢 ahead | +26% |
| protein groups at 1% protein FDR | 4,968–4,971 | 4,263–4,298 | 🟢 ahead | +16% |
| PSMs in those groups | 13,766–13,820 | 10,664–10,718 | 🟢 ahead | +28% |
| entrapment-estimated FDP, peptide-level entrapment (T/E 1.056) | 0.86–0.88% (13,616–13,688 PSMs at 1%) | 1.04–1.30% (9,816–10,097 PSMs at 1%) | 🟢 on target | Comet near nominal; +35% PSMs at 1% |
| protein groups on that database, and their FDP (paired) | 4,809–4,829, 1.00–1.14% | 4,086–4,135, 1.34–1.42% | 🟡 near nominal | Comet above nominal; +16% groups |
| entrapment-estimated FDP, *Arabidopsis* entrapment (T/E 1.987) | 0.94–1.01% (13,602–13,731 PSMs at 1%) | — | 🟢 on target | |
| wall time; CPU time; memory | 40–47 s; 200–216 CPU-s; 1.7 GB ‡ | 77 s; 568 CPU-s; 2.9 GB¹ | 🟢 well ahead | wall 1.6–1.9x faster; andes at `2051616b` |

## TMT-labelled, high-res (PXD017803, TKO hrMS2)

Setup: `Fig2_m23142_hrMS2` (TMTpro, Orbitrap MS2), `--protocol TMT`, reviewed yeast + cRAP with
peptide-level entrapment (T/E 1.033); andes `42142e22`.

| metric | andes | other tool | verdict | note |
|---|---:|---|---|---|
| PSMs at `q ≤ 0.01` | 6,788–6,862 | — | ⚪ not compared | |
| entrapment-estimated FDP at nominal 1% | 0.60–0.98% | — | 🟢 on target | 20–33 hits |
| PSMs at an entrapment-estimated FDP of 1% | 6,859–6,931 | — | ⚪ not compared | |
| protein groups at 1% protein FDR | 1,413–1,488 | — | ⚪ not compared | 6,617–6,734 PSMs in them |
| protein-group FDP, paired estimator | 0.99–2.02% | — | 🟡 near nominal | 8–18 entrapment groups, mostly counting noise |

## Low-res LFQ (PXD001819, UPS1_5000amol_R1)

Setup: one run of the UPS1 standard in yeast; andes `42142e22`, 2026-12-27, documented defaults
(2 missed cleavages, default since #300); Percolator seeds 42, 1 and 7; all-proteins entrapment
rule; two entrapment designs, each its own database. Comet 2025.01, 2026-12-28, on the same two databases and
seeds. Java MS-GF+ v20240326 is from an earlier session and was not re-run.

| metric | andes | Comet 2025.01 | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01`, shuffle / natural database | 16,489–16,523 / 16,746–16,807 | 14,626–14,652 / 15,310–15,433 | 🟢 ahead / 🟡 on par | +13% / +9%, at nominal q |
| peptides, shuffle / natural | 4,175–4,214 / 4,245–4,281 | 3,633–3,680 / 3,752–3,775 | 🟢 ahead / 🟢 ahead | +13% / +12% |
| entrapment-estimated FDP, peptide-level shuffle (T/E 1.033) | 0.86–0.97% | 1.32–1.43% | 🟢 on target | Comet above nominal |
| PSMs at an entrapment-estimated FDP of 1%, shuffle | 16,535–16,631 | 14,064–14,191 | 🟢 ahead | +17% |
| protein groups at 1% protein FDR, shuffle / natural | 788–804 / 798–814 | 736–754 / 751–764 | 🟡 on par / 🟡 on par | +5% |
| PSMs in those groups, shuffle | 16,181–16,248 | 14,384–14,443 | 🟢 ahead | +12% |
| protein-group FDP, paired estimator, shuffle | 0.75–0.76% | 2.04–2.65% | 🟢 on target | Comet above nominal; 3 andes entrapment groups |

| metric | andes | Java MS-GF+ | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01` (shuffle / natural database) | 16,489–16,523 / 16,746–16,807 | 15,904 | 🟡 on par | +4% to +6%, at nominal q |
| entrapment-estimated FDP, peptide-level shuffle (T/E 1.033; 70–79 hits) | 0.86–0.97% | — | 🟢 on target | |
| entrapment-estimated FDP, natural *E. coli* (4,531 `ENTRAP_` proteins, T/E 2.451; 102–104 hits) | 2.10–2.13% | — | ⚪ not compared | context, not a calibration reading (see first bullet) |
| PSMs at an entrapment-estimated FDP of 1%, natural | 14,342–14,643 | — | ⚪ not compared | |
| natural, hits on conserved proteins removed (49–51 hits), at `2ee76dd6` | 1.01–1.06% (1.07–1.11% with T/E 2.630); 16,505–16,607 PSMs at 1% | — | 🟡 near nominal | crosses 1.1% with T/E 2.630 |
| andes wall; CPU; memory, at `2ee76dd6` | 13–15 s; 71–79 CPU-s; 1.4 GB | — | ⚪ not compared | |
| Percolator, each of 3 seeds, at `2ee76dd6` | 38–40 s; about 190–200 CPU-s; 1.2 GB | — | ⚪ not compared | |

- The natural reading is not a clean calibration. At `2ee76dd6`, of the 94 hits at seed 42, 45 sit on 8
  conserved groups (EF-Tu 32 PSMs from two peptides, ornithine carbamoyltransferase 7, enolase 5).
  UPS1 is made in *E. coli*, so host proteins may really be in the sample; the data cannot
  separate that from a mis-assigned yeast peptide. The shuffle (0.86–0.97%) is the primary reading.
- The any-protein rule (a PSM is entrapment if any of its proteins is) read 3.09–3.23% at
  `2ee76dd6` because shared peptides become false hits; the all-proteins rule is used here.
- T/E 2.451 is for the andes digest (2 missed cleavages). With `--max-missed-cleavages 1` (T/E
  2.351) `2ee76dd6` gave 16,238–16,367 PSMs, natural 1.94–1.99% and shuffle 0.88–0.96%
  (shuffle T/E 1.039); other digests give T/E 2.370–2.550.

## Phospho-enriched (mouse liver, EasyPhos, single file)

Setup: `20151014_QEp6_NaKr_SA_totalliver_control2_phospho.raw`, not in any model's training
data; mouse reviewed proteins plus a whole-protein shuffled entrapment; andes `42142e22`; Comet
2025.01 on mzML, 2026-12-28; both with 2 missed cleavages. Cost: earlier runs with 1 missed cleavage.

| metric | andes | Comet 2025.01 | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01` | 40,523–40,584 (29,561–29,601 phospho-bearing) | 34,982–35,061 (24,807–24,864 phospho-bearing) | 🟢 ahead | +16%, at nominal q; 38,522–38,600 against 33,904–34,010 (+13%) with 1 missed cleavage |
| peptides at `q ≤ 0.01` | 21,372–21,414 | 17,811–17,862 | 🟢 ahead | +20% |
| protein groups at 1% protein FDR | 4,533–4,557 | 4,120–4,144 | 🟡 on par | +9% |
| PSMs in those groups | 40,107–40,172 | 34,477–34,567 | 🟢 ahead | +16% |
| entrapment-estimated FDP, 3 peptide-level shuffles (T/E 1.048–1.049) | 0.83–1.00% (40,441–40,599 PSMs at 1%) | 1.24–1.76% (33,504–34,344 PSMs at 1%) | 🟢 on target | Comet above nominal; +18% PSMs at 1% |
| protein-group FDP on those shuffles, paired estimator | 0.86–1.28% | 1.05–1.97% | 🟡 near nominal | Comet near nominal |
| entrapment-estimated FDP, *Arabidopsis* entrapment (T/E 1.375) | 1.02–1.06% (40,554–40,665 PSMs at 1%) | — | 🟢 on target | |
| wall time; CPU time; memory | 337 s; 2,160 CPU-s; 7.9 GB ‡ | 1,096 s; 8,399 CPU-s; 6.0 GB¹ | 🟢 well ahead on time · 🔴 behind on memory | andes at `2051616b` |
| agreement with depositors' MaxQuant IDs (PEP ≤ 0.01, 23,563 scans) | 82.4% covered, 95.3% same-scan backbone | — | ⚪ not compared | agreement with the depositors' identifications |

- Phosphosite localisation is not scored.
- On the whole-protein shuffle, which can read low, Comet's PSM FDP is 1.22–1.28%.
- The MaxQuant agreement was measured 2026-10-07 at `40774aca` and not repeated.

## timsTOF DDA-PASEF (4 runs)

Setup: native `.d`, 20 ppm precursor, 2 missed cleavages, `--top-n 1`, Carbamidomethyl
C fixed, Oxidation M and protein N-terminal Acetyl variable; reviewed human proteins with a shuffle of
the human targets (T/E 1.050) or reviewed yeast (natural, 6,067 proteins, T/E 3.876) as entrapment; andes
`42142e22`, 2026-12-27, Percolator seeds 42, 1 and 7 for the single-draw tables. Comet 2025.01 on tdf2mzml mzML, 20 ppm, isotope error −1 to 3, `fragment_bin_tol 0.02`,
internal reversed decoys, 2026-12-28; both tools on the same six shuffle draws (seeds 1, 11–15), Percolator seed 42; means over draws unless a row says all draws. Comet cost: 2026-11-09.

| metric (4 runs) | andes | Comet 2025.01 | verdict | note |
|---|---:|---:|---|---|
| PSMs at `q ≤ 0.01` | 15.8k–60.1k | 13.7k–50.4k | 🟢 ahead | +15% to +21%, at nominal q |
| peptide sequences | 3,867–24,721 | 3,268–21,783 | 🟢 ahead | +13% to +18%, at nominal q |
| PSMs at an entrapment-estimated FDP of 1% | 16.1k–60.3k | 13.7k–48.8k | 🟢 ahead | +18% to +26% |
| entrapment-estimated FDP at nominal 1%, all draws | 0.57–1.24% (means 0.77–0.99%) | 0.85–1.85% (means 1.09–1.41%; 22 of 24 draws above 1%) | 🟡 near nominal | andes on target on three runs, near nominal on `..._2442`; Comet above nominal on both astrocyte runs |
| protein groups at 1% protein FDR, all draws, astrocytes `..._2442` / `..._2403` | 2,524–2,559 / 3,540–3,616 | 2,187–2,271 / 3,221–3,264 | 🟢 ahead / 🟡 on par | means +14% / +10% |
| protein groups at 1% protein FDR, all draws, plasma `..._4363` / `..._4367` | 278–293 / 0–296 | 269–284 / 255–284 | 🟡 on par / 🟡 on par | one andes draw of `..._4367` passes no group; 278–296 over the other five |
| protein-group FDP, paired estimator, all draws, astrocytes | 0.59–1.14% / 0.51–1.55% | 1.37–2.25% / 1.37–2.30% | 🟡 near nominal / 🟡 near nominal | Comet above nominal on both |
| PSMs on the same mzML, at `2ee76dd6` | — | — | 🟡 on par | +8% to +16% (native `.d` adds 1.2–2.6%) |
| wall time, at `2ee76dd6` | 54–62 s | 159–222 s | 🟢 well ahead | 3x faster |
| memory, at `2ee76dd6` | 2.3–2.7 GB | 6.0–6.4 GB | 🟢 well ahead | 2.2–2.6x less |

Per-run tables (both tools; andes on one draw and on the natural design): [ADDITIONAL_BENCHMARKS.md](ADDITIONAL_BENCHMARKS.md#timstof-per-run).

- One shuffle draw moves the entrapment-estimated FDP: over six draws `..._2403` reads 0.74–1.03% (mean 0.93%, SD
  0.11, 216–302 hits) and `..._2442` 0.79–1.24% (mean 0.99%, SD 0.18, 143–225 hits; three of the six
  draws read above 1%). Draw-to-draw SD for Comet is 0.06–0.26 points. The natural design on `..._2442`
  reads 1.58–1.70%. At `2ee76dd6` it read 1.44–1.54%, and 0.93–1.02% without conserved hits: 14
  conserved groups held 39 of 111 hits (yeast Ssb1/2: 15 PSMs from two peptides). A human sample cannot contain yeast proteins, so these are near-identical human
  peptides assigned to the homolog. The any-protein rule read 9.0–9.7% on the astrocyte runs.
- On one of the six draws of `..._4367` no andes protein group passes 1% protein FDR: two decoy groups
  score above every target group, so the lowest q-value is 1.47%. Its PSM count (18,877) is
  normal. With about 280 groups a plasma run has little room for a decoy near the top; pool several
  runs before protein inference.
- The tools build decoys differently (andes permuted, Comet reversed), so part of Comet's excess
  over nominal may come from its decoys; the depth at an entrapment-estimated FDP of 1% does not depend on them.
  Comet was not tuned for PASEF data. Wall times exclude conversion (5–7 min per run) and Percolator.
- andes cost per run at `2ee76dd6`: 40–52 s, 255–321 CPU-s, 2.1–2.5 GB on the natural database (49–58 s,
  307–371 CPU-s, 2.4–2.8 GB on the shuffle). Per-run q-values (#333) do not change these numbers
  because each timsTOF search holds one run.

## Glyco (mouse liver, PXD005553)

Setup: `--glyco --glyco-species mouse --decoy-strategy sequon`, mouse proteins plus entrapment.
References for the same spectra are in [`glyco/truth/`](glyco/truth/): pGlyco2 (depositors) and
MSFragger-Glyco (reanalysis, PXD031032). "Confirmed" is the share of a reference's spectra that
andes identifies with the same peptide. Quick tier: fraction `MouseLiver-Z-T-1` as mzML, three
peptide-level shuffled databases × Percolator seeds 42, 1 and 2. Deep tier: all five fractions
pooled before Percolator, five seeds, measured 2026-09-05 at `14818d3e` (older, smaller glycan list,
mzML), not re-measured.

No glycan-level error rate exists: the decoys are peptide decoys, so no q-value or FDP
here says whether a glycan composition or glycosite is right.

| metric | andes | reference | verdict | note |
|---|---:|---|---|---|
| glycoPSMs at 1% (quick tier) | 6,992–7,072 | — | ⚪ not compared | |
| entrapment-estimated FDP (quick tier) | 0.61–1.35% | — | 🟡 near nominal | 20–45 hits per run, mostly counting noise |
| spectra confirmed, quick tier | 88.2–88.4% | pGlyco2 | 🔴 behind | 11.6–11.8% missed |
| spectra confirmed, quick tier | 89.3–89.7% | MSFragger-Glyco | 🔴 behind | 10.3–10.7% missed |
| pGlyco2 spectra that lose the per-scan choice, deep tier | about 20% | pGlyco2 | 🔴 behind | about 20% missed |
| time; memory (quick tier, 8 threads) | 5.8–6.6 min; 5.4–5.6 GB | — | ⚪ not compared | |

- The open problem is selection, not generation: almost every reference spectrum yields a
  candidate row.
- Reading the `.raw` natively, as the [reproduce commands](reproduce.md#glyco-commands-scripts-in-glyco) do, can give somewhat different counts.
