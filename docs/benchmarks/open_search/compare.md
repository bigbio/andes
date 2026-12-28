# Open search compared with other tools

Every number on this page is for the benchmark design of Yu et al., *Nat. Commun.* 2020,
"Identification of modified peptides using localization-aware open search"
(DOI 10.1038/s41467-020-17921-y): a substituted database is searched against unmodified spectra,
so the mass offset of a PSM is a known substitution and the substituted residue is the truth site.
The andes results are in [`substitution/`](substitution/README.md).

The comparison has three tiers, from most to least comparable:

1. **Local runs, same file and database** — this is the only tier where two tools see the same
   spectra, the same substituted database and their own 1% FDR.
2. **The same file at its published numbers** — MSFragger LOS on `b1906` from the paper's
   Supplementary Data 4; a different substituted database and a different FDR procedure.
3. **The paper's totals over its 24 files** — context only: the tool versions, the database
   construction and the FDR tooling all differ from the runs here.

## Tier 1: local runs, same file and database

PXD001468 `b1906_293T_proteinID_01A_QE3_122212` (HEK293T, Q Exactive, 41,820 MS2),
`UP000005640_9606_modified.fasta` (58,015 substitutions over 8,832 proteins), 8,537
single-substitution truth cases, 1% FDR.

| | andes 0.4.0 open | Sage 0.14.6 wide-window | MSFragger 4.4.1 LOS |
|---|---:|---:|---:|
| PSMs at 1% | **20,167** | 15,145 | 16,668 |
| substitution-containing PSMs | **6,315** | 2,790 | 4,744 |
| Type-1+2 share of the containing PSMs | 0.913 | 0.921 | 0.923 |
| same scan + substituted peptide | **4,845 (56.8% of truth)** | 2,048 (23.9%) | 3,746 (43.9%) |
| offset within 0.02 Da | **4,354 (51.0%)** | 1,580 (18.5%) | 3,086 (36.1%) |
| median absolute offset error | **0.0007 Da** | 0.0014 Da | 0.0013 Da |
| offsets localised to a residue | 2,284 called, **2,052 (89.8%) correct** | not supported | not reported |
| FDR procedure | andes native engine (`--rescore`, PSM q) | Sage LDA, `spectrum_q` | andes native engine (`andes rescore`) |
| wall, end to end | 178 s including the 3 s rescoring | 59 s including its FDR | 129 s, plus 1 s of rescoring |

Settings: andes `--open-search --open-search-delta=-150..150`, carbamidomethyl-C fixed, no
variable modifications, defaults elsewhere. Sage: precursor `da: [-150, 150]`, the same fixed mod,
trypsin (one missed cleavage, 6–50 residues), 20 ppm fragments, charges 2–3, `isotope_errors:
[0, 0]`, defaults elsewhere. MSFragger: `precursor_mass_lower/upper = -150/150` Da,
`localize_delta_mass = 1`, the same fixed mod, no variable mods, trypsin with one missed cleavage,
20 ppm fragments, reverse decoys, one PSM per spectrum. All ran with 112 threads on one host.

**MSFragger detail.** MSFragger does not estimate FDR: it scores spectra and writes a PIN (and
pepXML), and the false-discovery estimate comes from a downstream rescorer. Here the PIN is scored
by `andes rescore`, the same native engine the andes arm uses, so the two searches share their
post-processing; external Percolator 3.7.1 seed 42 gives 16,472 PSMs, 4,691 containing, 3,717
peptides and 3,064 offsets, within 1% of the native numbers. Two differences from
the andes and Sage arms: the precursor is the recorded isolated mass (`precursor_mass_mode =
selected`, as MSFragger reports it) rather than a monoisotopic correction, and only the best PSM
per spectrum is reported (`output_report_topN = 1`). The first shows in the offsets: of the 653
recovered peptides whose offset is more than 0.02 Da from the truth, **646 are one or two C13
neutrons away** (+1: 494, +2: 136, −1: 16), as with Sage. The second explains part of the gap in
containing PSMs (4,691 against andes' 6,315): andes scores 100 candidates per spectrum and
Percolator keeps the best, while MSFragger reports one candidate. The localization-aware mode was
active, but the PIN's peptide string does not carry the localized delta, so the site metrics are
not reported for this arm.

**Engines and seeds.** andes' own rescorer is deterministic (3-fold cross-validation at a fixed
seed), so there is no seed range. As a cross-check, external Percolator 3.7.1 on the same PINs,
seeds 42/1/2, gives 4,128 / 4,134 / 4,117 offsets within 0.02 Da (48.3 / 48.3 / 48.2%) and
2,056 / 2,060 / 2,048 correct sites; the two engines agree to within 0.1 points.

| engine | reference PSMs | truth cases | open PSMs | same peptide | offset within 0.02 Da | site correct / called |
|---|---:|---:|---:|---:|---:|---:|
| andes native (`--rescore`) | 23,020 | 8,537 | 20,167 | 4,573 | 4,129 (48.4%) | 2,052 / 2,284 (89.8%) |
| Percolator seed 42 | 23,053 | 8,555 | 20,160 | 4,567 | 4,128 (48.3%) | 2,056 / 2,283 (90.0%) |
| Percolator seed 1 | 23,075 | 8,560 | 20,126 | 4,579 | 4,134 (48.3%) | 2,060 / 2,288 (90.0%) |
| Percolator seed 2 | 22,995 | 8,542 | 20,029 | 4,555 | 4,117 (48.2%) | 2,048 / 2,279 (89.9%) |

**Why Sage's offset recovery is lower, and what it is not.** Of the 468 recovered Sage peptides
whose offset is more than 0.02 Da from the truth, **463 sit one or two C13 neutrons away**
(+1.003 Da: 341, +2.007 Da: 102, −1.003 Da: 20). Sage has no monoisotopic precursor correction, so
the isotope of the recorded precursor enters the offset; andes' `--precursor-mono auto` removes it.
Correcting those offsets with the truth would give 2,043 (23.9%), but that is a diagnostic, not a
number the tool produced. Sage's peptide recovery (2,048, 23.9%) does not depend on the correction,
so the gap in peptide recovery is not an isotope artefact either.

Sage also finds fewer substitution-containing PSMs (2,790 against 6,301). Its target/decoy model
includes the precursor-offset distribution, which in this experiment is a spike at zero plus the
random substitution offsets; that, the different FDR procedure (LDA and spectrum-level q against
Percolator and PSM-level q), and the absence of a modification-aware re-score all separate the two
runs. Read the peptide and offset columns as the like-for-like ones; do not rank the tools on the
PSM totals.

## Error control: peptide-level entrapment

The human database has no entrapment component, so the FDR above is nominal. To measure it, both
arms were searched against a database built by `build_shuffled_entrap.py` (peptide-level shuffle,
T/E 1.050, so FDP = hits / accepted × 2.050): the plain human database for the reference arm, the
substituted one for the open arm. `--rescore` (the native engine), q ≤ 0.01.

| arm | accepted | entrapment hits | entrapment-estimated FDP |
|---|---:|---:|---:|
| reference (declared mods) | 22,779 | 125 | **1.13%** |
| open search, all rows | 18,730 | 90 | **0.99%** |
| open search, `\|offset\| ≤ 0.5 Da` | 6,075 | 7 | **0.24%** |
| open search, `\|offset\| > 0.5 Da` | 12,655 | 83 | **1.34%** |

- The reference search itself reads 1.13% on this database, so the open search's overall 0.99% is
  not a deterioration of the same measurement; the offset-bearing rows are, at 1.34%.
- With `--open-search-fdr offset` (q computed within each offset group) the open search accepts
  17,452 PSMs and reads 0.87% overall, 1.21% on the offset stratum and 0.24% on the zero-offset
  stratum; the corner is documented in *Offset-grouped FDR* in `DOCS.md`.
- The entrapment hits are few (83 in the offset bucket), so the per-bucket figures carry roughly
  ±0.2 points at one sigma; treat the zero/offset split as a direction, not a calibration.
- The entrapment database holds twice the proteins, so its accepted counts are lower than the
  benchmark run's; the ratios, not the counts, are what transfer.

## Cost

Measured with `/usr/bin/time -v` on one host (Intel Xeon Gold 6330, 2.00 GHz, 112 threads,
125 GB RAM), same file and database (`b1906`), same settings as the runs above, each engine's own
rescoring included. CPU is user + system time; RSS is the peak resident set.

| engine | arm | wall | CPU time | peak RSS |
|---|---|---:|---:|---:|
| andes 0.4.0 | reference (narrow search + `--rescore`) | 32.8 s | 952 s | 6.4 GB |
| andes 0.4.0 | open search + `--rescore` | 178.3 s | 16,105 s | 8.9 GB |
| Sage 0.14.6 | wide-window open search (incl. its FDR) | 59.4 s | 1,753 s | 2.9 GB |
| MSFragger 4.4.1 | open search, localization-aware (+ `andes rescore`) | 129.3 s | 9,650 s | 26.4 GB |

- andes' rescoring is in-process and takes about 3 s per arm (external Percolator would add about
  287 s of wall time on these PINs). Most of andes' wall time is the search itself (152 s of the
  178 s); most of its CPU is the 12.9 million modification-aware re-scores.
- Sage is 3x faster in wall time and 9x cheaper in CPU on this file, at a third of the memory.
- MSFragger ran in its own container (Java 17) on the same host and thread count; its CPU and
  RSS are the container's (`time` for CPU, `docker stats` for the peak). Its `andes rescore` pass
  took 0.9 s and is not included.
- All engines ran on the same host and thread count.

## Tier 2: the same file at published numbers

One of the paper's 24 files is `b1906_293T_proteinID_01A`, the file the local runs use. Its
Supplementary Data 4 lists MSFragger LOS's PSMs per scan, so the comparison can be made on that
file alone — but the paper's substitutions are confined to its high-confidence peptides, ours are
58,015 random substitutions across the proteome, and the FDR tooling differs.

| run, b1906 only | substitution-containing PSMs | Type-1+2 share |
|---|---:|---:|
| MSFragger 2.2 LOS (paper, Supplementary Data 4) | 5,320 | 0.9623 (paper, over all PSMs) |
| andes, open search | **6,301** | 0.912 (over the containing PSMs) |

andes finds 18% more substitution-containing PSMs on this file. The two Type-1+2 shares are not the
same statistic: the paper's Type 2 is judged against its Comet ∩ MS-GF+ list, andes' against the
andes narrow search; and the paper computes the share over all PSMs. Read the difference as a
direction, not a ranking.

MSFragger is also run locally on the same file and our substituted database (Tier 1: 4,744
containing PSMs at 1%); the 5,320 above are the paper's own numbers on its substituted database.

## Tier 3: the paper's totals over 24 files (context only)

24 fractions of PXD001468, spectra unmodified, half of the high-confidence peptides given a single
random amino-acid replacement, searched against the modified database. 1% spectrum FDR;
Philosopher for MSFragger, each tool's own FDR module for the others.

| tool (version) | substitution-containing PSMs | substitution-free PSMs | precision (Type 1+2) |
|---|---:|---:|---:|
| MSFragger 2.2, regular open search | 81,648 | 178,966 | 0.9294 |
| **MSFragger 2.2, localization-aware OS** | **134,413 (+65%)** | 178,958 | **0.9623** |
| pFind3 3.1.5 (with mixture spectra) | ~106,000 (~134,000) | — | — |
| MetaMorpheus 0.0.303 (with precursor deconvolution) | ~102,000 (~139,000) | — | — |
| TagGraph 1.8 | ~113,000 | — | — |

The non-MSFragger counts are read from Fig. 3a and are approximate; only the MSFragger rows are
stated numerically. On the phosphorylation set (PXD004940) the paper reports 23,828 PSMs for LOS
against 20,072 for regular OS (+19%).

pFind3, MetaMorpheus and TagGraph were not run locally.

## Sensitivity experiments on this benchmark (tested, not adopted)

Measured on `b1906` with the substitution benchmark's own settings (fixed mods only, open window
−150..+150 Da), external Percolator 3.7.1 seed 42 (the engine these variants were compared on;
the native engine reproduces the default row to within 0.1 points), truth = the 8,555
single-substitution cases. "Truth accepted" is same scan + peptide at any offset. Every row was
built and run; none replaced the current defaults.

| variant | open-search PSMs | truth accepted at 1% | offset correct |
|---|---:|---:|---:|
| `--open-search-top-k 10` | 19,109 | 4,298 (50.2%) | — |
| **default (`top-k 100`)** | 20,219 | **4,858 (56.8%)** | 4,370 (51.1%) |
| `top-k 300` | 20,132 | 4,867 (56.9%) | 4,373 (51.1%) |
| `top-k 1000` | 20,306 | **4,922 (57.5%)** | — |
| joint score (75% shifted + 25% unmodified) | 20,502 | 4,811 (−47) | 4,317 (−53) |
| intensity-first shortlist ranking | — | — | — (shortlist recall 61.4% vs 71.2%) |
| `MIN_MATCHED` 3 → 2 | — | — | — (identical PIN rows) |
| length-binned target–decoy q | 28,199 | 5,392 (vs 5,391 global) | — |

Reading:

- **Shortlist size is nearly free and nearly useless.** `top-k` 100 → 1000 raises the share of
  truth peptides that are scored from 72.9% to 81.5% (length ≥ 10: 80–91%) at +2% wall time, but
  only +64 accepted truth peptides. The score threshold, not retrieval, is binding.
- **The joint score and intensity-first ranking lose.** Scoring the shifted peptide already counts
  the unshifted complement of every split, so adding the plain form's score double-counts and
  promotes unmodified PSMs (free PSMs +295, truth −53). Ranking the shortlist by matched-peak
  intensity instead of matched-ion count drops recall by 10 points.
- **`MIN_MATCHED` is not binding.** 3 → 2 changes nothing: every shortlisted candidate already has
  at least three matches.
- **Conditioning the FDR on peptide length does not help.** Recomputed as target–decoy q within
  length bins it accepts 5,392 truth cases against 5,391 globally: decoys have the same score shape
  in every bin.

### Why short peptides are not recoverable here

Truth recovery falls with peptide length: accepted at 1%, 6–8 aa 0.4%, 8–10 aa 23%, 10–12 aa 53%,
12–15 aa 69%, 15–20 aa 74%, ≥20 aa 81%. In the narrow (reference) search 1,989 PSMs of length 6–8
pass 1%, against 470 in the open search. The cause is the design: a peptide with one substitution
matches **only the half of its ladder that does not span the substitution** — about 5–7 ions for a
7-mer — while the reference search sees the full ladder. No FDR conditioning or shortlist change
restores evidence that the spectrum does not contain; the localization and rescoring already give
the truth peptide rank 1 in 87% of the spectra where it is shortlisted.

### Searchability ceiling

Digesting the substituted database with the search defaults (trypsin, one missed cleavage, 6–50
residues) shows that **1,049 of the 8,555 truth cases (12.3%) are not peptides the search can
return**: 638 are absent from the digest and 411 occur only inside a longer peptide. The attainable
ceiling is therefore 87.7%, and 50.8% of all cases (58% of the searchable ones) is the denominator
to read the sensitivity against.

## Not compared

- **pFind3, MetaMorpheus, TagGraph locally.** Only the published numbers above. MSFragger is run
  locally (Tier 1); its published numbers stay in Tier 2 for the paper's own database.
- **The phosphorylation arm (PXD004940).** The paper's 26,878 high-confidence phosphorylated PSMs
  (Comet ∩ MS-GF+) are not distributed with the supplementary material, so reproducing its Type-1+2
  precision needs that list rebuilt from scratch; the PRIDE files also download at ~9 KB/s here and
  the Aspera key authentication fails, so the six phospho-enriched runs are not on this host.
- **Per-tool FDR at matched error.** Sage has no entrapment-measured FDR here; andes' is measured
  on a peptide-level shuffled entrapment database (see *Error control* above), one seed.

## Reproduce

```bash
cargo build --release -p andes --bin andes

./run_substitution_bench.sh /path/to/pxd001468-parent
# SAGE=/path/to/sage adds the Sage arm and writes sage_report.json

# MSFragger arm (its jar is license-gated and not redistributed in this repository)
MSFRAGGER_JAR=/path/to/MSFragger-4.4.1.jar \
  JAVA_CONTAINER=fcyucn/fragpipe:latest \
  TRUTH=/path/to/truth_by_scan.json \
  ./run_msfragger_bench.sh /path/to/pxd001468-parent
```

The andes analysis writes `report.json` and `truth_by_scan.json`; `analyze_sage.py` scores Sage
against the same truth.
