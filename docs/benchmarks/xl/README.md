# Crosslink (`--xl`) ground-truth benchmark

Eleven runs from four public datasets with a known answer, five linkers (DSSO, DSBU, DSBSO,
DSS), three instrument families and two kinds of truth. Every change to the crosslink search
is measured on all of them; a change is kept only when it helps across the datasets without
raising the actual false share.

| Name | Dataset | Linker | Instrument | Truth |
|---|---|---|---|---|
| `bev_dsso_qe`, `bev_dsbu_qe`, `bev_dss_qe` | PXD014337 (Beveridge et al. 2020), Cas9 peptide library | DSSO, DSBU, DSS | Q Exactive HF-X | `lib:peplib_Cas9_Beveridge` |
| `bev_dsso_lumos` | PXD014337 | DSSO | Fusion Lumos | `lib:peplib_Cas9_Beveridge` |
| `mat_dsso`, `mat_dsbu` | PXD029252 (Matzinger et al. 2022), ribosome peptide library | DSSO, DSBU | Q Exactive HF-X | `lib:main_library` |
| `mat_dsbso` | PXD029252, enrichable library | DSBSO | Q Exactive HF-X | `lib:enrichable_library` |
| `mat_dsso_hek` | PXD029252, library spiked 1:5 into HEK, 671-protein database | DSSO | Q Exactive HF-X | `lib:main_library` |
| `mat_dsso_eclipse` | PXD029252 | DSSO | Orbitrap Eclipse, 3 FAIMS CVs | `lib:main_library` |
| `cla_b1`, `cla_b4` | PXD042173 / PXD052022 (Clasen et al. 2024), recombinant protein groups | DSSO | Fusion Lumos, FAIMS | `clasen:batch1`, `clasen:batch4` |

Truth (`eval.py`):

- `lib:` (IMP-X-FDR library tables). A target-target CSM is true when both peptides map, as
  substrings, onto library peptides of one group, each linked on the library peptide's
  designated residue. Any other match is false, including a link to S/T/Y or a peptide
  N-terminus, or a protein outside the library.
- `clasen:` A CSM is true when both proteins are in one interaction group of that run's batch.
  An intra-protein link is true when its protein is in the batch. This is protein-level only.

## Running

```bash
python3 fetch.py /data/xl          # about 13 GB: raws, FASTAs and truth tables
export XLBENCH_DATA=/data/xl DOTNET_ROOT=/path/to/dotnet
python3 run.py mytag /path/to/andes --threads 8     # andes built with --features thermo
python3 compare.py reference mytag
```

`XL_SITES=" (K, S, T, Y, Protein N-term)"` appends sites to every dataset's linker, and
`XLBENCH_PAIR_TRUTH=1` scores the library datasets by peptide pair alone, without the link
site, for searches that may place links on S, T or Y. Each dataset's entry in `summary.json`
also holds the search's wall time (`wall_s`), CPU time (`cpu_s`) and peak resident memory
(`max_rss_mb`).

`heldout.json` lists four more runs of the same designs: the second replicates of `mat_dsbu`,
`mat_dsso` and `mat_dsso_eclipse` (PXD029252) and Beveridge DSS R2 (PXD014337). They were used
only to confirm choices made on the eleven runs. Their result for the mean of 10 with option (a)
(`inter_ambiguous` failing the worst-class check) started the `inter_ambiguous` study, so they are
not blind for that study (see [Rescoring](#rescoring---rescore)).
`XLBENCH_DATASETS=heldout.json` makes `fetch.py`, `run.py`, `compare.py` and `rescore_seeds.py`
work on them instead (`manifest.py`). `rescore_seeds.py` rescores the tables of a search without
`--rescore` with `andes cohort xl-fdr` at several seeds, without searching again (see
[Rescoring](#rescoring---rescore)).

The quantification of cross-links has its own benchmark in [`quant/`](quant/README.md).

`compare.py` prints, for every dataset:

- `true@1%`: true CSMs at andes q ≤ 1 %;
- `fdp`: the actual false share of those CSMs;
- `wcls`: the worst actual false share of any link class (inter_ambiguous included) with at
  least 50 accepted CSMs;
- `@act`: the true CSMs at an actual false share of 1 %, ranked by the andes score, with
  each set of tied scores taken whole. This measures the score independently of the FDR
  estimate. It is taken within each link class (intra, homotypic, inter, inter_ambiguous)
  and summed, because with `--rescore` the classes are scored by different models whose
  scores are not on one scale. Numbers recorded before this rule ranked all classes together.

## What xiSEARCH does that the andes crosslink search did not

xiSEARCH settings are from its DSSO template (`DSSO_largescale.conf`).

| xiSEARCH | andes before | Status |
|---|---|---|
| Missing monoisotopic peak, up to 2 Da (`missing_isotope_peaks:2`) | 0..1 | **0..2** |
| Crosslinker-stub peptide ions and doublets in the score (`CCPepStubCount`, `CCPepDoubletCount`) | used only to propose candidate pairs | **scored** |
| xiFDR self/between split; TT/TD/DD ratio valid in every class | pooled homotypic and heterotypic intra links | **homotypic class** |
| Alpha candidates from the fragments for any linker | doublet-gated pairs for cleavable linkers | tried: open-index retrieval for cleavable linkers; rejected (below) |
| A peak counts once across the two peptides | α and β scored independently on all peaks | tried: decoupled re-ranking; rejected (below) |
| Linear matches compete (`EVALUATELINEARS`), including loop-links | not searched | tried: neutral (below) |
| Non-covalent pairs compete (`NonCovalent`) | not searched | open |
| S/T/Y sites with a score penalty | K and protein N-terminus only; S/T/Y without penalty when given | **penalty 12 when S/T/Y are given**; default sites unchanged (below) |
| Hydrolysed and amidated monolinks | hydrolysed only | tried: amidated by default loses (below) |
| Score is a weighted sum of fragment coverage, intensity and error terms of both peptides, with the delta to the next match | `min(α, β)` of the rank-LLR scores | **delta added**: `min(α, β) + 0.3 × delta` (below); the remaining terms open |
| xiFDR boost (pre-filters such as minimum fragments per peptide) | none | open |

## Results

All runs use 4 threads with `--precursor-tol 20ppm`, the search default. "Reference" is
`main` at f9c9683.

| Dataset | reference | homotypic FDR class | + stub ions, isotope 0..2 |
|---|---|---|---|
| bev_dsso_qe | 823 (1.2 %) | 499 (1.2 %) | 706 (1.0 %) |
| bev_dsbu_qe | 557 (0.7 %) | 540 (0.7 %) | 545 (0.4 %) |
| bev_dsso_lumos | 1,461 (0.9 %) | 1,112 (0.7 %) | 1,142 (0.4 %) |
| bev_dss_qe | 371 (1.1 %) | 223 (1.8 %) | 459 (1.7 %) |
| mat_dsso | 2,015 (**8.2 %**) | 1,788 (1.2 %) | 2,197 (0.8 %) |
| mat_dsbu | 1,937 (**9.6 %**) | 1,694 (3.9 %) | 2,119 (2.8 %) |
| mat_dsbso | 1,702 (2.1 %) | 1,526 (1.0 %) | 1,971 (0.8 %) |
| mat_dsso_hek | 629 (**9.8 %**) | 351 (0.6 %) | 747 (0.4 %) |
| mat_dsso_eclipse | 2,531 (**5.9 %**) | 2,241 (1.0 %) | 2,751 (1.4 %) |
| cla_b1 | 1,322 (0.1 %) | 1,164 (0.0 %) | 1,226 (0.0 %) |
| cla_b4 | 1,490 (0.0 %) | 1,442 (0.0 %) | 1,629 (0.0 %) |
| **true CSMs at q ≤ 1 %** | 14,838 | 12,580 | **15,492** |
| **true CSMs at actual 1 %** (`@act`) | 11,833 | 11,833 | **14,829** |

Cells give true CSMs at andes q ≤ 1 %, with the actual false share in parentheses.

- **Homotypic FDR class.** A homotypic match has the same peptide sequence on both sides. A
  random one is TT or DD and practically never TD. Pooled with the other intra links, its DDs
  cancelled the heterotypic TDs, so every intra match passed. The worst class reached 13–19 %
  false on the ribosome library. Its q-values are now computed in a class of their own, and
  the actual false share falls to at most 1.8 % on all datasets except `mat_dsbu` (3.9 %).
- **Stub ions.** Each peptide is credited 3 per cleavage-stub ion of it in the spectrum. Weight
  3 was chosen from 3, 6 and 12. Weights 3 and 6 both gain, 6 loses 16–21 % on `cla_b4` in both
  rounds, and 12 over-weights.
- **Isotope 0..2.** The precursor is matched at isotope offsets 0 to 2, as in xiSEARCH. This
  gives +12 % true CSMs over 0..1, with the false share equal or lower on all 11 datasets.
  The non-cleavable `bev_dss_qe` gains the most. 0..3 adds 2 % overall but is mixed per
  dataset, so it is not taken.

Rejected (true CSMs at q ≤ 1 % / at actual 1 %, against the variant they were added to):

- **Open-index retrieval for cleavable linkers**: 13,834 / 13,202 → 13,910 / 9,086. It finds
  overlapping peptides of one region (`SEQEIGKATAK` with `MIAKSEQEIGKATAK`) that share their
  fragments, and these give high-scoring false matches.
- **Decoupled re-ranking** (each peptide scored without its partner's b/y peaks):
  13,834 → 6,890 at q ≤ 1 %. Removing peaks re-ranks the rest and deflates true heterotypic
  pairs more than false ones.
- **10 ppm precursor tolerance**: 15,492 → 14,770.

Measured after the first release (against the main branch, 15,492 / 14,829):

- **Linear competition.** The linear search runs on every spectrum with a CSM, and the CSM is
  dropped when the best linear peptide, rescored with the crosslink peptide scorer, reaches
  max(α, β): 15,586 / 14,828. The bars α + β and min(α, β) give 15,492 / 14,829 and
  15,584 / 14,827. The gain is one run's inter threshold moving (TD 11 → 15); every dropped CSM
  was already below 1 %, because the doublet gate keeps linear spectra out.
- **Loop-link competitors** (a peptide with two of its own sites plus the intact linker,
  added to the linear competitors): identical accepted sets to linear competition alone on all
  11 runs, including DSS.
- **S/T/Y sites** (`XL_SITES`, both truths): without a penalty 13,694 site-strict (false
  shares up to 24 %, links moved from K to a neighbouring S/T/Y) and 14,319 by peptide pair;
  penalty 3, 6 and 12: 14,714, 15,338 and 15,452 site-strict. With penalty 12 the Clasen runs
  gain 14 % and 20 % (real proteins carry S/T/Y links) and two lysine-only library runs lose
  9 % and 12 %, so the sites stay opt-in and the penalty is the default when they are given.
- **Amidated monolink** searched by default next to the hydrolysed one: 15,310 / 14,160.
- **Delta to the next-best peptide pair** in the CSM score, `min(α, β) + 0.3 × (min(α, β) −
  second)`, xiSEARCH's delta (adopted): 16,427 / 15,206. Every run gains (+2 % to +15 %) and
  each run's false share stays within 0.2 points; Beveridge DSSO's `@act` falls (729 → 452)
  as one false match moves up. Scored offline first on the saved results (q-values
  reproduced to 5e-6): weights 0.1, 0.2, 0.3, 0.5, 0.75 and 1.0 all raise the Cas9, ribosome
  and Clasen families, so the weight is not fitted to the set; 0.3 was taken as one that
  raises all three. Other one-term changes to `min(α, β)` lost: + 0.1–0.3 × max(α, β), a bonus
  for full pairs, a penalty per isotope offset.
- **Half pairs of triply charged precursors pay 15 in the CSM score** (adopted). A half
  pair takes its second peptide by mass alone; pooled over the 11 runs, accepted half pairs are 15 % false at charge 3 against
  2.9 % at 4 and 0.9 % at 5, at any peptide length, and the false ones mostly pair a library
  peptide with a random one that fits the mass. Against the delta score: 16,797 / 15,912
  (from 16,427 / 15,206); the ribosome DSBU run's actual false share 3.0 % → 2.4 % (worst
  class 3.7 % → 2.9 %); Beveridge DSBU loses 9 %, its 3+ half pairs being mostly right.
  Penalties 5–30 all raise the total (16,607–16,797); dropping these pairs gives 16,746.
  Held out (never used for tuning): ribosome DSBU replicate 2 rises 2,399 → 2,453 at a false
  share of 2.1 % → 1.8 %; Beveridge DSS R2 is unchanged (no half pairs).
- **Non-covalent pairs** (two unlinked peptides whose masses sum to the precursor, as
  competitor): identical on three runs, −6 % on Clasen batch 1, and 25 min of pair search
  there; stopped.
- **Minimum matched fragments per peptide** (2–6, xiFDR's boost filter) and a per-run boost
  over score, precursor error and pair kind: 16,164–16,446 and +0.9 % (fitted to each run's
  decoys); not adopted.
- **Several crosslinkers in one search** (adopted as an option, `--xl "DSSO; DSBU"`). With one
  linker the 11 runs give byte-identical results. A spectrum keeps the CSM with the best pair
  score over the linkers, and its runner-up covers every linker's pairs. DSSO runs searched as
  `DSSO; DSBU` put 12 of 804 accepted CSMs on DSBU on Beveridge DSSO and none on the other six,
  and find 1.6 % fewer true CSMs (11,170 → 10,988) as the decoy space doubles; DSBU runs
  searched as `DSBU; DSSO` put 2 of 2,389 on DSSO and find 2.5 % fewer (2,971 → 2,898). With
  each linker's own runner-up only, the losses were 4 % and 11 %.
- **MS1 monoisotope correction** (the glyco mode's envelope fit, run in crosslink mode):
  16,809 / 16,008 against 16,797 / 15,912, about 1 % of precursors moved; with a 0..1 isotope
  window instead of 0..2, 14,996 with the correction and 14,921 without, so 0..2 stays and
  the correction stays off.
- **Fragment coverage in the CSM score** (xiSEARCH's coverage terms: matched fragments of the
  weaker peptide, raw or per residue): the ribosome runs gain up to 9 % while Clasen and part
  of the Cas9 runs lose; three to seven runs go down at every weight, so not adopted.
- **Separate FDR for half pairs** (one peptide by its doublet, the other by mass): the
  false share falls (DSBU 2.8 % → 2.2 %) but true CSMs at 1 % fall to 14,123, as the half-pair
  groups of smaller runs miss the 200-match floor (Beveridge DSBU 545 → 263).

- **Precursor m/z on the dominant MS1 peak** (adopted). On the Clasen runs 6 % of the accepted
  CSMs had a precursor error near −20 ppm, a separate group from the rest (97 between 15 and
  25 ppm against 3 between 10 and 15 ppm on batch 4), while both peptide masses from their
  doublets were within 2 ppm. The MS1 scans show why: the instrument reported a side peak at a
  ninth of the intensity, about 20 ppm below the real ion (619.8634 beside 619.8765 at 5+).
  The precursor m/z now moves to the most intense MS1 peak within 25 ppm when that peak is at
  least 3 times the reported one. The Clasen and Eclipse runs are FAIMS runs with three
  compensation voltages, and the MS1 scan just before an MS2 scan is usually at another
  voltage; MS2 scans now read the latest MS1 scan at their own voltage (in the Thermo and mzML
  readers alike, so the monoisotope correction and the chimeric search read the right MS1
  scan too). With the reader fix and ratio 3: 16,797 → 17,079 true CSMs at 1 %; Clasen
  batch 1 1,300 → 1,417 and batch 4 1,685 → 1,835, the eight non-FAIMS runs within ±1 %, the
  Eclipse run 2,816 → 2,797 (19 of its 26 lost CSMs a tie group at the 1 % edge). Without
  the reader fix the snap gave 16,813, as most precursors were looked for in the wrong scan.
  Ratio 10 gives 17,099. Held out: Clasen batch 1 well E5 2,000 → 2,190 (ratio 10: 2,134), a
  Clasen batch 2 run 363 → 380 true CSMs at actual 1 % (none accepted at 1 % either way),
  Eclipse replicate 2 3,044 → 3,054, ribosome DSBU replicate 2 2,453 → 2,441 (1.8 % → 1.9 %
  false), Beveridge DSS R2 unchanged.
- **Precursor error in the CSM score** (−w × |error − the run's median error|, measured
  offline on saved results): +1.2 % at w = 0.25 and +1.8 % at 0.5, but Clasen batch 4 loses at
  every weight because of the −20 ppm group above; with the m/z on the dominant peak it still
  loses at 0.5 and batch 1 loses at 0.25. A Gaussian log-likelihood term loses more. Not
  adopted.

`mat_dsbu` stays above target (2.8 % overall, 3.8 % inter). Most of its false inter matches are
half pairs, one peptide with a doublet and the other by mass, and several repeat one
E. coli pair (EFTS–RL23) that is not in the library; this may be carry-over.

## Rescoring (`--rescore`)

With `--xl --rescore` andes rescores the cross-link matches of a search with the Percolator
algorithm (Käll et al., Nat. Methods 2007,
[doi:10.1038/nmeth1113](https://doi.org/10.1038/nmeth1113)) [cite:kall2007_percolator], on its
native engine and per link class. One model scores the intra-protein links with every PIN
feature, one scores the inter-protein links without the features that compare a match with the
runner-up pair of its spectrum, and homotypic links keep the pair score. Each model is the mean
of 10 engine runs on the search's PIN, with the seeds 42 to 51 (or from the `--seed` of
`--percolator-args`). Since ef9b24f both models also train on the 20 fragment-evidence
columns of the PIN ([Fragment evidence in the PIN](#fragment-evidence-in-the-pin)); the tables
before that subsection are of 6b98a22, without them. Inter-links with a peptide that has a
near-identical copy in another target protein are written as `inter_ambiguous`, with their
score and no q-value, so none of them is accepted. The q-values are still the TT/TD/DD
estimates of each link class, ranked by the model's score. `andes cohort xl-fdr` runs the same
models over the tables of one or more searches. DOCS.md has the details. `--rescore` stays
opt-in for cross-links (below).

All 15 runs are high-resolution Orbitrap data (HCD or stepped HCD) with a ground-truth design, so
the false shares below come from the truth, not from an entrapment database. There is no
low-resolution or other kind of dataset, so the totals below are not a validated gain.

The arms, all searched with 4 threads
([`results/xl_rescore.json`](../results/xl_rescore.json) has every command, the binaries'
checksums and the host):

- **A**: the pair score, searched at 45ecd02 (the head of #617, before per-search rescoring).
- **A2**: the same search at 31a3eba, the first commit with per-search rescoring, without
  `--rescore`. It gives A's numbers on all 15 runs, and its tables are the input of the seed
  draws.
- **B**: the search at 31a3eba with `--rescore`: one model per class, seed 42.
- **One model, seeds 42, 1, 2, 3**: each A2 table rescored with `andes cohort xl-fdr
  --rescore-seed S` at 31a3eba (`rescore_seeds.py`). The cohort runs the models of a search's
  `--rescore` on that one table; with seed 42 it finds B's true CSMs on 13 of the 15 runs and 1
  and 2 fewer on the other two. It runs the engine with its default 3 threads.
- **Mean of 10, base seeds 1, 11, 21**: the same with the final code (6b98a22): members 1–10,
  11–20 and 21–30.

At 31a3eba `inter_ambiguous` still had q-values of its own class and could be accepted; at
6b98a22 it has none. Cells give true CSMs at andes q ≤ 1 %; the last two columns give the
actual false share and the worst link class (as in `compare.py`) of A and, as a range over the
three draws, of the mean of 10.

<!-- BEGIN generated: xl-rescore-main (docs/benchmarks/render.py) -->
| Dataset | A: pair score | one model, seeds 42 / 1 / 2 / 3 | mean of 10, base seeds 1 / 11 / 21 | false share: A; mean of 10 | worst class: A; mean of 10 |
|---|---:|---:|---:|---:|---:|
| bev_dsso_qe | 769 | 1,007 / 981 / 930 / 952 | 1,054 / 1,018 / 1,040 | 0.8 %; 0.7–0.8 % | 1.0 %; 1.0 % |
| bev_dsbu_qe | 563 | 649 / 736 / 293 / 667 | 756 / 738 / 732 | 0.4 %; 0.3 % | 0.4 %; 0.3 % |
| mat_dsso | 2,520 | 2,763 / 2,710 / 2,705 / 2,605 | 2,531 / 2,542 / 2,549 | 1.2 %; 1.1–1.2 % | 1.4 %; 1.2–1.4 % |
| cla_b1 | 1,403 | 1,434 / 1,373 / 1,420 / 1,440 | 1,434 / 1,425 / 1,441 | 0.0 %; 0.0 % | 0.0 %; 0.0 % |
| mat_dsbu | 2,417 | 2,311 / 2,656 / 2,726 / 2,619 | 2,464 / 2,471 / 2,504 | 2.6 %; 1.8–2.0 % | 3.0 %; 1.9–2.2 % |
| mat_dsbso | 2,190 | 2,267 / 2,124 / 2,201 / 2,336 | 2,392 / 2,327 / 2,331 | 0.9 %; 0.7–0.9 % | 1.2 %; 0.9–1.1 % |
| mat_dsso_hek | 816 | 786 / 806 / 722 / 773 | 839 / 856 / 853 | 0.5 %; 0.5–0.7 % | 0.5 %; 0.5–0.8 % |
| bev_dsso_lumos | 1,351 | 1,553 / 1,420 / 1,582 / 1,321 | 1,585 / 1,613 / 1,612 | 0.3 %; 0.3–0.4 % | 0.5 %; 0.5 % |
| cla_b4 | 1,824 | 2,126 / 2,031 / 2,054 / 2,122 | 2,154 / 2,178 / 2,126 | 0.0 %; 0.0 % | 0.0 %; 0.0 % |
| mat_dsso_eclipse | 2,801 | 2,985 / 2,985 / 2,989 / 3,002 | 3,004 / 3,012 / 3,009 | 1.5 %; 1.0–1.1 % | 1.8 %; 1.1–1.2 % |
| bev_dss_qe | 478 | 425 / 472 / 478 / 472 | 473 / 440 / 468 | 1.6 %; 1.7–1.8 % | 3.6 %; 3.6 % |
| **true CSMs at q ≤ 1 %** | **17,132** | 18,306 / 18,294 / 18,100 / 18,309 | **18,686 / 18,620 / 18,665** | 1.1 %; 0.8 % | |
| **true CSMs at actual 1 %** (`@act`) | 17,958 | 19,351 / 19,629 / 19,433 / 19,590 | 20,022 / 20,091 / 20,100 | | |
<!-- END generated: xl-rescore-main -->

The four held-out runs (`heldout.json`) were used only to confirm choices made on the eleven runs
above. Their result for the mean of 10 with option (a) (`inter_ambiguous` failing the worst-class
check) started the `inter_ambiguous` study, so they are not blind for that study.

<!-- BEGIN generated: xl-rescore-heldout (docs/benchmarks/render.py) -->
| Dataset | A: pair score | one model, seeds 42 / 1 / 2 / 3 | mean of 10, base seeds 1 / 11 / 21 | false share: A; mean of 10 | worst class: A; mean of 10 |
|---|---:|---:|---:|---:|---:|
| mat_dsbu_rep2 | 2,455 | 2,736 / 2,596 / 2,699 / 2,658 | 2,528 / 2,555 / 2,576 | 1.8 %; 1.2–1.4 % | 2.1 %; 1.4–1.6 % |
| mat_dsso_rep2 | 1,714 | 1,474 / 1,514 / 1,570 / 1,529 | 1,663 / 1,750 / 1,649 | 0.9 %; 0.6–0.7 % | 1.1 %; 0.6–0.8 % |
| mat_dsso_eclipse_rep2 | 2,995 | 3,057 / 3,032 / 3,040 / 3,006 | 3,083 / 3,071 / 3,091 | 1.3 %; 0.7–0.8 % | 1.6 %; 1.2 % |
| bev_dss_qe_r2 | 523 | 313 / 313 / 524 / 644 | 567 / 546 / 590 | 1.3 %; 1.2–1.3 % | 2.2 %; 2.2 % |
| **true CSMs at q ≤ 1 %** | **7,687** | 7,580 / 7,455 / 7,833 / 7,837 | **7,841 / 7,922 / 7,906** | 1.4 %; 0.9–1.0 % | |
| **true CSMs at actual 1 %** (`@act`) | 6,810 | 7,760 / 7,512 / 7,355 / 7,249 | 7,798 / 8,069 / 8,018 | | |
<!-- END generated: xl-rescore-heldout -->

- **Totals.** On the eleven runs the mean of 10 finds 18,620–18,686 true CSMs at 1 % against
  A's 17,132 (+8.7 % to +9.1 %), 20,022–20,100 at an actual 1 % against 17,958, at a pooled false
  share of 0.8 % against 1.1 %. On the held-out runs: 7,841–7,922 against 7,687 (+2.0 % to
  +3.1 %), and 7,798–8,069 at an actual 1 % against 6,810.
- **Runs below A.** `bev_dss_qe` (non-cleavable DSS) on all three draws, 440–473 against 478,
  and `mat_dsso_rep2` on two of three, 1,649 and 1,663 against 1,714 (1,750 on the third). Every
  other run is above A on every draw. The other DSS run, `bev_dss_qe_r2`, gains (546–590 against
  523).
- **False share.** It is at or below A's on 12 of the 15 runs on every draw; on `mat_dsso_hek`,
  `bev_dss_qe` and `bev_dsso_lumos` it is up to 0.2 points higher (`mat_dsso_hek` 0.7 % against
  0.5 % on one draw). The worst class is above A's only on `mat_dsso_hek`, 0.8 % against 0.5 %
  on one draw. `mat_dsbu` falls from 2.6 % to 1.8–2.0 % (worst class 3.0 % to 1.9–2.2 %).
- **One model** found more on `mat_dsso` (2,605–2,763) because it accepted 205–278
  `inter_ambiguous` CSMs there. The same class was accepted on `mat_dsbu` on three of four seeds
  at 5.2–6.5 % false, and on `mat_dsbu_rep2` on all four at 2.7–4.2 %, against A's worst class
  of 3.0 % and 2.1 %.

The seed spread before and after (each run's range over the draws, summed over the runs; one
model has four draws, the mean of 10 three):

<!-- BEGIN generated: xl-rescore-spread (docs/benchmarks/render.py) -->
| | one model, seeds 42 / 1 / 2 / 3 | mean of 10, base seeds 1 / 11 / 21 |
|---|---:|---:|
| 11 runs: true CSMs at q ≤ 1 %, lowest–highest draw | 18,100–18,309 | 18,620–18,686 |
| 11 runs: sum over runs of each run's range | 1,882 | 337 |
| 11 runs: runs below A, per draw | 3, 4, 2, 3 | 1, 1, 1 |
| 4 held-out runs: true CSMs at q ≤ 1 %, lowest–highest draw | 7,455–7,837 | 7,841–7,922 |
| 4 held-out runs: sum over runs of each run's range | 618 | 213 |
| 4 held-out runs: runs below A, per draw | 2, 2, 1, 1 | 1, 0, 1 |
<!-- END generated: xl-rescore-spread -->

With one model `bev_dsbu_qe` ranged from 293 to 736 true CSMs and `bev_dss_qe_r2` fell to 313
on two of four seeds; with the mean of 10 they range from 732 to 756 and from 546 to 590.

**Cost.** The rescoring step (the two model lines of the log) took 0.2–1.3 s per search with one
model and 2.0–10.0 s per run with the mean of 10 in the cohort runs; the whole cohort command
took 2.2–10.6 s. A search with the final code on `bev_dsso_qe` took 33.0 s wall, 67.4 s CPU and
949 MB, with a rescoring step of 3.8 s, against 29.2 s, 62.4 s, 948 MB and 0.4 s with one model;
it found 1,018 true CSMs, inside the three draws' 1,018–1,054. The host was a shared 4-core
cloud container, not the reference VM, and other jobs ran at the same time, so the times are
indicative only. `/usr/bin/time` was not available: wall, CPU and peak memory are `run.py`'s
(wait4 of the andes process).

<!-- BEGIN generated: xl-rescore-cost (docs/benchmarks/render.py) -->
| Dataset | search wall s (no rescoring / one model) | CPU s | peak RSS MB | rescoring step s, one model | rescoring step s, mean of 10 | cohort wall s, mean of 10 |
|---|---:|---:|---:|---:|---:|---:|
| bev_dsso_qe | 30.1 / 29.2 | 64.0 / 62.4 | 950 / 948 | 0.4 | 4.4 | 4.5–4.7 |
| bev_dsbu_qe | 20.8 / 21.8 | 45.8 / 42.3 | 1,439 / 1,301 | 0.4 | 2.6–2.8 | 2.7–3.0 |
| mat_dsso | 37.6 / 39.5 | 71.0 / 72.9 | 1,274 / 1,257 | 0.9 | 7.7–8.2 | 8.1–8.6 |
| cla_b1 | 31.2 / 31.8 | 49.5 / 50.1 | 962 / 982 | 0.7 | 5.7–6.0 | 6.0–6.3 |
| mat_dsbu | 41.2 / 48.9 | 73.1 / 76.1 | 1,166 / 1,224 | 1.1 | 8.0–8.8 | 8.5–9.2 |
| mat_dsbso | 32.9 / 33.8 | 55.2 / 54.1 | 1,128 / 1,130 | 1.0 | 5.8–6.7 | 6.2–7.1 |
| mat_dsso_hek | 53.0 / 59.3 | 94.3 / 96.4 | 1,984 / 2,017 | 0.9 | 6.8–8.9 | 7.4–9.4 |
| bev_dsso_lumos | 23.9 / 24.4 | 42.3 / 38.6 | 1,327 / 1,093 | 0.5 | 3.9–4.6 | 4.1–4.8 |
| cla_b4 | 29.4 / 41.2 | 73.4 / 70.8 | 1,063 / 1,134 | 1.2 | 7.9–10.0 | 8.5–10.6 |
| mat_dsso_eclipse | 47.0 / 42.4 | 62.1 / 60.3 | 1,486 / 1,501 | 0.8 | 6.8–8.8 | 7.3–9.2 |
| bev_dss_qe | 22.4 / 21.3 | 34.2 / 34.0 | 784 / 836 | 0.2 | 2.0–2.5 | 2.2–2.7 |
| mat_dsbu_rep2 | 43.2 / 44.1 | 60.1 / 60.7 | 1,305 / 1,529 | 1.1 | 6.9–7.3 | 7.3–7.7 |
| mat_dsso_rep2 | 42.7 / 45.3 | 55.6 / 57.0 | 1,110 / 1,139 | 1.2 | 7.1–7.3 | 7.5–7.7 |
| mat_dsso_eclipse_rep2 | 44.7 / 45.7 | 58.2 / 59.0 | 1,371 / 1,360 | 1.3 | 7.6–8.1 | 8.0–8.6 |
| bev_dss_qe_r2 | 26.7 / 27.8 | 32.8 / 39.3 | 911 / 966 | 0.6 | 3.9–4.2 | 4.1–4.4 |
<!-- END generated: xl-rescore-cost -->

### Decision record

The choices below were made offline, on saved results of the eleven runs, with a harness that
runs the native engine as andes does and recomputes andes' q-values. It reproduces andes
exactly: A and A2 in every field, the cohort tables of seeds 42 and 1 in every row's link,
score and q-value, the scores of B in every row, and later the true CSMs of the built 6b98a22
binary per run and class on all 15 runs. Each variant was measured over at least five seeds,
with `inter_ambiguous` in its own q-value class (option a below) unless said otherwise, and a
variant that looked better on seeds 1–5 was checked again on seeds 6–10. The held-out runs were
read once per decision, after the choice. The harness is not in the repository: the variants
table, the `inter_ambiguous` options table (except the rows named below it) and the fold-scaling
numbers are recorded in [`results/xl_rescore.json`](../results/xl_rescore.json)
(`offline_study`), not reproducible from the repository.

Variants on the eleven runs (recorded, not reproducible from the repository):

<!-- BEGIN generated: xl-rescore-variants (docs/benchmarks/render.py) -->
| variant | seeds | true CSMs at q ≤ 1 %, lowest / mean / highest | sum of per-run sd | runs below A on a seed or draw |
|---|---|---:|---:|---:|
| one model per class (31a3eba) | seeds 1–10 | 18,100 / 18,344 / 18,654 | 827 | 8 |
| one model per class (31a3eba) | seeds 1–30 | 17,909 / 18,328 / 18,848 | 877 | — |
| mean of 10 models (adopted) | 3 draws of 10 | 19,178 / 19,211 / 19,237 | 191 | 1 |
| mean of 5 models | 3 draws of 5 | 19,002 / 19,142 / 19,418 | 382 | 2 |
| mean of 10 within-class ranks | 3 draws of 10 | 19,143 / 19,172 / 19,189 | 198 | 1 |
| engine FDR 5 % for training and folds | seeds 1–10 | 18,175 / 18,564 / 18,848 | 654 | 5 |
| trained on TT against DD only | seeds 1–5 | 4,343 / 4,343 / 4,343 | — | 11 |
| TT against DD and TD − DD random TD rows | seeds 1–5 | 17,594 / 18,171 / 18,692 | — | 7 |
| each model on its own classes' rows | seeds 1–5 | 17,271 / 17,583 / 17,779 | — | 7 |
| as above, intra model on intra + homotypic rows | seeds 1–5 | 17,907 / 18,107 / 18,425 | — | 6 |
| rank average of model and pair score | seeds 1–10 | 17,952 / 18,279 / 18,499 | 480 | 6 |
| model or pair score per class, by AUC | seeds 1–10 | 17,951 / 18,237 / 18,695 | 779 | 6 |
<!-- END generated: xl-rescore-variants -->

The mean of 10 in this table gives `inter_ambiguous` its own q-values (option a); the final
code, with option (e4) below, finds 18,620–18,686 on the same runs.

- **One model per class** (31a3eba): 17,909–18,848 true CSMs over 30 seeds, with 8 of the 11
  runs below A on at least one of seeds 1–10; `bev_dsbu_qe` accepted no intra-link on seed 2.
  On the held-out runs 7,125–8,161 over 30 seeds, and `bev_dss_qe_r2` fell to 313, with no
  intra-link accepted, on 13 of 30. Replaced by the mean of 10.
- **Mean of k models** (adopted, k = 10). Averaging the models lowers the seed spread: the
  summed per-run sd is 877 for one model over 30 single seeds and 191 for the mean of 10 over
  three draws (three draws make that sd rough), and the total rises to 19,178–19,237. Five
  models leave twice the spread (382, also over three draws) and accept `mat_dsso_eclipse`'s
  `inter_ambiguous` at 7.1 % false on one draw. Averaging within-class ranks instead of scores
  is equivalent (19,143–19,189); the mean needs no ranking step. The size, 10, was fixed before
  any result, within a 10-fold engine-time budget.
- **Per-class pools** (each model trained only on its own classes' rows): the intra pools hold
  33–299 decoys (the TD and DD rows of the intra class), too few for the engine's per-fold
  scaling; `bev_dss_qe` accepted no intra-link on 3 of 5 seeds, and the false share or the worst
  class was more than 0.3 points above A's on 6 to 8 runs.
- **TT against DD labels**: the model learns "contains a target peptide", the TD matches rise
  to the top, and only homotypic links (on the pair score) are accepted: 4,343 on every seed.
  Training on DD plus TD − DD random TD rows gives 18,171 on average, 7 runs below A.
- **Engine FDR 5 %** (`-F 0.05 -t 0.05`, one model): 18,175–18,848 over ten seeds against one
  model's 18,100–18,654 at 1 %, summed sd 654 against 827, and the fallbacks to a single
  starting feature fall from 22 of 110 fits to 3. But `mat_dsbu`'s `inter_ambiguous` reached
  6.9 % false and `mat_dsso_hek` 0.9 % against A's 0.5 % on one seed, and the mean of 10 gains
  more with less than a third of the spread. FDR 5 % inside the ensemble is not measured.
- **Pair-score anchors**: the rank average of the model and the pair score cuts the spread by
  about 40 % (sd 480 against 827) but lowers the mean (18,279 against 18,344). It looked better
  than one model on seeds 1–5 (18,364 against 18,314) and worse on seeds 6–10 (18,194 against
  18,375). Choosing the model or the pair score per class by the whole class's AUC misses gains
  at the top: `bev_dsso_lumos` falls back to the pair score (1,351) on 9 of 10 seeds although
  one model adds up to 236 true CSMs there (−30 to +236 on those nine seeds, more than 100 on
  six).

The variants were judged on the eleven runs against five criteria set before the measurement:

1. the total true CSMs at q ≤ 1 % above A's on every seed or draw;
2. no run below A on any seed or draw by more than the seed noise (taken, when judging, as twice
   one model's per-run sd over seeds 1–10);
3. per run, the false share and the worst class each at most 0.3 points above A's;
4. gains in each of the three dataset families (Beveridge, Matzinger, Clasen);
5. no number tuned per run.

No variant met all five, and no improvement is claimed. Every variant failed (3). All but TT
against DD (which accepts only homotypic links, and failed (3) on `bev_dss_qe`) accepted
`mat_dsbu`'s `inter_ambiguous` on at least one seed or draw, at 5–8 % false against A's worst
class of 3.0 % (one model at seed 42 accepted none). The mean of 10 also failed (2) on
`bev_dss_qe`, 5 to 38 true CSMs below A on the three draws, and met (1), (4) and (5). The rank
average of model and pair score met (2) only through the wide noise band of one model; its
lowest seeds were below A on six runs and its mean below one model's. The mean of 10 replaced
the single model because it had the smallest spread, the fewest runs below A (one) and totals of
19,178–19,237; `--rescore` stays opt-in. On the held-out runs it was above A in total on every
draw, at a lower false share on every run, but `inter_ambiguous` again failed the worst-class
check on `mat_dsbu_rep2` (2.9–4.4 % on all draws) and `mat_dsso_eclipse_rep2` (5.9 % on one
draw). That result started the study below.

**`inter_ambiguous`.** The options below were scored with the mean of 10 (three draws) against
checks fixed before options (b), (d), (e1), (e2) and (e4) were computed: per run and draw, the
worst q-value class (S1), `inter` and `inter_ambiguous` together against A's `inter` (S2) and
the whole list (S3) each at most 0.3 points above A's. (a) was already known on all 15 runs and
(c) on the eleven (computed after the fact when the seed ensemble was judged), and the held-out
failure of (a) started this study, so the held-out check confirms the choice among options but
is not blind for (a). The eligible option is the one without a failed check on the eleven runs,
then the highest lowest total; the held-out runs were scored once, without changing the choice.
The checks are computed from the counts of each option and of A.

Options on the eleven and the held-out runs (recorded, not reproducible from the repository,
except two rows: (e4) is the mean-of-10 arms above, reproduced with `rescore_seeds.py` and the
6b98a22 binary; (a) can be rerun the same way with a 7c46da6 binary, which was not done for this
table):

<!-- BEGIN generated: xl-rescore-inter-ambiguous (docs/benchmarks/render.py) -->
| inter_ambiguous | 11 runs: true CSMs at q ≤ 1 %, draws 1 / 2 / 3 | failed checks | largest excess, points | held-out: true CSMs, draws 1 / 2 / 3 | held-out: failed checks |
|---|---:|---:|---:|---:|---:|
| (a) own q-value class (31a3eba, 7c46da6) | 19,237 / 19,178 / 19,218 | 3 | 3.3 | 8,323 / 8,156 / 8,207 | 4 |
| (b) merged into inter for the q-values | 19,907 / 19,683 / 19,845 | 8 | 0.6 | 8,418 / 8,472 / 8,342 | 0 |
| (c) own class, on the pair score | 18,942 / 18,876 / 18,921 | 3 | 1.0 | 7,841 / 7,922 / 7,906 | 0 |
| (d) the q-value of an inter row of the same score | 20,267 / 20,215 / 20,280 | 32 | 6.2 | 8,819 / 8,945 / 8,904 | 17 |
| (e1) the larger of a and d | 19,237 / 19,178 / 19,218 | 3 | 3.3 | 8,323 / 8,156 / 8,207 | 4 |
| (e2) own class only with at least 1,000 TT rows, else b | 19,237 / 19,178 / 19,218 | 3 | 3.3 | 8,323 / 8,156 / 8,207 | 4 |
| (e4) no q-value, never accepted (6b98a22) | 18,686 / 18,620 / 18,665 | 0 | — | 7,841 / 7,922 / 7,906 | 0 |
<!-- END generated: xl-rescore-inter-ambiguous -->

(e4) is the only option without a failed check on the eleven runs, and it has none on the
held-out runs either. Every decoy-based estimate of the class lets near-copy errors through:
accepted in its own class (a, e1, e2) the near-copy CSMs were up to 6.6 % false on the eleven
runs (5.9 % on the held-out runs), merged with `inter` (b) up to 7.8 % (8.4 %), on `inter`'s
curve (d) up to 8.3 % (10.2 %); their errors are mostly near-copies of the true partner, which
no decoy resembles. (b) fails 8 checks on two runs, by at most 0.6 points over the bound:
`mat_dsso_hek` on two draws (1.1–1.4 % against A's 0.5 % in the worst class and in `inter` with
`inter_ambiguous`, 1.0–1.2 % overall against 0.5 %) and `mat_dsso_eclipse` on one (2.1 % against
1.8 %). It finds 1,063–1,221 more true CSMs than (e4); it would need an estimator that sees
near-copy errors. The class is large (479–5,313 TT rows per run), so the size rule of (e2) never
applies where it matters. Without `--rescore` the near-copy CSMs stay in `inter`: in A they are
1.8–6.2 % false on the eleven runs and 2.1–7.6 % on the held-out runs, a known issue for a
separate decision.

**Open: the engine.** One model is seed-unstable because of how the engine joins its three
cross-validation folds. It (`crates/rescore/src/merge.rs`) rescales each fold so that the fold's
lowest score at q < 1 % (counting the decoys of all classes) becomes 0 and its median decoy −1;
with about 1,600–8,000 rows per fold (a third of the 4,719–23,889 CSMs a model trains on) that
point is the fold's first decoy, so folds get very different scales (`bev_dsbu_qe` at seed 2:
weights 0.42 and 1.06 on the same feature in two folds). And when the trained model finds fewer
test positives than its starting direction, the engine (`crates/rescore/src/cv.rs`) keeps that
direction, one feature chosen per fold: 7 of 55 intra and 15 of 55 inter fits at seeds 1–5. The
mean of 10 averages these effects out but does not remove them. Scaling each fold by its decoy
quantiles instead, offline with the same models (recorded, not reproducible from the
repository), raised one model's totals to 18,381–18,786 and cut the summed range over seeds 42,
1, 2 and 3 from 1,882 to 1,194; it is a diagnostic, not a validated change.

**Why `--rescore` stays opt-in.** With the models of 6b98a22 it lost on these runs: `bev_dss_qe`
is below A on all three draws and `mat_dsso_rep2` on two of three. With the fragment evidence
(below) no run is below A on any draw, but every run is high-resolution Orbitrap data and the
CSMs the fragment evidence adds are false more often than the rest. The open items are the fold
scaling and the single-feature fallback of the engine above, the engine FDR of 5 % inside the
ensemble, the near-copy CSMs that stay in `inter` without `--rescore`, and data of another kind.

### Fragment evidence in the PIN

From 17b5b28 on, the cross-link PIN has 20 fragment-evidence columns per CSM (DOCS.md,
"Fragment evidence in the cross-link PIN"): per peptide, how much of its b/y ladder, of its
fragments that carry the link and of the spectrum's ion current its fragments explain, and the
uniqueness, intensity rank and ppm error of those matches. At 17b5b28 no andes model trained on
them yet; since ef9b24f every class model does (V1 below). The search tables of 17b5b28 are
byte-identical to A2's on all 15 runs, so only the rescoring changes.

Three variants and the rule that picks one were fixed before V1 or V2 was measured on the
benchmark ([`results/xl_fragment_features.json`](../results/xl_fragment_features.json),
`criteria`). V0's numbers were already published, as the `ENSseed` arms above, and rules (2)
and (3) are set against them. One exploratory run came earlier (f3c1e35,
`earlier_measurement`): on `bev_dsso_qe`, with one model at seed 42, `--rescore` with the 20
columns accepted 567 intra TT CSMs at 1 % against 601 without them. That negative result did
not enter the rule; on the same run, with the mean of 10 over three draws, V1 accepts 634–656
intra TT CSMs against V0's 612–648.

- **V0**: the PIN without the 20 columns, which is the rescoring above (6b98a22).
- **V1**: all 20 columns in both class models.
- **V2**: 8 of them (`alpha_frag_linked`, `beta_frag_linked`, `min_frag_linked`,
  `alpha_frag_ppm`, `beta_frag_ppm`, `frag_ppm_diff`, `pair_frag_ion_current`,
  `shared_frag_ion_current`), the subset planned as safe for non-cleavable linkers.

Safety, per run and draw: the worst link class (S1), `inter` and `inter_ambiguous` together
against A's `inter` (S2) and the whole list (S3) each at most 0.3 points above A's false share.
V1 or V2 is adopted only if (1) it passes S1–S3 on all eleven runs and three draws; (2) its
lowest total of true CSMs at q ≤ 1 % over the draws is above V0's highest; and (3) on
`bev_dss_qe` (non-cleavable DSS, where fragment-intensity features had put intra CSMs false,
b80eee1) its highest intra false share is at most V0's highest plus V0's range over the draws,
and its lowest true CSMs at least V0's lowest minus V0's range. If both qualify, the one with
the higher lowest total; within 1 % of each other, V2 (fewer columns). If neither qualifies,
V0. The four held-out runs were then scored once, for all three variants, without changing the
choice.

Each variant ran the 17b5b28 table with the variant's PIN through `andes cohort xl-fdr` of the
6b98a22 build (it trains on whichever columns its PIN holds), with base seeds 1, 11 and 21
(members 1–10, 11–20, 21–30), joined and scored as `rescore_seeds.py` does, in the offline
harness that is not in the repository. Before V1 or V2 was computed, V0 reproduced the
mean-of-10 arms above byte for byte in all three output tables, on all 15 runs and draws; so
did the 17b5b28 build on the full PIN. V0 and V1 can be rerun from the repository with
`rescore_seeds.py`: the ef9b24f release build, run through `rescore_seeds.py`, gave the
harness's V1 numbers on all 15 runs and all three draws (`rule_build_check`), and its search
with `--rescore` on `bev_dss_qe` equals its cohort at seed 42. V2 is recorded, not
reproducible from the repository (no andes build trains on that subset). Cells give true CSMs
at andes q ≤ 1 % per draw; the last two columns give the actual false share and the worst link
class of A and, as a range over the draws, of each variant.

<!-- BEGIN generated: xl-frag-main (docs/benchmarks/render.py) -->
| Dataset | A: pair score | V0: without the columns (6b98a22) | V1: all 20 (adopted) | V2: 8 of the 20 | false share: A; V0; V1; V2 | worst class: A; V0; V1; V2 |
|---|---:|---:|---:|---:|---:|---:|
| bev_dsso_qe | 769 | 1,054 / 1,018 / 1,040 | 1,039 / 1,062 / 1,045 | 968 / 952 / 1,007 | 0.8 %; 0.7–0.8 %; 0.7–0.8 %; 0.6–0.7 % | 1.0 %; 1.0 %; 1.0 %; 1.0 % |
| bev_dsbu_qe | 563 | 756 / 738 / 732 | 796 / 808 / 802 | 782 / 815 / 807 | 0.4 %; 0.3 %; 0.4 %; 0.2–0.4 % | 0.4 %; 0.3 %; 0.4 %; 0.3–0.4 % |
| mat_dsso | 2,520 | 2,531 / 2,542 / 2,549 | 2,841 / 2,852 / 2,867 | 2,751 / 2,775 / 2,753 | 1.2 %; 1.1–1.2 %; 1.3–1.4 %; 0.8–0.9 % | 1.4 %; 1.2–1.4 %; 1.5–1.6 %; 0.8–1.0 % |
| cla_b1 | 1,403 | 1,434 / 1,425 / 1,441 | 1,467 / 1,474 / 1,470 | 1,444 / 1,461 / 1,454 | 0.0 %; 0.0 %; 0.0 %; 0.0 % | 0.0 %; 0.0 %; 0.0 %; 0.0 % |
| mat_dsbu | 2,417 | 2,464 / 2,471 / 2,504 | 2,953 / 2,945 / 2,957 | 2,765 / 2,773 / 2,751 | 2.6 %; 1.8–2.0 %; 2.4–2.7 %; 2.0–2.1 % | 3.0 %; 1.9–2.2 %; 2.7–3.0 %; 2.1–2.3 % |
| mat_dsbso | 2,190 | 2,392 / 2,327 / 2,331 | 2,798 / 2,765 / 2,771 | 2,685 / 2,620 / 2,644 | 0.9 %; 0.7–0.9 %; 0.9–1.2 %; 0.8–0.9 % | 1.2 %; 0.9–1.1 %; 1.1–1.5 %; 0.9–1.1 % |
| mat_dsso_hek | 816 | 839 / 856 / 853 | 1,004 / 1,015 / 1,014 | 965 / 951 / 952 | 0.5 %; 0.5–0.7 %; 0.4–0.5 %; 0.2–0.3 % | 0.5 %; 0.5–0.8 %; 0.5 %; 0.5 % |
| bev_dsso_lumos | 1,351 | 1,585 / 1,613 / 1,612 | 1,624 / 1,708 / 1,713 | 1,578 / 1,586 / 1,610 | 0.3 %; 0.3–0.4 %; 0.2–0.3 %; 0.3 % | 0.5 %; 0.5 %; 0.5 %; 0.5 % |
| cla_b4 | 1,824 | 2,154 / 2,178 / 2,126 | 2,357 / 2,344 / 2,347 | 2,234 / 2,230 / 2,262 | 0.0 %; 0.0 %; 0.0 %; 0.0 % | 0.0 %; 0.0 %; 0.0 %; 0.0 % |
| mat_dsso_eclipse | 2,801 | 3,004 / 3,012 / 3,009 | 3,223 / 3,210 / 3,217 | 3,154 / 3,163 / 3,149 | 1.5 %; 1.0–1.1 %; 1.3–1.5 %; 1.2–1.5 % | 1.8 %; 1.1–1.2 %; 1.6–1.8 %; 1.4–1.8 % |
| bev_dss_qe | 478 | 473 / 440 / 468 | 568 / 598 / 545 | 484 / 498 / 471 | 1.6 %; 1.7–1.8 %; 1.3–1.4 %; 1.6–1.7 % | 3.6 %; 3.6 %; 3.6 %; 3.6 % |
| **true CSMs at q ≤ 1 %** | **17,132** | **18,686 / 18,620 / 18,665** | **20,670 / 20,781 / 20,748** | **19,810 / 19,824 / 19,860** | 1.1 %; 0.8 %; 1.0–1.1 %; 0.8–0.9 % | |
| **true CSMs at actual 1 %** (`@act`) | 17,958 | 20,022 / 20,091 / 20,100 | 21,442 / 20,922 / 21,104 | 21,707 / 21,877 / 21,961 | | |
<!-- END generated: xl-frag-main -->

Held-out runs, scored once after the choice:

<!-- BEGIN generated: xl-frag-heldout (docs/benchmarks/render.py) -->
| Dataset | A: pair score | V0: without the columns (6b98a22) | V1: all 20 (adopted) | V2: 8 of the 20 | false share: A; V0; V1; V2 | worst class: A; V0; V1; V2 |
|---|---:|---:|---:|---:|---:|---:|
| mat_dsbu_rep2 | 2,455 | 2,528 / 2,555 / 2,576 | 2,794 / 2,812 / 2,839 | 2,685 / 2,682 / 2,705 | 1.8 %; 1.2–1.4 %; 1.1–1.5 %; 1.2–1.3 % | 2.1 %; 1.4–1.6 %; 1.2–1.7 %; 1.3–1.4 % |
| mat_dsso_rep2 | 1,714 | 1,663 / 1,750 / 1,649 | 2,029 / 2,045 / 2,056 | 1,912 / 1,931 / 1,928 | 0.9 %; 0.6–0.7 %; 0.8–0.9 %; 0.5 % | 1.1 %; 0.6–0.8 %; 0.9–1.0 %; 0.6 % |
| mat_dsso_eclipse_rep2 | 2,995 | 3,083 / 3,071 / 3,091 | 3,279 / 3,282 / 3,276 | 3,197 / 3,188 / 3,195 | 1.3 %; 0.7–0.8 %; 1.1–1.3 %; 0.8 % | 1.6 %; 1.2 %; 1.4–1.6 %; 1.2–2.0 % |
| bev_dss_qe_r2 | 523 | 567 / 546 / 590 | 665 / 720 / 649 | 636 / 517 / 644 | 1.3 %; 1.2–1.3 %; 1.0–1.1 %; 1.1–1.3 % | 2.2 %; 2.2 %; 2.2 %; 2.2 % |
| **true CSMs at q ≤ 1 %** | **7,687** | **7,841 / 7,922 / 7,906** | **8,767 / 8,859 / 8,820** | **8,430 / 8,318 / 8,472** | 1.4 %; 0.9–1.0 %; 1.1–1.2 %; 0.9 % | |
| **true CSMs at actual 1 %** (`@act`) | 6,810 | 7,798 / 8,069 / 8,018 | 8,938 / 8,891 / 8,815 | 8,635 / 8,576 / 8,627 | | |
<!-- END generated: xl-frag-heldout -->

The rule:

<!-- BEGIN generated: xl-frag-rule (docs/benchmarks/render.py) -->
| check | 11 runs: V1 | 11 runs: V2 | held-out: V1 | held-out: V2 |
|---|---:|---:|---:|---:|
| S1–S3 checks failed (of 3 × runs × draws) | 0 | 0 | 0 | 2 |
| (2) lowest total over the draws; V0's highest | 20,670; 18,686 (yes) | 19,810; 18,686 (yes) | 8,767; 7,922 (yes) | 8,318; 7,922 (yes) |
| (3a) non-cleavable DSS run: highest intra false share; V0's | 0.00 %; 0.00 % (yes) | 0.00 %; 0.00 % (yes) | 0.00 %; 0.00 % (yes) | 0.31 %; 0.00 % (**no**) |
| (3b) non-cleavable DSS run: lowest true CSMs; bound | 545; 407 (yes) | 471; 407 (yes) | 649; 502 (yes) | 517; 502 (yes) |
| qualifies | yes | yes | yes | **no** |
<!-- END generated: xl-frag-rule -->

Both V1 and V2 qualify on the eleven runs. V1's lowest total, 20,670, is 4.3 % above V2's
19,810, outside the 1 % band, so V1 was adopted. On the held-out runs V1 passes every check;
V2 fails S1 on `mat_dsso_eclipse_rep2` on two draws (2.00 % and 1.96 % against a bound of
1.92 %) and (3a) on `bev_dss_qe_r2` (0.31 % intra false share on one draw, against V0's 0 %).

- **Totals.** On the eleven runs V1 finds 20,670–20,781 true CSMs at 1 % against V0's
  18,620–18,686 and A's 17,132, and 20,922–21,442 at an actual 1 % against V0's
  20,022–20,100 and A's 17,958. On the held-out runs: 8,767–8,859 against 7,841–7,922 and
  7,687; at an actual 1 % 8,815–8,938 against 7,798–8,069 and 6,810. V1 is above A on every
  run and draw, `bev_dss_qe` included (545–598 against 478; V0 440–473).
- **Tightest margins of V1** on the eleven runs: `mat_dsbso` on draw 1, worst class and `inter`
  1.45 % against a bound of 1.50 % and overall 1.20 % against 1.25 %; `mat_dsso` on draw 3,
  worst class and `inter` 1.63 % against 1.71 %.

Accepted CSMs and false shares per link class and per pair kind (the PIN's `full_pair`: 1 for a
full pair, both peptides found by their doublets; 0, counted as "half pairs" here, for a half
pair, one peptide by its doublet and the other by mass, and for a match found without
doublets), summed over the runs, as a range over the draws. A has no pair kind; its class cells
are summed from its runs:

<!-- BEGIN generated: xl-frag-kinds (docs/benchmarks/render.py) -->
| | intra: accepted; false share | inter: accepted; false share | full pairs: accepted | full pairs: false share | half pairs: accepted | half pairs: false share | all: false share |
|---|---:|---:|---:|---:|---:|---:|---:|
| 11 runs: A | 4,905; 0.08 % | 8,028; 1.74 % | | | | | 1.06 % |
| 11 runs: V0 | 6,160–6,204; 0.11–0.13 % | 8,232–8,275; 1.28–1.34 % | 15,374–15,395 | 0.52–0.55 % | 3,401–3,445 | 2.15–2.18 % | 0.82–0.84 % |
| 11 runs: V1 | 6,623–6,761; 0.12–0.15 % | 9,854–9,895; 1.70–1.75 % | 16,568–16,641 | 0.58–0.59 % | 4,325–4,363 | 2.75–2.91 % | 1.03–1.07 % |
| 11 runs: V2 | 6,246–6,367; 0.11 % | 9,270–9,352; 1.22–1.42 % | 16,053–16,115 | 0.45–0.48 % | 3,897–3,950 | 2.23–2.61 % | 0.80–0.89 % |
| 4 held-out runs: A | 450; 0.67 % | 5,221; 1.67 % | | | | | 1.37 % |
| 4 held-out runs: V0 | 476–521; 0.58–0.63 % | 5,297–5,395; 0.96–1.12 % | 6,285–6,371 | 0.66–0.71 % | 1,623–1,672 | 1.85–2.09 % | 0.90–1.00 % |
| 4 held-out runs: V1 | 582–654; 0.31–0.34 % | 6,142–6,220; 1.27–1.38 % | 6,906–6,957 | 0.67–0.76 % | 1,958–2,029 | 2.60–2.66 % | 1.09–1.18 % |
| 4 held-out runs: V2 | 449–586; 0.67–1.05 % | 5,809–5,840; 0.91–0.94 % | 6,684–6,707 | 0.54–0.55 % | 1,698–1,842 | 2.18–2.23 % | 0.88–0.90 % |
<!-- END generated: xl-frag-kinds -->

What the rule did not weigh (reported, not criteria):

- **The CSMs V1 adds are false more often.** Matched by spectrum within each run, V1 accepts
  2,396–2,498 CSMs on the eleven runs per draw that V0 does not, of which 107–113 are false
  (4.3–4.7 %), against V0's overall 0.82–0.84 %, and drops 275–343 that V0 accepts, of which
  44–49 are false (12.8–17.4 %) (`added_dropped`). Net, V1 accepts 2,053–2,223 more CSMs and
  59–69 more false ones (2.8–3.4 % of the net gain), and its pooled false share, 1.03–1.07 %,
  is back at A's 1.06 %. Of the added CSMs, the inter-links are 6.1–6.3 % false (104–110 of
  1,712–1,735) and the intra-links 3 of 661–780; the half pairs with one peptide found by its
  doublet are 7.6–8.7 % false (68–76 of 871–890), the full pairs 2.5–2.8 % (36–40 of
  1,419–1,453), and the 89–160 matches without doublets none. On the held-out runs V1 adds
  1,046–1,071 CSMs, 3.9–4.6 % false, and drops 84–125, 17.6–21.5 % false. Over all accepted
  CSMs, the half-pair false share rises from 2.15–2.18 % (V0) to 2.75–2.91 % (held-out:
  1.85–2.09 % to 2.60–2.66 %), the full-pair one from 0.52–0.55 % to 0.58–0.59 %; the matches
  without doublets, counted with the half pairs in the table (V1 553–606 accepted, V0
  448–481), are 8 false on every draw for both (`pair_kind_split`). V2 accepts 1,141–1,228
  more CSMs than V0 and 1–24 more false ones (0.1–2.0 % of the net gain); its added and
  dropped CSMs were not split.
- **Inter-links.** At q ≤ 1 % V1's `inter` class is 1.70–1.75 % false on the eleven runs: A's
  level (1.74 %) and above the nominal 1 %, where V0's is 1.28–1.34 %, so V1 gives back what
  V0 had gained there. On the held-out runs it is 1.27–1.38 %, against V0's 0.96–1.12 % and
  A's 1.67 %.
- **`@act`** on the eleven runs is higher for V2 (21,707–21,961) than for V1. On `mat_dsbu`
  V1's is unstable: 1,581, 1,039 and 1,138 over the draws, two of three below V0's
  1,409–1,459 (V2 1,974–2,147). On the held-out runs V1's is the highest.
- **(3a) had no margin.** V0 had no false intra CSM on `bev_dss_qe` (nor on `bev_dss_qe_r2`)
  on any draw, so its bound was 0 + 0 and a single false intra CSM failed it.
- **Data.** All 15 runs are high-resolution Orbitrap data, searched and rescored without
  `--predict ms2`. Nothing was measured on low-resolution or other data, nor the 20 columns
  together with the fragment-intensity features of `--predict ms2` (a search with an
  MS-cleavable linker, whose separate `inter_ambiguous` model also trains on the columns since
  ef9b24f). So this is no validated gain, and `--rescore` stays opt-in.
- **Cost.** `cost` in the JSON records the wall time, CPU time and peak RSS of the 17b5b28
  searches next to A2's and of the ef9b24f cohort runs, but on a shared host while other jobs
  ran: F2's search wall time ranges from 0.61 to 1.26 times A2's over the runs, so what the
  fragment evidence costs the search was not measured. The ef9b24f cohort took 3.3–13.2 s per
  run and draw, at most 262 MB.
- **Held-out runs.** Read once, after the choice, to confirm it.
