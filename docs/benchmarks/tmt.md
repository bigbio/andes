# TMT quantification benchmarks

¹ single run: one search with one Percolator seed, or one tool output. andes ranges span seeds,
draws or runs. The run count behind the FragPipe and quantms knockout values and behind the
MaxQuant and SIMSI-Transfer match-between-runs rows is not recorded; those values are not marked.

## Knockout interference and extraction (PXD017803)

Setup: yeast triple knockout, TMTpro 16-plex; two files each of hrMS2, SPS-MS3 and RTS-MS3, as
mzML, with the kit impurity sheet. andes defaults including the quantification gate (precursor purity
≥ 0.7, Percolator PEP ≤ 0.05), `--rescore`, 16 threads, `0cfa03cc`, 2026-11-05. MaxQuant 2.7.0.0
run 2026-10-18 on vendor files (reporter intensity corrected, 1% PSM and protein FDR). FragPipe 21.1;
quantms (OpenMS IsobaricWorkflow, `96f263c`). Interference is the median ratio of knockout to
non-knockout channel intensity over PSMs of the three knocked-out proteins (lower is better; hrMS2
only scans whose window starts below 126 Th). Reporter extraction and impurity correction match OpenMS
IsobaricAnalyzer exactly on the same scans.

| acquisition | andes PSMs at 1% (quantified) | andes interference | no gate / purity ≥ 0.9 | MaxQuant PSMs; interference¹ | FragPipe | quantms | PSMs vs MaxQuant | interference vs MaxQuant / FragPipe / quantms |
|---|---:|---:|---|---|---:|---:|---|---|
| SPS-MS3 | 9,806 (8,635) | 0.062 | 0.117 / 0.023 | 6,883; 0.054 | 0.139 | 0.072 | 🟢 ahead | 🔴 behind / 🟢 well ahead / 🟢 ahead |
| RTS-MS3 | 14,270 (10,518) | 0.027 | 0.033 / 0.015 | 8,930; 0.038 | 0.055 | 0.037 | 🟢 well ahead | 🟢 ahead / 🟢 well ahead / 🟢 ahead |
| hrMS2 | 13,474 (3,481) | 0.192 | 0.202 / 0.135 | 9,677; 0.156 | 0.214 | 0.180 | 🟢 ahead | 🔴 behind / 🟢 ahead / 🟡 on par; with `--tmt-unmix on` 🟢 well ahead of all three |

![Knockout-channel interference by acquisition, with and without the quantification gate](https://andes.quantms.org/figures/tmt_interference.svg)

Figures: drawn by the site from `website/benchmarks.json`, which `render.py` writes from
[`results/`](results/).

- `--tmt-unmix on` on hrMS2 gives a median knockout ratio of 0.000 at a background CV of 0.123 (0.079
  without it).
- Few knockout PSMs stand behind each value (34–91 andes, 26–65 MaxQuant); read them as a direction.
  The tools do not quantify the same PSMs, and MaxQuant reports fewer PSMs at its own 1% FDP on all
  three sets.
- On hrMS2 only 4,502 of 13,474 andes PSMs have a reporter scan covering the reporter ions (3,481
  pass the gate; 388 fail purity, 633 fail PEP). On those reporter-bearing PSMs the evaluated counts
  are andes 3,278, FragPipe 3,038 and MaxQuant 2,241: 🟢 ahead of MaxQuant, 🟡 on par with FragPipe.

## Known ratios (PXD007683)

Setup: human + yeast TMT11 with known yeast ratios, 11 SPS-MS3 fractions, ion-trap CID MS2; andes
`00aadab8`, 2026-12-29, `--rescore`; MaxQuant 2.7.0.0, FragPipe 21.1 (without MSBooster) and quantms
as above. Every tool at 1% PSM and 1% protein FDR: andes PSMs of protein groups at q ≤ 0.01 after its
inference over the 11 fractions, the other tools by their own protein filter. The roll-up from PSMs to protein ratios is the
same code for all. Protein counts are the proteins with a PSM unique to them, yeast and human only. The impurity correction uses the TMT11 sheet for andes, MaxQuant and quantms; FragPipe
does not correct, and "andes, no correction" is the comparison with it. Yeast log2
ratios against the human-normalised expectation (A/B 1.078; A/C 1.688, nominal 3:1 = 1.585; B/C 0.610).

| metric | andes, default gate | andes, no gate | andes, no correction or gate | MaxQuant¹ | FragPipe¹ | quantms¹ |
|---|---:|---:|---:|---:|---:|---:|
| PSMs quantified | 138,140 | 152,681 | 152,681 | 97,107 | 127,918 | 112,461 |
| proteins (yeast / human) | 9,666 (1,558 / 8,108) | 9,842 (1,614 / 8,228) | 9,842 (1,614 / 8,228) | 8,386 (1,207 / 7,179) | 9,614 (1,564 / 8,050) | 9,226 (1,432 / 7,794) |
| yeast log2 ratio A/B / A/C / B/C | 1.192 / 1.587 / 0.398 | 1.159 / 1.539 / 0.375 | 1.074 / 1.497 / 0.420 | 1.263 / 1.700 / 0.424 | 1.092 / 1.536 / 0.431 | 1.239 / 1.650 / 0.411 |
| protein-level MAE A/B / A/C / B/C | 0.225 / 0.207 / 0.213 | 0.215 / 0.219 / 0.237 | 0.154 / 0.218 / 0.191 | 0.222 / 0.159 / 0.186 | 0.158 / 0.203 / 0.180 | 0.222 / 0.180 / 0.199 |

| andes, default gate, against | MaxQuant | FragPipe | quantms |
|---|---|---|---|
| PSMs quantified | 🟢 ahead (+42%) | 🟡 on par (+8%) | 🟢 ahead (+23%) |
| proteins | 🟢 ahead (+15%) | 🟡 on par | 🟡 on par (+5%) |
| MAE A/B / A/C / B/C | 🟡 on par / 🔴 behind / 🔴 behind | 🔴 behind / 🟡 on par / 🔴 behind | 🟡 on par / 🔴 behind / 🟡 on par |

- Without its gate andes quantifies 57% more PSMs than MaxQuant, 19% more than FragPipe and 36% more than
  quantms. That is not its default, so it is no verdict here.
- Up to `c8b1982d` andes left out the PSMs that rescoring had moved ahead of the search's first choice. With them
  it quantifies 3.4% more PSMs and 48 more proteins, and the ratio error changes by −0.001, +0.004 and +0.003
  (A/B, A/C, B/C).
- The 1% protein filter removes 0.6% of andes's PSMs. The comparison published before (10,797 proteins
  against MaxQuant's 8,427, which also counted 41 entries that are not one yeast or human protein) set andes at PSM FDR only against tools with a protein filter.
- Without impurity correction andes and FragPipe have the same ratio error within 8% on all three pairs, so most of the
  lead of FragPipe on A/B and B/C comes from the correction, not from the PSMs. Whether the sheet used is that of the kit lot is
  not known.
- MaxQuant's lower error on A/C and B/C is on 13% fewer proteins; the error on a common set of proteins was not measured.
- Cost at `0cfa03cc`, one process, 16 threads: 9.2 min and 17.8 GB.

### Protein groups and their error against FragPipe

Setup: the same 11 fractions searched by both tools on three databases with a peptide-level shuffled
entrapment; andes `00aadab8`, 2026-12-29, with predicted spectra switched on (`--rescore --predict rt,ms2`;
the default is `rt`), as FragPipe has them through MSBooster, Percolator over all fractions and protein
inference; FragPipe 21.1 with MSBooster 1.3.9 (the version bundled with 21.1 did not run on these files),
its own filter at 1% PSM and protein FDR. Ranges over the three databases, PSM counts are their mean.
Commands and the FragPipe workflow: [How to reproduce](reproduce.md#tmt-protein-groups-against-fragpipe).

| metric | andes, `--predict rt,ms2` | FragPipe | verdict | note |
|---|---:|---:|---|---|
| protein groups at 1% protein FDR | 9,921–9,952 | 9,739–9,776 | 🟡 on par | +2%; about 1,605 against 1,563 yeast groups (+3%) |
| PSMs in those groups | 150,582 | 132,262 | 🟢 ahead | +14% |
| protein-group FDP, paired estimator | 0.99–1.24% | 0.88–1.33% | 🟡 near nominal | both tools exceed 1.1% on two of three databases |
| PSM FDP within those groups | 0.12–0.17% | 0.12–0.17% | 🟢 on target | FragPipe on target |

Without MSBooster FragPipe finds 9,387–9,485 groups (FDP 1.00–1.10%). The known-ratio table above still
uses that run.

## Protein groups with reporters in MS2 (PXD014750)

Setup: six TMT11 hrMS2 files of human and yeast peptides, two databases with a peptide-level shuffled
entrapment; tools, settings (andes with `--predict rt,ms2`) and filters as in the comparison above. A group is
quantified when one of its PSMs reaches the purity cut, each tool by its own purity: at each tool's default cut
(0.7 for andes, 0.5 for FragPipe), and at 0.7 for both. Values for the two databases; andes `00aadab8`,
2026-12-29, FragPipe 2026-12-28.

| metric | andes, `--predict rt,ms2` | FragPipe | verdict | note |
|---|---:|---:|---|---|
| protein groups at 1% protein FDR | 4,990 / 4,992 | 5,184 / 5,157 | 🟡 on par | −3% |
| groups quantified, default purity cuts | 4,632 / 4,635 | 5,134 / 5,111 | 🔴 behind | FragPipe +10% to +11% |
| groups quantified, purity ≥ 0.7 in both | 4,632 / 4,635 | 4,948 / 4,924 | 🟡 on par | −6%, matched cut |
| PSMs in groups at 1% protein FDR | 194,903 / 194,583 | 187,967 / 188,940 | 🟡 on par | +3% to +4% |
| protein-group FDP, paired estimator | 0.76 / 1.36% | 1.35 / 0.74% | 🟡 near nominal | FragPipe near nominal; the two databases disagree for both tools |

- FragPipe's search of co-isolated peptides (DDA+) finds 6,863 / 6,845 groups (paired FDP 0.99% on both) on these
  files, 37–38% more than andes, which is 🔴 behind it. On PXD007683 it finds fewer than FragPipe's ordinary search
  (9,120 against 9,759, one database).
- The two tools compute purity differently, so the purity cut does not select the same scans.
- Protein ratios of the two tools were not compared on this set.

## Identification confidence in the TMT study step: PEP cut against PEP weight

Setup: `andes quant finalize` on a TMT study (per-run searches without rescoring, one pooled native
Percolator run, seed 42), the same pooled results in both arms. A: rows quantified at pooled PEP ≤ 0.05,
weight purity² (`71962a08`, the former `--tmt-max-pep`). B: every row at PSM q ≤ 0.01 quantified,
weight purity² × (1 − pooled PEP) (`30dd8216`). Proteins: unique peptides in a group at protein q ≤ 0.01,
summed reporter intensity × weight per plex. Null log2 ratios are median-centred per channel pair;
CIs are 500 bootstrap resamples over the proteins of both arms. Script: `tmt_study_precision.py`.
2026-11-21.

| dataset | metric | A: PEP ≤ 0.05 cut | B: 1 − PEP weight | verdict |
|---|---|---:|---:|---|
| PXD007683 (11 fractions, TMT11 SPS-MS3) | SD of null log2 ratio (126/127N, 128N/128C, 129N/129C, 130N/130C, 131N/131C), common proteins | 0.1527 | 0.1464 | 🟢 ahead: −0.0063, CI [−0.0085, −0.0043] |
| | robust SD / share \|x\| > 0.5 | 0.0894 / 1.19 % | 0.0875 / 1.11 % | 🟢 ahead |
| | proteins quantified | 9,769 | 9,798 | 🟡 on par: +29 |
| GTEx PXD016999 pilot (2 plexes × 12 fractions, two instruments) | SD of log2(126/131) (both the pooled reference), common proteins | 0.1883 | 0.1851 | 🟢 ahead: −0.0031, CI [−0.0056, −0.0001] |
| | robust SD / share \|x\| > 0.5 | 0.1190 / 2.46 % | 0.1154 / 2.30 % | 🟢 ahead |
| | Pearson of log2(sample/reference), same sample on both instruments, common proteins (3 samples) | 0.8410 / 0.8780 / 0.8121 | 0.8403 / 0.8747 / 0.8092 | 🟡 on par: −0.0007 to −0.0033, every CI includes 0 |
| | same, all proteins of each arm | 0.8437 (mean) | 0.8377 (mean) | 🟡 on par: B adds 97-99 proteins per sample |
| | blank-channel share (127N, intensity-weighted) | 0.031 % | 0.031 % | 🟡 on par |
| | proteins quantified | 8,408 | 8,444 | 🟡 on par: +36 |

B quantifies the PSMs above PEP 0.05 that A dropped (PXD007683 +5,593 rows, GTEx +8,117) at a weight
below 0.95 of their purity². Null precision improves on both sets; the cross-instrument correlation
is unchanged within the bootstrap interval on the common proteins and slightly lower over all of B's
proteins, which include the extra, lower-abundance ones.

## Match between runs for reporter ions (PXD014750, hrMS2)

Setup: opt-in `--tmt --mbr` (hrMS2 only; refused for SPS-MS3 and ion-trap MS2). Six files (three
TMT11 plexes of human and yeast peptides at changing mixing, each acquired twice), human + yeast +
entrapment database, `q ≤ 0.01`, `--rescore`, 16 threads; andes `0cfa03cc`, and
`00aadab8` (2026-12-29) for the rows marked current. Truth: human-only
peptides must be flat; yeast-only peptides must follow the plex's yeast profile. A value is wrong
when its factor-normalised, impurity-corrected profile deviates by more than 0.5 log2 (RMS); the
excess is the wrong rate of transferred values minus that of the tool's identified values at matched
species and signal. Only cells with a truth are scored, so denominators differ. MaxQuant and
SIMSI-Transfer rows are an earlier analysis of the same files with the same truth and threshold.
The andes `--mbr` figures marked "November" are from before `quant_q` counted wrong donor identities by
decoy donors and required the scan to match like an identified one; both changes accept fewer transfers
at `quant_q ≤ 0.01`. The effect of the first change on the six TMT11 hrMS2 runs of PXD014750 (human and
yeast, no isotope impurity correction, two shuffled entrapment databases, one run each):

| Database | Transfers before | Wrong donors before | Transfers after | Wrong donors after |
|---|---:|---:|---:|---:|
| shuffle 1 | 4,567 | 1.12% (0.50–1.85) | 3,085 | 0.47% (0.07–1.12) |
| shuffle 2 | 4,961 | 1.12% (0.62–1.66) | 3,535 | 0.41% (0.12–0.75) |

Wrong donors: entrapment share × (1 + T/E), T/E = 1.050, with a 95% bootstrap interval over
precursors.

The wrong-value rates were measured again with the settings, impurity sheet, truth and threshold of the
main table below, at `quant_q ≤ 0.01`, for four versions: before donor counting (andes `3d7d9fa9`,
run on 2026-12-27), with donor counting only (`17c607f9`, 2026-12-28), with the scan also required to match its library
spectrum as identified scans do (`c8b1982d`, 2026-12-28), and the current one (`00aadab8`, 2026-12-29), which
also identifies the scans whose accepted PSM the search had not ranked first, so that fewer are left to
transfer onto:

| Database | Version | Transfers | Scored | Wrong, transferred | Wrong, identified (matched) | Excess, points (95% CI) |
|---|---|---:|---:|---:|---:|---|
| shuffle 1 | before | 3,434 | 3,186 | 2.48% | 2.51% | −0.03 (−0.55 to +0.50) |
| shuffle 1 | donor counting | 1,606 | 1,523 | 1.58% | 1.64% | −0.06 (−0.67 to +0.56) |
| shuffle 1 | spectrum match | 574 | 548 | 0.91% | 0.76% | +0.15 (−0.53 to +1.01) |
| shuffle 1 | current | 299 | 287 | 0.70% | 0.80% | −0.10 (−0.86 to +1.05) |
| shuffle 2 | before | 4,511 | 4,056 | 2.74% | 2.71% | +0.03 (−0.43 to +0.51) |
| shuffle 2 | donor counting | 2,897 | 2,686 | 2.08% | 2.18% | −0.09 (−0.58 to +0.46) |
| shuffle 2 | spectrum match | 343 | 327 | 0.92% | 0.75% | +0.17 (−0.73 to +1.26) |
| shuffle 2 | current | 169 | 164 | 0.61% | 1.01% | −0.40 (−1.23 to +0.97) |

Without the `quant_q` limit the excess at `c8b1982d` is +0.51 (+0.08 to +0.96) and +0.61 (+0.16 to +1.07) points. Wrong
donors among the accepted transfers (entrapment share × 2.056): 0.1% and 1.2% with donor counting only,
0.7% and 1.2% with the spectrum match, and 0.7% and 0% in the current version, which rests on one entrapment
transfer and none. The number
accepted depends strongly on the entrapment database.

**Ratio compression, which the wrong-value rate does not show.** About 97% of the scored transfers are
human peptides, whose true profile is flat, and yeast peptides are scored only when their identified
PSMs already follow the yeast profile. The ratio kept by a yeast transfer is the slope of its log2
profile on the yeast profile of its plex, divided by the slope of the same peptide identified in other
runs (1 = the same ratio, 0 = flat). Medians with 95% bootstrap intervals:

| Database | Transfers | Donor counting: yeast transfers | Ratio kept | Spectrum match: yeast transfers | Ratio kept | Current: yeast transfers | Ratio kept |
|---|---|---:|---:|---:|---:|---:|---:|
| shuffle 1 | all candidates | 298 | 0.58 (0.49–0.65) | 298 | 0.58 (0.49–0.65) | 259 | 0.56 (0.45–0.62) |
| shuffle 1 | `quant_q ≤ 0.01` | 62 | 0.57 (0.46–0.70) | 26 | 0.85 (0.75–0.95) | 15 | 0.92 (0.72–0.99) |
| shuffle 2 | all candidates | 298 | 0.57 (0.49–0.64) | 298 | 0.57 (0.49–0.64) | 247 | 0.53 (0.41–0.59) |
| shuffle 2 | `quant_q ≤ 0.01` | 115 | 0.62 (0.56–0.72) | 23 | 0.80 (0.73–0.90) | 10 | 0.55 (0.30–0.82) |

Identified yeast PSMs score 0.99 and 1.00 on the same measure. The compression comes from scans that
match the library spectrum less well than identified scans do: the ratio kept rises from 0.21 for
spectral angles up to 0.2 to 0.92 above 0.94. The current version accepts 81% and 94% fewer transfers than
donor counting. It rests on 15 and 10 yeast transfers, too few to tell its ratio from that of the version before;
in the second database they keep about half of the ratio.

Transfers also have to pass the quantification gate of identified PSMs (purity ≥ 0.7). That leaves 161
(shuffle 1) and 90 (shuffle 2) transfers for the protein quantities, 335 and 224 at `c8b1982d`, 721 and 1,552
with donor counting only. Identified PSMs at 1% rose by 2,515 and 2,712 at the same time.

A second design, PXD020815 (nine TMTpro hrMS2 runs of human and yeast peptides, two shuffled entrapment
databases), was measured on 2026-12-27 with development builds that are not in the repository history.
The build of the current method has the same transfer model as `c8b1982d`, but still let identified scans
without reporter signal serve as references. Donor counting only accepted no transfer; the current
method accepts 357 and 323, which keep 0.94 and 0.92 of the ratio, as all candidates of these runs do
(0.92 and 0.93). In the first database 9 of the 357 come from entrapment
donors (4 precursors), an estimated 5.2% of wrong donors, against 0% in the second: with few accepted
transfers the wrong-donor share is uncertain, and it can exceed the nominal 1%.

| tool | MBR | identified rows | transferred | wrong, transferred | wrong, identified (matched) | excess, points (95% CI) |
|---|---|---:|---:|---:|---:|---|
| andes `--tmt` | off | 199,730 | 0 | — | 1.96% (all scored rows) | — |
| andes `--tmt --mbr`, all candidates | on | 199,730 | 7,841 (6,260 scored) | 3.90% | 3.50% | +0.40 (−0.04 to +0.89) |
| andes `--tmt --mbr`, `quant_q ≤ 0.01`, November | on | 199,730 | 3,636 (3,267 scored) | 2.79% | 2.84% | −0.05 (−0.56 to +0.51) |
| andes `--tmt --mbr`, `quant_q ≤ 0.01`, current (`00aadab8`), shuffle 1 / shuffle 2 | on | 193,965 / 194,527 | 299 (287 scored) / 169 (164 scored) | 0.70% / 0.61% | 0.80% / 1.01% | −0.10 (−0.86 to +1.05) / −0.40 (−1.23 to +0.97) |
| MaxQuant 2.7.0.0 | on | 137,539 evidence rows | 7,499 cells | 3.77% | 2.24% | +1.53 (+1.11 to +1.98) |
| MaxQuant 2.7.0.0 | off | 137,539 evidence rows | 0 | — | — | — |
| SIMSI-Transfer 0.8.0 (MaRaCluster 1.04.1), p10 | on | MaxQuant scans | 16,511 cells | 2.25% | 1.85% | +0.40 (+0.18 to +0.64) |

Verdicts, by the 95% intervals of the excess (rule in [Methods](methods.md#verdicts)) and by cells
transferred:

| andes | vs MaxQuant 2.7.0.0 | vs SIMSI-Transfer | note |
|---|---|---|---|
| `--mbr`, all candidates: excess | 🟢 ahead | 🟡 on par | |
| `--mbr`, `quant_q ≤ 0.01`: excess | 🟢 ahead | 🟡 on par | the upper limits, +1.05 and +0.97, are just below MaxQuant's lower limit of +1.11 |
| `--mbr`, `quant_q ≤ 0.01`: cells transferred | 🔴 well behind | 🔴 well behind | 169–299 against 7,499 and 16,511; opt-in mode |

- Wrong donor identities, November: entrapment peptides are 1.6% of the 3,636 accepted andes transfers and 1.7%
  of the 7,841 candidates. The entrapment is a 1:1 peptide shuffle, so the FDP is that share times
  1 + T/E ≈ 2 (rule in [Methods](methods.md#method-notes)): about 3.2% of the accepted transfers (some
  116) and 3.4% of the candidates. 🔴 above the nominal 1%: `quant_q` as measured here removed almost
  no wrong donors. The wrong-value rates in the table do not show this error.
- November: `--mbr` adds 3.9% rows (1.8% at `quant_q ≤ 0.01`). PSMs through the quantification gate: 131,161
  without it, 134,797 with it. Cost with the flag off 3.4k CPU-s, 8.0 min, 14.6 GB; with it 3.7k
  CPU-s, 8.4 min, 14.6 GB (one run each, one node type).
- The MaxQuant row counts all evidence rows of the types that carry an MS/MS scan, before reverse and
  contaminant hits are removed (isobaric MBR as in MaxQuant ≥ 1.6.12.0: `MULTI-MATCH-MSMS` rows); andes
  counts PSMs at `q ≤ 0.01`.
