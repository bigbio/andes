# TMT quantification benchmarks

¹ single run: one search with one Percolator seed, or one tool output. andes ranges span seeds,
draws or runs. The run count behind the FragPipe and quantms knockout values and behind the
MaxQuant and SIMSI-Transfer match-between-runs rows is not recorded; those values are not marked.

## Knockout interference and extraction (PXD017803)

Setup: yeast triple knockout, TMTpro 16-plex; two files each of hrMS2, SPS-MS3 and RTS-MS3, as
mzML, with the default TMTpro 16-plex impurity matrix of OpenMS. andes quantified the PSMs with precursor purity
≥ 0.7 and Percolator PEP ≤ 0.05 (the gate below; current andes writes every PSM and leaves the filter to
the roll-up), `--rescore`, 16 threads, `0cfa03cc`, 2026-11-05. MaxQuant 2.7.0.0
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

- `--tmt-unmix on` on hrMS2 lowers the median knockout ratio from 0.184–0.187 to 0.002–0.003 and
  raises the background CV ([definition](methods.md#method-notes)) from 0.080–0.081 to 0.115–0.117. Both values come from the same searches:
  the ratio from the 37–38 knockout PSMs that pass the gate, the CV from the PSMs of the other proteins
  that pass it; ranges over five decoy seeds, `22c5b612`,
  2026-12-30, 16 threads, with `--predict rt,ms2` ([command](reproduce.md#tmt-knockout-commands-not-a-tested-script)).
  One search of the two files takes 3.9–4.0 s wall, 30–31 s CPU and 0.9–1.0 GB on a shared compute
  node, not the reference VM (AMD EPYC 9555, 128 logical cores, 755 GiB RAM, RHEL 9.8, several
  searches at once).
  The gated 0.192 in the table is the search of 2026-11-05 without predicted spectra, and the 0.202
  beside it is that search without the gate. `auto` learns a strength of 1.00 on both files and gives
  the same values (two seeds).
- Few knockout PSMs stand behind each value (34–91 andes, 26–65 MaxQuant); read them as a direction.
  The tools do not quantify the same PSMs, and MaxQuant reports fewer PSMs at its own 1% FDP on all
  three sets.
- On hrMS2 only 4,502 of 13,474 andes PSMs have a reporter scan covering the reporter ions (3,481
  pass the gate; 388 fail purity, 633 fail PEP). On those reporter-bearing PSMs the evaluated counts
  are andes 3,278, FragPipe 3,038 and MaxQuant 2,241: 🟢 ahead of MaxQuant, 🟡 on par with FragPipe.

## Known ratios (nine datasets)

Setup: yeast at known amounts in a constant human or mouse background, 45 acquisitions in 16 sets, TMT10 to TMTpro 18-plex,
reporters in MS2 and in MS3. andes is the merge of #740 (`36a4e2ef`) and #745 (`bfe02b51`), 2026-12-31, on the vendor files with
`--rescore --predict rt,ms2`, five decoy seeds; proteins are summarised by mokume, the merge of bigbio/mokume#182 (`efcaa41e`) and
bigbio/mokume#183 (`c5470ea1`), with `--quant-method vref-median`. FragPipe 21.1 with MSBooster and MaxQuant 2.7.0.0, one run
each, are read from their own tables, and a protein is a gene for every tool. All three searched the same databases with the same modifications at 1% PSM and 1%
protein FDR, and none used an impurity sheet. What the measures mean: [Methods](methods.md#method-notes); commands:
[How to reproduce](reproduce.md#tmt-known-ratios-commands-scorer-tested-on-synthetic-data).

| dataset | sample | sets |
|---|---|---|
| PXD007683 | TMT11, yeast 10%, 5% and 3.3% of the protein | 11 fractions, SPS-MS3 |
| PXD020815 | TMTpro 16-plex, 20-fold range in five amounts | nine files, MS2; six single runs, SPS-MS3 |
| PXD040449 | TMTpro 16-plex, yeast 6 : 9 : 12 | six files, MS2 |
| PXD027248 | TMT10, yeast 5%, 10% and 30% | 15 fractions, SPS-MS3 |
| PXD036799 | TMTpro 16-plex, up to 32-fold, yeast from seven media in mouse plasma | plexes 1, 2, 4 and 6, FAIMS, RTS-MS3 |
| PXD021661 | TMTpro 16-plex, yeast 1 : 5 : 10 | two MS2 and four MS3 acquisitions |
| PXD043660 | TMTpro 16-plex, yeast 1 : 1.5 : 3 : 5 | Eclipse and Ascend, four MS2 and four RTS-MS3 acquisitions |
| PXD008259 | TMT10, 32-fold and 100-fold range in mouse, no replicate channels | four MS2 and four MS3 acquisitions |
| PXD062540 | TMTpro 18-plex, yeast 1 : 5 : 10 | Orbitrap Fusion Lumos and Ascend, three MS2 and three SPS-MS3 runs each |

Every cell is andes over the other tool with its 95% interval over proteins. An error under 1 and counts above 1 favour andes.
The error is that of the changed proteins both tools quantify. Verdicts follow the range over the seeds.

<!-- BEGIN generated: tmt-ratios-fragpipe (docs/benchmarks/render.py) -->
| set | ratio error, andes / FragPipe | changed proteins found, andes / FragPipe | protein values, andes / FragPipe | verdict: error / found / values |
|---|---:|---:|---:|---|
| PXD007683 MS3 | 0.945 (0.912–0.976) | 1.180 (1.150–1.212) | 1.071 (1.064–1.077) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD020815 MS2 | 0.929 (0.916–0.941) | 1.115 (1.066–1.174) | 1.030 (1.017–1.042) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD040449 MS2 | 0.908 (0.889–0.929) | 1.092 (1.056–1.129) | 1.022 (1.013–1.031) | 🟡 on par / 🟡 on par / 🟡 on par |
| PXD027248 MS3 | 0.834 (0.812–0.865) | 1.204 (1.180–1.231) | 1.098 (1.089–1.106) | 🟢 ahead / 🟢 ahead / 🟡 on par |
| PXD036799 MS3 | 0.969 (0.958–0.977) | 1.020 (0.986–1.054) | 0.979 (0.961–0.999) | 🟡 on par / 🟡 on par / 🟡 on par |
| PXD021661 MS2 | 0.916 (0.887–0.944) | 1.112 (1.078–1.150) | 1.040 (1.032–1.047) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD021661 MS3 | 0.795 (0.770–0.844) | 1.162 (1.125–1.202) | 1.067 (1.059–1.076) | 🟢 ahead / 🟢 ahead / 🟡 on par |
| PXD043660 MS2 | 0.962 (0.940–0.978) | 1.141 (1.074–1.222) | 1.003 (0.993–1.012) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD043660 MS3 | 0.957 (0.923–0.999) | 1.147 (1.090–1.212) | 1.034 (1.024–1.044) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD008259 MS2 | 0.923 (0.916–0.928) | 1.085 (1.011–1.162) | 1.025 (1.014–1.037) | 🟡 on par / 🟡 on par / 🟡 on par |
| PXD008259 MS3 | 0.852 (0.838–0.865) | 0.983 (0.949–1.025) | 1.055 (1.042–1.069) | 🟢 ahead / 🟡 on par / 🟡 on par |
| PXD020815 MS3 | 0.866 (0.854–0.885) | 1.088 (1.069–1.109) | 1.049 (1.042–1.056) | 🟢 ahead / 🟡 on par / 🟡 on par |
| PXD062540 Lumos MS2 | 0.863 (0.821–0.899) | 1.138 (1.093–1.188) | 1.020 (1.011–1.028) | 🟢 ahead / 🟢 ahead / 🟡 on par |
| PXD062540 Lumos SPS-MS3 | 0.858 (0.780–0.918) | 1.152 (1.101–1.213) | 1.043 (1.032–1.056) | 🟢 ahead / 🟢 ahead / 🟡 on par |
| PXD062540 Ascend MS2 | 0.942 (0.912–0.970) | 1.143 (1.099–1.188) | 1.035 (1.027–1.044) | 🟡 on par / 🟢 ahead / 🟡 on par |
| PXD062540 Ascend SPS-MS3 | 0.819 (0.756–0.885) | 1.175 (1.120–1.235) | 1.050 (1.039–1.063) | 🟢 ahead / 🟢 ahead / 🟡 on par |
| **all 16 sets** | 0.894 (0.886–0.903) | 1.120 (1.108–1.133) | 1.038 (1.036–1.041) | 🟢 ahead / 🟢 ahead / 🟡 on par |
<!-- END generated: tmt-ratios-fragpipe -->

<!-- BEGIN generated: tmt-ratios-maxquant (docs/benchmarks/render.py) -->
| set | ratio error, andes / MaxQuant | changed proteins found, andes / MaxQuant | protein values, andes / MaxQuant | verdict: error / found / values |
|---|---:|---:|---:|---|
| PXD007683 MS3 | 0.924 (0.908–0.945) | 1.344 (1.307–1.387) | 1.192 (1.181–1.202) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD020815 MS2 | 0.958 (0.939–0.975) | 1.125 (1.068–1.181) | 1.288 (1.264–1.312) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD040449 MS2 | 0.930 (0.904–0.953) | 1.465 (1.397–1.536) | 1.275 (1.259–1.293) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD027248 MS3 | 0.992 (0.938–1.019) | 1.341 (1.310–1.374) | 1.223 (1.211–1.235) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD036799 MS3 | 0.734 (0.723–0.744) | 1.314 (1.244–1.389) | 1.274 (1.236–1.316) | 🟢 ahead / 🟢 ahead / 🟢 ahead |
| PXD021661 MS2 | 0.893 (0.860–0.932) | 1.416 (1.349–1.490) | 1.385 (1.365–1.405) | 🟢 ahead / 🟢 ahead / 🟢 ahead |
| PXD021661 MS3 | 0.905 (0.860–0.948) | 1.313 (1.264–1.360) | 1.350 (1.333–1.369) | 🟢 ahead / 🟢 ahead / 🟢 ahead |
| PXD043660 MS2 | 0.981 (0.946–1.009) | 1.276 (1.196–1.381) | 1.475 (1.444–1.508) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD043660 MS3 | 1.072 (1.015–1.164) | 1.569 (1.448–1.711) | 1.630 (1.587–1.673) | 🟡 on par / 🟢 well ahead / 🟢 well ahead |
| PXD008259 MS2 | 1.002 (0.996–1.014) | 0.905 (0.841–0.977) | 1.309 (1.286–1.335) | 🟡 on par / 🟡 on par / 🟢 ahead |
| PXD008259 MS3 | 0.956 (0.937–0.976) | 1.175 (1.110–1.258) | 1.257 (1.233–1.282) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD020815 MS3 | 1.020 (0.992–1.041) | 1.318 (1.294–1.349) | 1.388 (1.374–1.402) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD062540 Lumos MS2 | 0.912 (0.861–0.954) | 1.329 (1.268–1.404) | 1.353 (1.332–1.374) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD062540 Lumos SPS-MS3 | 1.037 (0.909–1.126) | 1.290 (1.223–1.372) | 1.298 (1.277–1.321) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD062540 Ascend MS2 | 0.992 (0.951–1.028) | 1.256 (1.209–1.306) | 1.216 (1.201–1.232) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| PXD062540 Ascend SPS-MS3 | 1.033 (0.940–1.099) | 1.306 (1.237–1.379) | 1.327 (1.303–1.352) | 🟡 on par / 🟢 ahead / 🟢 ahead |
| **all 16 sets** | 0.956 (0.942–0.964) | 1.288 (1.270–1.306) | 1.323 (1.317–1.329) | 🟡 on par / 🟢 ahead / 🟢 ahead |
<!-- END generated: tmt-ratios-maxquant -->

The values themselves, each as andes / FragPipe / MaxQuant (andes: range over the seeds). Error and share kept are those of all
the proteins a tool quantifies, so a tool that quantifies fewer and stronger proteins reads better here:

<!-- BEGIN generated: tmt-ratios-values (docs/benchmarks/render.py) -->
| set | protein values | ratio error, own proteins | share of the true ratio kept |
|---|---:|---:|---:|
| PXD007683 MS3 | 9,730–9,781 / 9,115 / 8,190 | 0.119 / 0.124 / 0.112 | 0.97–0.98 / 0.94 / 1.00 |
| PXD020815 MS2 | 3,613–3,660 / 3,530 / 2,822 | 0.853–0.855 / 0.922 / 0.839 | 0.46 / 0.41 / 0.47 |
| PXD040449 MS2 | 5,897–5,976 / 5,797 / 4,644 | 0.178–0.179 / 0.197 / 0.179 | 0.59 / 0.54 / 0.58 |
| PXD027248 MS3 | 9,761–9,823 / 8,929 / 8,014 | 0.313–0.319 / 0.360 / 0.256 | 0.78 / 0.74 / 0.82 |
| PXD036799 MS3 | 4,528–4,599 / 4,646 / 3,572 | 0.865–0.869 / 0.888 / 1.149 | 0.65 / 0.64 / 0.61 |
| PXD021661 MS2 | 8,736–8,773 / 8,420 / 6,323 | 0.690–0.694 / 0.755 / 0.651 | 0.61–0.62 / 0.54 / 0.67 |
| PXD021661 MS3 | 12,193–12,290 / 11,461 / 9,059 | 0.259–0.264 / 0.326 / 0.233 | 0.85 / 0.80 / 0.88 |
| PXD043660 MS2 | 8,420–8,534 / 8,470 / 5,759 | 0.520–0.523 / 0.563 / 0.497 | 0.42–0.43 / 0.38 / 0.45 |
| PXD043660 MS3 | 7,754–7,795 / 7,522 / 4,772 | 0.229–0.231 / 0.244 / 0.189 | 0.81–0.82 / 0.80 / 0.85 |
| PXD008259 MS2 | 7,640–7,823 / 7,535 / 5,902 | 1.145–1.155 / 1.239 / 1.099 | 0.46 / 0.42 / 0.49 |
| PXD008259 MS3 | 5,264–5,353 / 5,031 / 4,223 | 0.420–0.427 / 0.490 / 0.410 | 0.82 / 0.78 / 0.83 |
| PXD020815 MS3 | 20,516–20,719 / 19,620 / 14,832 | 0.308–0.310 / 0.351 / 0.252 | 0.84 / 0.80 / 0.88 |
| PXD062540 Lumos MS2 | 9,647–9,756 / 9,525 / 7,180 | 0.595–0.603 / 0.716 / 0.501 | 0.59–0.60 / 0.51 / 0.66 |
| PXD062540 Lumos SPS-MS3 | 6,176–6,236 / 5,936 / 4,770 | 0.259–0.264 / 0.327 / 0.182 | 0.85–0.86 / 0.80 / 0.90 |
| PXD062540 Ascend MS2 | 9,362–9,441 / 9,080 / 7,730 | 0.575–0.582 / 0.637 / 0.510 | 0.61 / 0.56 / 0.65 |
| PXD062540 Ascend SPS-MS3 | 7,000–7,073 / 6,699 / 5,300 | 0.286–0.291 / 0.375 / 0.197 | 0.81–0.82 / 0.75 / 0.87 |
<!-- END generated: tmt-ratios-values -->

- Over the 16 sets the error of andes is 11% below FragPipe's and 4% below MaxQuant's; it finds 12% and 29% more of the changed
  proteins and quantifies 4% and 32% more protein values.
- Where andes is not ahead: MaxQuant has the lower error on PXD043660 MS3 (andes 7% higher) and finds more changes on PXD008259
  MS2 (andes 10% fewer); FragPipe quantifies more values on PXD036799 (andes 2% fewer) and is level in changes found on
  PXD008259 MS3 and PXD036799. The error against MaxQuant is level, by its interval, on seven sets.
- Every tool compresses the ratios. andes keeps more of the true ratio than FragPipe on all 16 sets and less than MaxQuant on 14.
- Small changes are harder for andes. PXD008259 is scored on two-fold and larger steps; scored on the steps 1, 1.25, 1.5, 1.75, 2
  and 4 of its 32-fold samples instead (100-fold samples unchanged), andes finds 8% fewer changes than FragPipe in MS3 (1% more in MS2) and 13% fewer than
  MaxQuant in MS2 (8% more in MS3).
- Entrapment groups are 0.65–0.69% of the accepted protein groups for andes, 0.63% for FragPipe and 0.70% for MaxQuant. With one
  shuffled entry per protein the combined estimate of the false share, an upper bound, is twice that: 1.3–1.4%, 1.3% and 1.4%.
- Twelve sets were used while the workflow was developed. PXD062540 was not: its four sets were first scored with the workflow
  fixed, before the change of #745 was added. On them andes over FragPipe is 0.869 in error, 1.152 in changes and 1.037 in
  values; over MaxQuant 0.995, 1.295 and 1.298.
- FragPipe and MaxQuant were run once per set. MaxQuant ran without correction factors, as the other two tools; FragPipe 21.1
  is not the newest version.
- Time and memory, 16 threads, sum over the 45 acquisitions and highest peak: andes with mokume 21 min and 19.6 GB, FragPipe
  110 min and 35.0 GB (without the conversion to mzML), MaxQuant 1,050 min and 10.3 GB. The tools ran on different machines, so
  this is not a verdict.

## Protein groups with reporters in MS3 (PXD007683)

Setup: the 11 SPS-MS3 fractions searched by both tools on three databases with a peptide-level shuffled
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

Without MSBooster FragPipe finds 9,387–9,485 groups (FDP 1.00–1.10%).

## Protein groups with reporters in MS2 (PXD014750)

Setup: six TMT11 hrMS2 files of human and yeast peptides, two databases with a peptide-level shuffled
entrapment; tools, settings (andes with `--predict rt,ms2`) and filters as in the comparison above. A group is
quantified when one of its PSMs reaches the purity cut, each tool by its own purity: at the defaults of the two
builds (0.7 for andes, 0.5 for FragPipe; current andes writes every PSM), and at 0.7 for both. Values for the two
databases; andes `00aadab8`, 2026-12-29, FragPipe 2026-12-28.

| metric | andes, `--predict rt,ms2` | FragPipe | verdict | note |
|---|---:|---:|---|---|
| protein groups at 1% protein FDR | 4,990 / 4,992 | 5,184 / 5,157 | 🟡 on par | −3% |
| groups quantified, purity ≥ 0.7 for andes, ≥ 0.5 for FragPipe | 4,632 / 4,635 | 5,134 / 5,111 | 🔴 behind | FragPipe +10% to +11% |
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

With the purity filter the identified PSMs had (≥ 0.7; current andes no longer applies it) 161
(shuffle 1) and 90 (shuffle 2) transfers are left for the protein quantities, 335 and 224 at `c8b1982d`, 721 and 1,552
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
- November: `--mbr` adds 3.9% rows (1.8% at `quant_q ≤ 0.01`). PSMs with purity ≥ 0.7: 131,161
  without it, 134,797 with it. Cost with the flag off 3.4k CPU-s, 8.0 min, 14.6 GB; with it 3.7k
  CPU-s, 8.4 min, 14.6 GB (one run each, one node type).
- The MaxQuant row counts all evidence rows of the types that carry an MS/MS scan, before reverse and
  contaminant hits are removed (isobaric MBR as in MaxQuant ≥ 1.6.12.0: `MULTI-MATCH-MSMS` rows); andes
  counts PSMs at `q ≤ 0.01`.
