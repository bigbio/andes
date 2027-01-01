# andes benchmarks

andes is benchmarked on public PRIDE datasets for identification (high-res, TMT-labelled and
low-res LFQ, phospho, glyco) and for quantification (label-free with match between runs, and
TMT). Identifications are counted after Percolator at `q ≤ 0.01`, proteins at 1% protein FDR after
protein inference, for every tool ([Methods](methods.md#error-level-of-every-comparison)). Where the database carries an
entrapment component, the page also gives the **true** false discovery proportion (FDP), which
is what tells you whether the nominal 1% holds. Other tools are named with the version compared.
Their numbers come either from runs on the same host with the same rescoring, or from a public
leaderboard. Each page gives the date and the andes commit behind each row.

| page | what it holds |
|---|---|
| this page | summary of every benchmark, opt-in modes |
| [Identification](identification.md) | Astral, TMT (low- and high-res), UPS1, phospho, timsTOF, glyco PXD005553; cost on one host |
| [Open search, PXD001468](open_search/README.md) | simulated substitutions (Yu et al. 2020): recovery and localization |
| [Open search compared](open_search/compare.md) | andes against MSFragger LOS and Sage locally, and the paper's published totals |
| [Glycoproteomics, PXD065680](glyco/pxd065680.md) | five published glyco tools on one file |
| [Label-free quantification](lfq.md) | ProteoBench, eight truth designs, a 500-run study |
| [Glycopeptide LFQ, PXD005553](glyco/quant_mouse_liver/README.md) | label-free quantification and match between runs of glycopeptides |
| [TMT quantification](tmt.md) | knockout interference, known ratios, match between runs for reporter ions |
| [Methods](methods.md) | measurement conditions, entrapment rules, evaluation rules |
| [Known gaps](gaps.md) | what is not measured or not re-measured |
| [How to reproduce](reproduce.md) | scripts and commands |
| [Supplementary tables](ADDITIONAL_BENCHMARKS.md) | per-run, per-level and full leaderboard tables |

## Summary

Builds: identification counts and error rates and the ProteoBench rows `42142e22` (2026-12-27);
identification time and memory `2051616b` (2026-10-23; timsTOF and UPS1 `2ee76dd6`, 2026-11-07/09);
other label-free quantification `09e1c00d` (2026-11-05), glycopeptide LFQ `0f036477` (2026-11-11), TMT
`0cfa03cc` (`--tmt-unmix on` `22c5b612`, 2026-12-30; groups against FragPipe and match between runs `00aadab8`, 2026-12-29; known ratios on the merge of #740 and #745, 2026-12-31, with mokume); Comet identification counts and all protein groups 2026-12-28; Percolator 3.7.1 `-Y`.

One row per metric, andes against each tool on the same data. Verdicts: 🟢 well ahead / ahead ·
🟡 on par · 🔴 behind / well behind · ⚪ not compared; for error control 🟢 on target · 🟡 near
nominal · 🔴 above nominal. The rule (by the ratio between the two values: under 1.1x on par, 1.5x
or more "well") is in [Methods](methods.md#verdicts); the note column gives the size. Details and
settings are on the page of each domain. ¹ single run: one search with one Percolator seed, or one
tool output; andes ranges span seeds, draws or runs. Unmarked values of other tools are means over
several draws (Comet on timsTOF) or have no recorded run count (Java MS-GF+ on UPS1, the TMT
match-between-runs rows).

**Identification** (PSMs at Percolator `q ≤ 0.01`, 8 threads)

<!-- BEGIN generated: identification-summary (docs/benchmarks/render.py) -->
| data | metric | andes | other tool | verdict | note |
|---|---|---:|---|---|---|
| Astral HCD, PXD070049 | PSMs | 52,570 | Comet 31,435¹ | 🟢 well ahead | +67%, at nominal q |
| Astral HCD | protein groups at 1% protein FDR | 4,775–4,783 | Comet 3,492–3,552 | 🟢 ahead | +34% |
| Astral HCD | wall time | 114–117 s | Comet 217 s¹ | 🟢 well ahead | 1.9x faster; andes at `2051616b` |
| Astral HCD | entrapment-estimated FDP at 1% | 0.85–1.00% | Comet 1.07–1.17% | 🟢 on target | Comet near nominal |
| Astral HCD | protein-group FDP at 1% protein FDR (paired) | 0.88–1.17% | Comet 1.07–1.93% | 🟡 near nominal | Comet above nominal on two of three databases |
| timsTOF DDA-PASEF, 4 runs | PSMs | 15.8k–60.1k | Comet 13.7k–50.4k | 🟢 ahead | +15% to +21% per run, at nominal q |
| timsTOF DDA-PASEF, 2 astrocyte runs | protein groups at 1% protein FDR | 2,524–2,559 / 3,540–3,616 | Comet 2,187–2,271 / 3,221–3,264 | 🟢 ahead / 🟡 on par | means +14% / +10%; six draws |
| timsTOF DDA-PASEF, 2 plasma runs | protein groups at 1% protein FDR | 278–293 / 0–296 | Comet 269–284 / 255–284 | 🟡 on par | one of six andes draws of the second run passes no group (278–296 over the other five) |
| timsTOF DDA-PASEF | PSMs at an entrapment-estimated FDP of 1% | 16.1k–60.3k | Comet 13.7k–48.8k | 🟢 ahead | +18% to +26% per run |
| timsTOF DDA-PASEF | entrapment-estimated FDP at 1% | 0.57–1.24% | Comet 0.85–1.85% | 🟡 near nominal | all draws; means 0.77–0.99% and 1.09–1.41%; Comet above nominal on two of four runs |
| timsTOF DDA-PASEF | wall time | 54–62 s | Comet 159–222 s | 🟢 well ahead | 3x faster; andes at `2ee76dd6` |
| TMT low-res, PXD007683 | PSMs | 13,852 | Comet 10,885¹ | 🟢 ahead | +27%, at nominal q |
| TMT low-res | protein groups at 1% protein FDR | 4,968–4,971 | Comet 4,263–4,298 | 🟢 ahead | +16% |
| TMT low-res | entrapment-estimated FDP at 1%, PSMs / protein groups (paired) | 0.86–0.88% / 1.00–1.14% | Comet 1.04–1.30% / 1.34–1.42% | PSMs: 🟢 on target · groups: 🟡 near nominal | Comet above nominal on groups |
| Phospho, PXD007653 | PSMs | 40,523–40,584 | Comet 34,982–35,061 | 🟢 ahead | +16% at nominal q; +13% with 1 missed cleavage in both |
| Phospho | protein groups at 1% protein FDR | 4,533–4,557 | Comet 4,120–4,144 | 🟡 on par | +9% |
| Phospho | entrapment-estimated FDP at 1%, PSMs / protein groups (paired) | 0.83–1.00% / 0.86–1.28% | Comet 1.24–1.76% / 1.05–1.97% | PSMs: 🟢 on target · groups: 🟡 near nominal | Comet above nominal on PSMs |
| Low-res UPS1, PXD001819 | PSMs | 16,489–16,807 | Java MS-GF+ 15,904 | 🟡 on par | +4% to +6%, at nominal q |
| Low-res UPS1 | PSMs, shuffle / natural database | 16,489–16,523 / 16,746–16,807 | Comet 14,626–14,652 / 15,310–15,433 | 🟢 ahead / 🟡 on par | +13% / +9%, at nominal q |
| Low-res UPS1 | protein groups at 1% protein FDR, shuffle | 788–804 | Comet 736–754 | 🟡 on par | +5% |
| Low-res UPS1 | entrapment-estimated FDP at 1%, PSMs / protein groups (paired) | 0.86–0.97% / 0.75–0.76% | Comet 1.32–1.43% / 2.04–2.65% | 🟢 on target | Comet above nominal on both |
| TMT high-res, PXD017803 | PSMs | 6,788–6,862 | — | ⚪ not compared | no other tool run |
| Glyco, PXD005553 | reference glycoPSMs confirmed | 79–90% | pGlyco2, MSFragger-Glyco (references) | 🔴 behind | 10–21% of reference spectra missed |
<!-- END generated: identification-summary -->

The glyco row has no glycan-level error rate behind it: the decoys are peptide decoys only.

**Quantification** (ProteoBench at `42142e22`, other label-free rows at `09e1c00d`, TMT at `0cfa03cc`, `--tmt-unmix on` at `22c5b612`, groups against FragPipe and match between runs at `00aadab8`, known ratios on the merge of #740 and #745, 2026-12-31; DE counts are the common-tested
family, sign-aware, MBR on)

<!-- BEGIN generated: quantification-summary (docs/benchmarks/render.py) -->
| data | metric | andes | MaxQuant | FragPipe | verdict | note |
|---|---|---:|---:|---:|---|---|
| ProteoBench QE | median \|ε\| (lower is better) | 0.160 | 0.210¹ | 0.200¹ | 🟢 ahead of both | 24% / 20% lower |
| ProteoBench QE | precursors in ≥ 3 runs | 64,956 | 44,299¹ | 63,701¹ | 🟢 ahead of MaxQuant · 🟡 on par with FragPipe | +47% / +2% |
| ProteoBench QE | CV | 0.112 | 0.219¹ | 0.156¹ | 🟢 well ahead of MaxQuant · 🟢 ahead of FragPipe | 49% / 28% lower |
| ProteoBench Astral | median \|ε\| | 0.171 | 0.160¹ | 0.212¹ | 🟡 on par with MaxQuant · 🟢 ahead of FragPipe | 1.07x MaxQuant at 54% of andes' depth / 19% lower |
| ProteoBench Astral | precursors in ≥ 3 runs | 37,382 | 20,283¹ | 39,057¹ | 🟢 well ahead of MaxQuant · 🟡 on par with FragPipe | +84% / 4% fewer |
| ProteoBench Astral | CV | 0.093 | 0.092¹ | 0.127¹ | 🟡 on par with MaxQuant · 🟢 ahead of FragPipe | 1% above MaxQuant at 54% of andes' depth / 27% lower |
| Truth designs, 8 sets | precursors quantified, each tool at its own search settings | 10.7k–93.6k | | | 🟢 well ahead on 1 set · 🟢 ahead on 6 · 🟡 on par on 1 | +19% to +51% over the best other tool |
| PXD009740 / PXD009815 / QE / Astral | precursors quantified, andes at matched search settings (no `--chimeric`, no chemistry stage) | 27,226 / 29,600 / 81,987 / 51,798 | 29,293 / 27,459 / 51,609 / 24,745¹ | 25,888 / 28,286 / 71,377 / 46,347¹ | 🟡 on par / 🟡 on par / 🟢 ahead / 🟢 ahead | −7% / +5% / +15% / +12% over the best other tool |
| PXD009740 / PXD009815 / QE / Astral | DE true positives | 1,300 / 844 / 1,047 / 685 | 1,304 / 844 / 857 / 650¹ | 1,237 / 849 / 946 / 689¹ | 🟡 on par / 🟡 on par / 🟢 ahead of both / 🟡 on par | QE +22% / +11% |
| PXD009740 / PXD009815 / QE / Astral | DE false calls, no fold-change cut | 305 / 153 / 110 / 296 | 129 / 92 / 37 / 210¹ | 302 / 301 / 43 / 389¹ | MaxQuant: 🔴 well behind / 🔴 well behind / 🔴 well behind / 🔴 behind · FragPipe: 🟡 on par / 🟢 well ahead / 🔴 well behind / 🟢 ahead | 1.4–3.0x MaxQuant; mostly real small shifts, see note |
| PXD009740 / PXD009815 / QE | DE false calls at \|log2 FC\| ≥ 0.5 (seed 42) | 167 / 39 / 11 | 74 / 36 / 18¹ | 259 / 102 / 20¹ | MaxQuant: 🔴 well behind / 🟡 on par / 🟢 well ahead · FragPipe: 🟢 well ahead on all three | one andes seed |
| PXD009740 / PXD009815 / QE / Astral | DE true positives / false calls, MaxQuant matches filtered at q ≤ 0.01 | 1,156 / 763 / 983 / 568; 272 / 151 / 105 / 297 | 1,077 / 725 / 851 / 518; 131 / 62 / 42 / 154¹ | | true positives: 🟡 on par / 🟡 on par / 🟢 ahead / 🟡 on par · false calls: 🔴 well behind on all four | +5% to +15% true positives; 1.9–2.5x false calls |
| PXD009740 / PXD009815 / QE / Astral | precision of unchanged proteins (within-condition spread, tool ÷ andes) | 1 | 1.15 / 1.55 / 1.26¹ / — | 1.40 / 1.30 / 1.25¹ / — | MaxQuant: 🟢 ahead / 🟢 well ahead / 🟢 ahead · FragPipe: 🟢 ahead on all three | andes tighter than both |
| UPS1 lowest 3 levels, PXD009740 / PXD009815 | precursors within 2x of truth | 502 / 24 | 417 / 23¹ | 458 / 50¹ | PXD009740: 🟢 ahead of MaxQuant · 🟡 on par with FragPipe; PXD009815: 🟡 on par with MaxQuant · 🔴 well behind FragPipe | PXD009740 at FragPipe's row count: 437 against 458 |
| Truth designs, all sets | bright identified cells off by > 2x | 1.8–7.2% | 0.3–1.6%¹ | 0.3–3.8%¹ | MaxQuant: 🔴 well behind on all five sets · FragPipe: 🔴 well behind on five, 🟢 well ahead on PXD001819 | 3–17x MaxQuant per set |
| Truth designs, 6 sets | protein CV | 4.4–10.1% | 7.0–11.6%¹ | 4.9–13.5%¹ | MaxQuant: 🟢 ahead on four, 🟢 well ahead on PXD009815 · FragPipe: 🟢 well ahead on PXD009740, 🟢 ahead on two, 🟡 on par on two, 🔴 behind on Astral | |
| Known-absent yeast, PXD014415 | false-transfer rate | 0.20% (0.08% at `quant_q ≤ 0.01`) | | 0.09%¹ | 🔴 well behind FragPipe at default · 🟡 on par at `quant_q ≤ 0.01` | 2x at default |
| Blank run, PXD016921 | rows identified in the blank | 0 on main of 2026-11-09, after #333 `e841aae0` (85 at `09e1c00d`) | 20¹ | 8¹ | 🟢 well ahead of MaxQuant · 🟡 on par with FragPipe | counts below 10 are on par; see the blank-run notes |
| Blank run, PXD016921 | rows transferred into the blank | 0, not attempted | 85¹ unfiltered (9 at `Match q-value ≤ 0.01`) | 0, not scored | ⚪ not tested | andes and FragPipe make no transfer decision |
| Glycopeptide LFQ, PXD005553 (5 fractions, `0f036477`) | matrix fill, identified-only → +MBR | 58.6% → 85.1% (held-out 10%: 83.7% → 84.7%; the MBR scorer is trained on these fractions) | | | ⚪ not compared | no other tool run |
| TMT knockout, PXD017803 hrMS2 | interference (lower is better) | 0.192 (later searches with predicted spectra: 0.184–0.187, with `--tmt-unmix on` 0.002–0.003) | 0.156¹ | | 🔴 behind MaxQuant at default · 🟢 well ahead with `--tmt-unmix on` | 1.23x MaxQuant |
| TMT known ratios, nine datasets (16 sets) | protein ratio error, andes = 1 (lower is better) | 1 | 1.05¹ | 1.12¹ | 🟡 on par with MaxQuant · 🟢 ahead of FragPipe | geometric mean over the sets; andes / tool 0.956 (0.944–0.964) and 0.894 (0.885–0.904); changed proteins both tools quantify |
| TMT known ratios, nine datasets (16 sets) | changed proteins found, andes = 1 | 1 | 0.78¹ | 0.89¹ | 🟢 ahead of MaxQuant · 🟢 ahead of FragPipe | geometric mean over the sets; andes / tool 1.288 (1.272–1.304) and 1.120 (1.108–1.132); every tool is allowed the same number of false changes |
| TMT known ratios, nine datasets (16 sets) | protein values quantified at 1% protein FDR, andes = 1 | 1 | 0.76¹ | 0.96¹ | 🟢 ahead of MaxQuant · 🟡 on par with FragPipe | geometric mean over the sets; andes / tool 1.323 (1.317–1.329) and 1.039 (1.036–1.041) |
| TMT identification, PXD007683 | protein groups at 1% protein FDR, entrapment databases | 9,921–9,952 (FDP 0.99–1.24%) | | 9,739–9,776 (FDP 0.88–1.33%) | 🟡 on par with FragPipe | +2%; andes with `--predict rt,ms2`, FragPipe with MSBooster 1.3.9; paired estimator; +14% PSMs in those groups |
| TMT identification, PXD014750 (reporters in MS2) | protein groups at 1% protein FDR, entrapment databases | 4,990 and 4,992 (FDP 0.76 and 1.36%) | | 5,184 and 5,157 (FDP 1.35 and 0.74%) | 🟡 on par with FragPipe · 🔴 behind its DDA+ search | −3%; andes with `--predict rt,ms2`; FragPipe DDA+ finds 6,863 and 6,845 |
| TMT identification, PXD014750 | protein groups quantified, purity ≥ 0.7 for andes and ≥ 0.5 (its default) for FragPipe | 4,632 and 4,635 | | 5,134 and 5,111 | 🔴 behind FragPipe | FragPipe +10% to +11%; at purity ≥ 0.7 in both 4,948 and 4,924 (🟡 on par) |
| TMT match between runs, PXD014750 | excess wrong-value rate of transfers | −0.10 and −0.40 points | +1.53 | | 🟢 ahead of MaxQuant · 🟡 on par with SIMSI-Transfer | two entrapment databases; 95% intervals: andes −0.86 to +1.05 and −1.23 to +0.97, MaxQuant +1.11 to +1.98, SIMSI-Transfer +0.40 (+0.18 to +0.64) |
| TMT match between runs | cells transferred | 169–299 | 7,499 | | 🔴 well behind MaxQuant and SIMSI-Transfer | SIMSI-Transfer 16,511; opt-in mode |
| Large study, PXD042233 (500 runs) | precursors in ≥ 3 runs | 243,895 | | | ⚪ not compared | no other tool run |
<!-- END generated: quantification-summary -->

The glycopeptide rows have no glycan-level error rate behind them: the decoys are peptide decoys only.

ProteoBench rows use the MaxQuant and FragPipe leaderboard submissions with the most precursors
(MaxQuant 1.5.3.30 on QE, 2.6.7.0 on Astral; FragPipe 23.0); every other submission is in [Label-free quantification](lfq.md#proteobench).

Note on DE false calls: andes' protein values are tighter than the other tools', so small real
shifts of the "unchanged" species reach significance. On PXD009740, 296 of 320 false calls (seed
42 on main of 2026-11-09, after #333 `e841aae0`; 305 in the table, mean over seeds at `09e1c00d`) are against its highest UPS1
level; without that level andes has 955 true positives and 24 false calls
against MaxQuant's 953 and 31. Analysis in [Label-free quantification, *Differential expression*](lfq.md#differential-expression-bh-5-per-pair).

Settings, error control and cost of every row: [Identification](identification.md), [Label-free quantification](lfq.md), [TMT quantification](tmt.md) and [Methods](methods.md).

**Opt-in modes** (Astral, PSMs / distinct peptide sequences; three peptide-level shuffle databases ×
Percolator seeds 42, 1 and 2; andes `42142e22`, 2026-12-27):

<!-- BEGIN generated: opt-in (docs/benchmarks/render.py) -->
| mode | andes | without the mode |
|---|---|---|
| `--chimeric` (second and later peptides per spectrum), at an entrapment-estimated FDP of 1% | 93,276–95,167 / 35,652–36,284 | 48,865–49,730 / 30,292–30,740 |
| chemistry stage, `--strategy` with `stages: [main, chemistry]` (PTM discovery, high-res only; formerly `--refine`), at `q ≤ 0.01` | 50,474–50,741 / 29,917–30,092, entrapment-estimated FDP 0.80–0.90% over all PSMs | 48,464–49,018 / 30,119–30,338, entrapment-estimated FDP 0.85–1.00% |
<!-- END generated: opt-in -->

![Chimeric mode on Astral, PSMs at an entrapment-estimated FDP of 1%](https://andes.quantms.org/figures/chimeric.svg)

**Open (mass-offset) search** (`--open-search`, experimental), on the paper's simulated
substitution design (Yu et al., *Nat. Commun.* 2020): one PXD001468 file, 8,555
single-substitution truth cases. 48.3% of the offsets are recovered within 0.02 Da at
`q ≤ 0.01`, 90.1% of the called sites are the substituted residue, and the median offset error
is 0.7 mDa. Report: [`open_search/substitution/`](open_search/substitution/README.md). Sage
0.14.6's wide-window search is compared on the same file.

Figures: drawn by the site from `website/benchmarks.json`, which `render.py` writes from
[`results/`](results/).

## Layout

    docs/benchmarks/
      README.md      this page: summary and contents
      identification.md, lfq.md, tmt.md  per-domain results
      methods.md, gaps.md, reproduce.md  conditions and rules, known gaps, commands
      results/       headline numbers (JSON); render.py writes them into the pages and website/benchmarks.json
      check_links.py link and anchor check for these pages
      ADDITIONAL_BENCHMARKS.md  supplementary tables (per-run, per-level, full leaderboards, andes-only diagnostics)
      reproduce/     database, download and run scripts (no hardcoded paths)
      glyco/         glyco harness: pooling, yield, entrapment, reference scoring
      glyco/pxd065680.md  PXD065680 five-tool comparison (source of the site glyco page)
      glyco/quant_mouse_liver/  glycopeptide LFQ + MBR benchmark, PXD005553 (5 fractions)
      open_search/   simulated-substitution open-search benchmark (Yu et al. 2020)
      configs/       per-engine parameter files
      proteobench/   andes MBR output -> ProteoBench "Custom" table (python3 + pyarrow)
      entrap_common.py  shared entrapment rules (ALL-ENTRAP_, I/L rescue, T/E)
      tmt_ratios.py  scorer of the TMT known ratios (numpy + pandas), designs in configs/tmt_ratios.json
      tests/         tests: python3 -I tests/test_entrap.py (stdlib), tests/test_proteobench_convert.py, tests/test_tmt_ratios.py

Bulk spectra and third-party engine binaries stay outside git.
