<img src="docs/assets/andes-logo.png" alt="Andes" width="440" align="left">

<br clear="left">

_The data-driven peptide search engine of the quantms ecosystem. Built and maintained by the quantms team._

[![CI](https://github.com/bigbio/andes/actions/workflows/ci.yml/badge.svg)](https://github.com/bigbio/andes/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/bigbio/andes)](https://github.com/bigbio/andes/releases)
[![License: Apache 2.0](https://img.shields.io/badge/license-Apache%202.0-blue)](LICENSE)

andes is a peptide database search engine for shotgun proteomics. Spectra (mzML, MGF, native
Thermo `.raw`, Bruker timsTOF `.d`) and a FASTA go in; a Percolator-ready `.pin` comes out. The
scoring model is picked per file from its metadata. Opt-in modes recover co-isolated peptides
(`--chimeric`), search data-independent acquisition runs (`--dia`), search secondary
modifications (a `chemistry` stage of `--strategy`), identify intact N-glycopeptides (`--glyco`) and search cross-linked
peptides (`--xl`). andes can also run Percolator, infer protein groups and quantify (TMT,
label-free, labelled pairs) in the same run. To our knowledge it is the first proteomics search
engine designed and built end-to-end with AI coding agents, under human direction.

Where to go next: [Install](#install) and [Quick start](#quick-start) to run a search,
[`DOCS.md`](DOCS.md) for every option and output column, [Benchmarks](docs/benchmarks/README.md)
for measurements, [Development](#development) to build and change the code.

## Identification benchmarks

PSMs on three public reference datasets for andes, Comet 2025.01 and Java MS-GF+ v20240326,
all rescored the same way. Protein groups at 1% protein FDR, after one protein inference for andes and
Comet: 4,775–4,783 against 3,492–3,552 on Astral, 4,968–4,971 against 4,263–4,298 on TMT and 788–804
against 736–754 on UPS1 ([tables](docs/benchmarks/identification.md)). Java MS-GF+ was measured on UPS1 only, in an earlier session (—: not
measured).

<!-- BEGIN generated: engines-psms (docs/benchmarks/render.py) -->
| Engine | Astral (high-res HCD) | TMT a05058 (low-res CID) | UPS1 (low-res LFQ) |
|---|---:|---:|---:|
| andes `42142e22` (2026-12-27) | 52,570 | 13,852 | 16,489–16,807 |
| Comet 2025.01 (2026-12-28) | 31,435¹ | 10,885¹ | 14,626–15,433 |
| Java MS-GF+ v20240326 † | — | — | 15,904 |
| *andes wall time* | *114–117 s ‡* | *40–47 s ‡* | *13–15 s ‡* |
| *Comet wall time* | *217 s¹ ‡* | *77 s¹ ‡* | *42 s¹ ‡* |
<!-- END generated: engines-psms -->

<sub>**Metric and provenance.** PSMs at Percolator `q ≤ 0.01`, one method for every row (plain
FASTA, each engine's own decoys, Percolator 3.7.1 `--seed 42 -Y`, 8 threads); seeds 1
and 2 give andes counts within 0.6% of seed 42. The gains over the other engines are at nominal q,
not at a matched entrapment-estimated FDP. andes uses its defaults (2 missed cleavages); UPS1
counts of andes and Comet are the range over the same two entrapment databases × three Percolator seeds. **‡** andes wall times were
not re-measured: they are from `2051616b` (2026-10-23, 1 missed cleavage) on the 8-core VM Comet ran
on, and for UPS1 from `2ee76dd6` (2026-11-07) on a cluster node, which does not compare with Comet's. **†** Java MS-GF+ was not re-run; its UPS1 count is from an earlier session. **¹** single run. **Error rates** (entrapment, three Percolator seeds; T/E measured per
database): andes's nominal 1% is 0.85–1.00% entrapment-estimated FDP on Astral (peptide-level shuffled
entrapment), 0.86–0.88% on TMT a05058, 0.83–1.00% on phospho, and 0.86–0.97% on UPS1 against a
peptide-level shuffle (2.10–2.13% against the natural *E. coli* entrapment; about half of those hits
sat on proteins with a close yeast homolog when checked at `2ee76dd6`). timsTOF, high-res TMT,
glyco and the full quantification results:
[`docs/benchmarks/`](docs/benchmarks/README.md); quantification summary below.</sub>

**Time, CPU and memory** (same VM, 8 threads, `/usr/bin/time`; PSM counts as above;
**‡** andes cost from 2026-10-23 at `2051616b`, two runs on the standard sets, one on phospho, and for
UPS1 from another host; Comet 2026-10-05 and 2026-10-06, one run).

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

<sub>Phospho is searched against mouse proteins with a whole-protein shuffled entrapment, the
database both rows used. On the peptide-level design that replaced it, andes reads 0.83–1.00%
entrapment-estimated FDP and Comet 1.24–1.76%. Both counts are with 2 missed cleavages; the cost rows are runs
with 1 (andes 38,522–38,600 PSMs, Comet 33,904–34,010). Wall times vary 5–15% between sessions;
CPU time is steadier.</sub>

## Quantification benchmarks

Label-free (`--lfq --mbr`) and TMT (`--tmt`) quantification on public designs with a known answer,
read through one evaluation for every tool (raw precursor intensities, the same normalisation,
roll-up and test for all). andes defaults at `42142e22` (ProteoBench), `09e1c00d` (other label-free) and `0cfa03cc` (TMT; `--tmt-unmix on` `22c5b612`, 2026-12-30; match between runs `00aadab8`; known ratios on the merge of #740 and #745, 2026-12-31, with every tool's own protein table),
2026-11-05 to 2026-12-31; MaxQuant 2.7.0.0, FragPipe 21.1 / IonQuant 1.10.12 (normalisation off). Full tables,
settings and the cases where other tools do better:
[`docs/benchmarks/`](docs/benchmarks/README.md#summary).

One row per metric. Verdicts: 🟢 well ahead / ahead · 🟡 on par · 🔴 behind / well behind · ⚪ not
compared, by the ratio between andes and the other tool (under 1.1x on par, 1.5x or more "well";
[rule](docs/benchmarks/methods.md#verdicts)). DE counts are the common-tested family, sign-aware,
MBR on. ¹ single run (one tool output); the TMT match-between-runs values of MaxQuant have no
recorded run count.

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

ProteoBench rows use the MaxQuant and FragPipe leaderboard submissions with the most precursors
(MaxQuant 1.5.3.30 on QE, 2.6.7.0 on Astral; FragPipe 23.0); every other submission is on the
[benchmark page](docs/benchmarks/README.md).

Note on DE false calls: andes' protein values are tighter than the other tools', so small real
shifts of the "unchanged" species reach significance. On PXD009740, 296 of 320 false calls (seed
42 on main of 2026-11-09, after #333 `e841aae0`; 305 in the table, mean over seeds at `09e1c00d`) are against its highest UPS1
level; without that level andes has 955 true positives and 24 false calls
against MaxQuant's 953 and 31. Analysis on the [benchmark page](docs/benchmarks/README.md).

<sub>DE: proteins with ≥ 2 precursors tested by every tool of the set, moderated t, Benjamini–Hochberg
5%. Knockout interference rests on 26–91 knockout PSMs per value, so read it as a direction.
Identifications reuse the 2026-10-31 searches. The open problems are the DE false positives on
UPS1 designs, the gross error of bright identified cells and the false-transfer rate at the default
threshold.</sub>

## How it works

```mermaid
flowchart TD
    SPEC["Spectra<br/>mzML · MGF · Thermo .raw · Bruker .d"] --> SEARCH
    FASTA["FASTA, targets only<br/>decoys generated for you"] --> SEARCH
    SEARCH["Search<br/>one model chosen per file<br/>candidates scored per spectrum"]
    SEARCH --> PIN["PIN<br/>one row per PSM"]
    SEARCH -->|"--glyco"| GPIN["Glyco PIN<br/>one glycoPSM per scan"]
    PIN --> PERC["Percolator<br/>owns the FDR"]
    GPIN --> PERC
    PERC --> OUT["PSMs at q ≤ 0.01"]
```

1. **Pick the model** from the file's activation, resolution and isobaric label (one of 19
   bundled models). With several `--spectrum` inputs the model comes from the first one; an
   input of the other fragment resolution class stops the search, any other difference in
   analyzer or activation is reported.
2. **Build candidates**: digest the FASTA and generate decoys. A FASTA that already holds
   decoys (reversed records, or records named as the decoy of another record) stops the search:
   pass targets only, or declare them with `--decoy-prefix <tag> --decoy-strategy none`. The candidate index goes
   out-of-core (cached in `--index-cache-dir`, by default next to the output) so candidates can be retrieved by the
   fragment-ion index; on low-res data only the 150 most intense peaks of each spectrum vote.
   `--glyco` builds its own sequon-only candidate table from the same out-of-core index.
3. **Score**: low-res by the generating-function rank score, high-res by the fused strong
   score, plus GBDT fragment-intensity features. High-res searches score only the 100 candidates
   whose fragment ions best match the spectrum.
4. **Optional passes** `--chimeric`, `--dia`, the `chemistry` stage of `--strategy`, and the separate `--glyco` and `--xl`
   pipelines (below).
5. **Rescore** with Percolator, run by you or by `--rescore` (the in-process native engine).
   andes computes no production FDR of its own,
   except for cross-links: `--xl` estimates it per link class from TT/TD/DD matches, ranked by
   the Percolator score with `--rescore`.
6. **Quantify** the confident PSMs on request: reporter ions (`--tmt`), MS1 features (`--lfq`)
   or labelled pairs (`--label`).

Full parameter reference: [`DOCS.md`](DOCS.md).

## Install

**Option 1 — [release archive](https://github.com/bigbio/andes/releases)** (recommended):

```
andes-<version>-x86_64-unknown-linux-gnu.tar.gz
andes-<version>-aarch64-unknown-linux-gnu.tar.gz
andes-<version>-x86_64-apple-darwin.tar.gz
andes-<version>-aarch64-apple-darwin.tar.gz
andes-<version>-x86_64-pc-windows-msvc.zip
```

Each archive holds the binary, the 19-model store in `resources/models/`, and LICENSE/NOTICE/README.

The Linux x64, macOS and Windows archives read Thermo `.raw` and Bruker `.d`; the Linux arm64
archive reads neither. Options 2 and 3 as written below, and the `Dockerfile`, read mzML and MGF
only: add `--features "thermo timstof"` to read `.raw` (needs the .NET 8 SDK to build) and `.d`.

**Option 2 — `cargo install`:**

```bash
cargo install --git https://github.com/bigbio/andes --bin andes
```

**Option 3 — build from source:**

```bash
git clone https://github.com/bigbio/andes
cd andes
cargo build --release
# Binary: target/release/andes
```

Requires Rust 1.89+ (see `rust-toolchain.toml`).

## Quick Start

```bash
andes \
  --spectrum spectra.mzML \
  --database proteins.fasta \
  --output-pin out.pin \
  --rescore
```

This runs a tryptic search with no configuration: for mzML, `.raw` and `.d` the model is chosen
from the file metadata, and the precursor tolerance defaults to `20ppm`. `--rescore` adds q-values
in the same command and writes the accepted PSMs to `<stem>.q0.01.tsv`
([In-process rescoring](#common-workflows)). Without it andes writes `out.pin` alone, to rescore
with your own Percolator:

```bash
docker run --rm -v $(pwd):/data biocontainers/percolator:v3.7.1_cv1 \
  percolator -X /data/weights.txt /data/out.pin
```

> **MGF has no instrument metadata.** andes reads the fragment resolution from the peaks of the
> first 1,000 spectra (13C isotope pairs at 1.00335/z within 10 ppm, compared with chance) and
> selects the high-res HCD model when they show high resolution. When the peaks do not decide it
> assumes CID / low-res / 0.5 Da and warns. `--fragmentation <CID\|ETD\|HCD\|UVPD>` and
> `--fragment-tol-ppm` / `--fragment-tol-da` override the inference.

Each PIN row is one PSM. `RankScore` orders candidates within a spectrum; `RawScore` is the
score Percolator weights most. All columns are in [`DOCS.md` §3a](DOCS.md#3a-pin-columns).
The final tolerances and a per-modification PSM tally go to stderr and `<stem>.statistics.log`
([`DOCS.md` §3d](DOCS.md#3d-run-summary-stemstatisticslog)).

## Common workflows

**Settings from a file.** `--config run.yaml` sets any option from YAML, and `--sdrf design.sdrf.tsv`
reads the search settings an SDRF-Proteomics file records. A command-line flag overrides the
config file, which overrides the SDRF ([`DOCS.md` §1b](DOCS.md#1b-configuration-file---config)).

**Modifications** are UNIMOD names with their sites, as in MaxQuant (format:
[`DOCS.md` §2](DOCS.md#2-modifications)). The defaults are fixed Carbamidomethyl (C) and
variable Oxidation (M) and Acetyl (Protein N-term); a list replaces its default:

```bash
andes \
  --spectrum tmt_spectra.mzML \
  --database hsapiens.fasta \
  --output-pin out.pin \
  --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" \
  --variable-mods "Oxidation (M), Phospho (STY)" \
  --protocol TMT
```

Neutral losses, cleavage blocking, diagnostic ions, annotated-only sites and custom masses are
set per modification in the config file (`--config`).

**UniProt XML and PEFF databases.** `--database uniprot_sprot_human.xml.gz` searches like the
UniProt FASTA and can use UniProt's annotation: `--uniprot-variants` searches natural sequence
variants as their own entries, `--uniprot-isoforms` adds the described isoforms,
`--uniprot-chains` the peptides at the new termini of mature chains, and a mod declared
`restrict_to: annotated` in the config file is placed only where UniProt annotates it. Annotation
is filtered by evidence (`--uniprot-evidence`). `--database x.peff` reads a PSI Extended FASTA
file, whose variant, modification and processing keys become claims in the same way. With
rescoring, variant calls are checked against knockoff variants
([below](#variant-calls-checked-against-knockoffs---knockoffs---proteoform-fdr)). Details:
[`DOCS.md` §1a](DOCS.md#uniprot-xml-databases) and [PEFF](DOCS.md#peff-databases).

```bash
andes --spectrum spectra.mzML --database uniprot_sprot_human.xml.gz \
  --config phospho_annotated.yaml --uniprot-variants --output-pin out.pin
```

**Annotation files.** `--annotations claims.annotations.parquet` adds claims (sequence edits,
modification sites, mature chains) about the proteins of any database, FASTA included, one row
per claim with a checksum of the sequence it was written against. The claims are built into
entries like UniProt's own, so knockoffs, the class FDR and the proteoform table apply
unchanged. The flag can be repeated. Columns:
[`DOCS.md` §1a](DOCS.md#annotation-files---annotations).

```bash
andes --spectrum spectra.mzML --database human.fasta \
  --annotations cosmic.annotations.parquet --annotations sample.annotations.parquet \
  --rescore --output-pin out.pin
```

**Site claims (experimental).** Annotated modification sites are checked against knockoff
sites: the same modification on matched residues no annotation names. With rescoring, each site
gets a site q-value, `<stem>.sites.tsv` lists the accepted ones, and each site also gets its
occupancy and the probability of each modification it may carry. The estimate errs towards
rejecting true claims; it is most useful with freely placed mods
([`DOCS.md` §1a](DOCS.md#site-claims-knockoff-sites-experimental)).

**TSV and Parquet output:**

```bash
# TSV for inspection; QPX .idparquet bundle for quantms
andes --spectrum spectra.mzML --database db.fasta \
  --output-pin out.pin --output-tsv out.tsv --output-parquet out.idparquet
```

**In-process rescoring.** `--rescore` runs every Percolator pass with the native Percolator
engine in process (the algorithm of upstream Percolator master, commit a9783ee8, and
Percolator's result files); no Percolator binary or Docker is needed. With `--xl`,
`--rescore` rescores the cross-link matches on the same engine, and their q-values stay andes'
class-wise TT/TD/DD estimates. Rescoring adds a q-value and PEP to the outputs and writes `<stem>.q<fdr>.tsv`
(targets at q ≤ `--psm-fdr`, default 0.01, e.g. `--rescore --psm-fdr 0.01`). `--psm-fdr` and
`--pep` do nothing without `--rescore`.

**Protein groups.** Every rescored run also writes `<stem>.protein_groups.tsv`: protein groups
by parsimony over protein families (a canonical entry with its isoform, variant and chain
entries is one family), each with a protein q-value from picked target-decoy competition.
`--protein-fdr 0.01` keeps only PSMs of groups at that level in the filtered TSV, and only their
families in the proteoform table; no quantification is needed
([`DOCS.md`](DOCS.md#protein-groups-and-protein-fdr)).

**Quantification (`--tmt`, `--lfq`, `--label`).** andes quantifies the confident PSMs in the same run:
`--tmt tmt10` reads the reporter ions of every identified MS2 (or its SPS-MS3 with
`--tmt-level 3`), applies the kit's impurity matrix (`--tmt-correction`) and reports the
precursor isolation purity; `--lfq` integrates the isotope chromatograms of every identified
precursor from the MS1 scans, with an experimental decoy-based feature q-value; `--label` measures
labelled pairs (SILAC, dimethyl). Each writes a versioned Parquet table (for example
`<stem>.tmt.parquet`, `<stem>.lfq.parquet`) and, with `--output-parquet`, the QPX
`quantms.feature.parquet` that quantms consumes. Normalization and protein roll-up stay
downstream ([`DOCS.md` §10](DOCS.md#10-quantification)). `--mbr` adds match between runs over
two or more inputs: every confident precursor is measured in every run, and transfers carry an
internal quant-quality q-value (`<stem>.mbr.parquet`, threshold `--quant-fdr`). The same stages
run one at a time with `andes quant library|extract|finalize` over a `--quant-dir`, for pipelines
that spread runs over machines. Results on ProteoBench, truth designs, TMT and a 500-run study
are on the [benchmark page](docs/benchmarks/lfq.md).

```bash
andes --spectrum tmt_run.mzML --database human.fasta \
      --rescore --tmt tmt10 --tmt-correction lot.txt --output-parquet run.idparquet
andes --spectrum run1.mzML --spectrum run2.mzML --database human.fasta --rescore --lfq
andes --spectrum run1.mzML --spectrum run2.mzML --database human.fasta --rescore --lfq --mbr
```

**Several runs, protein groups for the whole dataset.** `andes inference` runs protein inference once
over the PSMs of many runs ([`DOCS.md`](DOCS.md#several-runs-andes-inference)).

**[quantms](https://github.com/bigbio/quantms).** Point the search step at `andes`. Use named
flag values; legacy numeric values are rejected ([`DOCS.md` §8](DOCS.md#8-legacy-numeric-values--behavior-notes)).

## Selecting the scoring model

andes picks a model by `(activation, instrument, enzyme, protocol)`, automatically for mzML,
`.raw` and `.d`. `--fragmentation` is needed only for MGF; `--protocol
<auto\|TMT\|iTRAQ\|iTRAQ-phospho\|phospho\|standard>` selects a labelled or enriched model;
`--model <slug>` loads one model by id (e.g. `hcd_qexactive_tryp_tmt`). The enzyme comes from
`--enzyme` (default trypsin). An uncovered regime uses the nearest model.

### Supported models

All 19 models are trained by andes on public PRIDE data; the store contains no MS-GF+-derived
model data.

| `model_id` | activation / instrument / enzyme / protocol | Training data (public PRIDE) | Benchmark |
|---|---|---|---|
| `hcd_astral_tryp` | HCD / OrbitrapAstral / Trypsin / Automatic | PXD046453 | Astral |
| `hcd_qexactive_tryp` | HCD / QExactive / Trypsin / Automatic | PXD009875, PXD028735, PXD061135 | global default model |
| `hcd_qexactive_tryp_tmt` | HCD / QExactive / Trypsin / TMT | PXD010429, PXD017092 | — |
| `hcd_qexactive_tryp_itraq` | HCD / QExactive / Trypsin / iTRAQ | PXD002214, PXD003702 | — |
| `hcd_qexactive_tryp_phosphorylation` | HCD / QExactive / Trypsin / Phosphorylation | PXD007740, PXD014525, PXD019646 | — |
| `hcd_highres_tryp_tmt` | HCD / HighRes / Trypsin / TMT | PXD016766 | — |
| `hcd_highres_nocleavage` | HCD / HighRes / NoCleavage / Automatic | PXD004894, PXD006939 | — |
| `hcd_highres_nocleavage_phosphorylation` | HCD / HighRes / NoCleavage / Phosphorylation | PXD004894, PXD006939 | — |
| `cid_lowres_tryp` | CID / LowRes / Trypsin / Automatic | PXD009875 + PXD000865 | UPS1 (low-res) |
| `hcd_lowres_tryp` | HCD / LowRes / Trypsin / Automatic | ion-trap HCD scans (ITMS, hcd) of PXD056948, PXD063913, PXD067562, PXD072063 | HCD on ion trap PXD012131, PXD033117, PXD042919, PXD023374 |
| `cid_lowres_tryp_tmt` | CID / LowRes / Trypsin / TMT | PXD016999 + PXD014502 + PXD017092 | TMT a05058 (low-res) |
| `cid_lowres_lysc` | CID / LowRes / LysC / Automatic | PXD000900 | ⚠ limited training data |
| `cid_lowres_argc` | CID / LowRes / ArgC / Automatic | PXD000900 | ⚠ limited training data |
| `cid_lowres_gluc` | CID / LowRes / GluC / Automatic | PXD000900 | ⚠ limited training data |
| `ethcd_qexactive_tryp` | EThcD / QExactive / Trypsin / Automatic | ProteomeTools EThcD/ETciD scans (PXD004732, PXD010595) | EThcD PXD010154, PXD023835; HLA EThcD PXD064573 (non-specific route) |
| `etd_highres_tryp` | ETD / HighRes / Trypsin / Automatic | PXD004732, PXD010595 | — |
| `etd_highres_tryp_phosphorylation` | ETD / HighRes / Trypsin / Phosphorylation | PXD007058 | — |
| `etd_lowres_tryp_phosphorylation` | ETD / LowRes / Trypsin / Phosphorylation | PXD019646 | — |
| `uvpd_qexactive_tryp` | UVPD / QExactive / Trypsin / Automatic | PXD003109, PXD018176, PXD065289 | — |

<sub>Training data: the PRIDE accessions in each model's `dataset` field in `resources/models/`.
**⚠ limited training data:** few PSMs were available, so treat these models as best-effort.</sub>

To train your own, see [`TRAIN.md`](TRAIN.md).

## Chimeric / co-isolated peptides (`--chimeric`, experimental)

With `--chimeric` (mzML or Thermo `.raw`), pass 1 is the normal search, keeping the same top-N
candidates per scan (`--top-n`, default 10). Pass 2 takes the best one as the primary peptide,
finds co-isolated precursors in the MS1 isolation window and searches the residual spectrum for
a second peptide. The PIN keeps one row per peptide and modification multiset per precursor
([`DOCS.md` §3a](DOCS.md#3a-pin-columns)).

On Astral with an entrapment database (Percolator, three seeds), at an equal 1% entrapment-estimated FDP, it
gives 93,276–95,167 PSMs against 48,865–49,730 without `--chimeric` (+91%) and 35,652–36,284
distinct peptide sequences against 30,292–30,740 (+18%), over three shuffle databases (`42142e22`,
2026-12-27). At nominal q ≤ 0.01 its entrapment-estimated FDP is 0.90–1.01%, against 0.85–1.00% without. On earlier
builds, on UPS1 (with entrapment) PSMs at q ≤ 0.01 rose from 15,838 to 17,112 (+8.0%) with
entrapment hits flat (166 → 167). On phospho it gives 39,470–39,592 PSMs and 15,107–15,156
peptides, above top-1 (39,404–39,489 / 15,046–15,084). The phospho entrapment-estimated FDP at nominal q ≤ 0.01
was measured only with one candidate kept per scan in pass 1 (1.18%, against 1.05% without
`--chimeric`), not with the alternatives kept.

## Data-independent acquisition (`--dia`, experimental)

`--dia` (mzML or Thermo `.raw`) searches each MS2 scan against every peptide whose precursor m/z
lies in its isolation window and has an MS1 peak within 5 ppm in the nearest survey scan or one
either side. This is a spectrum-centric search, as in MSFragger-DIA, not a peptide-centric
peak-group search as in OpenSWATH or DIA-NN; it needs a FASTA and no spectral library. The PIN
gets 16 columns from the neighbouring cycles of the same window (fragment and MS1 co-elution,
summed apex, support across cycles). With `--rescore`, Percolator trains at `--trainFDR 0.05`,
andes refines each run's predicted RT on the first pass's confident targets, and Percolator runs
again. On Orbitrap Astral the fragment tolerance is 7 ppm unless `--fragment-tol-*` is set. With
`--predict ms2`, the search keeps 100 rows per scan, scores each with five fragment-evidence
columns (`dia_llr` and four variants, below), trims the scan to `--top-n` rows by RawScore plus the
andes-ms2 spectral angle (both z-scored) before the other DIA columns, and adds summed-spectrum and
elution-profile columns that score each candidate's predicted fragments over neighbouring cycles.

On the ProteoBench Astral entrapment set OpenDIA uses (two 15-min, 2 Th window runs), at an
entrapment-estimated FDP of 1% (precursors, mean of 5 Percolator seeds):

| | raw01 | raw02 | wall time per run |
|---|---:|---:|---|
| andes `--dia --rescore --predict rt,ms2` | 1,928 | 2,050 | 6.7–8.0 min (14 threads) |
| DIA-NN 2.2, own decoys | 2,067 | 2,301 | 8.8–13.5 min (14 threads) |
| OpenDIA arm E | 1,694 | 1,628 | |

andes's nominal q ≤ 0.01 measures 1.1% / 0.8% entrapment-estimated FDP. The two tools' wall times come from
different machines. Commands, every tested variant and the remaining gap to DIA-NN are in
[`docs/benchmarks/dia/`](docs/benchmarks/dia/README.md).

`--dia` also reads Bruker diaPASEF `.d` runs. Their FDR is not calibrated yet: q ≤ 0.01 measured a
5-7% entrapment-estimated FDP on an entrapment test (DOCS.md, "DIA").

## Secondary modifications (`chemistry` stage, experimental)

A strategy with a `chemistry` stage (`--strategy <file>`, see DOCS.md) searches the spectra pass 1 missed against confident proteins with a fixed tier of
five chemistries (oxidation, deamidation, two pyro-Glu losses, protein N-terminal acetyl). It
does not discover new modifications and runs on high-resolution data only. On Astral it gives
40,028 PSMs (+4.3%), but its Pass-2 PSMs (`IsRefinement = 1`) sit at **~2.8% FDP** under a
merged 1% threshold; threshold them separately for 1% on modified PSMs ([`DOCS.md`](DOCS.md#chemistry-stage--secondary-chemistry-cascade)).

## Variant calls checked against knockoffs (`--knockoffs`, `--proteoform-fdr`)

**Aim.** A PSM on a UniProt variant entry claims that the sample carries that variant. Most false
claims are not random matches. They are a canonical peptide that a common modification or an
isotope error makes look like the variant: N→D and Q→E look like deamidation, G→A and D→E like
methylation, and a one-isotope mis-pick fits a +1 Da substitution. Decoys model only random
matches, so a decoy-based q-value does not see this error. Measured against donor genotypes, 65%
of the variant PSMs accepted at a class q-value ≤ 0.01 were variants no donor carries, and 96% of
the deamidation-like ones were. Knockoff variants give the variant claim a null that makes the
same mistakes.

**How it works.**
1. **Knockoff entries.** Each single-residue variant X→Y of a canonical sequence, from
   `--uniprot-variants` or `--annotations`, gets up to `--knockoffs` (default 4) knockoff entries. A knockoff is the same
   substitution at another position of the same sequence that holds X, where:
   - the next residue matches: the same residue when X is N, Q, K or R or either next residue is
     P or G, otherwise the same residue class;
   - the N-x-S/T sequon status is the same;
   - the position lies in another enzymatic span whose length is within 3 residues of the real
     one's and between 6 and 50;
   - every variant UniProt lists for the protein is at least 10 residues away.

   The positions are chosen at random but reproducibly, from the accession and the variant id.
   A knockoff is almost certainly absent from the sample. A modification or an isotope error that
   mimics the real substitution mimics the knockoff equally well. Knockoffs are variant entries:
   they get decoys, PIN flags and Percolator scores exactly like real variants
   (`sp|P04637_KO1_D21H_VAR_005851_D7H|P53_HUMAN` moves `VAR_005851_D7H` to position 21).
2. **Knockoff q-value.** After Percolator and the class FDR, variant-class PSMs are split by
   substitution class (deamidation-like, methyl-like, oxidation-like, other). Within a class, the
   knockoff PSMs above a score estimate how many real variant PSMs above it are false. A knockoff
   PSM counts 1/k for a variant with k knockoffs, and the estimate starts at 1/K for a finite-sample
   margin, with K the most knockoffs any variant has:

   FDP(t) = (1/K + Σ 1/k over knockoff PSMs ≥ t) / (real PSMs ≥ t whose variant has knockoffs)

   A real PSM's knockoff q-value is the smallest FDP over the thresholds at or below its score. Its
   reported q-value is the largest of the global, class and knockoff q-values.
   With claims from several sources, each substitution class is split further by prior tier
   (`sample`, `common`, `curated`, `catalogue`; see
   [`DOCS.md` §1a](DOCS.md#annotation-files---annotations)), so a sample's own variants and
   catalogue variants do not share one estimate.
3. **Untested variants.** A variant with no position that qualifies for a knockoff has no null, so
   its PSMs are not accepted. Measured against genotypes, those variants are false several times
   more often than the tested ones, so the tested variants' estimate cannot be lent to them.
4. **Reporting.** Variant-class PSMs (every protein a variant entry) are accepted at
   `--proteoform-fdr`, every other PSM at `--psm-fdr`. Knockoff PSMs stay in the PIN as targets; they
   are left out of the QPX bundle. They are never in the filtered TSV, quantification, MBR or the
   proteoform table, and knockoff accessions are dropped from other rows' protein lists.

**Input and parameters.** Variants from a UniProt XML database (`--uniprot-variants`) or from
annotation files (`--annotations`), and `--rescore`.

| Flag | Default | Effect |
|---|---|---|
| `--knockoffs` | `4` | Knockoffs per single-residue variant. `0` turns them off and leaves variant PSMs to the class FDR alone. |
| `--proteoform-fdr` | the larger of `--psm-fdr` and 0.05 | q-value cutoff for variant-class PSMs in the filtered TSV, the proteoform table and quantification. |
| `--uniprot-evidence` | `experimental` | Minimum evidence for a variant to be searched (`curated` was used below). |

The run log gives, per substitution class, the knockoff entries made, the variant PSMs accepted
before and after the knockoff q-values, how many were tested, and the estimated false share:

```
UniProt XML: 39142 knockoff variant entries (44773 single-residue variants with no position for a knockoff)
Rescore: variant PSMs at q<=0.05 per substitution class, before -> after knockoff q-values:
  deamidation-like 1201 -> 0 (147 tested; knockoffs 150.6, false share 1.02), methyl-like 212 -> 89 ...
```

```bash
andes --spectrum run1.mzML --spectrum run2.mzML --database uniprot_sprot_human.xml.gz \
  --uniprot-variants --uniprot-evidence curated --rescore --output-pin variants.pin
```

**Current benchmark.**

*Genotype truth.* PXD022787 (four donors, one TMT10 set, 69 runs, ion-trap MS2) was searched
against reviewed human UniProt with curated variants. The donor-haplotype tags of the personal
protein FASTA deposited with the dataset label each reported variant as carried or absent. The
true FDP below counts the labelled PSMs whose variant no donor haplotype carries:

| Setting | Variant PSMs reported | Absent / labelled | True FDP | Variants reported (true FDP) |
|---|---|---|---|---|
| No knockoffs, class q ≤ 0.01 | 2,452 | 1,075 / 1,653 | 65% | 552 (33%) |
| No knockoffs, class q ≤ 0.05 | 3,886 | 1,872 / 2,622 | 71% | 840 (45%) |
| Knockoffs, `--proteoform-fdr 0.05` | 201 | 4 / 160 | **2.5%** | 83 (3.4%) |
| Knockoffs, `--proteoform-fdr 0.10` | 307 | 14 / 233 | **6.0%** | 126 (8.2%) |

Only 0.55% of the knockoffs turned out to be a real donor variant, so the null is clean.

*Prior tiers.* The same EN-TEx runs were searched against a FASTA of reviewed human UniProt plus
an annotation file holding UniProt's 83,472 single-residue variants. In one arm, the variants a
donor carries were given a sample genotype (tier `sample`), as a sample's own variant calls
would be. In the other, every variant was in one tier. At `--proteoform-fdr 0.05`:

| Setting | Carried variant PSMs (variants) | Donor-absent PSMs (variants) | entrapment-estimated FDP, PSMs | entrapment-estimated FDP, variants |
|---|---|---|---|---|
| One tier | 218 (83) | 13 (7) | 5.6% | 7.8% |
| Tiers split | 329 (122) | 8 (3) | 2.4% | 2.4% |

Separate tiers recover half again as many carried variants and stay below the 5% target, which
one shared tier does not. A variant peptide that a reference protein holds once I and L are taken
as equal (for example a V→L variant spelling a paralog's `…VIDEVR` as `…VLDEVR`) is reported for
that reference, not as the variant. Without that step, one such tubulin peptide alone gave 42
false variant PSMs here.

*Cost on the rest of the search.* Knockoffs grow the variant entries by about 60%. PSMs at
q ≤ 0.01 change by −0.43% on pooled Astral DDA (PXD070049, 21 runs: 1,003,367 → 999,103) and by
−0.30% on the TMT set. Search time is unchanged. On the Astral set, 129 variant-class PSMs are
reported at `--proteoform-fdr 0.05`.

**Limits.**
- About 30% of single-residue variants can be given a knockoff, so most variants are not reported.
- Multi-residue variants, indels, isoform-borne variants, isoforms and mature chains get no
  knockoffs. Variant-class PSMs of those are not accepted while knockoffs are on; isoform and
  chain PSMs keep the class FDR.
- The calibration is measured on one genotyped dataset with low-resolution MS2. Small counts
  make the deamidation- and oxidation-like classes the least certain.

## Intact N-glycopeptide search (`--glyco`, experimental)

`--glyco` identifies the backbone and the glycan composition from one MS2 scan.

```bash
andes --spectrum sample.mzML \
      --database proteins.fasta \
      --decoy-strategy sequon \
      --glyco --glyco-species human \
      --output-pin results.pin
```

- A glycan database is required: `--glyco-species` (`human`, `mouse`,
  `mouse-large`, `high-mannose`) or your own `.gdb` with `--glyco-glycan-gdb`.
- Output is `results.glyco.pin` and, with `--rescore`, the PSMs at `--psm-fdr` in
  `results.glyco.q0p01.tsv`. `--output-tsv`, `--output-parquet`, a chemistry stage and `--pep` are
  rejected. If you run Percolator on the PIN yourself, use `--trainFDR 0.05`.
- Use `--decoy-strategy sequon`; the other generated decoys carry fewer sequons than their targets,
  which makes q-values anti-conservative.
- Rescore the fractions of a sample together: give them all to one command with `--rescore`, or
  search each separately, concatenate the `.glyco.pin` files (one header) and run Percolator once.
  One fraction has too few decoys for a stable 1%.
- `--rescore --lfq` (with `--mbr` for several runs) quantifies the glycopeptides at `--psm-fdr`; see
  [`DOCS.md` §9](DOCS.md#9-glycopeptide-search-experimental--advanced-knobs).
- HCD/CID and ETD/EThcD/AI-ETD are supported; c/z fragments localize the glycosite. The site is
  reported as `@N<pos>` only for a single N-X-S/T sequon, otherwise `@N?`.

On one mouse-liver fraction (PXD005553) andes reports 6,992–7,072 glycoPSMs at 1% at
0.61–1.35% entrapment-estimated FDP (three peptide-level entrapment databases × three seeds, 2026-10-23),
confirming 88.2–88.4% of the depositors' (pGlyco2) and 89.3–89.7% of a reanalysis's
(MSFragger-Glyco) identifications, in about 6 minutes and 5.6 GB on 8 threads ([`docs/benchmarks/`](docs/benchmarks/identification.md#glyco-mouse-liver-pxd005553)).
`--glyco-peptide-first` finds ~2% more at ~13x the run time.
No glycan-level error rate exists: the decoys are peptide decoys, so no q-value or FDP
here says whether a glycan composition or glycosite is right.

Memory: `--glyco` runs on the out-of-core candidate index and holds in memory only the
candidates that carry an N-X-S/T sequon (3.2 of 28.0 million on the mouse fraction above), so
that run peaks at 4.5 GB with output identical to the former in-RAM path (20.0 GB). All flags:
[DOCS.md §9](DOCS.md#9-glycopeptide-search-experimental--advanced-knobs).

## Cross-linked peptides (`--xl`, experimental)

`--xl "DSSO (K, S, T, Y, Protein N-term)"` searches cross-linked peptide pairs for the named
reagent and writes match, residue-pair and protein-pair tables with their own FDR. It is not
combined with `--glyco` or `--dia`. The reagent syntax, the output files and the config key are in
[`DOCS.md`](DOCS.md#crosslinkers---xl-experimental); the ground-truth benchmark is in
[`docs/benchmarks/xl/`](docs/benchmarks/xl/README.md).

## Reading Thermo `.raw` files

Pass `--spectrum sample.raw`. Output is identical to the equivalent mzML (checked scan-for-scan
on a 2.4 GB Orbitrap Astral run). Release archives (macOS x64/arm64, Windows x64, Linux x64)
bundle a .NET 8 runtime. From source, install the
[.NET 8 SDK](https://dotnet.microsoft.com/download/dotnet/8.0) (the build compiles a small
.NET shim over Thermo's RawFileReader, offline) and build with rustc ≥ 1.89:
`RUSTUP_TOOLCHAIN=stable cargo build --release -p andes --features thermo`. Running needs only
the .NET 8 runtime and, on Linux, the ICU library (the `libicu` package), which the bundled
runtime does not include.

andes uses a bundled `dotnet/` next to the binary, else `DOTNET_ROOT` or a system install;
containers can start from `mcr.microsoft.com/dotnet/runtime:8.0`. Thermo's RawFileReader
assemblies ship in `crates/input/shim/lib/` and are embedded in the binary, under Thermo's own
license (`crates/input/THERMO_LICENSE.txt`). That license covers only native Thermo `.raw`
reading. Builds without the `thermo` feature contain no Thermo code, and the license does not
apply to them. In builds that include it, the license applies when you read `.raw` files
natively; if you read only mzML, MGF, Bruker `.d` or other formats, or convert `.raw` files to
mzML with another tool first, you do not use RawFileReader.

## Reading Bruker timsTOF `.d` files

Pass `--spectrum sample.d` (a directory), or the run as an archive (`sample.d.zip`,
`sample.d.tar`, `sample.d.tar.gz`, `sample.d.tgz`, `sample.d.gz`), which is unpacked into
`--temp-dir` for the run. The pure-Rust [`timsrust`](https://crates.io/crates/timsrust)
reader needs no vendor runtime; build with `--features timstof` (rustc ≥ 1.89):

```bash
cargo build --release -p andes --features timstof
andes --spectrum sample.d --database human.fasta --output-pin out.pin
```

Scope: DDA-PASEF. Each precursor gives one MS2 spectrum, summed over all its PASEF
selections, centroided and converted to m/z with the run's calibration. The MS1 survey frames
are read too (centroided and m/z-calibrated per run against the instrument's precursor
records), so `--lfq`, `--quant-dir`, `--mbr`, `--chimeric` and `--precursor-cal` run on `.d`
input. The search reads MS1 summed over ion mobility; quantification reads it resolved by ion
mobility and measures each precursor within a mobility window around its identifications'
1/K0 (width learned per run), so a co-eluting ion at the same m/z and another mobility stays
out of its traces. Ion mobility is not scored. A TDF holds no MS3 scans, so `--tmt-level 3` is an
error (reporters are read from the MS2). Runs written with the frame compression of early
acquisition software (TDF compression type 1) are not readable; convert them to mzML.

## Development

The code is a Cargo workspace under `crates/`:

| Crate | Content |
|---|---|
| `andes` | the `andes` binary: command line, config, run orchestration |
| `input` | spectrum, FASTA, UniProt and PEFF readers |
| `model`, `scoring` | shared types and constants; the scoring models and features |
| `search` | candidate index, matching, chimeric, refine and the other search passes |
| `output` | PIN, TSV and QPX Parquet writers |
| `quant`, `rescore` | quantification and match between runs; the in-process rescoring engine (the Percolator algorithm) |
| `model-train`, `onnx-infer` | training the scoring models; ONNX inference of the predictors |
| glyco and cross-link crates | the `--glyco` and `--xl` searches |

```bash
cargo build --release --workspace
cargo test --release --workspace
cargo clippy --workspace --all-targets -- -D warnings
```

CI runs the same commands, plus the PIN goldens
(`cargo test -p andes --release --test pin_goldens -- --ignored`). Format only the
files you change (`rustfmt <file>`); `main` is not fully formatted. Before changing code read
[`AGENTS.md`](AGENTS.md) and the guides in [`docs/dev/`](docs/dev/) (bug prevention,
logging, CLI reports, performance, citations, FDR validation, benchmarks, constants, CLI flags).
Benchmark methods and the scripts that regenerate the tables above are in
[`docs/benchmarks/`](docs/benchmarks/README.md); model training is in [`TRAIN.md`](TRAIN.md).

## Citation

If you use andes in published work, please cite:

> bigbio (2026). andes: a data-driven peptide search engine for the quantms ecosystem. https://github.com/bigbio/andes

## License

andes is released under the **Apache License 2.0** — see [`LICENSE`](LICENSE) for the full text and [`NOTICE`](NOTICE) for attribution.
