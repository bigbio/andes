# Simulated substitutions: localization accuracy

This is the benchmark design of Yu et al., *Nat. Commun.* 2020, "Identification of
modified peptides using localization-aware open search": a **substituted** database is searched
with open search against **unmodified** spectra, so the mass offset is a known substitution's
mass difference and the substituted residue is the ground-truth site. It measures the two things
the paper is about — whether the modified peptide is found, and whether the offset is placed on
the right residue — without depending on any declaration of the modification.

## Data and method

| | |
|---|---|
| Spectra | PXD001468, `b1906_293T_proteinID_01A_QE3_122212.mzML` (HEK293T, Q Exactive), 41,820 MS2 |
| Plain database | `UP000005640_9606.fasta` (20,610 human entries) |
| Substituted database | `UP000005640_9606_modified.fasta`, same entries with **58,015 random substitutions over 8,832 proteins** (offset range −129..+129 Da) |
| andes | 0.4.0, `--rescore` (the native rescoring engine) |
| Cross-check | external Percolator 3.7.1, `--seed 42 -Y --only-psms=false` |

Two searches of the same spectra:

- **reference** — narrow search against the plain database with the paper's variable mods
  (andes defaults: carbamidomethyl-C fixed; oxidation-M and protein-N-term-acetyl variable). Its
  PSMs at `q ≤ 0.01` are the truth peptides.
- **open** — `--open-search --open-search-delta=-150..150` against the substituted database,
  fixed mods only. `--precursor-mono auto` is active, and the localization-aware re-score runs
  on every offset candidate.

For every reference PSM whose span carries **exactly one** substitution, the truth is that
substituted peptide and the offset `reference_calc_mass − substituted_span_mass`
(original − substituted, so a mutation that makes the peptide lighter gives a positive offset).
Peptides with variable mods are excluded (the simulation is on unmodified spectra).

## Results

| metric | value |
|---|---:|
| reference PSMs at `q ≤ 0.01` | 23,020 |
| single-substitution truth cases | **8,537** |
| open-search PSMs at `q ≤ 0.01` | 20,167 |
| of which substitution-containing | 6,315 (Type 1+2 share 0.767) |
| same reference PSM (SpecId) with the substituted peptide | 4,573 (53.5% of truth) |
| … with the offset within 0.02 Da | **4,129 (48.4%)** |
| … whose site was called | 2,284 (55.5% of those) |
| … at the substituted residue | **2,052 (89.8% of called)** |
| median absolute offset error | **0.0007 Da** |

The numbers are from andes' own rescoring engine (`--rescore`), which takes about 3 s on this
file. The external Percolator cross-check gives 23,053 reference PSMs, 8,555 truth cases,
20,160 open PSMs, 4,128 offsets within 0.02 Da (48.3%) and 2,056 of 2,283 correct sites (90.1%)
at seeds 42, 1 and 2 (4,128 / 4,134 / 4,117), so the two engines agree to within 0.1 points.
The entrapment FDP and cost are in [`../compare.md`](../compare.md).

Recovery uses the reference PSM's SpecId (scan plus its candidate row). Matching on scan + peptide
instead gives 4,845 recovered peptides and 4,354 offsets within 0.02 Da (56.8% and 51.0% of the
8,537 truth cases, median error 0.0007 Da); the SpecId rule above is the conservative one.
[`../compare.md`](../compare.md) uses scan + peptide for both tools.

## Shifted-ion shortlist (A/B)

The shortlist votes on each observed peak and on its complement
(`b + y = peptide + 2 H+`, so a shifted fragment's complement is the unmodified peptide's own
ion). This table is a development measurement on the pre-review code, with a regular-vote arm
that a then-present flag selected (the flag has been removed); the current configuration's
numbers are in the Results and Summary above.

| metric | off | on (default) |
|---|---:|---:|
| open-search PSMs at `q ≤ 0.01` | 18,403 | 18,645 |
| same scan + substituted peptide | 3,235 (37.8%) | **3,726 (43.5%)** |
| offset within 0.02 Da | 2,516 (29.4%) | **3,011 (35.2%)** |
| site correct / called | 1,395 / 1,531 (91.1%) | 1,595 / 1,772 (90.0%) |
| median absolute offset error | 0.00089 Da | 0.00078 Da |
| open-search wall | 120.5 s | 163.6 s |

The shifted vote recovers 20% more of the truth peptides at the correct offset; it costs 36% of
the open search's wall time and moves localization accuracy by one point (the extra cases are
slightly harder).

## Comparison with other tools

The paper's published totals, the same-file comparison with a local MSFragger LOS run and the local
Sage run are on one page: [`../compare.md`](../compare.md). In short, on this file andes reports
6,315 substitution-containing PSMs against MSFragger LOS's 4,744 (local) or 5,320 (published, its
own database) and Sage 0.14.6's locally measured 2,790; on the 8,537 truth cases the offsets are
recovered for 4,354 (andes), 3,086 (MSFragger) and 1,580 (Sage). The tools differ in substituted database, FDR procedure and — for Sage — the lack of a
monoisotopic precursor correction, so the page separates like-for-like columns from context.

Parameter optimization: the paper reports an average +10% PSMs across four datasets from mass
calibration plus parameter optimization (its benchmark search used 20 ppm and 100 peaks); andes
`--optimize` on one file gives +5.2% (23,020 → 24,261 PSMs). The two procedures optimize
different knobs (the paper searches fragment tolerance and peak count after a 2-D m/z/RT
calibration; andes searches precursor tolerance, top-N and charge range, and measures the
fragment window from the run).

## Summary of configurations (all on this dataset)

| reference search | open search | reference PSMs | truth cases | open PSMs | same peptide | offset within 0.02 Da | site correct / called | median offset error |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| default 20 ppm | open search | 23,020 | 8,537 | 20,167 | 4,573 (53.5%) | **4,129 (48.4%)** | 2,052 / 2,284 (89.8%) | 0.0007 Da |
| **`--optimize` (50 ppm)** | open search | 24,261 | 8,888 | 20,167 | 4,618 (52.0%) | 4,158 (46.8%) | 2,062 / 2,298 (89.7%) | 0.0007 Da |

The rates use their own truth denominator (8,537 vs 8,888): the optimized reference search
finds 5.2% more identifications, and the 351 extra single-substitution cases are harder than
average, so the rate is slightly lower while the recovered count is higher (4,158 vs 4,129).
The open search is the same run in both rows; only the reference (truth) search differs. An
earlier development A/B (regular vs shifted votes, pre-review code) is in the section above.

Reference-search settings, same file:

| reference setting | reference PSMs at 1% | truth cases | note |
|---|---:|---:|---|
| default 20 ppm | 23,020 | 8,537 | |
| `--precursor-cal auto` | 21,062 | — | tightens 20 ppm to 4.24 ppm, **−8.5%** |
| `--optimize` | 24,261 | 8,888 | picks 50 ppm on a strided 5,000-spectrum sample, **+5.2%** |

## Parameter search on the reference search

`--optimize` (a strided 5,000-spectrum sample) chose **50 ppm** (top-N 10, charge 2..=5) for the
reference search, where the tuned default is 20 ppm, and the reference's rescoring then had
**24,261 PSMs at 1%** instead of 23,020 (+5.2%). With that larger truth set (8,888
single-substitution cases) the open search recovers 4,158 (**46.8%**) with the offset within
0.02 Da, and 2,062 of 2,298 called sites (**89.7%**) are the substituted residue.

The gain is not automatic: a sample of the *first* 1,000 spectra preferred 5 ppm, which lost 7%
of the full file's PSMs. The grid needs a sample spread across the file and the native
rescorer's features to rank settings; both are what `--optimize` does (see `DOCS.md`).

The open search's own PSMs are reported at the same 1% (target-decoy) threshold as the
reference; no entrapment component exists in the human database, so this is a nominal rather
than a measured FDR (contrast the mouse-liver benchmark, where entrapment puts the offset rows
at 1.17%).

**Reading.** Roughly half of the reference peptides are recovered as their substituted form with
the correct mass, and when the fragmentation pins the offset to one residue, that residue is the
substituted one **90% of the time** at a median offset error of 0.7 mDa. Unlike MSFragger, andes
does not add shifted and regular ion matches into one hyperscore: it localises the offset and
re-scores the shifted form, keeping the better score. The localization accuracy conditional on a
called site is the part this implementation reproduces.

On calibration: andes' **fragment**-error calibration is automatic and was active (it sets the
feature tolerance and node-score window from confident matches), and the open search also uses
the MS1 monoisotopic correction. Its **precursor** calibration (`--precursor-cal auto`) is a
file-wide ppm shift followed by a tightened window; it is off by default and was not used here —
enabling it on the reference search tightens 20 ppm to 4.24 ppm, costs 16 s, and **loses 8.5% of
the PSMs** (23,020 → 21,062), matching its documented behaviour on the UPS1 benchmark (−7.6%).
The paper's supervised m/z- and RT-dependent mass calibration and its parameter-grid
optimization have no andes equivalent.

The 4,129 recovered offsets are 48.4% of the 8,537 truth cases but only 20% of the 20,167 open
PSMs: most open-search PSMs are background matches, which is expected when the whole proteome is
eligible at every offset.

## Reproduce

```bash
cargo build --release -p andes --bin andes --features thermo
export DOTNET_ROOT=~/.dotnet

./run_substitution_bench.sh /path/to/pxd001468-parent
# one file by default; passes OUT=<dir>, THREADS=<n> and ANDES=<binary> through.
# Add SAGE=/path/to/sage to run the Sage arm and write sage_report.json.
```

`run_substitution_bench.sh` runs both searches, both Percolator runs and
`analyze_substitution.py`, which writes `report.json` and `truth_by_scan.json` with the counts
above. With `SAGE` set it also runs Sage's wide-window search and `analyze_sage.py`, which scores
it against the same truth. The scripts take no hardcoded host paths.

## Limits

- One file of the four datasets in the paper; the other three are not on this host.
- The substituted database is the one already present in the PXD001468 download; its
  substitution rate (~1.3% of residues) is the design used here, not a re-run of the paper's
  generator.
- Variable-mod reference peptides are excluded, so 3,577 of the 23,020 reference PSMs are not
  scored; 10,906 more are excluded because their span has zero or several substitutions.
- The open search's FDR is nominal (target-decoy), not entrapment-measured.
- The Sage arm is one configuration of its wide-window search (20 ppm fragments, Sage defaults for
  scoring), scored by Sage's own q-value rather than Percolator, and it does not localise offsets.
  Its isotope-shifted offsets are reported as measured, not corrected.
