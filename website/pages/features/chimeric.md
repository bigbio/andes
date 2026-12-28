# Chimeric cascade

## The problem

A fragmentation spectrum is often a mixture: the isolation window lets in more than one peptide.
A search that reports one peptide per spectrum leaves the second one unexplained, and its
fragments become noise for the first.

## How it works

```mermaid
flowchart TD
    A["Pass 1: normal search<br/>keep the top-N candidates per scan"] --> B["Primary peptide<br/>= best candidate"]
    B --> C["Find co-isolated precursors<br/>in the MS1 isolation window"]
    C --> D["Subtract the primary's<br/>fragment ions: residual spectrum"]
    D --> E["Pass 2: search the residual<br/>for a second peptide"]
    E --> F["PIN rows: one per peptide and<br/>modification multiset per precursor"]
```

Keeping the pass-1 *alternatives* rather than only the best candidate is what made the second
pass pay off.

## What it changes

Astral (PXD070049), at an entrapment-estimated **entrapment-estimated FDP of 1%**, three shuffle databases ×
Percolator seeds 42, 1 and 2:

![PSMs at an entrapment-estimated FDP of 1%, default and --chimeric](../figures/chimeric.svg)

Distinct peptides rise by a smaller factor (35,652–36,284 sequences against 30,292–30,740), so most of the
extra PSMs are second peptides of spectra whose first peptide was already known: the gain is
mainly **depth**, with some new coverage. The comparison is made at an equal *true* FDP of 1%,
because equal nominal q-values need not mean equal error; at q ≤ 0.01 the entrapment-estimated FDP is 0.90–1.01% with
`--chimeric` and 0.85–1.00% without. Measured at `42142e22` (2026-12-27). On UPS1, on an earlier build,
PSMs at q ≤ 0.01 rose 8.0% with entrapment hits flat. The [benchmark report](../benchmarks/details.md#summary) has the
conditions.

Needs mzML or Thermo `.raw`; timsTOF `.d` falls back to a normal search.

```bash
andes --spectrum sample.raw --database proteins.fasta --chimeric --rescore --output-pin out.pin
```
