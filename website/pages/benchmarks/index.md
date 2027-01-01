# Benchmarks

andes is measured on public PRIDE datasets for identification and quantification. Identifications
are counted after Percolator at `q ≤ 0.01`. Where the database carries an entrapment component,
we also report the **true** false discovery proportion (FDP), which says whether the nominal 1%
holds. Comparison engines are named with their version, and their numbers come from runs with
the same rescoring, or from a public leaderboard.

This page is a visual summary. Dates, commits, database definitions and every row are in the
[full benchmark report](details.md); [how to reproduce](reproduce.md) lists the commands.

## Identifications

![PSMs at q ≤ 0.01](../figures/psms.svg)

These counts, and the gains read from them, are at nominal q, not at a matched entrapment-estimated
FDP. Protein groups at 1% protein FDR are in the [identification tables](identification.md).

Java MS-GF+ was measured on UPS1 only, in an earlier session, and not re-run. UPS1 used
entrapment databases (bars at the midpoint of the range). The phospho set is searched against mouse proteins with a whole-protein shuffled
entrapment, the database both engines used.

## Time, CPU and memory

![andes as a percentage of Comet](../figures/cost_relative.svg)

The same measurements in absolute terms:

![Wall time, CPU time and peak memory](../figures/cost.svg)

andes and Comet ran on the same machine; andes is an earlier build (`2051616b`, 2026-10-23) than the
one counted above. Wall times vary 5–15% between sessions; CPU time is steadier. Bars for andes are the midpoint
of the reported range. UPS1 is left out: its andes run was on another host.

## Error control: does the nominal 1% hold?

![Entrapment-estimated FDP at nominal 1%](../figures/true_fdp.svg)

Each bar spans the entrapment-estimated FDP over Percolator seeds and database
realisations (timsTOF: per-run means over six shuffle draws). The peptide-level shuffle is the
primary design; the foreign (*Arabidopsis*) and natural (*E. coli*, yeast) entrapments are
cross-checks. On UPS1 the two designs disagree: the natural *E. coli* entrapment reads 2.10–2.13%,
about half of it (checked on an earlier build) on conserved proteins that may really be in the sample.
Read the [method notes](methods.md#method-notes) before comparing across rows.

## Optional modes

![Chimeric mode on Astral](../figures/chimeric.svg)

`--chimeric` reports second and later peptides per spectrum. Counts are at an entrapment-estimated
FDP of 1% on Astral.

![DIA on the ProteoBench Astral set](../figures/dia_astral.svg)

`--dia` on the DIA set and metric OpenDIA uses: precursors at an entrapment-estimated FDP of 1%,
andes as the mean of five Percolator seeds. Details on the [DIA benchmark page](dia.md).

## Also benchmarked

- **Glycoproteomics** against five published tools on PXD065680:
  [glyco benchmark](glyco.md).
- **Quantification** (label-free with match between runs against the ProteoBench leaderboard, TMT
  reporter-ion accuracy): [quantification](../quantification.md).
- timsTOF DDA-PASEF and the mouse-liver glyco set are in the [identification report](identification.md).
