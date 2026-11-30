# Open (mass-offset) search

`--open-search` takes the modification mass from the precursor offset instead of a declared
variable modification, and reports the offset and, when the fragment ions place it, its residue.

The benchmark follows Yu et al., *Nat. Commun.* 2020, "Identification of modified peptides using
localization-aware open search" (DOI 10.1038/s41467-020-17921-y): a **substituted** database is
searched against **unmodified** spectra, so the mass offset is a known substitution's mass
difference and the substituted residue is the ground-truth site. One PXD001468 file (HEK293T,
Q Exactive) supplies 8,555 single-substitution truth cases.

| metric (q ≤ 0.01) | andes 0.4.0 open search |
|---|---:|
| truth offsets recovered within 0.02 Da | **4,128 of 8,555 (48.3%)** |
| median absolute offset error | **0.7 mDa** |
| called sites that are the substituted residue | **2,056 of 2,283 (90.1%)** |
| open-search PSMs / substitution-containing | 20,160 / 6,301 |

The method, the shifted-ion shortlist A/B and the `--optimize` arm are in
[`substitution/README.md`](substitution/README.md). The comparison with MSFragger LOS's published
numbers, with Sage 0.14.6 run locally on the same file, and with the paper's 24-file totals is in
[`compare.md`](compare.md).

Reproduce with [`run_substitution_bench.sh`](run_substitution_bench.sh); set
`SAGE=/path/to/sage` to add the Sage arm.
