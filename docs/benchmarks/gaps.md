# Known gaps in the benchmarks

| gap | size | status / where to fix |
|---|---|---|
| Label-free quantification rests on two ProteoBench datasets and one Percolator seed (three for error control) | best scores use `quantity_normalized`; raw is `quantity`; Astral CV 0.093 above most listed submissions; MBR entrapment error measured on QExactive only; leaderboard scored by `proteobench` 0.17.0, andes by 0.18.6; several engines' transfer control unchecked | open |
| Not yet at protein FDR | truth designs and their DE (andes at PSM FDR, MaxQuant and FragPipe at 1% protein FDR), knockout interference, TMT match between runs, glyco, cross-links, open search, DIA pages | open |
| Protein FDR on small runs | one of six timsTOF plasma draws passes no andes group because two decoy groups score above every target; why they score that high is not known | open |
| TMT known ratios | one run each of FragPipe and MaxQuant; quantms not compared on these sets; FragPipe 21.1 is not the newest version; twelve of the 16 sets were used while the workflow was developed | open |
| TMT with reporters in MS2, PXD014750 | protein groups and match between runs, but no protein ratio comparison with FragPipe (seven other MS2 sets have one) | open |
| Entrapment designs disagree | UPS1: natural 2.10–2.13% against shuffle 0.86–0.97%; timsTOF astrocytes: natural 1.23–1.70% against shuffle 0.79–0.98% on one draw (0.74–1.24% on five more) | the shuffle is the primary reading ([Methods](methods.md#method-notes)); the 500-run study has no entrapment |
| Not re-measured at `42142e22` | wall time and memory of andes and Comet (VM), glyco, truth designs, TMT knockout, timsTOF on mzML, natural entrapment without conserved hits, ProteoBench abundance quartiles and error control, non-default `--predict` settings, phospho agreement with MaxQuant | open |
| Single files | phospho is one file, peptide-level only; the chemistry stage measured on Astral only | open |
| Glyco composition on fucose-rich tissue | heart and lung: backbone agrees with pGlyco2 94–99%, composition 68–78% (97% on liver) | open |
| Missing tool arms | no MaxQuant run for PXD014415 or PXD030780; FragPipe has no MBR-off run; MaxQuant MBR-on rows unfiltered except in the filtered-matches table | open |
| Not benchmarked | iTRAQ, phosphosite localisation, timsTOF quantification; Java MS-GF+ not re-run under current defaults (counts historical) | open |
