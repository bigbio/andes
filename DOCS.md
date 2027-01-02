# andes documentation

The full reference for the `andes` binary and its outputs; install and quick start are in
[`README.md`](README.md). `andes -h` shows the options a normal run needs; `andes --help`
shows every option, grouped under the headings below. The options only `--help` lists are
**advanced**: the engine derives them and reports what it chose, so they serve to reproduce
a measurement or override a derivation. A few test hooks and diagnostics are in neither help
(`--decoy-seed`, `--cal-min-spec-keys`, `--max-spectra`, `--precursor-mono-dump`,
`--glyco-scans`, `--debug-glyco`, `--glyco-mbr-match-train`).

| Heading | `andes -h` | `andes --help` adds (advanced) |
|---|---|---|
| Input and output | `--config`, `--spectrum`, `--database`, `--output-pin`, `--output-tsv`, `--output-parquet` | |
| Search | `--precursor-tol`, `--enzyme`, `--fixed-mods`, `--variable-mods`, `--decoy-strategy`, `--threads` | `--decoy-prefix`, `--decoy-suffix`, `--charge`, `--isotope-error`, `--max-missed-cleavages`, `--enzyme-specificity`, `--min-length`, `--max-length`, `--max-mods`, `--min-peaks`, `--top-n` |
| FDR | `--psm-fdr`, `--protein-fdr`, `--quant-fdr`, `--rescore` | |
| Modes | `--chimeric`, `--strategy`, `--glyco`, `--glyco-species` | `--chimeric-max-coisolated`, `--chimeric-max-kl` |
| Quantification | `--tmt`, `--lfq`, `--label`, `--mbr`, `--quant-dir` | |
| Database variants | | `--uniprot-variants`, `--uniprot-isoforms`, `--uniprot-chains`, `--uniprot-evidence`, `--annotations`, `--knockoffs` |
| Rescoring | | `--pep`, `--keep-pin` |
| Calibration and runtime | | `--precursor-cal`, `--score`, `--fragmentation`, `--protocol`, `--fragment-tol-ppm`, `--fragment-tol-da`, `--peak-filter`, `--ethcd-activation`, `--ms-level`, `--fragment-index`, `--index-cache-dir`, `--temp-dir`, `--model-store`, `--model`, `--gbdt-max-trees` |
| Prediction | | `--predict`, `--predictor-models`, `--predictor-backend`, `--predictor-nce`, `--predictor-instrument`, `--predictor-batch` |
| Isobaric (TMT, iTRAQ) | | `--tmt-level`, `--tmt-tol`, `--tmt-correction`, `--tmt-unmix`, `--mbr-wrong-log2`; `quant finalize` on a TMT study: `--sdrf`, `--pep` |
| Label-free | | `--lfq-tol`, `--lfq-rt-window`, `--lfq-gaussian-width`, `--lfq-min-cosine` |
| Labelled pairs | | `--label-reference`, `--label-arg-pro`, `--label-2h-enrichment-silac`, `--label-2h-enrichment-chemical`, `--label-heavy-enrichment` |
| Glycopeptides | | `--glyco-glycan-gdb`, `--glyco-glycan-wurcs`, `--glyco-core`, `--precursor-mono`, `--glyco-tol-ppm`, `--glyco-min-core-y`, `--glyco-hcd-pair`, `--glyco-max-peaks`, `--glyco-cz-max-charge`, `--glyco-y-max-charge`, `--glyco-retrieval-tol-ppm`, `--glyco-peptide-first`, `--glyco-index-sequon-only` |
| Advanced FDR | | `--proteoform-fdr`, `--mbr-donor-fdr`, `--quant-transfer-fdr`, `--quant-channel-fdr` |

`andes inference` and `andes quant finalize` take the search's database options (`--enzyme`,
`--fixed-mods`, `--variable-mods`, `--decoy-prefix`, `--decoy-suffix` and the Database variants)
with the same names and help, and read them from the search's config with `--config`. Options whose value is one of a list (`--decoy-strategy`, `--enzyme`, `--tmt`,
`--uniprot-evidence`, `--precursor-cal` and the enum options) print their possible values;
`--enzyme`, `--decoy-strategy` and `--tmt` also accept the aliases and any case listed in
their `--help` text.

---

## 1. CLI reference

Flags are kebab-case long options, defined in `crates/andes/src/bin/andes/cli/`: the search flags in
`options.rs`, the subcommands' in `commands.rs`, and the flag value types in `flags.rs`.

### Input formats

`--spectrum` picks the reader from the file extension; there is no format flag.

| Extension | Reader | Build requirement | Runtime requirement | Notes |
|---|---|---|---|---|
| `.mzML` / `.mzml` | mzML (streaming) | always built | none | Full activation + instrument auto-detection (§4). |
| `.raw` | Thermo RawFileReader | `--features thermo` | .NET 8 (bundled in release archives) | Same results as the equivalent mzML. Supports `--chimeric`. |
| `.d` | Bruker timsTOF (`timsrust`) | `--features timstof` | none | DDA-PASEF, MS2 only; runs from early acquisition software (frame compression type 1, about 2018 and older) are not readable, convert those to mzML. TOF fragmentation is beam-type CID, so it routes to a high-res HCD model (`hcd_qexactive_tryp` or its protocol variant until a TOF model ships), 20 ppm feature tolerance. `--chimeric` / `--precursor-cal` degrade to a normal search. |
| any other (e.g. `.mgf`) | MGF | always built | none | No metadata; MS2, model from flags. Parameters before the first spectrum (`COM=`, `MASS=`) are skipped, but for `CHARGE=`: it is the charge of spectra that give none. |

Native `.raw`/`.d` search MS2 only (MS3 reporter scans are filtered at load).

<!-- generated:search-flags:start -->
### Input and output

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--config` (command line only) | path | *(off)* | — | YAML file of options (config.example.yaml); a flag on the command line wins Sections and keys: DOCS.md §1b. | — |
| `--print-config` (advanced) (command line only) | path | *(off)* | — | Write the resolved settings as a config file that reproduces the run, then exit FILE, or `-` for stdout. Nothing is searched. Replay with --config FILE. | — |
| `--sdrf` | path | *(off)* | — | SDRF-Proteomics file: data files, protease, modifications, tolerance and labels Reads `comment[data file]` (looked up next to the SDRF), the cleavage agents, the modification parameters, the precursor mass tolerance and `comment[label]` (label free -> --lfq, TMT / iTRAQ -> --tmt with the smallest plex holding the labels, SILAC and dimethyl -> --label). A value on the command line or in --config wins. Rows must agree on these settings. The fragment tolerance is not applied (andes measures each run's), and the dissociation method is checked against the files. DOCS.md §1b, SDRF input. | — |
| `--spectrum` | path | *(required)* | — | Spectrum file: mzML, MGF, Thermo .raw or Bruker .d; repeat for several runs The reader follows the file extension. Several files are searched into one PIN. | `Java -s <FILE>` |
| `--database` | path | *(required)* | — | Protein database: FASTA, or UniProt XML (.xml); either may be gzipped Target sequences only: andes generates the decoys (--decoy-strategy), unless it is the target + decoy FASTA of `andes database`, whose decoys are searched as written. A UniProt XML database searches like the UniProt FASTA and also carries annotated modification sites (used by `restrict_to: annotated` modifications) and the entries of the Database variants options. | `Java -d <FILE>` |
| `--output-pin` | path | *(required unless --rescore)* | — | Percolator PIN output (required unless --rescore is given) | `Java -o <FILE> (when -outputFormat pin)` |
| `--output-tsv` | path | *(off)* | — | Tab-separated PSM report | `Java -outputFormat 1 with output path` |
| `--output-parquet` | path | *(off)* | — | QPX .idparquet bundle directory (quantms-compatible) Writes psms.parquet, proteins.parquet, protein_groups.parquet (empty) and search_params.parquet, and with --tmt, --lfq or --label quantms.feature.parquet. | — |

### Search

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--precursor-tol` | ppm or Da | `20ppm` | `> 0, VALUE+unit, e.g. 20ppm or 0.02da` | Precursor mass tolerance in ppm or Da, e.g. 20ppm or 0.02da Unset with --glyco, it is 10 ppm of the whole glycopeptide. | `Java -t 20ppm` |
| `--enzyme` | — | `trypsin` | `trypsin \| chymotrypsin \| lysc \| aspn \| gluc \| lysn \| argc \| alphalp \| nocleavage \| nonspecific` | Protease; a comma list (gluc,trypsin) cleaves at the sites of each one The order of a list does not matter. The primary protease, which selects the model and the cleavage feature, is trypsin whenever the list has it; otherwise the one whose rule sets the C-terminal residue of most peptides (a C-terminal protease with more cleavage residues). A non-specific protease in a list makes the whole digest non-specific. Also accepted: tryp, chymo, lys-c, asp-n, glu-c, lys-n, arg-c, alp, alpha-lp, none (nocleavage), all and elastase (nonspecific), in any case. | `Java -e` |
| `--fixed-mods` | — | *(Carbamidomethyl (C))* | `list of Name (sites)` | Fixed modifications, a list of Name (sites) [default: Carbamidomethyl (C)] Comma-separated, e.g. "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)". The name is a UNIMOD name or accession (Phospho, UNIMOD:21; GlyGly, Deamidation, TMT10plex and TMT16plex are also accepted), which gives the mass. The sites are residues (STY), N-term, C-term, Protein N-term, Protein C-term, or a terminus followed by residues (N-term Q). The list replaces the default; with the default, a run found to carry a TMT or iTRAQ tag also gets the tag on K and the peptide N-term. Neutral losses, loss class, cleavage blocking, diagnostic ions, annotated-only sites and custom masses are set per modification in the config file (search.fixed_mods). Format and examples: DOCS.md §2. | `Java -mod <FILE>` |
| `--variable-mods` | — | *(Oxidation (M), Acetyl (Protein N-term))* | `list of Name (sites)` | Variable modifications, a list of Name (sites) [default: Oxidation (M), Acetyl (Protein N-term)] Written as --fixed-mods, e.g. "Oxidation (M), Phospho (STY), Gln->pyro-Glu (N-term Q)"; "" searches none. The list replaces the default, and --max-mods bounds the variable modifications per peptide. The per-modification settings are config-file keys (search.variable_mods). For `andes inference` and `andes quant finalize`, give the search's lists or its --config: PSMs that place a `restrict_to: annotated` modification on a knockoff site count for no protein group, as in the search. | `Java -mod <FILE>` |
| `--decoy-prefix` (advanced) | — | `XXX_` | — | Accession prefix that marks a decoy, given to the generated decoys | — |
| `--decoy-suffix` (advanced) | — | *(off)* | — | Accession suffix that also marks a decoy (e.g. rev for <accession>_rev decoys) A protein is a decoy when its accession starts with the --decoy-prefix or ends with this suffix. For a database that holds its decoys, with --decoy-strategy none, so that andes adds none of its own. | — |
| `--decoy-strategy` | — | `shuffle` | `shuffle \| reverse \| sequon \| mutate \| none` | How decoys are generated Decoys are peptide-level: each segment between two cleavage sites is permuted with its cleavage residues, its cleavage-side terminal residue and an initiator Met in place, so every enzymatic peptide has a decoy of the same composition and C-terminal residue (a non-specific search permutes whole sequences). Every decoy peptide the search enumerates (missed-cleavage joins, semi-specific and non-specific sub-spans included) is checked against the target peptides with I and L folded; one that equals a target is redrawn, or changes a residue when it is fully specific and no order of its residues is free; those that still do never count as decoys. With none and a target-only database the search has no decoys and warns. | — |
| `--threads` | count | *(the number of logical CPUs)* | — | Worker threads [default: the number of logical CPUs] | `Java -thread N` |
| `--charge` (advanced) | charge | `2..5` | `MIN..MAX, 1..50, MIN <= MAX` | Precursor charges tried when the spectrum records none, as MIN..MAX (or MIN-MAX) | `no direct Java flag; set via param file in Java` |
| `--isotope-error` (advanced) | — | *(-1..2, 0..2 with --glyco or --xl)* | `MIN..MAX, MIN <= MAX` | Isotope-error offsets tried, as MIN..MAX (or MIN-MAX) [default: -1..2, 0..2 with --glyco or --xl] | `Java -ti -1,2` |
| `--open-search-delta` (advanced) | Da | `-100..300` | `MIN..MAX in Da, contains 0, width <= 2000` | Mass-offset window for --strategy open, as MIN..MAX in Da [default: -100..300] | — |
| `--open-search-top-k` (advanced) | count | `100` | — | Candidates scored per spectrum under --strategy open [default: 100] | — |
| `--open-search-fdr` (advanced) | — | `global` | `global \| offset` | FDR for --strategy open: one q for the run, or conditioned on the offset group (needs --rescore) | — |
| `--max-missed-cleavages` (advanced) | count | `2` | — | Missed cleavages per peptide (not applied to a non-specific digest) --glyco raises the value to 3 unless it is given on the command line or in --config. | `Java -maxMissedCleavages 2` |
| `--enzyme-specificity` (advanced) | — | `fully` | `non-specific \| semi \| fully` | Peptide ends that must be cleavage sites | `Java -ntt` |
| `--min-length` (advanced) | count | `6` | — | Shortest peptide, in residues | `Java -minLength 6` |
| `--max-length` (advanced) | count | `50` | — | Longest peptide, in residues | `Java -maxLength 40` |
| `--max-mods` (advanced) | count | `3` | — | Variable modifications per peptide | — |
| `--min-peaks` (advanced) | count | `10` | — | Fewest peaks of a scored MS2 spectrum; spectra with fewer are skipped | `Java -minNumPeaks 10` |
| `--top-n` (advanced) | count | *(2 with high-resolution MS2, 10 with low-resolution)* | — | PSMs kept per spectrum [default: 2 with high-resolution MS2, 10 with low-resolution] The MS2 resolution is the one detected in the first spectrum file. --dia, --chimeric, --strategy open and a chemistry stage keep 10. | `Java -n 10` |

### Database variants

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--uniprot-variants` (advanced) | — | *(off)* | — | UniProt XML: also search each natural sequence variant as its own entry Only the peptides carrying the variant are added, under an accession naming the change (sp\|P04637_VAR_005851_D7H\|P53_HUMAN), and decoys mirror them. Grows the search space. | — |
| `--uniprot-isoforms` (advanced) | — | *(off)* | — | UniProt XML: also search each described isoform as its own entry An isoform (sp\|P04637-2\|P53_HUMAN) is rebuilt from the canonical sequence and its splice variants; it carries its own annotated sites, the canonical ones on the residues it shares and, with --uniprot-variants, its own natural variants. Grows the search space. | — |
| `--uniprot-chains` (advanced) | — | *(off)* | — | UniProt XML: also search each mature chain or peptide whose ends differ from the precursor's A chain is what remains after a signal peptide, propeptide or transit peptide is removed. Only the peptides at the new termini are added; they are protein-terminal there, so protein-terminal modifications apply. Grows the search space. | — |
| `--uniprot-evidence` (advanced) | — | `experimental` | `experimental \| curated \| any` | UniProt XML: least evidence of a variant, annotated site or chain that is used | — |
| `--annotations` (advanced) | path | *(off)* | — | Annotation file (<name>.annotations.parquet) of variants, sites and chains; repeatable Claims about the database's reference proteins from any source, one row per claim: sequence edits become variant entries, chains become chain entries and sites are added to the reference, as from a UniProt XML database. Several files are merged by content. Columns: DOCS.md. | — |
| `--knockoffs` (advanced) | count | `4` | — | Knockoff entries per single-residue variant, which estimate the variant FDR (0: none) For --uniprot-variants and --annotations variants. A knockoff is the same substitution at another position holding the same residue, in a matched sequence context and at least 10 residues from every known variant: almost certainly absent from the sample, it fits a mass coincidence or an isotope error as well as the real variant. The knockoffs accepted per substitution class estimate how many accepted variant PSMs are false, and with --rescore variant PSMs get a q-value from that estimate too. A variant PSM is accepted only when its variant has a knockoff; knockoff PSMs are never reported. With 0, variant PSMs get the class FDR only. | — |

### FDR

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--psm-fdr` | fraction | *(0.01)* | `0..1` | PSM-level FDR: the q-value threshold of the reported PSMs [default: 0.01] It sets the filtered <stem>.q<fdr>.tsv output (target PSMs at q <= this), the PSMs that quantification measures, the match-between-runs donors and the confident anchors of the chemistry stage. andes computes q-values only with --rescore; without it, setting it warns and writes no filtered output. | — |
| `--protein-fdr` | fraction | *(off)* | `0..1` | Protein-group q-value threshold of the filtered output [default: none] With --rescore, protein groups and their q-values (<stem>.protein_groups.tsv, picked target-decoy competition per protein family) are written either way; with this threshold the filtered TSV keeps only PSMs whose peptide counts for a group at or below it, and the proteoform table only the families of such groups. With --mbr and --output-parquet, the QPX pg and feature views keep the groups at or below it, 0.01 when it is not given. | — |
| `--quant-fdr` | fraction | *(0.01)* | `0..1` | Quantification FDR: q-value threshold of values measured without an identification [default: 0.01] It covers the match-between-runs transfers of --lfq, --tmt, --label and --glyco --lfq, the --label channels matched without an identification and, with --lfq, the feature q-value of `accepted` in lfq.parquet. A quantification-quality q-value, not an identification FDR. When neither this nor the value's advanced flag is given, the --label channels and transfers, the lfq.parquet `accepted` flag and the --glyco --lfq --mbr transfers use 0.05: their q-values come from one target/decoy competition per run with few decoys. | — |
| `--rescore` | — | *(off)* | — | Rescore the PIN with Percolator and write q-values, PEPs and the PSMs at --psm-fdr Percolator's PEP and q-value are joined into the outputs (QPX posterior_error_probability and a q-value score) and the filtered <stem>.q<fdr>.tsv is written. Every Percolator pass (the main run, the per-run q-values, the PEP repair and the scores of every PIN row) runs in process with the native engine, which implements the Percolator algorithm (Käll et al., Nat. Methods 2007), tracks upstream Percolator master (commit a9783ee8) and writes Percolator's output files; no Percolator binary or Docker is needed. With --xl it rescores the cross-link matches instead of PSMs, on the same engine: one model for intra-protein links and one for inter-protein links without the features that compare with the runner-up pair, every model with the fragment-evidence columns of the PIN (inter-links with a near-identical copy in another protein of the database go to inter_ambiguous, which gets no q-value and is never accepted), each the mean of 10 Percolator runs with consecutive seeds from 42, all trained on all matches of the search; homotypic links keep the pair score, and so does every match when the search has fewer than 6 decoy matches. The q-values still come from each link class's TT, TD and DD counts (no Percolator q-value or PEP, so no --psm-fdr or --pep). Cross-link rescoring stays opt-in: its gain was measured only on high-resolution Orbitrap data without --predict ms2, and the matches the fragment evidence adds are false more often than the rest. | — |

### Modes

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--chimeric` | — | *(off)* | `precursor \| window` | Also search co-isolated peptides: a second PSM per scan from its MS1 isolation window Pass 1 is the normal search and keeps the same --top-n candidates per scan; pass 2 takes the best one as the primary peptide, detects co-isolated precursors in the scan's MS1 isolation window and searches the residual spectrum for a second peptide, written as an extra PSM. Needs MS1 scans (mzML, .raw); no effect on MGF input. That is `--chimeric` alone or `--chimeric=precursor`. `--chimeric=window` instead searches, beside the recorded precursor, every peptide whose monoisotopic or M+1 m/z lies in the isolation window at any charge of --charge and whose monoisotopic m/z has an MS1 peak (--dia-ms1-tol-ppm); it is an error without MS1 scans, and not with --glyco. | — |
| `--dia` | — | *(off)* | — | Data-independent acquisition: search every MS2 scan across its isolation window Each scan is searched against every peptide whose precursor m/z lies in its isolation window and has an MS1 peak (spectrum-centric DIA, as MSFragger-DIA); the PIN gets fragment and MS1 co-elution columns from the neighbouring cycles of the same window. With --rescore, Percolator runs with --trainFDR 0.05 and again after a per-run RT refinement. On Orbitrap Astral the fragment tolerance is 7 ppm unless --fragment-tol-* is set. Needs mzML or .raw with isolation windows and MS1 scans; replaces --chimeric and --precursor-cal; not with --strategy open, a chemistry stage, --glyco or --xl. | — |
| `--dia-mobility-slices` (advanced) | count | `1` | — | diaPASEF (.d) only: split each isolation window's mobility range into N slices Each slice spans two N+1ths of the window's TIMS scan range, and neighbouring slices overlap by half. Each slice is searched as its own spectrum and traced on its own across cycles. A slice spectrum mixes fewer co-isolated peptides than the whole window. 1 keeps one spectrum per window. Ignored for mzML, .raw and ddaPASEF. | — |
| `--dia-ms1-tol-ppm` (advanced) | ppm | `5` | — | --dia MS1 gate: ppm tolerance for a candidate's monoisotopic peak in the survey scans A DIA candidate is scored only when its monoisotopic m/z has an MS1 peak within this tolerance in the survey scan nearest the MS2 scan or one either side. timsTOF MS1 is less accurate than Orbitrap MS1, so diaPASEF runs need a wider gate (8 on the ProteoBench low-input runs, after andes recentres their MS1 m/z). --chimeric=window gates its co-isolated candidates in the same way. | — |
| `--strategy` | — | `standard` | — | Search strategy: standard, advanced, open, or a strategy YAML file [default: standard] Presets are stage lists. `standard` runs the configured search (`main`). `advanced` (`tune`, `main`, two `widen`) tunes the precursor tolerance, top-N and charge on a sample of the first file, keeps the semi-specific stage when it adds PSMs on it and the wider-tolerance stage, searches each stage and combines the stages per scan into <pin>.strategy.tsv (needs --output-pin). `open` (`open`) runs the open (mass-offset) search: any peptide within --open-search-delta of the precursor. A file lists any combination of the stages `tune`, `main` or `open`, `widen`, `chemistry` (the second pass for further modifications over the confident proteins) and `novo` (the de novo decoder sequences the spectra the other stages leave unexplained and its candidates are searched as a database of their own, which needs --predictor-models); a combination that is not validated runs with a warning. | — |
| `--localize` (advanced) | — | *(off)* | `ipf` | Site localization of variable modifications (`ipf`); needs --rescore `ipf`: inference of peptidoforms (the OpenSWATH/PyProphet hierarchical Bayesian model) over every placement of each identified PSM's variable mods, after rescoring. Writes <base>.ipf.tsv, and the site probabilities into the QPX psms.parquet with --output-parquet. Experimental. | — |
| `--glyco` | — | *(off)* | — | Intact glycopeptide search into a .glyco.pin (needs a glycan database, e.g. --glyco-species) Glycans come from the glycan database (--glyco-species, --glyco-glycan-gdb or --glyco-glycan-wurcs); the backbone is solved as precursor minus glycan and filtered by the N-X-S/T sequon (any S/T with --glyco-core o). With --rescore Percolator rescores the .glyco.pin and the PSMs at --psm-fdr are written to <base>.glyco.q<fdr>.tsv. With --lfq (needs --rescore) the glycopeptides at --psm-fdr are quantified from MS1 as intact glycopeptides (peptide, glycan composition and charge) into <base>.glyco.lfq.tsv (per feature), .glyco.quant.tsv (per glycopeptide), .glyco.site.tsv (glycoform shares per site), .glyco.protein.tsv and the cross-run .glyco.matrix.tsv and .glyco.protein_matrix.tsv; --lfq-tol, --lfq-rt-window, --lfq-min-cosine and --quant-transfer-fdr apply, and --mbr is the glycopeptide match between runs. The isobaric options do not apply. | — |
| `--xl` (advanced) | — | *(off)* | — | Crosslink search into <base>.xl.tsv, linker as Name (sites), e.g. "DSSO"; several as "DSSO; DSBU" (experimental) The linker is written like a modification: a reagent name (DSSO, DSBU or BuUrBu, DSBSO, CDI; non-cleavable DSS or BS3, BS2G or DSG, EGS, DST, DSP or DTSSP, PhoX or DSPP, DMP, DTBP, DFDNB, BMOE, SMCC, SDA, EDC or DMTMM, DSA; the isotope-labelled DSS-d4, DSS-d12, BS2G-d4, BS2G-d6 (also as BS3-d4 and so on) and DSA-13C6), its XLMOD accession (XLMOD:02126), or the UNIMOD name or accession of its intact cross-link (Xlink:DSS[138], UNIMOD:1898), then optionally its sites in parentheses: "DSSO (K, S, T, Y, Protein N-term)". Without sites the reagent's usual ones apply (Lys and the protein N-terminus for NHS esters); N-term adds every peptide N-terminus (synthetic peptide libraries), and a heterobifunctional reagent separates its two ends with /. The reagents and their masses (UNIMOD records, or cited compositions for reagents UNIMOD lacks) are the entries of resources/crosslinkers.yaml; a reagent the table lacks is an entry of the same schema in the config file (search.xl). An --sdrf comment[cross-linker] column sets the linker when neither the command line nor the config does. Monolinks are variable modifications, by UNIMOD record or as reagent:quencher (--variable-mods "Xlink:DSSO[176] (K), DSBSO:water (K)"). For an MS-cleavable linker each MS2 is searched for the reporter doublets; the doublet peptide masses and the precursor give the candidate peptide pairs. For a non-cleavable linker the fragment-ion index retrieves one peptide by its fragments that do not carry the link, and its partner is looked up by the remaining precursor mass. Each peptide is scored with the standard scorer carrying the cleaved stub or its partner on the link residue. Writes the best crosslink-spectrum match per spectrum into a pair-aware PIN (<base>.xl.pin; the matches are scored by the pair score, or with --rescore by Percolator, as the score_source column says) and the q-values, from the target-target, target-decoy and decoy-decoy counts split by intra-protein, homotypic (one peptide sequence on both sides, or two peptides linked at the same or the next residue of one protein) and inter-protein links (with --rescore, inter-links with a peptide that has a near-identical copy in another protein go to inter_ambiguous, which gets no q-value) and pooled over the runs, of the matches (<base>.xl.tsv), residue pairs (<base>.xl.residue_pairs.tsv) and protein pairs (<base>.xl.ppi.tsv; inter-links only), with the doublet summary of every spectrum (<base>.xl.doublets.tsv). A residue pair takes the link class of its match with the lowest q-value, a protein pair that of its residue pair with the lowest. | — |
| `--xl-linear-only` (advanced) | — | *(off)* | — | With --xl: search only linear and monolinked peptides and write their protein groups The search runs with the variable modifications --xl implies (the default ones plus the linker's water-quenched monolink) and no cross-link search; with --rescore it writes <stem>.protein_groups.tsv. | — |
| `--xl-fdr` (advanced) | fraction | `0.01` | `0..1` | With --xl --lfq: q-value threshold of the quantified cross-links A cross-linked peptide pair is quantified when a target cross-link spectrum match of it has a q-value at or below this, and the residue pair of that match too. The q-values are those of this search (<base>.xl.tsv and <base>.xl.residue_pairs.tsv), or those of --xl-cohort-fdr. With few cross-links, as from one purified protein or complex, the pair score alone accepts little at 1 %: add --rescore, or run `andes cohort xl-fdr` on the search's table first and pass its output as --xl-cohort-fdr. | — |
| `--xl-cohort-fdr` (advanced) | path | *(off)* | — | With --xl --lfq: take the q-values of the quantified cross-links from `andes cohort xl-fdr --output <BASE>` Reads <BASE>.xl.tsv, <BASE>.xl.residue_pairs.tsv and <BASE>.xl.ppi.tsv, which hold the q-values of the matches, residue pairs and protein pairs pooled over all runs. --xl-fdr applies to the q-values of the matches and residue pairs instead of to this search's own; those of the protein pairs are written to the feature table. Intra-links, and inter-links when `andes cohort xl-fdr` was given --database, are rescored when the pooled runs hold enough decoy matches. Homotypic links keep the pair score; so does every class when a run's PIN is missing or the pool has too few decoys, and a class that Percolator cannot rescore (the log of that stage says which). The runs of that stage must be the --spectrum inputs of this search, searched with the same database and settings. | — |
| `--glyco-species` | — | *(off)* | `human \| mouse \| mouse-large \| high-mannose` | Bundled N-glycan database of --glyco The databases and their attribution: crates/glyco/glycan-db/. | — |
| `--chimeric-max-coisolated` (advanced) | count | `4` | — | Most co-isolated peptides searched per scan with --chimeric | — |
| `--chimeric-max-kl` (advanced) | number | `0.3` | `>= 0` | Largest averagine-envelope KL divergence of an accepted co-isolated precursor (--chimeric) Lower is stricter: fewer spurious second peptides. | — |

### Quantification

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--tmt` | — | *(off)* | `tmt6 \| tmt10 \| tmt11 \| tmt16 \| tmt18 \| tmt32 \| tmt35 \| itraq4 \| itraq8` | Isobaric reporter-ion quantification with this labelling kit Writes <stem>.tmt.parquet and, with --output-parquet, the QPX quantms.feature.parquet. With --rescore only the PSMs at q <= --psm-fdr are quantified. Also accepted: the plex spellings (tmt10plex) and tmtpro, tmtpro16, tmtpro18, tmtpro32, tmtpro35, in any case. | — |
| `--lfq` | — | *(off)* | — | Label-free MS1 quantification of the identified precursors Isotope chromatograms are extracted around each identified peptidoform's retention time and integrated. Writes <stem>.lfq.parquet and, with --output-parquet, the QPX quantms.feature.parquet. mzML, Thermo .raw and Bruker .d input (a .d's MS1 frames are summed over ion mobility). With --glyco it quantifies intact glycopeptides instead (see --glyco). With --xl it quantifies the cross-linked peptide pairs instead: the elution peaks of the peptide pairs of the cross-link spectrum matches at --xl-fdr, on their whole isotope envelope, into <base>.xl.features.parquet and <base>.xl.residue_pairs.quant.parquet, with the residue-pair quantities also as a matrix in <base>.xl.residue_pairs.quant.tsv (DOCS.md, cross-link quantification). When the linkers of --xl are the forms of one isotope-labelled reagent (BS3; BS3-d4), they are the channels of a labelled reagent family: the identified channels of a cross-link are fitted jointly on its MS1 isotope envelope, with log2 ratios against the lightest form; every declared linker must then be a form of that one reagent. | — |
| `--label` | — | *(off)* | `preset or one bracket per channel` | MS1 labelled-pair quantification (SILAC, dimethyl): a preset or one bracket per channel Presets: silac2, silac3, dimethyl2, dimethyl3. Channels are brackets in increasing mass order, as OpenMS FeatureFinderMultiplex writes them ([][Lys8,Arg10], [Dimethyl0][Dimethyl4][Dimethyl8]); a label is one of Lys4 Lys6 Lys8 Arg6 Arg10 Leu3 Dimethyl0 Dimethyl4 Dimethyl6 Dimethyl8, or <site>+<mass>[:[chem]<n>C<n>N<n>D] with the label's 13C, 15N and 2H atoms (chem: a chemical label that adds atoms; without atoms: a chemical shift of natural atoms). The labels are searched as variable modifications that every labelable site of a peptide carries alike, and each identified peptide is measured in every channel by one joint fit of their MS1 isotope traces; channels without an identification are matched at their exact position (match between channels), and with --mbr peptides are transferred between runs. Writes <stem>.label.parquet. mzML or .raw with high-resolution MS1; not with --lfq or --tmt. | — |
| `--mbr` | — | *(off)* | — | Match between runs across two or more inputs (needs --rescore, and --lfq, --tmt or --label) Label-free: after the per-run quantification, builds the precursor library, aligns retention times across runs, measures every library precursor in every run and writes <base>.mbr.parquet and <base>.mbr_validation.parquet (with --output-parquet, quantms.feature.parquet holds these rows instead of the per-run features, without the transfers above the threshold). Uses --quant-dir for the per-run tables, or a temporary directory. With --rescore (Percolator) it gives the same result as `andes quant library`, `extract` and `finalize` on the same files and Percolator results. With --tmt: the reporter ions of unidentified MS2 scans at an identified peptide's m/z and aligned retention time are transferred into the runs that lack it, each with an evidence type and a quantification-quality q-value (`quant_q`) in tmt.parquet and the QPX feature view; high-resolution MS2 reporters only (not SPS-MS3 or ion-trap MS2); identified rows are unchanged. With --glyco --lfq: every accepted glycopeptide is measured in each run that did not identify it, around its predicted apex on a retention-time map fitted to the first input on the glycopeptides both runs identified, and the transfers are scored in their own target/decoy competition. Transferred rows say so in the Evidence column of .glyco.lfq.tsv. Details: DOCS.md §9. With --xl --lfq (no --rescore needed): every charge of an elution group of a cross-linked peptide pair is measured in each run where it has no feature, around the retention time that a joint alignment of the runs predicts. The alignment is fitted on the MS1 features of the linear peptides without a variable modification that were identified in the same spectra, and of the cross-links. Each transfer competes with the stronger of two decoy features (the envelope at a shifted mass, and its own isotope traces read with the envelope's shares reordered); its q-value is `quant_q` in <base>.xl.features.parquet and --quant-transfer-fdr the threshold of an accepted quantity. The competition is held within each sample: without --sdrf each run competes alone, and at 0.05 a run needs about 20 transfers, plus 20 per decoy win among them, above some score; replicate injections of one sample should share an SDRF source name. Transfers between fractions or samples are mostly ions that are absent and are expected to fail; the log names up to 5 runs or samples where no transfer reaches the threshold and counts the rest, and --verbose gives a line for each competition. Not with a labelled reagent family (see --lfq). | — |
| `--quant-dir` | path | *(off)* | — | Directory of the per-run tables of multi-run quantification For each input: <stem>.ms1.parquet (its MS1 scans, every FAIMS voltage), <stem>.ms2.parquet (its MS2 scans, reduced) and <stem>.quant.parquet (every rank-1 PSM, targets and decoys, unfiltered; with --chimeric also the best PSM of each co-isolated precursor). Input as for --lfq (mzML, .raw or .d); not with MGF or --glyco. With --dia and no other quantification flag, only the study tables under dia_pass2/ (pass-1 PIN, pass-2 table, nominees) that andes quant extract and finalize read. | — |

### Rescoring

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--pep` (advanced) | fraction | *(off)* | `0..1` | PEP threshold applied with --psm-fdr: a PSM must pass both [default: none] | — |
| `--keep-pin` (advanced) | — | `true` | `true \| false` | Keep the PIN after rescoring Without --output-pin, true writes the PIN (and Percolator's result files) as <base>.pin, <base> being --output-tsv, else --output-parquet, else ./andes; false uses a temporary PIN deleted at exit. An explicit --output-pin is always kept. | — |

### Prediction

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--predict` (advanced) | — | `rt` | `rt \| ms2 \| im \| novo \| none` | Predicted properties whose features are added to the PIN, comma-separated rt is the retention time, ms2 the fragment intensities, im the ion mobility (1/K0); --predictor chooses the model of each. Predicted retention times are calibrated to the observed ones per input file. im scores DIA runs (--dia) only: it adds the deviation of each pass-2 precursor's measured 1/K0 from its calibrated prediction (diaPASEF). With --xl and an MS-cleavable linker, ms2 with the andes model adds to <base>.xl.pin the andes-ms2 similarity of each peptide's fragments that do not carry the link; the other features do not apply. novo reads the de novo decoder in the novo/ directory of --predictor-models and adds the log-probability the decoder gives each peptidoform against its own spectrum, as a total and as a mean per token; a peptidoform of more than 40 tokens, or carrying a modification the decoder does not know, gets no value and novoScored 0. DDA only. | — |
| `--predictor` (advanced) | — | *(andes for every property)* | `rt=andes \| rt=peptdeep \| rt=deeplc \| ms2=andes \| ms2=peptdeep \| im=andes \| im=peptdeep` | Model of each predicted property, PROP=MODEL [default: andes for every property] Comma-separated, one entry per property, each property also in --predict. peptdeep and deeplc load exported ONNX models from --predictor-models and fail at start-up when a model file is missing. | — |
| `--predictor-models` (advanced) | path | *(off)* | — | Directory of the exported AlphaPeptDeep and DeepLC models peptdeep_mods.json, peptdeep_{ms2,rt,ccs}_dynamic.{json,onnx} and deeplc_rt.{json,onnx}, as the onnx-infer export scripts write them. | — |
| `--predictor-backend` (advanced) | — | `tract` | `tract \| ort` | ONNX engine of the AlphaPeptDeep and DeepLC models | — |
| `--predictor-nce` (advanced) | number | *(28 on Q Exactive, else 30)* | — | Collision energy given to the MS2 model [default: 28 on Q Exactive, else 30] | — |
| `--predictor-instrument` (advanced) | — | *(from the instrument)* | — | Instrument given to the MS2 model, e.g. QE, Lumos, timsTOF [default: from the instrument] One of the model's instrument names. Unset: QE for a Q Exactive, timsTOF for a timsTOF, SciexTOF for another TOF, otherwise Lumos. | — |
| `--predictor-batch` (advanced) | count | `256` | — | Peptides per predictor batch | — |

### Isobaric (TMT, iTRAQ)

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--tmt-level` (advanced) | count | *(3 for SPS-MS3 data, else 2)* | `2 or 3` | MS level of the reporter ions: 2 (the identified MS2) or 3 (its SPS-MS3 scan) [default: 3 for SPS-MS3 data, else 2] 3 is the default when the MS2 is low-resolution, cannot separate the plex's channels and the MS3 scans carry reporters. MS3 needs mzML or .raw (a .d has no MS3 scans). | — |
| `--tmt-tol` (advanced) | ppm or Da | *(20ppm (10ppm for tmt32/tmt35), 0.3da on ion-trap MS2)* | `> 0, VALUE+unit, e.g. 20ppm or 0.003da` | Reporter-ion m/z tolerance, e.g. 20ppm or 0.003da [default: 20ppm (10ppm for tmt32/tmt35), 0.3da on ion-trap MS2] 20 ppm (10 ppm for tmt32 and tmt35) applies to high-resolution MS2 and to --tmt-level 3, whose reporters are read in the Orbitrap. A window reaching half the spacing of the kit's closest channels is refused. | — |
| `--tmt-correction` (advanced) | path | *(off)* | — | Isotope impurity matrix of the kit lot, in quantms text form [default: no correction] One line per channel with the -2/-1/+1/+2 percentages (eight columns for TMTpro 16/18). Corrected intensities are solved by non-negative least squares; the raw values are kept alongside. Not for tmt32 and tmt35. | — |
| `--tmt-unmix` (advanced) | — | `auto` | `auto \| off \| on` | Remove the co-isolation interference of high-resolution MS2 reporters Writes the reporter intensities with the interference removed as an extra unmix_ channel block of tmt.parquet and the estimate in its interference column (the other columns are unchanged; with --tmt-level 3 that column is measured in the fragment windows instead). A per-run regression explains each scan's summed reporter signal by the precursor's, the co-isolated ions' and the sub-threshold ion current in the isolation window of the bordering MS1 scans; the interference is removed with the run's mean reporter profile. The auto strength is the one under which a protein's interference-heavy PSMs best agree with its clean PSMs (in the tmt.parquet metadata). auto and on apply to --tmt-level 2 only; on needs --tmt. | — |
| `--mbr-wrong-log2` (advanced) | number | `0.5` | `> 0` | With --tmt --mbr: RMS log2 deviation from its reference scan above which a transferred profile counts as wrong The definition of an error used to learn the transfer risk, not an acceptance threshold. | — |

### Label-free

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--lfq-tol` (advanced) | ppm or Da | *(10ppm)* | `> 0, VALUE+unit, e.g. 20ppm or 0.02da` | MS1 m/z tolerance of the isotope chromatograms, e.g. 10ppm [default: 10ppm] | — |
| `--lfq-rt-window` (advanced) | s | *(60; 120 with --glyco)* | `> 0` | Retention-time half-window around the identifying PSM, in seconds [default: 60; 120 with --glyco] | — |
| `--lfq-gaussian-width` (advanced) | s | *(Savitzky-Golay smoothing)* | `> 0` | Experimental: Gaussian peak width for peak detection, in seconds (eight sigma) [default: Savitzky-Golay smoothing] Areas still use the raw signal. Without it, peaks are detected on five-scan Savitzky-Golay smoothed traces. Check the feature q-value coverage on the acquisition before relying on it. | — |
| `--lfq-min-cosine` (advanced) | fraction | `0.7` | `0..1` | Least isotope-envelope cosine of a feature marked accepted in lfq.parquet lfq.parquet keeps every feature with its cosine. | — |

### Labelled pairs

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--label-reference` (advanced) | count | `1` | `>= 1` | Reference channel of the --label ratios, 1-based | — |
| `--label-arg-pro` (advanced) | — | *(off)* | — | SILAC: fit the heavy proline made from heavy arginine and add it back to its channel Arg6 gives 13C5 Pro and Arg10 13C5 15N1 Pro, fitted as a satellite of each proline-containing peptide's arginine-labelled channels. label.parquet reports the converted fraction. | — |
| `--label-2h-enrichment-silac` (advanced) | fraction | `0.96` | `0..1` | 2H enrichment of metabolic deuterium labels (Lys4, Leu3) | — |
| `--label-2h-enrichment-chemical` (advanced) | fraction | `0.99` | `0..1` | 2H enrichment of chemical deuterium labels (dimethyl, deuterated cross-linker reagents) | — |
| `--label-heavy-enrichment` (advanced) | fraction | `0.99` | `0..1` | 13C and 15N enrichment of heavy labels and of 13C/15N cross-linker reagents, per atom | — |

### Glycopeptides

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--glyco-glycan-gdb` (advanced) | path | *(off)* | — | External .gdb glycan database of --glyco (instead of --glyco-species) Each canonical string keeps its tree structure (core- or antenna-fucose), and the file's NeuGc content is used as it is. Not with --glyco-glycan-wurcs or --glyco-species. | — |
| `--glyco-glycan-wurcs` (advanced) | path | *(off)* | — | WURCS 2.0 glycan database CSV of --glyco (instead of --glyco-species) Columns GlycanID, Mass, GlycanComposition and StructureInformation. Each StructureInformation is reduced to the five-symbol tree of a .gdb line (anomericity and ring dropped); mass and composition are computed from the tree. A residue with another mass (pentose, KDN, sulfated, phosphorylated or O-acetylated) stops the run. Not with --glyco-glycan-gdb or --glyco-species. | — |
| `--glyco-core` (advanced) | — | `n` | `n \| o` | Glycan core of --glyco An o run attaches glycans at any Ser or Thr (no sequon) and needs an O-glycan .gdb. | — |
| `--precursor-mono` (advanced) | — | `auto` | `off \| auto` | Correct each precursor to the monoisotopic peak of its MS1 envelope (--glyco) auto fits the MS1 envelope at the reported charge against a glycopeptide isotope model under the hypotheses "the recorded precursor is the M+k peak", k = 0..6, and moves the precursor down when a k > 0 clearly wins. A fitted spectrum is searched with isotope errors 0..1 instead of the glyco default 0..2; spectra without a linked MS1 or charge keep the default, and an explicit --isotope-error is used as given. Needs MS1 (mzML, .raw or .d); without it the search is as with off. | — |
| `--glyco-tol-ppm` (advanced) | ppm | `20` | `> 0` | Fragment tolerance in ppm of the glyco matching: oxonium ions, glycan Y ions, c/z Unset on low-resolution (ion-trap) MS2, it is 500 ppm (about 0.5 Da at m/z 1000). It is separate from --fragment-tol-ppm. The precursor (peptide plus glycan) is matched with --precursor-tol. | — |
| `--glyco-min-core-y` (advanced) | count | `0` | — | Fewest trimannosyl-core Y ions of a reported --glyco PSM (0: off) Reads spectral evidence only, so targets and decoys are held to it alike. 2 suits collision-dominated (HCD) data; electron-transfer data lose identifications with it (DOCS.md §9). With --glyco-core o the core ladder is Y0 and Y1 only, so a value above 2 rejects every O-glycopeptide. | — |
| `--glyco-hcd-pair` (advanced) | — | `true` | `true \| false` | On ETD scans, take the candidate backbones from the paired HCD scan of the same precursor c/z ions are still scored on the ETD scan. Scans without an HCD partner, and multi-file runs, are searched unpaired. | — |
| `--glyco-max-peaks` (advanced) | count | `0` | — | Most intense peaks considered when generating --glyco candidates (0: all) Scoring always reads the whole spectrum. 300 to 500 keeps profile or very dense scans from taking seconds each. Changing it changes results. | — |
| `--glyco-cz-max-charge` (advanced) | charge | *(from whether the spectrum is deconvoluted)* | — | Largest c/z fragment charge of --glyco ETD scoring [default: from whether the spectrum is deconvoluted] Set it only for data known to carry unresolved high-charge c/z ions. | — |
| `--glyco-y-max-charge` (advanced) | charge | `3` | — | Largest glycan Y fragment charge of --glyco | — |
| `--glyco-retrieval-tol-ppm` (advanced) | ppm | *(--glyco-tol-ppm on high-res MS2, 0.5 Da on low-res)* | `> 0` | Candidate retrieval tolerance in ppm of --glyco [default: --glyco-tol-ppm on high-res MS2, 0.5 Da on low-res] Retrieval only; the scoring tolerance is unchanged. | — |
| `--glyco-peptide-first` (advanced) | — | *(off)* | — | Peptide-first b/y fragment-index retrieval instead of the glycan-mass branch (slower) | — |
| `--glyco-index-sequon-only` (advanced) | — | *(off)* | — | Index only N-X-S/T peptides for --glyco, a much smaller index Glyco scoring reads only sequon-bearing candidates, so the results are those of the full index except for per-spectrum candidate-distribution features (RawScore, CandidateRankEntropy) on a few PSMs. | — |

### Calibration and runtime

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--precursor-cal` (advanced) | — | `off` | `off \| auto \| on` | Precursor mass calibration pre-pass auto and on learn a systematic ppm shift from confident PSMs in a pre-pass and tighten the precursor tolerance of the main search. Not available for Thermo .raw input (warns). | `Java -precursorCal auto\|on\|off` |
| `--score` (advanced) | — | `auto` | `auto \| rank \| strong` | What ranks the candidates and fills the PIN RawScore | — |
| `--fragmentation` (advanced) | — | `auto` | `auto \| CID \| ETD \| HCD \| UVPD` | Fragmentation of MGF spectra (mzML, .raw and .d record it) | `Java -m` |
| `--protocol` (advanced) | — | `auto` | `auto \| phospho \| iTRAQ \| iTRAQ-phospho \| TMT \| standard` | Labelling or enrichment protocol, which selects the protocol model auto keeps the selected model; when it finds TMT or iTRAQ reporter ions it turns on the isobaric peak filter and, without --fixed-mods, adds the tag as a fixed modification. | `Java -protocol` |
| `--fragment-tol-ppm` (advanced) | ppm | *(measured per run)* | `> 0` | Fragment tolerance in ppm of the PIN features, replacing the per-run measurement On MGF it also selects the high-resolution model class. Not with --fragment-tol-da. | — |
| `--fragment-tol-da` (advanced) | Da | *(measured per run)* | `> 0` | Fragment tolerance in Da of the PIN features, replacing the per-run measurement On MGF it also selects the low-resolution model class. Not with --fragment-tol-ppm. | — |
| `--peak-filter` (advanced) | — | *(100:20 for isobaric data, else off)* | `WINDOW_DA:PEAKS` | Peak filter WINDOW_DA:PEAKS, e.g. 100:20 [default: 100:20 for isobaric data, else off] Keeps the PEAKS most intense peaks in every WINDOW_DA window; a window of 0 turns the filter off. | — |
| `--ethcd-activation` (advanced) | — | `ethcd` | `ethcd \| etd` | How EThcD and ETciD spectra are labelled | — |
| `--ms-level` (advanced) | count | `2` | — | MS level searched in mzML (MGF, .raw, .d and --chimeric search MS2) | — |
| `--fragment-index` (advanced) | — | `auto` | `auto \| on \| off` | Candidate retrieval At a low-resolution fragment tolerance only the 150 most intense peaks vote in the fragment-ion index. The search log reports the retrieval used. | — |
| `--index-cache-dir` (advanced) | path | *(the directory of the outputs)* | — | Directory of the candidate-index cache [default: the directory of the outputs] The cache (andes-candidx-<key>.bin) is created if missing. A shared directory builds the index once for several tasks, a node-local one gives a cache per node. A directory that cannot be written is an error. | — |
| `--temp-dir` (advanced) | path | *(the directory of the outputs)* | — | Directory of the run's temporary files [default: the directory of the outputs] Created if missing and emptied at exit. It holds the MS1 scans kept between searching and quantification, the directory of --mbr without --quant-dir, and the PIN of --rescore with --keep-pin false. A directory that cannot be written is an error. | — |
| `--model-store` (advanced) | path | *(the bundled store)* | — | Parquet model store (a file or a partitioned directory) instead of the bundled one | — |
| `--model` (advanced) | — | *(selected from the data)* | — | Model id to load from the model store, skipping the automatic selection | — |
| `--gbdt-max-trees` (advanced) | count | *(100; all with --glyco)* | — | Trees evaluated per GBDT ensemble, 0 for all [default: 100; all with --glyco] Applies to the fragment-intensity and rich-ion ensembles. Fewer trees change the predicted intensities, so the PIN feature values and, with --score strong, which candidate ranks first. | — |

### Advanced FDR

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--proteoform-fdr` (advanced) | fraction | *(the larger of --psm-fdr and 0.05)* | `0..1` | q-value threshold of proteoform claims [default: the larger of --psm-fdr and 0.05] With rescoring, the filtered TSV, the proteoform table and quantification accept proteoform claims at this level instead of --psm-fdr. A proteoform claim is a PSM whose every protein is a UniProt variant entry; its q-value includes the class FDR and, with knockoffs, the knockoff estimate. Isoform and chain PSMs keep --psm-fdr. | — |
| `--add-entrapment` (advanced) | — | *(off)* | — | Add experimental shuffled entrapment proteins for diagnostic FDP estimates [default: off] Each reference target protein gets an ENTRAP_<accession> protein whose every peptide is a shuffle of the target peptide at the same place (cleavage residues and C-terminus fixed, I and L folded collisions redrawn). The entrapment proteins are searched as targets and get decoys of their own. With --rescore, the run summary and <stem>.entrapment.parquet report diagnostic lower-bound, combined and paired FDP estimates of PSMs, precursors, peptides and protein groups at --psm-fdr. Peptide and precursor counts inherit best-PSM q-values, not independent level FDR. The digest-independent target-substring rescue is applied with I and L folded. The searched digest ratio is a background proxy for combined FDP. Paired FDP is unavailable (NaN) without an unambiguous one-to-one peptide pairing, including PSM, precursor and protein-group levels. Use a target-only database and generated decoys: prebuilt databases, existing decoys and --decoy-strategy none are rejected. These estimates have not been validated as a calibration of FDR control. The target database can be twice as large and identifications can change: use this for diagnostics, not as evidence that the reported q-values are calibrated. | — |
| `--entrapment-seed` (advanced) | count | `1` | — | Unitless seed of the experimental --add-entrapment shuffle; use several seeds for a range | — |
| `--mbr-donor-fdr` (advanced) | fraction | *(inherits --psm-fdr)* | `0..1` | Precursor q-value threshold of a match-between-runs library donor [default: inherits --psm-fdr] The best-PSM target/decoy q-value of the precursor. | — |
| `--quant-transfer-fdr` (advanced) | fraction | *(inherits --quant-fdr)* | `0..1` | q-value threshold of a reported transfer [default: inherits --quant-fdr] Transfers at or below it are reported as transfer_ms1 in <base>.mbr.parquet; with --tmt, transferred reporter rows at or below it are accepted; with --label --mbr it is the label transfer threshold (the identity-decoy false-donor rate added); with --glyco --lfq --mbr the glycopeptide transfer threshold; with --xl --lfq --mbr the cross-link transfer threshold, held within each transfer competition (each run, or the runs of one --sdrf source name). When --quant-fdr is not given either, --label, --glyco and --xl use 0.05. | — |
| `--quant-channel-fdr` (advanced) | fraction | *(inherits --quant-fdr)* | `0..1` | --label: q-value threshold of a channel matched without an identification [default: inherits --quant-fdr] From the target/decoy competition, within its run, of the channel's fit against the same fit at non-label mass shifts. When --quant-fdr is not given either, 0.05. | — |

### Options

| Flag | Unit | Default | Range | Description | Legacy form |
|---|---|---|---|---|---|
| `--quiet` (command line only) | — | *(off)* | — | Print only warnings and errors to stderr | — |
| `--verbose` (command line only) | — | *(off)* | — | Also print debug lines to stderr | — |
<!-- generated:search-flags:end -->

### Notes on the flags

**Model selection** tries an exact (activation, instrument class, enzyme, protocol) match, then
drops the protocol, then takes the closest instrument class. The instrument class comes from
the file; use `--model-store` plus `--model` for an unbundled model.

#### Parameter search (`tune` stage, `--strategy advanced`)

This is the parameter-optimization step of MSFragger's open-search pipeline (Yu et al., *Nat.
Commun.* 2020), scoped to the parameters andes does not derive from the data. The **fragment**
tolerance is not searched: the per-run fragment-error calibration estimates it from the
confident matches, and a grid ranked by PSM count would only widen it. The precursor ppm
calibration above is a separate, optional step.

Two details decide whether the grid is useful: the sample must span the file (the first 1,000
spectra preferred 5 ppm where the rest of the file wants 50), and the ranking must use the
rescorer's features, not raw rank-score q-values. Measured on the PXD001468 reference
search, with the built-in rescorer the parameter search used before 2026-11-16: a strided 5,000-spectrum sample chose 50 ppm (targets rising monotonically with the
tolerance: 2,594 / 2,676 / 2,763 / 2,903), and the full Percolator run then had **24,261 PSMs
at 1% against 23,053 at the 20 ppm default (+5.2%)**. 50 ppm is the edge of the grid, so the
optimum may lie beyond it. The staged grid costs ~14 sample searches (2.5 minutes on that file,
including the full search); with an `open` search stage (`tune`, `open`) the top-N/charge stage
still runs (about ten sample searches), and the sample's open shortlists are built once per
charge range and reused across the searches.

**Choice within the sampling noise.** A target count on the sample has a binomial standard
deviation sqrt(n (1 − n / N)) for n targets of N sampled spectra; two settings are within the
noise of each other when their counts differ by at most the standard deviation of the
difference, sqrt(sd₁² + sd₂²). The tolerance step takes the widest tolerance within the noise of
the best; the top-N and charge step keeps the configured values when they are within the noise
of the best, and the best otherwise. With `--add-entrapment` the sample searches the database
and decoys without the entrapment proteins, so the choice does not depend on the entrapment
seed.
With widen stages (`advanced`) the main stage keeps the configured tolerance and the
chosen tolerance goes to the tolerance stage, which the combiner then weighs per scan against the
narrow stages.

After the grid, the `widen` stages of `--strategy advanced` compare search **arms** on the same sample and prints one line per
arm: A1 is the chosen configuration, A2 adds semi-specific digestion with a minimum length of 6
(its own cached candidate index), A3 widens the precursor tolerance of the last kept arm to what
its accepted PSMs ask for: the 99th percentile of their |precursor error| (at least 100 PSMs),
rounded up to 5, 10, 20 or 50 ppm and never narrower than the base, or the tolerance the grid
chose, whichever is wider. A3 builds on A2 when A2 is kept and on A1 otherwise, and is not
searched only when its tolerance is not wider than the one already searched (the same search
again); the log gives the percentile either way. Each arm is rescored on its own. The arms are merged per scan: the lowest-q row over all arms wins, targets
and decoys together, and a tie goes to the decoy. A winner that another arm explains with a
different peptide sequence at q ≤ 0.05 (I and L equal; a modification-only difference is not a
conflict) is kept and counted as a conflict. The FDR is then estimated on the winners as
(decoys + 1) / targets, made monotone, and targets at ≤ 1% are counted. The table gives, per
arm, the PSMs added over the previous kept set and over A1 and the conflicts. A2 is kept when it adds at least 0.5%. A3 is always kept: the run's
combiner decides per scan. With `--strategy advanced` the main search runs with A1 and each kept
arm then runs as its own widen stage over the whole input, combined per scan (see *Search
strategy*).

**Candidate retrieval is automatic.** andes builds the candidate
index out-of-core (cached as `andes-candidx-<hash>.bin` in `--index-cache-dir` (default: the directory of the output files), ~90–250 MB
on the benchmark databases, reused by later runs on the same database and settings) and retrieves
the 100 candidates whose singly-charged b/y ions best match each spectrum (at least 3 matched).
On Astral this gave +22.2% PSMs over full-window enumeration at an equal entrapment-estimated FDP of 1.00%; on
phospho, 164 s against 5,954 s. Low-res searches use the index too, but
only the 150 most intense peaks of each spectrum vote: with every peak voting, the 0.5 Da bins let
noise swamp the count (TMT 12,281 -> 4,368 PSMs at 1%). Capped, the index matches exhaustive
enumeration (TMT 12,347 vs 12,281 PSMs at 1%, UPS1 15,848 vs 15,838) at the same CPU and wall time
in less than half the memory (TMT 1.7 vs 5.9 GB). Every search uses the out-of-core index: `--glyco`
looks its candidates up by backbone mass in its own sequon-only table built from it, and the
chemistry stage searches an in-memory index of its anchored peptides. ETD and UVPD spectra
score every candidate in each precursor window, because the b/y-only fragment-ion index does not
hold their c/z and a/x ions. The engine prints
its choice; `--fragment-index off` scores every candidate in each precursor window instead
([benchmarks](docs/benchmarks/README.md)).

No environment variable changes a search result; the binary reads no `ANDES_*` variable.
Search settings come from command-line flags or the `--config` YAML file; `--quiet` and
`--verbose` are command-line only. The environment is used only to locate external tools:
Thermo builds read `DOTNET_ROOT`. To read `.raw` on Linux, the system also needs the ICU library
(the `libicu` package), which the .NET runtime loads and the bundled runtime does not include.

---

## 1a. Workflow parameters (grouped by experimental design)

Opt-in modes, each switched on by one parent flag.

### Decoys & FDR strategy

For a pre-built target+decoy FASTA, use `--decoy-strategy none` with `--decoy-prefix` or
`--decoy-suffix`. The suffix may be given with or without its `_` (`_rev` or `rev`): either way
the decoy `P1_rev` competes with the target `P1` in the protein FDR.

Decoys are peptide-level. Each target protein is cut into the segments between the cleavage
sites of the search's proteases (`--enzyme`, all of them for a multi-protease digest), and each
segment is permuted with three kinds of residue in place: the residues that make a cut (K and R
for trypsin), the residue on its cleavage side (its last residue, or its first for AspN and LysN)
and an initiator Met. Every enzymatic peptide, missed cleavages included, thus has a decoy at the
same position with the same composition, mass, length, C-terminal residue, missed cleavages and
modification sites (a phospho decoy has as many S/T/Y as its target), the way a wrong peptide of
the same digest looks; some short peptides also change one residue (see below). A segment's
decoy depends only on its residues, so a peptide shared by several proteins has one decoy. A
segment whose decoy reads as any target segment (I and L equal: a palindrome, or a permutation
that spells another protein's peptide) is redrawn by a seeded shuffle. Then every decoy peptide
the search enumerates (the peptides of the search's `--enzyme`, `--enzyme-specificity`,
`--min-length`, `--max-length` and `--max-missed-cleavages`, so missed-cleavage joins of short
segments, semi-specific sub-spans and non-specific sub-sequences) is checked against the target
peptides of the same digest, I and L equal. A decoy peptide that equals a target peptide is
redrawn: one of its segments takes a new seeded shuffle (so segments keep their composition),
up to 20 rounds; a non-specific decoy shuffles the peptide's window, widened by one residue
each round. A fully specific decoy peptide that still equals a target peptide after the rounds
then takes the first of 120 shuffles that leaves the fewest such peptides over its segment, and
when none is free, one interior residue changes (not with `sequon`, and never in an entrapment
protein). Short peptides need it: a semi-specific digest of the human proteome holds so many
sequences of 6 residues that one in seven tryptic decoys of that length has no free order, and
a class of peptides with too few decoys gets too few decoy matches. The search log reports how
many decoy peptides were redrawn, how many residues changed and how many peptides still equal a
target (short semi-specific spans). The search leaves those out: the target's own candidate
covers the sequence, with the ends it has in the target protein. A glycopeptide or cross-link
search scores them as targets; the latter keeps the decoy label on a link site that no target
protein of the peptide carries (a protein N-terminus, or a C-terminal lysine, that only the
decoy protein has): a match linked there is a decoy hypothesis. A non-specific search
(`--enzyme nonspecific`, or `--enzyme-specificity non-specific`, as for HLA peptides) has no
segments; its decoys permute each whole sequence. A semi-specific search uses the segments: its
fully specific peptides keep their composition, except those that change a residue.

| Flag | Type | Default | Description |
|---|---|---|---|
| `--decoy-strategy` | enum | `shuffle` | `shuffle` (seeded shuffle of each segment), `reverse` (pseudo-reverse each segment: `PEPTIDEK` → `EDITPEPK`), `sequon`, `mutate`, or `none`. **Use `sequon` with `--glyco`**: a permutation leaves fewer N-X-S/T sequons than the target, which makes glyco q-values anti-conservative; `sequon` shuffles and then restores each segment's sequon count. `reverse` is not the default because a pseudo-reversed peptide ending in K shares c/z ions with its target at every I/L (the decoy's z ion i+1 and the target's c ion i+1 differ by 0.024 Da), so on ETD spectra the decoy scores on its target's spectrum. `mutate` changes one interior residue in each segment of 7 or more residues to a residue with a mass difference of more than 1.1 Da. It does not add or remove a cleavage site, and it does not change a modification site. A segment that more than one entry holds gets one decoy: andes protects every position that any of these entries annotates as a site, so the decoy depends only on the residues. When the change gives a target segment, andes draws a new position and residue (up to 20 times). A peptide that still equals a target peptide, such as a missed-cleavage join of segments shorter than 7, gets one more substitution at an interior residue under the same rules. Each decoy keeps most of its target's fragment ions. Use `mutate` with `--dia` on wide-window data such as diaPASEF: there, a wrong peptide that is one residue from a co-isolated real peptide shares its fragments, and a shuffled or reversed decoy does not model that error (see `docs/benchmarks/dia/README.md`). DIA-NN 2.0 uses the same model in its Proteoforms mode. `mutate` needs fully specific digestion, and andes stops with an error for semi- or non-specific searches: their decoy peptides that skip the changed residue are target peptides. The chemistry stage builds its Pass-2 decoys with `reverse`, because a refinement entry is one peptide and a short peptide can have no segment of 7 or more residues. |
| `--decoy-prefix` | string | `XXX_` | Accession prefix marking a decoy. |
| `--decoy-suffix` | string | *(off)* | Decoy accession suffix (quantms `_rev` convention). |
| `--decoy-seed` | u64 | fixed | *(internal, in neither help)* Seed of the decoy shuffles (`shuffle`, and the redraw of a segment or peptide whose decoy reads as a target). |

### UniProt XML databases

`--database` also reads UniProtKB XML (`uniprot_sprot.xml.gz`, a proteome download, or
`rest.uniprot.org/uniprotkb/<acc>.xml`). Each entry becomes one protein with the UniProt FASTA
header (`sp|P02769|ALBU_BOVIN`, `Albumin OS=Bos taurus OX=9913 GN=ALB PE=1 SV=4`), so on its own
an XML database searches exactly like the UniProt FASTA. The XML also holds annotation that FASTA
drops. andes uses four kinds, all off until asked for: annotated modification sites, natural
variants, isoforms and mature chains. A file that ends inside an element (a truncated download),
or an XML file with no UniProt entries, is an error.

| Flag | Type | Default | Description |
|---|---|---|---|
| `--uniprot-variants` | bool | off | Add one target entry per natural `sequence variant`. Only peptides that carry the variant are enumerated from it. |
| `--uniprot-isoforms` | bool | off | Add one target entry per described isoform, rebuilt from the canonical sequence and its splice variants. |
| `--uniprot-chains` | bool | off | Add one target entry per mature chain or peptide with a terminus the precursor lacks. Only peptides at those new termini are enumerated from it. |
| `--uniprot-evidence` | enum | `experimental` | Minimum UniProt evidence for a variant, an annotated site or a mature chain: `experimental`, `curated`, or `any` (see below). |
| `--knockoffs` | int | `4` | Knockoff entries per single-residue variant of a canonical sequence, from `--uniprot-variants` or `--annotations`, and knockoff sites per annotated modification site (`0`: none). With rescoring they give variant PSMs a knockoff q-value, and variant PSMs whose variant has no knockoff are not accepted. See the README section on knockoff variants. |

**Annotated modification sites.** `modified residue`, `lipid moiety-binding region` and
`glycosylation site` features become sites with the monoisotopic mass of the named modification,
taken from UniProt's PTM vocabulary (`ptmlist.txt`); a group with a permanent positive charge,
such as trimethyl-lysine, has its Unimod mass (+42.04695), without the extra proton. Interchain ubiquitin, NEDD8 and ISG15
cross-links on K become Gly-Gly sites (+114.0429). A site only matters to a variable mod declared
`restrict_to: annotated` in the config file ([§2](#2-modifications)). That mod is then placed only on
residues the protein annotates with a modification of the same mass (±0.005 Da, which keeps
phospho and sulfo apart). Without that attribute a mod applies to every matching residue, as
before. A restricted mod therefore searches far fewer positions than the same mod applied
everywhere. The log reports, for each restricted mod, how many annotated sites of its mass the
database holds. It warns when there are none, because the mod is then never placed. Features with
no single mass (`N-linked (GlcNAc...) asparagine`, SUMO cross-links) are counted in the log and
not used.

**Natural variants.** Each usable variant becomes its own target protein holding the canonical
sequence with the change applied, e.g. `sp|P04637_VAR_005851_D7H|P53_HUMAN`. The middle field is
`<accession>_<feature id>_<change>`, or `<accession>_VAR_<change>` when UniProt gives no id. The
change is written `D7H`, `KR120-121EE` or `F508del` (1-based). Candidate generation keeps only
the spans that read differently from the canonical sequence. Such a span overlaps the replaced
residues, or holds both residues next to a deletion. For an indel inside a repeat (`AQR` →
`AQQR`), which could sit at more than one place in the run, the span must hold the whole run
around it. A replacement that keeps a run of the original residues between two changes
(`KRAPEPTIDEKR` → `ERAPEPTIDEKE`) counts each change on its own, so a peptide inside the kept run
(`APEPTIDEK`) is not a variant peptide. I and L count as the same residue throughout. Every hit on
a variant entry is therefore a hit on the variant, and its `Proteins` / `Protein` column names
it; the canonical peptides are not searched twice. Multi-allelic variants give one entry
per allele. These variants are skipped:

- the original residues do not match the canonical sequence;
- the position is unknown;
- the location is on an isoform that is not searched (see below);
- the variant deletes a protein terminus;
- the change is only I↔L, which no mass spectrum tells from the canonical sequence.

A peptide carries at most one variant. A peptide that does not contain the variant is not a
variant peptide, even when the variant changes its cleavage context. For example, after an E→K
variant the next peptide becomes tryptic, but it is not searched.

**Isoforms** (`--uniprot-isoforms`). Each `described` isoform of the entry's alternative products
becomes its own target protein, as in UniProt's canonical-and-isoform FASTA:
`sp|P04637-2|P53_HUMAN`, `Isoform 2 of Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53`.
Its sequence is the canonical one with the isoform's `splice variant` features applied. It
carries the canonical sites on the residues it shares with the canonical sequence, plus the sites
UniProt locates on the isoform itself. With `--uniprot-variants`, the variants UniProt locates on
the isoform become entries of their own, named after the isoform id
(`<isoform id>_<feature id>_<change>`). A peptide the isoform shares with the canonical sequence
lists both proteins, as with the FASTA. Isoforms are not
filtered by evidence: UniProt only describes an isoform it has curated. An isoform is skipped,
and counted in the log, when it is `external` or `not described`, or when one of its splice
variants is missing, does not fit the canonical sequence, or overlaps another.

**Mature chains** (`--uniprot-chains`). Removing a signal peptide, transit peptide, propeptide or
initiator Met gives the mature protein new termini. The peptides there are often not cleavage
products of the search enzyme in the precursor, and they can carry protein-terminal mods. Each `chain` or `peptide` feature with such a terminus becomes its own target protein
holding the chain's residues: `sp|P02769_PRO_0000001058|ALBU_BOVIN`, with
` CHAIN=PRO_0000001058:25-607` appended to the description (`CHAIN_<begin>-<end>` when the
feature has no id). Only peptides that start at a new N-terminus or end at a new C-terminus are
enumerated from it. All other peptides of the chain are also in the precursor, so they are not
searched twice. The new termini are protein termini, so protein-terminal mods (`ProtNTerm`,
`ProtCTerm`) apply there, and the canonical sites on the chain's residues carry over. A chain
that starts right after the initiator Met adds nothing, because the Met-cleaved canonical
N-terminus is already searched. The search's own initiator-Met removal does not apply to chains. A chain is used
when it, or a processing feature cut at its new terminus, meets `--uniprot-evidence`. Swiss-Prot
gives most chain and processing features no evidence code. There they are manual annotation and
count as `curated`.

**Decoys.** The annotation travels with each decoy through the permutation that builds the decoy.
Sites stay on the same residues, so a decoy has as many annotated sites as its target, on the
same residue types. A site UniProt ties to a terminus also stays terminal. If the target carries
it at its protein terminus (an N-acetylation or pyro-Glu of residue 1, an N-acetylation of
residue 2 after the initiator Met, a C-terminal amidation), the decoy is built with that residue,
and the initiator Met before it, at its own terminus. A residue-specific protein-terminal mod
restricted to annotated sites (pyro-Glu on Q) thus has decoy competition. A variant part maps to
its image when that is contiguous (a part between two fixed residues of a segment, under
`reverse`). Otherwise it maps to a part of the same length at the image of its first residue,
moved back from the end if needed. Variant entries thus get decoy twins with the same kind of
variant parts, and the target and decoy search spaces grow together. An isoform's decoy is
built like any protein's, so it shares the decoy peptides of the segments it shares with its
canonical entry. A chain is cut into segments like any protein, from its own new termini, so
each terminal peptide of the target chain has a decoy peptide of the same length and mass.

**Provenance columns.** Each PIN row says which kinds of entry its peptide comes from:
`IsVariant`, `IsIsoform`, `IsChain` are 1 when any protein of the peptide is such an entry, also
when the canonical entry has the same peptide. (Counting a shared peptide as canonical would set
the flags on decoys more often than on targets, because decoy entries do not always keep the
peptides their targets share, and Percolator would learn the label.) A peptide is specific evidence for an
alternative sequence only when its `Proteins` column names no canonical entry. `RefCompetitor`
is 1 when a canonical candidate with another peptidoform was scored for the spectrum, and
`DeltaRefScore` is a flagged row's score minus the best such candidate's: how much better the
alternative explains the spectrum than the best canonical peptide. `IsotopeMimic` is 1 when the precursor fits better if the row's isotope-like deltas
(deamidation, or an N→D / Q→E substitution) are read as isotope steps, the signature of an
unmodified canonical peptide picked on its M+1 peak. Decoy rows carry their target entry's
class. All six are Percolator features. With `--rescore`, andes also
estimates FDR within each class: every PSM gets the class of its most canonical protein
(`canonical`, else `isoform`, `variant`, `chain` or a `+` combination). Each target gets an
empirical p-value against every decoy of the run, and Storey q-values are computed within its
class. The null fraction is (p-values above 0.5, plus one) / (half the class's targets), at most
1, so a class of a few targets with no p-value above 0.5 does not get a null fraction of 0 and
with it every target accepted. Pooling the decoys gives a small class the power of the canonical decoy set, and it is
conservative as long as the class's own decoys score no higher than the pool. andes checks this:
a class whose decoys fall in the pool's top 5% significantly more often than 5%, or that has
fewer than 20 decoys, uses target-decoy competition inside the class instead,
q = (decoys + 1) / targets. A target's q-value becomes the larger of its global and its class
q-value, so the filtered TSV, the QPX q-value and quantification accept a PSM only if it passes
both. The run log prints each class's target and decoy counts, method and Storey null fraction.
A search with a single class, any FASTA search, is unchanged. Chimeric co-isolation rows (Pass 2 of
`--chimeric`) get `RefCompetitor` and `DeltaRefScore` = 0; the glyco PIN leaves all six out.
Chemistry-stage (Pass-2) rows name every protein that holds their peptide, with its position
there, as the main search does; a decoy names the decoys of its target's proteins. The TSV adds `ProteinFamily`, `EntryKind` and `FeatureIds` for the named
protein.

**Proteoform table.** With rescoring and a database that holds isoform, variant or chain entries,
andes writes `<stem>.proteoforms.tsv`: for each protein family (a UniProt entry), the canonical
entry first and then each isoform, variant and chain entry with a *specific* target PSM at
q ≤ `--psm-fdr`.
Within its family, a peptide is *specific* to a member when no other member explains it, and
*shared* otherwise. A member's `q_value` is that of its best specific PSM, the class-aware
q-value above (`evidence` `specific`), or of its best shared PSM when it has no specific one
(`evidence` `shared`). It is the error rate of the PSM set down to that PSM, not the probability
that the member is absent. For a variant, `alternative_explanation` says whether its substitution
weighs the same as deamidation, methylation or oxidation, and whether the canonical counterpart
peptide (the substitution reverted) was identified: decoys cannot measure that error, so these
rows are candidates rather than claims. With `--lfq` or `--tmt`, `quantity_<run or channel>` is
the summed abundance of the member's specific peptides (`NA` where none was measured). With
`--lfq --mbr` the table is written before the match between runs, so these quantities hold no
transferred precursor and differ from those of the label-free tables, which do.

`--decoy-strategy shuffle` is refused for a non-specific search when the database holds isoform
or mature-chain entries: shuffled whole-sequence decoys do not keep the peptides those entries
share with their canonical entry.

With `--uniprot-variants`, restricting an artefact mod (deamidation, oxidation, carbamylation,
methylation) to annotated sites removes the canonical explanation that competes with a variant
of the same mass. andes warns when a modification list does that.

**Evidence** (`--uniprot-evidence`, from the features' ECO codes):

| Level | Admits |
|---|---|
| `experimental` | ECO:0000269 (experimental), ECO:0007744 / ECO:0007829 (combined experimental and computational, e.g. large-scale proteomics) |
| `curated` | the above plus manual assertions without direct experimental support: combinatorial (ECO:0000244), by similarity (ECO:0000250), sequence model (ECO:0000255), author statement (ECO:0000303), curator inference (ECO:0000305), imported (ECO:0000312) |
| `any` | everything, including automatic annotation and features without evidence (most dbSNP-only variants) |

The run log reports the entries, the sites, variant, isoform and chain entries kept, the isoforms
it could not rebuild, and the features left out (below the evidence level, not fitting their
sequence, on isoforms not searched, or with no known mass).

**Limits.**

- Variants and chains are not combined. A variant peptide at a chain terminus is not searched,
  and chains are only read on the canonical sequence, not on isoforms.
- A proprotein (signal peptide removed, propeptide not yet) is not an entry of its own. Only
  `chain` and `peptide` features are.
- The chemistry stage searches peptide mini-proteins that carry no annotation. It leaves
  the restricted mods out, so they apply in the main search only, and the refinement tier's own
  mods apply there as usual.
- `andes train` reads FASTA only.

**Validation.** The variant, isoform and chain options grow the search space, which can raise
identifications and error together. Measure them before relying on them: PSMs at 1% FDR on the standard datasets, plus an
entrapment FDP.

### Annotation files (`--annotations`)

An annotation file adds claims about the reference proteins of any target database, FASTA or
UniProt XML, from any source: variant catalogues, a sample's own variant calls, site databases.
Each row is one claim, made of sequence edits, modification sites or a mature chain. andes builds
it into entries exactly as it builds UniProt's own. Knockoffs, the class FDR, `--proteoform-fdr`
and the proteoform table then treat both alike. A UniProt XML variant written as an annotation
of the matching FASTA gives the same entries and the same PIN.

| Flag | Type | Default | Description |
|---|---|---|---|
| `--annotations` | path, repeatable | *(none)* | A Parquet annotations file. Several files are merged: equal claims become one entry, and an `annotation_id` must name one claim of its reference across all files. |

**File format.** Parquet with the key-value metadata `andes.annotations.schema = 1`. One row per
claim. Integer fields may be of any integer type, and other columns are ignored.

| Column | Type | Required | Meaning |
|---|---|---|---|
| `annotation_id` | utf8 | yes | Stable id. The entry's accession is the reference accession with `_<id>` added to its middle field (`sp|P02769_VAR_A214T|ALBU_BOVIN`). |
| `reference_accession` | utf8 | yes | Accession (first header token) of the reference protein. |
| `reference_md5` | utf8 | yes | md5 (hex) of the reference sequence (uppercase residues) the claim was written against. A row whose reference differs is left out. |
| `source_db` | utf8 | yes | Where the claim comes from, e.g. `COSMIC`, `dbSNP`, `sample_vcf`. |
| `edits` | list<struct<start, end, ref: utf8, alt: utf8>> | no | Sequence edits on the reference, 0-based half-open, sorted and disjoint; `ref` must equal the reference residues, and an empty `alt` is a deletion. Edits on one row occur together (in cis). |
| `mods` | list<struct<position, residue: utf8, mass: f64, anchor: utf8>> | no | Modification sites, in the coordinates of the entry (after the edits, or within the chain). `anchor`: `residue` (default), `protein_n_term` or `protein_c_term`. |
| `processing` | struct<start, end> | no | A mature chain: reference residues `[start, end)`. It must make a new terminus. |
| `genotype` | utf8 | no | The sample's own call (`0/1`, `1/1`, `1\|0`, …). |
| `population_af` | float | no | Allele frequency in a reference population. |
| `evidence` | utf8 | no | `experimental`, `curated` or `any`, as in `--uniprot-evidence`. |
| `clinical_significance` | utf8 | no | Clinical class, e.g. `benign`, `likely benign`, `pathogenic`. |

**Prior tiers.** Each claim gets a tier from what its source says. The first rule that holds wins:

| Tier | Rule |
|---|---|
| `sample` | a `genotype` other than reference or missing (`0/0`, `./.`) |
| `common` | `population_af` ≥ 0.01 |
| `curated` | `evidence` `experimental` or `curated`, or a benign `clinical_significance` |
| `catalogue` | anything else |

UniProt XML variants are `curated`, or `catalogue` when only `--uniprot-evidence any` admits them.
PEFF claims are `catalogue`. When equal claims are merged, the best tier is kept, `sample`
first. An annotation claim equal to an entry the database already holds (a UniProt
XML or PEFF variant or chain that reads the same) joins that entry instead of adding a second
one, and the entry and its knockoffs take the better tier. The run log counts these merges. Knockoff q-values are estimated per substitution class within each tier, so claims of
different reliability do not share one estimate. A class with fewer than 50 tested PSMs at the
cutoff in a tier joins the class's other small tiers. Classes are never pooled with each other,
and a run with one tier is stratified by class alone. The proteoform table reports each member's
`source` and `prior_tier`.

A row needs `edits`, `mods` or `processing`:
- `edits` make a variant entry, with knockoffs for a single-residue substitution;
- `processing` makes a chain entry;
- `mods` alone add sites to the reference protein itself (for `restrict_to: annotated` mods), and every
  entry built from that reference inherits them.

Edits together with processing are not supported yet. Rows are checked on load:
- the reference must exist and its md5 must match;
- each edit's `ref` must match, and the edits must be sorted and disjoint;
- each mod residue must match;
- an edit set that only swaps I and L is left out, because no spectrum tells it from the
  reference.

The run log counts every row left out, by reason.

### Site claims (knockoff sites, experimental)

An annotated modification site is a claim: residue r of protein P carries modification M. Sites
come from UniProt XML (`modified residue` and similar features), annotation-file `mods` rows and
PEFF `\ModRes*` keys. For each one, andes adds up to `--knockoffs` knockoff sites. A knockoff
site carries the same modification on a matched residue of the same protein that no annotation
names. It must have:
- the same residue;
- the same digestion: a modified K or R blocks cleavage, so the merged peptide is compared;
- the next-residue rule of variant knockoffs;
- the same motif status:

  | Modification | Status matched |
  |---|---|
  | Phospho S/T | proline at +1, R/K at −3, D/E at +3 |
  | Phospho Y | D/E at −1..−4 |
  | Methyl or dimethyl R, deamidated N, hydroxy P | G at +1 |
  | N | the N-x-S/T sequon |

- another peptide whose length is within 3 of the real one's;
- at least 5 residues from every real site of that modification.

Terminal sites get none.

A `restrict_to: annotated` mod may also be placed on knockoff sites. A PSM that puts the modification on
an annotated site supports that site's claim. One that puts it on a knockoff site is a false
claim. Within each modification × residue × tier, the knockoff PSMs estimate the false claims, as
for variants, and each claim gets a q-value. The `site_q` of a site is the smallest q-value of the
PSMs that claim it: the estimated false share of the *PSMs* at least as good as its best one, not of
the *sites*. Sites with many PSMs count many times in it, so the share of false sites in a list cut
at `site_q` 0.05 can be above 5%. A PSM's own q-value is unchanged: a peptide
identification does not depend on which residue carries the modification.

Placements on knockoff sites are never reported for a `restrict_to: annotated` mod, because they exist
only for the estimate. For an unrestricted mod, which may sit anywhere anyway, they stay ordinary
PSMs. On a terminal residue the modification's own mass is compared, without a fixed terminal
modification such as a TMT tag.

Some knockoff sites are really modified, because annotation is incomplete, which makes the
estimate reject some true site claims. It does not err only that way: see the next paragraph. A
PSM whose peptide several genes hold counts once in its stratum, as a knockoff PSM does, and a
placement that is a knockoff site in one protein but an annotated site in another (a paralog
annotated differently) supports that claim.

**Experimental.** The knockoff sites control whether a residue is modified, not which
modification it carries: on synthetic peptides whose lysines each carry one known modification, a
third of the site claims passing site q ≤ 0.05 name the wrong modification at the right site
(acetyl for trimethyl, two methyls for one dimethyl). The [site identity](#site-identity-occupancy-and-which-modification)
columns resolve these.

Measured on a mouse-liver phospho run (PXD007653, reviewed mouse UniProt, 51,906 annotated sites,
42,985 knockoff sites):
- **Phospho placed freely** (the usual search): identifications are identical with and without
  knockoff sites, and 1,403 annotated sites pass a site q-value of 0.05.
- **Phospho restricted to annotated sites** (`restrict_to: annotated`): the knockoff placements cost 0.7%
  of PSMs and 0.8% of phosphopeptides, and only 119 sites pass, because many knockoff residues are
  really phosphorylated.

Site claims are therefore most useful with freely placed mods. 31,165 of the sites had no residue
matching all their context rules, so no knockoff.

With rescoring, `<stem>.sites.tsv` lists the accepted claims, one row per site whose best PSM
passes `--psm-fdr` and whose site q-value passes `--proteoform-fdr`. Its columns are `family
accession position residue modification_mass prior_tier psms best_psm site_q occupancy
identity identity_alternatives identity_spectra`.

#### Site identity: occupancy and which modification

Each accepted site also gets two probabilities:
- **`occupancy`**: the share of the posterior on the site's peptides that places a modification
  on the residue.
- **`identity`**: given a modification there, the share of the row's one. `identity_alternatives`
  lists the others as `mass:share` (for example `+42.0470:0.29` beside acetyl at 0.71), and
  `identity_spectra` is the posterior mass placing a modification there, in spectra. A fixed
  terminal modification alone does not count as a modification of its residue.

The posterior is taken over every row of a spectrum, targets and decoys, so the explanations of
one spectrum compete. Target-decoy competition keeps one row per spectrum and precursor mass, so
the rows are scored apart from it: with Percolator, a static pass of the trained model without
`-Y` scores every PIN row (run only when the database has site claims), with the binary or the
native engine alike. A row's logit combines:
- its rescored score;
- its precursor isotope offset;
- its fragment ions, and those no other form of the same peptide among the spectrum's rows has;
- the `diagnostic_ions` and `neutral_loss` masses of its modifications (§2).

The weights of the first three are fixed. How much a diagnostic ion or a loss says is learned
from the run: among the rows the other evidence already makes confident, how often it is present
when the row carries the modification and when a competing row carries another. Declare the
signatures in the config file (§2); a modification without them is told apart by its fragments only.

Measured on synthetic peptide pools (PXD009449): seven lysine pools (one modification per pool
and an unmodified pool), six lysine modifications claimed at every site, on the half of the
peptides the fixed weights were not fitted on, Percolator 3.7.1:

| Accepted sites | Claims | Wrong modification |
|---|---|---|
| site q ≤ 0.05 | 666 | 133 (20%) |
| and identity ≥ 0.5 | 540 | 34 (6.3%; 15.8 expected) |
| and identity ≥ 0.95 | 485 | 6 (1.2%; 1.1 expected) |

Between 0.5 and 0.95 the identity is overconfident (34 wrong against 15.8 expected). Scoring every
row instead of the competition winners only (before, only rows at another precursor mass
competed) takes 41 more
correct sites at identity ≥ 0.95 and leaves 16 fewer wrong ones at identity ≥ 0.5; PSMs at 1% FDR
do not change.

### Site localization (IPF, experimental)

`--localize ipf` (with `--rescore`) localizes the variable modifications of
every PSM by inference of peptidoforms, the hierarchical Bayesian model of OpenSWATH/PyProphet IPF
(Rosenberger et al. 2017). For one PSM the hypotheses are every placement of its variable mods on
the residues each may occupy, plus "the PSM is wrong" (h0). A fixed terminal modification (a TMT
tag on the peptide N-terminus) leaves the side chain of its residue free, so the first residue is
a site too, and its mass stays in every placement; a residue whose side chain holds a fixed
modification (a tag on K) is not a site:
- prior: h0 = the PSM's PEP, placement i (1 − PEP) × w_i, where w_i is the normalised
  search-score weight of placement i (see below; PyProphet uses w_i = 1 / number of placements);
- evidence: each fragment ion that not every placement has (the site-determining ions, b/y at
  charge 1, charge 2 for 3+ precursors, and the `neutral_loss` ions of fragments holding the mod)
  supports the placements that have it with (1 − ion PEP) and the others with the ion PEP;
- posterior: prior × evidence, normalised over the PSM's hypotheses (PyProphet `apply_bm`; the
  parity test in onsite, where the algorithm lives (`onsite_core::ipf`), reproduces PyProphet's own output to 1e-14).

An ion's PEP depends on its peak's intensity quartile (or "no peak") and is learned from the run:
the likelihood ratio between ions of a confident PSM's placement and ions only other placements
have, refit once on IPF's own placements. `<stem>.ipf.tsv` has, per target PSM, the reported and
best placement (1-based residues), `best_prob` (localization probability given the PSM is right),
`ipf_pep` and the model-based `ipf_q`, and `site_probs` per residue.

A mod moves to every residue a declared record of the same name and mass accepts, so Phospho
declared as two records (S and T with the phosphate loss, Y without) competes across all three.

Which rows are localized: every target row that passes its PSM cutoff (`--psm-fdr` and the class
cutoffs) and is not a knockoff, whatever stage produced it (the main search, the chemistry stage's Pass 2,
`--chimeric` secondaries). The evidence is built after rescoring from the retained peaks, with the
same scorer, fragment recentring and tolerance the search used, so the search itself does no
extra work. A peptide with more than 1,024 placements keeps the placements nearest the search's:
every placement whose summed residue distance from the search's sites is within the largest bound
that fits 1,024, so the neighbourhood reaches both ends of the peptide equally. Those rows have
`truncated` = 1 and their probabilities are conditional on that neighbourhood.

Probabilities belong to a mod on a residue: two placements on the same residues that swap which
mod sits where (methyl and dimethyl on K and R) are different hypotheses. Sites are written as
1-based residues (`3;7`), with the mod name when a row mixes mods (`3[Dimethyl];7[Methyl]`).

With `--output-parquet`, `psms.parquet` carries the same results: each reported mod's
`positions.scores` holds its localization probability (`ipf_site_probability`, written for every
reported mod of a localized row), `additional_scores` holds `ipf_best_prob`, `ipf_pep` and
`ipf_q`, and `psm_metavalues` holds `andes:ipf_best_sites`, `andes:ipf_site_probabilities` and
`andes:ipf_truncated`.

The placements share the PSM's `1 − PEP` by the search's own score of each (node + edge score,
softmax with weight 0.237), not uniformly as in PyProphet: the search score sees all fragment
ions and their intensities, the IPF ions only the site-determining ones by intensity tier. The
weight was fitted on half the peptides of the three benchmarks below; every one picked the same
value. Fitted on any two of them (finer grid), it is again 0.237 and gives the same error on the
third as fitting on all. `--ipf-debug` adds a `forms_debug`
column: every placement as `sites|search score|IPF log-evidence`.

Measured with native rescoring and the built-in rescorer it ran before 2026-11-16, PSM q ≤ 0.01, PSMs needing localization (more S/T/Y than
phospho groups). Against synthetic phosphopeptides of known site (PXD007058, Ferries et al. 2017,
10 HCD-OT files, fully tryptic, 1,429 PSMs, scored against the key of the file's own pool):

| | false localization rate | predicted |
|---|---|---|
| andes search placement | 19.3% | |
| IPF, uniform placement prior | 13.4% | 13.4% |
| IPF, search-score prior | **10.9%** | 10.7% |
| … `best_prob` ≥ 0.75 (81.1% of PSMs) | 2.9% | |
| … `best_prob` ≥ 0.9 (74.7% of PSMs) | 1.6% | |
| … `best_prob` ≥ 0.99 (59.5% of PSMs) | 0.8% | |

Against the depositors' MaxQuant 1.5.3 localization of the same scans (PXD007653 control2; a
reference, not ground truth), among PSMs MaxQuant localizes confidently (every site ≥ 0.75,
n = 8,383): agreement 92.8% for the search placement, 95.5% for IPF with a uniform prior, 96.8%
with the search-score prior; `best_prob` ≥ 0.9 keeps 89.4% of PSMs at 0.9% disagreement, ≥ 0.99
keeps 77.0% at 0.5%.

Against the depositors' Spectronaut library on 20 U2OS DDA phospho runs (PXD017476, 10 cycling
and 10 nocodazole, searched together), for peptides with one phospho placement across all runs
(12,509 PSMs): disagreement 4.4% for the search placement, 4.3% for IPF with a uniform prior,
3.5% with the search-score prior (4.1% predicted); `best_prob` ≥ 0.75 keeps 93.4% at 1.6%
(`ModSiteLocalized=1` keeps 71% at 2.0%), ≥ 0.99 keeps 79.1% at 0.64%.

A semi-specific search of the synthetic files (`--enzyme-specificity semi`, fragment-index chunks
of 20 Da, 1 h 41 min, 64 GB on 16 threads) gives FLR 10.6% for IPF with the search-score prior (12.2% with the uniform prior) against
18.9% for the search placement, 10.2% predicted; `best_prob` ≥ 0.99 keeps 60.9% at 1.1%. Before mods
could move across sibling records, IPF gave 19.6% on the synthetic set and was overconfident.
Phospho is declared with its neutral loss (`{name: Phospho, sites: ST, neutral_loss: [97.976896],
loss_class: phospho}` and `Phospho (Y)`, Example (c)); without the loss IPF did not beat the
search placement (measured before the sibling change).
The IPF step takes ~10 s on the phospho run. The 20-run U2OS search peaked at 183 GB (8.9M PIN
rows); one file takes 13 GB with IPF and 8 GB without.

On the Locard-Paulet et al. 2020 benchmark (J Proteome Res 19:1338; scripts and published FLR curves
of 16 search-engine/localization pipelines on Zenodo 3601193), which scores the same 10 Ferries files
by their protocol (mono-phospho PSMs of a synthetic sequence in the file's own pool, ranked by
localization score, threshold ≥ 0.75), andes searched against UniProt human + contaminants without
the synthetic sequences: IPF keeps 973 correct-site PSMs at 2.9% FLR at `best_prob` ≥ 0.75 and 780
at 1% observed FLR. The best published pipelines keep 564 at 3.6% (MaxQuant) and 546 at 1.8% (PD
MS Amanda + ptmRS) at their threshold, and at most 458 at 1%. andes identifies more PSMs, so part of
the gap is identification; at the same 550 PSMs IPF has 3 wrong sites, PD MS Amanda + ptmRS 10,
MaxQuant 18. The search placement alone has 17% FLR and cannot be ranked.

### PEFF databases

`--database x.peff` (or `.peff.gz`) reads a PSI Extended FASTA Format file: FASTA whose headers
carry `\Key=value` annotations. The accession is the header's first token (`sp:P04637`), whose
primary accession (`P04637`) names the family; `\PName` is the description. The variant,
modification and processing keys become claims about the entry, checked and built exactly like
the rows of an annotation file. Positions are 1-based and inclusive.

| Key | Value | Becomes |
|---|---|---|
| `\VariantSimple` | `(pos\|aa[\|tag])…` | a one-residue substitution, named by its tag or `VAR_<change>` |
| `\VariantComplex` | `(start\|end\|seq[\|tag])…` | an edit; an empty `seq` is a deletion |
| `\ModResUnimod` | `(pos\|UNIMOD:n\|name)…` | a site, with the mass of that UniMod accession |
| `\ModRes`, `\ModResPsi` | `(pos\|accession\|name)…` | a site, when `name` is in UniProt's modification vocabulary |
| `\Processed` | `(start\|end[\|accession]\|name[\|tag])…` | a mature chain; signal peptides, transit peptides, propeptides, initiator Met and spans with an accession but no name are left out |

PEFF keys are always used: the file was written to carry them. Other keys are ignored, as are
sites with no known mass, which the log counts. `--knockoffs` applies to PEFF variants as to any
other.

### Chimeric cascade

Needs MS1: **mzML or Thermo `.raw`** only (MGF/`.d` warn and run a normal search).

| Flag | Type | Default | Description |
|---|---|---|---|
| `--chimeric[=precursor]` | mode | *(off)* | Pass 2 finds co-isolated precursors in the MS1 isolation window (averagine match) and searches the residual spectrum for a second peptide. Pass 1 keeps the same `--top-n` candidates per scan as a plain search; Pass 2 takes the best one as the primary peptide. Forces MS2. Experimental. |
| `--chimeric=window` | mode | *(off)* | The whole-window search below. Experimental. |
| `--chimeric-max-coisolated` | u32 | `4` | *(advanced)* Max co-isolated precursors per scan. |
| `--chimeric-max-kl` | f64 | `0.3` | *(advanced)* Max isotope-envelope KL divergence to accept a co-isolated precursor. |

**Whole-window search (`--chimeric=window`).** One pass over the full isolation window, the idea of
MSFragger-DDA+ (Yu et al., *Nat. Commun.* 2025) [cite:yu2025_msfragger_dda_plus]. A spectrum's candidates are those of the
plain search (recorded charge, precursor tolerance and isotope offsets, with no MS1 condition), and
the co-isolated ones: at every charge of `--charge`, each peptide whose monoisotopic m/z, or whose
M+1 m/z, lies in the isolation window (widened by `--precursor-tol`) and whose monoisotopic m/z has
an MS1 peak within `--dia-ms1-tol-ppm` in the nearest survey scan or one either side, counting only
the survey scans at the spectrum's FAIMS voltage when the run records one. A peptide that
matches the recorded precursor is always a candidate of the plain search. A co-isolated PSM reports
its MS1 peak as its precursor (of the nearest survey scan that has one, the most intense), so
`ExpMass` and the mass error are measured, and a target and a decoy on one peak and charge compete
in the rescoring. The PIN has one more column, `RecordedPrecursor`. A spectrum without an
isolation window or a survey scan is searched as in the plain search. The PIN keeps `--top-n`
(default 10) rows per scan over all charges; with `--predict` naming the andes MS2 model the search
keeps 100 and the PIN is cut to `--top-n` after a re-rank with the predicted spectrum, as under
`--dia`. `--tmt` quantifies the PSMs of the recorded precursor only, and `--tmt --mbr`
learns from and transfers those alone. Needs MS1 scans: MGF input, or
a run without them, is an error. Cannot be combined with `--dia`, `--xl` or `--glyco`, nor with a
`--strategy` that adds a stage to the main search (`open`, `advanced`, a chemistry stage). The MS1
tolerance applies to the m/z as recorded: for Thermo `.raw` input andes has no precursor
calibration, so a run whose MS1 is off by more than `--dia-ms1-tol-ppm` loses its co-isolated
candidates. Config: `chimeric.enabled: window` (`true` is `precursor`).

### DIA (`--dia`, experimental)

Needs **mzML, Thermo `.raw` or Bruker `.d` (diaPASEF)** with per-scan isolation windows and MS1
scans; a run without MS1 scans is an error. Cannot be combined with `--chimeric`, `--strategy open`,
a chemistry stage, `--glyco` or `--xl`; `--precursor-cal` is turned off (a DIA scan has no selected
precursor).

On diaPASEF `.d` input, andes reads one spectrum per frame and isolation window. That spectrum sums
the window's mobility range. The co-elution columns trace each (m/z centre, mobility range) window
on its own. The FDR is not calibrated yet: on an Arabidopsis entrapment test of two ProteoBench
low-input runs, q ≤ 0.01 measured a 5-7% entrapment-estimated FDP (DIA-NN 2.2: about 1.8%). andes logs a warning
when `--dia` runs on `.d` input.

| Flag | Type | Default | Description |
|---|---|---|---|
| `--dia` | flag | *(off)* | Spectrum-centric direct DIA search (as MSFragger-DIA): every MS2 scan is searched against all peptides whose precursor m/z lies in its isolation window (widened by `--precursor-tol`), at every `--charge`. A PSM's precursor m/z is its peptide's own, so target-decoy competition groups a scan's rows by mass. A candidate is scored only when its monoisotopic m/z has an MS1 peak within 5 ppm (`--dia-ms1-tol-ppm`) in the survey scan nearest the scan or one either side (the MS1 gate; on the Astral benchmark it keeps 93 % of DIA-NN's precursors and 13 % of random candidates). On diaPASEF the gate also needs the MS1 peak inside the scan's mobility slice, widened by a margin learned from the run's RT calibration anchors (the 0.9 quantile of their MS1 peak's distance from the slice); runs without MS1 mobility use the m/z gate alone. Co-elution columns are then added to the PIN. Config key `search.dia`. |
| `--dia-mobility-slices` | integer | `1` | diaPASEF (`.d`) only. Splits each isolation window's TIMS scan range into N slices. Each slice spans 2/(N+1) of the range, and neighbouring slices overlap by half. Each slice is a separate spectrum, and the co-elution columns trace it on its own across cycles. A slice spectrum mixes fewer co-isolated peptides than the whole window. 1 keeps one spectrum per window. No effect on mzML, `.raw` or ddaPASEF. Config key `search.dia_mobility_slices`. |
| `--dia-ms1-tol-ppm` | float | `5` | Tolerance of the MS1 gate of `--dia` and `--chimeric=window`. timsTOF MS1 is less accurate than Orbitrap MS1, and the ProteoBench low-input diaPASEF runs use 8 after calibration. Config key `search.dia_ms1_tol_ppm`. |

Two calibration steps run under `--dia` before the search:

- MS1 m/z offset. andes searches 20,000 mid-mass spectra with a widened MS1 gate, takes the
  median signed ppm error of the confident PSMs' monoisotopic MS1 peaks, and shifts every survey
  peak by that offset. The log reports the offset. On `.d` input (no MS1 m/z calibration without
  a `Precursors` table) the gate is 25 ppm and the step runs before the fragment error is
  measured. On other inputs (mzML, Thermo `.raw`, SCIEX `.wiff`) it runs after the fragment error
  is measured and the fragment peaks are recentred, with a 50 ppm gate: a TripleTOF run in
  PXD030304 sits about 29 ppm off on MS1 and MS2, outside a 25 ppm gate.
- Fragment m/z offset, when `--fragment-tol-*` is unset. When the sample has too few confident
  PSMs (fewer than 100) at the MS1 gate and fragment tolerances, andes searches 20,000 mid-mass
  spectra (the MS1 step's sample) with the MS1 gate at 50 ppm and the fragment peaks recentred by trial offsets one fragment tolerance
  apart across ±50 ppm, and measures the offset from the trial with the most confident PSMs.

On diaPASEF (`.d`) input, one more step runs under `--dia`:

- Filtered fragment-index vote. When `--peak-filter WINDOW:K` is set, the fragment index votes
  with that windowed top-K subset of each spectrum's peaks. A diaPASEF window spectrum has about
  10,000 peaks, and voting with all of them is slow and adds random votes. Scoring and the DIA
  columns keep every peak. On Orbitrap Astral this costs precursors, so it applies only when every
  input is `.d`.

Leave `--fragment-tol-*` unset on diaPASEF: andes then measures the fragment m/z offset and
spread and recentres the peaks (a fixed tolerance turns that off).

The added PIN columns (`crates/andes/src/bin/andes/dia.rs`), for every row, targets and decoys
alike:

| Column | Meaning |
|---|---|
| `dia_frag_corr`, `dia_frag_coelute` | The scan's 6 most intense matched b/y ions (length ≥ 3) traced over the same isolation window ±5 cycles: mean Pearson correlation of each trace with the sum of the others, and how many correlate ≥ 0.6. |
| `dia_apex_offset`, `dia_apex_frac` | Cycles from the scan to the apex of the summed fragment trace; the scan's share of the apex. |
| `dia_ms1_corr` | Correlation of the monoisotopic MS1 trace (nearest survey scan per cycle, 10 ppm) with the summed fragment trace. |
| `dia_ms1_found`, `dia_ms1_abs_ppm`, `dia_ms1_log_int`, `dia_ms1_iso_cos` | Monoisotopic MS1 peak in the nearest survey scan: present, \|ppm\| error, log10 intensity, cosine of the first three isotopes against averagine. |
| `dia_frag_log_int`, `dia_n_frag` | log10 intensity of the traced fragments in the scan; b/y ions matched in it. |
| `dia_support`, `dia_support_top1` | Other scans of the window within ±5 cycles with a row of the same (peptidoform, charge), and where that row is the scan's best. |
| `dia_sum_n2`, `dia_sum_frac2`, `dia_sum_gain` | Summed apex: b/y ions (length ≥ 3, 10 ppm) present in at least two of the scan and the previous and next cycle of its window, as a count and a fraction of all ions; ions the neighbours add to the scan. |
| `dia_llr` | With `--predict ms2` (`crates/andes/src/bin/andes/dia/llr.rs`): log-likelihood ratio of the row's predicted b/y ions being present in the scan against chance. P(present \| true) is learned per run from the confident rows by predicted-intensity rank and MS1 intensity quartile, P(present \| chance) from the decoy rows by ion length, m/z and charge, each on one half of the peptidoforms and applied to the other half. |
| `dia_apex_llr` | `−ln P(X ≥ m)`, binomial: how many of the ions seen in the scan or an adjacent cycle peak in this scan, against the decoy rows' share. |
| `dia_ion_frac`, `dia_ppm_rms` | Per-ion presence: share of the row's six top predicted ions seen in the scan or an adjacent cycle, and the RMS ppm error of those seen in the scan after the run's fragment shift (median error of the confident rows' top ions, learned per run) is removed. |
| `dia_llr_greedy`, `dia_llr_soft`, `dia_angle_soft` | Explaining away within a scan: the greedy LLR after the peaks of better rows are taken out, the LLR with each matched peak's intensity shared among the rows that match it, and the spectral angle against those shared intensities. |

With `--predict ms2`, `--dia` keeps 100 rows per scan in the search, scores every one with the five
`dia_llr*` columns, and then trims each scan to `--top-n` rows by z(RawScore) + z(andes-ms2 spectral
angle), so the scores reach Percolator for the whole pool and the trimmed PIN keeps their columns.
Use `--rescore` (Percolator) on the PIN, and `--predict rt,ms2` for predicted RT and fragment
intensities. With `--dia`, `--rescore` passes Percolator `--trainFDR 0.05` (on the Astral
benchmark +139 / +17 precursors at 1 % entrapment-estimated FDP against the default 0.01, error control
unchanged). With `--dia --rescore` andes then refines RT
per run: a gradient-boosted model of the andes-rt residual, fitted on the first Percolator pass's
targets at q ≤ 1 % (at least 300 per run), adds `dia_rt_refined_err` (|observed − refined RT|,
minutes, out of fold by peptidoform) and Percolator runs a second time (+32 / +60 precursors at
1 % entrapment-estimated FDP on the Astral benchmark). It needs `--predict rt`. On Orbitrap Astral MS2, `--dia`
searches and scores fragments at 7 ppm unless `--fragment-tol-*` is set: the per-run fragment
error measurement needs 100 confident PSMs, which a DIA sample rarely yields (+135 / +72 precursors
at 1 % entrapment-estimated FDP against 20 ppm on the Astral benchmark). This automatic 7 ppm does not stop the
measurement: when it succeeds, the DIA co-elution columns and pass 2 match fragments at the run's
measured offset and learned tolerance, while the first pass keeps scoring at 7 ppm; only a
`--fragment-tol-*` flag turns the measurement off. The PIN is PSM-level; precursor-level FDR
is the best PSM per (peptidoform, charge) after target-decoy competition, as in
`docs/benchmarks/dia/eval_dia.py`. Minimum input size: on subsets of Astral raw01 (retention-time
segments and isolation-window subsets, reversed and mutated decoys) the precursor q-value at 0.01
was calibrated from about 2,500 precursors upward (entrapment-estimated FDP 0.6-1.5 % per run, 1.0-1.1 % pooled
per input). Below about 2,000 it was optimistic: three 4.5-10 min segments of 1,500-1,900
precursors gave 1.0-2.4 % (1.7 % pooled), and 6-window subsets of 1,000-1,400 precursors 0-2.3 %
(1.2 % pooled). Treat the q-values of a run with fewer than about 2,500 precursors at q 0.01 as
approximate. On the ProteoBench Astral entrapment set, andes reaches 1,800 /
1,821 precursors at 1 % entrapment-estimated FDP against DIA-NN 2.2's 2,067 / 2,301 and OpenDIA's 1,694 / 1,628.
Measured results and the gap to DIA-NN: [`docs/benchmarks/dia/`](docs/benchmarks/dia/README.md).

#### DIA pass 2, learned score and study mode

With `--dia --predict rt,ms2 --rescore`, andes does more than score single scans. The steps after
the pool scores:

1. **Pass 2.** Each (run, peptidoform, charge) is nominated by its best pool row (`dia_llr` > −15,
   targets and decoys alike). The nominee is traced over 73 cycles of its isolation window around a
   per-run calibration of its predicted RT, and its top 12 predicted fragments are scored per cycle
   against per-run chance rates. The best cycle gives 27 `p2_*` columns (fragment, co-elution, MS1
   and peak-sharing evidence). A joint model of the traces adds ten `dia_jf_*` columns: a
   likelihood ratio over elution offset, peak shape and amplitude, learned per run from confident
   targets and a sample of decoys. With `--predict im` (diaPASEF), each nominee also
   carries the 1/K0 of its predicted CCS (the bundled andes-ccs model by default, or AlphaPeptDeep
   with `--predictor im=peptdeep`; from its own sequence, decoys too), and two more
   columns compare it with the measured apex 1/K0: the 1/K0 centroid where the monoisotopic and
   M+1 MS1 peaks coincide around `p2_rtstar`. Each run maps predicted to measured 1/K0 by an L1
   line fitted on its confident own targets (an offset only with 50 to 199 pairs, none below);
   `p2_im_err` is the absolute deviation in units of the run's robust spread (at least 0.002
   Vs/cm2), capped at 10, and `p2_im_missing` marks rows without a prediction, a measurement or
   a calibration, which get the run's median `p2_im_err`. Without `--predict im` the columns do
   not exist. `--predict im` needs pass 2, so it is refused without `--predict rt,ms2` on the
   andes models or with `--top-n` at 100 or more; all runs of a study must agree on it.
2. **Learned score and precursor PIN.** A precursor PIN is written beside the pass-1 PIN
   (`<stem>.precursor.pin`) with one row per nominated precursor: the pass-2 columns, the best
   pass-1 row of the precursor (`p1_*`, `p1_present`) and `dia_gb_score`, an out-of-fold
   gradient-boosted score (3 folds keyed by protein, so a decoy is never scored by a model that saw
   its source target, whatever the decoy strategy). A fold with too few positives (910 per fold)
   or a constant score is degenerate; the score then stays at the previous round, or is left out
   when the first round is degenerate. Percolator rescores
   this PIN (results `<stem>.precursor.percolator.*`). Its results replace the pass-1 results only
   when pass 2 has at least as many targets as pass 1 has precursors at q 0.01, Percolator's
   training is not degenerate, and it reaches at least as many target precursors at q 0.01 as
   pass 1; otherwise pass 1 is kept and the log says why. With one row per precursor,
   Percolator's q is the precursor-level q.
3. **RT-aware candidate cut.** Under `--dia` the fragment-index cut (best 100 forms per scan and
   charge) ranks by votes minus a squared RT-agreement term. The RT map and its spread are fitted
   per run on a 2 % subsample searched first. With fewer than 50 anchors (for example a model that
   predicts RT poorly on the chemistry) the cut keeps the plain vote rank and logs it. The pool
   re-rank uses the same term.

A single run does all of this in one `andes` call and writes the pass-2 table next to the PIN
(`<pin>.dia_pass2.parquet`, about 3.5 million rows on an Astral run).

**Study mode** (two or more runs of one experiment) adds evidence across runs. Three commands, in
this order:

```bash
# 1. per run (any machine): search, store the run's PIN, pass-2 table and nominees in q/dia_pass2/
andes --spectrum a.mzML --database db.fasta --dia --predict rt,ms2 --rescore \
      --output-pin a.pin --quant-dir q/
andes --spectrum b.mzML --database db.fasta --dia --predict rt,ms2 --rescore \
      --output-pin b.pin --quant-dir q/
# 2. per run, after every search is done: transfer candidates from the other runs, re-run pass 2
andes quant extract  --quant-dir q/ --run a
andes quant extract  --quant-dir q/ --run b
# 3. once: cross-run columns, learned score, rescoring, precursor q, protein groups
andes quant finalize --quant-dir q/ -o experiment --database db.fasta [--seed 42]
```

`--dia --quant-dir` takes one input per process. Step 1 does not write the precursor PIN or the
final results; it stores what finalize needs. Step 2 gives each run every (peptide string, charge,
target or decoy) key that another run nominated and this run did not, from the run with the highest
`dia_llr`, re-reads the run's spectra and scores those transferred nominees like its own. Transferred
rows carry `xfer` 1 and `dia_llr` −50 (a flag); they are left out of the RT calibration, the chance
rates and the joint-model fits, so the run's own nominees alone set the null. A transferred
nominee's predicted RT is its raw andes-rt prediction through the receiving run's own calibration.
Targets and decoys follow one rule, and a decoy key only matches the same decoy. Step 2 is
optional: without it, finalize uses the runs' own nominees only. Run it for every run or for none;
finalize checks that the tables belong to the study's runs and were built from the runs' current
inputs (a run searched and stored again after step 2 makes every transfer table stale, and
finalize names the run).

Finalize compares the runs' Percolator engine and arguments (not the storage budget or the spill
directory, which do not change results) and spills into its own `--temp-dir`, or the directory of
the output base.

Finalize adds three cross-run columns to every precursor, from the other runs' tables: `xr_max`
(largest `p2_llr` of the same key in another run), `xr_n` (other runs where it is detected) and
`xr_rtd` (smallest unaligned |RT difference|, capped). Per run it then writes the precursor PIN,
rescores it with the native Percolator engine, applies the precursor-level q and infers protein
groups across all runs. `--seed` seeds the learned score and the rescoring (default 42). The study
needs `--database` for the protein groups and does not accept `--output-parquet`.

**What the reported q means.** It is a precursor-level target-decoy q, `(D + 1) / T` over
precursors, one row per precursor. With transfer, the q is class-wise: one competition among the
run's own nominees and one among its transferred nominees. A user who filters at q ≤ 0.01 then gets
about 1 % false precursors in each class. Under one pooled competition the transferred targets
measured 2.2–2.7 % entrapment-estimated FDP at q 0.01 while the total stayed near 1 %, so the pooled count is only
logged. The class-wise q costs about 300–580 precursors per run against the pooled one. On the
PB-Astral-full benchmark the own class measured 1.04–1.06 % entrapment-estimated FDP at q 0.01 and the transferred
class 0.90–1.28 %
([numbers and limits](docs/benchmarks/dia/pb_full/README.md#full-stack-pass-2-learned-score-study-mode-and-transfer)).

**Files.** All new tables are versioned Parquet with the schema name and version in the file
metadata. Pass-2 schema 2.0 adds pass-2 evidence features and the study metadata that finalize
needs, nominee schema 2.0 adds `xfer` and 3.0 `pred_k0`; this andes refuses pass-2 tables of
schema 1.x and nominee tables of schema 1.x or 2.x when it opens them. A study searched with an older andes, even one whose runs all share one
1.x version, cannot be finalized: search every run again with `--dia --quant-dir`, then run
`andes quant extract` again for every run if the study uses transfer.

| File | Schema | Content |
|---|---|---|
| `<pin>.dia_pass2.parquet` (single run) | `andes.dia_pass2.schema` 2.0 | One row per nominated precursor, targets and decoys, with the `p2_*` and `dia_jf_*` columns and the row's quantities in its run: `quant_frag` (summed intensity, over the quantity window (Quantities below), of the 6 most intense predicted fragments, each above its background), `quant_ms1` (monoisotopic and M+1 MS1 traces over the same span) and `quant_n_frag` (fragments summed); a quantity is null when the elution window is not contained in the traced cycles or has no signal, never 0. Target rows with a quantity window also carry one list entry per top predicted ion (12, most intense first): `quant_ion_area` (area above background over the window), `quant_ion_background` (background per cycle) and `quant_ion_corr` (correlation of the ion's trace with the other ions' summed trace over the apex ± 2 widths), `quant_ion_mz` (m/z, Th), `quant_ion_pred` (predicted intensity) and `quant_ion_own` (share of the ion's area explained by the row in its window's mixture, at most 1; NaN without a fit); other rows have empty lists. Rows with a quantity window also carry its place: `quant_window` (the run's isolation window index), `quant_rt_lo` and `quant_rt_hi` (first and last retention time of the window, minutes; null without one). The quantities are not PIN features |
| `<quant-dir>/dia_pass2/<stem>.pin`, `<stem>.parquet` | pass-1 PIN, `andes.dia_pass2.schema` 2.0 | A study run's pass-1 PIN and pass-2 table, with the run's rescoring settings, the precursors that passed its search and its fragment tolerance in the metadata |
| `<quant-dir>/dia_pass2/nominees/<stem>.parquet` | `andes.dia_nominees.schema` 3.0 | The run's nominees (precursor, predicted RT, raw andes-rt prediction and missing flag, nominating scan RT, `dia_llr`, top predicted fragments, mobility centre of the window, `xfer` for a row added without a nominating scan such as a charge sibling, predicted 1/K0 `pred_k0`, NaN without `--predict im`), with the run's andes-rt calibration, `--dia-mobility-slices` and whether 1/K0 was predicted in the metadata |
| `<quant-dir>/dia_pass2/xfer/<stem>.parquet` | `andes.dia_pass2.schema` 2.0 | The pass-2 table over own and transferred nominees, target quantity windows moved to their anchor (Quantities below); column `xfer` is 1 for a transferred row |
| `<base>.<stem>.pin` and the Percolator results beside it | PIN, Percolator output | Per run: the precursor PIN and its results with the precursor-level q |
| `<base>.pg.parquet` | protein groups | Protein groups over all runs (with `--database`) |
| `<base>.dia_quant.parquet` | `andes.dia_quant.schema` 1.0 | One row per run and target precursor at reported q ≤ `--quant-fdr` (default 0.01), own and transferred: `filename peptide charge proteins evidence_type q_value quantity quantity_frag quantity_ms1 quantity_normalized`. `evidence_type` is `identified` (the run's own nominee) or `transfer`; `peptide` is as in the precursor PIN; `quantity` is the fragment quantity (`quantity_frag`; the metadata key `andes.dia_quant.default` names the arm), `quantity_ms1` the MS1 quantity; `quantity_frag` sums, in every run, the 8 of the precursor's 12 top predicted ions with the highest median `quant_ion_corr` over its reported runs, ions that are mostly another reported precursor's signal last, each area scaled by its median mixture share (below); `quantity_normalized` divides `quantity` by the run's factor at the row's apex retention time (below), over the precursors quantified in every normalised run (a run sharing fewer than 20 with the others is left unscaled and logged). Missing quantities are null, never 0; precursors above the q threshold have no row and are not filled from other runs |

**Quantities.** Pass 2 measures every precursor's quantity in its run, and finalize writes the
rows at reported q ≤ `--quant-fdr` to `<base>.dia_quant.parquet` (table above).
- The window is the apex ± the run's learned peak width: the median half-maximum width of its
  confident targets' summed fragment traces, at least 2 cycles. The apex is the local maximum
  of the row's summed fragment trace, then moved, within that width, to the largest summed
  trace above background of the 8 fragments that co-elute best with the others, so that an
  interfered fragment does not pull the window off the peptide's elution.
- In `quant extract`, every target row also has an anchor: its retention time in the run
  expected from the study's other runs. Each run's pass-2 targets give their best-cycle RT
  (`p2_rtstar`); the runs are aligned on the confident ones (the alignment of match between
  runs), and the anchor is the median over the precursor's other runs of their RTs mapped onto
  the run. When the row's window does not hold its anchor, the window reached from the anchor's
  cycle replaces it if the mean co-elution correlation of its 8 best co-eluting ions is higher
  there. A run whose window sits on another peak than the study's other runs can so take the
  peak they measure.
- Each fragment's area is its intensity over the window less its background: its median over
  the cycles beyond one more learned width on each side, out to six widths from the apex.
- In a study, finalize chooses the fragments across the runs: of the precursor's 12 top
  predicted ions, the 8 whose traces co-elute best with the others (median correlation over the
  runs that report the precursor), the same 8 in every run. An ion that is mostly another
  reported precursor's signal is ranked after the others. In a run, an ion is shared when
  another reported precursor of the same isolation window, whose quantity window overlaps in
  retention time, has an ion within twice the fragment trace tolerance (the two extraction
  windows overlap). Its own share is the precursor's expected part of the area: each
  precursor's scale (area over predicted intensity of its unshared ions) times the ion's
  predicted intensity, the partner's weighted by the overlapping fraction of its window. The
  ion is ranked last when its median own share over the runs is below one half. Each chosen
  ion's area is then scaled by its median share over the runs in a mixture fitted in pass 2:
  per isolation window, the confident and transferred targets with a quantity window are
  fitted jointly to the raw peaks their ions meet (a Gaussian elution profile of the learned
  width at the window centre, times the predicted intensities, non-negative least squares),
  each other target alone; an ion's share is the part of its area the row's fit explains,
  at most 1 (1 without a fit). Finalize
  refuses a study whose runs' pass-2 tables have different schema versions and names the runs
  to rebuild. Tables of schema 1.x (written by an older andes) are refused when opened, also
  when every run of the study has them: search every run again with this andes (Files above).
  The fragment
  quantity is the default because it had the lower fold-change error and more precursors than
  the MS1 quantity on the ProteoBench DIA Astral module.
- Normalisation follows retention time: over the precursors quantified in every run, a run's
  log2 factor is the median deviation from the precursors' means in each of B equal-count
  retention-time bins, interpolated between bins. B is chosen from the data by two-fold
  cross-validation (candidates 1, 2, 3, 5, 8, 13, ..., while every bin holds at least 20
  precursors). The factors are then fitted again over the more stable half of those
  precursors: within each retention-time stratum, those whose deviation left by the first fit
  varies least over the runs. Precursors that change between conditions then no longer pull
  the factors away from the unchanged majority. The log names B, the precursors used and the
  range of each run's factor.
- On that module the study measures a median |ε| of 0.199 at 116k precursors (DIA-NN 2.5.0:
  0.207 at 104k); E. coli log2(A/B) measures −1.75 against −2. See
  [the benchmark](docs/benchmarks/dia/proteobench_astral/README.md).

**Resources.** Per Astral run (15 min gradient, 3.5 million nominees): the search with `--dia
--predict rt,ms2 --rescore --quant-dir` takes about 20 minutes and a peak of about 36 GB; the
extract step 9 minutes and 14 GB; finalize for three runs about 65 minutes and 23 GB. The learned
score is the largest single cost of finalize. The RT-aware cut adds about 20 % to the search time.
Plan memory for the search step by the 36 GB peak.

**Limits.**

- Measured on three replicate injections of one sample only. Cross-run columns and transfer across
  different samples, with RT drift, are not measured, and `xr_rtd` compares retention times
  unaligned.
- diaPASEF is untested with pass 2 and transfer. The mobility-aware window placement has a unit
  test only.
- The RT-aware cut needs a usable RT prediction. On chemistry that andes-rt predicts poorly it
  falls back to the vote rank.
- The fold key assumes a decoy protein's accession is its target's accession with a decoy prefix
  (true for every built-in decoy strategy) or a decoy suffix. Which one is read from the
  accessions.
- Study-mode memory grows with the number of runs times the union of their nominees: each
  extract step holds its run's own nominees plus every key nominated elsewhere, and finalize
  holds the cross-run keys of all runs (about 24 bytes a precursor per run).
- The transferred class of one benchmark run measured 1.28 % entrapment-estimated FDP at q 0.01 (about 3,000
  transferred precursors, noisy); the other two runs measured 0.90 and 0.94 %.

### Search strategy (`--strategy`)

`--strategy` takes a preset or a strategy YAML file; the `strategy:` key of `--config` takes the
same values, or the mapping inline. Leaving it out is `standard`. A strategy is a list of stages;
the presets are shorthands for stage lists.

| Value | Stages |
|---|---|
| `standard` | `main` |
| `advanced` | `tune`, `main`, `widen` semi (termini 1, min_length 6), `widen` tolerance (`precursor_tol: auto`); the sample keeps the semi stage when it adds PSMs, the tolerance stage runs whenever it is wider than the stage before, each stage is its own search, and the stages are combined per precursor (see *Parameter search*) |
| `open` | `open`: the open (mass-offset) search (see *Open search*) |
| a file | the stages it lists |

Stage kinds:

| Kind | Settings | What it runs |
|---|---|---|
| `tune` | none | the parameter grid (precursor tolerance, top-N, charge) on a sample of the first file; it sets the search stage that follows it, and compares the widen stages on the sample |
| `main` | none | the configured main search |
| `open` | none (the `--open-search-*` options) | the open (mass-offset) search, in place of `main`, or after `main` as its own stage (below) |
| `widen` | `name`, `digestion: {termini, min_length}` and/or `precursor_tol` (a tolerance or `auto`) | a search that widens the previous stage: its settings apply on top of the stages before it |
| `chemistry` | `config`: the tier file (optional) | the second pass over the confident proteins (below) |

A strategy file:

```yaml
strategy:
  stages:
    - tune             # optional, first
    - main             # or open: the search stage, first after tune
    - kind: widen
      name: semi
      digestion: {termini: 1, min_length: 6}
    - kind: widen
      name: tolerance
      precursor_tol: auto
    - kind: chemistry  # at most once
      config: chemistry.yaml
```

Widen stage names are part of file names: two widen stages with one name (the default names
included), an empty name and a name with `/`, `\` or `.` are errors.

**Widen stages and the combiner.** Each widen stage is its own search. The main stage runs as configured and writes the
`--output-pin`; each widen stage then searches the same input files into `<pin>.<name>.pin`
(the name defaults to `widen1`, `widen2`, ...), with no other output. Before any search, each
widen stage's digestion is checked against the decoys: a semi- or non-specific stage with
`--decoy-strategy mutate`, and a database written by `andes database` that was not checked for
the stage's digest (`--check-digest`), stop the run with an error that names the stage. `precursor_tol: auto` takes
the 99th percentile of |precursor error| of the PSMs the stages so far accept at 1 %, rounded
up to 5, 10, 20 or 50 ppm and never narrower than the main tolerance; the stage is skipped, with
the reason in the log, when that is not wider than the tolerance already searched. Every stage's
PIN is rescored on its own with the native rescorer: the main stage by its own run with
`--rescore`, whose result files stay as that run wrote them (q-values per run and search
rank), and the other stages with pooled q-values. The stages are combined on pooled q-values. A
stage whose search or rescoring fails
(no PSMs, too few decoys) is left out with a warning, and the run combines the others. The
stages are combined per precursor (a spectrum and its experimental mass, as the rescorer's
target-decoy competition counts them, so the co-isolated precursors of `--chimeric` are
separate): the row with the lowest q-value over all stages wins, targets and decoys together,
and a tie goes to the decoy; a winner that another stage explains with a different peptide
sequence at q ≤ 0.05 (I and L equal; a modification-only difference is not a conflict) is kept
and flagged as a conflict; the q-value is (decoys + 1) / targets over the winners, best first,
made monotone. Removing the conflicts instead was measured with entrapment seeds 1–3 on three
data sets (an ion-trap TMT plex, six high-resolution label-free runs, one phosphopeptide run): it
did not lower the entrapment FDP (kept minus removed: −0.12 to +0.02 points) and it lost 0.6–1.1 %
of the PSMs on the first, 17 % on the second and 5 % on the third, where two stages often name two
co-isolated peptides of one spectrum. The log
prints, per stage, the PSMs accepted at 1 % so far, what the stage adds over the previous stages
and over the main stage, and the conflicts. The combined PSMs are written to
`<pin>.strategy.tsv` (columns `PSMId`, `Stage`, `Label`, `Conflict`, `stage-q-value`, `q-value`,
`peptide`, `proteinIds`; targets and decoys, best first); filter it at `q-value` ≤ `--psm-fdr`. The
filtered PSM table, the protein groups and, with `--add-entrapment`, the entrapment estimates
(`<stem>.entrapment.parquet` and the combined summary) are of the combined PSMs; their `score` is
minus the rank in the combined order, and the entrapment ratio is that of the main stage's digest.
The filtered table then ends with a column `Stage`: a `PSMId` is unique only within its stage, so
join it to a stage's PIN by both. De novo candidates that name no protein of the database, and
their decoys, take no part in the protein groups.
The other outputs of the run (TSV, Parquet, quantification) come from the main stage alone. With a `tune`
stage, the widen stages are the two of the `advanced` preset and the sample decides which of
them run. When the sample keeps no widen stage, or cannot be scored, the run is the main stage
alone. Widen stages need `--output-pin`. A run with a `tune` stage writes the
strategy it chose to `<pin>.strategy.yaml` (below).

**An `open` stage after `main`.** Listed after `main` and after every widen stage,
`open` is searched last as its own stage into `<pin>.open.pin` with the `--open-search-*`
options, rescored like the other stages and combined per precursor with them. Its targets are
accepted at no less than their q-value within their mass-offset group (the groups of
`--open-search-fdr offset`, built from its targets accepted at `--psm-fdr`), so an offset group
needs its own decoys. An open-search PSM of the same sequence as another stage's PSM (an offset
that equals a modification of that stage) is a modification-only difference; one of another
sequence is a conflict; either way the lowest q-value wins. The combination runs with a warning: it is not checked by entrapment, and the open
stage is not searched with `--add-entrapment` (an error before the search).

**Measured.** Twelve TMT10 SPS-MS3 runs of PXD016999 (fraction 6 of six plexes on two
instruments) searched in one run with `--predict ms2,rt`, fully tryptic, min length 7, 10 ppm;
PSMs at q ≤ 0.01; entrapment FDP = 2 × entrapment PSMs / accepted PSMs with
`--add-entrapment` (seeds 1 to 3; seed 0 is the run without entrapment).

| Strategy | PSMs (no entrapment) | Entrapment FDP, seeds 1 / 2 / 3 | Wall time, 32 threads |
|---|---|---|---|
| `standard` (main stage alone) | 132,249 | 0.83 / 0.98 / 0.98 % | 3 min |
| main with semi-specific, min length 6, as one search | 146,763 | 1.04 / 1.04 / 1.14 % | 10 min |
| main, widen semi, widen 50 ppm, combined per precursor | 155,491 | 0.96 / 0.94 / 1.08 % | 23 min |

With the same flags, `advanced` chose the same settings on every entrapment seed (the main
stage at the configured 10 ppm, top-N 3 and charge 2 to 5; the semi stage and a 50 ppm tolerance
stage) and ran the combined row above: 155,491 PSMs, FDP 0.96 / 0.94 / 1.08 % (the combiner
applied to the rescored stages of those runs; with the conflicts removed, 153,811 PSMs at
1.01 / 1.06 / 1.08 %). The same stages merged into one search, with the semi stage at the main
minimum length (7 here) and the database, decoys and entrapment proteins of the semi-specific
digestion, gave 141,218 PSMs, FDP 1.03 / 0.98 / 1.02 %, in 11 minutes. With a minimum length of 6
the merged search reached
146,934 PSMs but 1.15 % FDP on seed 3: the 6-residue PSMs measured 4.4 % and the semi-specific
PSMs 2.8 %.

The same comparison on two more data sets, with the same search settings (10 ppm, fully tryptic,
min length 7, up to 3 variable modifications, reverse decoys, `--predict ms2,rt`, 32 threads;
PSMs at q ≤ 0.01; seed 0 without entrapment, FDP on seeds 1 / 2 / 3): six label-free Q Exactive
HF-X runs of a three-species mix (PXD028735) and one mouse liver phosphopeptide run (PXD007653,
Phospho STY).

| Data | Strategy | PSMs | Entrapment FDP | Wall time | Peak memory |
|---|---|---|---|---|---|
| label-free, 6 runs | `standard` | 442,932 | 1.07 / 1.10 / 0.95 % | 2.4–2.8 min | 7 GB |
| | one merged search | 491,618 | 1.13 / 1.11 / 1.06 % | 7–11 min | 17–30 GB |
| | `advanced` | 539,334 | 1.05 / 1.16 / 1.01 % | 17–26 min | 19–33 GB |
| phospho, 1 run | `standard` | 40,592 | 0.99 / 1.09 / 1.06 % | 0.6–0.9 min | 8–14 GB |
| | one merged search | 47,291 | 1.16 / 1.04 / 1.25 % | 16–21 min | 129–254 GB |
| | `advanced` | 49,881 | 0.91 / 0.93 / 1.02 % | 21–32 min | 130–254 GB |

The `advanced` rows are the combiner applied to the rescored stages of the runs. The "one merged
search" rows are the stages `advanced` kept, merged into the main search with the semi stage at
the main minimum length: a single search with no combiner. It passed on the TMT runs but not on
these two sets (1.11–1.13 % on the label-free runs, up to 1.25 % on the phospho run), so andes
does not offer it as a preset. The `tune` stage
chose the same settings on every seed of both sets (10 ppm, top-N 3, charge 2 to 5, the semi
stage and a 50 ppm tolerance stage). On the label-free runs `standard` itself is at 1.10 % on
seed 2. The semi-specific index of the phospho search (Phospho STY, 3 modifications) needs up to
254 GB with entrapment.

Within the combined `advanced` PSMs (seeds 1 to 3; measured when the combiner removed the
conflicts) the error rate differs by class, and the
decoys follow it: the decoy estimate (winning decoys / accepted targets) and the entrapment FDP
of the PSMs each stage won were 2.4–3.2 % and 2.3–2.8 % (main), 0.5 % and 0.5–0.6 % (semi),
1.4–2.4 % and 1.6–2.8 % (tolerance); of semi-specific PSMs 2.7 % and 2.9–3.1 %; of PSMs with
|precursor error| above 5 ppm 2.2–3.4 % and 2.1–4.0 %. The exception is the 6-residue PSMs (3 %
of the total), where the decoys estimate 2.6–3.0 % and the entrapment measures 3.5–4.6 %. The
PSMs the combination adds over the main stage alone (23,182–23,645 precursors) carry 4.5–4.8 %
entrapment FDP, and the main-stage PSMs it removes (2,880–3,047, mostly sequence conflicts)
carry 22–26 %: the total stays at 1.01–1.08 % because the added PSMs replace worse ones. The
PSMs gained over `standard` are thus well above 1 % false.

**Known limitations.** The decoys under-count the false 6-residue PSMs of the semi stage. The
targets of a semi-specific digest hold so many of the sequences of 6 residues that a decoy often
has no free order of its residues. Such a decoy changes a residue (see the decoy section), so
126,572 of the 126,573 tryptic decoy peptides of 6 residues of the human proteome count as decoys,
for 135,744 target peptides; without the changes 101,392 of 129,739 did. On four public files
(PXD054559 TMT, PXD053748 timsTOF, PXD001819 and PXD028735 label-free; `advanced`, entrapment
seeds 1 to 3, pooled), the entrapment FDP against the decoy estimate is:

| PSMs at 1 % combined FDR | Without the changes | With them |
|---|---|---|
| 6 residues | 7.89 % against 3.54 % | 6.92 % against 4.50 % |
| 7 residues | 4.96 % against 3.85 % | 4.24 % against 4.03 % |
| 8 or more residues | 0.66 % against 0.70 % | 0.66 % against 0.66 % |
| all | 1.18 % against 1.00 % | 1.08 % against 1.00 % |

The gap left at 6 residues is not fully explained. Part of it comes from the measurement: the
entrapment peptides take their orders first and the decoys have to avoid them too, so a search
with entrapment has fewer free decoys than one without. Per file and seed the total is
0.77–1.34 % (0.77–1.52 % without the changes), and above 1.2 % only on the TMT file, a single
run. A semi stage at the main minimum length (7) was measured instead and not adopted: it lost
1.1–3.1 % of the PSMs and raised the phospho run to 1.12 %.

Any combination of stages is accepted. The errors are: `tune` not first; a search stage (`main`
or `open`) that does not come first after `tune`; `tune`, `main`, `open` or `chemistry` listed
twice; an unknown key or kind; and with `--dia`, `--glyco` or
`--xl`, any stage besides `main`. A combination that is not validated runs with one warning that
names the risk: `open` with `chemistry` (the chemistry pass anchors on open-search PSMs and its
rows share the PIN with them, with no rule that equates a mass offset with a modification; its
Pass 2 is a closed search at `--precursor-tol` and the closed isotope range, as after `main`), and
widen stages run as their own searches with `chemistry` (the chemistry pass runs inside the main
stage and its rows enter the combiner with the main stage's q-values), and an `open` stage after
`main`. `tune` with `open` is the open search with the parameter grid and runs without a warning.
Not executed in this release, and stopped with an error: widen stages with an `open` search
stage, widen stages after `tune` other than the two of the `advanced` preset, and an `open` stage
after `main` before a widen stage.

**Commands.**

- `andes strategy show <preset|file>` prints the stages of a preset or file.
- `andes strategy suggest -o strategy.yaml -- <search options>` runs the `tune` stage of the
  given `--strategy` (`advanced` when it has none) on its sample of the first spectrum file and
  writes the strategy file it chose, without searching the run: the main stage's
  `precursor_tol`, `charge` and `top_n` under `search:`, and the stages under `strategy:`, each
  widen stage with what differs from the main stage and
  the sample line (PSMs on the sample, PSMs added over the kept set, kept or not and why); a
  stage the sample did not keep is a comment. `andes --config strategy.yaml --spectrum ...`
  searches with these settings and stages, one decision for every run of a study. A run with a
  `tune` stage writes the same file to `<pin>.strategy.yaml`.
- `andes strategy explain <pin>.strategy.tsv [--psm-fdr Q]` prints, per stage, the target and
  decoy PSMs it won at a combined q-value ≤ Q and its share. The table opens with a
  `#psm-fdr` line holding the run's cutoff; Q defaults to it and may not be looser, because the
  combined q-values of the open stage hold only up to it, then the strategy
  file the run chose when there is one next to the table.

#### Chemistry stage — secondary chemistry cascade

A second pass over confident proteins, on the spectra pass 1 missed, with a **fixed tier**:
oxidation on M/P/K, deamidation on N/Q, the two pyro-Glu losses and protein N-terminal acetyl,
at most two per peptide. It does **not** discover modifications; for that use `--strategy open`.
The stage's `config` is a YAML tier file: the mod set, max variable mods, the high-res-only gate
and `entrapment: true` (one shuffled entrapment anchor per Pass-2 anchor, to count Pass-2 false
discoveries; diagnostic only).

**FDR for refined PSMs.** Pass-2 rows (`IsRefinement = 1`) share the PIN. Under one merged 1%
threshold they measured **~2.8% FDP** on Astral; thresholded on their own, 0.8–1.1%. Threshold
them separately when you need 1% on modified PSMs.

### Open search — mass-offset discovery (experimental)

`--strategy open` scores every database base peptide and declared variable-modification form
(fixed mods folded in) whose neutral mass lies within `--open-search-delta` of the observed
precursor, and reports the offset `observed_neutral − peptide_mass` (the modification mass:
positive when the modification adds mass). A declared modification that matches without a
residual offset is scored as its modification form; any remaining offset is localised to a
residue from the shifted-fragment evidence below, as a heuristic (see the output table).

The precursor window is wide (hundreds of Da), so per-spectrum enumeration is infeasible
(~2,000 base peptides per Da on a mammalian database). The search therefore indexes
the spectra instead of the database: their peaks are sorted by m/z, and every declared peptide
form (fixed modifications folded in and variable modifications enumerated) is generated once,
its b/y ions are looked up among the peaks of the spectra whose open precursor window holds its
mass, and it is dropped. Each spectrum keeps the `--open-search-top-k` best-voting forms. The
memory follows the spectra (at most 256 MiB of indexed peaks at a time; more spectra take
further passes over the database) and not the database or its variable modifications.

**Shifted-ion shortlist.** For a singly charged b/y pair, `b + y = peptide + 2 H+`, so an
observed fragment of a peptide that carries an offset has its complement at the **unmodified**
peptide's own ion. The shortlist votes on both the peaks and their complements, which reaches
modified peptides whose ladder is shifted and that the regular vote alone can miss (Yu et al.,
*Nat. Commun.* 2020). On the substitution benchmark the shifted shortlist recovers **48.3%** of
the truth cases with the correct offset, and 90.1% of the called sites are the substituted
residue. The regular-only arm was measured during development on the pre-review code; both arms
are in the substitution report.

**Localization-aware scoring.** A candidate is a peptide form (the peptide with its fixed and
declared variable modifications) without the offset, so its plain score sees
only the b/y ions that do not carry the offset. For every shortlisted candidate with a non-zero
offset the search tries each isotope offset (`0..=2`) and each residue: it localises the offset
by the b/y ions within the run's fragment tolerance (the one of the PIN features: measured, from
`--fragment-tol-ppm` or `--fragment-tol-da`, or 0.5 Da for ion-trap MS2), rebuilds the peptide with that mass on the winning residue, re-scores it, and keeps the best
(offset, residue) and the better of the plain and shifted scores. All per-PSM features are then
computed on the shifted form, and the winning isotope offset is reported in `isotope_error` and
subtracted from `DeltaMass`. This is the localization-aware open search of Yu et al., *Nat.
Commun.* 2020. Localisation itself is cheap (binary search into the sorted peak list).

| Flag | Type | Default | Description |
|---|---|---|---|
| `--strategy open` | preset | *(standard)* | Run the mass-offset search. Requires the fragment-ion index (refused with `--fragment-index off`). |
| `--open-search-delta` | Da, `MIN..MAX` | `-100..300` | Accepted offset window; must contain 0 and be at most 2000 Da wide. |
| `--open-search-top-k` | integer | `100` | Peptide forms scored per spectrum, best fragment votes first; several forms of one peptide take several places. |

**Offset-grouped FDR.** `--open-search-fdr offset` conditions the q-value on the offset. The
groups are the mass-offset report's: the accepted targets (q ≤ the PSM FDR) are calibrated per run
and split into peaks with the same precision, gap and valley rules; every target and decoy is then
assigned to its nearest peak within one precision, and the rest share an "outside every peak"
group. Each group is re-estimated by its own target-decoy competition, and a PSM keeps
`max(global q, group q)`. A group with fewer than 20 decoys is not estimated: it keeps the global
q and the log names it `global q`. A PIN whose offsets cannot be read stops the run with an error
that names it. The correction needs the in-process rescorer (`--rescore`).
On the peptide-level entrapment benchmark the offset
stratum moves from 1.27% to 0.72% entrapment-estimated FDP while the zero-offset stratum stays at 0.23%, at the
cost of 6.1% of the accepted PSMs; the default remains `global`.

**Mass-offset report.** With `--rescore`, an open search also writes
two versioned Parquet tables, and prints the ten largest peaks:
- `<stem>.open_offsets.parquet` (schema key `andes.open_offsets.schema`);
- `<stem>.open_psms.parquet` (schema key `andes.open_psms.schema`).

Both carry the run's calibration in their metadata: `andes.open_offsets.ppm_shift`,
`andes.open_offsets.precision_da` and `andes.open_offsets.refined_precision_da`.

**Summary for an open search.** The end-of-run identification summary and `<stem>.statistics.log`
replace two parts that make no sense for an open search: the variable-modification breakdown
(every PSM would read as unmodified) and the raw precursor mass error (every offset would count as
an error). In their place is an open-search section:

- the calibration and both precisions;
- how the identified PSMs split: unmodified at zero offset, explained offset, isotope pick with no
  modification, unexplained offset, and outside every peak;
- the number of peaks, and how many have at least 20 PSMs;
- the PSMs per modification, with isotope picks counted with their modification;
- the ten largest peaks, with their decoys, residues and top explanation.

The run summary gives the precursor tolerance as the offset window.

- **Calibration.** Precursor calibration is off in open search, so the offsets carry the
  instrument's mass error, which scales with peptide mass. The report measures it as the median
  ppm error of the accepted PSMs within 0.02 Da of zero offset whose offset was measured on the
  precursor (when there are at least 20). It subtracts that error,
  `delta − ppm × 10⁻⁶ × (CalcMass + delta)`, from every offset measured on the precursor, for targets
  and decoys alike.
  - With several input files, each run (the PIN's `FileName`) is calibrated on its own zero-offset
    PSMs before the runs are pooled. A run with fewer than 20 such PSMs uses the pooled shift.
  - An offset that localisation refined from the fragment ions keeps its value. The fragments are
    already recentred. The refinement runs only when the fragment matching window, the run's
    fragment tolerance or 20 ppm of the peptide mass when that is wider, is at most 0.1 Da (the
    largest correction it may apply); with low-resolution ion-trap MS2 (about 0.5 Da) the offset
    measured on the precursor is kept.
  - The PIN marks such a row by a `DeltaMass` that differs from
    `ExpMass − isotope_error × 1.003355 − CalcMass` by more than 0.0005 Da.
- **Peaks.** The calibrated offsets of the accepted target PSMs are grouped into peaks.
  - The precision is 1.4826 × MAD of the calibrated offsets within 0.02 Da of zero, at least
    0.0005 Da, or 0.002 Da when fewer than 20 PSMs are near zero.
  - A gap wider than four precisions starts a new group.
  - Inside a group, a Gaussian density with that precision as bandwidth is split at every valley
    lower than half the smaller of its two neighbouring maxima. This separates neighbours such as
    deamidation (+0.984) and an isotope pick (+1.003).
  - A peak needs at least two PSMs.
- **Columns per peak.** `<stem>.open_offsets.parquet` has one row per peak:
  `peak`, `mass_shift`, `width_da`, `psms`, `peptides`, `decoys`, `decoy_ratio`, `residues`, and
  `explanation_k` / `mass_k` / `posterior_k` for k = 1..3. Each peak's:
  - median offset (`mass_shift`) and width (`width_da`);
  - PSM and peptide counts;
  - its localised residues (`residues`, the three most frequent with counts);
  - `decoys`: the decoy PSMs at or above the lowest accepted target score whose calibrated offsets
    fall in the peak's window. The window is the peak's range widened by one precision on each side,
    and cut at the midpoint to a neighbouring peak, so each decoy counts in at most one peak.
    `decoys / psms` is a per-peak FDR estimate, independent of the run-wide q-value.
- **Explanations.** A peak no wider than twice the expected spread is treated as one species. The
  expected spread is the refined spread when at least half of its PSMs are refined, otherwise the
  precision.
  - Its candidates are scored on the peak's median, with a Gaussian whose spread is
    √(width² / n + expected²). The spread is the standard error of the centre plus the measurement
    precision.
  - A peak that sits consistently off every candidate is therefore called "unexplained".
  - Its PSMs all take the peak's top explanation.
- **Wider peaks.** A wider peak can hold several species, such as deamidation and an isotope pick.
  It is fitted as a mixture of the candidates:
  - Every candidate keeps its fixed mass.
  - A PSM's likelihood under a candidate is a Gaussian of its calibrated offset, with the precision
    or the refined spread, × its site support.
  - EM estimates each candidate's share of the peak's PSMs. It starts from the priors and adds them
    as a Dirichlet pseudo-count of one PSM.
  - Each PSM takes the candidate with its highest responsibility.
- **Reported explanations.** A peak lists its three largest posteriors or shares as
  `explanation_k` / `posterior_k`.
  - The candidates:
    - no modification;
    - an isotope error of ±1 or ±2;
    - every Unimod entry, alone or with one isotope step;
    - pairs of the Unimod entries that are the top explanation of another peak of the same run with
      a share ≥ 0.5,
      counting only peaks with at least 20 PSMs and decoys ≤ 1 % of their PSMs;
    - "unexplained", a flat density over the offset range.
  - The terms of the likelihood and the priors:
    - The priors are 1 for no modification or for a Unimod entry with at least one common
      specificity (`hidden` 0 in Unimod), 0.1 for an entry whose specificities are all rare or
      that Unimod classifies only as an isotopic label (a label-free run carries no labels),
      0.2 for an isotope error, and 0.05 for "unexplained".
    - An entry plus an isotope step takes the entry's prior × 0.1.
    - A pair takes 0.05 × the two entries' priors.
    - The Gaussian's spread depends on how the PSM's offset was measured. For an offset measured
      on the precursor it is the precision. For one refined from the fragment ions it is the median
      width of the peaks with at least 20 PSMs of which at least half are refined, and never less than the
      precision.
    - Site support for a Unimod entry is (k + 0.5) / (n + 1) over the n localised PSMs (one PSM in
      the mixture). Each localised PSM adds 1 to k when its residue, or peptide terminus, matches
      a common specificity of the entry, and 0.1 when it matches only a rare one.
    - A specificity matches on its site and its Unimod position together. An `Any N-term` or
      `Protein N-term` specificity needs the residue at the peptide N-terminus, and a C-term one at
      the C-terminus. Gln→pyro-Glu therefore supports a Q at position 1, but not a Q inside the
      peptide.
    - The hypotheses without a site (no modification, isotope errors, "unexplained") and entries
      with no listed site take a neutral 0.5. The support is 1 when no PSM is localised. A PSM on
      the right residue then favours the entry, and one on a wrong residue counts against it.
  - Entries with the same mass and sites tie, and are reported as ties.
- **Per-PSM file.** `<stem>.open_psms.parquet` has one row per accepted PSM: `psm_id`,
  `delta_mass` (calibrated), `peak` (null outside every peak), `residue`, and `explanation` /
  `posterior`.
  - In a single-species peak, the explanation is the peak's top explanation.
  - In a mixed peak, it is the candidate with the PSM's highest responsibility.

Fixed behaviour in this mode: the isotope range is set internally to **0..=2** (an isotope step
is indistinguishable from a ~1 Da offset, so the search tries each offset and keeps the one whose
shifted fragments fit; an explicit `--isotope-error` is refused). `--precursor-mono auto` is
active, and the reported offset is measured from the **monoisotopic** precursor, so an M+1 pick
does not read as a +1.003 Da modification. `--precursor-tol` is ignored (the delta window defines
the tolerance); precursor calibration is off; `--glyco`, `--chimeric`, `--label` and `--tmt` are
refused.

**Output.** The TSV gains four columns in this mode:

| Column | Meaning |
|---|---|
| `DeltaMass` | Modification mass in Da, isotope-corrected `observed − peptide`; positive when the modification adds mass (oxidation reads `+15.9949`). |
| `OpenSite` | 1-based residue carrying the offset; `0` when the spectrum does not pin it to one residue. |
| `OpenLocScore` | Share of the spectrum's total peak intensity explained by the winning site's b/y ions (0–1). |
| `OpenLocMargin` | `(best − second) / best` over the candidate residues; `≥ 0.02` is needed to call a site. |

The localisation shifts one residue at a time and sums the intensity of the matched b/y ions
(charges 1–2); it is a **heuristic**, not a probability: an adjacent residue matches every ion
except the two that bracket the offset, so on a short peptide the margin between neighbouring
positions is small by construction. N- and C-terminal modifications cannot be separated from a
modification on the terminal residue by b/y ions alone, and the site is reported on the residue.

The PIN appends five features in this mode — `DeltaMass` and `AbsDeltaMass` (neutral Da; the
leading `dm`/`absdm` are m/z-space), `OpenSite`, `OpenLocScore`, `OpenLocMargin` — so a rescorer
sees the offset in the unit it is defined in. Every other run's PIN header is unchanged.

Percolator's q-values are not calibrated for a wide offset window (random mass matches inflate
the target set), so treat the output as a **candidate list** and measure the error with
entrapment or a delta-mass-conditioned FDR before reporting identifications. See
[`docs/benchmarks/open_search/`](docs/benchmarks/open_search/README.md) for a measured example
on a mouse-liver fraction.

### Rescoring & FDR filtering

andes **does not compute FDR itself**; these flags run a rescorer in-process. Leave them off
when a pipeline (e.g. quantms) owns rescoring. `--psm-fdr`/`--pep` alone are ignored with a warning.

Three FDR flags are shown by `andes -h`: `--psm-fdr` (identification, PSM level), `--protein-fdr`
(protein groups) and `--quant-fdr` (quantification: the values measured without their own
identification). The advanced ones, shown by `andes --help` under *Advanced FDR*, inherit a main
flag when unset:

| Advanced flag | Inherits | Controls |
|---|---|---|
| `--proteoform-fdr` | `--psm-fdr`, at least 0.05 | proteoform (variant-class) claims |
| `--mbr-donor-fdr` | `--psm-fdr` | precursor-level entry gate of the match-between-runs library |
| `--quant-transfer-fdr` | `--quant-fdr` | match-between-runs transfers (`--lfq`, `--tmt`, `--label`, `--glyco --lfq`, `--xl --lfq`) |
| `--quant-channel-fdr` | `--quant-fdr` | `--label` channels matched without an identification |

When neither `--quant-fdr` nor the advanced flag is given, the `--label` channels and transfers, the
`lfq.parquet` `accepted` flag and the `--glyco --lfq --mbr` and `--xl --lfq --mbr` transfers use
0.05, not 0.01: their q-values come from one target/decoy competition per run (or, for `--xl`,
per SDRF sample) with few decoys, too coarse for 0.01. They inherit `--quant-fdr` once they are
finer.

| Flag | Type | Default | Description |
|---|---|---|---|
| `--rescore` | flag | *(off)* | Rescore with Percolator and write rescored, filtered output. Every Percolator pass (the main run, the per-run q-values, the PEP repair and the scores of every PIN row) runs in process with the native rescoring engine (crate `rescore`), which implements the Percolator algorithm (Käll et al., Nat. Methods 2007, [doi:10.1038/nmeth1113](https://doi.org/10.1038/nmeth1113)) and tracks upstream Percolator master (commit a9783ee8, github.com/percolator/percolator, Apache-2.0), and writes result files in Percolator's format; no Percolator binary or Docker is needed. Percolator runs with target-decoy competition (`-Y`: the best PSM of each spectrum competes, and q-values come from the winners), as every andes benchmark was measured, and with `--num-threads` set to `--threads`: about twice as fast as its default of three threads on a 16-core node, with identical output. With `--xl` the same engine rescores the cross-link matches by link class (§Crosslinkers, rescoring). `--rescore-memory-gb` (config `rescoring.memory_gb`) fixes the engine's storage budget in GB. Without it each pass sizes the budget to its PIN: what the PSMs need to stay in memory (feature and text stores, the normalised training rows and a few SVM fits at once), but at most 16 GB and at most the memory free to the process when rescoring starts (the cgroup limit less what everything in the cgroup holds, file pages the kernel can drop not counted, when the job has one, or `MemAvailable`, whichever is lower, less a margin of 10 % and at least 1 GB); a PIN spills only when it needs more than that, and the log says which budget was chosen and why. A larger budget makes large PINs faster (the cap keeps the footprint low); set it with `--rescore-memory-gb`. The budget is a storage budget, not a cap on process memory: PIN features, PSM texts, the normalised training rows and the score buffers of the grid, the direction check and PIN reading are sized from it, and each spills to `--temp-dir` when the budget left would not cover it (the PIN feature and text stores already once they would take more than half of it), so spilling can start before the budget is used up. Per-PSM metadata (label, file, scan, mass and text offset, about 160 bytes a PSM) is charged to the budget while it lasts but never spills, and the read and spill buffers (a few MiB) stay outside it. Outputs are byte-identical whatever the budget. `andes rescore --temp-dir DIR <Percolator arguments> <PIN>` runs the same engine on a PIN with Percolator's command line (`--rescore-memory-gb` and the automatic budget as above). |
| `--psm-fdr` | fraction | `0.01` | Identification FDR at PSM level: q-value threshold applied by a rescoring run (filtered TSV, quantification targets, `--mbr` donors), and the confident anchors of the chemistry stage. With UniProt isoform, variant or chain entries, a PSM must also pass it within its class (§1a, provenance). |
| `--proteoform-fdr` | fraction | max(`--psm-fdr`, 0.05) | *(advanced)* q-value threshold for proteoform claims: variant-class PSMs (every protein a UniProt variant entry) in the filtered TSV, the proteoform table and quantification; every other PSM keeps `--psm-fdr`. |
| `--protein-fdr` | fraction | *(off)* | Protein-group q-value cutoff: the filtered TSV keeps only PSMs whose peptide counts for a group at or below it, and the proteoform table only families of such groups. `<stem>.protein_groups.tsv` is written either way ([protein groups](#protein-groups-and-protein-fdr)). With `--mbr --output-parquet`, the QPX pg and feature views keep the groups at or below it, 0.01 unless given. |
| `--pep` | fraction | *(off)* | *(advanced)* PEP threshold, ANDed with `--psm-fdr` (also for quantification targets and `--mbr` donors). |
| `--keep-pin` | bool | `true` | *(advanced)* With `--rescore` and no `--output-pin`: `true` writes the PIN (and Percolator's result files) as `<base>.pin`, where `<base>` is `--output-tsv`, else `--output-parquet`, else `./andes`; `false` uses a temporary PIN in `--temp-dir`, deleted at exit. An explicit `--output-pin` is always kept. |
| `--predict` | list | `rt` | Predicted properties whose features are added to the PIN (§3a, predicted features): `rt` (retention time), `ms2` (fragment intensities), `im` (ion mobility from the collision cross section; DIA only), comma-separated, or `none`. `--predictor` chooses the model of each. They are Percolator features; andes computes no FDR from them. With `--xl` and an MS-cleavable linker, `ms2` with the andes model adds four columns to `<base>.xl.pin`: the spectral angle of each peptide's fragments that do not carry the link against the andes-ms2 prediction of the linear peptide (at charge 2, or 3 from a precursor charge of 5), its minimum over the two peptides, and `ms2_missing` for a CSM without a prediction (a peptide the model cannot encode, or a non-cleavable linker's CSM in a search that also has a cleavable one). A search with only non-cleavable linkers gets no columns: a partner that is in the spectrum but not linked has a genuine intensity pattern, and the decoys cannot model it. `andes cohort xl-fdr` gives the runs without the columns the missing encoding when other runs of the cohort have them. |
| `--predictor` | list | *(andes for every property)* | Model of each `--predict` property, `PROP=MODEL`, comma-separated: `rt=andes` (bundled andes-rt), `rt=peptdeep` (AlphaPeptDeep), `rt=deeplc` (DeepLC), `ms2=andes` (bundled andes-ms2), `ms2=peptdeep`, `im=andes` (bundled andes-ccs), `im=peptdeep` (AlphaPeptDeep CCS). One model per property, and each property must be in `--predict`. |
| `--predictor-models` | dir | *(none)* | Directory with the exported AlphaPeptDeep (`peptdeep_mods.json`, `peptdeep_{ms2,rt,ccs}_dynamic.{json,onnx}`) and DeepLC (`deeplc_rt.{json,onnx}`) models that the `peptdeep` and `deeplc` models of `--predictor` load. A requested model that is missing stops the run before the search. |
| `--predictor-backend` | `tract`\|`ort` | `tract` | *(advanced)* ONNX engine for those models: tract (pure Rust, built in) or ONNX Runtime (a build with `--features ort`; the runtime library is found through `ORT_DYLIB_PATH`). |
| `--predictor-nce` / `--predictor-instrument` | — | auto | *(advanced)* Collision energy and instrument given to the MS2 model (andes-ms2 and AlphaPeptDeep). andes-ms2 takes the NCE from the run (HCD outside a TOF; CID outside a TOF only when the file gives a normalized energy: mzML `MS:1000138`, a Thermo scan filter, or a Thermo .raw file) or leaves it unknown, the activation (`HCD-FTMS`, `HCD-ITMS`, `CID-ITMS`...) from the activation and analyser of the run, and an instrument family from the analyzer (Q Exactive; Astral runs use the Exploris family, as the training spectra hold no Astral run; unknown otherwise). AlphaPeptDeep defaults to NCE 28 on Q Exactive, 30 otherwise, and the instrument from the resolved one (Q Exactive → `QE`, timsTOF → `timsTOF`, TOF → `SciexTOF`, otherwise `Lumos`). |
| `--predictor-batch` | int | `256` | *(advanced)* Peptides per predictor batch. |

**Per-run q-values (PINs of several runs).** When the PIN has more than one `FileName`, the `q-value`
column of Percolator's result files (and of the in-process result) is the **per-run** q-value, and
the `PSM list at 1 %` of every output is the per-run 1 %. After the pooled run, andes takes the
pooled result rows of each run (the winners of the pooled target-decoy competition, each spectrum's
best PSM within its run) with their pooled scores, and gives them Percolator's target-decoy q-values
((decoys + 1) / targets at or above the score, made monotone) within that run. Every score is the
held-out score of the pooled cross-validation, so no PSM is scored by a model trained on it; scores
and PEP stay those of the pooled run, and the pooled q-value is kept in a `pooled-q-value` column
before `proteinIds` (readers take columns by header name).

**PSMs the search did not rank first.** `--top-n` rows of a precursor compete in Percolator, and the row
it keeps need not be the one the search ranked first. These PSMs are few and more often wrong than the
others, which one common q-value hides, so they get their own q-values: the target-decoy q-values above are
computed within each run for the PSMs ranked first among the rows of their spectrum and `ExpMass`, and apart
for those ranked lower [cite:efron2008_separate_classes]. This holds for a single run too, whose result files
then also have the `pooled-q-value` column. The rank is the search's, known before the rescoring, and targets
and decoys are split alike. A run with fewer than 100 lower-ranked targets accepts none of them at 1 %. PEP
stays that of the common model. Only a search with `--rescore` does this, and not with `--dia` or `--glyco`,
whose q-values are per precursor or per run. `andes rescore` (so also PINs rescored together for a study), the
later stages of `--strategy` and the combined `<pin>.strategy.tsv` keep one estimate for PSMs of all ranks, and
their lower-ranked PSMs can hold more errors than the q-value says.

**Precursor charge in the result files.** When the PIN carries one-hot charge columns
(`charge2`, `charge3`, ... as andes writes them), the result files (`*.target.psms.txt`,
`*.decoy.psms.txt`, also from `andes rescore`) have a `charge` column right after `filename`
(or after `PSMId` without one): the `N` of the row's `chargeN` column set to 1. A PIN without
such columns gives result files without it. The `PSMId` is the PIN `SpecId`,
`<run>/<title>_<scan>_<rank>`, with `_<row>` appended when the spectrum gave more than one row;
it holds no charge.

- The decoy count starts at one, as in the pooled run: a run without decoy rows gets `q-value` 1 / (its targets), and a run of one target (the near-empty blank run) gets 1.
- Result files that cannot be read or rewritten keep the pooled q-values, with a warning; the search goes on.
  A PIN without a `FileName` column, or with one run whose kept PSMs were all ranked first, is untouched
  (byte-identical result files).
- Quantification: the PSMs that identify a precursor in a run (`psm_q_value` in `*.tmt.parquet`
  and `*.lfq.parquet`, donors of the match-between-runs library) are those with a per-run q-value at or below the cut. The library's
  `donor_psm_q` (the best donor PSM's) is the **pooled** q-value of that PSM, so that a minimum over a precursor's runs is
  comparable; it equals the per-run one when the result files have no `pooled-q-value` column.

### Protein groups and protein FDR

Every rescored run writes `<stem>.protein_groups.tsv`, independent of quantification. Inference
works on protein families: a canonical entry with its isoform, variant and chain entries is one
family (with a FASTA database, each entry is its own family), so alternative entries never split
a protein's evidence. Targets and decoys are treated alike:
1. every peptide gets the best rescored score among its PSMs;
2. families with the same peptides form one group;
3. a group whose peptides are a strict subset of another group's is subsumed: listed in that
   group's `subsumed` column, not scored;
4. peptides still shared between groups are assigned by score-ordered set cover
   [cite:zhang2007_idpicker_parsimony]: the group whose unassigned peptides score highest (the best
   one, then the next best, then the larger number, then the names) takes all of them, and this is
   repeated. A group left without a peptide is listed as subsumed by the group that took its best
   one;
5. a group scores the best peptide assigned to it, unique or shared (razor).

The protein q-value comes from picked target-decoy competition: each target family competes with
the decoy of the same family (`<decoy prefix>_<accession>`), and only the better of the two
counts; q = decoys / targets at or above a group's score, with a running minimum. A target that
loses to its own decoy gets q = 1.

Columns: `protein_group lead accessions families peptides unique_peptides razor_peptides psms
best_score protein_q subsumed`. `lead` is the group's lead accession, chosen among the accessions its PSMs name: an entry
that is not a contaminant comes first, then a reference entry (not an isoform, variant or chain), then the entry with the
most accepted peptides, then the first in sort order. A group whose peptides are explained equally by a target entry and
by a contaminant copy of it (contaminant lists repeat human keratins, peroxiredoxins and other common proteins) is
reported under the target entry; `accessions` keeps both, sorted. A contaminant entry is one whose accession, or the
accession field of a `db|ACCESSION|NAME` identifier, starts with `CONTAMINANT_`, `CONTAM_`, `CON__` or `Cont_` (any
case). `peptides`,
`unique_peptides` and `razor_peptides` count the peptides with a PSM at its cutoff (`--psm-fdr`, or
`--proteoform-fdr` for variant-class PSMs), and `psms` those PSMs. The filtered TSV gains
`protein_group` and `protein_q`. With `--protein-fdr`, the filtered TSV and the proteoform table
keep only groups at or below it. The proteoform table's members are then claims inside an
accepted protein: each still needs its own specific evidence at its class-aware cutoff.

Measured with entrapment databases (a group is false when every accession in it is an
entrapment entry; entrapment-estimated FDP = entrapment groups / accepted × (1 + target : entrapment proteins)).
This estimate is an upper bound for protein groups: a wrong match to a peptide of a present
protein joins that protein's group and cannot be a false group, so the real-database share of
false groups is overstated (about 1.25 times on 33 peptide-shuffle runs, where the decoy-based
reading is 1.0% at q ≤ 0.01 and 5.2% at 0.05; see docs/benchmarks/methods.md):

| Run | PSMs at 1% | Groups at protein q ≤ 0.01 | Entrapment-estimated FDP | At q ≤ 0.05 | Entrapment-estimated FDP |
|---|---|---|---|---|---|
| Astral, whole-protein shuffled entrapment (1 : 1 proteins) | 42,605 | 4,332 | 1.3% | 4,929 | 5.6% |
| UPS1 in yeast, E. coli entrapment (1.49 : 1) | 16,147 | 852 | 5.0% | 924 | 8.1% |

The UPS1 entrapment proteins at 1% are led by EF-Tu (36 PSMs), DnaK and ornithine
carbamoyltransferase: proteins that co-purify with recombinant proteins expressed in E. coli,
so most are likely present, and the shuffled-entrapment run is the better measure. Re-measured
on three peptide-level shuffled entrapments (native rescorer, `0629cd8`), the Astral groups at
protein q ≤ 0.01 read 0.7–1.1% and at 0.05 5.6–6.7%. Taking only
the best row of each spectrum, or only rows at PSM q ≤ 0.01, gives 1.1–1.4% at 1% on Astral:
within the entrapment's counting noise.

#### Several runs: `andes inference`

`andes inference` runs the same inference once over the PSMs of several runs and writes the QPX
protein-group view, so the groups and their q-values are dataset-level:

```bash
andes inference \
  --psms run1.percolator.target.psms.txt run2.percolator.target.psms.txt \
  --decoy-psms run1.percolator.decoy.psms.txt run2.percolator.decoy.psms.txt \
  --database db.fasta -o out/PXD000001
# writes out/PXD000001.pg.parquet
```

- The scores must be on one scale: give the results of one Percolator run over all the runs (one
  file, or one file per run from that run). Separate Percolator runs are not comparable. Search the
  runs without `--rescore`, concatenate their PINs (one header) and rescore them together:
  `andes rescore --temp-dir spill/ -Y --results-psms all.t.psms --decoy-results-psms all.d.psms all.pin`.
- `<stem>.protein_groups.tsv` of a search with `--rescore` holds that run's groups and q-values.
  The union of several runs' lists at q <= 0.01 is not a list at 1% FDR: false groups of different
  runs are different proteins, so they add up. On 12 TMT runs of PXD054559 the union held 9,565
  target and 454 decoy groups (4.7%); this inference over one Percolator run of the same 12 runs
  gives 9,108 targets and 91 decoys (1.0%) at q <= 0.01.
- Give the search's database options (`--annotations`, `--uniprot-*`, `--knockoffs`,
  `--enzyme`, `--decoy-prefix`/`--decoy-suffix`), so families, knockoff entries, knockoff sites
  and decoy pairs are the search's. Knockoff entries are evidence for no protein.
- Give the search's modification lists, or its config with `--config`. A PSM that places one of its `restrict_to: annotated`
  modifications on a knockoff site is then counted for no group, as in the search
  ([site claims](#site-claims-knockoff-sites-experimental)). Without the file those PSMs are
  counted.
- The class and knockoff q-values are applied as in a search; `--psm-fdr` and `--proteoform-fdr` set
  the PSM cutoffs for the counts.
- `--protein-fdr` (default 0.01) is the protein q-value cut: `pg.parquet` keeps the target groups
  and the decoy groups at or below it, so the decoys show the FDR at the cut. `--protein-fdr 1`
  keeps every group.
- `pg.parquet`: one row per target group and per decoy group that won its family's competition
  (`is_decoy`), at or below the cut, with `pg_accessions`, `anchor_protein`, `grouped_runs` (`--runs`, else the runs in
  the `--psms` files' `FileName` column, so a pooled result lists every run, or one name per file without that
  column), `global_qvalue` (the protein q-value), `pg_qvalue` (only for one run),
  `peptides` (peptides per accession), `peptide_counts`, the best peptide score in
  `additional_scores` and families, PSMs, razor peptides and subsumed families in `cv_params`.

### Glycopeptide search

See [§9](#9-glycopeptide-search-experimental--advanced-knobs).

### Isobaric labeling (TMT / iTRAQ)

See [§7](#7-isobaric-labeling) for the search (label as a fixed mod, TMT model) and
[§10](#10-quantification) for reporter-ion quantification (`--tmt`).

### Quantification (reporter ions, label-free, labelled pairs)

| Flag | Type | Default | Description |
|---|---|---|---|
| `--tmt` | enum | *(off)* | Isobaric reporter quantification of the confident PSMs: `tmt6`, `tmt10`, `tmt11`, `tmt16`, `tmt18`, `tmt32`, `tmt35`, `itraq4`, `itraq8`. Writes `<stem>.tmt.parquet` (§3f). |
| `--tmt-level` | `2\|3` | auto | Reporter scan: the identified MS2, or the SPS-MS3 whose precursor references it (mzML `<precursor spectrumRef>`, `.raw` `Master Scan Number` trailer). When not given: `3` if the MS2 is low-resolution, cannot separate the plex's channels and the MS3 scans carry reporters (SPS-MS3), else `2`; the log says when it picks `3`. High-resolution MS2 is always read by default: when such a run has reporters in its MS3 scans too, a warning asks for `--tmt-level 3`. |
| `--tmt-tol` | tolerance | `20ppm` (`10ppm` for `tmt32`/`tmt35`) for high-res MS2 and for `--tmt-level 3`; `0.3da` for ion-trap MS2 | Most intense centroid within this window of each reporter m/z. A window that reaches half the spacing of the kit's closest channels (6.3 mDa for the TMT 10/11/16/18-plex N/C pairs, 2.9 mDa for the TMTpro 32/35-plex deuterated channels, so at most 10.8 ppm) is refused, so ion-trap MS2 cannot quantify those kits at `--tmt-level 2`. |
| `--tmt-correction` | path | *(none)* | Isotope impurity sheet of the kit lot (§10); corrected intensities by NNLS, raw kept alongside. Refused for `tmt32`/`tmt35`. |
| `--tmt-unmix` | `auto`\|`off`\|`on` | `auto` | Estimate each MS2 scan's co-isolation interference and write the reporter intensities with it removed (the `interference` column and an `unmix_` channel block in `tmt.parquet`; `unmixed` in the quantms feature parquet). `on` removes all of the estimate; `auto` scales it by a strength learned per run; `off` estimates nothing and leaves `interference` empty. `auto` and `on` apply to high-resolution MS2 reporters only; `auto` does nothing without `--tmt`, on low-resolution MS2 or at `--tmt-level 3`, where `on` is refused and `interference` is measured in the fragment windows whatever the mode. |
| `--lfq` | flag | off | Label-free MS1 quantification of the confident precursors (§10). Writes `<stem>.lfq.parquet`. mzML / `.raw` with high-resolution MS1; the MS2 may be ion-trap. |
| `--quant-dir` | dir | *(none)* | Per input file writes `<stem>.ms1.parquet` (the run's MS1 scans, every FAIMS voltage), `<stem>.ms2.parquet` (every MS2 scan reduced to its 100 most intense centroids, with its precursor and isolation window) and `<stem>.quant.parquet` (every rank-1 PSM and, with `--rescore`, the PSM that Percolator kept of each spectrum when it is not the rank-1 one; targets and decoys, no FDR filter; `spec_id` is the PIN SpecId, `search_score` the PIN `RawScore`) for the multi-run quantification stages. Implies MS1 capture; same inputs as `--lfq`. Two inputs with the same stem, or an input without MS1 scans, are an error. Other outputs are unchanged. With `--dia` and no other quantification flag it writes none of these three tables, only the study tables under `dia_pass2/`. |
| `--lfq-tol` | tolerance | `10ppm` | MS1 tolerance of the isotope chromatograms, and of the `--mbr` template fit (ppm only there). |
| `--lfq-rt-window` | seconds | `60` (`120` with `--glyco`) | Half-window around the identifying PSM's retention time. Intact glycopeptides default to a wider window because HILIC anchors often sit off the apex; a value given explicitly applies to both paths. |
| `--lfq-gaussian-width` | seconds | *(none)* | Experimental Gaussian smoothing width (eight sigma) for peak detection; areas use raw traces. Validate feature-q coverage for the acquisition. Default detection uses five-scan Savitzky–Golay. |
| `--lfq-min-cosine` | 0..1 | `0.7` | Minimum isotope-envelope cosine for both target and decoy eligibility before feature competition. All target features remain in `lfq.parquet` (with `accepted` false when they fail a cut) and the QPX parquet. |
| `--label` | spec | *(off)* | MS1 labelled-pair quantification (SILAC, reductive dimethyl; §10 *Labelled pairs*): a preset (`silac2` = `[][Lys8,Arg10]`, `silac3` = `[][Lys4,Arg6][Lys8,Arg10]`, `dimethyl2` = `[Dimethyl0][Dimethyl4]`, `dimethyl3` = `[Dimethyl0][Dimethyl4][Dimethyl8]`) or one bracket per channel in increasing mass order, in the syntax of OpenMS FeatureFinderMultiplex (labels `Lys4 Lys6 Lys8 Arg6 Arg10 Leu3 Dimethyl0 Dimethyl4 Dimethyl6 Dimethyl8`, or a custom `<site>+<mass>[:<annotation>]`). A custom label's annotation gives its heavy isotopes for the envelope model: 13C, 15N and 2H atoms as `<n>C`, `<n>N`, `<n>D`, which must make up its mass (`K+8.014199:6C2N`), with `chem` first for a chemical label that adds atoms, whose number is estimated from the mass as CH2 units (`Nterm+32.056407:chem4D`, light dimethyl plus 4 2H). Without one, the label is a chemical shift of natural atoms (`Nterm+28.0313`): give the annotation for an isotope label, or its enrichment and lower isotopologues are not modelled. The labels join the search as variable mods that every labelable site of a peptide carries alike; labels count apart from `--max-mods`, up to the most labelled sites a peptide can carry (missed cleavages + 1 for residues the enzyme cleaves after, such as K/R with trypsin; for other residues, such as Leu3, or in a non-specific digest, the most of them in any `--max-length` residues of the database, so that no peptide loses its labelled forms; + 1 for an N-terminal label; the search log reports the bound). Writes `<stem>.label.parquet` (§3f). With `--mbr`, groups are transferred between runs. mzML / `.raw` with high-resolution MS1. Not combined with `--lfq` or `--tmt`. |
| `--label-reference` | channel | `1` | Reference channel (1-based) of the `--label` log-ratios. |
| `--label-arg-pro` | flag | off | SILAC: fit the heavy proline cells make from heavy arginine (Arg6 → 13C5 Pro, +5.0168 Da; Arg10 → 13C5 15N1 Pro, +6.0138 Da) as a satellite of every proline-containing peptide's arginine-labelled channels and add it back to the channel; `converted_fraction` in `label.parquet`. Without it, conversion lowers the heavy/light ratios of proline peptides by the converted share. |
| `--label-2h-enrichment-silac`, `--label-2h-enrichment-chemical`, `--label-heavy-enrichment` | 0..1 | `0.96`, `0.99`, `0.99` | *(advanced)* Per-atom enrichment of metabolic 2H labels (Lys4, Leu3), chemical 2H labels (dimethyl, and the deuterated forms of a cross-linker reagent with `--xl --lfq`) and 13C/15N labels (also of 13C/15N cross-linker reagents): the lower isotopologues of each channel's pattern. |
| `--mbr` | flag | off | Match-between-runs across two or more inputs (§10): label-free quantification with `--lfq`, or with `--tmt` the transfer of reporter ions (high-resolution MS2 reporters only; refused for SPS-MS3 and ion-trap MS2; see *Match between runs for reporter ions*). Needs `--rescore`; `--lfq` and `--tmt` are not combined. The label-free form: Writes `<stem>.mbr.parquet` and `<stem>.mbr_validation.parquet`; with `--output-parquet`, `quantms.feature.parquet` holds these rows (without the below-threshold transfers) instead of the per-run features. Uses `--quant-dir`, or a temporary directory removed at exit. With `--rescore` (Percolator), same result as `andes quant library`, `extract` and `finalize` on the same Percolator results. |
| `--quant-fdr` | 0..1 | `0.01` | Quantification FDR: the q-value cut of the values measured without their own identification (match-between-runs transfers, `--label` channels matched without an identification) and, with `--lfq`, of `accepted` in `lfq.parquet` (target/decoy competition of each feature against its +11 Th twin). Quant-quality q-values, not an identification FDR. Unset, the `--label` channels and transfers, `lfq.parquet` `accepted` and the `--glyco --lfq --mbr` transfers use 0.05 (coarse q-values; see *Rescoring & FDR filtering*). The PSMs quantified, and the PSM q-value at which a run identifies a precursor with `--mbr`, follow `--psm-fdr`. |
| `--mbr-donor-fdr` | 0..1 | `--psm-fdr` | *(advanced)* Library entry gate (precursor-level): best-PSM-per-precursor target/decoy q-value over the rescored PSM scores of all runs. |
| `--quant-transfer-fdr` | 0..1 | `--quant-fdr` | *(advanced)* Transfer quality q-value: transfers at or below it are `transfer_ms2` (an MS2 scan of the run supports them) or `transfer_ms1`. An internal quant-quality q-value, not an identification FDR. It counts both wrong peaks and the transfers of false donor identifications (identity decoys, §10). On the ProteoBench QExactive module (2026-11-05, defaults), `0.05` adds about 7k precursors quantified in at least 3 runs to 0.01 (63.8k to 71.3k) at an accuracy cost (median \|eps\| 0.161 to 0.175, E. coli 0.26 to 0.44, CV 0.117 to 0.132); in an earlier measurement the wrong-peak rate rose from 1.7% to 2.7%. Use `0.05` for a deeper, less accurate set. Also the cut of the `--tmt --mbr` reporter transfers, of the `--label --mbr` transfers (the identity-decoy false-donor rate included; 0.05 when `--quant-fdr` is unset too), of the `--glyco --lfq --mbr` transfers (likewise 0.05) and of the `--xl --lfq --mbr` transfers (likewise 0.05, held within each run or SDRF sample; see *Cross-link quantification*). |
| `--quant-channel-fdr` | 0..1 | `--quant-fdr` (0.05 when unset) | *(advanced)* `--label`: quality q-value cut of a channel measured without an identification (match between channels): target/decoy competition, within its run, of its fit against the same fit, at the elution profile fitted from the group's identified channels, at up to four non-label mass shifts. An internal quant-quality q-value. On known-ratio SILAC data (PXD022659, TripleTOF and Orbitrap) the channels matched at q ≤ 0.01 are about as accurate as pairs whose channels are both identified; between 0.01 and 0.05 their spread is wider but their ratios stay centred, and beyond 0.1 accuracy falls off (§10). In a run whose unidentified channels are weak (10/90), most matches lie between 0.01 and 0.05. |

With `--output-parquet`, every module adds `quantms.feature.parquet` (the QPX feature view) to the bundle; `--label` writes one feature per (group, run) with an intensity per quantified channel under its SDRF label (`SILAC light`/`medium`/`heavy`, `DIMETHYL0`/`4`/`6`/`8`; channels outside that vocabulary are left out with a warning); with `--mbr`, transferred groups are features too, carrying the identification of the group's best PSM in another run, `evidence_type` `transfer_ms1` and their `transfer_q`.

---

## 1b. Configuration file (`--config`)

`andes --config run.yaml` sets any parameter from YAML, in sections `io`, `search`, `scoring`,
`decoys`, `chimeric`, `refine`, `rescoring`, `glyco`, `quant` (template:
[`config.example.yaml`](config.example.yaml)). Keys are optional; **`CLI flag > --config >
built-in default`**; unknown keys are a hard error. The UniProt XML options are `io` keys
(`uniprot_variants: true`, `uniprot_isoforms: true`, `uniprot_chains: true`,
`uniprot_evidence: curated`). Values use the CLI strings
(`precursor_tol: 20ppm`, `charge: "2..5"`, `isotope_error: "-1..2"`, `enzyme: gluc,trypsin`).
Every search flag listed in the reference (§1) has a key, except the ones marked "(command
line only)" there: `--config`, `--print-config`, `--quiet` and `--verbose`. The internal
diagnostics flags, which neither help lists, have no key either. A key is the flag name
without its section prefix (`--glyco-species` is `glyco.species`, `--glyco-glycan-gdb` is
`glyco.glycan_gdb`, `--fragment-index` is `search.fragment_index`, `--gbdt-max-trees` is
`scoring.gbdt_max_trees`, `--lfq-gaussian-width` is `quant.lfq_gaussian_width`, `--quant-dir`
is `quant.dir`). Each key's comment in the template names its flag and marks the advanced
ones. Setting
`search.max_missed_cleavages` or `search.isotope_error` counts as an explicit value, which
`--glyco` then keeps instead of its own (3 missed cleavages, isotope errors 0..2). `glyco.enabled: true` needs `glyco.glycan_gdb` or `glyco.species` (or the
CLI flag), checked after the merge; setting either glycan source on the command line replaces
the config's choice.

```yaml
# run.yaml (minimal)
io:
  spectrum: [sample.mzML]
  database: human.fasta
  output_pin: out.pin
search:
  precursor_tol: 20ppm
  enzyme: trypsin
glyco:
  enabled: true
```

`andes <flags> --print-config run.yaml` writes the settings the run resolves to (the command
line, `--config` and `--sdrf` merged) and exits without searching; `-` writes to stdout.
Settings that came from a config file, the SDRF or the command line are written as keys with a
comment naming the source; defaults stay commented out, so replaying the file with
`andes --config run.yaml` reproduces the run and keeps every default's own adjustments. Paths
are written as they were given, so a relative path is relative to the working directory of the
run: replay the file from the same directory. A command-line-only diagnostics flag that was set
has no key; the file ends with a comment naming it (`# set on the command line, no config key
(pass again to reproduce): --xl-oracle 5`), a warning names it too, and it must be given again
with `--config` to reproduce the run. A value with no config form (a path that is not UTF-8
text, a crosslinker that only the SDRF gives) stops `--print-config` with an error that names the
setting; give that crosslinker with `--xl`.

### SDRF input (`--sdrf`)

`andes --sdrf design.sdrf.tsv --database human.fasta --output-pin out.pin` reads the search
settings an [SDRF-Proteomics](https://github.com/bigbio/proteomics-sample-metadata) file
records. Precedence: **`CLI flag > --config > --sdrf > built-in default`** (`io.sdrf` in the
config file).

| SDRF column | andes setting |
|---|---|
| `comment[data file]` | `--spectrum`: the files, looked up in the SDRF's directory; `--spectrum` on the command line or in the config replaces them |
| `comment[cleavage agent details]` (each such column) | `--enzyme`, as a comma list of proteases (`Trypsin` and `Lys-C` -> `trypsin,lysc`) |
| `comment[modification parameters]` (each such column) | `--fixed-mods` / `--variable-mods` by `MT=`; the UNIMOD name (`NT=`) or, when UNIMOD does not have it, the accession (`AC=`), with a warning when the two are different records, `TA=` sites and `PP=` position give `Name (sites)` (§2). `TA=` lists one-letter residues, with commas or without (`STY`), and termini: `TA=K,N-term` is lysine anywhere and the N-terminus, which is the protein's with `PP=Protein N-term`, and `TA=N-term,Q` of a modification that UNIMOD has on glutamine only at the N-terminus is `N-term Q`. When `TA=` names no residue of a terminus, a modification that UNIMOD has only on certain residues at that terminus is searched on those: `Gln->pyro-Glu` on glutamine, `Met-loss` on methionine. An entry that is neither is an error, or a warning when the cell gives another site. `PP=` is `Anywhere` or a terminus, in the SDRF spelling (`Protein N-term`, `Any C-term`) or another that names one (`N-terminus`, `Peptide N-term`, `Protein C-terminus`). When the row names a modification, the SDRF lists are complete, but for an isobaric tag they leave out (below). `not applicable` searches without modifications. Without the column, or with only `not available` or empty cells, the defaults stay, the latter with a warning |
| `comment[precursor mass tolerance]` | `--precursor-tol` (`10 ppm`, `0.02 Da`, `20 mmu`) |
| `comment[label]` | every row `label free sample`: `--lfq`; TMT / iTRAQ: `--tmt` with the smallest plex holding the labels; SILAC light / medium / heavy: `--label` with the channels from the `Label:` modifications (which then leave the modification lists); DIMETHYL0/4(/8): `--label dimethyl2` (`dimethyl3`). A quantification flag on the command line or in the config replaces it. Labels that name a kit but no channel (`TMT6PLEX`) need one: give `--tmt` |
| `comment[dissociation method]` | checked against the activation the files record; a mismatch warns and andes follows the file |
| `comment[proteomics data acquisition method]` | not applied: when it names data-independent acquisition and `--dia` is not set, a warning says to add `--dia` |

Not applied: `comment[fragment mass tolerance]` (andes measures the fragment error of each run;
`--fragment-tol-ppm` / `--fragment-tol-da` fix one) and the sample, characteristics and factor
columns. One run searches every file with one setting, so the rows must agree on the protease,
modifications, precursor tolerance, dissociation method and label kind; rows that disagree are
an error naming the column and two files (split the SDRF by setting). Empty cells,
`not available` and `not applicable` count as absent, but for `not applicable` in the modification
columns (above). The run prints what it took from the SDRF
and what the command line or config kept.

**Isobaric tag.** Many TMT and iTRAQ SDRFs give the labels but leave the tag out of the
modification columns, and a search without the tag finds almost none of the labelled peptides.
When the labels, or `--tmt`, say that the peptides are labelled and neither modification list
names a TMT or iTRAQ modification, andes adds the tag of the kit to the SDRF's lists and warns:
`TMT6plex (K), TMT6plex (N-term)` for `tmt6`, `tmt10` and `tmt11`, and the same sites with
`TMTpro`, `iTRAQ4plex` or `iTRAQ8plex` for the other kits. The labels of a TMTpro kit used with
11 channels or fewer look like those of `tmt11`: list `TMTpro` in the SDRF, or give
`--tmt tmt16`, for such a run. With high-resolution MS2, andes compares how many of the first
spectra of the first file show the y1 ion of a lysine with the tag of each kit (m/z 376.28 for
TMT, 451.32 for TMTpro) and warns when they point to the kit it was not given; it does not
switch. When the channels of some files fit a TMT kit and those of others
only TMTpro (or iTRAQ4plex and iTRAQ8plex), all files are searched and quantified with the larger
kit, and a warning names the files of each. `--label` replaces the labels of the SDRF, and no tag is added.
The tag is fixed. On a site that a listed variable modification takes it is variable
(`TMT6plex (K)` beside `Acetyl (K)`) and counts towards `--max-mods`, as a listed variable tag
does. On a site that a listed fixed modification takes it is not added. That holds for single
N-terminal residues too: a fixed `Gln->pyro-Glu (N-term Q)` leaves glutamine no free amine, and
the tag added beside it is `TMT6plex (N-term ACDEFGHIKLMNPRSTVWY)`. Lists that name any tag are
searched as written, and so is a list from the command line or the config; when the lists then
have no tag on lysine or on the peptide N-terminus, a warning names what they lack. A listed tag
that the channels rule out (`TMT`, the native reagent, or `TMT6plex` with a channel above 131) is a
warning too; `TMTpro` with 11 channels or fewer is not. A cross-link
search gets the warning of a missing tag but no tag: `--xl` links only unmodified lysines, so a
fixed tag would leave none to link. List the tag on lysine as variable there. A search without any
fixed list adds the tag itself, as fixed; when a variable modification is on lysine or on every
N-terminal residue, it stops and names the lists to give.

### Cohorts (`andes cohort plan` / `run`, experimental)

A cohort is the SDRFs of several projects analysed together. The config file's `cohort`
section lists the SDRFs, the folder with the spectrum files (`data_dir`) and the output folder
(`output_dir`; see `config.example.yaml`); its other sections are the settings every run
shares (database, charge, decoys, FDR).

- `andes cohort plan cohort.yaml` checks the cohort and writes `<output_dir>/plan.json` (or
  `--output`): one entry per spectrum file, one per group and the units that run them. It
  searches nothing. Every
  problem is reported in one pass, and no plan is written while any remains.
- `andes cohort run cohort.yaml [--threads N]` plans, searches every run into
  `<output_dir>/runs/<run>/`, then runs each group's stages into
  `<output_dir>/groups/<group>/`. `--threads` is passed to each search (default: the number
  of logical CPUs). A finished search is kept while its spectrum file (path, size,
  modification time), the config's sections other than `cohort`, its search flags, every
  file those name (the database, a model; each by path, size and modification time, the
  database the search reads by its real path, links resolved) and the
  outputs its group reads are unchanged, so a rerun searches only new, failed or changed runs;
  adding a project to the `cohort` section does not search the others again. A finished group
  stage is kept while its outputs are there and its marker, which records what it was made
  from, matches the plan: its command lines (the enzyme, modifications and thresholds among
  them), the files the units it needs left it (a search's PIN or CSM table, an earlier stage's
  outputs; each by size and modification time), `cohort.candidate_fdr` and each run's project,
  class and modifications for the cohort FDR, and each SDRF (path, size, modification time)
  for a TMT finalize. The config, the database and the SDRFs are recorded by their real path,
  links resolved. So excluding a project, correcting a sample in an SDRF or changing
  `cohort.candidate_fdr` runs again the stages the change reaches, and no search. A relative
  path in the config (the
  database, a model, `data_dir`, an SDRF) is read from the config file's folder, and every
  search runs in that folder, so `andes cohort run sub/cohort.yaml` reads the same files as
  `cd sub && andes cohort run cohort.yaml`.
- `andes cohort stage --plan plan.json --unit <ID> [--root DIR] [--threads N] [--config
  CONFIG] [--database FASTA] [--sdrf PROJECT=SDRF ...]` runs one
  group unit of the plan (`rescore:<group>`, `rescore:<group>.<project>`,
  `cohort-fdr:<group>`, `tmt-finalize:<group>`, `library:<group>`,
  `extract:<group>:<run>`, `lfq-finalize:<group>`, `inference:<group>`, `xl-fdr:<group>`),
  the unit a pipeline runs once all the units it needs have their marker below
  `<root>/.done/`, one folder per part of the id (`extract:lfq:A.r1` is
  `.done/extract/lfq/A.r1`). It refuses to run while one of them is missing or left a missing or
  empty output, and names it; whether they finished with this plan's runs and settings is
  checked by `cohort run` only. The unit's commands get the database of its runs (their
  `--database`, else the config's), the config the plan was made from, and, for finalize
  and inference, the group's one `--enzyme` and its modification lists (see Groups).
  Rescoring over several runs reads their PINs pooled under one header.
  A TMT group's finalize reads `<group>.sdrf.tsv`, its projects' SDRFs merged (columns by
  name and occurrence, `not available` where a project lacks one, every row kept, the
  modification-parameter columns left out, data files named as the runs were staged). Its
  last column, `comment[cohort project]`, names each row's project, so two projects that
  measured the same labelled samples (a proteome and its phosphoproteome) are separate
  plexes. Each unit's output goes to `<root>/groups/<group>/logs/<id>.log`; its marker is written last,
  only when every command succeeded. A unit that runs again first removes the markers of the
  units that need it, directly or through others, so `andes cohort run` runs those again too.
  `--root` (default: the plan's `output_dir`) may be
  relative; it is made absolute first. `--config` gives the config in place of the one the
  plan records; the unit's commands run in its folder (the link itself, when it is a link,
  is kept), so a pipeline task that stages the config runs them in its own folder.
  `--database` gives every run the database in place of its `--database` and the config's
  `io.database`, for the rescoring, finalize, inference and `xl-fdr` commands alike.
  `--sdrf PROJECT=SDRF`, repeated, gives a project's SDRF in place of the one the plan
  records, which a TMT group's merged SDRF then reads; once one is given, every project of
  the unit's group needs one, and a project left out is an error that names it. Projects of
  other groups may be given and are ignored, so a pipeline can pass the same list to every
  unit. Both are copies a pipeline staged into the task folder; without them the plan's
  paths are read.
- `andes cohort search --plan plan.json --run <RUN> [--root DIR] [--threads N] [--config
  CONFIG] [--spectrum FILE] [--database FASTA]` searches one run of the plan into `<root>/runs/<run>/`, unless
  its search is unchanged (as in `cohort run`), and writes the marker `<root>/.done/search/<run>`.
  `--spectrum` searches the given file in place of the plan's `file` (a copy a pipeline staged
  into its task folder); it is linked into the run folder as `stage_as`. `--config` is read as
  for `cohort stage`, and the search runs in its folder. `--database` searches the given
  database in place of the run's `--database` and the config's `io.database`. The search's
  fingerprint records the database it reads by its real path (links resolved), size and
  modification time, and leaves out the path `--database` gives, so a link to the same
  database staged elsewhere keeps a finished search, while another file searches again.
  `--database` and `--sdrf` must name files; a project name may not contain `/`, `:` or `'`. A search that runs again removes the
  markers of every unit that needs it, directly or through others, before it starts, so a
  later `andes cohort run` reruns the group's stages instead of keeping their old outputs.

- **Runs.** Each SDRF is read as with `--sdrf`, except that rows which disagree on the
  protease, modifications, precursor tolerance, dissociation method, label kind,
  crosslinker or acquisition method are split into settings groups instead of being an error. A run's `args` are the
  search flags its settings give, with the precedence `cohort.overrides > config section >
  SDRF`; a key the config sets is left out of `args`, so the runner's `--config` applies it.
  A run's `mods` (`fixed`, `variable`) list the modifications it is searched with as
  `Name (sites)` labels, wherever they are set: an override, the config's
  `search.fixed_mods` / `search.variable_mods` (a map item as its name, else its mass, and its
  sites), the SDRF, else the search defaults (`Carbamidomethyl (C)`; `Oxidation (M)`,
  `Acetyl (Protein N-term)`). A `tmt` run without a fixed list also has the tag the search
  then adds, on K and the peptide N-terminus. When an SDRF lists modifications but no isobaric
  tag, the plan adds the tag to the run's lists and `args` as `--sdrf` does, with a warning.
  Readers of the plan take the modifications from `mods`, never from `args`. A modification list
  is split at the commas outside parentheses, with or without a space after them, as
  `--fixed-mods` reads it.
  The plan adds to every run `--index-cache-dir` (`cohort.index_cache_dir`, default `index`
  in the output folder; none when only the config's `search.index_cache_dir` is set) and
  `--predict rt,ms2` (none when the config sets `rescoring.predict`), and to every `lfq` run
  `--quant-dir groups/<group>/quant`.
- **Paths.** A run's `dir`, a group's `dir` and `inputs`, and relative `--quant-dir` and
  `--index-cache-dir` values in `args` are relative to the plan's `output_dir`.
- **Files.** Each name in `comment[data file]` is found below `data_dir`, or else a converted
  copy with the same stem (`.mzML`, `.mzML.gz`, `.d`, `.d.zip`, ...); two converted copies
  (`x.mzML` and `x.mgf`) are ambiguous, an error, and a link whose target is missing is not a
  match. When `<data_dir>/<project>/`
  exists only that folder is searched; otherwise all of `data_dir` is searched except the
  other projects' folders, so projects whose files share a name never swap them. One name
  matching two files in the searched tree is an error naming both, and so is one spectrum
  file given to two runs (for example two SDRFs next to each other naming the same file). Without
  `data_dir` the files are looked up next to the SDRF, and missing ones are a warning.
- **Run names.** `cohort.run_name` (default `{project}.{stem}`) gives each spectrum file a
  name unique in the cohort. The file is staged under that name (`stage_as`) in the run's
  folder, so its stem, the PIN `SpecId` prefix, is unique across projects. Two files with one
  run name are an error naming the projects of both, and so is a name that is not a single file name (one with a path
  separator, a `:` or a control character).
- **Quantification.** A config `quant` section that sets `tmt` or `lfq` decides the kind of
  data (`tmt` before `lfq: true`; `lfq: false` alone is `dda`), as it wins over the SDRF in
  `--sdrf`; the runner's `--config` applies it, so it is not in `args`. A label column it
  overrules with another kind is a warning. Without it, the label column decides (`--lfq` or
  `--tmt <plex>` in `args`). The runs of one TMT study (the group, or each project with
  `fdr: dataset`) are quantified with the channels of one kit: two kits are an error naming the
  files of each. Kits with one tag (`tmt10` and `tmt11`) go together when `quant.tmt` names the
  larger one; kits with two tags (TMT and TMTpro) need a cohort each. SILAC and dimethyl channels, in the label column or as
  `quant.label`, are an error: a cohort makes no label ratios. Search such a project by
  itself with `--rescore`, or exclude it.
- **Linked folders.** Symbolic links to folders below `data_dir` are followed; each folder is
  listed once under its real path, so a link loop ends, and a file reached through a link
  belongs to the project folder it really sits in.
- **Groups.** A cohort is one integrated analysis: runs share a group, and later one FDR,
  when they share the kind of data (`dda`, `lfq`, `tmt`, `xl`), and the group is
  named after it. The modifications, crosslinker, tolerance and instrument set each run's
  search, not its group, so projects with different settings are pooled; the group's last
  stage (`tmt-finalize`, `lfq-finalize` or `inference`) reads the union of its runs' variable
  modifications and the union of their fixed ones, sorted. A site that a variable
  modification of that list modifies is left out of the fixed union, whatever the two
  modifications are (a TMT tag fixed on K in proteome projects and variable in GG or acetyl
  projects is variable for the group). While any run takes its variable modifications from
  the config, the stage does too, since only the config restricts a modification to annotated
  sites (`restrict_to: annotated`); the restriction then holds for every project of the
  group. A fixed modification that the config gives by mass reaches the stage only when no
  project has its own fixed list; without it, the stage does not recognise the knockoff
  placements of a `restrict_to: annotated` mod on the residue that carries it (the first one,
  for an N-terminal label), and they count as protein evidence; the plan warns and names the
  modification. The runs of such a group must
  share one enzyme,
  which sets the digestion of protein inference: two enzymes in one group are an error naming
  each project's (set `cohort.overrides` or exclude a project). Each group lists the stages
  it runs after the searches: `rescore > inference` (`dda`), `rescore > tmt-finalize`
  (`tmt`), `rescore > library > extract > lfq-finalize` (`lfq`); `xl-fdr` for
  crosslinking.
- **Units.** The plan's `units` list every step for a pipeline to schedule: `search:<run>`
  per run, then per group `rescore:<group>`, `library:<group>`, `extract:<group>:<run>`
  (per run), `tmt-finalize:<group>`, `lfq-finalize:<group>`, `inference:<group>` or
  `xl-fdr:<group>`, in an order where each comes after the units in its `needs`. Each unit
  gives its `kind`, `group`, `run` (searches and extracts), `outputs` relative to
  `output_dir`, ending with the marker it writes when it finishes, and the
  `size` (`threads`, `memory_gb`) of a first attempt; a group's last stage also gives the
  `args` (enzyme, modifications) the unit runner passes. A group's rescoring asks for a quarter
  of the size of its runs' spectrum files (a missing file counts as empty), at least 32 GB
  and at most 480 GB.
- **Thresholds.** A group stage applies the thresholds the config sets, and its command's
  default for a key left out: `rescoring.psm_fdr`, `rescoring.proteoform_fdr` and
  `rescoring.protein_fdr` in `tmt-finalize`, `lfq-finalize` and `inference`;
  `rescoring.psm_fdr` also in `library` and in the summary of `cohort-fdr`; `rescoring.pep`
  in `library` and `tmt-finalize`; `quant.mbr_donor_fdr` in `library`; `quant.lfq_tol`, which
  must be in ppm, in `extract`; `quant.quant_fdr` and `quant.quant_transfer_fdr` in
  `lfq-finalize`. These keys are outside the `cohort` section, so changing one also searches
  every run again.
- **FDR mode.** `cohort.fdr: pooled` (the default) rescores each group's runs together, as
  above. `cohort.fdr: dataset`, for `tmt` groups only, rescores each project of the group on
  its own (`rescore:<group>.<project>`, outputs in `groups/<group>/<project>/`) and keeps its
  PSMs at their own q <= `cohort.candidate_fdr` (default 0.05, above 0 and at most 1) as
  candidates, targets and decoys alike. `cohort-fdr:<group>` (`andes cohort fdr`) then gives
  each candidate peptidoform one q across the projects, per fraction class and per
  subgroup (carrying the class modification or not): the best PEP of each peptidoform,
  isobaric labels left out and I read as L, ranked with target-decoy competition, q =
  (decoys + 1) / targets, made monotone. A project's fraction class is `phospho` (Phospho,
  Unimod 21, variable on S/T/Y), `acetyl` (Acetyl on K), `ubiquityl` (GlyGly on K) or
  `global`, from its variable modifications; `ptyr` and any other choice are set with
  `cohort.overrides` `class`, and two classes in one project are an error. The peptidoforms
  are read from the modifications in the plan's `mods`, with their Unimod masses. A
  modification to which the config gives another mass, or only a mass, is an error in this
  mode, and so is a `strategy` with a `chemistry` stage, which finds others. Each project's
  rows are written again as `<project>.cohort.target.psms.txt` and `.cohort.decoy.psms.txt`
  with q = the larger of its own q and its peptidoform's and score = -log10(PEP), and
  `groups/<group>/<group>.cohort.fdr.tsv` counts the target and decoy peptidoforms per
  subgroup, and those accepted at q <= `rescoring.psm_fdr` (default 0.01). A subgroup with fewer than 100 decoy
  peptidoforms is a warning. `tmt-finalize:<group>` (`andes cohort finalize`) infers the
  protein groups once, from the cohort files of the group's `global` projects (a dataset
  group needs at least one), and writes each project's TMT study and QPX views in
  `groups/<group>/<project>/` against those groups: a row whose sequence is in no group at the
  cut takes the passing group of one of its proteins, matched on the whole identifier (not
  unique, so it adds nothing to protein quantities), a row in no group is kept in the
  feature view without one, and every project's pg view lists the same groups.
- **Checks.** SDRF rows whose `comment[proteomics data acquisition method]` is data-independent
  acquisition or one of its sub-methods (diaPASEF, SWATH MS, MSE, HDMSE, PAcIFIC, all-ion
  fragmentation, SONAR) are an error, one per SDRF settings group, and so is a config that
  sets `search.dia: true`, once per project (analyse DIA projects with quantmsdiann). Unreadable SDRFs, rows with too few fields, unknown proteases, modifications or
  crosslinker accessions, a key given twice in one cell, overrides or exclusions naming a
  project not listed, invalid override values or SDRF precursor tolerances, SILAC or dimethyl
  channels, a `quant.lfq_tol` in Da with an `lfq` group, a `rescoring.psm_fdr` above
  `cohort.candidate_fdr` or a `chemistry` stage with `fdr: dataset`, duplicate run names
  and empty data files (an interrupted download) are errors; every missing data file is listed; an SDRF that splits into several settings groups,
  or that gives no precursor tolerance, is a warning.

On a cluster, a job array can run `andes` once per entry in `runs`, in the plan's
`output_dir`: link the entry's `file` into its `dir` as `stage_as` (`ln -s <file> <dir>/<stage_as>`, so the spectrum's stem is the
run name), then run `andes --config cohort.yaml --spectrum <dir>/<stage_as> --output-pin
<dir>/<run>.pin` with the entry's `args`; then each group's stages over its `inputs`
(for `xl`, once per project: `andes cohort xl-fdr <the project's inputs> --output
<dir>/<group>.<project> --plan plan.json`). The SDRF's
dissociation method splits settings groups but is not passed to the search, so unlike
`--sdrf` the search does not compare it with the activation the spectra record.

**Crosslink FDR over a cohort.** The `xl-fdr` stage reads every run's CSM table, with each
CSM's TT/TD/DD class and its residue-pair and protein-pair keys (the `residue_pair` and
`protein_pair` columns), and computes the CSM, residue-pair and protein-pair q-values once
per project of the group, over all of that project's runs, with the rules of one search
(above). `andes cohort run` writes each project's lists as `<group>.<project>.xl.tsv`,
`.xl.residue_pairs.tsv` and `.xl.ppi.tsv` in the group's folder. Projects are not pooled into
one list: a project whose decoys score higher than the others' could then hold more false
CSMs than the cut. The per-run q-values each search writes are superseded by the project's.
`andes cohort xl-fdr <CSM_TABLE>... --output <BASE>` runs the stage on its own over the
`<base>.xl.tsv` tables it is given, as one list, and writes `<BASE>.xl.tsv`,
`<BASE>.xl.residue_pairs.tsv` and `<BASE>.xl.ppi.tsv`. Rows with the score `NA` (spectra
without a CSM) are counted and skipped; any other unreadable score, or a scored row without
its residue pair or protein pair, is an error naming the table and row.
Each CSM table's `score_source` column says where a row's `score` comes from: `pair` for the
search's pair score, which is on one scale across runs, or `percolator` when the search was
run with `--rescore` and a model of its own rescored the row's link class. Such scores are
not comparable between runs, so the stage reads every row's `search_score` column, the pair
score the search ranked by, and pools rescored and unrescored runs alike on it. Its own
models are trained on the pooled PINs, so its scores are the same whether or not the runs
were searched with `--rescore`; its link classes, and so its q-values, are only with
`--database`. A `--rescore` search also writes `inter_ambiguous` for its near-copy
inter-links, split against that search's own proteins. With `--database` the stage reads these rows as `inter` and makes
its own split from the database, so a CSM lands in the same class however its run was
searched. It reads the database in every format a search reads (FASTA, PEFF or UniProt XML,
gzipped or not), but does not check the variant, isoform and chain entries that a PEFF file,
`--uniprot-variants`, `--uniprot-isoforms`, `--uniprot-chains` or `--annotations` add to a
search.
Without `--database` it cannot check near-copies: the rows a `--rescore` search wrote
as `inter_ambiguous` keep that class, as in that search's own output, and the inter-links of
runs searched without `--rescore` stay `inter`, unchecked; the log says how many rows kept the
search's flag. As in a search, the decoy proteins of `--database` hold no near-copy: those its
`--decoy-prefix` (default `XXX_`) or `--decoy-suffix` marks, as the search's flags of the same
names. `andes cohort xl-fdr` does not read them from the runs' searches, so a custom affix is
given to it again; `andes cohort run` takes them from each run's search settings. As in a
search, the stage's `inter_ambiguous` rows get no q-value and are never accepted. A table
without `search_score` (an older andes version) must hold `pair` rows only; a `percolator`
row in it is an error.
Each CSM table also has a `spec_id` column, the `SpecId` of the spectrum's row in the run's
`<base>.xl.pin`. Pooled rescoring joins its scores back to the table by that column, not by
scan number: one search can read several spectrum files, and MGF spectra may carry no scan.
In the pooled PIN each row keeps its `ExpMass`, its `FileName` prefixed with its table's index
and gets a running `ScanNr`, so that the engine's target-decoy competition and fold
assignment, which group rows by file, scan and mass, keep every spectrum apart.
The pooled q-values control the error of the whole list, not of each project's part of it:
a project whose decoys score higher than the others' can hold more false CSMs than the cut.
The stage therefore logs, and writes to `<BASE>.xl.projects.parquet`, each project's share
of the CSMs the pooled 1 % and 5 % cuts accept, per link class (`project`, `link`, `q_cut`,
`tt`, `td`, `dd`, `decoy_fdr`). Each run's project comes from the plan: `andes cohort run`
passes it, and `andes cohort xl-fdr --plan plan.json` reads it; without `--plan` it is the part
of the run name before the first `.`, which is right for the default run name
`{project}.{stem}` and a project name without a `.`. `decoy_fdr` is the decoy estimate of the
share's false target-target CSMs, max(TD - DD, DD) / TT, and (TD + DD) / TT for homotypic links.

---

## 1c. Splitting a search across cluster tasks

One `andes search` run takes one parameter set. Files that need different settings (mods,
tolerances, TMT against label-free) are separate runs, and the files of one settings group can
go into one run (`--spectrum` repeated) or into several tasks of an array.

**What each task pays again.** Before the first spectrum a task reads the database (0.1 s),
builds the decoys and the `SearchIndex` (1 s), builds or opens the base-peptide index (2 s
cold, 0.4 s cached) and loads the model (0.3–3 s); these are the times for databases of 26–32k
proteins with 8 threads. The fragment-ion index is built per spectrum chunk from that chunk's
spectra and cannot be shared between tasks; on a phospho search it is about two thirds of the
run. Other per-run fixed work, such as the retention-time anchor fit of `--predict rt`, also
repeats per task. Running the files of a group in one task pays this once, at the cost of a
longer critical path and a peak memory that grows with the number of files in the task (the
spectra of all its files are held until the PIN is written).

**The index cache.** The base-peptide index is cached as `andes-candidx-<key>.bin` in
`--index-cache-dir`, by default the directory of the output files; the directory is created if
missing and a directory that cannot be written is an error. The key is a SHA-256 over the
database content, digestion, fixed modifications and decoy settings, the cache format version
and the andes version (for a database with sequence variants also the variable modifications of
the residues they replace, which decide the variant peptides that are left out), so it is the same on every node and toolchain and a file written by
another andes version is never reused. The file's header repeats the key and the number of records:
a file that was renamed, cut short or built for another database is reported and built again. With a node-local directory every task builds its own
file. Pass the same shared directory to all tasks and the file is built once: tasks that find
the file missing take `<file>.lock`, one builds, the others wait and open the result. A lock
whose modification time has not changed for 60 s (a builder that died) is taken over. A
prebuilt shared file can also be copied to node-local storage and used through a node-local
`--index-cache-dir`; the file is a plain mmap-able file and is read-only after the build.

**Combining the tasks.** The PINs of tasks with the same settings have the same header and can be
concatenated (the header once); `SpecId` carries the run name, so rows do not collide. Run
Percolator once per settings group, not across groups with different search spaces: the
`chargeN` columns follow the charge range, glyco PINs have another schema, and one Percolator over
groups with different search spaces controls the FDR only overall. Combine groups at the
peptide, protein or quantification level.

## 1d. Decoy databases (`andes database`)

`andes database` builds the decoys of a study or cohort once, so every search of it uses the same
decoys, and reports how many decoy peptides equal a target peptide:

```bash
andes database --fasta human.fasta --output td.fasta \
    [--enzyme trypsin] [--enzyme-specificity fully] [--min-length 6] [--max-length 50] \
    [--max-missed-cleavages 2] [--check-digest lysc/fully/7-30/2 ...] \
    [--decoy-strategy shuffle] [--decoy-prefix XXX_] [--decoy-suffix S] [--threads N]
```

**Decoy key.** The decoys depend on the target proteins, the decoy strategy, seed, prefix and
suffix, and on the digests the peptide-level decoy check covers (enzymes, specificity, peptide
lengths, missed cleavages): the check redraws every decoy peptide those settings enumerate that
equals a target peptide. That is the decoy key. Modifications, tolerances, charges, the
instrument and every other search setting are not part of it, so runs with different
modifications (a phospho and a full-proteome arm) can share one database. The candidate index
stays keyed by the search settings (`--index-cache-dir`, §1c). Every search logs the key of its
decoys (`decoy key <32 hex>`), whether it generated them or read them; pool FDR only over runs
with one key.

**Digests.** The digest options take the search's names and defaults. The decoys are built for
that digest; each `--check-digest ENZYMES/SPECIFICITY/MIN-MAX/MISSED` adds a digest of the cohort
whose decoy peptides are also checked against its target peptides. A database built for trypsin
alone and searched with Lys-C keeps more decoy peptides equal to a target than one checked for
both. Give the digest a `--glyco` search resolves (3 missed cleavages unless set).

**Files.**
- `td.fasta`: the targets as read (accession, description, residues) in input order, then the
  decoys.
- `td.database.parquet` (`andes.database.schema` 1.0): one row per digest, `role` (`build`, then
  `check`), `enzymes`, `specificity`, `min_length`, `max_length`, `max_missed_cleavages`;
  key-value metadata `decoy_strategy`, `decoy_seed`, `decoy_prefix`, `decoy_suffix`,
  `targets_sha256`, `fasta_sha256`, `decoy_key`, `targets`, `decoys`, `andes_version`.
- `td.overlap.parquet` (`andes.decoy_overlap.schema` 1.0): one row per digest and peptide length,
  the digest columns, `length`, `target_peptides`, `decoy_peptides` and `shared_peptides`
  (distinct decoy sequences equal to a target sequence, I = L); metadata `redrawn` and `left`, the
  decoy peptides the check redrew and the ones still equal to a target, which the search scores
  as targets.

**Searching it.** Give `td.fasta` as `--database`. When `td.database.parquet` is beside it, the
search reads the targets and decoys as written and generates none; the PIN and TSV are the same,
byte for byte, as those of a search of the target FASTA with the same key. The search stops, naming
each setting that differs, when `td.fasta` changed after it was written, when its
`--decoy-strategy`, `--decoy-seed`, `--decoy-prefix` or `--decoy-suffix` differ, when its digest
is none of the table's, or with `--annotations`. Only FASTA input is read; a FASTA whose entries
already carry the decoy prefix or suffix is refused.

---

## 2. Modifications

The modifications are two lists, `--fixed-mods` and `--variable-mods` on the command line or
`search.fixed_mods` and `search.variable_mods` in the config file (§1b). Each item is
`Name (sites)`; the command line takes a comma-separated list
(`crates/model/src/modification/spec.rs`).

```bash
andes ... --fixed-mods "Carbamidomethyl (C)" \
  --variable-mods "Oxidation (M), Phospho (STY), Acetyl (Protein N-term), Gln->pyro-Glu (N-term Q)"
```

| Part | Rule |
|---|---|
| Name | A UNIMOD name (`Phospho`, `TMT6plex`, `Gln->pyro-Glu`, `GG`, `Label:13C(6)15N(2)`) or accession (`UNIMOD:21`), any case. The mass, the accession written in the outputs and the name written in the outputs come from the bundled UNIMOD table (`resources/unimod.obo`). A few names other tools use are also accepted (`resources/unimod_aliases.tsv`): `GlyGly` (`GG`), `Deamidation` (`Deamidated`), `TMT10plex` and `TMT11plex` (`TMT6plex`), `TMT16plex` and `TMT18plex` (`TMTpro`). An unknown name is an error that suggests close names. |
| Sites | Residues (`STY`: one modification per residue); `N-term`, `C-term` (the peptide terminus, any residue); `Protein N-term`, `Protein C-term`; or a terminus followed by residues (`N-term Q`: Q at the peptide N-terminus; `Protein N-term M`). UNIMOD's `Any N-term` and `Any C-term` are the same as `N-term` and `C-term`. Residues are upper-case one-letter codes. |

- **Defaults.** Without `--fixed-mods`: Carbamidomethyl (C), and when the run is found to carry
  a TMT or iTRAQ tag (`--protocol TMT` or `iTRAQ`, `--tmt`, or `--protocol auto` reading its
  reporter ions) the tag on K and
  the peptide N-terminus. Without `--variable-mods`: Oxidation (M) and Acetyl (Protein N-term).
  A given list replaces its default (a `--variable-mods` list leaves the fixed default, and the
  tag, in place), so a `--fixed-mods` list for a labelled run names the tag too, and a warning
  says when it does not; `--variable-mods ""` or `variable_mods: []` searches no variable
  modification.
  The built-in defaults carry the masses 57.02146, 15.99491 and 42.010565 Da; the same names
  in a list take the UNIMOD masses (57.021464, 15.994915, 42.010565 Da).
- **Limit.** `--max-mods` (default 3) bounds the variable modifications per peptide.
- **Conflicts.** A fixed and a variable modification on the same residue and position are
  rejected.
- **Command line and config.** A list on the command line replaces the same list of the config
  file; the other list keeps the config's value.

### Config-only settings

In the config file an item is either the command-line string or a map. A map names the
modification with `name` (as above) and `sites`, or with `mass` (a custom mass shift in Da, not
looked up; `name` is then a free label, written in the outputs, with no accession). A map whose
`name` is `Name (sites)` needs no `sites` key. The map also takes:

| Key | Meaning |
|---|---|
| `neutral_loss: [m1, …]` | Neutral-loss masses (Da) predicted for this mod's fragment ions. Nothing is taken from UNIMOD: without the key no loss ions are predicted. |
| `loss_class: glyco\|phospho\|sulfo\|generic` | Pool the mod's loss ions with others of the class; `generic` when `neutral_loss` is given without it. |
| `restrict_to: annotated\|any` | `annotated` restricts a **variable** mod to the residues a UniProt XML database annotates with a modification of the same mass ([§1a](#uniprot-xml-databases)). `any` (default) applies it to every matching residue. |
| `cleavage: blocked\|kept` | `blocked`: the enzyme does not cut at a residue carrying this mod, so it is never placed on the residue a peptide was cleaved at (the C-terminal K/R under trypsin), except at the protein's own terminus. Use it for modifications present before digestion that block the protease: acetyl-, succinyl- and other lysine acylations, GlyGly, di- and trimethyl-K. Not for labels added after digestion (TMT, reductive dimethylation). `kept` (default): no restriction. |
| `diagnostic_ions: [mz1, …]` | Singly charged ions the mod gives off when fragmented, such as the immonium ion of the modified residue. Not used in scoring: evidence for which modification a site carries (see [site identity](#site-identity-occupancy-and-which-modification)). Examples (HCD): acetyl-K `143.1179, 126.0913`, trimethyl-K `143.1543` (with `neutral_loss: [59.0735]`, trimethylamine), succinyl-K `201.1234, 184.0968`, GlyGly-K `215.1502, 198.1237`, phospho-Y `216.0426`. |

The settings apply to every site of the item. `andes inference` and `andes quant finalize`
read the same keys from the search's config with `--config`.

### Example (a) — the defaults

```bash
andes --spectrum run.mzML --database human.fasta --output-pin run.pin
```

is the same search as `--fixed-mods "Carbamidomethyl (C)" --variable-mods "Oxidation (M),
Acetyl (Protein N-term)"` up to the UNIMOD masses above. To search without the protein
N-terminal acetyl: `--variable-mods "Oxidation (M)"`.

### Example (b) — TMT 10-plex on K and the peptide N-terminus

```bash
andes ... --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" --max-mods 2
```

`TMT10plex` resolves to the same record (UNIMOD:737, 229.162932 Da). Add `--protocol TMT` to
select `hcd_qexactive_tryp_tmt` (§7). With the default fixed list, `--tmt tmt10` adds the tag
itself.

### Example (c) — Phosphorylation on S, T, Y with the phosphate loss

```yaml
search:
  max_mods: 3
  variable_mods:
    - Oxidation (M)
    - {name: Phospho, sites: ST, neutral_loss: [97.976896], loss_class: phospho}
    - Phospho (Y)
```

On the command line, without the loss: `--variable-mods "Oxidation (M), Phospho (STY)"`. Add
`--protocol phospho` to prefer a phospho model (e.g. `hcd_qexactive_tryp_phosphorylation`).

### Example (d) — GlyGly (ubiquitin remnant) on K, blocking cleavage

```yaml
search:
  variable_mods:
    - Oxidation (M)
    - {name: GlyGly, sites: K, cleavage: blocked, diagnostic_ions: [215.1502, 198.1237]}
```

### Example (e) — A custom mass

```yaml
search:
  fixed_mods:
    - Carbamidomethyl (C)
    - {name: MyTag, mass: 123.4567, sites: N-term}
```

### Example (f) — Phosphorylation only at UniProt-annotated sites

```yaml
search:
  variable_mods:
    - Oxidation (M)
    - {name: Phospho, sites: STY, restrict_to: annotated}
    - {name: Acetyl, sites: Protein N-term, restrict_to: annotated}
```

Search it against a UniProt XML database: `--database uniprot_sprot_human.xml.gz`. Add
`--uniprot-evidence curated` to also use sites UniProt annotates by similarity. Against a FASTA,
the restricted mods are never placed and andes warns.

### Glycopeptides

`--glyco` takes the glycans from its glycan database (`--glyco-species`, `--glyco-glycan-gdb`),
not from these lists; the lists set the modifications of the peptide backbone, as in any
search (e.g. `--glyco --glyco-species human --variable-mods "Oxidation (M)"`).

### Crosslinkers (`--xl`, experimental)

The crosslinker is written like a modification, `Name (sites)`: a reagent name or alias, or
the UNIMOD name or accession of its intact cross-link, then optional sites
(`--xl "DSSO (K, S, T, Y, Protein N-term)"`). Without sites the reagent's usual ones apply.
`N-term` is every peptide N-terminus (synthetic peptide libraries); a heterobifunctional
reagent separates its ends with `/`. The reagents are the entries of
`resources/crosslinkers.yaml` (name, aliases, XLMOD accessions, default sites, and masses as
UNIMOD records or compositions with their source); a reagent can also be named by its XLMOD
accession (`--xl XLMOD:02126`). The config key is `search.xl`: the same string, or an entry of
that file's schema for a reagent the table lacks (see `config.example.yaml`). An SDRF
`comment[cross-linker]` cell (`NT=DSSO;AC=XLMOD:02126;CL=yes;TA=K,S,T,Y,nterm;MH=54.01;ML=85.98`)
sets the crosslinker below the command line and the config file: the reagent by `AC`, then
`NT`; `TA` replaces the sites (`nterm` is the protein N-terminus); `CL`, `MH` and `ML` are
checked against the reagent. Monolinks are variable modifications, by UNIMOD record or as
`reagent:quencher`, e.g. `--variable-mods "Xlink:DSSO[176] (K), DSBSO:water (K)"`.

Several crosslinkers are searched together as a `;`-separated list (`--xl "DSSO; DSBU"`), a
YAML list under `search.xl`, SDRF rows naming different reagents, or a row with several
`comment[cross-linker]` columns (PDH with DMTMM, which also forms zero-length links). Each linker is searched with
its own candidates, each spectrum keeps the CSM with the best pair score across them (its
`second` then also covers the other linkers' peptide pairs; a precursor without a charge keeps
the charge of its best pair score, and its `second` covers every charge tried), and the q-values
are computed
over all of them; the CSM table then adds a `crosslinker` column. Every listed linker enlarges the
target and decoy space: on the benchmark, DSSO data searched as `DSSO; DSBU` assigned 0–1.5 % of
its accepted CSMs to DSBU and found 1.6 % fewer true CSMs (DSBU data as `DSBU; DSSO`: 2.5 %
fewer), so list only the reagents in the samples.

| Reagent (aliases) | Intact Da | MS-cleavable stubs | Default sites | Masses from |
|---|---|---|---|---|
| DSSO | 158.0038 | alkene 54.0106, thiol 85.9826, sulfenic 103.9932 | K, Protein N-term | UNIMOD |
| DSBU (BuUrBu) | 196.0848 | Bu 85.0528, BuUr 111.0320 | K, Protein N-term | UNIMOD |
| DSBSO (Azide-A-DSBSO) | 308.0388 | alkene 54.0106, thiol 236.0177, sulfenic 254.0283 | K, Protein N-term | Kaake et al. 2014; Matzinger et al. 2020 |
| CDI | 25.9793 | amine 0, isocyanate 25.9793 | K, S, T, Y, Protein N-term | Hage et al. 2017 |
| DSS (BS3) | 138.0681 | | K, Protein N-term | UNIMOD |
| BS2G (DSG) | 96.0211 | | K, Protein N-term | UNIMOD |
| DSS-d4 (BS3-d4) | 142.0932 | | K, Protein N-term | Fischer et al. 2013 |
| DSS-d12 (BS3-d12) | 150.1434 | | K, Protein N-term | Walzthoeni et al. 2015 |
| BS2G-d4 (DSG-d4) | 100.0462 | | K, Protein N-term | Fiala et al. 2020 |
| BS2G-d6 (DSG-d6) | 102.0588 | | K, Protein N-term | Fiala et al. 2020 |
| DSA (DSA-12C6) | 110.0368 | | K, Protein N-term | Teixeira et al. 2019 |
| DSA-13C6 | 116.0569 | | K, Protein N-term | Teixeira et al. 2019 |
| EGS (sulfo-EGS) | 226.0477 | | K, Protein N-term | UNIMOD |
| DST (sulfo-DST) | 113.9953 | | K, Protein N-term | UNIMOD |
| DSP (DTSSP) | 173.9809 | | K, Protein N-term | UNIMOD |
| PhoX (DSPP) | 209.9718 | | K, Protein N-term | Steigenberger et al. 2019 |
| DMP | 122.0844 | | K, Protein N-term | UNIMOD |
| DTBP | 172.0129 | | K, Protein N-term | UNIMOD |
| DFDNB | 163.9858 | | K, Protein N-term | UNIMOD |
| BMOE | 220.0484 | | C | UNIMOD |
| SMCC (sulfo-SMCC) | 219.0895 | | K, Protein N-term / C | UNIMOD |
| SDA (sulfo-SDA) | 82.0419 | | K, S, T, Y, Protein N-term / any residue | Belsom et al. 2016 |
| EDC (DMTMM) | -18.0106 | | K, Protein N-term / D, E, Protein C-term | Leitner et al. 2014 |

The deuterated reagents and DSA-13C6 are the isotope-labelled forms of DSS, BS2G and DSA
that light/heavy designs mix with their light form (DSA-13C6 carries 13C instead of
deuterium, so its cross-links elute with their light forms): a table entry names its light form by `label_of`, and its
composition writes the heavy isotopes as `2H(4)` (also `13C`, `15N` and `18O`), which give
its mass. The light forms also answer to their `-d0`, `-H12` and `-12C6` names. Listing both forms
(`--xl "BS3; BS3-d4"`) searches each as its own linker, so each match is assigned to one
form in the `crosslinker` column; with `--lfq` the forms are quantified as the channels of one
labelled reagent family, lightest first (see *Labelled reagent families* under cross-link
quantification below). A custom
`search.xl` entry of `--config` names its light form by `label_of` too, by the name, an alias
or an XLMOD accession of another declared entry or of the table, and the forms of one reagent
are found among the declared linkers: a custom light entry named `BS3` and `BS3-d4` are two
forms of one reagent. Quantifying a single labelled reagent, `--lfq` traces the isotope
envelope of the light atoms of its cross-links; its heavy atoms are taken as fully enriched,
as its mass is, and the `formula_c` to `formula_s` columns of the match table count them as
their element.

MS-cleavable linkers take their candidate pairs from the reporter doublets of the cleavage
stubs; non-cleavable linkers from open-mass retrieval on the fragment-ion index (one peptide by
the fragments that do not carry the link, its partner by the remaining precursor mass). Both
link classes are scored by the pair score `min(alpha, beta)`, and the q-values rank a CSM by
`min(alpha, beta) + 0.3 × (min(alpha, beta) − second)`, where `second` is the best pair score of
a different peptide pair for the spectrum (the `score` column), less 15 for a half pair (one
peptide by its doublet, the other by mass) of a triply charged precursor; for an MS-cleavable linker each
peptide's score is credited 3 per cleavage-stub ion of it found in the spectrum (its mass plus
a stub, at a charge below the precursor's). Precursors are matched at isotope offsets 0 to 2.
Peptides that differ only by I and L give the same fragments, so they are one candidate, listed
in the proteins of all of them, and reported by the sequence that sorts first; when a linker end
reacts with one of I and L and not the other, their link sites differ and they stay apart. A
candidate is a target or a decoy per link site: a site is a target hypothesis when an
occurrence of the peptide in a target protein carries it (or, when I and L stay apart, an
occurrence of its I/L twin), and the residue-pair and protein-pair keys name the target
proteins of a target site and the decoy proteins of a decoy one. A link on the peptide's last
residue (a lysine) names only the proteins the peptide ends: a linked lysine blocks trypsin, so
it ends a peptide only at a protein C-terminus. A link is intra-protein when one protein can
hold both peptides with their links there (a protein N-terminal site only where the peptide
starts the protein, a last-residue site only where it ends it). Candidate pairs
of equal pair score are ordered by doublets on both peptides, then the stronger peptide, then
the isotope offset nearest 0, then a hash of the sequences, so a tie is never settled by
database order (decoys follow the targets there). The CSM table's `second_pair_score` and
`second_pair` columns describe that runner-up: its pair score, and its TT/TD/DD class with its
two sequences (`TD:PEPTIDEK--SEQK`).
In an MS2 search of files with MS1 scans (mzML, Thermo `.raw`), a precursor m/z moves to the most intense MS1 peak within
25 ppm when that peak is at least 3 times the reported one: an Orbitrap at times reports a weak
side peak about 20 ppm off an intense ion as the precursor. With several FAIMS compensation
voltages, each MS2 scan reads the latest MS1 scan at its own voltage.
When S, T or Y are among the sites of an amine-reactive end (`--xl "DSSO (K, S, T, Y, Protein N-term)"`),
a link on one of them costs 12 against a link on K, as xiSEARCH penalises these side reactions.
q-values are computed per link
class (the `link` column): `intra` (two peptide sequences of one protein) and `inter` take
`max(max(TD - DD, DD) + 1, 2) / TT`. TT with one wrong peptide number about TD - 2 DD and TT
with two wrong peptides about DD, so the estimate never falls below DD when TD happens to be
small; `homotypic` (the same peptide sequence on both sides, a homodimer
or one peptide paired with itself) takes `max(DD + TD + 1, 2) / TT`, because a random homotypic
match pairs a peptide with itself and is TT or DD with equal odds but never TD. Two different
peptides linked at the same or the next residue of one protein (overlapping or abutting
peptides, as `P1:152 -- P1:152` or `P1:92 -- P1:93`) are homotypic too: one chain cannot hold
them unless its sequence repeats, and as intra links they carried every entrapment hit among
the intra residue pairs at q ≤ 5 % of a proteome-wide DSS search. The ground-truth
benchmark for these choices (eleven runs, four datasets) is in `docs/benchmarks/xl/`.
A residue pair takes the score and link class of its CSM with the lowest q-value (the higher
score breaking a tie), and a protein pair those of its residue pair with the lowest q-value,
not those of the highest score: one residue pair can hold CSMs of two classes (an intra-link
and the homotypic link of the same two sites, a missed-cleavage variant; an inter-link and a
near-copy one), and with `--rescore` the classes are on different scales. Protein-pair
q-values are computed for `inter` protein pairs only; the `.xl.ppi.tsv` row of any other
class has the q-value `NA`.

**Rescoring (`--rescore`).** With `--xl --rescore` the matches of the search are rescored with
Percolator, on the native engine of PSMs with `--threads` threads; the scores are identical for
every thread count. It is the model set of
`andes cohort xl-fdr`, applied to one search's `<base>.xl.pin`. Each model is an ensemble: the
engine runs 10 times on the same PIN with consecutive seeds, from 42 (`andes cohort xl-fdr`
starts at its `--rescore-seed`, 42 by default), and a match's score is the mean of the 10 runs'
scores. The first seed must be one the engine accepts, 1 to 20000, and the seeds after 20000
continue at 1: from 19995 the runs use 19995 to
20000 and 1 to 4, as the log line names them. One run's scores depend
on its seed through the cross-validation folds (each fold's scores are rescaled by that fold's
own decoys, few in a small pool), and the mean of 10 runs has about a tenth of one run's seed
variance. One model scores the intra-protein links with every PIN feature; one scores the
inter-protein links
without the features that compare the match with the runner-up pair of its spectrum (with
them a model separates target-decoy from false target-target inter-links). Every model trains
on the fragment-evidence columns (below), with `--predict ms2` the separate `inter_ambiguous`
model too. Inter-links with
a peptide that has a near-identical copy (two substitutions, I = L) in another target protein
of the searched database are first moved to `inter_ambiguous`, which gets no q-value: its
rows are written with their score and the q-value `NA`, and none of them is accepted, at the
CSM, residue-pair or protein-pair level (nor by `--xl --lfq`). The protein a decoy was made
from does not count as another protein of that decoy: with `--decoy-strategy mutate` every decoy
is a near-copy of its own source. Their errors are mostly
near-copies of the true partner, which no decoy resembles, so no TT/TD/DD count estimates
them (below). With `--predict ms2` they still get a model of their own without the
fragment-intensity features, for the score they are written with. This split runs before any
model is trained, so it applies even when no model is (too few decoys, below). A residue pair
or protein pair that also holds an `inter` CSM is led by it and keeps its q-value; one led by
an `inter_ambiguous` CSM has none. Every model
trains on all matches of the search, whatever their class, and replaces the score of its own
classes only; homotypic links keep the pair score, and so does a class without a
target-target match, with one log line (and every class, with one line, when the search has
no target-target match at all). When the search has fewer than 6 decoy matches (TD and DD) no
model is trained and every match keeps the pair score, with one log line: the engine
rescales each of its 3 cross-validation folds by that fold's decoys and needs at least
2 in each. A model the engine cannot train (too few confident targets, or targets and decoys
separated perfectly, in any of its 10 runs) leaves its classes on the pair score with a warning
that suggests pooling more runs with `andes cohort xl-fdr`; a mean
of fewer runs is never used. A match that not every run scored gets the score `-inf` and no
q-value, and is not counted in its class's TT/TD/DD estimate, so it cannot change the q-values
of the scored matches.
The q-values stay this section's TT/TD/DD estimates per link class, now ranked by the
Percolator score; there is no Percolator q-value
or PEP, so `--psm-fdr` and `--pep` stay errors with `--xl`. In `<base>.xl.tsv`, `score` is the
score the q-values rank by, `score_source` says `pair` or `percolator`, and `search_score` is
always the pair score: `andes cohort xl-fdr` pools on it, and `--xl --lfq` picks the best
match of a peptide pair and breaks ties by it, so quantification does not depend on the scale
a model gives a class. The hidden `--xl-rescore-intra` and `--xl-rescore-inter` of earlier
versions, which trained one class at a time on an external Percolator, are gone.
`--rescore` stays opt-in for cross-links: its gain was measured only on high-resolution
Orbitrap data, and the matches the fragment evidence adds are false more often than the rest.
On the eleven benchmark runs, over three sets of seeds, the models accepted 20,670-20,781 true
CSMs at 1 % with the fragment evidence against 18,620-18,686 without it and 17,132 for the pair
score (more than the pair score on every run and set of seeds, and on four held-out runs), at a
pooled false share of 1.03-1.07 % against 0.82-0.84 % without it and the pair score's 1.06 %.
The inter-links accepted at 1 % were 1.70-1.75 % false with the fragment evidence: the pair
score's level (1.74 %) and above the nominal 1 %, against 1.28-1.34 % without it. All of this
was measured without `--predict ms2`; the fragment-evidence columns together with its
fragment-intensity features (a search with an MS-cleavable linker) are untested.
`inter_ambiguous` gets no q-value because no decoy-based estimate held its false share near
the cut. On the eleven benchmark runs, with the ensemble's scores over three sets of seeds
(before the models used the fragment evidence),
the near-copy CSMs accepted at 1 % were false in up to 6.6 % on their own class's decoys, in
3.7-7.8 % when pooled with `inter`, and more when ranked on `inter`'s curve. Without a
q-value, every class, `inter` and `inter_ambiguous` together, and the whole list stayed within
0.3 points of the pair score's own false shares (with no near-copy split) on every run and set
of seeds, and so they did on four held-out runs checked once afterwards; the cost is about
550 true CSMs over the eleven runs, all from near-copy CSMs that their own class accepted
above 1 %. Without `--rescore` there is no split: the near-copy CSMs stay in `inter`, where the
pair score accepts them at a false share of 1.8-7.6 % within its 1 % cut, a known issue.

**Fragment evidence in the cross-link PIN.** Besides the pair-score features, every row of
`<base>.xl.pin` has 20 fragment-evidence columns. With `--rescore` (and in `andes cohort
xl-fdr`) every rescoring model trains on them, the inter-link models included; without it the
matches are ranked by the pair score and the columns are only in the PIN, for an external
Percolator. They are computed on the chosen
pair, each peptide with the link on it (`alpha` the higher-scoring peptide, `beta` the other),
matching b/y ions within the tolerance of the linear PIN features. A fragment without the link
is predicted at 1+; a fragment that carries the intact link (and so the partner peptide) at 1+
up to one below the precursor charge; a fragment with a cleaved stub at 1+. On a spectrum the
scoring model deconvolutes, a multiply charged fragment whose isotope peaks were resolved has
already been moved to its 1+ m/z and matches there; the higher charges match only the peaks
left in place.

| Columns | Value |
|---|---|
| `alpha_frag_matched`, `beta_frag_matched`, `min_frag_matched` | backbone positions matched by a b or y ion, per residue |
| `alpha_frag_linked`, `beta_frag_linked`, `min_frag_linked` | share of the positions whose fragment carries the link that are matched |
| `alpha_frag_ion_current`, `beta_frag_ion_current`, `min_frag_ion_current` | intensity of the peaks the peptide's fragments match, each peak once, over the spectrum's |
| `alpha_frag_ladder`, `beta_frag_ladder` | longest run of matched b or y positions, per residue |
| `alpha_frag_unique`, `beta_frag_unique` | mean over matched ions of 1 / (1 + the other theoretical fragments of the peptide and all of its partner's within tolerance of the peak) |
| `alpha_frag_rank`, `beta_frag_rank` | mean intensity rank of the matched peaks (the number of ranked peaks of the spectrum, those kept after filtering, + 1 without a match) |
| `alpha_frag_ppm`, `beta_frag_ppm` | mean absolute ppm error of the 7 most intense matched ions (without a match, the largest error a match could have: the tolerance in ppm, or a Da tolerance in ppm at the peptide's lowest fragment m/z) |
| `frag_ppm_diff` | absolute difference of the two peptides' mean signed ppm errors over their 7 most intense matches (when a peptide matches nothing, the largest the difference can be: the sum of the two peptides' largest errors) |
| `pair_frag_ion_current` | intensity of the peaks either peptide matches, each once, over the spectrum's |
| `shared_frag_ion_current` | intensity of the peaks both peptides match over that of the peaks either matches |

`andes cohort xl-fdr` refuses to pool a cross-link PIN written before these columns existed
with one that has them, naming the older PIN: its rows carry no fragment evidence to fill in,
so search that run again.

**The match table as Parquet.** Every `--xl` search also writes `<base>.xl.csms.parquet`
(schema key `andes.xl_csms.schema`). It has one row per spectrum with a match, decoys
included, and so the same rows as `<base>.xl.tsv`, but keyed by `run` and `spectrum` (its
title), with `spec_id` (the PIN's), `scan` and `rt_s`. Further columns:

- `charge`, `precursor_mass`, `mono_mz` (the monoisotopic ion of the matched pair),
  `isotope` and `precursor_err_ppm`;
- `crosslinker`, `class`, `link` and `pair_kind`;
- the scores `pair_score`, `score`, `score_source` and `search_score`, and the match's
  `q_value`;
- `formula_c`, `formula_h`, `formula_n`, `formula_o` and `formula_s`;
- per peptide (`alpha_` and `beta_`): `peptide` (bare), `peptidoform` (with its
  modifications), the 1-based `site`, `site_kind`, `site_margin`, `proteins` (every protein
  of the peptide, target and decoy, joined by `;`), `decoy` and `score`. The `residue_pair`
  and `protein_pair` keys and the PIN's `Proteins` column name only the proteins that can carry
  the link at its site and are of the site's kind (a target protein for a target site);
- `residue_pair` and `protein_pair` with their q-values (`residue_pair_q`, and
  `protein_pair_q` for inter-protein links).

A null is an `NA` of the TSV, an unscored match's `-inf` score, or a link-site margin that
is not finite. Decoy residue and protein pairs have q-values of their own, so a reader that
accepts cross-links also requires `class` `TT`. A match without a `q_value` (unscored, or an
`inter_ambiguous` near copy) has no `residue_pair_q` or `protein_pair_q` either, even when an
eligible match shares its pair, and only an inter-protein match has a `protein_pair_q`. `run` is the spectrum file's name without its
extensions (`a.mzML.gz` is `a`), as in the quantification tables, and `formula_c` to
`formula_s` are the elemental formula of the cross-linked pair (a linker defined by a mass
alone counts as averagine atoms of that mass, and the heavy isotopes of an isotope-labelled
linker count as their element).
This table, the cross-link TSVs, the cross-link PIN and the CSM table of
`andes cohort xl-fdr` are written beside their path and renamed into place, so a run that
stops leaves none of them half-written for a later step to read.

---

### Cross-link quantification (`--xl --lfq`, experimental)

`--xl --lfq` quantifies the cross-linked peptide pairs of a search from their MS1 signal, and
`--mbr` adds the runs that did not identify them. It is label-free and works with any linker
`--xl` searches. When the declared linkers are the forms of one isotope-labelled reagent
(`BS3; BS3-d4`), it quantifies them as the channels of a labelled reagent family instead
(below), and the run log says which mode it is in with one line, for example
`quantification: labelled reagent family DSS: channel 1 DSS (+138.068 Da), channel 2 DSS-d4
(+142.093 Da); 2H enrichment 0.99`, or `quantification: label-free`. `--rescore` is not needed.

**What is quantified.** The target cross-link spectrum matches whose own q-value and whose
residue pair's q-value are both at or below `--xl-fdr` (default 0.01). The q-values are those
of the search itself, rescored with `--rescore`. A search of one purified protein or complex
holds too few cross-links for the pair score alone to accept many of them, and often too few
decoys for a model of its own (fewer than 6 keep the pair score), so there the q-values of
`andes cohort xl-fdr`, which rescores the matches of all runs together, are the better
source: run it on the search's `<base>.xl.tsv` and pass its output base as `--xl-cohort-fdr`.

```bash
andes --spectrum a.raw --spectrum b.raw --database db.fasta --xl "BS3" --output-pin out/s.pin
andes cohort xl-fdr out/s.xl.tsv --output out/cohort
andes --spectrum a.raw --spectrum b.raw --database db.fasta --xl "BS3" \
  --lfq --mbr --xl-fdr 0.05 --xl-cohort-fdr out/cohort --output-pin out/q.pin
```

**Measurement.** A cross-linked pair of 3-8 kDa has a wide isotope envelope whose
monoisotopic peak is weak, so the isotopes that hold 95 % of the envelope (4 to 14) are traced,
with the envelope computed from the elemental formula of both peptides, their modifications
and the linker. The elution peak is found on a pattern signal: per MS1 scan, the least-squares
amplitude of the envelope in the isotope intensities times their squared cosine, so that a
scan where one isotope alone has signal counts for little. The peak is integrated one full
width at half maximum of the run's peaks to either side of the apex, or to a valley before
that; the reach is the same for every feature of a run, because bounds read from a feature's
own profile are narrower for a weak feature, whose flanks are lost in noise first. The area
of each isotope is a censored (Tobit) fit: the amplitude of a Gaussian of the run's peak width
at the apex, times its area within the bounds, where a scan of the peak without a centroid
at that isotope counts as a value the run's detection curve would not have recorded, not as
zero; a recorded scan counts by its deviation from the Gaussian, with the noise of an
intensity at the detection threshold. Near the detection limit the flanks of a peak go
unrecorded; read as zeros they made weak features read low, by up to half, and left out they
made noise read high, because the centroids that remain are the upward fluctuations. The
quantity is the amplitude of the envelope in these
isotope areas: the median of the area-to-envelope ratios of the isotopes, each weighted by
its share of the envelope, which neither an isotope that another ion adds signal to nor one
below the detection limit moves. It is divided by the share of the envelope that was traced.
The isotope pattern itself is checked on the recorded areas (the traces integrated over the
bounds), not on the censored ones: `cosine` and `--lfq-min-cosine` judge what the scans hold,
so a pattern that only the model would complete is not taken for the ion's.

Nothing about the chromatography or the detector is a parameter. The width of the elution
peaks of each run is estimated from the autocorrelation of the pattern traces around its
identifications, which noise between scans does not change. It sets the smoothing (half a
peak standard deviation), the search for the apex (the MS2 spectrum of a match was taken
while its precursor eluted, so the apex is looked for within a peak width of it), the
integration bounds and the extracted window. The detection curve of each run, the chance that a
centroid of a given mean intensity is recorded, is read from the same features: where the
strongest isotope is at least 10 detection limits high (the detection limit of a scan is the
lowest intensity it records, its 5th percentile), it predicts every weaker isotope of the scan
through the envelope, which needs no model of the elution peak. The share of those predictions
that the scan records is fitted with a log-normal threshold, in detection limits, a floor, the
share recorded whatever the ion gives because another ion falls within the tolerance, and a
dropout rate, the share missed however strong the ion is. Without the dropout rate, every
missed scan of a strong peak counted as an intensity below the threshold and pulled the area
down, which made transfers read low by up to a third of a log2 unit. On the Orbitrap Fusion
Lumos runs of the HSA dilution the threshold is 2.7 to 3.3 detection limits with a log standard
deviation of 0.65 to 0.78, the floor 0.13 to 0.28 and the dropout rate 0 to 2.6 %: an isotope
predicted at the 5th percentile is mostly missed, and one at ten times that is nearly always
recorded. The censored fit takes a missing centroid as an intensity below that threshold, with
that noise, or as a dropout. On the Q Exactive HF-X runs of the Clasen benchmark the threshold
is 1.3 detection limits.
A run whose identifications are too few to give its own width or curve, such as the lowest
load of a dilution, takes what it lacks from all runs of the experiment together (the median
width, and the curve fitted on the counts of every run, which are in units of each scan's own
detection limit), and says so in the log. When no run gives them, nothing is quantified, with a
warning.
`--lfq-rt-window` and `--lfq-gaussian-width` replace the window and the smoothing; `--lfq-tol`
and `--lfq-min-cosine` apply as for linear peptides.

**Elution groups and link sites.** Two matches of one peptide pair that differ in the linked
residues have one mass. They are one elution peak when the spectra could not tell the sites
apart, and two peaks when the pair exists as two site isomers. With two or more runs, the runs
are therefore put on a common time scale first, and the features of all matches of a peptide
pair, whatever their sites and charge, are grouped on it: features closer than the width of a
peak plus the alignment error are one elution group, and a group is measured once per charge
and run. A group is *site-resolved* when the matches that place their link decisively agree on
the link sites, at least one does, and no other group of the peptide pair on the same time
scale has more support for those sites (more runs with a decisive match, then more runs with any
match, then the better score of a decisive match; with equal support neither group is
site-resolved). Runs that the alignment cannot join, and their groups, do not compete. The lead counts the search's penalty on S, T and Y, so a lysine
that the spectrum cannot tell from a neighbouring S, T or Y is still decisive. A match places its link decisively when its best link site scores at least 4 points
better than any other site of the same peptides; the cross-link search writes this lead as
`alpha_site_margin` and `beta_site_margin` to `<base>.xl.tsv` (`NA` for a peptide with one
link site). The 4 points come from a synthetic peptide library with designated link residues,
where matches below them named the right residue in 71 % of cases and matches above it in
99 %; a match below them neither confirms nor contradicts the sites of its group. Every other group keeps the sites its matches name, with all of them in
`site_candidates`, but is not part of a residue pair's quantity: it is a site isomer that
the spectra do not place.

**Alignment.** The common time scale is fitted jointly over the runs (`quant::align`) on the
linear peptides identified in the same spectra, since cross-links alone are too few to align a
run. A linear peptide is an anchor only when it has no variable modification, because a
modified peptide, such as one that carries the linker's mono-link, has positional isomers of
one mass like a cross-link has, and it enters with the apex of the largest feature among those
around its matches, because an abundant peptide is fragmented again and again along a tail of
minutes. Where these peptides are too few to align every run, as for a small protein, the
cross-link features join them as anchors, by the sites and charge their matches name. A second
fit adds the elution groups as anchors and predicts where each is found in the runs that lack
it. A run with fewer than 50 anchors, such as the lowest load of a dilution, is left out of the
joint fit and placed afterwards by a straight line through its anchors whose time the other
runs give (the median of the pairwise slopes, which a few wrong anchors do not move), when it
has at least 10 of them; its residual width is that of the line. Runs that share too little to
be placed, such as two samples of different proteins, get no transfers.

**Match between runs.** With `--mbr`, every charge of an elution group is looked for in each
run where it has no feature: at the apex of another charge of the group in that run when there
is one, else around the predicted retention time, with a prior whose width combines the
uncertainty of the prediction and the peak width. Each transfer competes with the stronger of
two decoy features, measured the same way, each the null of one way a transfer goes wrong. The
envelope at a shifted mass, the decoy of an identified feature, meets the ions that sit at a
random m/z, as an unrelated ion can sit at the transfer's own. The transfer's own isotope
traces read with the shares of its envelope reordered (first, last, second, second to last, …)
meet noise that the envelope fits by chance. Neither alone is exchangeable with an absent ion:
an unrelated ion at the transfer's m/z has an isotope pattern of its own that fits the true
envelope better than the reordered one, and the shifted mass rarely holds the noise at the
transfer's m/z. The stronger of the two keeps the competition conservative against both. The
score is the cube of the cosine between the isotope areas and the envelope, times the prior at
the apex, times the square root of the relative apex height. The competition is held within each
sample: with `--sdrf`, the runs of one `source name` compete together, so that a weak replicate
is judged with the others of its sample; without an SDRF, or for a run the SDRF does not list,
each run competes alone. The q-value of a value says what share of its sample's values at or
below it may be false, so a run of another sample, which lacks the cross-links of the others,
does not raise the q-values of the rest. The q-value of that competition is `quant_q`, and a
transfer is an accepted quantity at `--quant-transfer-fdr` (default: `--quant-fdr`, 0.05). The
same mass at a shifted retention time is not used as a decoy: site isomers have that mass and
elute elsewhere in the gradient.

The q-value of a competition is (decoy wins + 1) / transfer wins at its best rank, so a
competition reaches 0.05 only where about 20 transfers per decoy win, plus 20, rank above a
score. A decoy win at the top does not stop a run: with one decoy above 40 transfers, all 40
have q = 2 / 40 = 0.05, although no transfer ranks above the first decoy win. Without an
SDRF each run competes alone; replicate injections of one sample should share their SDRF
`source name`, so that they compete together. Transfers into a run of another sample or of
another fraction are mostly ions that are absent there; their decoys win near the top and no
transfer of that run reaches the threshold, which is the expected result, not a reason to
loosen it. The `xl-mbr` log warns once for the competitions where no transfer reaches
`--quant-transfer-fdr` and names up to five of them (it counts the rest), each with its
transfers attempted and measured, its transfer and decoy wins, its smallest q-value and the
counts at that rank, and how many transfers rank above its first decoy win (or that a decoy has
the highest score); `--verbose` logs these counts for every competition, with the number of its
transfers at the threshold.

One peak belongs to one elution group. The largest feature near a predicted retention time
can be the peak of another group of the same peptide pair, so among the rows of one charge and
run whose features are one peak (the apex of one lies within the bounds of the other), the
row with the best claim keeps it: an identification before a transfer, then the higher score,
then the apex closer to where it was looked for. The other rows are not accepted and name the
group that has the peak in `claimed_by`.

**Labelled reagent families.** Two to five forms of one reagent that differ only in their heavy
isotopes, a light reagent and its deuterated or 13C forms (`BS3; BS3-d4`, `BS3-d4; BS3-d12`,
`DSA; DSA-13C6`), are a labelled reagent family: a cross-link formed with each form is one
channel of the same cross-link, as in quantitative cross-linking with isotope-labelled
cross-linkers [cite:fischer2013_quantitative_xl]. The channels are ordered by the intact mass of
their form, lightest first, and channel 1 is the reference of the ratios. The search is the
same as without `--lfq`: each form is searched as its own linker and the q-values are pooled
over the forms. The per-linker lines of the run log and of `<stem>.statistics.log` (§3d) show
each form's share of the pooled estimate, since the pooled q-value can hide a higher false
share in the weaker channel. Then:

- **Channel RT shift.** Deuterated forms elute a little earlier. In each run, every ion
  identified in channel 1 and in another channel gives that channel one shift, profiled on the
  run's MS1 with both channels in the envelope model, within 3 elution-peak standard deviations
  of the difference between the apexes of the ion's own features in the two channels (or of
  its matches' retention times where a feature's isotope pattern does not fit): the
  best-scoring channel-1 match and the other channel's match nearest it. An ion gives no shift
  for a channel when a channel-1 match on another elution peak of the ion, such as another
  site isomer, lies nearer that channel's match. A channel with
  20 or more such links in the run takes their median (level `run`). A run with fewer takes the
  median over the links of all runs of the search when those are 20 or more (level `pooled`),
  and otherwise keeps 0 (level `none`). The log has one line per run
  (`run: channel RT shifts: DSS-d4 -2.85 s from 57 links identified in both channels`, or the
  pooled shift with the links of all runs and of this run). A family without deuterium
  co-elutes and is not fitted, with one line for the search. The elution groups of a family are
  formed on channel 1's time. A feature is put there at its ion's own profiled shift when, so
  shifted, it lies within one elution peak (the full width at half maximum, the grouping gap of
  one run) of where that shift was profiled, and at the run's shift otherwise. So an ion whose
  shift was profiled forms one group of its channels even in a run without a run or pooled
  shift, and another site isomer of the ion keeps its own group. Two groups' claims on one peak
  are compared there too: the feature of a row, that of its largest channel, counts with its
  bounds and apex less that channel's shift, so rows whose features are of two channels at one
  retention time are two peaks when their shifts put them apart. Rows whose features are of
  one channel are one signal at one m/z, and are one peak where their features overlap either
  there or as measured.
- **Joint fit.** Each row, one charge of an elution group in one run, is fitted once over the
  whole envelope of the cross-link with all channels in the model, each at its shifted apex.
  A channel is fitted at the ion's own profiled shift (level `ion`) when the ion has one and
  the row's apex lies within one elution peak of where it was profiled, identified or not;
  otherwise at the run's shift and level.
  A channel's envelope comes from the elemental formula of the cross-link with its form's heavy
  atoms, and its lower isotopologues (one or two label atoms short) from
  `--label-2h-enrichment-chemical` for 2H and `--label-heavy-enrichment` for 13C and 15N. The
  log warns when a form puts more than 1 % of its signal on isotopologues three or more label
  atoms short, which the model leaves out and which that channel then lacks. The channels
  overlap: a d4 monoisotope is 0.012 Da above the light M+4 (4 ppm at 3 kDa), one centroid
  on most Orbitrap scans, and the fit tells them apart by their envelopes, not by m/z.
- **Only identified channels are quantified.** A channel has a value in a row when a match of
  its form identifies the ion in that run within the row's extraction window, after the
  match's shift (the ion's own on the elution peak it was profiled at, as for the groups, else
  the run's). A channel without an identification stays in the fit, so its signal is not
  read as another channel's, but its row has no status, quantity or ratio. There is no match
  between channels.
- **Raw values.** Quantities and ratios are not normalised between channels or runs.
- **Monolinked species.** Matches that also carry a monolink of a form (the form's own, or that
  of another form, a mixed species) are not quantified, and are counted in one log line.

`--xl --lfq` refuses, each error naming its flag:

- linkers that hold two families, or a linker that is not a form of the family (`--xl`):
  declare the forms of one reagent alone;
- `--mbr`, which is not supported for a family yet;
- more than 5 forms;
- a form defined by a mass alone, one with 18O, one whose composition removes heavy isotopes,
  one whose atoms, counting each heavy isotope as its element, differ from another form's, or
  a labelled form of a labelled form, declared or bundled (from `--config`);
- forms more than 26 isotope spacings apart, which one envelope does not span, or less than
  half a spacing apart;
- forms k isotope spacings apart when two precursor isotope offsets the search tries differ by
  k, or when k or -k is itself an offset it tries (`--isotope-error`, 0 to 2 by default, so
  forms 1 or 2 spacings apart): a precursor of the lighter form picked at the higher offset
  would also match the heavier form at the lower one, and a monoisotopic precursor of one form
  would match the other form at offset +k or -k;
- `--lfq-tol` in Da;
- an SDRF in which some files lack a form that others declare in `comment[cross-linker]`
  (`--sdrf`): files that each hold one form are separate samples cross-linked with one
  reagent each, not a mixed light/heavy pair, and quantifying them as channels of one another
  would compare samples, not channels. A file of a mixed pair declares every form.

Without `--lfq`, `--xl "BS3; BS3-d4"` searches the forms as before.

**Tables.** `<base>.xl.features.parquet` has one row per charge of an elution group and run
with `run`, `precursor` (linker, peptides with link sites, charge, and `#n` for the n-th
elution group of a peptide pair that has several), `residue_pair`,
`protein_pair`, `link`, `crosslinker`, `elution_group`, `site_resolved`, `site_candidates`,
both peptides with their sites (`alpha_*` and `beta_*`: the two peptides in sorted order, as
in the keys, not the alpha and beta peptide of the search), `charge`, `mono_mz`, `evidence` (`identified` or `transferred`), `accepted`,
`claimed_by`, `apex_to_limit`, `apex_to_threshold`, `quantity`,
`quant_q`, `feature_score`, the anchor and apex retention times, the peak bounds, `cosine`,
the isotopes traced and found, and the scan, score and count of the identifying matches. Rows
that are not accepted stay in the table with their value. `apex_to_limit` is the height of the
strongest isotope at the apex over the detection limit of the apex scan (the lowest intensity
that scan records). Below about 7, more than 5 % of a Gaussian peak's area within one full
width at half maximum falls below the detection limit, and such values tend to read low; at
the lowest levels of a dilution series they are noise-dominated and read high. A filter on it
is a limit of quantification: it makes values more accurate and fewer. `apex_to_threshold` is
the fitted height of that isotope at the apex (from the censored quantity) over the run's
detection threshold there, the intensity the run records half of the time: below 1 the
feature is below the run's detection. Unlike `apex_to_limit` it needs no chosen cut, since the
threshold is measured per run; a filter on the transfers at 1 keeps the transfers the run
would detect.
Three columns name what a row can be rolled up into, so that a downstream tool can quantify
residue pairs, groups of site isomers and protein pairs from this table alone:
`elution_group_key` is the elution group (the sites it is reported with, and `#n` when its
peptide pair has several), the same for every charge and run of the group; an elution group
that is not site-resolved is the quantity of its site isomers together, which no residue pair
holds. A key is unique in the table and rows with one key are one elution peak. Groups are
formed among runs aligned together, so runs that are not aligned together never share a key,
whether or not they hold the same cross-link: their retention times cannot be compared. Across
such runs a site-resolved group is the same cross-link by its `residue_pair` and peptides, as
in the residue-pair table; a group that is not site-resolved cannot be matched.
`protein_pair_q` is the q-value of the protein pair of an inter-protein link (null for other
links, and for a protein pair with no q-value). `protein_pair_unambiguous` says whether the
sites the group stands for (its reported sites when it is site-resolved, else every
candidate) are all inter-protein links of `protein_pair`; a group whose candidates name two
protein pairs counts toward neither. A row counts toward its protein pair when it is
`accepted`, `protein_pair_unambiguous` and `protein_pair_q` is at or below the threshold of
the roll-up, which need not be `--xl-fdr`. With `--xl-cohort-fdr` the protein-pair q-values
are those of the cohort's `.xl.ppi.tsv`.
`<base>.xl.residue_pairs.quant.parquet` has one row per residue pair and run: `residue_pair`,
`protein_pair`, `link`, `run`, `quantity` (the sum of the accepted quantities of the charges
of the residue pair's site-resolved elution group; null where the run has none), `n_values`,
`n_identified`, `n_transferred` (the accepted values behind it) and `residue_pair_q`.
`<base>.xl.residue_pairs.quant.tsv` holds the same quantities as a matrix with one column per
run.

**Tables with a labelled reagent family.** `<base>.xl.features.parquet` (schema 1.3) has one
row per channel of each charge of an elution group and run, in channel order, with `channel`
(1-based), `label` (the channel's form), `channel_status`, `channel_q`, `quantity_se`,
`log2_ratio`, `log2_ratio_se`, `rt_shift_s` and `rt_shift_level`; without a family these
columns are null and the rows and their values are those of a label-free run. `crosslinker`
names the family. `mono_mz` and `n_isotopes` are the channel's own. An identified channel takes `scan`, `csm_score`, `n_csms`,
the feature columns (apex and bounds, `apex_intensity`, `cosine`, `n_isotopes_found`),
`apex_to_limit` and `apex_to_threshold` from the label-free feature of its best match; a
channel without an identification has scan 0, `n_csms` 0 and nulls there. `evidence`,
`quant_q` and `feature_score` stay the row's, so a channel without an identification is
written with `evidence` `identified` when another channel of its row is: its own evidence is
`channel_status`, which is `identified` (a match of the channel and a joint fit; the quantity
can be 0), `not_quantifiable` (a match, but no fit, or an envelope that does not match the
channel's pattern) or null (no match). `channel_q` is reserved for match between channels and
always null.

`quantity` is the channel's area in the joint fit: its amplitude times the peak's standard
deviation times √(2π), proportional to the ions of all of the channel's isotopologues. It is
comparable between the channels of one row, not with a label-free quantity, which is on the
scale of the traced isotopes. `accepted` holds when the row is accepted, the channel is
`identified` and its quantity is above 0. `log2_ratio` is the log2 of the channel's quantity
over channel 1's in the same row, for channel 2 and up when both are `identified` with a
quantity above 0, and when the family has no deuterium or the channel's `rt_shift_level` is
not `none`. `rt_shift_s` is the shift, in seconds from channel 1's apex, at which the joint
fit placed the channel, and `rt_shift_level` where it was learnt: `ion` (from the precursor's
own channels in this run), `run`, `pooled` or `none` (0, learnt nowhere); both are null on
channel 1 and on a row that was not fitted. A deuterated channel at level `none` is fitted as if
it co-eluted with channel 1; it keeps its status and quantity, but its ratio would be biased,
so `log2_ratio` and `log2_ratio_se` are null and the log counts these channels. A family
without deuterium co-elutes by design: its channels have `rt_shift_s` 0 at level `none` and
keep their ratios. `quantity_se` and `log2_ratio_se` come from the joint fit, the ratio's with
the covariance of the two amplitudes. Both are conditional on the fitted apex and width, whose
own uncertainty they leave out, and they cover additive noise only: on synthetic replicates of
a d4 pair with additive noise, 95 % intervals held 93.5 % of the ratios, but with a 5 % relative
noise on every peak the ratio's SE was about 4 times smaller than the scatter of the ratios
and the intervals held 40 %, because the fit takes the noise of each trace from its scans away
from the peak. Real MS1 intensities carry relative noise, so read `log2_ratio_se` as a lower
bound, not as a calibrated error.

The feature table carries three metadata keys: `andes.xl_features.channels` (`1: DSS` and
`2: DSS-d4`, one line each), `andes.xl_features.channel_shifts` (one line per run and channel
after the first: run, label, shift in seconds, the links it was learnt from, and its level:
`run` from 20 or more links of the run, `pooled` from 20 or more links of all runs (the links
are then those of all runs), else `none` with a shift of 0 and the run's links) and
`andes.xl_features.enrichment` (the 2H and 13C/15N enrichments the envelopes assume). `<base>.xl.residue_pairs.quant.parquet`
(schema 1.1) has a `label` column and one row per residue pair, run and label, from the
accepted values of that channel; label-free, `label` is null and there is one row per residue
pair and run. The matrix `<base>.xl.residue_pairs.quant.tsv` has one column per run and label,
`{run}:{label}`, run by run. Each channel of a residue pair sums only the charges in which that
channel was identified (`n_values`), so two channels of one residue pair can sum different
charges and their quotient is not a ratio; compare channels by `log2_ratio` in the feature
table, which is taken within one row.

**Limits.** The decisive site margin is calibrated on one cleavable linker (DSSO) and a library
whose alternative sites are mostly S, T and Y against K. Labelled reagent families are tested
on a synthetic end-to-end fixture and on one real dataset, PXD004107 (HSA cross-linked with
BS3-d0 and BS3-d4 mixed at d0:d4 1:1, 1:2 and 1:4, three runs each): 102 accepted ratios, 83 of
them site-resolved, with median log2(d4/d0) -0.44, +0.72 and +1.91 against the expected 0, 1
and 2. Those numbers are from its arm `L`, which used two non-default settings: `--rescore`
and `--xl-fdr 0.1`, since with these settings no residue pair reaches a q-value below
2/31 = 0.0645 (2/28 = 0.0714 without `--rescore`;
`docs/benchmarks/xl/quant/README.md`, section Labelled reagents; commands in
`docs/benchmarks/reproduce.md`). It ran without `--model`: andes selects `hcd_qexactive_tryp`
itself for these CID spectra with FTMS MS2 (§4), which earlier runs passed as a workaround.
The channel status thresholds are those of `--label`, set on peptides.
With a d4 form, a `--lfq-tol` below about 4 ppm for a 3 kDa cross-link (2.3 ppm at 5 kDa) makes
the heavy monoisotope and the light M+4 separate traces whose windows overlap; keep the
default. In a run with several FAIMS
compensation voltages each ion is traced in the MS1 scans of the voltage its spectrum was
acquired at, and a transfer in those of its donor's voltage; an ion whose voltage has no MS1 scans
in the run is not measured there, and the log counts these. The benchmark against published
Skyline quantities is `docs/benchmarks/xl/quant/README.md`.

## 3. Output formats

Percolator `.pin` (always), plus optional `.tsv` and QPX parquet. Implementation:
`crates/output/src/pin.rs`, `crates/output/src/tsv.rs`.

### 3a. PIN columns

Tab-separated, one row per PSM, best-first within each spectrum by `RankScore`. Positional
isomers are collapsed: of the PSMs a spectrum keeps at one precursor and charge that share their
residues and their multiset of modification masses (the same peptide with a modification on
another site), only the best-ranked row is written; a decoy never collapses into a target, and the
kept row's `Proteins` lists the proteins of the rows collapsed into it. The TSV and QPX outputs
carry the same rows. Rank is assigned after the collapse. The `chargeN`
one-hots follow `--charge` only, never the data, so separately searched runs share one header;
the default 2–5 gives the columns below. Do not confuse
**`RankScore`** (col 8, orders candidates; historically `RawScore`) with **`RawScore`** (col 63,
the fused strong score Percolator weights most; historically `StrongScore`; it also ranks under
`--score strong`).

| # | Column | Type | Range | Description |
|---|---|---|---|---|
| 1 | `SpecId` | string | — | `{stem}/{specID}_{scan}_{rank}`, where `{stem}` is the input file name without its extension; multi-row scans add `_{rowIdx}`. The stem keeps SpecIds unique when the PINs of separately searched runs are pooled. |
| 2 | `Label` | int | {−1, +1} | `+1` target, `−1` decoy (by source protein). |
| 3 | `ScanNr` | int | ≥0 | MS2 scan number. |
| 4 | `ExpMass` | float | >0 | Experimental neutral precursor mass (Da). |
| 5 | `CalcMass` | float | >0 | Theoretical neutral peptide mass (Da). |
| 6 | `FileName` | string | — | The input file of the spectrum: the `SpecId` stem. Percolator's target-decoy competition (`-Y`) keeps one PSM per `FileName`, `ScanNr` and `ExpMass`, so PSMs of different runs never compete when the PINs of separately searched runs are pooled by concatenation. Percolator then writes a `filename` column after `PSMId` in its result files; readers take columns by header name. |
| 7 | `mass` | float | >0 | Duplicate of `ExpMass`. |
| 8 | `RankScore` | int | unbounded | **Rank-LLR ranking score**. |
| 9 | `isotope_error` | int | [−1, 2] | Winning ¹³C isotope offset. |
| 10 | `peplen` | int | ≥6 | Residue count **+ 2** (flanks). |
| 11 | `dm` | float | signed | Precursor mass error (Da) after isotope correction. |
| 12 | `absdm` | float | ≥0 | `\|dm\|`. |
| 13–16 | `charge2`…`charge5` | 0/1 | one-hot | One-hot precursor charge. A declared charge outside `--charge` sets the nearest edge column (a 6+ sets `charge5`). |
| 17 | `enzN` | 0/1 | one-hot | N-terminus fits the enzyme rule. A protein N-terminus fits, also where the initiator Met was removed. |
| 18 | `enzC` | 0/1 | one-hot | C-terminus fits the enzyme rule. A protein C-terminus fits. |
| 19 | `enzInt` | int | ≥0 | Internal cleavage sites. |
| 20 | `NumMatchedMainIons` | int | [0, peplen−1] | Matched charge-1 b/y fragment positions. |
| 21 | `longest_b` | int | [0, peplen−1] | Longest contiguous matched b-ion run. |
| 22 | `longest_y` | int | [0, peplen−1] | Longest contiguous matched y-ion run. |
| 23 | `longest_y_pct` | float | [0, 1] | `longest_y / peplen`. |
| 24 | `ExplainedIonCurrentRatio` | float | [0, ∞) | Intensity of the peaks nearest to the prefix and suffix ions of the scoring model (neutral losses included) / intensity of the MS2 spectrum left after its peak filter. A peak that fits two ions counts twice, so the value can exceed 1. |
| 25 | `NTermIonCurrentRatio` | float | [0, ∞) | The part of `ExplainedIonCurrentRatio` from prefix ions. |
| 26 | `CTermIonCurrentRatio` | float | [0, ∞) | The part of `ExplainedIonCurrentRatio` from suffix ions. |
| 27 | `MS2IonCurrent` | float | ≥0 | Sum of all MS2 peak intensities (not log-scaled). |
| 28 | `IsolationWindowEfficiency` | float | 0.0 | Always `0.0`. |
| 29 | `MeanErrorTop7` | float | ≥0 | Mean absolute ppm error, top-7 matched ions. |
| 30 | `StdevErrorTop7` | float | ≥0 | Population stdev of absolute ppm errors (top-7). |
| 31 | `MeanRelErrorTop7` | float | signed | Mean signed ppm error (top-7). |
| 32 | `StdevRelErrorTop7` | float | ≥0 | Population stdev of signed ppm errors (top-7). |
| 33 | `matchedIonRatio` | float | [0, 1] | `NumMatchedMainIons / peplen`. |
| 34 | `EdgeScore` | int | unbounded | Per-bond edge-score sum (ion-existence + error); additive. |
| 35 | `PrecursorIsotopeKL` | float | ≥0 | Precursor envelope KL vs averagine. **Always 0.0** (kept for positional consumers). |
| 36 | `PrecursorSNR` | float | ≥0 | Precursor SNR from the MS1 envelope. **0.0 unless `--chimeric`.** |
| 37 | `DeltaRankScore` | float | ≥0 | The PSM's own lead: its `RankScore` − the best `RankScore` of another peptide, over all candidates of the spectrum (without a recorded charge: of the same charge, or of all charges with `--fragment-index off`); 0.0 if one of them scores higher. |
| 38 | `TailorScore` | float | ≥0 | `RankScore ÷` spectrum's top-1% quantile; cross-spectrum comparability. |
| 39 | `PpmGaussianScore` | float | ≥0 | `Σ exp(−½(ppm/7)²)` over matched ions. |
| 40 | `NeutralLossIonCount` | int | ≥0 | Matched b/y ions with −H₂O/−NH₃ partner peaks. |
| 41 | `LongestComplementaryLadder` | int | [0, peplen−1] | Longest run of bonds where both bᵢ and y₍ₙ₋ᵢ₎ matched. |
| 42 | `ComplementaryIonBalance` | float | ≥0 | `Σ 1/(1+\|rankᵦ−rankᵧ\|)` over complementary bonds. |
| 43 | `MeanMatchedIntensityRank` | float | ≥1 | Mean intensity rank of matched ions (1 = most intense). |
| 44 | `DoublyChargedMatchedIonCount` | int | ≥0 | Matched charge-2 b/y ions. |
| 45 | `UniqueMatchFraction` | float | [0, 1] | Within-peptide peak-explanation uniqueness. |
| 46 | `ChanceMatchSurprise` | float | ≥0 | `Σ max(0, −ln(ρ·Δ))`: improbability of chance matches. |
| 47 | `IntensitySignal` | float | [0, 1] | Predicted vs observed intensity cosine. **0.0 without an intensity model.** |
| 48 | `FragPredExplained` | float | [0, 1] | `Σ(matched·pred)/Σpred`. **0.0 without a frag-intensity model.** |
| 49 | `FragPredChanceLLR` | float | ≥0 | `Σ matched·pred·max(0,−ln p_chance)`. **0.0 without a frag-intensity model.** |
| 50 | `FragTopKObserved` | float | [0, 1] | Top-K predicted-most-intense ions observed. **0.0 without a frag-intensity model.** |
| 51 | `RichIonLLR` | float | unbounded | Decoy-aware per-annotated-ion LLR sum. **0.0 without a rich-ion model.** |
| 52 | `IsRefinement` | 0/1 | one-hot | 1 for a Pass-2 refinement PSM. **0 without a chemistry stage.** |
| 53 | `NumMods` | int | ≥0 | Variable modifications on the peptide. |
| 54 | `RefinementModClass` | int | [0, 99] | Mod-class id for subgroup-FDR grouping. **0 without a chemistry stage.** |
| 55 | `ModSiteShiftedMatched` | int | ≥0 | Matched mass-shifted b/y ions. **0 for unmodified peptides.** |
| 56 | `ModSiteShiftedFrac` | float | [0, 1] | Matched shifted ÷ total shifted ions. |
| 57 | `ModSiteIntensFrac` | float | [0, 1] | Shifted-ion intensity ÷ all matched-ion intensity. |
| 58 | `ModSiteLocalized` | 0/1 | one-hot | 1 if a bracketing ion pair localizes the mod. |
| 59 | `ModSiteDetCount` | int | ≥0 | Site-determining (bracketing) ions over all sites. |
| 60 | `MassCompetitionEvidence` | float | ≥0 | `Σ 1/(1+ambiguity+ρ)`, alternative-mass competition. |
| 61 | `CandidateRankEntropy` | float | ≥0 | Softmax entropy of the retained top-K scores. |
| 62 | `ListwiseScoreGap` | float | ≥0 | The PSM's own lead over the next `RankScore` in the retained queue (without a recorded charge: that of the same charge, or of all charges with `--fragment-index off`); 0.0 if one of them scores higher. |
| 63 | `RawScore` | float | unbounded | **Fused strong score** `signal − null`; the primary feature. |
| 64 | `RawScoreCal` | float | signed | Per-spectrum z-scored `RawScore`. |
| 65 | `RankScoreFloat` | float | unbounded | Unrounded `RankScore` (continuous split-sum). |
| 66 | `DeltaRT` | float | signed | Observed − predicted retention time (min); 0 without RT. |
| 67 | `AbsDeltaRT` | float | ≥0 | `|DeltaRT|`. |
| 68 | `DeltaRTNorm` | float | signed | `DeltaRT` divided by the run's gradient span. |
| 69 | `IsVariant` | 0/1 | — | A protein of the peptide is a UniProt natural-variant entry (§1a, provenance). |
| 70 | `IsIsoform` | 0/1 | — | A protein of the peptide is an isoform entry. |
| 71 | `IsChain` | 0/1 | — | A protein of the peptide is a mature-chain entry. |
| 72 | `RefCompetitor` | 0/1 | — | A canonical (or FASTA) candidate with another peptidoform was scored for the spectrum. |
| 73 | `DeltaRefScore` | float | signed | Flagged rows: `RankScore` minus that best canonical candidate's; 0 otherwise. |
| 74 | `IsotopeMimic` | 0/1 | — | The precursor fits better when isotope-like deltas (deamidation, N→D, Q→E) are read as isotope steps. |
| 75 | `IsotopeErrorAbs` | int | [0, 2] | `\|isotope_error\|`. With `isotope_error` and `IsotopeErrorNeg` it lets Percolator weight each isotope offset on its own. |
| 76 | `IsotopeErrorNeg` | 0/1 | — | 1 when the winning isotope offset is negative (the peptide is one isotope step heavier than the spectrum's precursor). |
| — | `RecordedPrecursor` | 0/1 | — | 1 for a PSM of the scan's recorded precursor, 0 for a co-isolated peptide. **Only with `--chimeric=window`**, before `Peptide`. |
| 77 | `Peptide` | string | — | `pre.SEQUENCE.post` with `+mass` mod annotations. |
| 78 | `Proteins` | string | — | Protein accession(s), tab-separated; decoys carry `--decoy-prefix`. A UniProt variant entry names its change (`sp\|P04637_VAR_005851_D7H\|P53_HUMAN`), an isoform its id (`sp\|P04637-2\|P53_HUMAN`), a mature chain its feature id (`sp\|P02769_PRO_0000001058\|ALBU_BOVIN`). |

Columns marked **0.0 unless/without** stay in the header and are zero when their condition
does not hold.

`enzN`, `enzC` and `enzInt` use the OpenMS PercolatorInfile rules, in which trypsin, Lys-C,
Arg-C, Glu-C and chymotrypsin do not cleave before P. The digest does cleave there, so a peptide
that starts or ends at such a site (K|P or R|P for trypsin) has `enzN` or `enzC` 0, and `enzInt`
does not count these sites. The mismatch is deliberate. Trypsin cleaves K|P and R|P poorly, so a
0 there is evidence against the peptide; and in a fully specific search, which is the default,
the digest's own rule would set `enzN` and `enzC` to 1 on every row. With the digest's rule for
these three columns, Percolator kept 0.7–1.2% fewer PSMs on the Astral benchmark and 6% fewer at
an entrapment-estimated FDP of 1% on UPS1, whose entrapment-estimated FDP also rose 0.17 points (#305).

**Predicted features (`--predict`).** After the PIN is written, each requested predictor scores
every row, targets and decoys alike, and its columns are inserted before `Peptide`
(`<p>` = `andesrt` for `rt=andes`, `andesms2` for `ms2=andes`, `pdeep` for `ms2=peptdeep` / `rt=peptdeep`, `deeplc` for `rt=deeplc`; the MS2 columns are named `<p>_<feature>`, shown here with `pdeep`):

| Column | Type | Description |
|---|---|---|
| `pdeep_spec_pearson_norm`, `pdeep_ionb_pearson_norm`, `pdeep_iony_pearson_norm` | float | Pearson correlation of predicted and observed b/y (z ≤ 2, ≤ precursor charge) intensities: all ions, b ions, y ions. Both vectors are normalised to unit sum; an ion's observed intensity is the most intense peak within the fragment tolerance (20 ppm high-res, 0.5 Da low-res, or `--fragment-tol-ppm`/`--fragment-tol-da`). |
| `pdeep_spec_mse_norm`, `pdeep_dotprod_norm`, `pdeep_cos_norm`, `pdeep_spectral_angle` | float | Mean squared error, dot product, cosine and normalised spectral angle of the same vectors. |
| `pdeep_pred_explained` | float | Predicted intensity share of the ions that matched a peak. |
| `<p>_rt_diff` | float | \|observed − predicted RT\| (min). Predicted RT is mapped to minutes per input file by an isotonic fit (a line below 20 anchors) on anchor PSMs: per spectrum the row with the highest `RawScore`, kept when it is a target at target-decoy q ≤ 0.01 within its file. |
| `<p>_predicted_rt` | float | Calibrated predicted RT (min). |
| `<p>_missing` | 0/1 | 1 when the predictor could not score the row (a modification or length the model does not encode, no observed RT, no calibration); the row's other columns of that predictor hold the median over scored rows. |

The columns follow `--predict` only, never the data, so the PINs of separately searched runs
share one header. A predictor that scores no row (e.g. an input without retention times) still
adds its columns, with 0 and `<p>_missing` 1 on every row.
`--glyco` writes its own `.glyco.pin` without predicted features.
andes-rt encodes modifications by elemental composition (35 Unimod entries); AlphaPeptDeep
encodes the modifications its `peptdeep_mods.json` lists; DeepLC encodes CAM, oxidation, acetyl,
TMT, phospho, deamidation and pyro-Glu by composition.

### 3b. TSV columns

**MGF header** (decoys included):

| Column | Type | Description |
|---|---|---|
| `#SpecFile` | string | Input file name. |
| `SpecID` | string | MGF title or `scan=N`. |
| `ScanNum` | int | Scan number. |
| `Title` | string | MGF `TITLE=` field. |
| `FragMethod` | string | Activation the spectrum records (`HCD`, `CID`, …); without one, the run's activation (the `activation` line of the banner: `--fragmentation`, else detected, else the default), not that of the model that scored it; `UNKNOWN` when neither is known. |
| `Precursor` | float | Precursor m/z (4 decimal places). |
| `IsotopeError` | int | Same as PIN `isotope_error`. |
| `PrecursorError(ppm)` | float | Mass error; `PrecursorError(Da)` in Da mode. |
| `Charge` | int | Assigned precursor charge. |
| `Peptide` | string | Peptide with modifications. |
| `Protein` | string | Primary protein accession. |
| `RankScore` | int | Rounded rank score (the only score column). |
| `Modifications` | string | `;`-joined `{1-based position}:{CV accession}`. |
| `ProteinFamily` | string | Family accession of the `Protein` entry (its own accession for a FASTA or canonical entry). |
| `EntryKind` | string | `reference`, `isoform`, `variant` or `chain`. |
| `FeatureIds` | string | The feature that made the entry (`VAR_…`, `P04637-2`, `PRO_…`); empty for `reference`. |

**mzML header**: the same without `Title` (15 columns).

### 3c. PIN vs TSV — which to use

**PIN** for FDR and rescoring (Percolator, MS²Rescore, Mokapot, quantms); **TSV** for inspection.

### 3d. Run summary (`<stem>.statistics.log`)

Calibration and model choice can change the tolerances mid-run, so every search ends by
printing the **final** tolerances, the pre-FDR rank-1 target/decoy split and a
per-modification tally to stderr and to `<stem>.statistics.log` next to the PIN (`<stem>` is the
PIN's name without its extension, so per-run searches into one directory keep one summary each).
The fragment line is the tolerance fragments were matched at: 20 ppm on high-resolution
fragments (and the measured width used by the PIN match features), 0.5 Da on ion-trap fragments,
or the `--fragment-tol-*` value. The node-score bin is the window of the model's rank tables,
whose node scores are indexed by nominal fragment mass, so it covers the rounding error of that
mass and is not a matching tolerance of the acquisition. The model stores 0.5 Da; on
high-resolution fragments (without `--fragment-tol-*`, outside `--glyco`) the run learns it from
the confident matches of the fragment-error sample: the error of their most intense b/y ions
against the nominal-mass reference, `|median| + 6 × robust spread`, never wider than the stored
window. The `Fragment error:` line at the start of each run prints it.

```text
──────── andes run summary ────────
  Final precursor tolerance : Symmetric(10.0 ppm) (calibration: Auto)
  Final fragment tolerance  : 20 ppm (retrieval and model features); 11.4 ppm (PIN match features, measured)
  Node-score bin width      : 0.231 Da (model rank tables, nominal fragment masses)
  PSMs kept per spectrum    : 2
  Spectra with a match      : 48210
  Rank-1 PSMs (pre-FDR)     : 31204 target, 17006 decoy
  PTM report (rank-1 target PSMs carrying each modification):
    Carbamidomethyl : 28933
    Oxidation       :  6120
    Acetyl          :   341
    (unmodified)    :  2150
  ───────────────────────────────────
```

The run report follows the summary in the same file, in seven sections:

- **Inputs**: each spectrum file, the database, and the SDRF and config file when given, with
  the size and SHA-256 of each (`checksum unavailable: <reason>` when a file could not be read;
  the run does not fail). The files are hashed on a thread of their own while the search runs.
- **Parameters**: every parameter not at its default, with its value and where the value came
  from (`config`, `SDRF` or `command line`; a flag typed with its default value is `command
  line`). All parameters, defaults included, are in the Parquet twin.
- **Stages**: the wall time of each stage and the peak memory of the process at its end. The
  `hash inputs` row is the wait for the input checksums, if any.
- **Counts**: spectra, rank-1 target PSMs, and with `--rescore` the target PSMs, distinct
  peptidoforms and protein groups at q ≤ 0.001, 0.01, 0.05 and the `--psm-fdr` threshold.
- **Software**: the andes version, the command line, the scoring model, the decoy method and
  the decoy key (the key `andes database` writes for the same decoys).
- **Methods**: a paragraph ready for a paper, with numbered citations.
- **References**: the cited works, from `docs/citations.yaml`.

| File | Schema key | Columns |
|---|---|---|
| `<stem>.statistics.parquet` | `andes.run_report.schema` `1.0` | `section`, `key`, `value`, `source` (nullable), `number` (float64, nullable), `fdr` (float64, nullable) |

One row per input (`section` `input`: `key` the path, `value` the checksum, `source` the role,
`number` the bytes), parameter (`parameter`: `source` where the value came from, `number` the
value when it is a number), stage (`stage_seconds` and `stage_peak_rss_bytes`), count (`count`:
`number` the count, `fdr` the q-value threshold), model (`model`), software field (`software`),
the Methods paragraph (`methods`) and reference (`reference`: `number` its citation number).

A cross-link search (`--xl`) writes a `<stem>.statistics.log` of its own, with one section,
`Cross-link FDR`: the CSM, residue-pair, residue-pair with two or more CSMs, and protein-pair
lines of the run log (TT, TD and DD per link class at all q-values, q ≤ 5 % and q ≤ 1 %). With
two or more linkers it adds one line per linker with its TT, TD and DD at each cut and the false
count the per-class estimate gives it (`CSM DSS-d4: intra q<=5%: TT 66 TD 0 DD 0 (est. FDR 3.0%,
2 of 66); ...`), then a line naming that estimate: `(max(TD - DD, DD) + 1) / TT`, for homotypic
links `(TD + DD + 1) / TT`, with a false count of at least 2. The q-values stay pooled over the
linkers; these lines show a linker, such as the weaker channel of a labelled reagent family,
whose own false share is above the pool's. A cross-link search has no run summary, run report
or Parquet twin.

### 3e. QPX `.idparquet` bundle (`--output-parquet`)

`--output-parquet <DIR>` writes a **QPX 1.0** bundle (`psms.parquet`, `proteins.parquet`,
`protein_groups.parquet`, `search_params.parquet`, and with `--tmt` or `--lfq`
`quantms.feature.parquet`) matching the OpenMS QPX schema, for
[quantms](https://github.com/bigbio/quantms). `psms.parquet` carries the peptidoform,
modifications, charge, m/z, `is_decoy`, scan/rt, proteins, `score`
(`andes:RankScore`, the `RankScore` of the PIN) and the other scores in `additional_scores`,
under their PIN names. The rows of one spectrum share a `peptide_identification_index`. The
spectrum arrays (`mz_array`, `intensity_array`) are null unless the run keeps the peaks after
the search: with a chemistry stage, `--dia`, `--localize ipf` or an MS2 predictor. PEP and
q-value are null until rescoring. Each modification lists its sites in the QPX layout: `position` is an int32 (the 1-based residue index, 0 for the peptide N-terminus, length + 1 for the C-terminus) and `amino_acid` the residue, null on a terminus; the feature view uses the same layout. `protein_groups.parquet` is empty (protein groups are in
`<stem>.protein_groups.tsv`, [§1](#protein-groups-and-protein-fdr)). With `--rescore`, every target row must join a
Percolator result, except where target-decoy competition (`-Y`, which andes always passes)
kept another PSM of its input file, scan and `ExpMass` group: those target rows are left out of the bundle, as
they are out of Percolator's output; so are the decoys that lost that competition, and knockoff
PSMs, which are never reported. Scan numbers repeat across inputs, so the groups are per input: Percolator reads
the input from the PIN `FileName` column. In the match-between-runs feature parquet (`andes quant finalize`),
`posterior_error_probability` is null on every row: a row is a precursor in a run, not a PSM.

```bash
andes --spectrum spectra.mzML --database db.fasta \
  --output-pin out.pin --output-parquet out.idparquet
```

---

### 3f. Quantification tables (`--tmt`, `--lfq`, `--label`)

Written next to the PIN (or next to `--output-tsv`/`--output-parquet` under `--rescore` without
`--output-pin`), see §10 for the methods. The quantification tables are Parquet (ZSTD) with typed
columns: missing values are null, `proteins` is `;`-joined, retention times are in seconds. Each
file carries its schema version in the key-value metadata: `andes.tmt.schema` `2.4` (`2.5` when the
table holds MBR rows), `andes.lfq.schema` `1.0`, `andes.mbr.schema` `1.3` and
`andes.mbr_validation.schema` `1.3`. A new major version marks an incompatible layout, a new minor
version only adds columns (2.2 added `explained_ion_current`, 2.4 `interference` in every table). `andes.tmt.schema` 1.x has the columns `quant_gate_passed` and
`quant_weight`, which 2.0 no longer has; andes refuses to read a table of another major version, so
search the runs of a 1.x table again before joining them into a study. Read the tables with
`pandas.read_parquet` or `pyarrow.parquet.read_table`.

| File | Rows | Columns |
|---|---|---|
| `<stem>.tmt.parquet` | one per PSM with reporter ions (`psm_q_value`: the q-value within the PSM's run and search rank, [Rescoring](#rescoring--fdr-filtering)), whatever its purity and signal-to-noise | `filename scannr spec_id quant_scan quant_ms_level rt peptide charge proteins is_decoy psm_q_value psm_pep purity explained_ion_current`, then one `tmt_<channel>` (or `itraq_<channel>`) per channel (float32, corrected when a correction matrix was applied), then `raw_<...>` when one was, then `reporter_intensity_sum reporter_sn_sum`, then one `sn_<prefix>_<channel>` per channel (null without noise values), then `interference` (null for a scan without an estimate; §10) and, unless `--tmt-unmix off`, one `unmix_<prefix>_<channel>` per channel (null for a scan the interference model could not cover; §10). Metadata `andes.tmt.plex` (kit), `andes.tmt.corrected`, `andes.tmt.unmix` (`off`, `on` or `auto`) and `andes.tmt.unmix_strength` (each run's λ) |
| `<stem>.protein_groups.tsv` (`--rescore`) | one per target protein group, best score first | `protein_group lead accessions families peptides unique_peptides razor_peptides psms best_score protein_q subsumed` ([protein groups](#protein-groups-and-protein-fdr)) |
| `<stem>.proteoforms.tsv` (`--rescore` with UniProt isoform, variant or chain entries) | one per family member with a target PSM at q ≤ `--psm-fdr` (a specific one for isoform, variant and chain entries) | `family member kind feature q_value evidence specific_peptides shared_peptides psms best_psm alternative_explanation source prior_tier`, then `quantity_<run or channel>` with `--lfq`/`--tmt` (§1a, proteoform table) |
| `<stem>.lfq.parquet` | one per feature per run (all target features, with their q-value; `psm_q_value` is the q-value within the PSM's run and search rank) | `filename peptide charge proteins scannr spec_id psm_q_value calc_mz rt_anchor rt_apex rt_start rt_stop n_scans area apex_intensity isotope_areas cosine n_isotopes score decoy_score feature_q_value accepted`; `isotope_areas` is a list (monoisotope first); `accepted` is feature q ≤ `--quant-fdr` (0.05 when unset) and cosine ≥ `--lfq-min-cosine`. The per-run wide view is the `accepted` rows pivoted on (`peptide`, `charge`) × `filename` over `area` (the highest `score` if a run has two). Metadata `andes.lfq.runs` (input stems, newline-joined, including runs without features), `andes.lfq.feature_fdr`, `andes.lfq.min_cosine` |
| `<stem>.label.parquet` (`--label`) | one per (label group, run, channel) for every group identified in the run (in any channel) or transferred into it (`--mbr`) | `filename peptide sequence charge proteins channel channel_name label status spec_id psm_q_value rt_psm labelled_peptidoform mz rt_apex rt_shift width quantity quantity_se quantity_upper llr envelope_cos coherence m1_ratio mass_err_ppm channel_q_value group_llr transfer transfer_q_value log2_ratio log2_ratio_se log2_ratio_normalized converted_fraction trace_quantity`; `peptide` is the peptide identity (the peptidoform without its channel labels), `labelled_peptidoform` the identified channel's peptidoform as searched; `channel` is 1-based, `label` the SDRF/QPX label (null outside that vocabulary); `status` is `identified` (a PSM of the run in this channel), `match_channel` (no PSM, measured at the channel's position at `channel_q_value` ≤ `--quant-channel-fdr`), `transfer` (the group transferred from another run at `transfer_q_value` ≤ `--quant-transfer-fdr`), `below_detection` (no signal: `quantity_upper` = quantity + 2 SE bounds it) or `not_quantifiable` (something else is there: another identified peptide, a pattern or elution that is not the channel's, or a quality q-value above the cut); `quantity` is the area of the channel's fitted profile (its whole isotope pattern), `rt_apex` the channel's apex (the shared profile's plus `rt_shift`); `log2_ratio` is log2(channel / reference) when both are measured (`identified`, `match_channel` or `transfer`), `log2_ratio_normalized` the same minus the run's median log-ratio of the channel over its groups identified in both; `converted_fraction` (`--label-arg-pro`) the share of the channel's quantity in its heavy-proline form (null when not fitted); `trace_quantity` a shape-free quantity of the channel (its own isotope traces, the other channels' modelled parts and the background removed, integrated over the apex ± (−3 w, +4 w), scaled to the whole pattern), for checks against the profile fit. Metadata `andes.label.channels` (`<n>: <name>` per line), `andes.label.reference`, `andes.label.runs`, and with `--mbr` `andes.label.identity_decoy_transfers` (accepted / probed) and `andes.label.identity_decoy_rate` |
| `<stem>.label_proteins.tsv` (`--label`) | one per (protein group, run, channel other than the reference) with at least 2 peptide ratios | `protein_group lead filename channel channel_name log2_ratio log2_ratio_normalized ratio_count inferred_ratio_count`: the median of the peptides' log-ratios, each the median of its evidence (charges, channel rows) in `label.parquet`, as MaxQuant computes protein ratios; `log2_ratio_normalized` from the normalised evidence (`NA` below 2 peptides); `inferred_ratio_count` counts the peptides whose channel is only matched or transferred in the run. The group is the protein group at `--protein-fdr` when protein inference ran, and a peptide in no such group counts for no protein; without inference it is the peptide's accessions |
| `<stem>.mbr.parquet` (`--mbr`, `andes quant finalize -o <stem>`) | one per (precursor, run) identified in or transferred into the run, every evidence type | `precursor_key run evidence_type quantity quantity_se quantity_normalized transfer_q quant_q apex_rt_s library_q claimed_by claim_dt_s claim_identified claim_co_apex claim_n_co_apex claim_n_identified_co_apex measurement_q transfer_pep` (the six `claim` columns: same-run claims on a transfer row, §10; null for identified rows); `quantity_normalized` is `quantity` with the run's level and RT-local offset removed (§10, null when the run is not normalised); `evidence_type` is `identified` (the run has a target PSM of the precursor at PSM q ≤ `--psm-fdr` and, with `--pep`, PEP ≤ `--pep`), `transfer_ms2` (transfer q ≤ `--quant-transfer-fdr`, and an MS2 scan of the run matches the precursor's library spectrum: at least 4 fragments at a spectral angle of at least 0.6), `transfer_ms1` (transfer q ≤ `--quant-transfer-fdr`, without that MS2 support), `shared_feature` (transfer q ≤ `--quant-transfer-fdr`, but the shipped classifier takes the row's MS1 feature for another compound's, or a co-eluting identified ion's isotope peak is at least as high as the row's own on one of its used traces, §10; quantity kept, in this table only) or `below_threshold` (quantity kept, as censored; in this table only); `quant_q` is the quality q-value of the row's MS1 feature against its decoys (the identified-row estimate for identified rows; for an accepted transfer the larger of `transfer_q` and `measurement_q`, §10; null for a transfer below the threshold, whose `transfer_q` stays); `measurement_q` is, for an accepted transfer (`transfer_ms2`, `transfer_ms1`, `shared_feature`), the running mean of its probability of a wrong measurement (§10), null for every other row; `transfer_pep` is, for a transfer row (accepted or not), its posterior error probability at its transfer score (§10), null for identified rows; `transfer_q`, `quant_q`, `measurement_q`, `transfer_pep` and `library_q` are internal quant-quality values, not identification FDR; text columns are strings, the others float64, null for missing values, including the quantity of a row whose MS1 fit found no signal (its intensity list in the feature parquet is empty). Precursors that fail the library entry gate have no rows |
| `<stem>.mbr_validation.parquet` | one | counts are uint64, thresholds and rates float64 (null when undefined): pseudo-transfer validation (identified pairs re-measured as transfers: acceptance rate `pseudo_acceptance_*`, wrong-peak rate; a later group of columns holds the pairs with a wrong measurement, a wrong peak or a fitted quantity more than a factor of 2 from the identified one, the peak alone where either fit has no positive quantity: `wrong_measurement`, `wrong_measurement_rate`, and among the accepted pairs `accepted_wrong_measurement_*`, `accepted_wrong_measurement_rate_*`) and accepted transfer counts for the pooled and per-decoy-family estimates, at q ≤ 0.01 (`_q01`) and at `--quant-transfer-fdr` (`_at_threshold`); then the identified-row threshold (`quant_feature_threshold`, always null) and the identified rows: all, with a `quant_q`, at `quant_q` ≤ 0.01, and `identified_below_threshold`; then the MS2 evidence of the transfer rows: per hypothesis (`ms2_target_*`, `ms2_mass_decoy_*`, `ms2_rt_decoy_*`) and for the pseudo-transfers (`ms2_pseudo_*`) the rows with MS2 evidence (`_rows`) and those an MS2 scan supports (`_supported`), and the accepted transfers reported as `transfer_ms2`; then, at q ≤ 0.01 and at `--quant-transfer-fdr`, the transfers the wrong-peak decoys alone would accept (`accepted_wrong_peak_only_*`) and the accepted decoy transfers per family (`accepted_mass_decoys_*`, `accepted_rt_decoys_*`, `accepted_identity_decoys_*`); then the target and identity-decoy library entries, the decoy transfers with a q-value per family, and the transfer targets not transferred because their entry's best donor PSM is above q 0.001 (`donor_gated`; counts the extracted rows only, so 0 when extract skipped those pairs, the default); last, at q ≤ 0.01 and at `--quant-transfer-fdr`, the share of false transfers among the accepted ones that each decoy family estimates (`mass_shift_error_*`, `rt_shift_error_*`: the family's accepted decoys divided by its scored decoys per scored transfer candidate, over the accepted transfers) |
| `<dir>/quantms.feature.parquet` | one per feature (LFQ) or quantified PSM (isobaric) | the QPX feature view (`intensities` as `[{label, intensity}]` with `LFQ` or `TMT126`-style labels; `additional_intensities` with the raw/apex/isotope values; purity, cosine, q-values in `additional_scores`; `psm_ids` pointing at `psms.parquet` rows; QPX 1.4 footer with `feature_id` derived from `run_file_name, peptidoform, charge, rt, scan, observed_mz`, `identity_source` `derived`) |

With `--mbr` (or `andes quant finalize --output-parquet <dir>`), `quantms.feature.parquet` holds
one row per `identified`, `transfer_ms2` or `transfer_ms1` row of `<stem>.mbr.parquet` instead of the per-run
`--lfq` features, with six extra columns: `evidence_type`, `transfer_q`, `quant_q`,
`quantity_se`, `claimed_by` and `claim_co_apex` (the same-run claims of §10). `below_threshold` and `shared_feature` transfers are left out
(they stay in `<stem>.mbr.parquet` with their quantity and standard error), so every LFQ intensity
in the parquet passed the transfer q-value or, for an identified row, the identified quality
q-value, while every identified row is kept (its `quant_q` is an annotation); precursors
that fail the library entry gate are absent. Modifications come from the peptidoform's tags (the
accession is the name), proteins carry no positions, and `psm_ids` is empty.

Files in the quant directory (`--quant-dir`), all Parquet: per run `<stem>.ms1.parquet`,
`<stem>.ms2.parquet` and `<stem>.quant.parquet` (search), `<stem>.extract.parquet` (extract);
once `library.parquet` and `alignment.parquet` (library). Each file carries a schema version
(`andes.<table>.schema`); a reader rejects another major version and names the file.
`<stem>.extract.parquet` is at schema 8: schema 3 added the MS2 evidence of the transfer and
pseudo-transfer rows (`ms2_n_scans`, `ms2_n_matched`, `ms2_angle`, `ms2_explained`),
schema 4 the per-isotope heights (`iso_h0` to `iso_h3`) and `tailing` of every fit, and
schema 5 the template-free trace area (`trace_quantity`, `trace_quantity_se`, §10), and
schema 6 the same-run claims of the transfer rows (`claim_*`, §10), and
schema 7 the second and third claimant, the smallest claimant apex distance and the MS2
distinguishing-ion evidence of the claimed transfer rows (`claim_precursor2`, `claim_precursor3`,
`claim_min_dt_s`, `shared_*`, §10), and
schema 8 the identified-ion overlap of every fitted row (`overlap_n`, `overlap_share`, §10); an older
extract table is rejected (run `andes quant extract` again). `library.parquet` is at schema 4:
schema 3 added each entry's fragment spectrum (`frag_mz`, `frag_intensity`, `frag_ion` such as
`y7` or `b5^2`) and its donor PSMs' runs and RTs (`donor_scan_run`, `donor_scan_rt`), and
schema 4 the identity-decoy flag (`identity_decoy`) and the best donor PSM's score, q-value
and PEP (`donor_score`, `donor_psm_q`, `donor_psm_pep`) of every entry (`donor_psm_q` is the pooled q-value of that PSM when the result files have a `pooled-q-value` column).
`<stem>.ms1.parquet` holds one row per
MS1 scan in retention-time order: `native_id`, `rt_s`, `faims_cv` (null without FAIMS), and the
centroids as two equal-length lists `mz` (Float64) and `intensity` (Float32), stored bit for bit;
its metadata also names the run (`andes.ms1.run`). `<stem>.ms2.parquet` holds one row per MS2
scan in retention-time order: `native_id`, `spec_key` (the PIN SpecId of its matches without
the `_<rank>` suffix), `rt_s`, `precursor_mz`, `charge` (0 when unknown), the isolation window
`isolation_target`, `isolation_lower`, `isolation_upper` (offsets in Th; null when the source
has none, then the precursor m/z ± 1 Th is used), `faims_cv`, and the 100 most intense
centroids as `mz` and `intensity` (Float32, sorted by m/z); its metadata names the run
(`andes.ms2.run`), the search's fragment tolerance (`andes.ms2.fragment_tol`, e.g. `20ppm`) and
the centroids kept (`andes.ms2.top_peaks`). `<stem>.quant.parquet` records the mass delta of
every modification accession its peptidoforms use (`andes.run_quant.mods`).

---

## 4. Auto-detection

With `--fragmentation auto`, andes takes the dominant `<activation>` cvParam over the first 64 MS2
spectra of an mzML (mixed methods warn) and the dominant analyser (none → `low-res`). `.raw` carries
both in vendor metadata per scan (HCD on an Orbitrap → `hcd_qexactive_tryp`), and andes takes the
dominant analyser among the scans of the activation the run is scored with, so the pair names scans
the run has: the dominant activation, or the one given with `--fragmentation` (PQD scans, read in a
`.raw` from the `@pqd` of the scan filter, count as CID). When none of the first 64 MS2 scans has
the given activation, the analyser is the dominant one of all of them. The acquisition class and the
model both follow this analyser. `.d` (timsTOF, beam-type CID) routes to the high-res HCD model
`hcd_qexactive_tryp` (or its protocol variant) with a 20 ppm feature tolerance, as in §1. **MGF**
has none: andes counts 13C isotope pairs (1.00335/z apart within 10 ppm) among the most intense
peaks of the first 1,000 spectra and compares the count with control spacings 0.07-0.21 Da away. An
enrichment of at least 4x reads as high resolution (HCD high-res model, 20 ppm features), below 1.8x
as low resolution; in between, or with fewer than 5,000 peaks, andes assumes CID / low-res / 0.5 Da
(`cid_lowres_tryp`) and warns. `--fragment-tol-ppm` implies a high-res instrument and
`--fragment-tol-da` a low-res one, whatever the peaks show. `--protocol` applies on top.

**Mixed activation.** A run that alternates or decision-trees its MS2 activation (HCD with
EThcD, for instance) is routed by its dominant activation, and each scan recorded with
another activation is scored with the model that activation would have been given (same
instrument, protocol and enzyme; one `WARN` per untrained route, and a `Per-scan routing`
line per activation). The scan counts are logged at the end of the search. Scans of an
activation the fragment-ion index cannot serve (ETD) stay on the run's model, and so do
scans whose model would be trained on another analyser. An explicit `--model` or
`--fragmentation`, and `--glyco`, keep one model for the whole run; a pure-activation run
is unchanged.

The resolution class found here (from the metadata, the flag or the peaks) is the run's
*acquisition* class, printed on the `acquisition` line of the resolved-parameter banner with the
recorded collision energy, isolation width and FAIMS voltages. It is kept apart from the selected
model, which routing may substitute: ETD takes the `etd_highres_*` models (ion-trap ETD too,
except phospho runs, which take `etd_lowres_tryp_phosphorylation`), UVPD read outside the
Orbitrap uses the low-res CID model, and TOF runs and CID or PQD read in the Orbitrap or FT-ICR
use the HCD model of that analyser. Feature tolerances, the fragment-index vote mode,
`--score auto`, the chemistry-stage high-res gate, isobaric-label detection, `--tmt-level` auto and the
`--predict` instrument and NCE follow the acquisition class.

**CID read in the Orbitrap.** No store model is trained on CID spectra read at high resolution, so
CID or PQD whose MS2 analyser is the Orbitrap or the FT-ICR cell (an Orbitrap Velos or Elite with
FTMS MS2, a tribrid's CID-OT scans) is scored with the HCD model of that analyser, which
deconvolutes the fragment peaks, with the run's protocol variant (`hcd_qexactive_tryp`, `_tmt`,
`_phosphorylation`, ...; `hcd_astral_tryp` on an Astral), and one `model-routing` `WARN` names the
untrained CID / Orbitrap cell. CID read in the ion trap keeps `cid_lowres_*`. The same holds for an
explicit `--fragmentation cid` on CID scans read in the Orbitrap; on a `.raw` whose CID scans were
read in the ion trap, `--fragmentation cid` keeps `cid_lowres_*` even when most scans are HCD in the
Orbitrap. `--model cid_lowres_tryp` scores with the ion-trap CID model instead. When the analyser
metadata names the Orbitrap or FT-ICR but the sampled fragment peaks of its CID and PQD spectra
look low-resolution (the isotope-pair test above, on all sampled spectra when none records an
activation; too few CID and PQD spectra make no call), the run keeps the CID model and a `WARN`
says that metadata and peaks disagree; the acquisition class, and with it the feature tolerance,
still follows the metadata. `--fragment-tol-ppm` skips this check, as an explicit ppm tolerance
asserts high-resolution fragments, and so does `--model`, which names the model; `--fragment-tol-da`
keeps it. The check reads the spectrum sample of the first input (the 1,000 spectra isobaric-label
detection reads), and reads it for itself when no other step has, so the routing is the same with
and without label detection. The first `.raw` or mzML input whose first 64 MS2 scans hold CID scans in
both the ion trap and the Orbitrap/FT gets one `WARN` naming it: all CID scans of the run share one
model and one fragment tolerance. The warning is logged once per run, so a later input with the
same mix is not named. The run is routed by its first input, which need not be the input the
warning names. In mzML, each MS2 spectrum's activation is paired, by spectrum id, with the
analyser of the instrument configuration it references, so the analyser is taken among the scans
of the run's activation as for `.raw`; a spectrum whose configuration names no known analyser
counts for none, unless no spectrum's does, in which case all take the run's default
configuration. `--glyco` and the cross-link search score with the run model, so they
follow this routing too.

**Per-run fragment tolerance.** On a high-resolution acquisition without `--fragment-tol-*`,
each input file's fragment mass error is measured before it is scored: up to 3,000 spectra around
the median precursor mass are searched, the rank-1 targets at 1% target-decoy q have their seven
most intense b/y ions re-matched within 50 ppm, and the median and robust spread of those errors
are logged (`Fragment error: ...`). The file's fragment peaks are then scored at their
offset-corrected m/z (a copy; the spectra written to the quantification and the outputs are not
changed), so the fragment-index retrieval, the rank scoring and every feature see peaks centred
on zero. The PIN match features (match counts, ion-current ratios, error statistics,
chance-match and mass-competition terms) use `4 x spread`, clamped to 5-40 ppm, and the
ppm-Gaussian term has a width of 1.5 x spread. The features fed to the trained
fragment-intensity and rich-ion models and the fragment index keep the 20 ppm class window,
now around the corrected peaks. `--fragment-tol-ppm` / `--fragment-tol-da` replace the
measurement (no correction) on any input format.

### Activation CV mapping (mzML `<activation>` cvParam accession → method)

| CV accession | Name (PSI-MS) | andes method | Notes |
|---|---|---|---|
| `MS:1000133` | collision-induced dissociation | CID | |
| `MS:1000422` | beam-type collision-induced dissociation (HCD) | HCD | |
| `MS:1000598` | electron transfer dissociation | ETD | |
| `MS:1000599` | pulsed Q dissociation | CID | PQD is scored as CID |
| `MS:1000435` | photodissociation | UVPD | |
| `MS:1000250` | electron capture dissociation | ETD | Mapped to ETD (no dedicated ECD variant) |

### Instrument detection (analyzer cvParam → class)

| Analyzer family | Examples | Instrument class |
|---|---|---|
| Ion trap / linear ion trap | `MS:1000264`, Velos, LTQ | `low-res` |
| Orbitrap / Fusion | `MS:1000480`, Fusion Lumos | `QExactive` |
| FT-ICR | `MS:1000480` (FT) | `high-res` |
| TOF | `MS:1000128` | `TOF` |

### Bundled model store (`resources/models/`)

19 models in `resources/models/protocol=<Automatic|TMT|Phosphorylation|iTRAQ>/models.parquet`
(11 / 3 / 4 / 1 models), listed in [`README.md`](README.md#supported-models). If detection
fails, andes falls back to `hcd_qexactive_tryp` or the closest regime and names it in the run
summary.

---

## 5. Building from source

Rust **1.89+** (`rust-toolchain.toml` pins **1.99.1**).

```bash
git clone https://github.com/bigbio/andes
cd andes
cargo build --release
# Binary: target/release/andes   (mzML + MGF; pure Rust)
```

**Native vendor formats** are feature-gated:

```bash
# Thermo .raw — needs rustc >= 1.89 and, at run time, the .NET 8 runtime (point DOTNET_ROOT
# at an install that contains shared/Microsoft.NETCore.App, or "One of the dependent
# libraries is missing" is the error you get). On Linux the runtime also needs ICU (libicu).
cargo build --release -p andes --features thermo

# Bruker timsTOF .d — pure Rust, no vendor runtime
cargo build --release -p andes --features timstof

# Both at once (what the release archives ship for desktop/server targets)
RUSTUP_TOOLCHAIN=stable cargo build --release -p andes --features "thermo timstof"
```

Tests:

```bash
cargo test --release --workspace
```

CI runs the whole workspace suite with no skips; the out-of-core PIN goldens
(`cargo test -p andes --release --test pin_goldens -- --ignored`) and
`cargo test -p onnx-infer --release --features tract` run as separate steps.

---

## 6. Training new scoring models

`andes train-from-search` searches your data with a seed model, keeps PSMs at q ≤
`--train-fdr`, and writes a model into a Parquet store; search with it via
`--model-store <path> --model <id>`. Incremental updates (`--update --add` /
`--remove-source` / `--reweight` / `--decay`) pass a held-out acceptance gate. `andes train
--in <parquet>` trains from externally labelled PSMs instead. See **[`TRAIN.md`](TRAIN.md)**.
Models trained outside andes (tree ensembles, ONNX predictors): **[`docs/PORTING_MODELS.md`](docs/PORTING_MODELS.md)**.

---

## 7. Isobaric labeling

Set `--protocol TMT` or `--protocol iTRAQ` (selects `hcd_qexactive_tryp_tmt` /
`hcd_qexactive_tryp_itraq`) and declare the label as a fixed mod.

### TMT (10-plex example)

TMT10plex = **229.162932 Da** on K and peptide N-terminus (UNIMOD:737, `TMT6plex`); §2 example (b).

```bash
andes \
  --spectrum tmt_spectra.mzML \
  --database hsapiens.fasta \
  --output-pin out.pin \
  --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" \
  --protocol TMT
```

### iTRAQ (8-plex example)

iTRAQ8plex = **304.20536 Da** on K and peptide N-terminus (UNIMOD:730).

```bash
andes \
  --spectrum itraq_spectra.mzML \
  --database hsapiens.fasta \
  --output-pin out.pin \
  --fixed-mods "Carbamidomethyl (C), iTRAQ8plex (K), iTRAQ8plex (N-term)" \
  --protocol iTRAQ
```

For phospho-enriched iTRAQ use `--protocol iTRAQ-phospho` plus phospho mods (§2 example c).

---

## 8. Legacy numeric values & behavior notes

Legacy MS-GF+ numeric values (e.g. `--fragmentation 3`, `--protocol 4`) are **no longer
accepted**; use the names (case-insensitive, `--fragmentation hcd` ≡ `HCD`). The MS-GF+
`-ntt` setting is `--enzyme-specificity fully|semi|non-specific`.

### Behavior notes

- No mzIdentML output.
- Bundled models are trypsin-trained except the three low-res LysC/ArgC/GluC models.
- Spectra stream in chunks of 5000, so large mzML files are not loaded whole.

---

## 9. Glycopeptide search (experimental) & advanced knobs

`--glyco` searches intact glycopeptides and writes a `.glyco.pin`. By default it
searches **N**-glycopeptides (N-X-S/T sequon backbones, trimannosyl core). With
`--glyco-core o` it searches **O**-glycopeptides instead: any Ser/Thr is a
glycosite (no sequon), the core is a single reducing-end GalNAc, and the glycan
database must be an O-glycan `.gdb` (e.g. a published O-glycan database). The
defaults are validated; `andes --help` lists the tuning options under *Glycopeptides*.

No glycan-level error rate exists: the decoys are peptide decoys, so no q-value or FDP
in this section says whether a glycan composition or glycosite is right.

`--glyco` raises `--max-missed-cleavages` to at least 3: sequon-bearing tryptic
peptides often need a third missed cleavage to reach a scoreable length. An explicit
`--max-missed-cleavages` below 3 is honoured (with a note), because the floor of 3 grows
the candidate index by about 40% (13.2M to 18.8M candidates on a 20k-protein human FASTA,
about +4.4 GB resident), the difference between running and being killed for memory on a
16 GB machine. A value of 3 or more is used as given.

**Main flags:**

| Flag | Default | Purpose |
|---|---|---|
| `--glyco-tol-ppm` | 20 | Fragment tolerance for glyco matching (oxonium, glycan-Y, c/z). The precursor, peptide plus glycan, is matched with `--precursor-tol`, 10 ppm unless given: on five mouse-liver runs (PXD005553) 20 ppm took 1.8 times as long and found 3 % fewer PSMs at 1 % FDR. **Raise it on ion-trap MS2** or the oxonium gate never fires. |
| `--glyco-glycan-gdb <FILE>` | — | `.gdb` glycan database (canonical-string trees, the format of the bundled databases); structure (core- vs antenna-fucose) is kept. Wins over `--glyco-species`. |
| `--glyco-glycan-wurcs <FILE>` | — | WURCS 2.0 glycan database (CSV). A residue that is not a plain hexose, HexNAc, deoxyhexose, NeuAc or NeuGc (pentose, KDN, sulfated, phosphorylated or O-acetylated) stops the run with its line and code. |
| `--glyco-species <NAME>` | — | Bundled database: `human`, `mouse`, `mouse-large`, `high-mannose`. One database is required. |
| `--glyco-core <n\|o>` | `n` | Glycan core: `n` = N-glycan (N-X-S/T sequon gate, trimannosyl core), `o` = O-glycan (any S/T gate, single GalNAc core). An `o` run needs an O-glycan `.gdb`. |
| `--precursor-mono` | `auto` | Correct each precursor to the monoisotope its MS1 envelope supports (mzML or `.raw`): tests "recorded = M+k", k = 0..6, and moves down k−1 isotopes when k > 0 clearly wins. On the pGlyco2 mouse-liver reference (PXD005553) 88 of 3,824 scans were recorded exactly +4 high (issue #64). Fitted spectra are searched with a `0..1` isotope window instead of `0..2`. Adds `MonoShift`/`MonoFit`/`MonoFitGain`/`MonoSNR`. An explicit `--isotope-error` is honoured; without MS1 the search is as with `off` and the Mono columns are 0. The Mono columns follow the flag and the input format only (mzML or `.raw` under `--glyco`), so separately searched runs share one PIN header. Under `--glyco` the isotope-error window defaults to 0..=2 (dropping −1 measured +81 backbone-correct @1%). |
| `--glyco-max-peaks` | 0 (no cap) | Peaks the **generation** stage considers; 300–500 helps very dense scans. |
| `--glyco-retrieval-tol-ppm` | tol-ppm on high-res, the model's Da window on low-res | Retrieval window only; 20 ppm on high-res measured 6.9x faster at no identification cost. |
| `--glyco-y-max-charge` | 3 | Maximum glycan-Y fragment charge. |
| `--glyco-cz-max-charge` | derived | Maximum c/z charge on ETD. |
| `--glyco-hcd-pair` | **on** | ETD, single-file runs: backbones from the paired HCD scan, c/z scored on the ETD scan (+153 backbone-correct @1%). Disabled with a warning for multi-file runs. |
| `--glyco-min-core-y` | 0 | Require N trimannosyl-core Y ions before reporting. It reads spectral evidence only, so targets and decoys are held to it alike. On a pooled human plasma set (stepped-collision HCD), `2` took verified-correct identifications at 1% FDR from 0 to 87 at a measured 0.75% false-discovery proportion (the ungated run accepted 102 PSMs, none correct); on a mouse AI-ETD benchmark it cost 161 of 707 identifications. Use it for collision-dominated data, not for electron-transfer data; exempting ETD scans automatically made both worse, because real files are mixed. Under `--glyco-core o` a value above 2 rejects every O-glycopeptide (the core ladder is Y0 and Y1). |
| `--glyco-scans <FILE>` / `--debug-glyco` | off | Diagnostics. Never feed a `--debug-glyco` PIN to an FDR tool. |

**Tuning knobs** (advanced, `andes --help` only; `--precursor-mono-dump` is in neither help):

| Flag | Default | Purpose |
|---|---|---|
| `--glyco-index-sequon-only` | off | Index only N-X-S/T peptides: the mouse entrapment recipe needs 3.4 GB instead of ~27 GB; 16 of 7,113 rows (0.2%) differ in `RawScore`/`CandidateRankEntropy` only. |
| `--precursor-mono-dump <FILE>` | off | Write every `--precursor-mono` envelope fit as TSV. |
| `--glyco-peptide-first` | off | Peptide-first b/y fragment-index fallback instead of the default mass-driven full-glycan-list branch: ~2% more glycoPSMs on a mouse-liver fraction at ~13x the run time (79 vs 6 min) and 29.7 vs 19.9 GB peak memory. |

**Fixed settings** (validated; no flag): selector `rank + K·ladder + J·core_y + H·hyper` with
K/J/H = 10/5/1, ETD c/z weight 15 and isotope-offset penalty 1; 150 backbone candidates per
spectrum after the DB/de-novo union; ETD c/z evidence can rescue a backbone from truncation;
on ETD the rank/edge/hyperscore path scores the backbone with its intact glycan (+33
backbone-correct @1%); the best enumerated candidate is promoted over a de-novo winner;
peptide-first index at fragment charges 1..=2 with at most 1,024 candidates per spectrum;
`--precursor-mono` uses max shift 6, minimum fit 0.90, minimum gain 0.15, minimum SNR 3.0,
10 ppm MS1 tolerance and holds back 1 isotope; `--glyco-core o` additionally gates Hex>0
(galactose) candidates on a Hex diagnostic ion (163.060 or 366.139) in the HCD spectrum —
the GalNAc oxonium every O-glycopeptide carries cannot justify adding galactose (N-glycan is
unaffected).

Deleted after A/B tests (2026-09-05): `--glyco-split-election`, `--glyco-gp-g`,
`--glyco-gp-m`, `--glyco-isobar-rep`, `--glyco-y-index`, `--glyco-decorated-features`,
`--glyco-cz-intensity`, `--glyco-per-spectrum-model`, `--tight-highres-scoring`,
`--glyco-y-tree`, `--glyco-oxonium-llr`, `--glyco-rank-masked`, `--glyco-chance-llr-masked`,
`--glyco-transfer` (and its five knobs) and `--glyco-decoy`
(refuted).
Removed 2026-10 (defaults fixed as above, or diagnostics/opt-ins that were never adopted):
`--glyco-gp-k/-j/-h/-cz/-iso`, `--glyco-backbone-top-k`, `--glyco-pf-charge`,
`--glyco-max-pf`, `--glyco-retrieval-tol-da`, `--glyco-isotope-error`,
`--glyco-elect-top-k`, `--glyco-cz-gate`, `--glyco-cz-multisite`, `--glyco-etd-rank-glycan`,
`--glyco-enum-fallback`, `--glyco-pair-y-on-gen`, `--glyco-etd-require-oxonium`,
`--glyco-min-raw-score(-quantile)`, `--glyco-min-matched-ions`,
`--glyco-sialic-oxonium-min-frac`, `--glyco-pin-curated`, `--glyco-diag-splits` and the
`--precursor-mono-*` tuning flags.

**Rescoring (`--glyco --rescore`).** Percolator rescores the `.glyco.pin` in the same process,
trained at `--trainFDR 0.05` (below), and the target PSMs at `--psm-fdr` (default 1%) are written
to `<base>.glyco.q<fdr>.tsv` with their q-value and PEP. Give the fractions of a sample to one
command, so that they are rescored together: one fraction has too few decoys for a stable 1%.

**Quantification (`--glyco --rescore --lfq`, `--mbr`).** `--lfq` needs `--rescore`: the
glycopeptide PSMs at `--psm-fdr` are quantified, and only they align the runs and are transferred
by `--mbr`. They are quantified from MS1 as intact glycopeptides (peptide, glycan composition and charge, with the
glycan's elemental formula for the isotope envelope). The envelope starts at the monoisotopic
peak whichever isotope the search matched, and a run with several FAIMS voltages is traced only
in the survey scans of the voltage that identified the glycopeptide. The output is six tables
next to the PIN:
`<base>.glyco.lfq.tsv` (per feature), `.glyco.quant.tsv` (per glycopeptide), `.glyco.site.tsv`
(glycoform shares per site), `.glyco.protein.tsv` (summed and Top3 areas) and the cross-run
`.glyco.matrix.tsv` and `.glyco.protein_matrix.tsv`. With `--mbr` (two or more inputs) each run's
retention time is aligned to the first input's by a robust piecewise-linear map (one knot per
300 anchors, mis-pairs trimmed at 3 MAD) fitted on the glycopeptides both runs identified; a
map is used only when fitted on at least 50 of them with a robust residual of at most 45 s.
Every accepted glycopeptide is then measured in each run that did not identify it at
`--psm-fdr`, if its own identification holds at `--psm-fdr` among the transfers: the glycopeptides are
ranked by their best PSM over all runs, and the decoy glycopeptides that would be transferred with
them count the wrong ones. Without this rule about 6 % of the transfers of five mouse-liver
runs (PXD005553) are wrong peptides, because the runs share the right identifications and not the wrong
ones. A transfer is measured in a
window of three residual sigmas (clamped to 10-60 s) around its predicted apex, and the
transfers are scored in their own target/decoy competition at `--quant-transfer-fdr`; a
transfer whose isotope-envelope cosine is below `--lfq-min-cosine` is not accepted. The
competition counts wrong peaks with a twin at +11 Th, matched against the same donor peak, and
wrong identifications with the decoy glycopeptides at `--psm-fdr`: they are transferred like the
targets, and each one that beats its own twin counts as one wrong transfer. They align no runs
and are in no table.
Transferred rows say so in the `Evidence` column of `.glyco.lfq.tsv` and have no `IdQValue`,
the Percolator q-value of the identifying PSM; the roll-up tables keep
their per-run areas and gain the transferred runs.

**A glyco PIN is rescored with `--trainFDR 0.05`.** `--rescore` does so; give the option when you
run Percolator on the PIN yourself. A glyco run has too few positives
at the default 1% training threshold for a stable fit. Pooled human-plasma glyco PIN, same
rows, five seeds each:

| `--trainFDR` | PSMs @1% | agreeing with the reference identifications |
|---|---:|---:|
| 0.01 (Percolator's default) | 210.6 ± 50.9 | 171.0 ± 37.6 |
| **0.05** | **384.6 ± 19.9** | **301.4 ± 11.1** |
| 0.10 | 348.8 ± 9.6 | 283.2 ± 6.1 |

The default is worse and erratic (112 vs 256 PSMs across seeds on identical input). Do **not**
filter low-scoring rows out of the PIN instead: they are about half decoys and Percolator
needs them to place a threshold.

---

## 10. Quantification

andes quantifies at the **feature level** inside the search run and leaves normalization across
samples, peptide-to-protein roll-up and statistics to quantms (with MSstats / MSstatsTMT),
which knows the experimental design. Both modules run after rescoring, on
the target PSMs at `q ≤ --psm-fdr` (default 0.01), one per precursor of a spectrum: the one
that Percolator kept, which need not be the rank-1 PSM of the search. For a spectrum of unknown
charge, searched at several charges, the accepted PSM with the best search rank is quantified. Without `--rescore`
every rank-1 target PSM is quantified and the tables must be filtered
downstream (a warning says so).

MS1 scans are stored losslessly in private temporary files after each input run is
searched, then loaded one run at a time for quantification and precursor purity.
They do not remain in memory while Percolator runs. Scratch space is approximately
12 bytes per centroid plus scan headers; files are removed when the run exits
normally or returns an error. `--temp-dir` chooses the scratch directory (default: the
directory of the output files). With `.raw` inputs a directory given by `--temp-dir` also gets the
folder of the Thermo reader assemblies (`andes-thermo-…`, a few MB), which stays there for later
runs; without the flag it is in the system's temporary directory. Other users must not be able to
replace that folder: a directory they can write to, or one below such a directory, is not used
unless it has the sticky bit. The system's temporary directory is then tried, and a run that finds
no safe one stops with an error. A
single input run's MS1 scans still need to fit in memory while it is processed.

### Isobaric reporter ions (`--tmt <plex>`)

* **Extraction.** For each quantified spectrum, the most intense centroid within `--tmt-tol` of
  each reporter m/z of the kit (the quantms channel tables: TMT 6/10/11/16/18/32/35-plex, iTRAQ 4/8-plex);
  0 when absent. `--tmt-level 2` reads the identified MS2; `--tmt-level 3` reads the MS3 whose
  `<precursor spectrumRef>` (mzML) or `Master Scan Number` trailer (`.raw`) is that MS2 — the MS3
  scans are kept by the reader for this and are never searched. The default `--tmt-tol` follows
  the reporter scan: SPS-MS3 reporters are read in the Orbitrap even when the MS2 is an ion-trap
  scan, so `--tmt-level 3` defaults to 20 ppm (10 ppm for TMTpro 32/35-plex). A reporter scan
  whose recorded scan window (`scan window lower/upper limit`, the `.raw` acquisition range) does
  not reach every reporter m/z is not quantified — an automatic first mass above 126 Th never measured the low channels,
  and their zeros are not ratios — and is counted in the log.
* **Impurity correction** (`--tmt-correction <file>`). The kit lot sheet in the quantms text form,
  one line per channel in kit order, `-2/-1/+1/+2` percentages separated by `/` (eight columns
  `-2C13/-N15-C13/-C13/-N15/+N15/+C13/+N15+C13/+2C13` for TMTpro 16/18), optional `<channel>:`
  prefix, `#` comments, `NA`/`-1` for no spill. Labels must match kit order; rows whose percentages
  sum to more than 100 are rejected. The observed vector is solved as `observed = M · true`
  by non-negative least squares, so corrected intensities agree with OpenMS IsobaricAnalyzer
  for the same matrix. Without a sheet, no correction. The raw values are always kept (`raw_` columns, parquet
  `additional_intensities`).
* **TMTpro 32/35-plex** (`tmt32`, `tmt35`). The deuterated reagents put a 2H in place of a 13C in
  the reporter, so each `D` channel sits 2.9 mDa above its non-deuterated twin; the default
  `--tmt-tol` is 10 ppm instead of 20 ppm (a window must stay below 10.8 ppm at 135 Th). Channels
  are reported in OpenMS's kit order (`128N`, `128C`, `128ND`, `128CD`, ...), not by m/z. There is
  no impurity correction: OpenMS ignores a sheet for these kits and applies the identity, and
  `--tmt-correction` is refused before the database is loaded. Peptides are searched with the
  TMTpro tag mass (304.2071 Da); each deuterated tag is 2.9 mDa heavier, which the default 20 ppm
  precursor window absorbs. Below 8.8 ppm (three deuterated tags on a 1000 Da peptide) andes
  warns that the deuterated channels' precursors can fall outside `--precursor-tol`.
* **Precursor purity.** The share of the MS1 isolation window's ion current that belongs to the
  precursor's isotope envelope, in the last survey scan at or before the MS2 scan and the first one
  after it, both at its FAIMS compensation voltage. The ion currents of the two are interpolated
  linearly to the time of the MS2 scan; when only one of them exists it counts alone. The
  scan the precursor references (mzML `<precursor spectrumRef>`, `.raw` `Master Scan Number`) is not
  used: an instrument that picks its precursors while it records the next survey scan names one that
  is older than the last survey scan before the MS2 scan. In each survey scan the most intense peak
  within 10 ppm of the precursor m/z anchors a ¹³C isotope ladder (10 ppm per step, both
  directions); the isotopes that fall inside the strict isolation window count as envelope. The
  window is centred on the isolation target m/z (mzML `isolation window target m/z`), not on the
  precursor m/z: when the instrument isolated a heavier isotope than the monoisotopic m/z it
  assigned, the window covers what was actually isolated. On `.raw` input the
  target is the isolated m/z of the scan filter, and the window is moved by the filter's isolation
  offset when it has one.
  Without a recorded target the window is centred on the precursor m/z. This is the ladder of OpenMS's precursor
  purity without its fuzzy window border, and with ¹³C spacing and a two-sided nearest-peak match
  (stepping by the neutron mass misses the upper isotopes). OpenMS can also weigh the two survey
  scans by their time (after Savitski et al., *Anal Chem* 2011, doi:10.1021/ac201760x); it
  interpolates the two purities, andes the ion currents. Reported per PSM. Needs the scan's time and
  the isolation window offsets in the file, and is not computed under
  `--chimeric=precursor`.
* **Signal-to-noise.** Orbitrap reporter scans carry the instrument's noise estimate: per
  centroid in a Thermo `.raw`, and as the `sampled noise m/z array` / `sampled noise intensity
  array` of an mzML converted with noise data (ThermoRawFileParser's noise-array option). The noise at each
  reporter m/z (linear between the sampled points) divides the reporter intensity (the corrected
  one when `--tmt-correction` is given) into a per-channel signal-to-noise, written as the `sn_`
  columns and their sum `reporter_sn_sum`. Both noise sources give the same values on the same
  scans. Ion-trap reporter scans, and mzML written without noise arrays (the converters'
  default), have none: the `sn_` cells stay empty.
* **Explained ion current.** How much of the MS2 scan the peptide explains, the
  `ExplainedIonCurrentRatio` of the PIN, written as `explained_ion_current`: the intensity of the
  peaks nearest to the prefix and suffix ions of the scoring model, neutral losses included,
  divided by that of the spectrum the search scored (without the precursor peaks, at most 20 peaks
  per 100 Th, reporter ions included). A peak that fits two ions counts twice, so a value can
  exceed 1; its order among the scans of a run tells more than its size.
  Fragments of co-isolated peptides lower it, also when the survey scan does not show them. A
  transferred scan has none.
* **Interference of MS3 reporters** (`--tmt-level 3`). An SPS-MS3 scan takes its reporter ions from
  the fragments isolated in up to ten m/z windows of the MS2 scan, which the file lists (the
  `SPS Mass` entries and the isolation width of a Thermo `.raw`, the `isolationWindow` of each
  precursor of an mzML). `interference` is the share of the MS2 signal inside those windows that no
  labelled b or y ion of the peptide explains: u / (u + l), with l the summed intensity of the peaks
  within the fragment tolerance of a b or y ion that carries the tag, or of its first two isotope
  peaks, and u that of the peaks no b or y ion explains. A fragment without the tag yields no
  reporter ions and counts in neither. Ions are singly and doubly charged, and triply for a
  precursor of 4+ or more. The ions after a neutral loss that a modification declares (the
  phosphate of a phosphopeptide) count like the ions themselves; losses of water and ammonia do
  not and count as u. The value is empty when the file states no windows, leaves out the target or
  the width of one, or they hold no signal; the log counts these scans. With real-time search the
  instrument isolates fragments of the matched peptide, so the share is small there.
* **Quantified PSMs.** With rescoring, the PSMs at `--psm-fdr` (and `--pep` when given), the
  rule of every identification output; without rescoring, every rank-1 target PSM.
* **No filter on the quality of a scan.** Every quantified PSM is written with its reporter
  intensities and what was measured of its scan: `purity`, `explained_ion_current`,
  `reporter_sn_sum` and `interference` in `tmt.parquet`, and the same in the
  `additional_scores` of the QPX feature view, where the purity is `precursor_purity`. andes drops and weights none of them: the protein
  totals and Top3 of the QPX protein view add every one. How much a scan counts in a protein
  ratio is for the downstream roll-up to decide. Low-purity scans carry most of the interference
  and ratio compression of SPS-MS3 data, so a ratio should not be taken from the plain total.
* **Interference unmixing** (`--tmt-unmix auto|on|off`, `auto` by default). The reporter ions of a high-resolution
  MS2 scan come from everything the quadrupole isolated, and purity misses most of it: much of
  the co-isolated ion current is below the MS1 detection limit. Each quantified scan gets an
  isolation-window record from the MS1 scans before and after it (same FAIMS voltage), linearly
  interpolated to the MS2 retention time: the window's ion current, the part of it on the
  identified precursor's isotope envelope (calculated m/z, 10 ppm), and an estimate of the ion
  current hidden below the detection limit (the scans' 5th-percentile centroid intensity × the
  centroid density within ±5 Th × the window width). Per run, a robust non-negative regression
  explains each scan's summed reporter intensity by the precursor's share of the MS2 peptide ion
  current (one yield per charge class: ≤ 2, 3, ≥ 4), the co-isolated share and the hidden ion
  current. It starts close to the coefficients with the least sum of absolute deviations over all scans
  (50 rounds of reweighting, [Schlossmacher, *J Am Stat Assoc* 1973](https://doi.org/10.1080/01621459.1973.10481436)),
  each deviation relative to the scan's peptide ion current × the median reporter yield of its charge
  class. A few very bright or empty scans have little influence on this start, which lowers the risk
  that a rare charge class or the scans with co-isolated signal are rejected as outliers. The fit then
  leaves out the outliers in eight rounds, measuring how far a scan is off as the logarithm of observed over predicted, so
  scans with almost no reporter signal (a wrong or an unlabelled match) do not pull the yields to
  zero. The coefficients are the run's scale factors; no ground truth or reference channel is used. A scan's
  `interference` is the predicted reporter share that is not the precursor's (capped at 0.8), and
  `unmix_<channel>` = intensity − λ × interference × summed intensity × the run's mean channel
  profile (floored at 0), with the strength λ in 0..1: 1 for `on`, learned per run for `auto`. A run
  with fewer than 100 modelled scans gets empty `unmix_` cells and a WARN. The existing channel
  columns are unchanged in every mode; they stay the quantification columns of the QPX feature table
  (`intensities`), with the unmixed values alongside as the `unmixed` additional intensity. Removing
  interference decompresses ratios at the price of a higher CV (the remaining signal is smaller and
  keeps its noise); λ sets that trade per run. SPS-MS3 reporters (`--tmt-level 3`) are not modelled:
  their `interference` is measured (above) and they have no `unmix_` columns.
  *Learned strength.* A scan's sum-normalised profile is (1 − λe)·t + λe·b: its protein's clean
  profile t plus the run's mean profile b in proportion to the estimated interference e. Within
  each protein (scans whose PSM maps to one protein, proteins with at least two), t is estimated
  for each scan from the protein's other scans (mean profile weighted by (1 − e)², so the clean
  scans define it, with the share of b the reference itself holds removed), and λ is the
  least-squares slope through the origin of the scan's deviation from t on e·(b − t), weighted by
  the reference mass C/(C + 1) (C in units of one fully clean scan) and iterated to its fixed
  point, clamped to 0..1. Proteins whose profile is near b carry no weight on their own. Noise in
  the profiles is orthogonal to the regressor, so it does not bias the slope; a
  profile-distance objective would, because every subtraction amplifies each scan's noise. Agreement
  among all scans is not used: it would reward moving every profile to the run's mean. If the
  slope's information weights add up to fewer than 100 effective scans (Kish), the run cannot teach
  λ and keeps λ = 1: the interference estimate is fitted on the run itself, so without evidence
  against it, it is kept in full. The `tmt.parquet` metadata records the mode
  (`andes.tmt.unmix` = `off`, `on` or `auto`) and each run's λ (`andes.tmt.unmix_strength`,
  `run=λ` joined by commas).
* **Not done here:** reference-channel ratios, channel normalization, protein aggregation.

```bash
andes --spectrum tmt_run.mzML --database human.fasta \
      --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" \
      --rescore --psm-fdr 0.01 --tmt tmt10 --tmt-correction lot_XY.txt \
      --output-parquet run.idparquet
```

#### TMT study (`andes quant finalize` on per-run tables)

A study of many TMT runs (plexes and fractions, one SDRF) gets one score scale and one FDR when
the runs are searched on their own **without** rescoring and their PINs are rescored together.
`andes quant finalize` on the directory of the per-run tables then puts the pooled result back on
every reporter row:

```bash
# per run (any machine): reporters, purity, S/N and interference into <run>.tmt.parquet
andes --spectrum Fr01.raw --database human.fasta --sdrf study.sdrf.tsv --tmt tmt10 \
      --output-pin tmt/Fr01.pin
# once: rescore every run's PIN together (all.pin: the PINs concatenated, one header), then the study step
andes rescore --temp-dir spill/ -Y --results-psms all.t.psms --decoy-results-psms all.d.psms all.pin
andes quant finalize --quant-dir tmt/ -o study --database human.fasta --sdrf study.sdrf.tsv \
      --psms all.t.psms --decoy-psms all.d.psms [--output-parquet qpx/]
```

* **Join.** Each run's rows get the pooled q, PEP and score of their PSM on (run, SpecId); rows
  at pooled q ≤ `--psm-fdr` (and pooled PEP ≤ `--pep` when given) are kept. A table with per-run q-values (a search with `--rescore`)
  or from `--mbr` is refused, because it only holds the PSMs at that run's threshold.
* **Measures.** `purity`, `explained_ion_current`, `reporter_sn_sum` and `interference` are the run's, unchanged, in the
  study table and in the QPX feature view.
* **Protein groups.** The study's groups (the inference of `andes inference` over the same pooled
  results, `--database` and the search's database options) at `--protein-fdr`: `pg_accessions`,
  `anchor_protein`, `unique`, `pg_q_value`, empty when the peptide has no group at the cut.
  Without a fixed modification list the tag of the run tables' kit is added to the default one,
  as the search does; `andes inference` reads no run table, so give it the tag in `--fixed-mods`.
* **SDRF design** (`--sdrf`). Runs are matched by data file name. Per row: `plex` (the files
  whose channels have the same samples, technical replicates and `comment[cohort project]`,
  the column `andes cohort` adds, numbered in SDRF order), `fraction`
  (`comment[fraction identifier]`), `instrument` (`comment[instrument]`), and per channel
  `sample_tmt_<ch>` (source name) and `role_tmt_<ch>`: `reference` when
  `characteristics[pooled sample]` is `pooled` or `SN=...` or `characteristics[biological
  replicate]` is `pooled`; `blank` when a `characteristics[...]` cell, or the last word of the
  source name, is `blank` or `empty`; otherwise `sample`.
* **Output.** `<base>.tmt.parquet` (`andes.tmt_study.schema` 2.2): one row per (run, PSM) with
  the run table's reporter columns (`tmt_<ch>`, `raw_`, `sn_`, `unmix_`) and the columns above.
  With `--output-parquet DIR`, `quantms.feature.parquet` (the rows in a group; m/z computed
  from the peptidoform, `observed_mz` equal to it) and `quantms.pg.parquet`.
* **Protein quantities.** `quantms.pg.parquet` carries the default protein quantities per plex
  and channel (see the QPX views below); a plex is every run with the same SDRF plex, a run
  when the SDRF gives none, and rows that fail the gate are left out.
* **Not done here:** reference-channel ratios, normalisation and the sample annotation beyond
  the source name (downstream, from the SDRF).

### Label-free MS1 features (`--lfq`)

* **Targets.** One per (peptidoform, charge, run) from the best confident PSM, with its retention
  time as the anchor; the theoretical isotope envelope comes from the peptide's elemental formula
  (standard residues exact; modification deltas as averagine atoms).
* **Extraction.** The first four isotope chromatograms at `--lfq-tol` over ± `--lfq-rt-window`
  around the anchor, from every MS1 scan of the run (16 bytes per centroid in memory;
  kept in a temporary MS1 table, the `<stem>.ms1.parquet` format, between search and
  quantification). The monoisotopic trace is smoothed
  (5-point Savitzky–Golay by default). `--lfq-gaussian-width <seconds>` instead uses an
  RT-weighted Gaussian kernel (width = eight sigma, finite support ± four sigma), following
  the common eight-sigma width convention. This optional setting can reduce premature boundaries in noisy
  traces; choose it for the chromatography and validate accuracy and coverage on held-out runs.
  It also changes the feature-score distribution: a width that improves dilution ratios on
  one acquisition can sharply reduce acceptance at the same feature-q cutoff on another.
  Audit both diagnostic features and accepted features; this is an experimental opt-in setting.
  Both targets and decoys use the same smoothing; integrated intensities always come from raw
  traces. The peak that contains the anchor is climbed to its apex, and each
  boundary is placed two half-widths at half maximum from the apex (±2.35 σ of a Gaussian, 98 %
  of its area) or at an earlier deep valley (the trace fell below half the apex and rose 1.5x
  again). Every isotope is integrated (trapezoid, intensity·seconds) over the same boundaries.
  Intensity = summed isotope areas; the apex height and per-isotope areas are reported too.
* **Envelope check.** Cosine between the per-isotope areas and the theoretical envelope;
  targets and decoys below `--lfq-min-cosine` are excluded before competition. The diagnostic
  outputs retain all target features. A feature whose monoisotopic area holds
  less than 30 % of its theoretical share is not reported at all: its M+1.. traces belong to an
  isotope-shifted species (a deamidated form, say), not to the target.
* **Resolution check.** Each run's MS1 scans are tested once: Orbitrap/TOF survey scans give 70–95 %
  of their most intense centroids an isotope partner within 10 ppm. A run far below that is
  reported as low-resolution in a warning; label-free areas from it are not meaningful.
* **Feature q-value (experimental).** Each target gets a decoy twin extracted 11 Th above it;
  unrelated real peptides can occur there. The score
  `cosine³ · (1 − |Δrt|/window)^⅓ · √(apex/max apex)` uses the maximum apex over both targets
  and decoys. After applying the same cosine cutoff to both, picked competition retains the
  higher score (exact ties go to the decoy). The `(decoys + 1)/targets` estimate is evaluated
  over complete equal-score groups and converted to monotone q-values. `lfq.parquet` marks target
  winners at q ≤ `--quant-fdr` (0.05 when unset) as `accepted`; it and the QPX parquet retain all target features,
  with no feature q-value for ineligible targets or targets that lost competition.
  These are decoy-based estimates, not a demonstrated error-rate guarantee: the shifted-decoy
  model still needs calibration on representative negative-control/entrapment datasets.
  PSM identification FDR and quantitative accuracy are separate from this estimate.
  Feature competition does not replace PSM confidence: an incorrect peptide assignment
  can still anchor a convincing MS1 trace and survive the feature filter.
* **FAIMS.** On runs with several FAIMS compensation voltages the survey scans of each voltage
  form their own chromatographic series, and each precursor is extracted from the series of the
  voltage its PSM was acquired at. (Interleaved voltages otherwise put zeros between every
  measured scan, which truncates the peak boundaries: on a three-voltage Lumos run the mixed
  series gave a median integration window of 4 s instead of 22 s and areas ~10x too small.)
* **Runs.** Each `--spectrum` file is quantified on its own identifications; `lfq.parquet` holds
  the features of every file (`filename`). Transfers between runs are `--mbr` (below).
* **Not done here:** normalization, delayed-normalization or top-N protein intensities.

```bash
andes --spectrum run1.mzML --spectrum run2.mzML --database human.fasta \
      --rescore --psm-fdr 0.01 --lfq --output-parquet runs.idparquet
```

### Match between runs (`--mbr`, `andes quant`)

A precursor (peptidoform and charge) identified in some runs is measured in every run, so
each (precursor, run) gets one consistent quantity. Four stages, run in one process by
`andes search --lfq --mbr --rescore` on two or more inputs, or one at a time over a quant
directory (for a pipeline that scatters runs over machines):

```bash
# per run (any machine): MS1 + PSM tables into the shared directory, PIN, Percolator
andes --spectrum a.mzML --database db.fasta --output-pin a.pin --quant-dir q/
andes --spectrum b.mzML --database db.fasta --output-pin b.pin --quant-dir q/
# once: the library, from each run's Percolator results
andes quant library  --quant-dir q/ [--psm-fdr 0.01] [--pep 0.05] \
      --psms a=a.target.psms --psms b=b.target.psms \
      --decoy-psms a=a.decoy.psms --decoy-psms b=b.decoy.psms
# per run (any machine that sees q/); --lfq-tol as in the search, default 10ppm
andes quant extract  --quant-dir q/ --run a [--lfq-tol 10ppm]
andes quant extract  --quant-dir q/ --run b [--lfq-tol 10ppm]
# once
andes quant finalize --quant-dir q/ -o experiment [--quant-fdr 0.01] \
      [--output-parquet dir --database db.fasta --psms all.target.psms --decoy-psms all.decoy.psms \
       [--protein-fdr 0.01]]
```

With `--output-parquet`, finalize writes the QPX views of the experiment and needs the protein
database and the Percolator results of every run (`--database`, `--psms`, `--decoy-psms`, the
database options and modification lists, as [`andes inference`](#several-runs-andes-inference)). It infers the
protein groups once over every run's PSMs, then:

- `quantms.pg.parquet` holds the groups at or below `--protein-fdr` (default 0.01), with the
  decoy groups at the cut, and `feature_counts` (features of the group's unique peptides, and
  all). `contaminant` is true for groups whose lead is a contaminant entry, so only groups that no target entry
  explains ([protein groups](#protein-groups-and-protein-fdr)); decoy groups follow the same rule.
- **Default protein quantities** (QPX 1.4 flattened rows, footer `andes_protein_quant_version`
  1.0). A group with quantified features has one row per quantification unit and label: the unit
  is a run with label `LFQ` (label-free), a run with one row per label (`--label` pairs), or a plex
  with one row per reporter channel, reference channels included (TMT study); `grouped_runs` lists
  the unit's runs. `intensity` and
  `additional_intensities` `total_intensity` are the sum of the group's unique peptides;
  `additional_intensities` `top3` is the mean of its three most intense unique peptides in the
  unit, or of the ones it has when fewer. A peptide is a peptidoform, summed over its charge
  states, fractions and feature rows; on a plex the three are ranked on their intensity summed
  over the channels, so every channel averages the same peptides; ties go to the peptidoform
  that sorts first (tied peptides have equal intensity). Shared and razor peptides are left out;
  values that are zero or not finite are missing (`intensity` null when no peptide has one).
  Values are the feature intensities as written: not normalised, not divided by the reference
  channels (label-free: the feature quantity, transfers included; TMT: the run tables' reporter
  intensities, raw or impurity-corrected as searched). `cv_params` gives `quantification_method`
  `total_intensity` and `andes_group_id`. A group without a quantified feature keeps one
  identification row (`label` and `intensity` null, `grouped_runs` every run). `pg_id` is
  derived from `pg_accessions`, `grouped_runs` and `label` as QPX 1.4 specifies (footer
  `identity_source` `derived`), so it is not a row number. Better protein quantities
  (reference ratios, normalisation, summarisation) are downstream, in mokume.
- Each row of `quantms.feature.parquet` carries its peptide's group: `pg_accessions` (the group's
  accessions), `anchor_protein` (its lead), `unique` (false for a peptide another group also
  contains, assigned to this one as razor) and `pg_global_qvalue`. Features whose peptide counts
  for no group at or below the cut are left out (they stay in `<stem>.mbr.parquet`).
- Only identifications are protein evidence: transfers quantify precursors identified in other
  runs and never add a group.

Protein quantities are left to the downstream roll-up, which reads the two views.

PSMs are joined to the run tables on (run, SpecId). Percolator results come either per run
(`--psms <stem>=<file>` and `--decoy-psms <stem>=<file>` for every run) or as one merged pair
of files (`--psms <file> --decoy-psms <file>`, e.g. Percolator over the concatenated PINs of
all runs). Every SpecId starts with its input's file stem, so SpecIds of separately searched
runs do not collide. Two inputs with the same stem do, and a merged pair over them is
rejected, naming the SpecId and the runs. Where possible, prefer one
Percolator run over the PINs of all runs (one merged pair, or split per run) to a separate
Percolator run per input: the library ranks each precursor by its best score across runs, and
scores from separately trained Percolator models are not on one scale.

Percolator is the slowest stage of this pipeline on a full-size run (a PIN of about one
million PSMs). andes's own `--rescore` runs it in process and passes `-Y`, `--seed 42`,
`--only-psms`, `--num-threads` from `--threads` and the result file paths. When Percolator is run
outside andes, two settings shorten it:

* **Threads.** Percolator trains its three cross-validation folds in parallel when it has
  three CPUs (`--num-threads`, default 3); on one CPU the same run takes about 2.5 times as
  long. The external program's results depend on the thread count (deterministically: the same count gives the
  same output), so keep `--num-threads` fixed when results are compared.
* **`--subset-max-train 300000`.** Trains the SVM on a random subset of 300,000 PSMs (seeded)
  and scores all of them; about a third of the CPU time. On the ProteoBench HF-X runs it
  moved PSMs at q 0.01 per run by -0.1 to +0.2 % and the precursors quantified in at least
  three runs by +0.4 % (transfer q 0.01; median |ε| 0.162 and CV 0.119 before and after,
  E. coli |ε| 0.273 to 0.274). With a whole-protein shuffled entrapment database the PSM entrapment FDP
  went from 0.97 % to 1.01 %, entrapment-only quantified precursors (at least three runs) from
  0.24 % to 0.23 %, and entrapment rows among about 70,000 accepted transfers from 88 to 107.
  100,000 cost about 0.5 % of the quantified precursors.

* **Library** (`quant library`). Reads every run's `<stem>.quant.parquet` (`--runs`, or every
  table in the directory; a missing PSM, MS1 or MS2 table is an error) and joins Percolator's
  `score`, `q-value` and PEP to its PSMs on (run, SpecId) (target and decoy result files; every
  PSM needs a finite `score`). Each joined PSM is checked against the result's residue sequence (flanks and
  modification notation ignored) and target/decoy file. A PSM that disagrees is skipped
  (counted in the log), and a run where more than 1 % of the joined PSMs disagree fails, naming the run and the file (swapped or foreign results). Runs are indexed by sorted stem, precursors by sorted key. A precursor enters
  the library when its best-PSM target/decoy q-value over all runs is at most
  `--mbr-donor-fdr` (default `--psm-fdr`; an entry gate over every PSM's score, not a reported FDR) and
  it has a target PSM at PSM q-value ≤ `--psm-fdr` (and PEP ≤ `--pep` when given, as for
  the per-run quantification). A run identifies the precursor (is a donor) when it has such a
  PSM there: only those PSMs give the identified RT, the alignment
  anchors and the `identified` rows. A run where the precursor has only PSMs above
  `--psm-fdr` (or above `--pep`) gets a transfer, with a transfer q-value, like a run without
  any PSM. A decoy precursor that passes the same entry gate with a decoy PSM at the same
  donor thresholds becomes an *identity decoy*: an entry measured exactly like a target entry
  (identified rows in its donor runs, transfers with their decoy probes elsewhere) but never
  reported. Its observations are added to the alignment after the run maps are fitted, so they
  never move a map but predict its transfers as a target's would. Each entry records its best
  donor PSM (highest score) with its score, q-value and PEP. In process, `--psm-fdr`, `--mbr-donor-fdr` and `--pep` are the search's (default 0.01, `--psm-fdr`, no PEP
  cap), as are `quant library`'s. A joint, reference-free
  retention-time alignment maps every run onto a consensus scale and gives each transfer a
  predicted apex and its uncertainty. The per-run residual width is floored at 0.5 s. The
  uncertainty combines the receiving run's residual width with the donor runs' own widths
  (carried through each run's map), so a precursor seen only in a run with noisy RTs gets a
  correspondingly wide search window everywhere. A run
  with fewer than 50 anchors, or whose anchors cover
  less than 30 % of the RT range, is unaligned: it is logged, neither gives nor receives
  transfers, and keeps the `identified` rows of its own identifications. Two aligned runs
  that share at least 20 identified precursors are linked; the groups of runs connected this
  way are alignment components. Only shared precursors fix the relative RT scale of two
  runs, so each component is fitted on its own anchors, and a precursor is transferred into
  a run only from donor runs in the same component. A run that shares fewer than 20
  precursors with every other aligned run is unaligned.
  When the aligned runs form several components the library log lists them, and each
  extract log counts the transfers and pseudo-transfers skipped because every donor run lies
  in another component. Each entry also gets an empirical fragment spectrum from its best
  donor PSM (highest rescorer score): the peptidoform's b and y ions of at least 3 residues
  (charge 1, and 2 for precursors of charge 3 or more) are matched on that PSM's scan in the
  run's `<stem>.ms2.parquet` at the search's fragment tolerance, and the 12 most intense
  matches are kept (intensities relative to the most intense). An entry with fewer than 3
  matches has no spectrum; the library log counts them.
* **Extract** (`quant extract`, one run, reads `library.parquet`, `alignment.parquet` and the
  run's `<stem>.ms1.parquet`). Every library precursor
  is measured, at the `--lfq-tol` m/z tolerance (ppm; default 10 ppm), by a likelihood template fit of its isotope pattern and elution profile around
  the predicted apex (around the PSM's RT where it was identified), with decoy hypotheses,
  each with the target's prior. A transfer has a mass-defect-preserving m/z shift and up to 4
  random-RT decoys (after PIP-ECHO, Solivais et al., J Proteome Res 2025): the target's own m/z
  at the predicted RT, in the same run, of another library precursor 5 to 11 Da away in neutral
  mass whose RT lies outside the target's search window (more than 4 (s + w) from the predicted
  apex), drawn deterministically per (precursor, run); the RTs follow where peptides elute, so the
  decoys see the background a wrong transfer sees. An identified pair has the m/z shift and an RT
  shift, and keeps its PSM-centred prior, so its decoys search as broadly as the target. Identified pairs are also
  measured as if they were transfers (pseudo-transfers). FAIMS runs are fitted on the series of
  the precursor's compensation voltage (its most frequent voltage among the donor PSMs). A
  precursor whose voltage the FAIMS run lacks is not measured there and is counted in the log;
  it is never fitted on another voltage or on the mixed series. Precursors without a voltage,
  and every precursor in a run without FAIMS, are fitted on the whole run.
  The time scales of the fit come from each run's own MS1, before any row is fitted: the
  median spacing of its MS1 scans (of one FAIMS voltage) is the floor of every RT prior width,
  and the run's elution-width scale is the median fitted width of up to 500 identified pairs
  spread over the library (width free over 0.5–2 times the current scale, re-estimated until a
  round moves it by less than 10 %, starting from 6 s; 6 s when fewer than 20 fits are usable).
  The width prior along the gradient is then fitted on every identified pair around that scale,
  and an identified pair's apex is searched within three of the run's elution widths at its RT
  (at least three scan spacings) of its PSM. Narrow-peak instruments are thus not held to a
  wide fixed width, and a larger neighbouring peak of the same m/z a few widths away is not
  taken for the identified one. A run's best PSM is not always taken on the elution peak: an
  abundant peptide is fragmented again on its tail, minutes after the apex, and that PSM can
  score best, so the fit near the PSM measures the tail. When the fit at the position the other
  runs predict (the pair's pseudo-transfer) is another peak (apexes further apart than the two
  fitted widths together) with more than twice the amplitude of a positive identified fit, the
  identified row takes that fit; its decoys and its pseudo-transfer are unchanged, and the
  extract log counts these pairs. An identified fit without signal, or a lower peak at the
  predicted position, changes nothing. On two disjoint sets of 12 runs of PXD014415 (2026-11-10,
  six human and six human + yeast runs each, one rescoring per set) this applied to 0.75 % and
  0.67 % of the identified cells; the identified cells of human precursors more than a factor of
  2 from the precursor's median over its identified runs fell from 1.23 % to 0.89 % and from
  1.16 % to 0.84 %, and in the brightest tenth of the precursors from 1.80 % to 0.31 % and from
  1.78 % to 0.31 %. Accepted transfers rose by 0.4 %, the yeast transfers into the human-only
  runs among them from 358 to 370 and from 312 to 320. The extract log and the table's `andes.extract.run_scales` tag
  record the scan spacing and the width scale of each run; `quant finalize` logs them.
  Transfer pre-selection (advanced, `--mbr-preselect`, default `true`): before any fit,
  with `--mbr-min-donor-fraction F` (default 0, which keeps every pair), extract skips the
  transfers with fewer other aligned donor runs than F × (aligned runs − 1), rounded up. No pair
  is skipped for the confidence of its donor PSM: that is a transfer feature in finalize. The rule reads the library only
  and skips a pair whole (target and decoys alike, identity decoys by the same rule from their
  own donors), so every kept pair keeps its full set of decoys and the transfer FDR stays a
  K-decoy estimate over the kept pairs. Skipped pairs get no rows and are counted in the extract
  log; the table then carries an `andes.extract.transfer_selection` tag. The pairs the candidate gate below skips are counted on their own in the same log line. On a 500-run study
  F = 0.004 (two donor runs) left out 13 % of the transfer fits (12 % of the extract CPU time);
  the accepted transfers changed less than between two finalize seeds, but 1.1 % of those
  accepted at q 0.05 without it fell in skipped pairs, hence off by default. `false` measures
  every transfer pair.
  Candidate gate (always on above 21 runs): a precursor is also extracted in a run only when at
  least one of that run's 20 most similar runs (Jaccard index of their identified library entries,
  the neighbours of the presence prior below) identified it; a precursor without such a neighbour
  donor is not measured there, with its decoys. A study of at most 21 runs keeps every pair, since
  every other run is then a neighbour. On the 1,800-run PXD010154 the mass-shift decoy rows fell
  from 1.70 billion to 55.6 million; studies of six runs are unchanged. A peptide seen only in runs
  unlike the receiving run is therefore never transferred into it.
  Every transfer row (target and decoys) and every pseudo-transfer with a fit then gets
  MS2 evidence from the run's `<stem>.ms2.parquet`: among the MS2 scans whose isolation window
  holds the row's probe m/z (the decoy's own shifted m/z for a mass-shift decoy) and whose RT
  lies within one fitted width of the fitted apex (the width bounded to 1–20 s), so the scan belongs to the quantified peak, at the entry's
  FAIMS voltage, each is scored against the entry's library spectrum: matched fragments, the
  normalised spectral angle of the square-root intensities (unmatched fragments count as 0) and
  the share of the library intensity matched. The best scan by angle gives the row's MS2
  evidence; no scan gives zeros. Decoys use their target's library spectrum, so a decoy on
  another peptide's peak is scored against that peptide's MS2, as a false transfer would be.
  A pseudo-transfer leaves out the scans of its run's donor PSMs, whose identification makes
  it a pseudo-transfer. The extract log gives, per role and hypothesis, the share of rows with
  a scan in the window and the share an MS2 scan supports.
* **Finalize** (`quant finalize`). A cross-validated GBDT (3 folds by precursor) separates
  transfer targets from their decoys; the transfer q-value is the K-decoy estimate over held-out
  scores, `(D + 1) / (K · max(T, 1)) + D_id / max(T, 1)` at each score threshold (capped at 1,
  then the running minimum), with `D` the mass-shift and random-RT decoys, `K` their ratio to the
  targets and `D_id` the identity-decoy transfers at or above the threshold; the wrong-peak
  part is also reported per decoy family. The two parts estimate two kinds of error. The
  mass-shift and random-RT decoys model the right peptide quantified on the wrong peak. A false
  donor identification is different: the false PSM matched a spectrum of another analyte,
  whose MS1 feature recurs in every run with the same width, tailing and isotope heights, so
  its transfers look like true ones to every feature and to those decoys. Identity decoys
  model it. Under target-decoy competition (the assumption that the PSM q-values already rest
  on) a decoy PSM that passes the donor thresholds is as likely as a false target PSM that
  passes them, and it too sits on a real feature; so the identity-decoy entries stand one for
  one for the false target entries, and their accepted transfers estimate the accepted
  transfers of false donors at each threshold, without scaling. The parts overlap (a false
  donor's transfer can also land on a wrong peak), so their sum is conservative. Identity
  decoys are negatives of the classifier like the other decoys, held out by the same folds;
  only their target probe takes part (their decoy probes do not). With 2 to 16 runs the pooled
  q-value is stratified by the acceptor run, so each run's own decoys hold it to its own false
  rate (a blank or a single-cell run among bulk runs). With more runs it is stratified by a prior of presence: the share of the run's 20 most similar
  runs (Jaccard index of their donor sets) that identified the precursor, in strata whose edges
  are cut from the library so that each holds about an equal share of the (precursor, run) pairs
  without an identification, hence of the decoys (at most 16; 9 on the 50-run PXD014415). A target and
  its decoys share their (precursor, run) and so their stratum, which makes the decoys of a stratum
  its own null; a stratum's q-value is its local K-decoy estimate with kappa pseudo-targets at the
  fold's pooled q-value of the same score, kappa estimated per fold from the spread of the strata's
  decoy-implied false rates at the 1% level beyond what the decoy counts alone give (empirical Bayes;
  mostly 100 to 1,000 on the benchmark sets), so a small stratum takes the pooled estimate. Above 21 runs
  a precursor identified in no similar run is not a transfer candidate in that run (the candidate
  gate of extract), so the strata are cut over the pairs with at least one neighbour donor. Above
  21 runs (when the presence prior counts a subset of the study, not every other run) the
  classifier also skips the target, mass-shift and random-RT rows of the pairs whose presence
  prior is below 0.25 (identity decoys always train): most pairs
  without neighbour donors are true absences that look like decoys, and training on them teaches
  "target candidate against decoy" instead of "present against decoy"; their decoys share every
  prior-derived feature, so the model cannot separate on the prior itself. Identified rows are
  never skipped, every row is still scored, and the q-values stay per stratum. The classifier
  trains in one round: a second round trained on the targets that passed a first-round q-value of
  0.05 made the accepted transfers on the 1,800-run PXD010154 depend on the seed (39,638 to 124,167
  at transfer q 0.01 over five seeds, against 152,925 to 161,427 in one round), and on UPS1 in yeast it
  added 1 to 2 % transfers at the same wrong-peak rate. The transfer classifier is
  allowed to keep its model when the held-out AUC of a fold falls below the training gate, so a
  weak fold scores with its model instead of failing the fold. No donor PSM threshold beyond the donor PSM q-value
  applies: the log10 Percolator PEP of the entry's best donor PSM is a transfer feature, and the
  identity decoys, whose donor PSMs are decoys of the same confidence range, teach the classifier
  what a weak donor costs (leaving the identity decoys below the prior out of training too accepted
  25 to 44 % more of them and 12 % fewer transfers on PXD001819 and PXD009815, three seeds). Against a 0.001 donor gate (2026-11-12, seeds 42, 1 and 7): on the
  single-cell set PXD016921 the accepted transfers into the blank run went from 18, 20 and 5 to
  9, 4 and 9, and those into the four single-cell runs together from 3,184, 3,140 and 2,991 to
  3,644, 3,937 and 3,772 (14 to 26 % more); on PXD014415 the yeast transfers into
  the human-only runs stayed at 0.15 % of the accepted transfers, and on UPS27 the false calls in
  pairs without the top spike levels stayed within the seed spread. The identity-decoy estimate of
  the false-donor share was measured with the 0.001 gate (public six-run LFQ benchmark, peptide-level
  shuffled entrapment, 2026-11-05): 0.28–0.29 % at transfer q 0.01 where the entrapment gave
  0.22–0.26 %, and 0.42–0.47 % against 0.37–0.40 % at 0.05; on 500 runs (PXD042233, 2026-10-21)
  0.26 % against an entrapment 0.40 % at 0.05. It tracks the false-donor share but is not an upper
  bound; the wrong-peak term of the transfer q-value is more than ten times larger at 0.05.
  Each transfer row also gets `transfer_pep`, its posterior error probability: per fold, the
  wrong-peak part `(D / K) / T` and the false-donor part `D_id / T` are each fitted as a
  non-increasing step function of the held-out score (pool-adjacent-violators, no bins), the
  wrong-peak part is shifted on the logit scale to the row's stratum by the maximum-likelihood fit
  of which of the stratum's rows are decoys, and the PEP is their sum, capped at 1. On PXD014415
  the known-false share of transfers (yeast into human-only runs, a lower bound of the false
  share) stays below the mean PEP in every bin; on PXD016921 the blank run's share in the PEP bin
  0.001 to 0.01 was 0.46 to 0.81 % against a mean PEP of 0.57 to 0.60 % (three seeds), at or below
  it elsewhere. It is reported only: acceptance stays on the stratified `transfer_q` (accepting at a
  mean PEP of 1 % pooled over the runs let the false transfers of the blank run rise from 9, 4 and
  9 to 26, 42 and 28, and the yeast transfers into human-only runs of PXD014415 from 0.15 % to
  0.48 %).
  The validation file and the finalize log count the decoys accepted per family (mass shift,
  RT shift, identity) and the transfers the wrong-peak decoys alone would accept. The
  transfer features are the fit evidence, the donor-run count, the library q-value, the best donor PSM's log10 PEP, the
  neighbour donor rate (the share of the 50 runs most like the transfer's run, by the Jaccard
  index of the target entries each run identified, that identified the precursor; computed from
  the donor runs alone, the same way for target and decoy precursors, and never counting the
  row's own run) and the agreement of the row's peak shape with the precursor's identified fits in the other runs
  (the median over those runs, leaving out the row's own run so a pseudo-transfer is not
  compared with its own identification): the log ratio of the fitted width carried onto the
  consensus RT scale, the difference in tailing (the isotope-0 residual after the apex minus
  before it, within three widths, over the fitted profile), and the cosine between the
  per-isotope heights scaled to sum 1. A decoy is compared with its target's donors. Width,
  tailing and isotope ratios describe the peak, not its size: no quantity measured in another
  run is a feature. Without a donor fit in another aligned run the three are 0, 0 and −1. The MS2 evidence is not a feature: it shows that the peptide was
  isolated near the fitted peak, but the decoys cannot imitate the right peptide quantified on
  the wrong peak, so as a feature it accepted many such transfers. It labels the accepted ones:
  an accepted transfer whose best MS2 scan (inside its fitted peak) matches at least 4 fragments
  at an angle of at least 0.6 is `transfer_ms2`, any other accepted transfer `transfer_ms1`. The `+1`
  keeps a small fold from giving q = 0 to targets that merely outscore a few decoys. It is a quant-quality q-value, not an identification
  FDR. The identified pairs and their decoys go through the same estimate with their own models
  (same folds), which gives every identified row a quality q-value `quant_q`: how far its MS1
  feature stands out from what a decoy probe at the same prior finds. Their features are the fit
  evidence only (LLR, apex offset, width, isotope-envelope cosine, elution coherence, M−1 ratio,
  mass error, scan count, isotopes used, amplitude signal-to-noise): no donor count, library
  q-value or measurement from another run. Separate models keep the transfer q-values unchanged
  (an identified pair's prior is centred on its own PSM, so its targets look nothing like
  transfers'). For identified rows `quant_q` is an annotation only (filtering on it is left downstream): at
  matched coverage, flagging at 0.05 improves accuracy and CV only slightly, and it removes
  close to a tenth of the least abundant precursors. A
  transfer below the `--quant-transfer-fdr` threshold, or without a quantity, has no `quant_q`; its `transfer_q` stays. An accepted transfer also has `measurement_q`: the
  running mean, over the run's accepted transfers in ascending probability of a wrong measurement, of that probability. A model on
  the fit evidence alone (the identified features above plus the fitted quantity), trained on the pseudo-transfers, labels a
  measurement wrong when its apex lies beyond the identified fit's width or its fitted quantity differs from the identified one
  by more than a factor of 2 (the area of each fit at its own width, which is not the reported quantity); an identified fit without MS1 support (log-likelihood ratio not above zero) is no reference, and its pair carries no label. A
  held-out calibration turns its margin into a probability. It covers a wrong peak as seen on pseudo-transfers
  (identified cells re-measured blind); it does not see an absent peptide or a wrong donor identity. The `quant_q` of an accepted transfer is the larger of its
  `transfer_q` and its `measurement_q`. `quant_q` is therefore the largest error estimate made for a row (one estimate for an identified
  row, two for an accepted transfer): a cut at t keeps a row only when each of its estimates is
  at most t. It is not the error rate of the rows the cut keeps, which mix rows judged by different estimates. Every row and its
  raw intensity is kept. Pseudo-transfers give an acceptance rate, the wrong-peak rate and the wrong-measurement rate (the label
  above, counted with the same rule; a pair without a positive fitted quantity on both sides is not a training example and is
  counted on its apex alone), which decoys cannot see. The acceptance rate is optimistic as a transfer sensitivity: a pseudo-transfer's
  predicted apex leaves the run's own observation out of the consensus RT, but the run's
  alignment map was fitted with that observation as one of its anchors.
* **Reported quantity.** The extract fit gives each (precursor, run) an apex amplitude `A`
  and an elution width `w`; `A · w · √(2π)` is the area under the fitted profile. Fitting the
  width separately in each run lets one precursor's area jump between runs with the width
  pick alone, so `<stem>.mbr.parquet` and `quantms.feature.parquet` report `A · w' · √(2π)`
  (standard error `amplitude_se · w' · √(2π)`) with `w' = k · w_prior · (width_ratio / k)^λ`.
  `w_prior` is the run's width prior at the row's RT and `width_ratio = w / w_prior` (both in
  `<stem>.extract.parquet`); the precursor's relative width `k` is the median `width_ratio` of
  its identified fits with `A > 0`. At `λ = 0` a precursor has one width relative to each run's
  peak widths; at `λ = 1` the row keeps its own fitted width. Only identified rows take their run's `λ`;
  a transfer keeps `λ = 0`: its fitted width is not confirmed by an identification, and
  transfers of low abundance fit narrower peaks than their precursor's relative width. The run weight `λ`, one of
  `0, 0.1, …, 1`, is learned from the data without labels: it is the weight at which the run's
  normalisation reference cells agree best with the same precursors in the other runs (the
  smallest median absolute deviation of each cell from its precursor's mean over the other
  runs, for precursors in at least 4 runs; two passes over the runs, a tie goes to the
  smaller weight, and a run with fewer than 11 such cells keeps 0). A run whose peaks really
  narrow or widen against its width prior,
  for example at a much lower load, keeps that change in its quantities; a run whose width
  deviations are fit noise keeps the relative width. The finalize log lists how many runs took
  each weight. A precursor without such an identified fit, and a
  row without a width prior, reports its own per-run area. `<stem>.extract.parquet` keeps the
  per-run `quantity` and `quantity_se` (`A · w · √(2π)`) for provenance. `quantity_se` is `amplitude_se × area` with
  `amplitude_se = 1/√den`, the least-squares standard error of the fitted amplitude at the fixed peak shape: the fit error
  of the amplitude, not the cell's run-to-run uncertainty (measured 16-64x below the run-to-run spread of the cell).
* **Trace area of the brightest precursors.** `<stem>.extract.parquet` also keeps a
  template-free area, `trace_quantity`: each isotope trace of the fit, minus its baseline,
  integrated by the trapezoid rule over `[t0 − 3w', t0 + 4w']` with `w' = max(w, w_prior)`
  (longer after the apex, where peaks tail), the isotopes combined with the template
  amplitude's weights `π_i / σ_i²`. The baseline is the median of the window's scans outside
  that range; when the medians before and after it differ by more than 3 standard errors, the
  lower one is used (the other side holds a tail or a neighbouring peak). A side with fewer
  than 3 scans gives no median; with neither side at 3 scans, the baseline is the fit's own
  background (the trace mean less `A · π_i · ḡ`, `ḡ` the mean of the fitted profile). For a Gaussian peak
  the trace area equals `A · w · √(2π)`; for a tailing or otherwise non-Gaussian peak it
  follows the measured trace. The brightest tenth of the precursors (`andes quant finalize
  --quant-trace-fraction`, default 0.1; `--mbr` uses the default), ranked by the median
  `A / amplitude_se` of their identified fits, report it instead of `A · w_p · √(2π)` in every
  run, so a precursor's runs are measured alike; the exception is decided per row: a row whose
  trace area is not positive keeps the template area. Finalize logs the signal-to-noise cut. On six LFQ benchmarks this
  lowered the gross errors of the brightest tenth of the identified cells by 17–43 % and the
  replicate SD on every set, with differential-expression calls unchanged; switching every
  precursor (`1`) made those calls worse on three of four sets. `0` reports the template area
  everywhere. `quant_q` and the transfer q-values do not depend on it.
* **Same-run claims (shared MS1 feature).** A transfer row is *claimed* when another fitted
  target of the same run (identified or transferred) has the same charge, a neutral mass and an
  apex inside the run's claim windows. The windows are learned per run: identified peptides seen
  at two charge states are one compound measured twice, so the differences of their measured mass
  errors and of their fitted apexes give the run's same-compound spread (robust standard
  deviations `σ_ppm`, `σ_t`); the chance density of unrelated same-charge partners is read from the
  outer part of the ±20 ppm × ±60 s search rectangle; a window is the contour where the
  same-compound density `1 / (2π σ_ppm σ_t)` falls to the chance density, `L σ_ppm` ppm and `L σ_t`
  seconds with `L² = 2 ln(f₀ / u)` (L about 4). On the benchmark runs the mass window is 2.2 to 7.4 ppm
  and the apex window 2.3 to 11 s; a run with fewer than 30 such pairs has no claims. The windows
  are written to the extract table's `andes.extract.run_scales` tag. The best claimant (the
  identified one if any, then the nearest apex) and the next two are written to the extract
  table (`claim_precursor`, `claim_precursor2`, `claim_precursor3`, `claim_dt_s`,
  `claim_min_dt_s`, `claim_identified`, `claim_co_apex`, `claim_n`, `claim_n_co_apex`,
  `claim_n_identified_co_apex`) and reported by `<stem>.mbr.parquet` (`claimed_by`, `claim_dt_s`,
  `claim_identified`, `claim_co_apex`, `claim_n_co_apex`, `claim_n_identified_co_apex`) and
  `quantms.feature.parquet` (`claimed_by`, `claim_co_apex`). The claim is co-apex when the two
  apexes are closer than the sum of the two fitted widths: the two probes then measure
  one MS1 feature, whose quantity belongs to both compounds (isobaric residue combinations and
  permutations of the library) or to the claimant alone (a transfer into a run without the
  analyte). In a known-absent benchmark (yeast peptides in runs without yeast) 5.3 % of the
  accepted transfers with a co-apex claimant were absent against 0.16 % of those without a
  claimant, which the pooled decoy estimates do not see.
* **Shared-feature downgrade.** For a transfer row with a claimant, extract looks at the MS2
  scans of the receiving run that cover its feature (within two fitted widths of the apex, the
  probe's m/z in the isolation window): which peptide each scan was identified as (the
  transfer's, a claimant's, another, none) and whether the fragment ions that only the transfer's
  sequence has, and those only a claimant has, are present (the summed hits, intensity shares
  and the best-scoring claimant; `shared_*` columns, only for claimed transfers, about 0.1 s per
  run). `quant finalize` gives each accepted transfer with a claimant to a small
  gradient-boosted classifier (150 trees of 4 leaves, `resources/quant/shared_feature_model.txt`,
  compiled in, with its provenance) that reads the claim geometry, the MS2 evidence, the
  transfer q-value, `llr` and the fitted width; a transfer whose probability of being another
  compound's feature exceeds the model's threshold (0.7) is reported as `shared_feature` in
  `<stem>.mbr.parquet` instead of `transfer_ms1` / `transfer_ms2`, with its quantity, `transfer_q`
  and `quant_q` unchanged and no row of any other type changed; downstream tools leave it out
  as they leave out `below_threshold` rows, and `quantms.feature.parquet` does not carry it. The
  model was trained on four benchmark truth sets and one known-absent set (positives: yeast
  transfers accepted in the 20 human-only PXD014415 runs; negatives re-weighted to the
  positives' claimant exposure, and the accepted cells of PXD009740, PXD009815, ProteoBench QE and
  ProteoBench Astral; the true low-level UPS1 transfers weighted 50 times), and judged
  leave-one-dataset-out. With the windows and the evidence above, on those sets it takes about 30 %
  fewer absent yeast transfers than tightening `transfer_q` to the same number of transfers
  (PXD014415), with identified rows identical, no loss of UPS1 within-2x detections or of
  differential-expression calls beyond the seed-to-seed spread, and unchanged blank-run rows.
  Finalize logs the number of `shared_feature` rows.
* **Identified-ion overlap.** `quant extract` records, for every fitted row (targets and every
  decoy hypothesis), the identified targets of the run (identity decoys left out, same FAIMS
  compensation-voltage series) that put one of the isotope peaks their own fit used on a trace the
  row used, inside the extraction mass tolerance and co-eluting (apex distance within the sum of
  the two widths): their number (`overlap_n`) and the largest ratio of that ion's fitted height on
  its isotope trace to the row's own fitted height on the matching trace (`overlap_share`; traces
  where the row's own height is not positive are skipped). Both heights are fits of each row's own
  peak shape to the measured traces, not a split of the signal between the two ions. `quant
  finalize` reports an accepted transfer as `shared_feature` when `overlap_share` is at least 1. The rule acts after the transfer q-values, so it only removes targets from the
  accepted set and the decoy estimate is unchanged. On three truth sets (seeds 42, 1 and 2,
  against the same build without the rule) it takes 2.1 % (PXD001819), 5.0 % (PXD009815) and
  6.3 % (PXD014415) of the accepted transfers. The share of UPS1 transfers more than 2x off the
  design falls from 7.65 to 6.33 % (PXD001819) and from 17.2 to 15.7 % (PXD009815), and the yeast
  transfers accepted into the 20 human-only PXD014415 runs fall from 20.8 to 15.1 per 10,000.
  The same overlap measured against every transfer candidate and given to the transfer
  classifier as two features raised those error rates instead (the candidates crowd the dense
  m/z and RT regions that the shifted decoys leave, so overlap became a target signal).
* **Normalised quantity.** `<stem>.mbr.parquet` also reports `quantity_normalized`: the reported
  quantity divided by `2^o`, where `o` is the run's log2 offset at the row's apex RT. The
  offsets are fitted across runs on the identified rows with `quant_q ≤ 0.01` of precursors
  seen in at least 3 runs (all runs when there are only 2): starting from 0, each of 5 rounds
  sets a precursor's level to the mean over its runs of `log2 quantity − o`, gives each cell
  `z = log2 quantity − level`, and sets a reference cell's `o` to the median `z` of the 50
  reference cells of its run just before and the 50 just after it in apex RT order (its own
  `z` left out). Any other row takes the median `z` of the 50 reference cells before and after
  its apex. The offset carries the run's loading and the changes of its ion signal along the
  gradient (electrospray drifts of seconds to minutes, which a single factor per run cannot
  follow). It assumes most precursors do not change between runs. A run with fewer than 20
  reference cells, and every run when fewer than two runs have them, reports null.
  `quantity` and `quantity_se` stay the raw measurement, and `quantms.feature.parquet` carries
  the raw `quantity` (normalisation there is the downstream tool's choice); `quantity_se`
  scales by the same factor as `quantity_normalized / quantity`.

`library.parquet` records a fingerprint of the library (and of `alignment.parquet`, checked on
read); each extract table records that fingerprint and its `--lfq-tol`. `quant finalize` fails,
naming the file, on an extract made from another library (stale) or at another tolerance than
the other runs. The fingerprint covers the library, not the MS1 tables or the run tables: after
searching a run again, run `quant library`, every `quant extract` and `quant finalize` again.

**Memory of the global stages.** `quant library` reads the run tables one run and one record
batch at a time, twice (the precursor keys first, then the PSMs joined to that run's scores),
and keeps per-precursor aggregates only: its memory follows the precursors and their donor runs
plus one run's scores, not the PSMs of every run. With one merged pair of Percolator files the
whole pair, and every SpecId, is held. `quant finalize` is a map-reduce over the runs: each
run's extract table is read on its own, in record batches cut at precursor boundaries, and the
runs are processed in parallel (`--threads`). What a row needs from other runs is either a
per-precursor summary (the relative width, and the sorted donor fits around their median,
which give the shape features' median over the other runs) or a global model, so every
reduction is exact: training rows, held-out scores (merged run by run; the K-decoy q-values are
built from the sorted scores), normalisation cells (and the run width weights learned on
them) and validation counts. Each run's output
rows go to a temporary table, and the tables are merged by (precursor, run) into
`<base>.mbr.parquet`. Temporary tables go next to the output, or to `--temp-dir` (for example
a local disk); they are removed at the end. Two caps bound the models: each GBDT trains on at
most `--max-train-rows` rows (default 3,000,000; above it, the rows of a hashed sample of
(precursor, run) pairs, so every precursor still trains in some runs and a target stays with
its decoys; all rows are still scored), and the run normalisation fits at most
`--max-norm-cells` reference cells (default 20,000,000, about 150 bytes each; above it, a
hashed sample of whole precursors, which coarsens the RT-local offsets). Below the caps the
outputs are byte-identical to an all-in-memory run, whatever the number of threads. Two more
limits only trade memory for passes over the tables: `--max-donor-fits` (identified rows
summarised per pass, default 12,000,000) and `--max-held-scores` (held-out scores in memory
per classifier, default 64,000,000; above it they are sorted into temporary tables). `--seed`
(default 42) sets the folds, the models and the samples. The transfer classifier is bagged:
each fold's score is the mean margin of `--transfer-models` GBDTs (default 8), each trained on
its own hashed sample of at most `--max-train-rows` rows with its own seed (`--transfer-models
1` is the single model of earlier versions). One model trained on a sample of a few million of
hundreds of millions of rows moves the scores near the threshold more than their evidence
does: on 500 runs, two seeds of one model shared 49 % of the transfers accepted at transfer q
0.01 (82 % at 0.05), and more training rows did not help (4 and 16 times the rows: 64 % at
0.01, 86–87 % at 0.05). With the neighbour donor rate and 8 members they share 79 % (94 % at
0.05), with 16 members 84 % (96 %); the neighbour donor rate alone shares 57 % (86 %) and
accepts 2.9 times the transfers at 0.01 (1.5 times at 0.05), with the pseudo-transfers accepted
at 0.05 rising from 26.5 % to 38.3 % at a wrong-peak rate of 4.3 % (4.0 % before). Each run's held-out transfer scores are kept in a temporary table between the scoring
pass and the output pass, so the members score every row once. Memory follows the library, these
limits and one run's output rows per thread; the term that grows with the data is the pooled
q-value step function of each classifier, 12 bytes per step (74 million steps, 0.9 GB, on 500
Orbitrap runs with 464 million extract rows). On those 500 runs with 16 threads finalize took
18.0 minutes at 11.7 GB peak with 8 transfer classifier members (2026-10-23, transfer q 0.05;
about 3.5 GB of it the library; the members' training samples add about 4.7 GB), against 9.7
minutes at 7.5 GB with one, and 1.9 to 2.7 hours at 10.3 GB for the earlier precursor-shard
version. With `--output-parquet`, the protein inference over the 30.6 million PSMs at q ≤ 0.01
takes finalize to 25.8 minutes at 45.2 GB.

`--mbr` without `--quant-dir` writes the per-run artifacts to a temporary directory (under
`--temp-dir`, by default next to the output): each run's `<stem>.ms1.parquet` (about 5–6 bytes per centroid; about 200 MB for an
Orbitrap run with 38 million MS1 centroids) and `<stem>.ms2.parquet` (at most 100 centroids
per MS2 scan) plus its tables. For large runs pass
`--quant-dir` on a disk with room. Any search that quantifies also keeps a temporary copy of
each run's MS1 table under `--temp-dir` until quantification ends. In-process, the stages run
after every search output is written and the search state is freed, one run's MS1 at a time.

With `--tmt`, `--mbr` transfers reporter ions instead (next section); the rest of this paragraph
is about `--lfq --mbr`. With `--output-parquet`,
`quantms.feature.parquet` holds the match-between-runs rows (identified, `transfer_ms2` and `transfer_ms1`)
and replaces the per-run `--lfq` feature rows, which stay in `<stem>.lfq.parquet`;
below-threshold transfers and precursors that fail the library
entry gate are not in it (§3f). With `--rescore`, the search's protein groups give each feature
its group and `quantms.pg.parquet` holds the groups at `--protein-fdr` (0.01 unless given), as
`quant finalize --output-parquet` does.

The stage path and the in-process run use the same code on the same files. With `--rescore`
(Percolator) they give identical `<stem>.mbr.parquet` and `<stem>.mbr_validation.parquet` rows
for the same Percolator results,
`--psm-fdr`, `--mbr-donor-fdr`, `--pep` and `--lfq-tol`: pass the search's `<pin>.percolator.target.psms.txt` and
`<pin>.percolator.decoy.psms.txt` to `quant library`. The native engine and an external
Percolator write the same files.

**Known limits (memory).** The library stage holds every run's best PSMs (targets and
decoys) with their joined scores at once, so its memory grows with the total PSM count across
runs, about 0.5-0.7 KB per PSM (around 100 GB for 1,000 long runs). Finalize holds
every run's extract rows at once, and each extract loads the whole alignment. Streaming these
stages is planned.

### Match between runs for reporter ions (`--tmt --mbr`)

Opt-in. Off, nothing changes: the outputs of a `--tmt` run are byte-identical to a run without the
flag. On, a precursor identified at PSM q ≤ `--psm-fdr` in one run gets reporter values in the
runs that lack it, from an MS2 scan that carries no identification there. Only high-resolution
MS2 reporters qualify: the run is refused for SPS-MS3 reporters (`--tmt-level 3`, or the level
resolved from the data) and for ion-trap MS2, whose transferred scans are not quantified reliably.
It needs two or more inputs, `--rescore` and `--tmt <plex>`, not `--lfq`;
the per-run tables of `--quant-dir` (or a temporary directory removed at exit) are used as in the
label-free form, and each run's `<stem>.ms2.parquet` additionally holds the raw reporter
intensities, the precursor purity and the summed signal-to-noise of every MS2 scan (schema 1.1;
tables of runs without `--mbr` stay 1.0).

* **Candidates.** The donors are the precursors of the label-free library (same entry gate, donor
  PSMs and joint retention-time alignment as `--lfq --mbr`). In a run that lacks a donor, a candidate
  is an MS2 scan with no identification at q ≤ `--psm-fdr`, a scan range that covers every reporter,
  at least one reporter ion, the donor's charge (or none recorded), a selected m/z within a window of the donor's theoretical m/z and a retention time in
  the aligned window. Both windows are learned per run from its own identified pairs: the m/z window is
  the median error plus three robust standard deviations of the identified scans, the retention
  window three robust standard deviations of the residuals of identified precursors predicted
  without their own run. The candidate whose fragments match the donor's library spectrum best
  (spectral angle) is the transfer; a scan claimed by several donors goes to the best match.
* **Quantity.** The impurity-corrected reporter vector of the candidate scan (`--tmt-correction`),
  as for identified PSMs, with the scan's signal-to-noise and, with `--tmt-unmix`, the
  interference removed by the model fitted on the run's identified scans. Transferred rows carry no
  PSM q-value.
* **Risk and `quant_q`.** Everything is learned from the run set itself, without the experimental design.
  - *Clean scan.* A free scan near a donor's m/z and retention time often holds another peptide too,
    whose reporters pull the channel ratios towards that of the bulk. Such a scan matches the
    donor's library spectrum worse than identified scans do. The spectral angles of identified scans
    to the library spectrum of another run give the first distribution, those of the candidates the
    second; the candidates are read as a mixture of the first and an unknown rest. The share of the
    first part is estimated from the candidates' upper tail: the smallest, over cuts with at least 200
    candidates (a quarter of them when there are fewer than 800), of the ratio of the two tails raised by 1.645 standard errors, so that the smallest
    of many ratios is not pulled down by sampling noise. It is an estimate, not a confidence bound on
    the share. `p_clean` is that share times the ratio of the two densities at the candidate's angle,
    monotone in the angle (isotonic) and at most 1. This is mixture proportion estimation from
    positive and unlabelled data (Elkan and Noto, KDD 2008, doi:10.1145/1401890.1401920; Blanchard et
    al., JMLR 11:2973, 2010).
  - *Donor.* A misidentified donor matches its own spectrum in the next run as well as a right one, so
    the angle cannot show it. The decoy precursors that pass the donor gates are transferred with
    the same alignment, windows and competition for scans as the targets. A logistic model of the
    donor PEP separates their transfers from those of the targets, and its odds are the share of
    wrong donors. With too few decoy transfers (20 in the training folds) the PEP is used as it is.
  - *Noise floor.* How often an identified scan with the same signal, purity, signal-to-noise and
    fragment evidence deviates from another identified scan of its precursor by more than `0.5 × √2`
    RMS log2, or has an empty-channel share above the identified P99. It is reported and enters
    `p_wrong`; it does not enter `quant_q`.

  The models are cross-fitted in three folds by precursor (the label-free folds): a candidate is
  priced by the models that no row of its precursor trained. The transfers are ranked by `p_identity`, the chance that the scan is
  not clean or the donor is wrong. `quant_q` is the running mean of 1 − `p_clean`, plus the share of wrong
  donors: each decoy donor at least as reliable counts as one, or the summed donor risk where that is larger. A WARN says when no
  decoy donor gave a candidate. Transfers of decoy donors are never reported. `quant_q` is an internal
  quant-quality q-value, not an identification FDR. Transfers at `quant_q <= --quant-transfer-fdr` (0.01) are `accepted`
  and enter the QPX feature view as `transfer_ms2` with their `p_wrong` and the purity for the
  donor's charge; the others stay in `tmt.parquet` with `accepted` false. With too few training rows
  (200) for the clean-scan or noise-floor model of any fold no transfer is accepted.
* **Columns** (`tmt.parquet` schema 1.5, appended after the other columns; `andes.tmt.mbr` in the
  metadata): `evidence_type` (`identified` or `transferred`) and, null for identified rows, `quant_q`,
  `accepted`, `p_wrong`, `noise_floor`, `p_identity`, `p_clean`, `transfer_angle`, `transfer_matched`,
  `transfer_explained`, `transfer_rt_z`, `transfer_ppm`, `donor_q`, `donor_runs`, `donor_run`,
  `donor_batch_cos`. A transferred row's `peptide`, `charge` and `proteins` are the donor's; `scannr`
  and `spec_id` are the acceptor scan's. The QPX feature parquet gets the `evidence_type`, `transfer_q`
  and `quant_q` columns of the label-free form for every row.
* **Measured (2026-11-04, human + yeast database with 1:1 peptide-shuffled entrapment, Percolator q ≤ 0.01), before
  decoy donors and the clean-scan model entered `quant_q`; the figures of the current model close the PXD014750 part.**
  PXD014750, six hrMS2 acquisitions (three TMT11 plexes, two injections each): 198,649 identified PSMs with
  reporters, 7,841 transfer candidates (+3.9 %), 3,636 at `quant_q` ≤ 0.01 (+1.8 %). Truth: human-only peptides flat,
  yeast-only peptides with the plex yeast profile when their identified PSMs in the other runs show it; wrong =
  RMS log2 deviation above 0.5 (an evaluation threshold). Wrong rate of the accepted transfers 2.79 % against 2.84 %
  for identified PSMs at matched species and signal (excess −0.05 points, 95 % CI −0.56 to +0.51, n = 3,267); all candidates
  3.90 % against 3.50 % (+0.40, −0.04 to +0.89). Entrapment share of the candidates 1.7 %, of the accepted ones 1.6 %;
  times 1 + targets/entrapment ≈ 2, about 3.4 % and 3.2 % of the donor identities are wrong.
  Measured again on the six TMT11 hrMS2 runs of PXD014750 with two shuffled databases, at `quant_q` ≤ 0.01: 4,567 and 4,961
  transfers with 1.12 % wrong donor identities before the decoy donors, 3,085 and 3,535 with 0.47 % and 0.41 % with them.
  The clean-scan model was measured on the same runs with the kit's impurity sheet, against the version with decoy
  donors only: 574 and 343 transfers at `quant_q` ≤ 0.01 instead of 1,606 and 2,897. The accepted yeast transfers keep
  0.85 (95 % CI 0.75 to 0.95) and 0.80 (0.73 to 0.90) of the ratio of the same peptide identified in other runs, instead
  of 0.57 and 0.62; the wrong rate is +0.15 (−0.53 to +1.01) and +0.17 (−0.73 to +1.26) points above that of matched
  identified PSMs, and 0.7 % and 1.2 % of the donor identities are wrong (0.1 % and 1.2 % before).
  PXD046211 CBIO680 + CBIO681 (8 single-cell runs, 10 empty channels and a carrier in CBIO680): 2,864 candidates, 34 at
  `quant_q` ≤ 0.01. The share of transfers above the identified empty-channel P99 is 2.3 % for all candidates (1.0 % for
  identified rows) and 0 of 33 at `quant_q` ≤ 0.01; the direction of the THP1/U937 ratio of marker precursors is
  wrong for 15.8 % of the candidates against 11.5 % for identified rows at matched batch and signal (+4.4 points,
  +2.1 to +6.5): in low-input runs the learned risk accepts almost nothing and does not separate the remaining
  weak scans, so single-cell transfers should not be used without the downstream check. Cost on PXD014750 (16 threads, six runs; same node type): without the flag 2,926 CPU s, 7:14 wall, 14.5 GB peak memory;
with `--mbr` 2,935 CPU s, 7:27 wall, 14.5 GB (an earlier build of the same code measured 3,329 CPU s, 9:15; the transfer step
takes 6-11 s and the written per-run tables the rest); on a slower node main without the flag took 6,868 CPU s, 14:26,
so cost comparisons need one node type. Outputs without the flag are byte-identical to main (PXD014750 `--tmt`
run, 14 files; `--lfq --mbr` on two runs, 26 files).
* **Limits.** One acquisition design per truth; a scan counts as clean when it matches the library spectrum as identified
  scans do, so interference that identified scans also carry is not seen, and accepted transfers still keep less than the
  full ratio; the noise floor prices noise relative to identified scans, not an absolute error; transfers inherit donor identification errors (`quant_q` counts them from the
  decoy donors, so the count is coarse when few transfers are accepted); positional isomers with different site forms are separate keys.

### Relation to other quantifiers

* IonQuant (FragPipe) estimates **match-between-runs** error using multiple
  scores and a semiparametric mixture model. Its shifted decoy search starts at
  +11 × 1.0005 Th and tries smaller shifts when no peak can be traced. Andes `--mbr` uses its
  own estimator (above): a classifier over template-fit features with mass-shift and RT-shift
  decoys.
* Sage uses aligned RT grids, a normalized spectral-angle score, and +11.06 Th /
  shifted-RT decoys. Its hybrid score inspired the powers above; Andes uses cosine, a run-wide
  height scale and independent within-run extraction, so the scores and thresholds are not
  interchangeable. Sage applies its envelope threshold during peak selection, before
  estimating precursor q-values.
* OpenMS FeatureFinderIdentification combines extraction with chromatographic
  coelution/shape and mass-error scores, and supports elution-model fitting. Those checks are
  useful next steps for Andes; matching integrated isotope areas alone does not establish
  coelution.

### Labelled pairs (`--label`)

SILAC and reductive dimethyl samples are mixed before the LC-MS run, so each peptide appears as
one MS1 feature per channel at a fixed mass shift, and the quantity is the ratio of the channels.
andes measures every channel of a peptide in one fit and reports the channels and their
log-ratios to the reference channel; protein-level summaries are left to quantms / MSstats.

* **Search.** The labels are variable mods, but a candidate peptide must carry one channel's label
  on every labelable site (all-light or all-heavy; a K-heavy, R-light peptide is not a real
  species), in the in-memory and the out-of-core search alike. A labelable site taken by another
  variable mod (a protein N-terminal acetyl in place of the N-terminal dimethyl) constrains
  nothing. Labels are counted apart from the other variable mods: `--max-mods` bounds the
  others, and a separate allowance (missed cleavages + 1 for residues the enzyme cleaves after,
  8 for any other labelled residue, + 1 for the N-terminus) bounds the labels. A variable mod
  with a label's name on a residue the label does not take (`Dimethyl (R)` with `dimethyl2`) is
  an ordinary variable mod.
* **Label groups.** A PSM's group is its peptidoform without the channel labels, at its charge; its
  channel is the one its labels name (the unlabelled channel of SILAC for a peptide without
  labels). Every channel's m/z follows from the sequence: the number of labelled sites of each kind
  times the channel's label mass, so a K-less arginine peptide is never given a lysine shift.
* **Channel patterns.** A channel's isotope pattern is the natural envelope of the atoms its labels
  do not fix (the peptide's, plus the atoms a chemical label adds, minus the label's 13C, 15N and
  2H), not an averagine of the labelled mass: a Lys8 peptide's envelope is narrower than its light
  form's. Incomplete enrichment adds lower isotopologues (each label atom light with probability
  1 − p, the molecule one isotope down): with two Lys4 at p = 0.96 the M−1 peak is about 0.3 of
  the monoisotope, with three Dimethyl4 sites at p = 0.99 about 0.12. The reported quantity is the
  whole pattern, so ratios are molar ratios.
* **Joint fit.** Every isotope trace of every channel (M−1 to M+3, merged when two read the same
  centroid) is modelled as a background plus each channel's part of the trace times one Gaussian
  elution profile: one apex and width shared by the channels, one amplitude per channel, solved
  exactly under non-negativity. A trace that two channels share is explained by both: the light
  M+4 lies about 9 ppm below a Lys4 or Dimethyl4 channel's monoisotope, and is part of the model,
  never an interferer. The apex is searched over the scans near the prior and refined between
  scans; the noise of a trace is taken away from the expected peak, and the amplitudes are fitted
  over the peak's neighbourhood (apex prior ± 3 s + 3 w). A trace whose residual at the optimum is
  more than three times its noise (an isotope another species interferes with) has its weight
  divided by its excess and the amplitudes are refitted (twice), so they rest on the traces that
  follow the model. Per channel: amplitude and
  standard error, the likelihood ratio it adds, the cosine of its own isotope heights to its
  pattern, the coherence of its monoisotopic trace with the profile, and the residual at its M−1
  after its own lower isotopologues (above 0.3 of the monoisotope: another envelope one isotope
  lower).
* **Run scales.** The elution width is learned per run (and FAIMS voltage) from up to 500 of its
  identified groups (chosen by a hash of their key, so that one group more or fewer changes one fit),
  with the width free: the trimmed mean of the fitted log widths, iterated on a coarse width grid and
  then refined on one of 5 % steps. With deuterium labels, each channel's RT offset from
  the reference is the median, over groups whose channels are all strong fitted one at a time, of
  their apex differences (deuterated dimethyl elutes a second or more early).
* **Match between channels.** A channel the run did not identify is measured at its exact m/z, the
  identified channels anchoring the profile. Its decoys are the same fit, at the group's fitted
  apex and width, with the channel moved by four non-label mass shifts (nominal ±7…23 Da in the peptide mass-defect band, none within three
  tolerances of any isotope of any channel; each decoy weighs 1/k for a channel with k admissible
  shifts); target/decoy competition of `√(2·LLR) · cosine ·
  coherence · exp(−½ (Δppm / σ)²) · exp(−½ (Δt / σ_t)²)`, within each run, gives `channel_q_value`. `Δppm` is the
  channel's monoisotopic mass error against the group's identified channels', `σ` √2 times the run's
  robust spread of identified-channel mass errors: in dense MS1 about 1 % of positions at a
  non-label shift hold another peptide's co-eluting envelope, anywhere in the tolerance window,
  while a real channel sits at its identified channel's mass error (on PXD003327 this factor takes
  the 99th percentile decoy score from 75 to 2 and the matched channels from 0 to 1,073 at q 0.01).
  `Δt` is the channel's elution centroid (its monoisotope and M+1, the other channels' parts
  removed) against the shared apex, `σ_t` √2 times the run's spread of identified-channel offsets:
  a real channel elutes with its partners, another species' envelope at a random offset, which
  separates them where mass accuracy cannot (TOF). An unidentified channel and its decoys are read at
  one elution profile, the apex and width fitted from the group's identified channels alone (the
  unidentified channels held at 0), so none of them can move it. The identified channels are read at
  that profile too: in the free joint fit, a strong species at the position of the unidentified
  channel pulls the apex away from them, and a ratio would divide quantities of two widths. A
  group with every channel identified takes the free joint fit. A decoy fit free to search its own apex moves the group's
  profile onto a strong species near its mass and scores like a perfect channel, which a weak real
  channel cannot match (PXD022659 10/90: no channel matched between channels); decoys pinned to the
  group's free joint fit are not enough either, because that fit can itself be pulled onto a species
  at the unidentified channel's own mass, which its decoys cannot follow (below, *Null channels*). A channel is `match_channel` at
  `--quant-channel-fdr` (0.05 when neither it nor `--quant-fdr` is given) with an envelope cosine of at least 0.7, no strong residual M−1, and, when weaker
  than a fifth of the identified channel, a coherence of at least 0.5 (OpenMS's co-elution check
  for weak re-quantified channels); `below_detection` without signal; `not_quantifiable` when
  another identified peptide of the run sits on it or it fails a check. An identified channel whose
  own pattern fails the cosine or M−1 check is `not_quantifiable` too (its PSM stays).
* **Match between runs** (`--mbr`, two or more runs). The runs are aligned jointly (§10 *Match
  between runs*) on the fitted apexes of their identified groups. A group missing from a run is
  fitted there at its predicted apex with the alignment's uncertainty, against four whole-group
  decoys moved by the same rule (eight per transfer: a run has fewer transfers than channels);
  target/decoy competition of the group score (its strongest channel's score, its mass-accuracy
  factor against the receiving run's calibration, and `exp(−½ rt_z²)`, since the alignment's
  uncertainty is calibrated and a decoy hit sits anywhere in the search window) over every run gives
  `transfer_q_value`, and transfers at `--quant-transfer-fdr` (0.05 when neither it nor `--quant-fdr` is given) are reported, each channel `transfer`,
  `below_detection` or `not_quantifiable`. Transfers never enter the alignment.
  *Identity decoys* count the transfers of false donor identifications, which the mass-shifted
  decoys cannot see (a false donor's "peptide" may still find a real peak): the decoy PSMs at the
  targets' cut form decoy groups, measured in their runs like targets, added to the alignment after
  it is fitted (they move no run map) and transferred like targets. The share of accepted
  identity-decoy transfers among the accepted target transfers estimates the false-donor share of
  the targets (one identity decoy per false target entry, by target/decoy symmetry), and is added
  to every transfer q-value before the `--quant-transfer-fdr` cut.
* **Arginine-to-proline conversion** (`--label-arg-pro`). Cells convert part of the heavy arginine
  to heavy proline, so a proline-containing peptide's heavy signal splits into the expected
  channel and a form one heavy proline heavier. With the flag, that form (one converted proline)
  is fitted as a satellite of each arginine-labelled channel, with the channel's pattern and
  elution, and added back to it. With no conversion in the data the fitted share is a few tenths
  of a percent (the non-negative fit absorbs noise), so the flag is off by default.
* **Normalisation.** `log2_ratio_normalized` removes, per run and channel, the median log-ratio of
  the groups identified in both the channel and the reference (at least 10): the mixing error of the
  run. Matched channels and transfers never enter it.

* **Protein ratios.** `<stem>.label_proteins.tsv` holds MaxQuant-style protein ratios per run and
  channel: the median of the peptide ratios (each the median of the peptide's evidence ratios over
  charges), from 2 peptides up, raw and normalised. quantms / MSstats remain the place for
  experimental designs, fractions and statistics.

**Real data** (release build, 4 threads, native rescoring with the built-in rescorer it ran before 2026-11-16, defaults unless stated; every run with the code of 2026-11-13, decoys of match between channels pinned to the group's joint fit, before they were read at the identified channels' profile (*Null channels* below), except the PXD003327 comparison with MaxQuant, run with that of 2026-11-11).
OpenMS is FeatureFinderMultiplex (pyOpenMS 3.6, the multiplet detection of MS1LabeledWorkflow)
with the same labels and missed cleavages, its multiplets matched to andes's groups by light-channel
m/z (10 ppm; 20 ppm on TOF), charge and apex (±30 s). MaxQuant is 2.0.3.0 from Bioconda under Mono, with the
same labels, Trypsin/P, 2 missed cleavages and its default tolerances (20 ppm first search, 4.5 ppm
main search after recalibration), reading mzXML converted with
`docs/benchmarks/label/mzml_to_mzxml.py`: its mzML reader keeps only DIA-style MS2 windows and drops
every DDA MS/MS spectrum, and the vendor files of these runs are not public (details in that
folder's README). Its ratios are the evidence `Ratio M/L` / `Ratio H/L`, non-normalised.

*PXD022659* (E. coli SILAC `[][Lys8]` at known light:heavy mixtures, TripleTOF 6600 DDA, 20 ppm
MS1 tolerance; runs `Ecoli_LH_1_1_66_DDA1` and `Ecoli_LH_1_10_66_DDA1` with `--mbr`; 3 min in all,
10 s for `--label`). Expected log2 H/L 0 and 3.32:

| run | values | n | median log2 H/L | IQR | median abs. error |
|---|---|---|---|---|---|
| 1:1 | andes, all channel ratios | 1,391 | −0.14 | 0.71 | 0.32 |
| 1:1 | OpenMS, all complete multiplets | 1,087 | −0.03 | 0.49 | 0.24 |
| 1:1 | same 546 peptides: andes / OpenMS | 546 | −0.04 / −0.07 | 0.49 / 0.41 | 0.24 / 0.21 |
| 1:10 | andes, all channel ratios | 761 | 2.70 | 1.01 | 0.68 |
| 1:10 | OpenMS, all complete multiplets | 458 | 2.43 | 1.08 | 0.91 |
| 1:10 | same 176 peptides: andes / OpenMS | 176 | 2.70 / 2.59 | 0.68 / 0.77 | 0.66 / 0.73 |

Both tools compress the 1:10 ratio (as SILAC on this instrument does); andes less, at a lower
error, and on the 1:1 run OpenMS's peak-pair ratios are slightly tighter. In the 1:1 run, the
channels andes matches between channels at q ≤ 0.01 have median −0.10 and IQR 0.66 against −0.10
and 0.63 for groups whose two channels are both identified; between 0.01 and 0.02, −0.22 and 0.80;
between 0.02 and 0.05, −0.35 and 1.05; between 0.05 and 0.1, −0.36 and 1.93 (all 547 matched at the
default 0.05: −0.16 and 0.78). In the 1:10 run the 309 matched channels have median 2.74 and IQR
0.92 against 2.75 and 0.89 for identified pairs. Before the decoys were pinned to the group's
profile, and with the width estimate of the time, these runs matched no channel. With `--mbr`,
1,380 of 4,070 transfers are accepted at `--quant-transfer-fdr 0.05` (7 of 55 identity decoys,
false-donor rate 0.005 added).

MaxQuant 2.0.3 gives no usable comparison on these runs. Fed centroided MS1, it computes NaN
masses and crashes in feature detection. With MS1 rewritten as synthetic profile peaks, it finishes.
At its Orbitrap tolerances it finds 3,791 MS1 isotope clusters and identifies 1,377 of 44,296 MS/MS.
At 20 ppm for centroid matching, isotopes and the main search (the TOF MS1 error measured by andes
here has SD 7.5 ppm) it finds 33,323 clusters, but 77 % of MS/MS still get no precursor charge.
That run took 44 min 52 s. It identifies 2,073 MS/MS (andes: 26,126 PSMs at 1 % FDR) and reports
55 H/L ratios (medians −0.38 and 0.84 for the 1:1 and 1:10 runs). With its Sciex Q-TOF defaults
(isotope tolerance in Da, intensity thresholds), it crashes in MS/MS preparation for the main search
(`PeakListLayerData.GetIsotopeCluster`). MaxQuant is meant to read these runs from the Sciex `.wiff`
files, which are not public. MaxQuant is compared instead on the Orbitrap runs of the same dataset.

*PXD022659, HeLa ratio mixtures* (Q Exactive HF, DDA, `[][Lys8,Arg10]`; Thermo `.raw` from
PanoramaPublic `RawFiles/raw`, converted to mzML with ThermoRawFileParser for andes and OpenMS, read
directly by MaxQuant). One replicate each of heavy/light 70/30, 50/50 and 10/90 (`B_0-7ug_DDA_061`,
`C_0-5ug_DDA_060`, `E_0-1ug_DDA_055`): expected log2 H/L +1.22, 0 and −3.17. andes searched the
three runs together with `--mbr` against the reviewed human proteome (8 min 20 s, 4 threads, 82 s
of it for `--label`): 158,423 PSMs (70 % of 224,889 MS/MS), 37,868 sequences, 3,651 protein groups at
1 % FDR. MaxQuant
2.0.3 (same database, Trypsin/P, 2 missed cleavages, its defaults; 5 h 22 min, sharing the 4 cores
with OpenMS for part of it) identified 86,924 MS/MS, 21,492 sequences, 2,470 protein groups.
OpenMS is FeatureFinderMultiplex alone (51 to 66 min per run), and MS1LabeledWorkflow given andes's
identifications (`andes_to_idxml.py`, then PeptideIndexer against a target-decoy database;
`-match_between_runs true`): the 3.6.0 release (12 min for the three runs), which only quantifies
detected multiplets, and the development version (commit `fbb25191d7`, 2026-11-11; 3 min 50 s), whose
targeted quantification, re-quantification and channel joining, on by default, also quantify
identified peptides the multiplet detection misses. One value per (sequence, charge) on every side;
the median absolute error is against the design:

| run | tool | peptides | median | IQR | median abs. error |
|---|---|---|---|---|---|
| 70/30 | andes | 20,370 | 1.20 | 0.41 | 0.208 |
| 70/30 | MaxQuant | 9,725 | 1.06 | 0.29 | 0.185 |
| 70/30 | MS1LabeledWorkflow 3.6.0 | 5,292 | 1.13 | 0.33 | 0.160 |
| 70/30 | FeatureFinderMultiplex | 8,964 | 1.11 | 0.36 | 0.182 |
| 70/30 | MS1LabeledWorkflow dev | 14,538 | 1.03 | 0.39 | 0.226 |
| 50/50 | andes | 22,238 | −0.12 | 0.35 | 0.208 |
| 50/50 | MaxQuant | 11,201 | −0.18 | 0.23 | 0.201 |
| 50/50 | MS1LabeledWorkflow 3.6.0 | 6,085 | −0.15 | 0.23 | 0.175 |
| 50/50 | FeatureFinderMultiplex | 10,297 | −0.15 | 0.25 | 0.183 |
| 50/50 | MS1LabeledWorkflow dev | 15,565 | −0.14 | 0.28 | 0.183 |
| 10/90 | andes | 7,104 | −3.43 | 0.42 | 0.323 |
| 10/90 | MaxQuant | 3,892 | −3.38 | 0.35 | 0.276 |
| 10/90 | MS1LabeledWorkflow 3.6.0 | 2,532 | −3.41 | 0.51 | 0.368 |
| 10/90 | FeatureFinderMultiplex | 4,281 | −3.30 | 1.19 | 0.431 |
| 10/90 | MS1LabeledWorkflow dev | 7,697 | −3.08 | 0.78 | 0.360 |

On the peptides both quantify (median abs. error, andes against the other):

| run | MaxQuant | MS1LabeledWorkflow 3.6.0 | MS1LabeledWorkflow dev | FeatureFinderMultiplex |
|---|---|---|---|---|
| 70/30 | 8,528: 0.154 / 0.178 | 4,908: 0.134 / 0.156 | 12,333: 0.165 / 0.215 | 6,084: 0.135 / 0.156 |
| 50/50 | 9,925: 0.162 / 0.198 | 5,661: 0.146 / 0.173 | 13,453: 0.170 / 0.178 | 7,125: 0.146 / 0.172 |
| 10/90 | 2,858: 0.300 / 0.267 | 2,070: 0.344 / 0.347 | 4,904: 0.307 / 0.301 | 2,513: 0.342 / 0.355 |

andes quantifies about twice as many peptides as MaxQuant and three to four times as many as
MS1LabeledWorkflow 3.6.0; at 70/30 and 50/50 it also quantifies more than the development
MS1LabeledWorkflow, and at 10/90 about as many (7,104 against 7,697) at half its spread (IQR 0.42
against 0.78). On shared peptides andes is the most accurate at 70/30 and 50/50 and ties the
development MS1LabeledWorkflow at 10/90 (0.307 against 0.301); MaxQuant is closer to the nominal
10/90 there, and its spread is the lowest, or tied for lowest, in every run. The nominal 10/90 is
not the ratio the samples realised: the ratios of andes, MaxQuant and the development
MS1LabeledWorkflow all grow more extreme with intensity (10/90, peptides all three quantify, binned
by intensity: from about −3.3 to −3.6), so a tool that compresses weak channels toward 1:1 sits nearer
−3.17 without measuring better; on those peptides the three medians are −3.48, −3.42 and −3.42.
The additional ratios andes reports (channels matched between channels and transferred between
runs) are wider than those it shares with the other tools.

Before the decoys of match between channels were measured at the group's fitted profile, andes
matched no channel of the 10/90 run (its weak heavy channels lost to decoy fits that had moved onto
strong co-eluting species) and quantified 4,191 peptides there; the learned elution width of the
70/30 run also flipped between 3.6 and 4.2 s with the sample of fits, and with it the light channels
matched there between 4,862 and 698. With both fixed, the runs' widths are 3.8 to 3.9 s and the
channels matched between channels in the three runs 9,275 (light) and 7,646 (heavy), from 2,718 and
3,561.

*Null channels.* The false matches of match between channels are measured with a channel the sample
does not hold, every one of whose matches is false, competing in the same per-run q-values.

- **Absent label channel:** `B_0-7ug_DDA_061` (a Lys8/Arg10 duplex) searched with `silac3` adds a
  Lys4/Arg6 channel (real label chemistry). Scaling its matches by the candidates estimates the false
  share among the real channel's matches (an upper bound, assuming the absent channel's candidates
  behave like the real channels' nulls).
- **Unlabelled sample:** a ProteoBench QE run (`LFQ_Orbitrap_DDA_Condition_A_Sample_Alpha_01`, no
  label at all) searched with `silac2` and `silac3`: every heavy match is false.

| | decoys pinned to the group's joint fit | read at the identified channels' profile |
|---|---|---|
| absent Lys4/Arg6: candidates passing q ≤ 0.05 (of 39,252) | 755 | 140 |
| absent Lys4/Arg6: `match_channel` (real Lys8/Arg10 matches) | 207 (995) | 39 (710) |
| estimated false share among the real matches | 6.5 % | 1.7 % |
| unlabelled `silac2`: heavy candidates passing q ≤ 0.05 (of 68,302) | 531 | 0 |
| unlabelled `silac3`: absent candidates passing q ≤ 0.05 (of 138,075) | 568 | 0 |
| unlabelled: false `match_channel` (`silac2` / `silac3`) | 118 / 131 | 0 / 0 |

On the PXD022659 HeLa runs (`--rescore --label silac2 --mbr` with native rescoring and the built-in rescorer of before 2026-11-16, reviewed human proteome), reading
at the identified channels' profile keeps about 94 % of the matched channels, with the same or lower
error: in 10/90 the matched heavy channels go from 2,818 (median absolute error 0.298, 2.7 %
gross) to 2,664 (0.276, 1.1 % gross); pairs with both channels identified are unchanged.

*PXD003327* (E. coli triple SILAC `[][Lys4,Arg6][Lys8,Arg10]`, Orbitrap, run `Chris_Ecoli_1-2-4`;
20.7 s in all, 1.0 s for `--label`, 946 groups; 279 / 544 / 346 channels matched between
channels). In this file lysine and arginine peptides carry opposite designs (K: M/L and H/L near
+1 and +2, R near −1 and −2), which the groups with both channels identified show too, so the
classes are read separately; on 608 groups matched to OpenMS multiplets:

| ratio | class | andes n, median, IQR | OpenMS n, median, IQR | median abs. difference |
|---|---|---|---|---|
| M/L | K | 119, 0.77, 0.21 | 143, 0.66, 0.23 | 0.151 |
| M/L | R | 395, −0.95, 0.25 | 365, −0.91, 0.27 | 0.106 |
| H/L | K | 124, 1.89, 0.21 | 128, 1.85, 0.15 | 0.102 |
| H/L | R | 330, −1.79, 0.26 | 202, −1.70, 0.24 | 0.105 |

andes's medians are nearer the nominal ±1 / ±2 in every cell and it quantifies more
groups (arginine H/L 330 against 202); OpenMS's spread is lower in two of the four cells. OpenMS
took 2 min 8 s for the multiplet detection of this run (andes 1.0 s, its identifications from the
same search).

Against MaxQuant 2.0.3 (code of 2026-11-11; same file, profile MS1 and MS2 centroided by OpenMS PeakPickerHiRes, given to
both tools; andes then identifies 1,303 PSMs, 735 sequences, 189 protein groups at 1 % FDR, MaxQuant
925 MS/MS, 540 sequences, 173 protein groups), matched on (sequence, charge), one value per
peptide (the median over its evidences):

| ratio | class | MaxQuant n, median, IQR | andes n, median, IQR | same peptides: MaxQuant / andes median, IQR | median abs. difference |
|---|---|---|---|---|---|
| M/L | K | 146, 0.65, 0.19 | 198, 0.75, 0.29 | 108: 0.64 / 0.74, 0.17 / 0.20 | 0.129 |
| M/L | R | 229, −0.96, 0.12 | 390, −0.96, 0.26 | 208: −0.96 / −0.94, 0.12 / 0.14 | 0.071 |
| H/L | K | 146, 1.82, 0.18 | 216, 1.92, 0.46 | 110: 1.81 / 1.90, 0.17 / 0.20 | 0.099 |
| H/L | R | 229, −1.78, 0.19 | 317, −1.80, 0.27 | 190: −1.79 / −1.77, 0.18 / 0.21 | 0.086 |

On the same peptides the two agree to about 0.1 log2 and MaxQuant's spread is lower, by 0.02 to
0.03; andes quantifies 35 to 70 % more peptides, the extra ones with a wider spread. For lysine peptides andes's medians sit about 0.1 nearer the nominal +1 / +2.
MaxQuant took 30 min 46 s on 4 threads (andes 22 s for search and quantification).

*PXD000714* (yeast mitochondria, dimethyl triplex, fraction `20120524_Renvoise_Triplex_rep1F3`,
converted from mzXML, against the reviewed yeast proteome; 24 s in all, 3.9 s for `--label`):
4,357 PSMs, 2,607 groups, deuterium offsets learned at −0.65 s (Dimethyl4) and −0.99 s
(Dimethyl8), 964 / 856 / 613 channels matched between channels. The ratios are biological (no
known answer); against OpenMS on 1,708 matched groups the median per-peptide difference is 0.09
(lysine) and 0.06 (arginine) for M/L and 0.12 and 0.06 for H/L, andes quantifying 1,367 H/L ratios
where OpenMS has 1,024.

What made match between channels and runs work on real data, in this order: the mass-accuracy
factor (dense Orbitrap MS1, about 1,850 centroids per scan: 0 → 1,073 channels at q 0.01 on
PXD003327); per-run competition (a 1:10 run's weak channels no longer drag a 1:1 run down); the
co-elution factor (TOF data, whose mass accuracy separates little); robust reweighting of
interfered traces (PXD022659 TripleTOF: matched channels 154 → 616, transfers 275 → 681); and
decoys measured at the group's fitted profile (PXD022659 HeLa 10/90: 0 → 2,985 matched channels).

On the synthetic fixtures (`scripts/make_quant_fixtures.py --silac` / `--dimethyl`), the median
error of the log-ratios is below 0.002 for identified, matched and transferred channels of a
SILAC duplex, and below 0.001 for a dimethyl triplex whose deuterated channels elute 1.5 s and
3 s early and carry 99 % 2H (the learned offsets are −1.50 s and −3.00 s); the outliers are
peptides another species interferes with.

The design follows the pitfalls OpenMS met with MS1LabeledWorkflow / FeatureFinderMultiplex
(2026): identifications mapped by the labelled peptidoform's theoretical m/z rather than the
precursor's; channel m/z values from the sequence; the multiplet's own isotopes modelled, not
taken for interference; the lower isotopologues of 2H labels expected at M−1, with the enrichment
per label family; no hard rank-correlation cutoffs; one profile for all channels instead of
channels quantified over different spectra; re-measured and transferred values kept out of the
alignment and the normalisation; and absent and not-quantifiable channels told apart.

### Limits in this release

`--label` needs mzML or Thermo `.raw` with MS1 scans; arginine-to-proline conversion is
fitted only with `--label-arg-pro` (one converted proline per peptide).

`--lfq` and `--tmt-level 3` need mzML or Thermo `.raw` (MS1 / MS3 scans; MGF carries MS2 only
and Bruker `.d` MS1 frames are not read yet) and cannot be combined with `--chimeric`;
`--tmt <plex>` at MS2 works with every input and with `--chimeric`, without precursor purity
under `--chimeric=precursor`. Purity is unavailable without MS1 scans or isolation
offsets. Neither module runs in `--glyco` mode.

---

## 11. Fixed constants

Values in the code that change results and that no flag or learned quantity sets. Each table
row gives the value, where it is defined (a file under `crates/`;
a default of a flag points to `cli/options.rs`, where the flag in the override column
finds it), what it controls, whether a flag overrides it, and the recorded basis. "Learned"
means the value is replaced by one estimated from the run or the library when enough data exist, and
the constant is then the fallback or a bound. "No recorded evidence" means neither a code comment nor
the research notes record why the value was chosen. Plumbing (buffer and batch sizes, thread
counts, cache limits, file magic numbers, schema versions) is left out unless it changes results.
Physical constants (atomic and residue masses, isotope abundances, the 13C step 1.003355 Da,
glycan monosaccharide masses) are not listed; they are reference data.

Flags with a default are in [§1](#1-cli-reference); the defaults that affect results are repeated
here only where the value is a fixed choice rather than a documented option.

### Search

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| Missed cleavages | 2 | `andes/src/bin/andes/cli/options.rs` | peptides digested per protein | `--max-missed-cleavages` | 2 vs 1 missed cleavages: identifications within noise, search CPU +8-14% (internal benchmark) |
| Peptide length | 6 to 50 | `andes/src/bin/andes/cli/options.rs` | candidate peptides | `--min-length`, `--max-length` | Max 50 follows the MSFragger and Comet defaults; 40 dropped long tryptic peptides (flag comment). Min 6: no recorded evidence |
| Variable mods per peptide | 3 | `andes/src/bin/andes/cli/options.rs` | combinatorial candidates | `--max-mods` | No recorded evidence |
| Precursor charge range | 2..5 | `andes/src/bin/andes/cli/options.rs` | charges tried when the spectrum has none | `--charge` | No recorded evidence |
| Isotope-error range | -1..2 | `search/src/params.rs` | precursor isotope offsets tried | `--isotope-error` | Inherited from the Java engine default (`-ti -1,2`); glyco narrows it to a window learned from MS1 |
| PSMs kept per spectrum | 2 with high-resolution MS2; 10 with low-resolution MS2, `--dia`, `--chimeric`, `--strategy open` and a chemistry stage | `andes/src/bin/andes/search/resolve.rs` | rows per spectrum in the PIN | `--top-n` | Entrapment (peptide-level shuffle), native rescoring, three seeds, 10 vs 2 kept: high-resolution HCD (20 Orbitrap runs; TMTpro proteome and phospho fractions) and timsTOF DDA-PASEF PSMs at 1% FDR +0.7 to -1.2%, protein groups +0.2 to -0.4%, entrapment FDP not higher, search CPU -4 to -31%; ion-trap CID PSMs -1.4 to -4.1%. Accepted PSMs from rank 3 or lower at 10 kept: HCD 0.2-1.2%, timsTOF 1.9%, ion-trap CID 2.4-6.3% |
| Minimum peaks | 10 | `andes/src/bin/andes/cli/options.rs` | spectra skipped | `--min-peaks` | Inherited default |
| Precursor tolerance | 20 ppm | `andes/src/bin/andes/cli/options.rs` | candidate window | `--precursor-tol`, `--precursor-cal` | No recorded evidence for 20 |
| Precursor calibration | off | `andes/src/bin/andes/cli/options.rs` | ppm shift pre-pass | `--precursor-cal` | Pre-pass cost 9-17% of the run on the benchmark sets (see [§1](#calibration-and-runtime)) |
| Pre-pass sample and floors | stride 10, at most 500 spectra, 10,000 spectrum keys, 150 confident PSMs, residual cap 200 | `search/src/precursor/calibration.rs` | when the pre-pass runs and how many residuals feed the median | no | 150 chosen so ion-trap sets (about 193 confident PSMs in the sample) still calibrate (code comment); the others: no recorded evidence |
| Tightened precursor window | floor 2 ppm, margin 0.5 ppm, 3 sigma, MAD scale 1.4826 | `search/src/precursor/calibration.rs` | post-calibration tolerance | no | No recorded evidence (1.4826 is the Gaussian MAD factor) |
| Calibration q cutoff | 0.01 | `search/src/precursor/prepass.rs` | PSMs trusted for the precursor residual | no | Standard 1% target-decoy cutoff |
| Residual rejection | 50 ppm | `search/src/precursor/prepass.rs` | residuals dropped as isotope contamination | no | No recorded evidence |
| Fragment-index candidates | top 100 by votes, at least 3 matched b/y | `search/src/params.rs` | peptidoforms scored per spectrum | `--fragment-index` (advanced) only chooses the mode | 50-1000 within seed noise on phospho (code comment); +22.2% PSMs over window enumeration on Astral at 1.00% entrapment-estimated FDP ([§1](#calibration-and-runtime)) |
| Low-res voting peaks | 150 most intense | `search/src/params.rs` | peaks that vote at a low-resolution fragment tolerance | no | TMT low-res: all peaks 4,368 PSMs at 1%; 50/100/150 peaks 12,285/12,276/12,347 (code comment) |
| Fragment-index chunk width | starts at 150 Da; a chunk whose index does not fit the memory budget is cut by spectrum count into as many pieces as its projected size needs (each sized to 0.8 of the budget), every piece at least 10 Da wide; a piece that still does not fit is cut again | `search/src/fragments/index.rs` (`INDEX_SLICE_MAX_DA`, `INDEX_SLICE_MIN_DA`, `INDEX_FIT_FACTOR`) | precursor-mass span of one fragment-index chunk of a search | no | PIN byte-identical at 10, 20, 80 and 150 Da on a label-free Q Exactive run; at 5 Da 51,143 of 317,901 rows differ |
| Index slice width (library) | 80 Da | `search/src/engine/slices.rs` (`INDEX_SLICE_DA`) | precursor-mass span of one slice of the library entry point `match_spectra`; the `andes` searches use the chunk width above | no | Changes which candidates share a vote table; no recorded evidence beyond the pinned value |
| Strong-score retention | 25 | `search/src/params.rs` | candidates the strong re-rank can promote (strong mode only) | no | Code comment: larger pool recovers top-1 flips; no recorded measurement |
| Tailor calibration | 100 candidates minimum, quantile 0.01 | `search/src/psm.rs` | score calibration per spectrum | no | Quantile follows Yang et al.; minimum: no recorded evidence |
| Fragment-error measurement | 50 ppm window, 7 ions per PSM, 100 PSMs, q 0.01, 3,000 spectra | `search/src/fragments/error.rs` | the run's measured fragment error spread | no | Window wider than any supported analyzer (code comment); others: no recorded evidence |
| Isotope-mimic tolerance | 0.05 Da | `search/src/mimics.rs` | which mass deltas can be a wrong-isotope pick | no | No recorded evidence |
| Decoy settings | prefix `XXX_` (`XXX` in the library), strategy shuffle, seed 42, 20 redraws per segment, 20 rounds of peptide-level redraws and 120 redraws, then a residue change, to settle a fully specific peptide | `andes/src/bin/andes/cli/options.rs`, `search/src/decoy.rs` | decoy database | `--decoy-prefix`, `--decoy-strategy`, `--decoy-seed` (internal); redraws fixed | Seed fixed for reproducibility; redraw count: no recorded evidence |
| Entrapment prefix | `ENT_` | `search/src/chemistry.rs` | which proteins count as entrapment | no | Naming convention |
| Refine mods per peptide | 5 | `search/src/chemistry.rs` | combinatorial ceiling of the second pass | the refine tier's `max_mods` is clamped to it | Memory guard (code comment) |
| Refine selection FDR | `--psm-fdr` (0.01) | `andes/src/bin/andes/cli/options.rs` | PSMs that anchor the second pass | `--psm-fdr` | Standard 1% |
| Chimeric cascade | 4 co-isolated peptides, envelope KL at most 0.3 | `andes/src/bin/andes/cli/options.rs` | secondary peptides searched per scan | `--chimeric-max-coisolated`, `--chimeric-max-kl` (advanced) | 4 is the measured Astral optimum, +1.4% PSMs over 2 at flat FDP; 0.3: no recorded evidence |
| Co-isolation isotope walk | 3 steps | `search/src/engine/coisolation.rs` | steps below an accepted peak when finding the monoisotope | no | No recorded evidence |
| Mod mass match | 0.005 Da (isomer class and annotated sites), 1e-4 Da (mod delta) | `model/src/isomers.rs`, `model/src/protein.rs`, `model/src/peptide.rs` | when two modification masses are the same | no | Keeps phospho (79.9663) and sulfo (79.9568) apart (code comment) |
| Implausible residue mass | 5000 Da | `model/src/amino_acid/set.rs` | residues rejected as unusable | no | Sanity bound |

### Scoring

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| GBDT trees | 100 | `andes/src/bin/andes/cli/options.rs` | trees evaluated per ensemble | `--gbdt-max-trees` | 33-41% faster, identification-neutral: Astral 300 trees 38,437 PSMs vs 100 trees 38,444 (flag comment) |
| Isobaric peak filter | 100 Da window, 20 peaks | `andes/src/bin/andes/search/resolve/scorer.rs` (resolution), `--peak-filter` text in [§1](#scoring) | spectra filtered for TMT/iTRAQ data | `--peak-filter` | No recorded evidence |
| Feature window | 50 Da | `scoring/src/features/peaks.rs`, `scoring/src/psm/strong.rs` | local rank and density features | no (must equal the training value) | Parity with the training pipeline (code comment) |
| Fragment tolerance for features | 4 sigma, bounded 5 to 40 ppm | `scoring/src/psm/error.rs` | PIN feature tolerance derived from the measured error | learned from the run; bounds fixed | No recorded evidence for 4 or the bounds |
| Nominal-mass node window | 6 sigma | `scoring/src/psm/error.rs` | low-resolution fragment window | learned spread, fixed multiple | Fixed 0.15-0.25 Da windows are the plateau on five high-res sets; measured spreads 0.035-0.05 Da (code comment) |
| ppm-Gaussian term | width 1.5 x spread, default 7 ppm, minimum 1 ppm | `scoring/src/psm/error.rs` | fragment ppm score term | learned spread, fixed multiple | 1.5-1.8 x scored best on Astral (code comment); default and minimum: no recorded evidence |
| Strong-score calibration minimum | 100 candidates | `scoring/src/psm/strong.rs` | per-spectrum z-score calibration | no | Mirrors the Tailor minimum |
| Predicted-intensity top-K | 6 fragments | `scoring/src/psm/strong.rs` | most intense predicted fragments counted in the observed-fraction feature | no | No recorded evidence |
| RT calibration anchors | 5 | `scoring/src/rt.rs` | smallest per-run RT fit | no | Needed for a robust slope and outlier trim (code comment) |
| Artefact masses | 0.984016, 15.994915, 43.005814, 14.01565 | `andes/src/bin/andes/search/resolve/checks.rs` | substitutions warned as mimicking modifications | no | Chemistry (deamidation, oxidation, carbamylation, methylation) |

### FDR and rescoring

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| Percolator invocation | `-Y` (target-decoy competition), `--seed 42`, `--only-psms`, threads = `--threads` | `output/src/percolator.rs` | q-values and PEP | no | Every benchmark and calibration figure was measured with `-Y`; threads change speed, not results (comment) |
| PSM and protein FDR | 0.01 each | `andes/src/bin/andes/cli/options.rs` | reported cutoffs | `--psm-fdr`, `--protein-fdr` | Convention |
| Proteoform FDR | max(`--psm-fdr`, 0.05) | `cli/options.rs` (`--proteoform-fdr` text) | variant-class claims | `--proteoform-fdr` | No recorded evidence |
| Knockoffs per variant | 4 | `andes/src/bin/andes/cli/options.rs` | variant FDR resolution | `--knockoffs` | No recorded evidence |
| Knockoff strata | substitution classes at 0.984016, 14.01565, 15.994915 Da within 0.02 Da; at least 50 tested PSMs per stratum | `output/src/fdr/knockoff.rs` | which error-rate class a variant belongs to | no | Classes differ several-fold in error rate (code comment); 50: no recorded evidence |
| Site-FDR stratum | 50 tested claims | `output/src/fdr/sites.rs` | stratum size | no | No recorded evidence |
| Class-FDR guard | 20 decoys | `output/src/fdr/class.rs` | when a class uses its own competition | no | No recorded evidence |
| Site identity weights | score 2.0, isotope -1.0 and -5.7, hit fraction 25, unique hit 0.08, miss -0.02, decoy -11, confident 0.9 | `output/src/fdr/identity.rs` | posterior of the modification identity | no | No recorded evidence in code comments |
| Transfer classifier | 3 folds, learning rate 0.3, at most 16 strata, EB level 0.01 | `andes/src/bin/andes/transfers.rs` | transfer q-values | no | Learning rate 0.3: held-out scores separate targets from decoys better than 0.05 (code comment) |
| Transfer training prior | pairs with presence prior below 0.25 are left out of training above 21 runs | `andes/src/bin/andes/quant/finalize.rs` (`TRANSFER_TRAIN_MIN_PRIOR`) | which (precursor, run) pairs train the transfer classifier | no | With the candidate gate on similar runs, seeds 42, 1 and 2, against the base: PXD001819 transfers at q 0.01 66,533-68,728 to 62,468-63,743, accepted at the wrong peak 1.15-1.19 % to 0.94-0.99 %, pseudo-transfer acceptance 84.4-84.9 % to 84.1-84.9 %; PXD014415 797,575-798,603 to 730,680-734,736, 2.01-2.03 % to 1.75-1.76 %, 91.8 % to 91.8-91.9 %; PXD009815 444,565-448,414 to 403,590-406,228, 1.62-1.63 % to 0.93-0.94 %, 89.7 % to 89.5-89.6 % (the wrong-peak label also changed in the series: on all pseudo-transfers 3.8 to 3.2 % and 3.5 to 2.4 % on the last two); PXD010154 (1,800 runs, five seeds, with identity decoys under the same filter): 152,925 to 161,427 transfers; studies of 21 runs or fewer are not filtered |
| Cross-link rescoring ensemble | 10 Percolator runs per model, seeds base to base + 9 (after 20000 they continue at 1) | `andes/src/bin/andes/xl/rescoring.rs` (`RESCORE_ENSEMBLE_SIZE`) | the score of a cross-link class model (mean of the runs) | no (base seed: `cohort xl-fdr --rescore-seed`) | Averaging k runs cuts the seed variance about 1/k; size fixed before the evaluation, within a 10x engine-time budget |
| Join mismatch limit | 1% | `andes/src/bin/andes/quant/scores.rs` | largest PSM disagreement between a run's PSMs and its rescoring result | no | No recorded evidence |

### Quantification

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| Trace-area share | 0.1 | `andes/src/bin/andes/quant/finalize.rs` | share of precursors that report trace areas | `--quant-trace-fraction` (advanced, `quant finalize`) | Six LFQ benchmarks: 0.1 lowered gross errors of the brightest tenth by 17-43% and replicate SD on every set; 1 was worse on three of four (code comment) |
| Fit window | scans within the RT prior t_hat +/- 3 s (s learned) | `quant/src/evidence.rs` | apex candidates tried | s learned per run; 3 fixed | No recorded evidence |
| Extraction half-window | 4 s + 4 w_prior | `quant/src/evidence.rs` | scans extracted per probe | s and w_prior learned; multiples fixed | No recorded evidence |
| Width grid | 0.7, 1.0, 1.4 x w_prior | `quant/src/evidence.rs` | widths tried in the fit | w_prior learned | No recorded evidence; the run-level width scale uses 0.5-2.0 (below) |
| Width-scale fit | grid 0.5, 0.7, 1.0, 1.4, 2.0; seed 6 s; 500 pairs; 6 rounds; stop at ratio 1.1; 20 bins; minimum LLR 25 | `andes/src/bin/andes/quant/mbr.rs` | the run's learned width scale and prior | learned from identified fits; constants shape the estimate | No recorded evidence |
| Width refinement | 16 golden-section steps, apex spacing 0.5 x width, profile reach 9 widths | `quant/src/evidence.rs` | numerical precision of the fit | no | Numerical bounds (profile reach: exp(-81/2) below 3e-18) |
| Isotopes and scans | 4 isotopes, at least 5 scans | `quant/src/evidence.rs` | envelope and fit eligibility | no | No recorded evidence |
| Isotope exclusion | z 3.0 | `quant/src/evidence.rs` | isotope traces excluded from the fit | no | No recorded evidence |
| Detection limit | 5th percentile of a scan's centroid intensities; noise floor 0.5 x limit | `quant/src/ms1.rs`, `quant/src/evidence.rs` | censoring and noise floor | learned per scan; fractions fixed | No recorded evidence |
| Trace integration range | 3 widths before the apex, 4 after | `quant/src/evidence.rs` | area integration range | no | Longer after the apex because peaks tail (code comment) |
| Trace baseline | at least 3 scans a side; sides differ at 3 standard errors, then the lower side alone | `quant/src/evidence.rs` | baseline of each trace | no | No recorded evidence |
| Peak boundaries | 2 half-widths at half maximum; deep valley 0.5, rise 1.5 | `quant/src/xic.rs` | LFQ peak bounds | no | 2 half-widths = 2.35 sigma, 98% of a Gaussian area (code comment); valley rule: no recorded evidence |
| Consensus-peak factor | 2 | `andes/src/bin/andes/quant/mbr.rs` (`CONSENSUS_PEAK_FACTOR`) | identified pairs measured at the position the other runs predict | no | The factor of the wrong-measurement label; 12 runs of PXD014415, repeated on 12 others: beyond it the identified fit was off by more than 2x in 64-100% of the pairs, the predicted-position fit in 1-21% (see [§10](#10-quantification)) |
| Random-RT decoys | 4 per transfer, donor masses 5-11 Da away, RT outside 4 (s + w) | `quant/src/decoys.rs` (`RANDOM_RT_DECOYS`, `RANDOM_RT_MASS`) | the wrong-peak null of transfers | no | After PIP-ECHO; 5 Da keeps clear of isotopes and common small modifications, 11 Da keeps the background similar (design choice) |
| Transfer decoys | mass shifts -11, -7, 7, 11 nominal Da | `quant/src/decoys.rs` | the null for transfer q | no | Design choice; the quant_q notes record that the decoy null does not model isomer coincidences |
| Identified-overlap share | an accepted transfer is reported as `shared_feature` when a co-eluting identified ion's isotope peak is at least 1 times its own height on one of its used traces | `andes/src/bin/andes/quant/finalize.rs` (`IDENTIFIED_OVERLAP_SHARE`) | which accepted transfers enter protein quantities | no | Seeds 42, 1 and 2 against the same build without the rule: accepted transfers −2.1 % (PXD001819), −5.0 % (PXD009815), −6.3 % (PXD014415); UPS1 transfers more than 2x off the design 7.65 to 6.33 % and 17.2 to 15.7 %; yeast transfers in human-only PXD014415 runs 20.8 to 15.1 per 10,000; at 2 the rule takes 0.2-1.5 % of the transfers and 1-10 % of the wrong ones |
| Candidate gate | a (precursor, run) pair is extracted only if one of the run's 20 most similar runs identified the precursor; every pair kept in studies of at most 21 runs | `andes/src/bin/andes/quant/mbr.rs` (`CANDIDATE_NEIGHBOURS`, `PairGate`) | which transfer pairs and their decoys are measured | no | PXD010154 (1,800 runs): mass-shift decoy rows 1.70 billion to 55.6 million; six-run studies unchanged (the gate keeps every pair) |
| Presence prior | 20 neighbour runs, 20,000 library entries sampled, 50 neighbour runs for donor rate | `andes/src/bin/andes/quant/finalize/index.rs` | prior strata and a feature | no | No recorded evidence |
| Wrong-peak model | 11 features, 4,000,000 calibration rows | `andes/src/bin/andes/quant/finalize/wrong.rs` | wrong-peak probability | no | No recorded evidence |
| MS2 evidence | 12 library fragments (at least 3), ions of at least 3 residues, support needs 4 matches and angle 0.6, isolation half-width 1.0 Th, elution window +/- 1 width bounded 1 to 20 s | `quant/src/ms2.rs` | MS2 support of a transfer | no | No recorded evidence |
| Ion mobility window | search 0.1 V s/cm2, refit beyond 4 scales dropped, gate 3 scales, at least 50 pairs, scale floor 0.001 | `quant/src/mobility.rs` | timsTOF extraction gate | scale learned per run | Gate cut the main share bad 9.64 to 5.79% on a timsTOF set (internal benchmark) |
| LFQ options | RT half-window 60 s, minimum isotope cosine 0.7, feature FDR 0.05 | `andes/src/bin/andes/cli/options.rs` | `--lfq` feature acceptance | `--lfq-rt-window`, `--lfq-min-cosine`, `--quant-fdr` | No recorded evidence |
| MBR FDRs | donor `--psm-fdr` (0.01), transfer `--quant-fdr` (0.01) | `andes/src/bin/andes/cli/options.rs` | which library entries and transfers are reported | `--mbr-donor-fdr`, `--quant-transfer-fdr`, `--quant-fdr` | Convention |
| Purity and resolution checks | isotope tolerance 10 ppm; low-res if fewer than 0.5 of intense centroids find an isotope partner | `andes/src/bin/andes/quant/run.rs` | purity ladder; resolution warning | no | Orbitrap survey scans measured 0.70-0.93, ion-trap-sized errors 0.09-0.32 (code comment) |
| Purity ladder | 10 steps in the window, 64 overall | `quant/src/purity.rs` | isotope ladder of the purity estimate | no | No recorded evidence |
| TMT unmix | interference at most 0.8, 100 scans minimum (also the effective scans needed to learn λ), 10 ppm, isotopes -1 to 8, density half-width 5 Th, bisquare 4.685, 8 rounds, λ grid of 21 steps, reference weight (1 − interference)² | `quant/src/unmix.rs` | `--tmt-unmix` model | learned per run (coefficients and λ); constants bound the fit | Bisquare 4.685 is the standard 95% efficiency constant; others: no recorded evidence |
| Mass-error ppm | 10 ppm default | `quant/src/evidence.rs` | centroid match tolerance | `--lfq-tol` and learned m/z window | See [§10](#10-quantification) |

### Glycopeptide search

Glycopeptide counts below are at a peptide-level q-value or FDP: no glycan-level error rate exists
(peptide decoys only).

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| Backbone candidates | top 150 per spectrum | `search/src/glycopeptides.rs` | candidates kept after truncation | no | No recorded evidence |
| Peptide-first pool | charges 1..2, at most 1,024 peptides | `search/src/glycopeptides.rs` | peptide-first candidate pool | no | Cap sweep on one glyco set: 64 gives 218 at 1%, 256 gives 232, 1024 gives 253, no cap 268; 1024 kept best precision (code comment) |
| Peptide-first filters | at least 6 matched b/y; minimum glycan 406 (N) and 203 (O) Da; backbone at least 500 Da | `search/src/glycopeptides/scan.rs`, `search/src/glycopeptides.rs`, `glyco/src/backbone.rs` | candidate filters | no | 406 is two HexNAc, 203 one HexNAc (the Tn core); 6: no recorded evidence |
| Glyco score weights | K 10, J 5, H 1, isotope 1, c/z 15 | `glyco/src/psm.rs` | terms of the glycopeptide score | no | K 10 with c/z 15 raised backbone-correct IDs at 1% from 1,912 to 2,207 on one AI-ETD set; J 5 moved top-1 by mass from 318 to 334; H 1 from 334 to 344 (code comments) |
| Core-Y rung weights | 2, 2, 1.5, 1, 1, 1; complement weight 0.3 | `glyco/src/backbone.rs` | backbone tie-breaks | no | Rationale in comments (Y0-Y2 specific, Y3-Y5 less so); no measurement recorded |
| Oxonium gate | 10% of the expected oxonium fraction | `glyco/src/oxonium.rs` | spectra rejected as non-glyco | no | Documented as untuned and non-binding on the set examined |
| Diagnostic-ion tolerance floors | 0.005 Da (fragments), 0.01 Da (oxonium) | `glyco/src/glycan/first.rs`, `glyco/src/oxonium.rs` | ppm window floors | no | No recorded evidence |
| Y-ion charge | 3 | `andes/src/bin/andes/cli/options.rs` | highest Y-ion charge | `--glyco-y-max-charge` | No recorded evidence |
| Glyco tolerance | 20 ppm | `andes/src/bin/andes/cli/options.rs` | glycan match | `--glyco-tol-ppm` | No recorded evidence |
| Glycan mass share in isotope model | 0.5 | `model/src/isotope.rs` | share of the mass from the glycan in the envelope model | no | No recorded evidence |

### Outputs

| Constant | Value | Where | Controls | Override | Basis |
|---|---|---|---|---|---|
| MS2 table peaks | 100 most intense per scan | `andes/src/bin/andes/quant/run.rs` | `<stem>.ms2.parquet` content | no | No recorded evidence |
| MBR validation q | 0.01 | `output/src/mbr.rs` | threshold at which the validation is always reported | no | Convention |
| Reference-sharing cap | 8 | `output/src/isobaric.rs` | references named on a variant-class row | no | Output size bound |
| Contaminant prefixes | `CONTAMINANT_`, `CONTAM_`, `CON__`, `Cont_` | `output/src/protein/inference.rs` | proteins flagged as contaminants, lead choice | no | Naming conventions |
| Random seeds | 42 (decoys, MBR, Percolator) | `search/src/decoy.rs`, `andes/src/bin/andes/quant.rs`, `output/src/percolator.rs` | reproducibility | `--decoy-seed`, `--seed` | Fixed for reproducibility |

---

## 12. License and citation

andes is licensed under the **Apache License 2.0**. See [`LICENSE`](LICENSE) for the full text and [`NOTICE`](NOTICE) for attribution and the project's origin in MS-GF+. The software is provided **"as is"** without warranty.

### Citation

If you use andes in published work, please cite both andes and the foundational MS-GF+ paper:

> bigbio (2026). andes: a data-driven peptide search engine for the quantms ecosystem. https://github.com/bigbio/andes

> Kim, S. and Pevzner, P.A. (2014). MS-GF+ makes progress towards a universal database search tool for proteomics. *Nature Communications*, 5:5277.

andes originated from MS-GF+ (https://github.com/MSGFPlus/msgfplus); see [`NOTICE`](NOTICE).
