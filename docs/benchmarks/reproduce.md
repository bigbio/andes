# How to reproduce the benchmarks

You need `andes` on `PATH`, Docker (for the pinned Percolator image), `curl` and `python3`. Build andes
with `--features thermo` and install the .NET 8 runtime to read `.raw` directly (preferred over
converting; see [`reproduce/README.md`](reproduce/README.md)).

## Standard sets: Astral, TMT, UPS1 (tested scripts)

```bash
DATA=~/andes-bench                            # ~10 GB for these three
cd docs/benchmarks/reproduce
./build_databases.sh "$DATA"                  # UniProt download, ~1 min; prints the UPS1 T/E factor
./fetch_spectra.sh   "$DATA" astral tmt ups1  # 4.8 GB from PRIDE
./run.sh             "$DATA" astral tmt ups1  # search, Percolator, protein inference; prints wall, PSMs, entrapment hits, protein groups
```

`run.sh` uses 8 threads and Percolator 3.7.1 `--seed 42 -Y` with the modification lists it names; UniProt is
versioned and the original HYE FASTA is gone, so counts differ slightly (the scripts print a sha256
for each input).

## Comet (commands)

Comet 2025.01 on the same databases, with the parameter file of each set in [`configs/`](configs/)
(`comet-astral`, `comet-tmt`, `comet-ups1`, `comet-phospho`, `comet-timstof`); `database_name` is
`database.fasta` in the working directory.

```bash
comet -Pconfigs/comet-ups1.params -Ncomet run.mzML                  # comet.pin, reversed DECOY_ decoys
docker run --rm -v "$PWD":/r quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2 percolator \
      --seed 42 -Y --results-psms /r/comet.t.psms --decoy-results-psms /r/comet.d.psms /r/comet.pin
andes inference --psms comet.t.psms --decoy-psms comet.d.psms --database database.fasta \
      --decoy-prefix DECOY_ --variable-mods "Oxidation (M)" --protein-fdr 0.01 -o comet   # comet.pg.parquet
```

`--fixed-mods` and `--variable-mods` name the modifications of the search. The parameter files set
`max_duplicate_proteins = -1`: Comet's default of 10 cuts the protein list of a shared peptide.

## Entrapment shuffles and the error of protein groups

`run.sh` searches UPS1 against the natural *E. coli* entrapment. The shuffle rows, and every protein-group
FDP, come from databases of this script; repeat the search, Percolator and `andes inference` on each one:

```bash
python3 docs/benchmarks/build_shuffled_entrap.py --seed 1 "$DATA"/databases/yeast.fasta shuffle1.fasta   # prints T/E
python3 docs/benchmarks/paired_fdp.py andes ups1.pg.parquet shuffle1.fasta   # groups at 1%, entrapment groups, FDP
```

## TMT protein groups against FragPipe

PXD007683 (11 SPS-MS3 fractions, shuffle seeds 1, 2 and 3) and PXD014750 (six hrMS2 files, shuffle seeds 1 and
2), human and yeast reviewed proteins plus the shuffle. `--tmt-level` is 3 for PXD007683 and 2 for PXD014750.

```bash
andes --spectrum f1.raw ... --database shuffle1.fasta \
      --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" --variable-mods "Oxidation (M)" \
      --max-mods 2 --max-missed-cleavages 2 --precursor-tol 20ppm --protocol TMT \
      --rescore --predict rt,ms2 --protein-fdr 0.01 \
      --tmt tmt11 --tmt-level 3 --tmt-correction lot.txt --threads 16 --output-tsv run.tsv
python3 docs/benchmarks/paired_fdp.py andes run.protein_groups.tsv shuffle1.fasta

fragpipe --headless --workflow run.workflow --manifest run.manifest --workdir out --threads 16 --ram 60
python3 docs/benchmarks/paired_fdp.py fragpipe out/plex1/protein.tsv shuffle1.fasta
```

FragPipe 21.1 with MSFragger 4.2, IonQuant 1.10.12, Philosopher 5.1.0 and MSBooster 1.3.9. `run.workflow` is
its own `TMT10-MS3` (PXD007683) or `TMT10` (PXD014750) workflow with these changes:

- the database is the one above with reversed `rev_` decoys appended, and U written as C;
- TMT (229.16293) on the peptide N-terminus is fixed, not variable; protein N-terminal acetylation is off, and
  so is TMT on S in `TMT10`;
- `tmtintegrator.channel_num=TMT-11`.

The manifest gives every file the data type `DDA`; the DDA+ rows change that to `DDA+` and nothing else.

## TMT known ratios (commands; scorer tested on synthetic data)

Every acquisition of [`configs/tmt_ratios.json`](configs/tmt_ratios.json) is searched on its own; the file lists the raw files,
the channel amounts and the seeds. The database is the reviewed human and yeast proteins (PXD008259 and PXD036799: the mouse
and yeast database deposited with PXD036799) plus their peptide-level shuffle, the same file for all three tools. All tools search tryptic peptides with up to two missed
cleavages, the label on K and the peptide N-terminus and carbamidomethyl on C (PXD062540: N-ethylmaleimide) as fixed
modifications, and oxidation of M as the variable one. No tool gets an impurity sheet.

```bash
andes --spectrum f1.raw ... --database database.fasta --decoy-seed $seed \
      --fixed-mods "Carbamidomethyl (C), TMTpro (K), TMTpro (N-term)" --variable-mods "Oxidation (M)" \
      --max-mods 2 --max-missed-cleavages 2 --precursor-tol 20ppm --protocol TMT \
      --rescore --predict rt,ms2 --psm-fdr 0.01 --protein-fdr 0.01 \
      --tmt tmt16 --tmt-level 3 --threads 16 --output-tsv run.tsv --output-parquet qpx
mokume quantify features2proteins -p qpx/quantms.feature.parquet -s samples.sdrf.tsv --quant-method vref-median \
      --run-normalization none --sample-normalization none -o ratios.csv

python3 docs/benchmarks/tmt_ratios.py data/ --out tmt_ratios_scored.json
```

- `--tmt` is `tmt10`, `tmt11`, `tmt16` or `tmt18`; the modification is `TMT6plex` for the first two. `--tmt-level` is 2 for
  the MS2 sets and 3 for the MS3 sets. Seed 42 is the default.
- `samples.sdrf.tsv` names the sample of a channel `P<plex>C<channel>`, counted from 00 at 126, and lists only the channels that
  hold a sample.
- FragPipe 21.1: its own `TMT10`, `TMT10-MS3`, `TMT16` or `TMT16-MS3` workflow with the changes listed under
  [TMT protein groups](#tmt-protein-groups-against-fragpipe), MSBooster on, and unused channels annotated `NA`; the table is
  `tmt-report/abundance_gene_MD.tsv`, one row per gene.
- MaxQuant 2.7.0.0: reporter MS2 or MS3 with a 1% PSM and protein FDR, correction factors 0, no reporter filter; the table is
  `proteinGroups.txt` without reverse, contaminant and only-by-site entries.

## Phospho (commands)

```bash
GLYCO=1 ./build_databases.sh "$DATA"          # also writes databases/mouse_entrap.fasta and prints its T/E
./fetch_spectra.sh "$DATA" phospho            # 3.7 GB
andes --spectrum "$DATA"/phospho/20151014_QEp6_NaKr_SA_totalliver_control2_phospho.raw \
      --database "$DATA"/databases/mouse_entrap.fasta \
      --variable-mods "Oxidation (M), Acetyl (Protein N-term), Phospho (STY)" --max-mods 4 \
      --threads 8 \
      --output-pin phospho.pin
docker run --rm -v "$PWD":/r quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2 percolator \
      --seed 42 -Y --results-psms /r/phospho.t.psms --decoy-results-psms /r/phospho.d.psms /r/phospho.pin
```

Count rows at `q-value ≤ 0.01` with `entrap_common.py` (FDP = hits / PSMs × (1 + T/E), T/E from
`build_databases.sh`); it takes about 6 minutes on 8 threads.

## Glyco (commands; scripts in [`glyco/`](glyco/))

```bash
GLYCO=1 ./build_databases.sh "$DATA"
./fetch_spectra.sh "$DATA" glyco-mouse        # 5 fractions, 12.6 GB; the quick tier needs only T-1
cd ..                                         # docs/benchmarks
DB="$DATA"/databases/mouse_entrap.fasta
# --decoy-strategy sequon is required: other generated decoys carry fewer sequons than their targets.
for f in MouseLiver-Z-T-1 MouseLiver-Z-T-2 MouseLiver-Z-T-3 MouseLiver-Z-T-4 MouseLiver-Z-T-5; do
  andes --spectrum "$DATA"/glyco-mouse/$f.raw --database "$DB" \
        --glyco --glyco-species mouse --decoy-strategy sequon \
        --threads 8 --output-pin $f.pin                      # writes $f.glyco.pin
done
python3 glyco/pool_pins.py MouseLiver-Z-T-*.glyco.pin > pooled.pin   # pool BEFORE Percolator
docker run --rm -v "$PWD":/r quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2 percolator \
      --seed 42 -Y --results-psms /r/pooled.t.psms --decoy-results-psms /r/pooled.d.psms /r/pooled.pin
python3 glyco/eval_yield.py  pooled.pin pooled.t.psms
python3 glyco/eval_entrap.py pooled.pin pooled.t.psms 0.01 "$DB"
for ref in glyco/truth/*_mouse_liver.tsv.gz; do              # the two reference sets
  python3 glyco/score_vs_truth.py "$ref" pooled.pin pooled.t.psms
done
```

For the quick tier search `MouseLiver-Z-T-1` alone, skip pooling and pass `--run MouseLiver-Z-T-1` to
`score_vs_truth.py`; pool all fractions for the deep tier, because one fraction has too few decoys.

## Label-free quantification, ProteoBench (tested script; converter tested)

Inputs: the six runs of a module (QExactive `LFQ_Orbitrap_DDA_Condition_{A,B}_Sample_Alpha_0{1,2,3}.raw`
of PXD028735, about 21 GB; Astral `LFQ_Astral_DDA_15min_50ng_Condition_{A,B}_REP{1,2,3}.raw` of
PXD070049, about 15 GB) and `ProteoBenchFASTA_MixedSpecies_HYE.fasta` (31,889 entries). The measured
runs read the vendor `.raw` files.

Run [`reproduce/run_proteobench.sh`](reproduce/run_proteobench.sh) from a scratch directory; it
writes `q/`, `pb/`, `pb05/` and `custom_input.tsv` to the current directory, and `--module` is `qe`
or `astral`:

```bash
docs/benchmarks/reproduce/run_proteobench.sh qe "$DATA"/ProteoBenchFASTA_MixedSpecies_HYE.fasta \
      "$DATA"/LFQ_Orbitrap_DDA_Condition_{A,B}_Sample_Alpha_0{1,2,3}.raw
```

Per run it searches and rescores (`--rescore`, the native engine, as in the published scores) and writes the run's MS1, MS2 and PSM tables to `q/`; then it builds the library from every run's
Percolator results (one `--psms`/`--decoy-psms` per run), extracts each run and finalizes twice
(the default `--quant-fdr` is 0.01, plus the 0.05 run in `pb05/`), and writes the ProteoBench
"Custom" table with `proteobench/andes_to_proteobench.py --column quantity_normalized`. It needs
python3 with pyarrow and prints the same provenance line as `run.sh`.

For the protein filter it concatenates the PINs of the six runs, rescores them once (`andes rescore`),
runs `andes inference` and gives the groups at 1% protein FDR to the converter (`--protein-groups`).

Score with `proteobench` 0.18.6 (`DDAQuantIonModuleQExactive` or `DDAQuantIonAstralModule`
`.benchmarking(custom_input.tsv, "Custom", ...)`).

The converter keeps `identified`, `transfer_ms2` and `transfer_ms1` rows; `--column quantity` writes
the raw quantity and `--evidence identified` the identification-only table (tests:
`python3 -I tests/test_proteobench_convert.py`). A one-process variant, `andes --spectrum ... --rescore
--lfq --mbr --quant-dir q/`, was not the configuration measured.

## Truth-design quantification suite (commands; harness tested on synthetic data)

[`quant-eval/`](quant-eval/README.md) needs Python 3 with numpy, pandas, scipy and pyarrow, reads
finished tables and runs no search; write one manifest per set (format in `quant_eval/suite.py`).

```bash
# andes (one search per run, Percolator over the set, then the three quant stages)
andes --spectrum $R.mzML --database db.fasta --output-pin $R.pin --quant-dir q/ --threads 8 \
      --predict rt,ms2 --chimeric --strategy chemistry.yaml --max-missed-cleavages 2
# chemistry.yaml: strategy: {stages: [main, chemistry]}
andes quant library  --quant-dir q/ --psms target.psms.tsv --decoy-psms decoy.psms.tsv
andes quant extract  --quant-dir q/ --run $R
andes quant finalize --quant-dir q/ -o set --quant-fdr 0.01 --seed 42      # also --seed 1 and 7
# masked copy of the library for the wrong-peak measurement: the same three stages on a
# quant directory whose library lacks 5% of the identified pairs (mask_pairs.parquet)
# MaxQuant 2.7.0.0: one parameter file per set; the MBR-off run changes only
#   <matchBetweenRuns>False</matchBetweenRuns> (and <matchBetweenRunsFdr>False</matchBetweenRunsFdr>)
# FragPipe: IonQuant with --normalization 0
python3 -m quant_eval.suite --manifest manifest.json --out results/ --seeds 42,1,7
python3 -m quant_eval.board --results results/ > scoreboard.md
```

`X_I` on the board is andes with MBR off and `MQ_noMBR` a second MaxQuant manifest entry; ProteoBench
files come from `python3 -m quant_eval.proteobench` or `proteobench/andes_to_proteobench.py` and
nothing is uploaded.

## Cross-link quantification (commands; harness tested on synthetic data)

The harness and its datasets are in [`xl/quant/`](xl/quant/README.md). The reference results
there are computed from the published xiSEARCH + xiFDR + Skyline outputs alone, so only the
references are downloaded. The three commands write the `xl_quant_*.json` files of
[`results/`](results), and `render.py` writes their tables into the page:

```bash
cd xl/quant                                                    # docs/benchmarks/xl/quant
python3 -m xlq.fetch "$XLBENCH_DATA" --references-only         # FASTA and published outputs, 560 MB
S=ref/HSA_BS3_DDA_dilution.sky
python3 -m xlq.evaluate --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --arm skyline_any_site:skyline-any-site:$S \
    --arm skyline:skyline:$S \
    --arm skyline_idotp0.7:'skyline?min_isotope_dotp=0.7':$S \
    --arm skyline_idotp0.9:'skyline?min_isotope_dotp=0.9':$S \
    --arm skyline_idotp0.95:'skyline?min_isotope_dotp=0.95':$S \
    --arm skyline_identified:'skyline?evidence=identified':$S \
    --out ../../results/xl_quant_hsa_dilution.json
python3 -m xlq.published --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --out ../../results/xl_quant_hsa_dilution_published.json   # xiFDR match, site isomers
python3 -m xlq.published --dataset hsa_replicates --data "$XLBENCH_DATA" \
    --out ../../results/xl_quant_hsa_replicates_published.json # the published CV reports
python3 -I ../../render.py                                     # tables of xl/quant/README.md
```

The andes numbers of that page come from the 15 raw files of the HSA dilution (27 GB). The
binary is built with Thermo support (`cargo build --release --locked --features thermo -p andes`)
and needs the .NET 8 runtime (`DOTNET_ROOT`). `xlq.andes` runs the cross-link search, the cohort
FDR and the search again with quantification and match between runs, and records wall time, CPU
time, peak memory, host, commit and the hashes of the binary and of the feature table:

```bash
python3 -m xlq.fetch "$XLBENCH_DATA" --only hsa_dilution       # raw files, checked against PRIDE's SHA-1
python3 -m xlq.andes --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --andes ../../../../target/release/andes --tag andes --threads 4
F=results/andes/hsa_dilution/quant.xl.features.parquet
python3 -m xlq.evaluate --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --arm skyline:skyline:$S \
    --arm skyline_idotp0.8:'skyline?min_isotope_dotp=0.8':$S \
    --arm skyline_idotp0.9:'skyline?min_isotope_dotp=0.9':$S \
    --arm skyline_identified:'skyline?evidence=identified':$S \
    --arm andes:table:$F \
    --arm andes_identified:'table?evidence=identified':$F \
    --arm andes_any_site:table-any-site:$F \
    --arm andes_detected:'table?transferred_min_apex_to_threshold=1':$F \
    --arm andes_loq:'table?min_apex_to_limit=6.8':$F \
    --same-peak andes,skyline --same-peak andes,skyline_idotp0.9 \
    --contrast andes,skyline_idotp0.8 --contrast andes,skyline_idotp0.9 \
    --out ../../results/xl_quant_hsa_dilution_andes.json
cp "$XLBENCH_DATA/results/andes/hsa_dilution/run.json" ../../results/xl_quant_hsa_dilution_andes_run.json
python3 -m xlq.identified --dataset hsa_dilution --data "$XLBENCH_DATA" \
    --cohort results/andes/hsa_dilution/cohort.xl.tsv --skyline $S \
    --out ../../results/xl_quant_hsa_dilution_identified.json  # identifications before measurement
ARMS=""
for d in 0.5 0.6 0.7 0.8 0.85 0.9 0.95; do ARMS="$ARMS --arm skyline_idotp$d:skyline?min_isotope_dotp=$d:$S"; done
ARMS="$ARMS --arm andes:table:$F --arm andes_detected:table?transferred_min_apex_to_threshold=1:$F"
for t in 0.004 0.007 0.012 0.017 0.022 0.036; do
  ARMS="$ARMS --arm andes_transfers$t:table?transferred_min_feature_score=$t:$F"
done
for q in 0.1 0.2 0.5; do                                       # the transfer q-value sweep of the run
  ARMS="$ARMS --arm andes_transfer_q$q:table:results/andes/hsa_dilution/quant_t$q.xl.features.parquet"
done
python3 -m xlq.evaluate --dataset hsa_dilution --data "$XLBENCH_DATA" $ARMS \
    --out ../../results/xl_quant_hsa_dilution_curve.json        # both tools from complete to strict
python3 -I ../../render.py
```

The replicates are 63 GB, so each group of ten runs is fetched and run on its own; the arms of
a group read that group's feature table:

```bash
python3 -m xlq.fetch "$XLBENCH_DATA" --only hsa_replicates     # or the ten runs of one group at a time
for G in injection reaction; do
  python3 -m xlq.andes --dataset hsa_replicates --group $G --data "$XLBENCH_DATA" \
      --andes ../../../../target/release/andes --tag andes --threads 4
  cp "$XLBENCH_DATA/results/andes/hsa_replicates_$G/run.json" ../../results/xl_quant_hsa_replicates_${G}_andes_run.json
done
I=results/andes/hsa_replicates_injection/quant.xl.features.parquet
R=results/andes/hsa_replicates_reaction/quant.xl.features.parquet
python3 -m xlq.evaluate --dataset hsa_replicates --data "$XLBENCH_DATA" \
    --arm andes_injection:table:$I \
    --arm andes_injection_identified:'table?evidence=identified':$I \
    --arm andes_injection_any_site:table-any-site:$I \
    --arm andes_reaction:table:$R \
    --arm andes_reaction_identified:'table?evidence=identified':$R \
    --arm andes_reaction_any_site:table-any-site:$R \
    --out ../../results/xl_quant_hsa_replicates_andes.json
python3 -m xlq.identified --dataset hsa_replicates --data "$XLBENCH_DATA" \
    --cohort results/andes/hsa_replicates_injection/cohort.xl.tsv \
    --cohort results/andes/hsa_replicates_reaction/cohort.xl.tsv \
    --out ../../results/xl_quant_hsa_replicates_identified.json
python3 -I ../../render.py
```

The Matzinger loading series (8 runs, 6 GB) is a dilution with one injection per load. Its
truth table (the library) comes with `../fetch.py`; the published MS Annika + apQuant results
(eight `.pdResult` files, 540 MB) with `xlq.fetch`; the MS1 signal of its runs is read from the
`.ms1.parquet` files that `andes --lfq --quant-dir` writes:

```bash
python3 -m xlq.fetch "$XLBENCH_DATA" --only loading_matzinger
python3 ../fetch.py "$XLBENCH_DATA"                            # the library truth table
python3 -m xlq.andes --dataset loading_matzinger --data "$XLBENCH_DATA" \
    --andes ../../../../target/release/andes --tag andes --threads 4
F=results/andes/loading_matzinger/quant.xl.features.parquet
python3 -m xlq.evaluate --dataset loading_matzinger --data "$XLBENCH_DATA" \
    --arm ms_annika_apquant:pdresult:ref/loading_matzinger_pd \
    --arm andes:table:$F \
    --arm andes_identified:'table?evidence=identified':$F \
    --arm andes_any_site:table-any-site:$F \
    --arm andes_detected:'table?transferred_min_apex_to_threshold=1':$F \
    --same-peak andes,ms_annika_apquant \
    --out ../../results/xl_quant_loading_matzinger_andes.json
cp "$XLBENCH_DATA/results/andes/loading_matzinger/run.json" ../../results/xl_quant_loading_matzinger_andes_run.json
M="$XLBENCH_DATA/ms1/loading_matzinger"; mkdir -p "$M"
SPECTRA=""; for f in "$XLBENCH_DATA"/raw/20220204_E2_*noFAIMS_*ng.raw; do SPECTRA="$SPECTRA --spectrum $f"; done
../../../../target/release/andes $SPECTRA \
    --database "$XLBENCH_DATA/db/Ribosome_EColi_SG_AND_human_abundant500excl-ribosomal_671sequences.fasta" \
    --lfq --quant-dir "$M" --threads 4 --output-pin "$M/linear.pin"
python3 -m xlq.signal --dataset loading_matzinger --ms1 "$M" \
    --out ../../results/xl_quant_loading_matzinger_signal.json
python3 -I ../../render.py
```

The two Clasen runs (2 GB), their FASTA and truth table come with `../fetch.py` (it fetches
every dataset of the cross-link benchmark):

```bash
python3 ../fetch.py "$XLBENCH_DATA"
python3 -m xlq.andes --dataset transfer_clasen --data "$XLBENCH_DATA" \
    --andes ../../../../target/release/andes --tag andes --threads 4
F=results/andes/transfer_clasen/quant.xl.features.parquet
python3 -m xlq.evaluate --dataset transfer_clasen --data "$XLBENCH_DATA" \
    --arm andes:table:$F --arm andes_any_site:table-any-site:$F \
    --out ../../results/xl_quant_transfer_clasen_andes.json
cp "$XLBENCH_DATA/results/andes/transfer_clasen/run.json" ../../results/xl_quant_transfer_clasen_andes_run.json
python3 -I ../../render.py
```

The runs of another linker (`transfer_linkers_matzinger` with DSBU, `transfer_cdi_matzinger`
with CDI, six runs and about 9 GB each): the search, the cohort FDR and five quantification
runs, one per transfer threshold of the dataset's `search` (about 40 minutes with 4 threads).
For the CDI design, set `N=transfer_cdi_matzinger`; for the design of two libraries,
`N=transfer_libraries_matzinger` (its second library truth, `truth/enrichable_library.xlsx`,
comes with `../fetch.py`):

```bash
N=transfer_linkers_matzinger
python3 -m xlq.fetch "$XLBENCH_DATA" --only $N
python3 -m xlq.andes --dataset $N --data "$XLBENCH_DATA" \
    --andes ../../../../target/release/andes --tag andes --threads 4
O=results/andes/$N
python3 -m xlq.evaluate --dataset $N --data "$XLBENCH_DATA" \
    --arm andes:table:$O/quant.xl.features.parquet --arm andes_attempts:table-attempts:$O/quant.xl.features.parquet \
    --arm andes_any_site:table-any-site:$O/quant.xl.features.parquet \
    --arm andes_t0.01:table:$O/quant_t0.01.xl.features.parquet --arm andes_t0.1:table:$O/quant_t0.1.xl.features.parquet \
    --arm andes_t0.2:table:$O/quant_t0.2.xl.features.parquet --arm andes_t0.5:table:$O/quant_t0.5.xl.features.parquet \
    --out ../../results/xl_quant_${N}_andes.json
cp "$XLBENCH_DATA/$O/run.json" ../../results/xl_quant_${N}_andes_run.json
python3 -I ../../render.py
```

The labelled design `label_fischer` (PXD004107: HSA cross-linked with BS3-d0 and BS3-d4 mixed
at d0:d4 1:1, 1:2 and 1:4, three runs each, about 6.5 GB of raw files) is searched with plain
andes commands, one search per arm over all nine runs, one andes process at a time. Rounds 1
to 6 passed `--model hcd_qexactive_tryp`, a workaround from before the model routing of #653,
when andes selected the ion-trap CID model for these CID spectra with FTMS MS2 and identified
almost nothing. andes now selects `hcd_qexactive_tryp` itself (the round-6 arm `L_auto`, `L`
without `--model`, wrote output files byte-identical to those of `L`), so the published arms
`L`, `Liso` and `N12` (round 7, d12d88c4) leave the flag out. The search-only arms are from
743d8125, before #653, and pass it. The binary is built as above, with `DOTNET_ROOT` set.
`--xl-fdr 0.1` deviates from the default because no residue pair of this design
reaches a q-value below 2/31 = 0.0645 (the results page says why). `Liso` is a tuned arm and
`N12` a null control (no d12 reagent was used). The database is the HSA sequence of
`hsa_dilution` followed by the reviewed *E. coli* K-12 proteome as an entrapment background;
UniProt releases change, so check its SHA-256 against datasets.json (`dff3e6e4…8942` for the
published numbers):

```bash
cd xl/quant                                                    # docs/benchmarks/xl/quant
python3 -m xlq.fetch "$XLBENCH_DATA" --only hsa_dilution --references-only   # db/HSA-Active.FASTA
python3 -m xlq.fetch "$XLBENCH_DATA" --only label_fischer      # 9 raw files, checked against PRIDE's SHA-1
curl -sS 'https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000000625+AND+reviewed:true&format=fasta' \
    -o "$XLBENCH_DATA/db/ecoli_k12_reviewed.fasta"
cat "$XLBENCH_DATA/db/HSA-Active.FASTA" "$XLBENCH_DATA/db/ecoli_k12_reviewed.fasta" > "$XLBENCH_DATA/db/hsa_ecoli.fasta"
sha256sum "$XLBENCH_DATA/db/hsa_ecoli.fasta"
O=results/label_fischer
S=(); for f in "$XLBENCH_DATA"/raw/Fischer_Rappsilber_QCLMS_xHSAd0-d4_*.raw; do S+=(--spectrum "$f"); done
arm() {  # NAME, then the arm's own flags
    n=$1; shift; mkdir -p "$XLBENCH_DATA/$O/$n"
    /usr/bin/time -v ../../../../target/release/andes "${S[@]}" \
        --database "$XLBENCH_DATA/db/hsa_ecoli.fasta" "$@" --threads 2 \
        --output-pin "$XLBENCH_DATA/$O/$n/$n.pin" 2> "$XLBENCH_DATA/$O/$n/run.log"
}
arm L    --xl "BS3; BS3-d4"  --lfq --rescore --xl-fdr 0.1
arm Liso --xl "BS3; BS3-d4"  --lfq --rescore --xl-fdr 0.1 --isotope-error=-1..2   # tuned
arm N12  --xl "BS3; BS3-d12" --lfq --rescore --xl-fdr 0.1                         # null control
# earlier rounds, at 743d8125 (before #653, hence --model): nothing quantified at the default --xl-fdr 0.01
arm L_norescore    --xl "BS3; BS3-d4" --lfq --model hcd_qexactive_tryp
arm Liso_norescore --xl "BS3; BS3-d4" --lfq --model hcd_qexactive_tryp --isotope-error=-1..2
arm L_rescore_q01  --xl "BS3; BS3-d4" --lfq --model hcd_qexactive_tryp --rescore
python3 -m xlq.labelled --dataset label_fischer --data "$XLBENCH_DATA" \
    --arm L:$O/L/L:$O/L/run.log --arm Liso:$O/Liso/Liso:$O/Liso/run.log --null N12:$O/N12/N12 \
    --search-only L_norescore:$O/L_norescore/L_norescore --search-only Liso_norescore:$O/Liso_norescore/Liso_norescore \
    --search-only L_rescore_q01:$O/L_rescore_q01/L_rescore_q01 \
    --out ../../results/xl_quant_label_fischer_andes.json
python3 -I ../../render.py
```

`results/xl_quant_label_fischer_andes_run.json` records the commands, commits, host, wall time,
CPU time and peak memory of every search, the failed ones included. The published numbers come
from a 15.7 GB host whose memory limit is about 13.35 GB: `--threads 2`, and before 8c37ba0e
the same searches were killed for memory. The harness alone scores the feature table as any
other labelled table: `python3 -m xlq.evaluate --dataset label_fischer --data "$XLBENCH_DATA"
--arm L:table:$O/L/L.xl.features.parquet --out l.json`.

## Cross-link identification and rescoring (commands; scorer and join tested on synthetic data)

The eleven ground-truth runs and the four held-out runs of [`xl/`](xl/README.md), searched by
the pair score (A, A2) and with `--rescore` (B), then each A2 table rescored with `andes cohort
xl-fdr` at several seeds; `results/xl_rescore.json` records the results, with the commits and
commands. Each arm needs its own andes build (`cargo build --release --locked --features thermo
-p andes` at the commit, copied out of `target/` as `andes-<commit>` into `docs/benchmarks/xl`),
and the .NET 8 runtime for the `.raw` files. The scripts start the binary by the path they are
given, so give it with `./` (or put it on `PATH`). 45ecd02 is the head of PR #617 and 31a3eba
and 6b98a22 are commits of PR #623; if a squash merge leaves them off the branches, `git fetch
origin pull/617/head pull/623/head` fetches them.

```bash
cd docs/benchmarks/xl
export XLBENCH_DATA=/data/xl DOTNET_ROOT=/path/to/dotnet
python3 -m venv "$XLBENCH_DATA/venv" && . "$XLBENCH_DATA/venv/bin/activate"   # python3 -I sees its packages
python3 -m pip install pandas openpyxl                               # the scorer reads the .xlsx truth tables
python3 -I fetch.py "$XLBENCH_DATA"                                  # 11 runs, about 13 GB
XLBENCH_DATASETS=heldout.json python3 -I fetch.py "$XLBENCH_DATA"    # the 4 held-out runs
for D in datasets.json heldout.json; do
  XLBENCH_DATASETS=$D python3 -I run.py A  ./andes-45ecd02 --threads 4             # pair score
  XLBENCH_DATASETS=$D python3 -I run.py A2 ./andes-31a3eba --threads 4             # the same, input of the draws
  XLBENCH_DATASETS=$D python3 -I run.py B  ./andes-31a3eba --threads 4 --rescore   # one model, seed 42
  XLBENCH_DATASETS=$D python3 -I rescore_seeds.py A2 ./andes-31a3eba Bseed 42 1 2 3      # one model per seed
  XLBENCH_DATASETS=$D python3 -I rescore_seeds.py A2 ./andes-6b98a22 ENSseed 1 11 21     # mean of 10, three draws
done
ONLY=bev_dsso_qe python3 -I run.py ENSsearch ./andes-6b98a22 --threads 4 --rescore    # final code in a search
python3 -I compare.py A B Bseed42 Bseed1 Bseed2 Bseed3 ENSseed1 ENSseed11 ENSseed21
XLBENCH_DATASETS=heldout.json python3 -I compare.py A B Bseed42 Bseed1 Bseed2 Bseed3 ENSseed1 ENSseed11 ENSseed21
python3 -I ../render.py                                              # tables of xl/README.md, from results/xl_rescore.json
```

`rescore_seeds.py` writes `results/<tag><seed>/summary.json` in the format of `run.py`, and runs
a dataset again whose cohort command failed; `compare.py` exits naming any selected dataset a
tag has no scored result for, so its totals are always over every dataset. `render.py` draws
the tables from `results/xl_rescore.json` as recorded, not from the rerun: no script assembles
that file from the summaries, so a rerun is checked against it with the `compare.py` output.
The `rescore_seeds.py` docstring says why the cohort on one search's table gives that search's
`--rescore`. The one-model
and mean-of-10 arms in `results/xl_rescore.json` were made by earlier scripts with the same cohort
command, join and scoring (`produced_by` of each arm); the join of `rescore_seeds.py` reproduces
their 105 joined tables byte for byte from the saved cohort outputs. The offline variant study of the decision record (`offline_study`
in the JSON: the variants table, the `inter_ambiguous` options table except rows (a) and (e4), and
the fold-scaling numbers) used a harness that is not in the repository; its numbers are recorded,
not reproducible from the repository.

The fragment evidence in the rescoring models (`results/xl_fragment_features.json`, section
"Fragment evidence in the PIN" of [`xl/`](xl/README.md)): search every run with the 17b5b28
build without `--rescore` (it writes the 20 fragment-evidence columns into the PIN; its tables
equal A2's), then rescore those tables over three draws with the ef9b24f build, whose models
train on the 20 columns (V1, adopted), and with the 17b5b28 build, whose models leave them out
(V0, the same as the `ENSseed` arms). This block continues the one above: the same exports
(`XLBENCH_DATA`, `DOTNET_ROOT`), the same release builds, and its arm `A`. 17b5b28 and ef9b24f
are commits of PR #626; if a squash merge leaves them off the branches, `git fetch origin
pull/626/head` fetches them. The last two lines are the seed-42 check of the ef9b24f build: a
search with `--rescore` on `bev_dss_qe` and the cohort on its 17b5b28 table give the same
numbers.

```bash
for D in datasets.json heldout.json; do
  XLBENCH_DATASETS=$D python3 -I run.py F2 ./andes-17b5b28 --threads 4                    # fragment-evidence PIN
  XLBENCH_DATASETS=$D python3 -I rescore_seeds.py F2 ./andes-ef9b24f FRAGseed 1 11 21     # V1: all 20 columns
  XLBENCH_DATASETS=$D python3 -I rescore_seeds.py F2 ./andes-17b5b28 ENSFseed 1 11 21     # V0: none of them
done
python3 -I compare.py A ENSFseed1 ENSFseed11 ENSFseed21 FRAGseed1 FRAGseed11 FRAGseed21
XLBENCH_DATASETS=heldout.json python3 -I compare.py A ENSFseed1 ENSFseed11 ENSFseed21 FRAGseed1 FRAGseed11 FRAGseed21
for S in 1 11 21; do                                                 # added and dropped CSMs, pair kinds
  python3 -I added.py ENSFseed$S FRAGseed$S
  XLBENCH_DATASETS=heldout.json python3 -I added.py ENSFseed$S FRAGseed$S
done
ONLY=bev_dss_qe python3 -I run.py FV1search ./andes-ef9b24f --threads 4 --rescore       # seeds 42..51
ONLY=bev_dss_qe python3 -I rescore_seeds.py F2 ./andes-ef9b24f FV1c 42
python3 -I ../render.py                                              # tables of xl/README.md
```

The numbers in the JSON came from an offline harness that is not in the repository, which ran
the 6b98a22 build's `cohort xl-fdr` on the 17b5b28 tables with each variant's PIN under the
pre-set criteria (`criteria` in the JSON). The ef9b24f release build, through
`rescore_seeds.py`, gave the same V1 numbers on all 15 runs and all three draws
(`rule_build_check`). `added.py` gives the split by pair kind (`pair_kind_split`) and the CSMs
V1 adds and drops against V0 (`added_dropped`) from the joined tables of the two arms; the
recorded numbers are its output on the ENSseed and `rule_build_check` tables. V2 (8 of the 20
columns) is recorded, not reproducible from the repository: no andes build trains on that
subset, and the harness that removed the other 12 columns from the PIN is not published.

## TMT match between runs (commands, not a tested script)

PXD014750 hrMS2 (six files, TMT11 impurity sheet, human + yeast + entrapment database); the two runs
differ by one flag, and the truth evaluation reads `run.tmt.parquet` as described in [Methods](methods.md#method-notes).

```bash
andes --spectrum f1.mzML ... --spectrum f6.mzML --database hy_entrap.fasta \
      --fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)" \
      --protocol TMT --rescore --psm-fdr 0.01 --tmt tmt11 --tmt-level 2 --tmt-correction lot.txt \
      --threads 16 --output-tsv run.tsv [--mbr]
```

## TMT knockout (commands, not a tested script)

PXD017803 `Fig2_m23142_hrMS2.raw` and `Fig2_m23145_SPSms3.raw`, reviewed yeast proteins,
Carbamidomethyl C and TMTpro (304.20715) on K and the peptide N-terminus fixed, plus Oxidation M
variable; the measured runs read mzML (both files of each acquisition in one process, 16
threads). `tmtpro16.txt` is the default TMTpro 16-plex correction matrix of OpenMS IsobaricAnalyzer
(`tmt16plex:correction_matrix`), not a sheet of the kit lot of this study:

```bash
cat > tmtpro16.txt <<'END'
126:NA/NA/NA/NA/0.31/9.09/0.02/0.32
127N:NA/NA/NA/0.78/NA/9.41/NA/0.33
127C:NA/NA/0.93/NA/0.35/8.63/0.01/0.27
128N:NA/0.00/0.82/0.65/NA/8.13/NA/0.26
128C:0.00/NA/1.47/NA/0.34/6.91/0.00/0.15
129N:0.00/0.00/1.46/1.28/NA/6.86/NA/0.15
129C:0.13/NA/2.59/NA/0.32/6.07/0.1/0.09
130N:0.13/0.00/2.41/0.27/NA/5.58/NA/0.10
130C:0.04/NA/3.10/NA/0.42/4.82/0.02/0.06
131N:0.03/0.00/2.78/0.63/NA/4.57/NA/0.12
131C:0.08/NA/3.90/NA/0.47/3.57/0.00/0.04
132N:0.15/0.01/3.58/0.72/NA/1.80/NA/0.00
132C:0.11/NA/4.55/NA/0.43/1.86/0.00/0.00
133N:0.07/0.01/3.14/0.73/NA/3.40/NA/0.03
133C:0.22/NA/4.96/NA/0.34/1.03/0.00/NA
134N:0.30/0.03/5.49/0.62/NA/1.14/NA/NA
END
```

```bash
andes --spectrum Fig2_m23142_hrMS2.raw  --database yeast.fasta \
      --fixed-mods "Carbamidomethyl (C), TMTpro (K), TMTpro (N-term)" --variable-mods "Oxidation (M)" \
      --precursor-tol 20ppm --protocol TMT --rescore --psm-fdr 0.01 \
      --tmt tmt16 --tmt-level 2 --tmt-correction tmtpro16.txt --output-tsv hr.tsv
andes --spectrum Fig2_m23145_SPSms3.raw --database yeast.fasta \
      --fixed-mods "Carbamidomethyl (C), TMTpro (K), TMTpro (N-term)" --variable-mods "Oxidation (M)" \
      --precursor-tol 20ppm --protocol TMT --rescore --psm-fdr 0.01 \
      --tmt tmt16 --tmt-level 3 --tmt-correction tmtpro16.txt --output-tsv sps.tsv
```

The unmixed hrMS2 values (`22c5b612`, 2026-12-30) use both hrMS2 files, predicted spectra and five decoy
seeds. The measured and the `unmix_` channels of one `hr.tmt.parquet` give the values without and with
unmixing.

```bash
for seed in 42 1 2 3 4; do
  andes --spectrum Fig2_m23141_hrMS2.mzML --spectrum Fig2_m23142_hrMS2.mzML --database yeast.fasta \
        --fixed-mods "Carbamidomethyl (C), TMTpro (K), TMTpro (N-term)" --variable-mods "Oxidation (M)" \
        --precursor-tol 20ppm --protocol TMT --rescore --predict rt,ms2 --psm-fdr 0.01 \
        --tmt tmt16 --tmt-level 2 --tmt-correction tmtpro16.txt --tmt-unmix on \
        --decoy-seed $seed --threads 16 --output-tsv seed$seed/hr.tsv
done
```

Channel layout and scoring are in [Methods](methods.md#method-notes).
