#!/bin/bash
# diann_ref.sh <stage>: DIA-NN 2.5.0 reference on the two HYE studies with ProteoBench-like settings.
#   convert (array 1-12: PB7 6 runs, held-out 6 runs), diann (array 1-2: pb7, ho)
set -uo pipefail
STAGE=$1
ROOT=/hps/nobackup/juan/pride/reanalysis
R=$ROOT/quantms-work/andes/2026-11-30_11_test_dia-ion-quant/runs
SIF=$ROOT/singularity
M7=$ROOT/quantms-test-datasets/benchmarks/dia/OrbitrapAstral/ProteoBench_Module_7
HO=$ROOT/quantms-test-datasets/benchmarks/dia/OrbitrapAstral/PXD071205
FA=$M7/ProteoBenchFASTA_MixedSpecies_HYE.fasta
P7=(); for c in A B; do for r in 1 2 3; do P7+=(LFQ_Astral_DIA_15min_50ng_Condition_${c}_REP$r); done; done
PH=(); for c in A B; do for r in 1 2 3; do PH+=(LFQ_Astral_DIA_Optimized_TE_15min_50ng_Condition_${c}_REP$r); done; done
case $STAGE in
convert)
  i=$((SLURM_ARRAY_TASK_ID - 1))
  if [ $i -lt 6 ]; then s=${P7[$i]}; raw=$M7/raw/$s.raw; o=$R/diann_pb7/mzml; else s=${PH[$((i-6))]}; raw=$HO/raw/$s.raw; o=$R/diann_ho/mzml; fi
  mkdir -p $o; [ -s $o/$s.mzML ] && { echo "have $s"; exit 0; }
  singularity exec -B /hps $SIF/depot.galaxyproject.org-singularity-thermorawfileparser-2.0.0.dev--h9ee0642_0.img thermorawfileparser -i $raw -b $o/$s.mzML -f 2 > $o/$s.trfp.log 2>&1
  rc=$?; echo "convert $s rc=$rc bytes=$(stat -c %s $o/$s.mzML)"; exit $rc ;;
diann)
  if [ $SLURM_ARRAY_TASK_ID = 1 ]; then o=$R/diann_pb7; L=("${P7[@]}"); else o=$R/diann_ho; L=("${PH[@]}"); fi
  cd $o; F=""; for s in "${L[@]}"; do F="$F --f $o/mzml/$s.mzML"; done
  /usr/bin/time -v -o diann.time singularity exec -B /hps $SIF/ghcr.io-bigbio-diann-2.5.0.img diann $F --fasta $FA --fasta-search --predictor \
    --gen-spec-lib --out-lib $o/lib.parquet --out $o/report.parquet --threads 32 --verbose 1 --qvalue 0.01 --matrices \
    --cut K*,R* --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 --min-pr-charge 1 --max-pr-charge 5 \
    --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M --reanalyse --rt-profiling > diann.log 2>&1
  rc=$?; echo "diann $o rc=$rc"; tail -3 diann.log; grep -E "Elapsed|Maximum" diann.time; exit $rc ;;
esac
