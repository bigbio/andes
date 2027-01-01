#!/usr/bin/env bash
set -euo pipefail

usage="usage: run_proteobench.sh <qe|astral> <database.fasta> <run.mzML ...>"
MODULE="${1:?$usage}"
shift
case "$MODULE" in
  qe | astral) ;;
  *) echo "$usage" >&2; exit 1 ;;
esac
FASTA="${1:?missing database fasta}"
shift
[ $# -ge 1 ] || { echo "$usage" >&2; exit 1; }
ANDES="${ANDES:-andes}"
THREADS="${THREADS:-8}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
command -v "$ANDES" >/dev/null || { echo "andes not found (set \$ANDES)" >&2; exit 1; }
command -v python3 >/dev/null || { echo "python3 not found" >&2; exit 1; }
echo "provenance: andes $("$ANDES" --version 2>&1 | head -1) | $(uname -srm) | ${THREADS} threads | $(date -u +%FT%TZ)"
mkdir -p q
PSMS=()
PINS=()
for spec in "$@"; do
  R="$(basename "$spec")"
  R="${R%.*}"
  "$ANDES" --spectrum "$spec" --database "$FASTA" --rescore --output-pin "$R.pin" --quant-dir q/ --threads "$THREADS"
  PINS+=("$R.pin")
  PSMS+=(--psms "$R=$R.percolator.target.psms.txt" --decoy-psms "$R=$R.percolator.decoy.psms.txt")
done
"$ANDES" quant library --quant-dir q/ "${PSMS[@]}"
for spec in "$@"; do
  R="$(basename "$spec")"
  R="${R%.*}"
  "$ANDES" quant extract --quant-dir q/ --run "$R"
done
"$ANDES" quant finalize --quant-dir q/ -o pb
"$ANDES" quant finalize --quant-dir q/ -o pb05 --quant-fdr 0.05
{ cat "${PINS[0]}"; for pin in "${PINS[@]:1}"; do tail -n +2 "$pin"; done; } > all.pin
mkdir -p spill
"$ANDES" rescore --temp-dir spill/ --seed 42 -Y --results-psms all.t.psms --decoy-results-psms all.d.psms all.pin
"$ANDES" inference --psms all.t.psms --decoy-psms all.d.psms --database "$FASTA" --protein-fdr 0.01 -o groups
python3 "$HERE/../proteobench/andes_to_proteobench.py" --protein-groups groups.pg.parquet --mbr pb.mbr.parquet --quant-dir q/ \
      --module "$MODULE" --column quantity_normalized -o custom_input.tsv
