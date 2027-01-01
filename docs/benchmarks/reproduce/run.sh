#!/usr/bin/env bash
# Run the benchmarks and print the results table.
#
#   ./run.sh <data-dir> [dataset ...]      # astral tmt ups1  (default: all three)
#
# Needs: an `andes` binary on PATH (or $ANDES), Docker for Percolator, python3. No absolute paths,
# nothing specific to our hosts. Every number it prints carries its own provenance line.
set -euo pipefail

DATA_DIR="${1:?usage: run.sh <data-dir> [dataset ...]}"; shift || true
SETS=("$@"); [ ${#SETS[@]} -eq 0 ] && SETS=(astral tmt ups1)
ANDES="${ANDES:-andes}"; THREADS="${THREADS:-8}"
# Native .raw needs the .NET 8 runtime at search time; point DOTNET_ROOT at it if it is
# not on a system path. Reading .raw directly avoids the conversion step entirely -- see
# the README: a converter version silently cost 30% of identifications on one file.
export DOTNET_ROOT="${DOTNET_ROOT:-$HOME/.dotnet}"
DB="$DATA_DIR/databases"; OUT="$DATA_DIR/results"; mkdir -p "$OUT"
PIMG=quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

command -v "$ANDES" >/dev/null || { echo "andes not found (set \$ANDES)" >&2; exit 1; }
command -v docker  >/dev/null || { echo "docker not found (needed for Percolator)" >&2; exit 1; }

echo "provenance: andes $("$ANDES" --version 2>&1 | head -1) | $(uname -srm) | ${THREADS} threads | $(date -u +%FT%TZ)"
printf '\n%-8s %10s %12s %14s %12s %16s\n' dataset wall "PSMs@q0.01" "entrap hits" "I/L rescued" "protein groups"

# `ls a.raw b.mzML` SORTS its operands, so a combined glob returns the .mzML first and the
# "prefer native" intent is lost. Pick the extensions in order instead.
pick_spectra() {  # $1 = dataset dir
  local ext f
  for ext in raw mzML mzml; do
    f=$(ls "$1"/*."$ext" 2>/dev/null | head -1) || true
    [ -n "${f:-}" ] && [ -s "$f" ] && { printf '%s' "$f"; return; }
  done
  return 0   # not-found is normal; `set -e` must not abort the assignment below
}

for ds in "${SETS[@]}"; do
  mods=()
  case "$ds" in
    astral) spec=$(pick_spectra "$DATA_DIR/astral")   # .raw first: no conversion
            fa="$DB/hye.fasta";          extra=(--precursor-tol 10ppm --enzyme trypsin) ;;
    tmt)    spec=$(pick_spectra "$DATA_DIR/tmt")
            fa="$DB/tmt_db.fasta";       mods=(--fixed-mods "Carbamidomethyl (C), TMT6plex (K), TMT6plex (N-term)"); extra=("${mods[@]}" --max-mods 2) ;;
    ups1)   spec=$(pick_spectra "$DATA_DIR/ups1")
            fa="$DB/yeast_entrap.fasta"; extra=() ;;
    *) echo "unknown dataset '$ds'" >&2; exit 1 ;;
  esac
  [ -n "${spec:-}" ] && [ -s "$spec" ] || { echo "$ds: no spectrum file - run fetch_spectra.sh" >&2; continue; }
  [ -s "$fa" ] || { echo "$ds: no database - run build_databases.sh" >&2; continue; }

  s=$(date +%s)
  "$ANDES" --spectrum "$spec" --database "$fa" ${extra[@]+"${extra[@]}"} \
           --threads "$THREADS" --output-pin "$OUT/$ds.pin" > "$OUT/$ds.log" 2>&1
  e=$(date +%s)
  docker run --rm -v "$OUT":/r $PIMG percolator --seed 42 -Y --only-psms=false \
    --results-psms "/r/$ds.t.psms" --decoy-results-psms "/r/$ds.d.psms" "/r/$ds.pin" \
    > "$OUT/$ds.perc.log" 2>&1
  # Entrapment = every protein ENTRAP_ and the I/L-folded peptide in no sample protein
  # (../entrap_common.py, shared with build_databases.sh and the glyco evaluators).
  read -r n ent res < <(python3 "$HERE/../entrap_common.py" count "$OUT/$ds.t.psms" "$fa" 0.01)
  groups=""
  if "$ANDES" inference --psms "$OUT/$ds.t.psms" --decoy-psms "$OUT/$ds.d.psms" --database "$fa" \
           ${mods[@]+"${mods[@]}"} --protein-fdr 0.01 -o "$OUT/$ds" > "$OUT/$ds.inference.log" 2>&1; then
    groups=$(sed -nE 's/.*[ :]([0-9]+) at q<=0\.01.*/\1/p' "$OUT/$ds.inference.log" | tail -1)
  else
    echo "$ds: protein inference failed, see $OUT/$ds.inference.log" >&2
  fi
  printf '%-8s %9ss %12s %14s %12s %16s\n' "$ds" "$((e-s))" "$n" "$ent" "$res" "${groups:-?}"
done

cat <<'NOTE'

Reading these numbers
  * PSMs@q0.01 is Percolator's claim. It is comparable across engines run through this
    same protocol; it is NOT a measured error rate.
  * A true FDP needs an entrapment database and its own scaling factor:
        FDP = (entrap hits / total) x (1 + T/E)
    build_databases.sh prints T/E for YOUR build. Never assume 1:1 (factor 2) -- doing so
    has understated the true error in this project twice.
  * "protein groups" is the count at 1% protein FDR after `andes inference` on the same
    Percolator results; compare tools on proteins only at this level.
  * An entrapment hit is a PSM whose proteins are ALL ENTRAP_ and whose I/L-folded
    peptide occurs in no sample protein. "I/L rescued" PSMs map only to ENTRAP_ proteins,
    but their I/L-folded peptide occurs in a sample protein (I and L are isobaric), so
    they count as target, not as hits.
  * Only ups1 has an entrapment component here, so only it yields a true FDP.
  * Wall times compare only within one host and one session. Counts are portable.
NOTE
