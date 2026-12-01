#!/usr/bin/env bash
# MSFragger arm of the open-search substitution benchmark.
#
#   MSFRAGGER_JAR=/path/MSFragger-4.4.1.jar ./run_msfragger_bench.sh <data-dir> [mzML]
#
# Needs a Java 11+ runtime (Java on PATH, or JAVA_CONTAINER=<image> to run inside one) and
# Docker for Percolator. MSFragger is academic-licensed and is not redistributed here.
#
# The paper's design with open search: the substituted database and a -150..150 Da precursor
# window, carbamidomethyl-C fixed, no variable modifications, fragment 20 ppm, trypsin with
# one missed cleavage, `localize_delta_mass = 1` (the localization-aware mode). Reverse decoys
# are appended because MSFragger's PIN holds targets only. The PIN is scored by Percolator
# 3.7.1 seed 42, the same engine and seed used for the andes cross-check.
set -euo pipefail

DATA="${1:?usage: MSFRAGGER_JAR=<jar> run_msfragger_bench.sh <data-dir> [mzML]}"
JAR="${MSFRAGGER_JAR:?set MSFRAGGER_JAR to the licensed MSFragger jar}"
FILE="${2:-$DATA/PXD001468/b1906_293T_proteinID_01A_QE3_122212.mzML}"
MUT="$DATA/PXD001468/UP000005640_9606_modified.fasta"
PLAIN="$DATA/PXD001468/UP000005640_9606.fasta"
OUT="${OUT:-$DATA/results-msfragger}"
THREADS="${THREADS:-112}"
JAVA="${JAVA:-java}"
JAVA_CONTAINER="${JAVA_CONTAINER:-}"
PIMG=quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mkdir -p "$OUT/db" "$OUT/input"
cp "$MUT" "$OUT/db/modified.fasta"
cp "$FILE" "$OUT/input/"

python3 -I - "$OUT/db/modified.fasta" "$OUT/db/modified_rev.fasta" <<'PY'
import sys

src, out = sys.argv[1], sys.argv[2]
entries, name, buf = [], None, []
for line in open(src):
    if line.startswith(">"):
        if name:
            entries.append((name, "".join(buf)))
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name:
    entries.append((name, "".join(buf)))
with open(out, "w") as w:
    for n, s in entries:
        w.write(f">{n}\n{s}\n")
    for n, s in entries:
        w.write(f">rev_{n}\n{s[::-1]}\n")
PY

if [ -n "$JAVA_CONTAINER" ]; then
  DB_PATH=/work/db/modified_rev.fasta
  OUT_PATH=/work
else
  DB_PATH="$OUT/db/modified_rev.fasta"
  OUT_PATH="$OUT"
fi

cat > "$OUT/msfragger.params" <<PARAMS
database_name = $DB_PATH
num_threads = $THREADS
precursor_mass_lower = -150
precursor_mass_upper = 150
precursor_mass_units = 0
precursor_true_tolerance = 20
precursor_true_units = 1
fragment_mass_tolerance = 20
fragment_mass_units = 1
calibrate_mass = 0
precursor_mass_mode = selected
isotope_error = 0/1/2
localize_delta_mass = 1
search_enzyme_cut_1 = KR
search_enzyme_nocut_1 =
search_enzyme_sense_1 = C
allowed_missed_cleavage_1 = 1
num_enzyme_termini = 2
digest_min_length = 6
digest_max_length = 50
max_variable_mods_per_peptide = 0
add_C_cysteine = 57.021464
decoy_prefix = rev_
output_format = pepxml_pin
output_report_topN = 1
output_location = $OUT_PATH
PARAMS

if [ -n "$JAVA_CONTAINER" ]; then
  docker run --rm --entrypoint bash \
    -v "$(dirname "$JAR")":/msf:ro -v "$OUT":/work \
    "$JAVA_CONTAINER" -lc \
    "cd /work && java -jar /msf/$(basename "$JAR") /work/msfragger.params /work/input/$(basename "$FILE")" \
    > "$OUT/msfragger.log" 2>&1
else
  (cd "$OUT" && "$JAVA" -jar "$JAR" "$OUT/msfragger.params" "$OUT/input/$(basename "$FILE")") \
    > "$OUT/msfragger.log" 2>&1
fi

stem="$(basename "${FILE%.*}")"
pin="$OUT/input/$stem.pin"
[ -f "$pin" ] || pin="$OUT/$stem.pin"
cp "$pin" "$OUT/msfragger.pin"
mkdir -p "$OUT/perc"
cp "$OUT/msfragger.pin" "$OUT/perc/msfragger.pin"
docker run --rm -v "$OUT/perc":/r "$PIMG" percolator --seed 42 -Y --only-psms=false \
  --results-psms /r/msfragger.psms --decoy-results-psms /r/msfragger.dpsms \
  /r/msfragger.pin > "$OUT/perc/msfragger.percolator.log" 2>&1
cp "$OUT/perc/msfragger.psms" "$OUT/msfragger.psms"

python3 -I "$HERE/analyze_msfragger.py" --dir "$OUT" \
  --truth "${TRUTH:-$OUT/truth_by_scan.json}" --plain "$PLAIN" --mutated "$MUT" \
  --out "$OUT/report.json"
