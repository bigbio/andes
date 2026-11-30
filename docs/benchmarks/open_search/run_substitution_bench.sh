#!/usr/bin/env bash
# Simulated-substitution benchmark, following Yu et al., Nat. Commun. 2020
# ("Identification of modified peptides using localization-aware open search").
#
#   ./run_substitution_bench.sh <data-dir> [mzML]
#
# The paper builds a "modified" database by introducing random amino-acid
# substitutions and searches the UNMODIFIED spectra against it with open search:
# the mass offset is then the substitution's mass difference, and the
# substituted residue is the ground truth for localization.
#
# The PXD001468 download in the benchmark data directory already carries such a
# database (`UP000005640_9606_modified.fasta`, 58,015 substitutions over 8,832
# proteins), so this script only reproduces the search and the evaluation:
#
#   reference  narrow search of the spectra against the plain human database
#              (the paper's variable mods: M oxidation, protein N-term acetyl;
#              C carbamidomethyl fixed). Its PSMs are the truth peptides.
#   open       open search of the same spectra against the substituted database
#              (fixed mods only), offset window -150..150 Da.
#   sage       optional: Sage's wide-window open search of the same file and
#              substituted database, scored by its own spectrum q-value.
#
# Needs: release `andes` on PATH (or $ANDES), Docker for Percolator, python3.
# Sage is optional: set SAGE=/path/to/sage to add its arm.
set -euo pipefail

DATA="${1:?usage: run_substitution_bench.sh <data-dir> [mzML]}"
FILE="${2:-$DATA/PXD001468/b1906_293T_proteinID_01A_QE3_122212.mzML}"
PLAIN="$DATA/PXD001468/UP000005640_9606.fasta"
MUT="$DATA/PXD001468/UP000005640_9606_modified.fasta"
OUT="${OUT:-$DATA/results-substitution}"
ANDES="${ANDES:-andes}"
THREADS="${THREADS:-112}"
PIMG=quay.io/biocontainers/percolator:3.7.1--h3b5f4bd_2
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mkdir -p "$OUT"

search() {  # $1 = name, $2 = database, rest = extra flags
  local name="$1" db="$2"; shift 2
  echo "search: $name ($db)"
  "$ANDES" --spectrum "$FILE" --database "$db" --threads "$THREADS" \
    --output-pin "$OUT/$name.pin" "$@" > "$OUT/$name.log" 2>&1
  grep -E "Search complete|open search:" "$OUT/$name.log" | sed 's/^/  /'
}

search reference "$PLAIN"
search open "$MUT" --fixed-mods "Carbamidomethyl (C)" --variable-mods "" \
  --open-search --open-search-delta=-150..150

for name in reference open; do
  echo "percolator: $name"
  docker run --rm -v "$OUT":/r "$PIMG" percolator --seed 42 -Y --only-psms=false \
    --results-psms "/r/$name.psms" --decoy-results-psms "/r/$name.dpsms" \
    "/r/$name.pin" > "$OUT/$name.percolator.log" 2>&1
done

python3 -I "$HERE/analyze_substitution.py" \
  --dir "$OUT" --plain "$PLAIN" --mutated "$MUT" \
  --truth-json "$OUT/truth_by_scan.json" --out "$OUT/report.json"

if [ -n "${SAGE:-}" ]; then
  echo "sage: open search"
  python3 -I - "$OUT/sage.config.json" "$MUT" "$FILE" "$OUT" <<'PY'
import json, sys
out, fasta, mzml, odir = sys.argv[1:5]
json.dump(
    {
        "database": {
            "fasta": fasta,
            "enzyme": {
                "missed_cleavages": 1,
                "min_len": 6,
                "max_len": 50,
                "cleave_at": "KR",
                "restrict": "P",
                "c_terminal": True,
            },
            "static_mods": {"C": 57.02146},
            "variable_mods": {},
            "max_variable_mods": 1,
            "generate_decoys": True,
            "decoy_tag": "rev_",
        },
        "precursor_tol": {"da": [-150, 150]},
        "fragment_tol": {"ppm": [-20, 20]},
        "precursor_charge": [2, 3],
        "isotope_errors": [0, 0],
        "min_peaks": 10,
        "max_peaks": 150,
        "report_psms": 1,
        "output_directory": odir,
        "mzml_paths": [mzml],
    },
    open(out, "w"),
    indent=2,
)
PY
  "$SAGE" --disable-telemetry-i-dont-want-to-improve-sage "$OUT/sage.config.json" \
    > "$OUT/sage.log" 2>&1
  python3 -I "$HERE/analyze_sage.py" substitution \
    --sage "$OUT/results.sage.tsv" --truth "$OUT/truth_by_scan.json" \
    --plain "$PLAIN" --mutated "$MUT" --out "$OUT/sage_report.json"
fi
