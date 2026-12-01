#!/usr/bin/env python3
"""Score Sage's open search against the open-search benchmark truth sets.

Sage's open search is a wide precursor tolerance in Da; the mass offset of a PSM
is `expmass - isotope_error - calcmass` (observed - peptide) and Sage does not
localise it to a residue. The q-value used here is Sage's own spectrum-level
q-value (`spectrum_q`), not Percolator.

Run Sage with `isotope_errors: [0, 0]`: in a window this wide the isotope
candidates overlap the modification candidates, and a reported isotope label is
not a monoisotopic correction. The isotope-shifted offsets that remain are
counted as a truth-based diagnostic in the report.

    # truth_by_scan.json comes from
    # `analyze_substitution.py --truth-json truth_by_scan.json`
    analyze_sage.py substitution --sage results.sage.tsv \
        --truth truth_by_scan.json --plain plain.fasta --mutated modified.fasta \
        --out sage_substitution.json
"""
import argparse
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import classify_andes as C  # noqa: E402

ISOTOPE = 1.00335483507
ISOTOPE_TOL_DA = 0.05
BRACKETED = re.compile(r"\[[^\]]*\]")


def isotope_mismatch(delta, truth):
    """Which isotope step explains a missed offset (a truth-based diagnostic).

    Sage has no monoisotopic precursor correction, so a PSM whose recorded precursor
    is the M+1 or M+2 peak reports that neutron as part of its mass offset.
    """
    diff = delta - truth
    for step, name in ((1, "plus1"), (-1, "minus1"), (2, "plus2"), (-2, "minus2")):
        if abs(diff - step * ISOTOPE) <= ISOTOPE_TOL_DA:
            return name
    return "other"


def sage_bare(cell):
    """Bare sequence of a Sage peptide cell (`NC[+57.02146]HK`, `[+42]-PEPTIDEK`)."""
    core = BRACKETED.sub("", cell)
    return "".join(c for c in core if "A" <= c <= "Z")


def read_sage(path, q, tol_scan=True):
    """Target PSMs at rank 1 with `spectrum_q <= q` as dicts with an offset."""
    out = []
    seen_scan = set()
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            try:
                if int(f[idx["label"]]) != 1 or int(f[idx["rank"]]) != 1:
                    continue
                value = float(f[idx["spectrum_q"]])
            except ValueError:
                continue
            if value > q:
                continue
            scan = scan_of(f[idx["scannr"]])
            if tol_scan and scan in seen_scan:
                continue
            seen_scan.add(scan)
            out.append(
                {
                    "scan": scan,
                    "peptide": f[idx["peptide"]],
                    "bare": sage_bare(f[idx["peptide"]]),
                    "proteins": f[idx["proteins"]],
                    "delta": float(f[idx["expmass"]])
                    - float(f[idx["isotope_error"]])
                    - float(f[idx["calcmass"]]),
                    "q": value,
                }
            )
    return out


def scan_of(spec_id):
    m = re.search(r"scan=(\d+)", spec_id)
    if m:
        return m.group(1)
    m = re.search(r"(\d+)$", spec_id)
    return m.group(1) if m else spec_id


def substitution(a):
    plain = C.read_fasta(a.plain)
    mutated = C.read_fasta(a.mutated)
    truth = json.load(open(a.truth))
    truth_peps = {t["mutant"] for t in truth.values()}
    rows = read_sage(a.sage, a.q)

    counts = {"containing": 0, "free": 0, "other": 0}
    type1 = {"containing": 0, "free": 0}
    type2 = {"containing": 0, "free": 0}
    recovered_peptide = recovered = 0
    isotope = {"plus1": 0, "minus1": 0, "plus2": 0, "minus2": 0, "other": 0}
    errors = []
    recovered_rows = []
    for r in rows:
        accs = [x for x in r["proteins"].split(";") if x]
        kind = C.classify(plain, mutated, r["bare"], accs)
        counts[kind or "other"] += 1
        t = truth.get(r["scan"])
        if kind in type1:
            if t is not None and t["mutant"] == r["bare"]:
                type1[kind] += 1
            elif r["bare"] in truth_peps:
                type2[kind] += 1
        if t is None or t["mutant"] != r["bare"]:
            continue
        recovered_peptide += 1
        err = abs(r["delta"] - t["delta"])
        if err > a.tol:
            isotope[isotope_mismatch(r["delta"], t["delta"])] += 1
            continue
        recovered += 1
        errors.append(err)
        recovered_rows.append(
            {"scan": r["scan"], "delta": r["delta"], "truth": t["delta"]}
        )

    return {
        "tool": "Sage",
        "q": a.q,
        "q_source": "Sage spectrum_q",
        "psms": len(rows),
        **counts,
        "type1": type1,
        "type2": type2,
        "type1_fraction_containing": (
            type1["containing"] / counts["containing"] if counts["containing"] else 0.0
        ),
        "precision_containing": (
            (type1["containing"] + type2["containing"]) / counts["containing"]
            if counts["containing"]
            else 0.0
        ),
        "truth_cases": len(truth),
        "recovered_peptide": recovered_peptide,
        "recovered_offset": recovered,
        "recovered_offset_rate": recovered / len(truth) if truth else 0.0,
        "isotope_mismatch": isotope,
        "recovered_if_isotope_corrected": recovered
        + isotope["plus1"]
        + isotope["minus1"]
        + isotope["plus2"]
        + isotope["minus2"],
        "localized_called": 0,
        "localized_correct": 0,
        "localized_accuracy": None,
        "offset_abs_error_median": statistics.median(errors) if errors else 0.0,
        "rows": recovered_rows[:100],
    }


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)

    s = sub.add_parser("substitution")
    s.add_argument("--sage", required=True)
    s.add_argument("--truth", required=True)
    s.add_argument("--plain", required=True)
    s.add_argument("--mutated", required=True)
    s.add_argument("--q", type=float, default=0.01)
    s.add_argument("--tol", type=float, default=0.02)
    s.add_argument("--out", required=True)

    a = ap.parse_args()
    report = substitution(a)
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=1))


if __name__ == "__main__":
    main()
