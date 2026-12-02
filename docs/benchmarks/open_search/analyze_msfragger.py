#!/usr/bin/env python3
"""Score MSFragger's wide-window open search against the substitution truth.

Reads the PIN MSFragger writes (`output_format = pepxml_pin`) and the Percolator PSMs
scored from it. MSFragger's peptide cell is `pre. SEQ{mods}{charge}.post` with bracket
modifications (`C[57.0215]`); the open-search offset is `ExpMass - peptide mass`.

    analyze_msfragger.py --dir OUT --truth truth_by_scan.json \
        --plain plain.fasta --mutated modified.fasta --out report.json
"""
import argparse
import collections
import json
import os
import re
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402
import analyze_substitution as S  # noqa: E402
import classify_andes as C  # noqa: E402

ISOTOPE = 1.00335483507


def cell(peptide):
    """MSFragger's peptide cell in the `pre.SEQ{mods}.post` form the shared parser reads."""
    text = re.sub(r"\d+(?=\.[A-Z-]$)", "", peptide.strip())
    return re.sub(r"\[([^\]]+)\]", lambda m: "+" + m.group(1).lstrip("+"), text)


def scan_of(spec_id, known=None):
    """`<basename>.<scan>.<scan>.<charge>_<rank>`; the basename can carry digits."""
    parts = spec_id.split(".")
    if len(parts) >= 3 and parts[-3].isdigit():
        return parts[-3]
    for n in re.findall(r"\d+", spec_id):
        if known is None or n in known:
            return n
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--plain", required=True)
    ap.add_argument("--mutated", required=True)
    ap.add_argument("--q", type=float, default=0.01)
    ap.add_argument("--tol", type=float, default=0.02)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    truth = json.load(open(a.truth))
    plain = C.read_fasta(a.plain)
    mutated = C.read_fasta(a.mutated)
    pin = {}
    with open(os.path.join(a.dir, "msfragger.pin")) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            pin[f[ix["SpecId"]]] = f

    psms = A.read_percolator(os.path.join(a.dir, "msfragger.psms"))
    ok = {k: v for k, v in psms.items() if v[0] <= a.q}
    kinds = collections.Counter()
    truth_peptides = {t["mutant"] for t in truth.values()}
    type1 = type2 = 0
    same = offset_ok = 0
    isotope = collections.Counter()
    errors = []
    for psm_id, (_q, _pep, prots) in ok.items():
        row = pin.get(psm_id)
        if row is None:
            continue
        bare, mods = A.parse_peptide(cell(row[ix["Peptide"]]))
        mass = sum(S.RES_MASS.get(x, 0.0) for x in bare) + S.H2O + sum(d for _, d in mods)
        delta = float(row[ix["ExpMass"]]) - mass
        accs = [x for p in prots for x in p.split(";") if x]
        kinds[C.classify(plain, mutated, bare, accs) if accs else None] += 1
        scan = scan_of(psm_id, truth)
        t = truth.get(scan)
        if t is not None and t["mutant"] == bare:
            type1 += 1
        elif bare in truth_peptides:
            type2 += 1
        if t is None or t["mutant"] != bare:
            continue
        same += 1
        err = delta - t["delta"]
        if abs(err) <= a.tol:
            offset_ok += 1
            errors.append(abs(err))
            continue
        for k, name in ((1, "+1"), (-1, "-1"), (2, "+2"), (-2, "-2")):
            if abs(err - k * ISOTOPE) <= 0.05:
                isotope[name] += 1
                break
        else:
            isotope["other"] += 1

    report = {
        "psms": len(ok),
        "substitution_containing": kinds["containing"],
        "free": kinds["free"],
        "other": kinds[None],
        "truth_cases": len(truth),
        "same_scan_peptide": same,
        "offset_ok": offset_ok,
        "offset_rate": offset_ok / len(truth),
        "offset_abs_error_median": statistics.median(errors) if errors else 0.0,
        "offset_misses": dict(isotope),
        "type1": type1,
        "type2": type2,
        "precision_containing": (
            (type1 + type2) / kinds["containing"] if kinds["containing"] else 0.0
        ),
    }
    json.dump(report, open(a.out, "w"), indent=1)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
