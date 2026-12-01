#!/usr/bin/env python3
"""Tests for ../open_search/analyze_sage.py: target/rank/q filters, the offset, and the
Sage peptide cell.

Standard library only:  python3 -I docs/benchmarks/tests/test_analyze_sage.py
"""
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "open_search"))
import analyze_sage as S  # noqa: E402

HEADER = [
    "psm_id", "peptide", "proteins", "scannr", "rank", "label",
    "expmass", "calcmass", "isotope_error", "spectrum_q",
]


def tsv(lines):
    fh = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
    fh.write("\t".join(HEADER) + "\n")
    for line in lines:
        fh.write("\t".join(str(x) for x in line) + "\n")
    fh.close()
    return fh.name


def check(cond, msg):
    if not cond:
        raise SystemExit(f"FAIL: {msg}")


def main():
    check(S.sage_bare("NC[+57.02146]HKGSFK") == "NCHKGSFK", "bracketed mod is stripped")
    check(S.sage_bare("[+42]-PEPTIDEK") == "PEPTIDEK", "N-terminal mod is stripped")
    check(
        S.scan_of("controllerType=0 controllerNumber=1 scan=47520") == "47520",
        "scan number is extracted from the spectrum id",
    )
    check(S.scan_of("scan=7_7_1") == "7", "a bare scan id is accepted")

    path = tsv(
        [
            ["t1", "PEPTIDEK", "sp|P1|X", "scan=1", 1, 1, 1000.0, 984.0051, 0.0, 0.001],
            ["d1", "PEPTIDEK", "rev_sp|P1|X", "scan=1", 1, -1, 1000.0, 984.0051, 0.0, 0.001],
            ["t2", "PEPTIDEK", "sp|P1|X", "scan=1", 2, 1, 1000.0, 984.0051, 0.0, 0.001],
            ["t3", "PEPTIDEK", "sp|P1|X", "scan=1", 1, 1, 1000.0, 984.0051, 0.0, 0.05],
            ["t4", "[+42]-PEPTIDEK", "sp|P2|Y", "scan=2", 1, 1, 1026.0, 984.0051, 1.00335, 0.01],
        ]
    )
    rows = S.read_sage(path, 0.01)
    os.unlink(path)

    check(len(rows) == 2, f"one row per accepted target scan, got {len(rows)}")
    first, second = rows
    check(first["scan"] == "1" and first["bare"] == "PEPTIDEK", first)
    check(abs(first["delta"] - 15.9949) < 1e-6, f"offset {first['delta']}")
    check(second["scan"] == "2" and second["bare"] == "PEPTIDEK", second)
    check(abs(second["delta"] - (1026.0 - 1.00335 - 984.0051)) < 1e-6, second["delta"])

    print("ok")


if __name__ == "__main__":
    main()
