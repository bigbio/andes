#!/usr/bin/env python3
"""Shared readers for the open-search benchmark evaluators.

`analyze_substitution.py` and `classify_andes.py` import these to read the andes
PIN and Percolator outputs, take a PSM's modification mass, and parse peptide
cells. An open-search PIN carries `DeltaMass` and `OpenSite`; a narrow PIN does
not, and `pin_delta` falls back to `ExpMass - isotope - CalcMass`.
"""
import collections

RESIDUES = set("ACDEFGHIKLMNPQRSTVWYUO")
# andes' `model::mass::ISOTOPE` (C13 - C), used to turn a reported offset in the
# PIN's `isotope_error` into a neutral-mass correction.
ISOTOPE_DA = 1.00335483507

def parse_peptide(cell):
    """`pre.SEQ{+delta}.post` -> (bare sequence, [(0-based pos, delta), ...]).

    The flanking residues are single characters, so strip them positionally: a
    split on `.` would also cut a mod delta such as `+15.99491` in two.
    """
    middle = cell[2:-2] if len(cell) > 4 and cell[1] == "." and cell[-2] == "." else cell
    seq = []
    mods = []
    i = 0
    while i < len(middle):
        c = middle[i]
        if c not in RESIDUES:
            i += 1
            continue
        seq.append(c)
        i += 1
        while i < len(middle) and middle[i] in "+-0123456789.":
            j = i + 1 if middle[i] in "+-" else i
            while j < len(middle) and (middle[j].isdigit() or middle[j] == "."):
                j += 1
            if j == i + 1 and middle[i] in "+-":
                break
            mods.append((len(seq) - 1, float(middle[i:j])))
            i = j
    return "".join(seq), mods


def read_pin(path):
    """SpecId -> list of rows (the PIN holds the top-N rows per scan)."""
    rows = collections.defaultdict(list)
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            rows[f[idx["SpecId"]]].append(
                {
                    "peptide": f[idx["Peptide"]],
                    "calc": float(f[idx["CalcMass"]]),
                    "exp": float(f[idx["ExpMass"]]),
                    "iso": int(f[idx["isotope_error"]]),
                    "mass": float(f[idx["DeltaMass"]]) if "DeltaMass" in idx else None,
                    "open_site": int(f[idx["OpenSite"]]) if "OpenSite" in idx else 0,
                }
            )
    return rows


def read_percolator(path):
    """PSMId -> (q-value, peptide, protein cells)."""
    out = {}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_q = header.index("q-value")
        i_p = header.index("peptide")
        i_prot = header.index("proteinIds")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= i_p:
                continue
            try:
                q = float(f[i_q])
            except ValueError:
                continue
            out[f[0]] = (q, f[i_p], f[i_prot:])
    return out


def pin_delta(row):
    """Modification mass of one PIN row, preferring the reported DeltaMass."""
    if row.get("mass") is not None:
        return row["mass"]
    return row["exp"] - row["iso"] * ISOTOPE_DA - row["calc"]


def pick(pin_rows, spec_id, peptide):
    for r in pin_rows.get(spec_id, []):
        if r["peptide"] == peptide:
            return r
    return None
