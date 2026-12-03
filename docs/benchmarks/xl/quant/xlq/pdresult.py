"""Read the label-free cross-link quantities of Proteome Discoverer results with MS Annika and
apQuant (`.pdResult`, an SQLite file per run), as PXD029252 publishes them for its loading
series.

Each file holds one run processed on its own: MS Annika's cross-links with their confidence
(`Crosslinks.Confidence`, 3 = High, its 1 % FDR level) and target or decoy class, and the apQuant
features of their matches (`CSMAqFeatures`, linked by `CrosslinksCSMAqFeatures`). A row of the
long table (xlq/table.py) is one apQuant feature of a target cross-link at High confidence with
a positive area: its precursor is the two peptides, their link positions, the modifications
and the charge, and its residue pair the protein positions of the two linked residues in the
dataset's FASTA. The apex and bounds of the feature, which apQuant gives in minutes, are kept
in seconds for `--same-peak`. Every row is identified in its run; nothing is matched between runs. The run
is the file's name without `.pdResult`.
"""
import re
import sqlite3
from contextlib import closing
from pathlib import Path

import pandas as pd

from .keys import pair_key, side

HIGH = 3
SECONDS_PER_MINUTE = 60.0

QUERY = """
SELECT x.SequenceA, x.PositionA, x.SequenceB, x.PositionB, x.Confidence, x.Decoy,
       f.Id, f.charge, f.mz, f.Modification, f.Area, f.PeakApex, f.PeakStart, f.PeakEnd
FROM Crosslinks x
JOIN CrosslinksCSMAqFeatures l ON l.CrosslinksID = x.ID
JOIN CSMAqFeatures f ON f.Id = l.CSMAqFeaturesId
"""


def bare(sequence):
    """The peptide of a cross-link sequence with its linked residue in brackets (`AB[K]CD`)."""
    return re.sub(r"[^A-Z]", "", sequence)


def read_file(path, proteins):
    """Rows and counts of one `.pdResult` file."""
    run = Path(path).name.removesuffix(".pdResult")
    with closing(sqlite3.connect(f"file:{Path(path).resolve()}?mode=ro", uri=True)) as db:
        found = db.execute(QUERY).fetchall()
    rows, counts = [], {"features": len(found), "decoy": 0, "not_high": 0, "zero_area": 0, "unmapped": 0}
    for seq_a, pos_a, seq_b, pos_b, confidence, decoy, feature, charge, mz, mods, area, apex, start, end in found:
        if decoy:
            counts["decoy"] += 1
            continue
        if confidence != HIGH:
            counts["not_high"] += 1
            continue
        if not area or area <= 0:
            counts["zero_area"] += 1
            continue
        a, b = bare(seq_a), bare(seq_b)
        a_side, b_side = side(proteins, a, int(pos_a) - 1), side(proteins, b, int(pos_b) - 1)
        if not a_side or not b_side:
            counts["unmapped"] += 1
            continue
        rows.append({
            "run": run,
            "feature": feature,
            "precursor": f"{a}@{pos_a}|{b}@{pos_b}|{mods or ''}/{charge}",
            "residue_pair": pair_key(a_side, b_side),
            "quantity": float(area),
            "evidence": "identified",
            "alpha_peptide": a, "alpha_site": int(pos_a),
            "beta_peptide": b, "beta_site": int(pos_b),
            "charge": int(charge),
            "mono_mz": float(mz),
            "apex_rt_s": SECONDS_PER_MINUTE * apex,
            "rt_start_s": SECONDS_PER_MINUTE * start,
            "rt_stop_s": SECONDS_PER_MINUTE * end,
        })
    return rows, counts


def read_results(directory, proteins):
    """The long table of every `.pdResult` file of `directory`, and the counts of what was left
    out: decoys, cross-links below High confidence, features without an area, and peptides the
    FASTA does not hold.

    A feature linked to more than one cross-link is kept once when they all name the same two
    peptides and link sites, in either order (`feature_of_two_cross_links` counts the rows left
    out). When they name different ones, its area cannot be given to one residue pair, and every
    row of the feature is left out (`feature_of_conflicting_cross_links`). Of the features of one
    precursor in a run, the largest is kept (`smaller_feature_of_a_precursor`)."""
    files = sorted(Path(directory).glob("*.pdResult"))
    if not files:
        raise ValueError(f"{directory}: no .pdResult file")
    rows, counts = [], {"files": len(files)}
    for path in files:
        r, c = read_file(path, proteins)
        rows.extend(r)
        for k, v in c.items():
            counts[k] = counts.get(k, 0) + v
    df = pd.DataFrame(rows)
    if df.empty:
        raise ValueError(f"{directory}: no target cross-link at High confidence with an area")
    linked = pd.Series(["|".join(sorted((f"{a}@{i}", f"{b}@{j}"))) for a, i, b, j in zip(
        df["alpha_peptide"], df["alpha_site"], df["beta_peptide"], df["beta_site"])], index=df.index)
    conflicting = linked.groupby([df["run"], df["feature"]]).transform("nunique") > 1
    counts["feature_of_conflicting_cross_links"] = int(conflicting.sum())
    df = df[~conflicting]
    n = len(df)
    df = df.drop_duplicates(["run", "feature"])
    counts["feature_of_two_cross_links"] = n - len(df)
    n = len(df)
    df = (df.sort_values("quantity", ascending=False, kind="stable")
            .drop_duplicates(["run", "precursor"]).drop(columns="feature").reset_index(drop=True))
    counts["smaller_feature_of_a_precursor"] = n - len(df)
    counts["rows"] = int(len(df))
    counts["residue_pairs"] = int(df["residue_pair"].nunique())
    return df, counts
