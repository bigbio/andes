"""The long table every tool's cross-link quantities are brought to before scoring.

One row per (precursor, run), TSV or Parquet:

| column | meaning |
|---|---|
| `run` | run name: the stem of the raw file (andes writes the input file stem) |
| `precursor` | the tool's own key of the cross-link precursor (peptide pair, sites, modifications, charge) |
| `residue_pair` | residue-pair key in the andes form (`ACC:pos -- ACC:pos`, see keys.py) |
| `quantity` | the raw (not normalised) MS1 quantity; rows without a value are left out |
| `evidence` | `identified` (an MS2 identification in this run) or `transferred` (measured without one) |
| `quant_q` | optional: the tool's quantification q-value of a transferred row |
| `accepted` | optional: whether the tool reports the value as a quantity (true/false) |
| `alpha_peptide`, `alpha_site`, `beta_peptide`, `beta_site` | optional: bare peptides and 1-based link sites, needed by the peptide-library truth of the false-transfer designs |

A table with an `accepted` column lists every attempt of the tool, also the features it
measured and then rejected (andes keeps their value in `<base>.xl.features.parquet`). Only the
accepted rows are the tool's quantities, and only they are scored. `read(path, attempts=True)`
keeps the rejected rows too; that view is for diagnosis and is not a result of the tool.
"""
import pandas as pd

from .keys import normalise_key

REQUIRED = ("run", "precursor", "residue_pair", "quantity", "evidence")
ACCEPTED = "accepted"
EVIDENCE = ("identified", "transferred")


def validate(df, source="table"):
    """Check the contract and return the table with canonical residue-pair keys."""
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"{source}: missing columns {missing}")
    df = df.copy()
    df["quantity"] = pd.to_numeric(df["quantity"], errors="coerce")
    df = df[df["quantity"] > 0]
    bad = sorted(set(df["evidence"]) - set(EVIDENCE))
    if bad:
        raise ValueError(f"{source}: unknown evidence values {bad}")
    dup = df.duplicated(["precursor", "run"])
    if dup.any():
        first = df.loc[dup, ["precursor", "run"]].iloc[0].tolist()
        raise ValueError(f"{source}: {int(dup.sum())} duplicate (precursor, run) rows, e.g. {first}")
    df["residue_pair"] = [normalise_key(k) for k in df["residue_pair"]]
    return df.reset_index(drop=True)


def is_accepted(column, source="table"):
    """The `accepted` column as booleans; a value that is neither true nor false is an error."""
    text = column.astype(str).str.strip().str.lower()
    known = text.isin(("true", "false", "1", "0"))
    if not known.all():
        raise ValueError(f"{source}: `accepted` must be true or false, found {sorted(set(text[~known]))[:3]}")
    return text.isin(("true", "1"))


def read(path, attempts=False):
    """Read and validate a long table (Parquet when the name ends in .parquet, else TSV).

    Returns the table and the row counts of the reading. With an `accepted` column, the rows the
    tool did not accept are dropped and counted, unless `attempts` asks for every attempt.
    """
    path = str(path)
    df = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep="\t")
    df = validate(df, path)
    counts = {"rows_with_quantity": int(len(df))}
    if ACCEPTED in df.columns:
        accepted = is_accepted(df[ACCEPTED], path)
        counts["not_accepted"] = int((~accepted).sum())
        if attempts:
            counts["not_accepted_scored"] = True
        else:
            df = df[accepted].reset_index(drop=True)
    return df, counts
