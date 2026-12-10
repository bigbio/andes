"""The long table every tool's cross-link quantities are brought to before scoring.

One row per (precursor, run), TSV or Parquet; a table with a `channel` column has one row per
(precursor, run, channel) instead:

| column | meaning |
|---|---|
| `run` | run name: the stem of the raw file (andes writes the input file stem) |
| `precursor` | the tool's own key of the cross-link precursor (peptide pair, sites, modifications, charge) |
| `residue_pair` | residue-pair key in the andes form (`ACC:pos -- ACC:pos`, see keys.py) |
| `quantity` | the raw (not normalised) MS1 quantity; rows without a value are left out |
| `evidence` | `identified` (an MS2 identification in this run) or `transferred` (measured without one) |
| `quant_q` | optional: the tool's quantification q-value of a transferred row |
| `accepted` | optional: whether the tool reports the value as a quantity (true/false) |
| `site_resolved` | optional: whether the value belongs to `residue_pair` alone (true/false) |
| `alpha_peptide`, `alpha_site`, `beta_peptide`, `beta_site` | optional: bare peptides and 1-based link sites, needed by the peptide-library truth of the false-transfer designs |
| `charge`, `apex_rt_s`, `rt_start_s`, `rt_stop_s` | optional: the precursor's charge, and the apex and bounds of its peak in seconds, which the comparison of two tools on the same peaks needs |
| `channel` | optional: the channel of a labelled reagent family (1 the lightest form, as andes writes it with `--xl "BS3; BS3-d4" --lfq`); null for a label-free row |
| `log2_ratio` | optional, labelled: the tool's log2 ratio of the row's channel over channel 1, on the rows after channel 1. Null on such a row with a positive quantity in both channels (and, with `channel_status`, both `identified`) means the tool withheld that ratio, and the pair is not scored; any other null only means no ratio was taken, and the pair is scored from the quantities. Ratios against another channel are always taken from the quantities |
| `channel_status` | optional, labelled: the tool's status of the channel (`identified`, `match_channel`, `below_detection`, `not_quantifiable`, ...); null for a channel without an identification. Only `identified` is read, to tell a withheld `log2_ratio` from a missing one |

A table with an `accepted` column lists every attempt of the tool, also the features it
measured and then rejected (andes keeps their value in `<base>.xl.features.parquet`). Only the
accepted rows are the tool's quantities, and only they are scored. `read(path, attempts=True)`
keeps the rejected rows too; that view is for diagnosis and is not a result of the tool.

A table with a `site_resolved` column also lists values whose link sites the tool could not
place: link-site isomers of one peptide pair have one mass, and where their peaks are not told
apart one value is their sum. Such a row names a representative residue pair, but its value is
not a quantity of that residue pair (if site A stays at 100 and site B goes from 100 to 900,
the shared value goes from 200 to 1000, a change that is true of neither). Rows that are not
site-resolved are therefore dropped before anything is rolled up, matched or scored.
`read(path, any_site=True)` keeps them under their representative residue pair: a diagnostic
view of the peptide-pair level, not site-specific quantities.
"""
import pandas as pd

from .keys import normalise_key

REQUIRED = ("run", "precursor", "residue_pair", "quantity", "evidence")
ACCEPTED = "accepted"
SITE_RESOLVED = "site_resolved"
CHANNEL = "channel"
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
    key = ["precursor", "run"] + ([CHANNEL] if CHANNEL in df.columns else [])
    dup = df.duplicated(key)
    if dup.any():
        first = df.loc[dup, key].iloc[0].tolist()
        raise ValueError(f"{source}: {int(dup.sum())} duplicate ({', '.join(key)}) rows, e.g. {first}")
    df["residue_pair"] = [normalise_key(k) for k in df["residue_pair"]]
    return df.reset_index(drop=True)


def is_true(column, name, source="table"):
    """A true/false column as booleans; a value that is neither true nor false is an error."""
    text = column.astype(str).str.strip().str.lower()
    known = text.isin(("true", "false", "1", "0"))
    if not known.all():
        raise ValueError(f"{source}: `{name}` must be true or false, found {sorted(set(text[~known]))[:3]}")
    return text.isin(("true", "1"))


def read(path, attempts=False, any_site=False):
    """Read and validate a long table (Parquet when the name ends in .parquet, else TSV).

    Returns the table and the row counts of the reading. With an `accepted` column, the rows the
    tool did not accept are dropped and counted, unless `attempts` asks for every attempt. With
    a `site_resolved` column, the remaining rows that are not site-resolved are dropped and
    counted, unless `any_site` or `attempts` asks for them.
    """
    path = str(path)
    df = pd.read_parquet(path) if path.endswith(".parquet") else pd.read_csv(path, sep="\t")
    df = validate(df, path)
    counts = {"rows_with_quantity": int(len(df))}
    if ACCEPTED in df.columns:
        accepted = is_true(df[ACCEPTED], ACCEPTED, path)
        counts["not_accepted"] = int((~accepted).sum())
        if attempts:
            counts["not_accepted_scored"] = True
        else:
            df = df[accepted].reset_index(drop=True)
    return drop_unresolved(df, counts, attempts or any_site, path), counts


def drop_unresolved(df, counts, keep=False, source="table"):
    """Drop the rows of a table with a `site_resolved` column that are not site-resolved, and
    count them in `counts`: `site_unresolved`, and `residue_pairs_only_unresolved` for the
    residue pairs that only such rows name. `keep` keeps them under the residue pair they name
    and records that they are scored. A table without the column is returned whole."""
    if SITE_RESOLVED in df.columns:
        resolved = is_true(df[SITE_RESOLVED], SITE_RESOLVED, source)
        counts["site_unresolved"] = int((~resolved).sum())
        counts["residue_pairs_only_unresolved"] = int(
            len(set(df.loc[~resolved, "residue_pair"]) - set(df.loc[resolved, "residue_pair"])))
        if keep:
            counts["site_unresolved_scored"] = True
        else:
            df = df[resolved].reset_index(drop=True)
    return df
