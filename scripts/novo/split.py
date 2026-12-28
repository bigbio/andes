"""Dataset split for the de novo decoder.

Every dataset gets exactly one role, so no run, and no sample, is shared between training
and evaluation. A dataset that holds any run of a held-out instrument family goes to that
family's holdout whole. The remaining datasets are assigned by a hash of the accession, so
the split needs no seed and does not depend on row order.
"""

import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

RESERVED = frozenset({"PXD008055", "PXD021992", "PXD044701", "PXD023131"})
ACCESSION = re.compile(r"PXD\d{6}")
VENDOR_PREFIXES = ("thermo fisher scientific", "thermo scientific", "thermo")
VALID_BUCKET = 1
HOLDOUT_BUCKET = 0
BUCKETS = 10


def normalise_instrument(name: str) -> str:
    """Case-fold an instrument string, drop the vendor prefix and collapse whitespace."""
    text = " ".join(str(name).lower().split())
    for prefix in VENDOR_PREFIXES:
        if text.startswith(prefix + " "):
            text = text[len(prefix) :].strip()
            break
    return text


ION_TRAP_MS2 = frozenset({"cid", "collision-induced dissociation"})
KNOWN_THERMO = ("orbitrap", "exactive", "exploris", "eclipse", "ascend", "lumos", "fusion", "ltq")


def family(instrument: str, dissociation: str) -> str:
    """Instrument family of one run.

    The run table has no analyser column. The ion-trap-MS2 family comes from the run's
    dissociation method (plain CID, not beam-type CID and not a CID; HCD mix) because the
    same Orbitrap model acquires MS2 in the ion trap or in the Orbitrap.
    """
    name = normalise_instrument(instrument)
    if "astral" in name:
        return "astral"
    if "timstof" in name:
        return "timstof"
    if "tripletof" in name or "zenotof" in name:
        return "sciex tof"
    if "maxis" in name:
        return "bruker maxis"
    if str(dissociation).strip().lower() in ION_TRAP_MS2:
        return "ion-trap-ms2"
    return "orbitrap"


def report_unrecognised(table: pd.DataFrame) -> None:
    """Name on stderr the instruments placed by their dissociation method alone.

    A name that matches no instrument family falls into ``orbitrap`` or ``ion-trap-ms2``.
    """
    names = Counter(
        f"{name} as {fam}"
        for name, fam in zip(table["instrument"].map(normalise_instrument), table["family"])
        if fam in ("orbitrap", "ion-trap-ms2") and not any(known in name for known in KNOWN_THERMO)
    )
    if names:
        listed = ", ".join(f"{name} ({n})" for name, n in sorted(names.items()))
        print(f"split: {sum(names.values())} runs of unrecognised instruments: {listed}", file=sys.stderr)


def reserved_accessions() -> set[str]:
    """Accessions reserved for an onsite benchmark."""
    return set(RESERVED)


def benchmark_accessions(docs_dir: Path) -> set[str]:
    """Every accession named under the benchmark documentation directory."""
    found: set[str] = set()
    for path in Path(docs_dir).rglob("*"):
        if path.is_file():
            try:
                found.update(ACCESSION.findall(path.read_text(errors="ignore")))
            except OSError:
                continue
    return found


def bucket(accession: str) -> int:
    """Stable bucket in [0, BUCKETS) from the accession alone."""
    return int(hashlib.sha256(accession.encode()).hexdigest(), 16) % BUCKETS


def build_split(runs: pd.DataFrame, exclude: set[str], holdout_families: set[str]) -> pd.DataFrame:
    """Assign one role to every dataset in a run table.

    Parameters
    ----------
    runs : DataFrame
        One row per run with ``dataset``, ``run``, ``instrument``, ``dissociation``.
    exclude : set of str
        Accessions that never enter training or evaluation (benchmarks, reserved sets).
    holdout_families : set of str
        Families whose datasets are held out whole.

    Returns
    -------
    DataFrame
        ``dataset, run, family, role`` with role in ``train, valid, holdout_dataset,
        holdout_family``.
    """
    table = runs[~runs["dataset"].isin(exclude)].copy()
    table["family"] = [
        family(i, d) for i, d in zip(table["instrument"], table["dissociation"])
    ]
    report_unrecognised(table)
    held = set(table.loc[table["family"].isin(holdout_families), "dataset"])

    def role(dataset: str) -> str:
        if dataset in held:
            return "holdout_family"
        slot = bucket(dataset)
        if slot == HOLDOUT_BUCKET:
            return "holdout_dataset"
        if slot == VALID_BUCKET:
            return "valid"
        return "train"

    table["role"] = table["dataset"].map(role)
    return table[["dataset", "run", "family", "role"]].reset_index(drop=True)


def load_runs(path: Path) -> pd.DataFrame:
    """Read the corpus session's one-row-per-run table into the columns ``build_split`` expects."""
    table = pd.read_csv(path, sep="\t", low_memory=False)
    return table.rename(columns={"run_accession": "run", "dissociation_method": "dissociation"})[
        ["dataset", "run", "instrument", "dissociation"]
    ]
