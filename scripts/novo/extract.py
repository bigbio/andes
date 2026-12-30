"""Training shards for the de novo decoder from the spectra layer and the PSM tables of layer 1.

One row per distinct (dataset, run, scan) of a target PSM, with the top peaks of the full
centroided spectrum and the tokenised peptide. Decoys give no row. Unidentified scans are not
in the spectra layer; negatives come from raw files in negatives.py.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

import model
import split
import vocab

TOP_PEAKS = model.TOP_PEAKS
ROLES = ["train", "valid", "holdout_dataset", "holdout_family"]
PSM_COLUMNS = ["run_file_name", "scan", "peptidoform", "charge", "is_decoy"]
SPECTRA_COLUMNS = ["scan", "precursor_mz", "precursor_charge", "precursor_ok", "mz_array", "intensity_array"]


def flatten_scan(value) -> int:
    """The scan number of a PSM row; the corpus stores it as a list that must hold exactly one element."""
    if value is None:
        raise ValueError("PSM row without a scan")
    if isinstance(value, (list, tuple, np.ndarray)):
        if len(value) != 1:
            raise ValueError(f"PSM row with {len(value)} scans: {list(value)}")
        return int(value[0])
    return int(value)


def top_peaks(mz: np.ndarray, intensity: np.ndarray, n: int = TOP_PEAKS) -> tuple[np.ndarray, np.ndarray]:
    """The n most intense peaks, in mass order. No annotation is used, so the input cannot carry the label."""
    mz = np.asarray(mz, dtype=np.float64)
    intensity = np.asarray(intensity, dtype=np.float32)
    if len(mz) > n:
        keep = np.sort(np.argsort(-intensity, kind="stable")[:n])
        mz, intensity = mz[keep], intensity[keep]
    order = np.argsort(mz, kind="stable")
    return mz[order].astype(np.float32), intensity[order]


def labels(table: pd.DataFrame) -> tuple[dict[int, dict], Counter]:
    """Target peptide per scan. Decoys, duplicates, conflicting peptides and untokenisable peptides are counted, not kept."""
    stats: Counter = Counter()
    found: dict[int, dict] = {}
    clash: set[int] = set()
    for scan, peptide, charge, decoy in zip(table["scan"], table["peptidoform"], table["charge"], table["is_decoy"]):
        if bool(decoy):
            stats["decoy"] += 1
            continue
        scan = flatten_scan(scan)
        tokens = vocab.tokenise(peptide)
        if tokens is None:
            stats["untokenisable"] += 1
            continue
        if scan in found:
            if found[scan]["tokens"] == tokens and found[scan]["charge"] == int(charge):
                stats["duplicate"] += 1
            else:
                clash.add(scan)
            continue
        found[scan] = {"tokens": tokens, "charge": int(charge)}
    for scan in clash:
        del found[scan]
    stats["conflict"] += len(clash)
    return found, stats


def capped(dataset: str, run: str, scans: list[int], cap: int | None) -> list[int]:
    """At most `cap` scans, those with the smallest hash of their key, so the choice needs no seed."""
    if cap is None or len(scans) <= cap:
        return sorted(scans)
    key = lambda s: hashlib.sha256(f"{dataset}|{run}|{s}".encode()).hexdigest()
    return sorted(sorted(scans, key=key)[:cap])


def dealt(dataset: str, shards: int) -> int:
    """Task index that owns a dataset; stable across runs and spread over all tasks."""
    return int(hashlib.sha256(dataset.encode()).hexdigest(), 16) % shards


def examples(dataset: str, run: str, role: str, spectra: pd.DataFrame, found: dict[int, dict]) -> tuple[list[dict], Counter]:
    """Join labelled scans to their spectra and cut each spectrum to its top peaks."""
    drop: Counter = Counter()
    by_scan = {int(s): i for i, s in enumerate(spectra["scan"])}
    rows = []
    for scan in sorted(found):
        i = by_scan.get(scan)
        if i is None:
            drop["no_spectrum"] += 1
            continue
        if not bool(spectra["precursor_ok"].iloc[i]):
            drop["precursor"] += 1
            continue
        mz, inten = top_peaks(spectra["mz_array"].iloc[i], spectra["intensity_array"].iloc[i])
        rows.append(
            {
                "dataset": dataset,
                "run": run,
                "scan": scan,
                "role": role,
                "charge": found[scan]["charge"],
                "precursor_mz": float(spectra["precursor_mz"].iloc[i]),
                "mz": mz.tolist(),
                "intensity": inten.tolist(),
                "tokens": found[scan]["tokens"],
            }
        )
    return rows, drop


def read_psm(root: Path, dataset: str) -> pd.DataFrame:
    path = root / "projects" / dataset / f"{dataset}.psm.parquet"
    schema = pq.read_schema(path)
    missing = [c for c in PSM_COLUMNS if c not in schema.names]
    if missing:
        raise ValueError(f"{path} lacks columns {missing}; has {schema.names}")
    return pq.read_table(path, columns=PSM_COLUMNS).to_pandas()


def plan(runs_file: Path, exclude: set[str], holdout_families: set[str]) -> pd.DataFrame:
    """Role of every run, with the PSM run key attached."""
    runs = split.load_runs(runs_file)
    roles = split.build_split(runs, exclude, holdout_families)
    keys = pd.read_csv(runs_file, sep="\t", dtype=str)[["dataset", "run_accession", "run_file_name"]]
    keys = keys.rename(columns={"run_accession": "run"})
    return roles.merge(keys, on=["dataset", "run"], how="left")


def run(root: Path, table: pd.DataFrame, roles: list[str], out: Path, cap: int | None) -> None:
    """Write one shard per run of the requested roles and one stats file per dataset."""
    wanted = table[table["role"].isin(roles)]
    for dataset, group in wanted.groupby("dataset", sort=True):
        psm = read_psm(root, dataset)
        by_run = {k: g for k, g in psm.groupby("run_file_name")}
        stats = {"dataset": dataset, "runs": {}}
        for _, r in group.iterrows():
            key = r["run_file_name"] if isinstance(r["run_file_name"], str) else r["run"]
            entry = {"role": r["role"], "family": r["family"], "written": 0}
            stats["runs"][r["run"]] = entry
            path = root / "spectra" / dataset / f"{key}.parquet"
            if not path.exists():
                entry["missing"] = "spectra"
                continue
            found, label_stats = labels(by_run.get(key, psm.iloc[:0]))
            keep = set(capped(dataset, key, list(found), cap))
            found = {s: v for s, v in found.items() if s in keep}
            spectra = pq.read_table(path, columns=SPECTRA_COLUMNS).to_pandas()
            rows, drop = examples(dataset, key, r["role"], spectra, found)
            entry.update(written=len(rows), labelled=len(found), spectra=len(spectra), **dict(label_stats + drop))
            if rows:
                target = out / r["role"] / dataset
                target.mkdir(parents=True, exist_ok=True)
                pq.write_table(pa.Table.from_pylist(rows), target / f"{key}.parquet", compression="zstd")
        (out / "stats").mkdir(parents=True, exist_ok=True)
        (out / "stats" / f"{dataset}.json").write_text(json.dumps(stats, indent=1))


def report(out: Path) -> pd.DataFrame:
    """Per-dataset coverage from the stats files: rows written, spectra read, drops by reason."""
    lines = []
    for path in sorted((out / "stats").glob("*.json")):
        stats = json.loads(path.read_text())
        total: Counter = Counter()
        missing = 0
        for entry in stats["runs"].values():
            missing += "missing" in entry
            total.update({k: v for k, v in entry.items() if isinstance(v, int)})
        lines.append({"dataset": stats["dataset"], "runs": len(stats["runs"]), "runs_without_spectra": missing, **total})
    return pd.DataFrame(lines).fillna(0)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--root", required=True, type=Path, help="ai-corpus directory")
    r.add_argument("--runs", required=True, type=Path, help="layer1_runs.tsv")
    r.add_argument("--exclude", required=True, type=Path, help="text file, one excluded accession per line")
    r.add_argument("--out", required=True, type=Path)
    r.add_argument("--roles", nargs="+", default=ROLES, choices=ROLES)
    r.add_argument("--holdout-families", nargs="+", default=["sciex tof"])
    r.add_argument("--cap", type=int, default=None, help="at most this many scans per run")
    r.add_argument("--shard", type=int, default=0, help="this task's index")
    r.add_argument("--shards", type=int, default=1, help="number of tasks; datasets are dealt by name hash")
    c = sub.add_parser("report")
    c.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    if args.cmd == "report":
        print(report(args.out).to_csv(sep="\t", index=False))
        return
    exclude = {line.strip() for line in args.exclude.read_text().splitlines() if line.strip()}
    table = plan(args.runs, exclude, set(args.holdout_families))
    mine = table[table["dataset"].map(lambda d: dealt(d, args.shards) == args.shard)]
    run(args.root, mine, args.roles, args.out, args.cap)


if __name__ == "__main__":
    main()
