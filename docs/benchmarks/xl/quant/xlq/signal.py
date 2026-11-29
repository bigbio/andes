"""The MS1 signal of each run of a dilution, a measure of what reached the instrument that no
quantification enters.

    andes --spectrum r1.raw ... --database db.fasta --lfq --quant-dir $DIR --output-pin $DIR/x.pin
    python3 -m xlq.signal --dataset loading_matzinger --ms1 $DIR --out signal.json

`andes --lfq --quant-dir` writes the centroids of every MS1 scan of a run to
`<run>.ms1.parquet`. The signal of a scan is the sum of its centroid intensities; the signal of
a run is the median over the scans of the elution window, where the reference run holds the
middle 80 % of its summed signal (the column wash and the empty start of the gradient are left
out). The result gives each run's signal in log2 against the median of the reference level's
runs, next to the nominal log2 ratio of its level.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

from . import design

WINDOW_SHARES = (0.1, 0.9)


def scan_signal(path):
    """Retention times and summed intensities of the MS1 scans of one `.ms1.parquet` file."""
    t = pq.read_table(path, columns=["rt_s", "intensity"])
    lists = t.column("intensity").combine_chunks()
    flat = pc.list_flatten(lists).to_numpy(zero_copy_only=False).astype(float)
    parent = pc.list_parent_indices(lists).to_numpy(zero_copy_only=False)
    return t.column("rt_s").to_numpy(), np.bincount(parent, weights=flat, minlength=len(lists))


def window(rt, total, shares=WINDOW_SHARES):
    """The retention times between which the run holds the given shares of its summed signal."""
    order = np.argsort(rt)
    rt, total = rt[order], total[order]
    c = np.cumsum(total) / total.sum()
    return float(rt[np.searchsorted(c, shares[0])]), float(rt[min(np.searchsorted(c, shares[1]), len(rt) - 1)])


def run_signals(scans, reference_runs):
    """Median scan signal of each run inside the elution window of the first reference run, and
    its log2 against the median of the reference runs. `scans` maps a run to (rt, total)."""
    lo, hi = window(*scans[reference_runs[0]])
    med = {r: float(np.median(tot[(rt >= lo) & (rt <= hi)])) for r, (rt, tot) in scans.items()}
    ref = float(np.median([med[r] for r in reference_runs]))
    return {"window_s": [round(lo, 1), round(hi, 1)],
            "median_scan_signal": {r: round(v, 1) for r, v in med.items()},
            "log2_against_reference": {r: round(math.log2(v / ref), 4) for r, v in med.items()}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--ms1", required=True, help="the --quant-dir of an andes --lfq run on the dataset's runs")
    ap.add_argument("--manifest", default=str(design.HERE / "datasets.json"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    dataset = design.load(a.dataset, a.manifest)
    if dataset["design"] != "dilution":
        sys.exit(f"{a.dataset}: not a dilution design")
    scans = {}
    for r in dataset["runs"]:
        path = Path(a.ms1) / f"{r['run']}.ms1.parquet"
        if not path.exists():
            sys.exit(f"{path}: missing; run andes --lfq --quant-dir on the dataset's runs")
        scans[r["run"]] = scan_signal(path)
    reference = [r["run"] for r in dataset["runs"] if r["level"] == dataset["reference_level"]]
    out = {"dataset": a.dataset, **run_signals(scans, reference),
           "nominal_log2": {r["run"]: round(math.log2(r["level"] / dataset["reference_level"]), 4)
                            for r in dataset["runs"]}}
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
