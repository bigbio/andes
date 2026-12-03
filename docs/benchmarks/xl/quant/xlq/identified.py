"""Identifications per run that no quantification enters, for reading a dilution level or a
replicate run that delivered more or less than the others.

    python3 -m xlq.identified --dataset hsa_dilution --data $XLBENCH_DATA \\
        --cohort results/andes/hsa_dilution/cohort.xl.tsv --skyline ref/HSA_BS3_DDA_dilution.sky \\
        --out results/xl_quant_hsa_dilution_identified.json

`--cohort` is the match table of `andes cohort xl-fdr` (`<base>.xl.tsv`; several for a design run
in groups): the target-target cross-link matches of each run at or below the dataset's
`search.xl_fdr`, counted before any MS1 measurement. `--skyline` is a Skyline document of the
dataset: the peaks it marks identified in each replicate, whatever their area. The counts of
the quantification tables (`identified_per_run` of xlq.evaluate) are of accepted, measured
values and depend on the quantifier; these do not.
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from . import design, skyline


def cohort_matches(paths, runs, fdr):
    """Target-target matches at q <= fdr per run of `runs`, from cohort match tables whose
    `spectrum` column begins with the run name."""
    by_key = {design.run_key(r): r for r in runs}
    counts = {r: 0 for r in runs}
    for path in paths:
        df = pd.read_csv(path, sep="\t", usecols=["spectrum", "class", "q_value"], low_memory=False)
        df = df[(df["class"] == "TT") & (pd.to_numeric(df["q_value"], errors="coerce") <= fdr)]
        for stem, n in df["spectrum"].astype(str).str.split("/", n=1).str[0].value_counts().items():
            run = by_key.get(design.run_key(stem))
            if run is not None:
                counts[run] += int(n)
    return counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--cohort", action="append", default=[], help="an andes cohort match table")
    ap.add_argument("--skyline", help="a Skyline document of the dataset")
    ap.add_argument("--manifest", default=str(design.HERE / "datasets.json"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    dataset = design.load(a.dataset, a.manifest)
    runs = [r["run"] for r in dataset["runs"]]
    data = Path(a.data)
    out = {"dataset": a.dataset, "xl_fdr": dataset["search"]["xl_fdr"]}
    if a.cohort:
        paths = [p if Path(p).is_absolute() else data / p for p in a.cohort]
        out["andes_matches"] = cohort_matches(paths, runs, dataset["search"]["xl_fdr"])
    if a.skyline:
        doc = dataset["published"]["skyline_document"]
        path = Path(a.skyline) if Path(a.skyline).is_absolute() else data / a.skyline
        found = skyline.identified_per_replicate(path, doc["spacer_mod"], doc["site_mod"])
        by_key = {design.run_key(r): r for r in runs}
        out["skyline_identified_peaks"] = {r: 0 for r in runs}
        for replicate, n in found.items():
            run = by_key.get(design.run_key(replicate))
            if run is not None:
                out["skyline_identified_peaks"][run] += n
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
