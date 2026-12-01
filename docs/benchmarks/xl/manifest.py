"""The dataset list the benchmark scripts read.

`datasets.json` holds the eleven runs every change is measured on; `heldout.json` holds four
more runs of the same designs. They were used only to confirm choices made on the eleven runs.
Their result for the mean of 10 with option (a) (inter_ambiguous failing the worst-class check)
started the inter_ambiguous study, so they are not blind for that study (README.md, Rescoring).
XLBENCH_DATASETS names the list to use: a file name in this directory (`heldout.json`) or a
path. Unset, it is `datasets.json`.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def path():
    """The dataset list's path: XLBENCH_DATASETS, resolved against this directory, or datasets.json."""
    return os.path.join(HERE, os.environ.get('XLBENCH_DATASETS') or 'datasets.json')


def load():
    """The datasets of path(), restricted to the names in ONLY (comma-separated) when it is set."""
    only = os.environ['ONLY'].split(',') if os.environ.get('ONLY') else None
    with open(path()) as f:
        return [d for d in json.load(f) if not only or d['name'] in only]
