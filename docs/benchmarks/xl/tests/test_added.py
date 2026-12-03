"""Unit tests of added.py's acceptance, pair kinds and added/dropped split on a small synthetic
table (no andes binary, no truth files).

    python3 docs/benchmarks/xl/tests/test_added.py
"""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import added  # noqa: E402


class Truth:
    """True unless the spectrum is listed as false."""

    def __init__(self, false):
        self.false = set(false)

    def is_true(self, r):
        return r.spectrum not in self.false


def table():
    return pd.DataFrame({
        "spectrum": ["s1", "s2", "s3", "s4", "s5", "s6"],
        "class": ["TT", "TT", "TD", "TT", "TT", "TT"],
        "link": ["inter", "intra", "inter", "inter_ambiguous", "inter", "intra"],
        "q_value": ["0.001", "0.009", "0.001", "NA", "0.02", "0.01"],
        "pair_kind": ["full", "half", "full", "half", "full", ""],
    })


class AddedTest(unittest.TestCase):
    def test_accepted_keeps_tt_at_q_and_maps_kinds(self):
        acc = added.accepted(table(), Truth(["s2"]))
        self.assertEqual(acc, {
            "s1": (True, "full", "inter"),
            "s2": (False, "half", "intra"),
            "s6": (True, "open", "intra"),
        })

    def test_split_counts_both_directions_and_each_tag(self):
        acc0 = {"a": (True, "full", "inter"), "b": (False, "half", "inter"), "c": (True, "full", "intra")}
        acc1 = {"a": (True, "full", "inter"), "d": (False, "half", "inter"), "e": (True, "open", "intra")}
        out = added.split(acc0, acc1)
        self.assertEqual(out[("added", "all")], [2, 1])
        self.assertEqual(out[("added", "inter")], [1, 1])
        self.assertEqual(out[("added", "intra")], [1, 0])
        self.assertEqual(out[("added", "open")], [1, 0])
        self.assertEqual(out[("dropped", "all")], [2, 1])
        self.assertEqual(out[("dropped", "half")], [1, 1])
        self.assertEqual(out[("dropped", "full")], [1, 0])
        self.assertEqual(out[("tag0", "full")], [2, 0])
        self.assertEqual(out[("tag1", "half")], [1, 1])

    def test_split_accumulates_over_runs(self):
        out = added.split({}, {"x": (False, "full", "inter")})
        added.split({}, {"x": (True, "full", "inter")}, out)
        self.assertEqual(out[("added", "all")], [2, 1])


if __name__ == "__main__":
    unittest.main()
