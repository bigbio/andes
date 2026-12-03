"""Unit tests of the cross-link benchmark scorer (eval.py) on small synthetic tables.

    python3 docs/benchmarks/xl/tests/test_eval.py
"""
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import eval as ev  # noqa: E402


def table(rows):
    return pd.DataFrame(rows, columns=["link", "q_value", "score", "true", "rp"])


class Summarize(unittest.TestCase):
    def test_actual_counts_rank_within_each_link_class_and_sum(self):
        rows = []
        for i in range(100):
            rows.append(("intra", 0.001, 100.0 + i, True, ("a", i)))
        rows.append(("intra", 0.5, 1.0, False, ("a", -1)))
        for i in range(50):
            rows.append(("inter", 0.001, 1.0 + i * 0.01, True, ("b", i)))
        rows.append(("inter", 0.5, 0.5, False, ("b", -1)))
        for i in range(10):
            rows.append(("intra", 0.5, 50.0, False, ("a", -2 - i)))
        out = ev.summarize(table(rows))
        self.assertEqual(out["intra"]["true_at_1pct_actual"], 100)
        self.assertEqual(out["inter"]["true_at_1pct_actual"], 50)
        self.assertEqual(
            out["all"]["true_at_1pct_actual"], 150,
            "ranked together, the ten intra false matches at 50 would sit above every inter "
            "match and stop the count at 100")

    def test_inter_ambiguous_is_a_class_of_its_own(self):
        rows = [("inter_ambiguous", 0.001, 5.0, False, ("c", 0)),
                ("inter_ambiguous", 0.001, 6.0, True, ("c", 1)),
                ("inter", 0.001, 7.0, True, ("d", 0))]
        out = ev.summarize(table(rows))
        self.assertEqual((out["inter_ambiguous"]["csm"], out["inter_ambiguous"]["fdp"]), (2, 0.5))
        self.assertEqual(out["inter"]["fdp"], 0.0)
        self.assertEqual(out["all"]["csm"], 3)


if __name__ == "__main__":
    unittest.main()
