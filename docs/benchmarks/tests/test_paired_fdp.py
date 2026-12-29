#!/usr/bin/env python3
"""Tests for the paired entrapment estimator (../paired_fdp.py).

The Parquet test needs pyarrow and is skipped without it. No network:  python3 -I docs/benchmarks/tests/test_paired_fdp.py
"""
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import paired_fdp as pf  # noqa: E402

try:
    import pyarrow as pa
    import pyarrow.parquet as pq
except ImportError:
    pa = None

KNOWN = set("ABCD")


def e(name):
    return pf.TAG + name


class Paired(unittest.TestCase):
    def fdp(self, groups):
        return pf.paired([([*a], s) for a, s in groups], KNOWN)

    def test_an_entrapment_group_whose_partner_is_not_accepted_counts_twice(self):
        self.assertEqual(self.fdp([(["A"], 9), (["C"], 8), (["D"], 7), ([e("B")], 6)]), (1, 50, 50))

    def test_it_counts_three_times_above_an_accepted_partner_and_once_below(self):
        self.assertEqual(self.fdp([([e("A")], 9), (["A"], 8)]), (1, 150, 150))
        self.assertEqual(self.fdp([(["A"], 9), ([e("A")], 8)]), (1, 50, 50))

    def test_a_tie_with_the_partner_gives_both_bounds(self):
        self.assertEqual(self.fdp([(["A"], 9), ([e("A")], 9)]), (1, 50, 150))

    def test_a_group_with_a_sample_protein_is_no_entrapment_group(self):
        self.assertEqual(self.fdp([(["A", e("B")], 9)]), (0, 0, 0))

    def test_an_entrapment_protein_without_a_partner_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "no partner X"):
            self.fdp([([e("X")], 9)])

    def test_andes_groups_are_the_accepted_target_groups(self):
        with tempfile.NamedTemporaryFile("w", suffix=".protein_groups.tsv", delete=False) as f:
            f.write("lead\taccessions\tbest_score\tprotein_q\n"
                    "A\tA;B\t5.5\t0.001\nXXX_C\tXXX_C\t5\t0.002\nD\tD\t1\t0.02\n")
        try:
            self.assertEqual(pf.andes_groups(f.name), [(["A", "B"], 5.5)])
        finally:
            os.unlink(f.name)

    @unittest.skipIf(pa is None, "pyarrow is not installed")
    def test_andes_parquet_groups_of_several_runs_are_cut_at_the_dataset_q_value(self):
        table = pa.table({
            "pg_accessions": [["A", "B"], ["C"], ["D"], ["XXX_C"]],
            "additional_scores": [[{"score_name": "s", "score_value": v}] for v in (5.5, 4.0, 3.0, 2.0)],
            "is_decoy": [False, False, False, True],
            "global_qvalue": [0.005, 0.02, None, 0.001],
            "pg_qvalue": pa.array([None] * 4, pa.float64()),
        })
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "x.pg.parquet")
            pq.write_table(table, path)
            self.assertEqual(pf.andes_groups(path), [(["A", "B"], 5.5)])

    def test_fragpipe_groups_take_the_indistinguishable_proteins(self):
        with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as f:
            f.write("Protein\tProtein Probability\tTop Peptide Probability\tIndistinguishable Proteins\n"
                    f"A\t1.0\t0.99\tB, C\n{e('D')}\t0.9\t0.98\t\n")
        try:
            self.assertEqual(pf.fragpipe_groups(f.name),
                             [(["A", "B", "C"], (1.0, 0.99)), ([e("D")], (0.9, 0.98))])
        finally:
            os.unlink(f.name)


if __name__ == "__main__":
    unittest.main()
