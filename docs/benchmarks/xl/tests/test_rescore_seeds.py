"""Unit tests of the join and the resume rule of rescore_seeds.py on small synthetic tables (no
andes binary), and of the completeness check of compare.py.

    python3 docs/benchmarks/xl/tests/test_rescore_seeds.py
"""
import io
import os
import sys
import unittest

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import compare  # noqa: E402
import rescore_seeds as rs  # noqa: E402


def search_table():
    """A search's table: three scored spectra and one without a CSM, link and score of the pair score."""
    return pd.DataFrame({
        "spectrum": ["s1", "s2", "s3", "s4"],
        "class": ["TT", "TD", "TT", None],
        "link": ["inter", "intra", "inter", None],
        "score": [10.0, 8.0, 6.0, None],
        "score_source": ["pair", "pair", "pair", None],
        "q_value": [0.001, 0.2, 0.004, None],
        "search_score": [10.0, 8.0, 6.0, None],
        "alpha_peptide": ["PEPK", "AKR", "KLM", None],
    })


def cohort_table():
    """The cohort's output for the same table, in another row order, with s3 a near-copy
    inter-link (no q-value, as the cohort writes it)."""
    return pd.read_csv(io.StringIO(
        "spectrum\tlink\tscore\tscore_source\tq_value\tclass\n"
        "s3\tinter_ambiguous\t1.2345\tpercolator\tNA\tTT\n"
        "s1\tinter\t2.5\tpercolator\t0.003\tTT\n"
        "s2\tintra\t-0.75\tpercolator\t0.5\tTD\n"), sep="\t")


class Join(unittest.TestCase):
    def test_takes_the_cohorts_columns_by_spectrum_and_keeps_the_rest_of_the_search_table(self):
        m = rs.join(search_table(), cohort_table()).set_index("spectrum")
        self.assertEqual(sorted(m.index), ["s1", "s2", "s3"], "the spectrum without a CSM drops out")
        self.assertEqual(m.loc["s1", "score"], 2.5)
        self.assertEqual(m.loc["s2", "score"], -0.75)
        self.assertEqual(m.loc["s3", "link"], "inter_ambiguous")
        self.assertTrue(pd.isna(m.loc["s3", "q_value"]))
        self.assertEqual(m.loc["s1", "q_value"], 0.003)
        self.assertEqual(set(m["score_source"]), {"percolator"})
        self.assertEqual(m.loc["s2", "search_score"], 8.0, "the pair score stays the search's")
        self.assertEqual(m.loc["s3", "alpha_peptide"], "KLM")
        self.assertEqual(m.loc["s2", "class"], "TD")
        self.assertEqual(list(m.columns).count("class"), 1, "class comes from the search table only")

    def test_a_cohort_without_every_scored_spectrum_is_an_error(self):
        with self.assertRaises(AssertionError):
            rs.join(search_table(), cohort_table().iloc[:2])

    def test_a_cohort_with_another_spectrum_is_an_error(self):
        co = cohort_table()
        co.loc[0, "spectrum"] = "s4"
        with self.assertRaises(AssertionError):
            rs.join(search_table(), co)

    def test_a_spectrum_twice_in_the_cohort_is_an_error(self):
        co = pd.concat([cohort_table(), cohort_table().iloc[:1]], ignore_index=True)
        with self.assertRaises(AssertionError):
            rs.join(search_table(), co)


class Resume(unittest.TestCase):
    def test_a_failed_run_is_run_again_and_a_scored_one_is_not(self):
        summary = {"a": {"all": {"csm": 3}}, "b": {"error": 1}}
        self.assertTrue(rs.done(summary, "a"))
        self.assertFalse(rs.done(summary, "b"), "an error entry is run again")
        self.assertFalse(rs.done(summary, "c"))


class Complete(unittest.TestCase):
    def test_every_dataset_a_tag_has_no_scored_result_for_is_named_with_those_tags(self):
        summaries = {
            "A": {"a": {"all": {}}, "b": {"all": {}}},
            "B": {"a": {"all": {}}, "b": {"error": 1}},
            "C": {"b": {"all": {}}},
        }
        self.assertEqual(compare.incomplete(summaries, ["a", "b"]), {"a": ["C"], "b": ["B"]})
        self.assertEqual(compare.incomplete(summaries, []), {})


if __name__ == "__main__":
    unittest.main()
