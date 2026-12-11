#!/usr/bin/env python3
"""Unit tests of the cross-link quantification harness on small synthetic inputs (seconds):
  1. residue-pair keys: protein positions, accession reduction, canonical order, and the
     matching of keys between arms for the common view (never by renaming, never by chains);
  2. the long-table contract refuses duplicates and unknown evidence;
  3. the Skyline readers: a pseudo-peptide document (zero areas counted), its site isomers, an
     xiFDR PSM file and both CV report formats;
  4. the metrics: dilution accuracy and slope, the checks of the levels, run shifts, replicate CV
     and completeness, the offsets of single injections, null calls under drift,
     false-transfer rate;
  5. arm filters and run matching, with the cases that must be errors;
  6. the evaluate and published commands on synthetic designs; result files hold no NaN; an
     arm's own scores, its false-transfer rate included, do not depend on the other arms;
  7. a labelled design: channels are rows of their own, ratios are taken within one precursor
     and run, and the checks of xlq.labelled.

    python3 tests/test_xlq.py
"""
import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from xlq import design, evaluate, identified, keys, labelled, metrics, pdresult, published, signal, skyline, table  # noqa: E402

PROTEIN = "MAKDEFGKHIKLMNPKQR"

SKY = """<?xml version="1.0" encoding="utf-8"?>
<srm_settings format_version="4.2">
 <peptide_list>
  <peptide sequence="AKDEFGKKHIKLMNPK" modified_sequence="AK[+1]DEFGKK[+26]HIK[+1]LMNPK">
   <variable_modifications>
    <variable_modification index_aa="1" modification_name="LinkSite(K,S,T,Y,D)" />
    <variable_modification index_aa="7" modification_name="Kxlink" />
    <variable_modification index_aa="10" modification_name="LinkSite(K,S,T,Y,D)" />
   </variable_modifications>
   <precursor charge="4" modified_sequence="AK[+1.0]DEFGKK[+26.0]HIK[+1.0]LMNPK">
    <precursor_results>
     <precursor_peak replicate="r1" area="1000" identified="true" isotope_dotp="0.95" start_time="10.0" end_time="10.5" />
     <precursor_peak replicate="r2" area="500" identified="aligned" isotope_dotp="0.80" start_time="10.1" end_time="10.6" />
     <precursor_peak replicate="r3" identified="false" />
     <precursor_peak replicate="r4" area="0" identified="false" start_time="10.0" end_time="10.5" />
    </precursor_results>
   </precursor>
  </peptide>
  <peptide sequence="HIKLMNPKKAKDEFGK" modified_sequence="HIKLMNPK[+1]K[+26]AK[+1]DEFGK">
   <variable_modifications>
    <variable_modification index_aa="7" modification_name="LinkSite(K,S,T,Y,D)" />
    <variable_modification index_aa="8" modification_name="Kxlink" />
    <variable_modification index_aa="10" modification_name="LinkSite(K,S,T,Y,D)" />
   </variable_modifications>
   <precursor charge="4" modified_sequence="HIKLMNPK[+1.0]K[+26.0]AK[+1.0]DEFGK">
    <precursor_results>
     <precursor_peak replicate="r1" area="800" identified="false" isotope_dotp="0.90" start_time="10.2" end_time="10.7" />
     <precursor_peak replicate="r2" area="400" identified="false" isotope_dotp="0.70" start_time="30.0" end_time="30.5" />
    </precursor_results>
   </precursor>
  </peptide>
  <peptide sequence="DEFGKHIK" modified_sequence="DEFGKHIK">
   <precursor charge="2" modified_sequence="DEFGKHIK">
    <precursor_results><precursor_peak replicate="r1" area="7" identified="true" /></precursor_results>
   </precursor>
  </peptide>
 </peptide_list>
</srm_settings>
"""


def long_table(values, runs, rp="P1:3 -- P1:11", precursor="x/4", evidence="identified"):
    return pd.DataFrame([{"run": r, "precursor": precursor, "residue_pair": rp, "quantity": v, "evidence": evidence}
                         for r, v in zip(runs, values) if v is not None])


class Keys(unittest.TestCase):
    def test_side_and_pair(self):
        prot = {"P1": "AAKBBKAAK", "P2": "CCKAAK"}
        self.assertEqual(keys.side(prot, "AAK", 2), "P1:3;P1:9;P2:6")
        self.assertEqual(keys.pair_key("P2:5", "P1:3"), "P1:3 -- P2:5")

    def test_isoleucine_and_leucine_map_to_the_same_protein_position(self):
        prot = {"P1": "MAIKDEFGR", "P2": "CCLKAAK"}
        self.assertEqual(keys.side(prot, "ALK", 2), "P1:4")
        self.assertEqual(keys.side(prot, "CCIK", 3), "P2:4")
        self.assertEqual(keys.side(prot, "AVK", 2), "")

    def test_normalise(self):
        self.assertEqual(keys.normalise_key("sp|Q9|B_HUMAN:5 -- sp|P1|A_HUMAN:9;sp|P1|A_HUMAN:3"),
                         "P1:3;P1:9 -- Q9:5")
        self.assertEqual(keys.accessions("P1:3;Q2:4"), {"P1", "Q2"})
        with self.assertRaises(ValueError):
            keys.normalise_key("P1:3")

    def test_comparison_ids(self):
        short, long, other = "A:10 -- X:5", "A:10;B:57 -- X:5", "B:57 -- X:5"
        ids, report = keys.comparison_ids({"andes": {short, "Q:1 -- Q:9"}, "other": {long, "Q:1 -- Q:9"}})
        self.assertEqual((ids[short], ids[long], ids["Q:1 -- Q:9"]), (short, short, "Q:1 -- Q:9"))
        self.assertEqual((report["matched_sets"], report["ambiguous_sets"]), (1, 0))
        ids, report = keys.comparison_ids({"andes": {short, other}, "other": {long}})
        self.assertEqual((ids[short], ids[long], ids[other]), (short, long, other))
        self.assertEqual((report["matched_sets"], report["ambiguous_sets"]), (0, 1))
        self.assertEqual(keys.comparison_ids({"one": {"A:1 -- A:2"}})[0], {"A:1 -- A:2": "A:1 -- A:2"})

    def test_overlap_that_only_chains_is_no_match(self):
        short, long, other = "A:10 -- X:5", "A:10;B:57 -- X:5", "B:57 -- X:5"
        ids, report = keys.comparison_ids({"one": {short}, "two": {long}, "three": {other}})
        self.assertEqual(len({ids[short], ids[long], ids[other]}), 3)
        self.assertEqual((report["matched_sets"], report["ambiguous_sets"]), (0, 1))


class Table(unittest.TestCase):
    def test_contract(self):
        df = long_table([1.0, 2.0], ["a", "b"])
        self.assertEqual(len(table.validate(df)), 2)
        with self.assertRaises(ValueError):
            table.validate(pd.concat([df, df]))
        with self.assertRaises(ValueError):
            table.validate(df.assign(evidence="mbr"))
        self.assertEqual(len(table.validate(df.assign(quantity=[0.0, 3.0]))), 1)

    def test_the_channels_of_a_labelled_precursor_are_rows_of_their_own(self):
        df = long_table([1.0, 2.0], ["a", "b"])
        two = pd.concat([df.assign(channel=1), df.assign(channel=2)])
        self.assertEqual(len(table.validate(two)), 4)
        with self.assertRaisesRegex(ValueError, "precursor, run, channel"):
            table.validate(pd.concat([two, two.iloc[:1]]))
        label_free = df.assign(channel=[None, None])
        self.assertEqual(len(table.validate(label_free)), 2)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            table.validate(pd.concat([label_free, label_free]))

    def test_only_accepted_rows_are_the_quantities_of_a_tool(self):
        df = long_table([1.0, 2.0, 3.0], ["a", "b", "c"]).assign(
            evidence=["transferred", "transferred", "identified"],
            accepted=[True, False, True], quant_q=[0.01, np.nan, np.nan])
        with tempfile.TemporaryDirectory() as tmp:
            for name, written in (("t.tsv", lambda p: df.to_csv(p, sep="\t", index=False)),
                                  ("t.parquet", lambda p: df.to_parquet(p))):
                path = Path(tmp) / name
                written(path)
                kept, counts = table.read(path)
                self.assertEqual(list(kept["run"]), ["a", "c"])
                self.assertEqual(counts, {"rows_with_quantity": 3, "not_accepted": 1})
                every, counts = table.read(path, attempts=True)
                self.assertEqual(len(every), 3)
                self.assertTrue(counts["not_accepted_scored"])
            plain = Path(tmp) / "plain.tsv"
            df.drop(columns="accepted").to_csv(plain, sep="\t", index=False)
            self.assertEqual(len(table.read(plain)[0]), 3, "a table without the column is scored whole")
            odd = Path(tmp) / "odd.tsv"
            df.assign(accepted=["yes", "no", "yes"]).to_csv(odd, sep="\t", index=False)
            with self.assertRaisesRegex(ValueError, "accepted"):
                table.read(odd)


class Skyline(unittest.TestCase):
    def test_document(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "doc.sky"
            path.write_text(SKY, encoding="utf-8")
            df, counts = skyline.read_document(path, {"P1": PROTEIN}, "Kxlink", "LinkSite")
            isomers = skyline.site_isomers(path, "Kxlink", "LinkSite")
        self.assertEqual(counts["not_crosslink"], 1)
        self.assertEqual((counts["peaks"], counts["no_area"], counts["zero_area"]), (6, 1, 1))
        self.assertEqual(len(df), counts["peaks"] - counts["no_area"] - counts["zero_area"])
        first = df[df["alpha_peptide"] == "AKDEFGK"]
        self.assertEqual(list(first["run"]), ["r1", "r2"])
        self.assertEqual(set(first["residue_pair"]), {keys.pair_key("P1:3", "P1:11")})
        self.assertEqual(list(first["evidence"]), ["identified", "transferred"])
        row = first.iloc[0]
        self.assertEqual((row["alpha_peptide"], row["alpha_site"], row["beta_peptide"], row["beta_site"]),
                         ("AKDEFGK", 2, "HIKLMNPK", 3))
        self.assertEqual(isomers, {"precursors": 2, "site_isomer_sets": 1, "precursors_in_sets": 2, "overlapping": 2})

    def test_identified_peaks_are_counted_whatever_their_area(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "doc.sky"
            path.write_text(SKY.replace('replicate="r4" area="0" identified="false"',
                                        'replicate="r4" area="0" identified="true"'), encoding="utf-8")
            counts = skyline.identified_per_replicate(path, "Kxlink", "LinkSite")
        self.assertEqual(counts, {"r1": 1, "r4": 1}, "the linear peptide and aligned peaks are not counted")

    def test_cohort_matches_are_counted_before_any_measurement(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cohort.xl.tsv"
            pd.DataFrame({"run": ["search"] * 5,
                          "spectrum": ["r1/scan=1", "r1/scan=2", "r2/scan=3", "r2/scan=4", "x9/scan=5"],
                          "class": ["TT", "TT", "TD", "TT", "TT"], "q_value": [0.01, 0.2, 0.01, 0.04, 0.01]}
                         ).to_csv(path, sep="\t", index=False)
            counts = identified.cohort_matches([path], ["r1", "r2", "r3"], 0.05)
        self.assertEqual(counts, {"r1": 1, "r2": 1, "r3": 0})

    def test_site_isomers_apart(self):
        apart = SKY.replace('start_time="10.2" end_time="10.7"', 'start_time="20.0" end_time="20.5"')
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "doc.sky"
            path.write_text(apart, encoding="utf-8")
            isomers = skyline.site_isomers(path, "Kxlink", "LinkSite")
        self.assertEqual((isomers["site_isomer_sets"], isomers["overlapping"]), (1, 0))

    def test_site_isomers_that_share_a_peak_are_not_site_resolved(self):
        """The two sites of AKDEFGK x HIKLMNPK overlap in r1 and are apart in r2: the r1 values
        are left out of the default arm, as andes's unresolved groups are, and kept by the
        diagnostic one."""
        dataset = {"name": "toy", "fasta": {"file": "x.fasta"},
                   "published": {"skyline_document": {"spacer_mod": "Kxlink", "site_mod": "LinkSite"}}}
        apart = SKY.replace('start_time="10.2" end_time="10.7"', 'start_time="20.0" end_time="20.5"')
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "x.fasta").write_text(f">sp|P1|X\n{PROTEIN}\n", encoding="utf-8")
            path, separate = Path(tmp) / "doc.sky", Path(tmp) / "apart.sky"
            path.write_text(SKY, encoding="utf-8")
            separate.write_text(apart, encoding="utf-8")
            df, _ = skyline.read_document(path, {"P1": PROTEIN}, "Kxlink", "LinkSite")
            kept, counts = evaluate.read_arm("skyline", path, dataset, tmp)
            every, every_counts = evaluate.read_arm("skyline-any-site", path, dataset, tmp)
            resolved, _ = evaluate.read_arm("skyline", separate, dataset, tmp)
        self.assertEqual(sorted(zip(df["run"], df["site_resolved"])),
                         [("r1", False), ("r1", False), ("r2", True), ("r2", True)])
        self.assertEqual(list(kept["run"]), ["r2", "r2"])
        self.assertEqual((counts["site_unresolved"], counts["residue_pairs_only_unresolved"]), (2, 0))
        self.assertNotIn("site_unresolved_scored", counts)
        self.assertEqual(len(every), 4)
        self.assertTrue(every_counts["site_unresolved_scored"])
        self.assertEqual(len(resolved), 4, "peaks apart in every run are site-resolved")

    def test_isoleucine_and_leucine_peptides_are_one_site_isomer_set(self):
        """AKIK x HKLMK and AKLK x HKIMK have one mass: with other link sites they are site
        isomers of one set, which MS1 cannot tell apart."""
        a = (("AKIK", 1, ()), ("HKLMK", 1, ()))
        b = (("AKLK", 3, ()), ("HKIMK", 1, ()))
        (set_a, sites_a), (set_b, sites_b) = skyline._isomer_set(a, "4"), skyline._isomer_set(b, "4")
        self.assertEqual(set_a, set_b)
        self.assertNotEqual(sites_a, sites_b)
        self.assertNotEqual(set_a, skyline._isomer_set(a, "3")[0], "another charge is another ion")

    def test_xifdr(self):
        text = ("isTT,Protein1,ProteinLinkPos1,Protein2,ProteinLinkPos2\n"
                "true,P1,11,P1,3\nTRUE,sp|P1|X;sp|Q2|Y,3;40,P1,11\nfalse,P1,5,P1,6\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "psm.csv"
            path.write_text(text, encoding="utf-8")
            pairs = skyline.xifdr_residue_pairs(path)
        self.assertEqual(pairs, {"P1:11 -- P1:3", "P1:11 -- P1:3;Q2:40"})

    def test_cv_report(self):
        text = ("File Name,Peptide Modified Sequence,Product Charge,Fragment Ion,Cv Area\n"
                "a.raw,PEPK,3,precursor,11.80%\nb.raw,PEPK,3,precursor,11.80%\n"
                "a.raw,PEPR,4,precursor,0.25\na.raw,PEPS,4,precursor,\n")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cv.csv"
            path.write_text(text, encoding="utf-8")
            cv = skyline.read_cv_report(path).set_index("precursor")["cv"]
        self.assertAlmostEqual(cv["PEPK/3"], 0.118)
        self.assertAlmostEqual(cv["PEPR/4"], 0.25)
        self.assertNotIn("PEPS/4", cv.index)


class Metrics(unittest.TestCase):
    runs = ["l1a", "l1b", "l1c", "h1a", "h1b", "h1c"]
    level_of = {"l1a": 0.25, "l1b": 0.25, "l1c": 0.25, "h1a": 1.0, "h1b": 1.0, "h1c": 1.0}

    def dilution_matrix(self, compression):
        rng = np.random.default_rng(7)
        rows = {}
        for i in range(40):
            base = 20 + i * 0.1
            rows[f"P1:{i} -- P1:{i + 100}"] = [base + compression * np.log2(self.level_of[r]) + rng.normal(0, 0.05)
                                               for r in self.runs]
        return pd.DataFrame.from_dict(rows, orient="index", columns=self.runs)

    def test_dilution(self):
        d = metrics.dilution(self.dilution_matrix(1.0), self.level_of, 1.0)
        lvl = d["levels"]["0.25"]
        self.assertEqual(d["residue_pairs_at_every_level"], 40)
        self.assertLess(abs(lvl["median_error"]), 0.05)
        self.assertEqual(lvl["within_2x"], 1.0)
        self.assertEqual(lvl["de_called_expected_sign"], 40)
        self.assertIsNone(d["slope"])
        half = metrics.dilution(self.dilution_matrix(0.5), self.level_of, 1.0)["levels"]["0.25"]
        self.assertAlmostEqual(half["median_error"], 1.0, delta=0.05)

    def test_steps_show_a_level_that_reads_low_only_where_it_is(self):
        rng = np.random.default_rng(3)
        runs = [f"{name}{i}" for name in ("a", "b", "c", "d") for i in range(3)]
        level_of = {r: {"a": 0.1, "b": 0.3, "c": 0.9, "d": 1.0}[r[0]] for r in runs}
        low_reference = 0.8
        rows = {f"P1:{i} -- P1:{i + 100}": [20 + np.log2(level_of[r]) - (low_reference if r[0] == "d" else 0)
                                             + rng.normal(0, 0.02) for r in runs] for i in range(30)}
        M = pd.DataFrame.from_dict(rows, orient="index", columns=runs)
        M.iloc[0, 0:3] = np.nan
        d = metrics.dilution(M, level_of, 1.0)
        self.assertEqual(list(d["steps"]), ["0.1>0.3", "0.3>0.9", "0.9>1"])
        for level in ("0.1", "0.3", "0.9"):
            self.assertAlmostEqual(d["levels"][level]["median_error"], low_reference, delta=0.05)
        self.assertAlmostEqual(d["steps"]["0.1>0.3"]["median_error"], 0.0, delta=0.05)
        self.assertAlmostEqual(d["steps"]["0.3>0.9"]["median_error"], 0.0, delta=0.05)
        self.assertAlmostEqual(d["steps"]["0.9>1"]["median_error"], -low_reference, delta=0.05)
        self.assertEqual((d["steps"]["0.1>0.3"]["n"], d["steps"]["0.3>0.9"]["n"]), (29, 30))
        self.assertAlmostEqual(d["steps"]["0.3>0.9"]["expected_log2"], np.log2(3), places=3)

    def test_run_offsets(self):
        P = self.dilution_matrix(1.0)
        P["h1b"] -= 2.7
        groups = {"low": ["l1a", "l1b", "l1c"], "high": ["h1a", "h1b", "h1c"]}
        offsets = metrics.run_offsets(P, groups)
        self.assertAlmostEqual(offsets["high"]["offsets"]["h1b"], -1.8, delta=0.1)
        self.assertAlmostEqual(offsets["high"]["spread"], 2.7, delta=0.15)
        self.assertLess(offsets["low"]["spread"], 0.2)
        self.assertGreater(offsets["high"]["cv"], 0.5)
        self.assertLess(offsets["low"]["cv"], 0.1)
        empty = metrics.run_offsets(P.iloc[0:0], groups)
        self.assertEqual((empty["low"]["spread"], empty["low"]["cv"]), (None, None))

    def test_identified_counts_are_scored_for_replicates_too(self):
        dataset = {"design": "replicates", "runs": [{"run": "a", "group": "g"}, {"run": "b", "group": "g"}]}
        df = pd.DataFrame({"run": ["a", "a", "b"], "precursor": ["p/2", "q/2", "p/2"],
                           "residue_pair": ["X:1 -- X:9", "X:2 -- X:8", "X:1 -- X:9"],
                           "quantity": [10.0, 20.0, 12.0], "evidence": ["identified", "identified", "transferred"]})
        out = evaluate.score(df, dataset, ".", "median-polish")
        self.assertEqual(out["identified_per_run"], {"a": 2, "b": 0})

    def test_centre_runs_removes_a_run_offset_and_keeps_the_rest(self):
        P = self.dilution_matrix(1.0)
        P["h1b"] -= 2.7
        groups = {"low": ["l1a", "l1b", "l1c"], "high": ["h1a", "h1b", "h1c"]}
        offsets = metrics.run_offsets(P, groups)
        offsets["low"]["offsets"]["l1a"] = None
        centred = metrics.centre_runs(P, offsets)
        self.assertLess(metrics.run_offsets(centred, groups)["high"]["spread"], 0.15)
        np.testing.assert_allclose(centred["l1a"], P["l1a"])
        before = metrics.precision(P, groups)["high"]["median_cv_complete"]
        after = metrics.precision(centred, groups)["high"]["median_cv_complete"]
        self.assertLess(after, before)

    def test_dilution_level_checks(self):
        M = self.dilution_matrix(1.0)
        with self.assertRaisesRegex(ValueError, "reference level 2"):
            metrics.dilution(M, self.level_of, 2.0)
        with self.assertRaisesRegex(ValueError, "fewer than 2 runs"):
            metrics.dilution(M, dict(self.level_of, l1c=0.5), 1.0)
        with self.assertRaisesRegex(ValueError, "injections must be 1 or 2"):
            metrics.dilution(M, self.level_of, 1.0, injections=3)

    def test_a_loading_series_has_one_injection_per_level(self):
        rng = np.random.default_rng(5)
        ng = [10, 50, 200, 800]
        runs = [f"load_{n}ng" for n in ng]
        level_of = {r: n / 800 for r, n in zip(runs, ng)}
        rows = {f"P1:{i} -- P1:{i + 100}": [20 + np.log2(level_of[r]) + rng.normal(0, 0.02) for r in runs]
                for i in range(30)}
        M = pd.DataFrame.from_dict(rows, orient="index", columns=runs)
        M.iloc[0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "fewer than 2 runs"):
            metrics.dilution(M, level_of, 1.0)
        d = metrics.dilution(M, level_of, 1.0, injections=1)
        self.assertEqual(d["residue_pairs_at_every_level"], 29)
        self.assertEqual(d["levels"]["0.0125"]["n"], 29)
        self.assertAlmostEqual(d["levels"]["0.0125"]["median_error"], 0.0, delta=0.05)
        self.assertIsNone(d["levels"]["0.0125"]["de_share"], "one value per level tests nothing")
        self.assertEqual(list(d["steps"]), ["0.0125>0.0625", "0.0625>0.25", "0.25>1"])
        self.assertAlmostEqual(d["steps"]["0.0625>0.25"]["median_error"], 0.0, delta=0.05)
        self.assertAlmostEqual(d["slope"], 1.0, delta=0.02)

    def test_the_spread_does_not_see_a_level_that_delivered_less(self):
        err = np.array([-0.3, -0.1, 0.0, 0.1, 0.3])
        s, shifted = metrics._summary(err), metrics._summary(err - 1.5)
        self.assertEqual(s["spread"], 0.1)
        self.assertEqual(shifted["spread"], s["spread"])
        self.assertEqual(shifted["median_error"], -1.5)
        self.assertLessEqual(shifted["spread_ci95"][0], 0.1)
        self.assertIsNone(metrics._summary([])["spread"])

    def test_run_shifts(self):
        runs = ["a", "b", "c"]
        M = pd.DataFrame({"a": [20.0, 21.0, 22.0], "b": [21.0, 22.0, 23.0], "c": [19.0, 20.0, np.nan]},
                         index=["k1", "k2", "k3"])
        shift = metrics.run_shifts(M, runs)
        self.assertEqual([round(float(shift[r]), 6) for r in runs], [0.0, 1.0, -1.0])
        centred = M - shift
        self.assertAlmostEqual(centred.loc["k1", "b"], centred.loc["k1", "a"])
        self.assertAlmostEqual(centred.loc["k1", "c"], centred.loc["k1", "a"])
        with self.assertRaises(ValueError):
            metrics.run_shifts(pd.DataFrame({"a": [1.0], "b": [np.nan], "c": [np.nan]}), runs)

    def test_slope_two_levels(self):
        level_of = dict(self.level_of, l1c=0.5)
        runs = self.runs + ["m1a"]
        level_of["m1a"] = 0.5
        M = pd.DataFrame({r: [20 + 0.5 * np.log2(level_of[r]) + 0.01 * k for k in range(10)] for r in runs},
                         index=[f"P1:{k} -- P1:{k + 50}" for k in range(10)])
        self.assertAlmostEqual(metrics.dilution(M, level_of, 1.0)["slope"], 0.5, places=3)

    def test_precision(self):
        df = pd.concat([long_table([100, 120, 80], ["a", "b", "c"], precursor="x/3"),
                        long_table([5, None, None], ["a", "b", "c"], rp="P1:1 -- P1:2", precursor="y/3")])
        M = metrics.log_matrix(df, ["a", "b", "c"])
        p = metrics.precision(M, {"g": ["a", "b", "c"]})["g"]
        self.assertEqual((p["quantified"], p["complete"], p["completeness"]), (2, 1, 0.5))
        self.assertAlmostEqual(p["median_cv_complete"], 0.2, places=6)
        solo = metrics.precision(M, {"solo": ["a"]})["solo"]
        self.assertEqual((solo["complete"], solo["median_cv_complete"], solo["median_cv_2plus"]), (2, None, None))
        json.dumps(solo, allow_nan=False)

    def test_empty_table(self):
        empty = long_table([], [])
        M = metrics.log_matrix(empty.reindex(columns=["run", "precursor", "residue_pair", "quantity", "evidence"]), ["a", "b"])
        self.assertEqual(M.shape, (0, 2))
        self.assertEqual(metrics.depth(pd.DataFrame(columns=["run", "precursor", "residue_pair", "quantity", "evidence"]), M)["residue_pairs"], 0)

    def test_step_errors_carry_a_reproducible_bootstrap_interval(self):
        rng = np.random.default_rng(3)
        err = rng.normal(0.2, 0.3, 80)
        a, b = metrics._summary(err), metrics._summary(err)
        self.assertEqual(a, b)
        lo, hi = a["median_error_ci95"]
        self.assertTrue(lo < a["median_error"] < hi)
        self.assertLess(hi - lo, 0.3)
        self.assertEqual(metrics._summary([])["median_error_ci95"], None)

    def test_same_peak_steps_compare_two_tools_on_the_values_both_measure(self):
        level_of = {f"l{lvl}_{k}": lvl for lvl in (0.5, 1.0) for k in range(3)}
        rows_a, rows_b = [], []
        for i in range(10):
            for run, lvl in level_of.items():
                base = dict(run=run, precursor=f"p{i}", residue_pair="X:1 -- X:9", evidence="identified",
                            alpha_peptide="AKB", alpha_site=2, beta_peptide=f"CK{i}", beta_site=2, charge=3,
                            mono_mz=600.0 + i)
                rows_a.append(dict(base, quantity=2 ** (20 + np.log2(lvl)), apex_rt_s=100.0 + i))
                stretched = 2 ** (20 + 1.5 * np.log2(lvl))
                rows_b.append(dict(base, beta_peptide=f"CK{i}", alpha_peptide="AKB", quantity=stretched,
                                   apex_rt_s=101.0 + i, rt_start_s=95.0 + i, rt_stop_s=106.0 + i))
        a, b = pd.DataFrame(rows_a), pd.DataFrame(rows_b)
        out = metrics.same_peak_steps(a, b, level_of)
        self.assertEqual((out["rows"], out["precursors"]), (60, 10))
        step = out["steps"]["0.5>1"]
        self.assertAlmostEqual(step["a"]["median_error"], 0.0, places=6)
        self.assertAlmostEqual(step["b"]["median_error"], 0.5, places=6)
        c = step["contrast"]
        self.assertEqual(c["n"], 10)
        self.assertAlmostEqual(c["median_error_difference"], -0.5, places=6)
        self.assertAlmostEqual(c["median_error_difference_ci95"][0], -0.5, places=6)
        self.assertAlmostEqual(c["median_error_difference_ci95"][1], -0.5, places=6)
        elsewhere = b.assign(rt_start_s=b.rt_start_s + 60.0, rt_stop_s=b.rt_stop_s + 60.0)
        self.assertEqual(metrics.same_peak_steps(a, elsewhere, level_of)["rows"], 0)
        twice = pd.concat([b, b.assign(precursor=b.precursor + "x")])
        self.assertEqual(metrics.same_peak_steps(a, twice, level_of)["rows"], 0, "a precursor twice in a run is ambiguous")
        with self.assertRaisesRegex(ValueError, "same peak"):
            metrics.same_peak_steps(a.drop(columns="charge"), b, level_of)
        oxidised = b.assign(mono_mz=b.mono_mz + 15.9949 / 3)
        out = metrics.same_peak_steps(a, oxidised, level_of)
        self.assertEqual((out["rows"], out["pairs_of_other_forms"]), (0, 60), "another modified form is no match")
        both_forms = pd.concat([b, oxidised.assign(quantity=1.0)])
        out = metrics.same_peak_steps(a, both_forms, level_of)
        self.assertEqual((out["rows"], out["pairs_of_other_forms"]), (60, 60))
        self.assertAlmostEqual(out["steps"]["0.5>1"]["b"]["median_error"], 0.5, places=6,
                               msg="each form of b is its own precursor")

    def test_step_errors_are_the_residue_pairs_behind_the_steps(self):
        M = self.dilution_matrix(1.0)
        e = metrics.step_errors(M, self.level_of)["0.25>1"]
        d = metrics.dilution(M, self.level_of, 1.0)["steps"]["0.25>1"]
        self.assertEqual(len(e), d["n"])
        self.assertAlmostEqual(float(e.median()), d["median_error"], places=4)

    def test_two_forms_in_adjacent_bins_do_not_count_one_injection_twice(self):
        level_of = {f"l{lvl}_{k}": lvl for lvl in (0.5, 0.9) for k in range(3)}
        measured = [r for r in level_of if not r.endswith("_2")]
        base = dict(precursor="p", residue_pair="X:1 -- X:9", evidence="identified", alpha_peptide="AKB",
                    alpha_site=2, beta_peptide="CKD", beta_site=2, charge=3, apex_rt_s=100.0,
                    rt_start_s=95.0, rt_stop_s=106.0)
        a = pd.DataFrame([dict(base, run=r, mono_mz=1000.004, quantity=2 ** (20 + np.log2(level_of[r])))
                          for r in measured])
        b = pd.DataFrame([dict(base, run=r, mono_mz=mz, quantity=2 ** (20 + factor * np.log2(level_of[r])))
                          for r in measured for mz, factor in ((1000.004, 1.0), (1000.013, 3.0))])
        out = metrics.same_peak_steps(a, b, level_of, injections=3)
        self.assertEqual((out["rows"], out["ambiguous_pairs"]), (0, 8), "one andes row matches two forms")
        self.assertEqual(out["steps"]["0.5>0.9"]["a"]["n"], 0)
        unique = b[b["mono_mz"] == 1000.004]
        out = metrics.same_peak_steps(a, unique, level_of, injections=3)
        self.assertEqual(out["steps"]["0.5>0.9"]["a"]["n"], 0, "two measured runs are not three injections")
        out = metrics.same_peak_steps(a, unique, level_of, injections=2)
        self.assertEqual((out["rows"], out["steps"]["0.5>0.9"]["a"]["n"]), (4, 1))

    def test_a_measured_mz_that_moves_between_levels_does_not_split_a_precursor(self):
        """One precursor of `a`, measured at 500.004 at one level and at 500.006 at the other:
        two sides of a 0.01 bin, one precursor and one step."""
        level_of = {f"l{lvl}_{k}": lvl for lvl in (0.5, 1.0) for k in range(2)}
        base = dict(precursor="p", residue_pair="X:1 -- X:9", evidence="identified", alpha_peptide="AKB",
                    alpha_site=2, beta_peptide="CKD", beta_site=2, charge=3, apex_rt_s=100.0,
                    rt_start_s=95.0, rt_stop_s=106.0)
        a = pd.DataFrame([dict(base, run=r, mono_mz=500.004 if lvl == 0.5 else 500.006,
                               quantity=2 ** (20 + np.log2(lvl))) for r, lvl in level_of.items()])
        b = pd.DataFrame([dict(base, run=r, precursor="q", mono_mz=500.005,
                               quantity=2 ** (20 + 2 * np.log2(lvl))) for r, lvl in level_of.items()])
        out = metrics.same_peak_steps(a, b, level_of)
        self.assertEqual((out["rows"], out["precursors"], out["ambiguous_pairs"]), (4, 1, 0))
        step = out["steps"]["0.5>1"]
        self.assertEqual((step["a"]["n"], step["b"]["n"]), (1, 1))
        self.assertAlmostEqual(step["a"]["median_error"], 0.0, places=6)
        self.assertAlmostEqual(step["b"]["median_error"], 1.0, places=6)

    def test_same_peak_against_a_reference_level(self):
        level_of = {f"l{lvl}_{k}": lvl for lvl in (0.25, 0.5, 1.0) for k in range(3)}
        rows_a, rows_b = [], []
        for i in range(10):
            for run, lvl in level_of.items():
                base = dict(run=run, precursor=f"p{i}", residue_pair="X:1 -- X:9", evidence="identified",
                            alpha_peptide="AKB", alpha_site=2, beta_peptide=f"CK{i}", beta_site=2, charge=3,
                            mono_mz=600.0 + i)
                rows_a.append(dict(base, quantity=2 ** (20 + np.log2(lvl)), apex_rt_s=100.0 + i))
                rows_b.append(dict(base, quantity=2 ** (20 + 1.5 * np.log2(lvl)), apex_rt_s=101.0 + i,
                                   rt_start_s=95.0 + i, rt_stop_s=106.0 + i))
        out = metrics.same_peak_against(pd.DataFrame(rows_a), pd.DataFrame(rows_b), level_of, 1.0)
        self.assertEqual(list(out), ["0.25", "0.5"])
        self.assertAlmostEqual(out["0.25"]["a"]["median_error"], 0.0, places=6)
        self.assertAlmostEqual(out["0.25"]["b"]["median_error"], 1.0, places=6, msg="1.5 x log2(4) against log2(4)")
        self.assertAlmostEqual(out["0.25"]["contrast"]["median_error_difference"], -1.0, places=6)

    def test_a_paired_contrast_sees_a_shift_that_marginal_intervals_hide(self):
        rng = np.random.default_rng(1)
        shared = pd.Series(rng.uniform(-1, 1, 80), index=[f"k{i}" for i in range(80)])
        c = metrics.paired_contrast(shared + 0.05, shared)
        self.assertEqual(c["n"], 80)
        self.assertAlmostEqual(c["median_error_difference_ci95"][0], 0.05, places=6)
        self.assertAlmostEqual(c["median_error_difference_ci95"][1], 0.05, places=6)
        a_marginal = metrics._summary((shared + 0.05).to_numpy())["median_error_ci95"]
        b_marginal = metrics._summary(shared.to_numpy())["median_error_ci95"]
        self.assertLess(a_marginal[0], b_marginal[1], "the marginal intervals overlap")
        self.assertEqual(metrics.paired_contrast(shared.iloc[:0], shared)["n"], 0)
        twice = pd.concat([shared, shared.iloc[:5] + 9.0])
        self.assertEqual(metrics.paired_contrast(twice, shared)["median_error_difference"], 0.0)

    def test_identified_per_run_counts_identified_rows_and_names_every_run(self):
        df = pd.DataFrame({"run": ["a", "a", "b", "b"], "evidence": ["identified", "identified", "transferred", "identified"]})
        self.assertEqual(metrics.identified_per_run(df, ["a", "b", "c"]), {"a": 2, "b": 1, "c": 0})

    def test_rollups(self):
        df = pd.concat([long_table([100, 120, 80], ["a", "b", "c"], precursor="x/3"),
                        long_table([200, 240, None], ["a", "b", "c"], precursor="x/4")])
        S = metrics.log_matrix(df, ["a", "b", "c"], rollup="sum")
        self.assertAlmostEqual(2 ** S.loc["P1:3 -- P1:11", "a"], 300)
        self.assertAlmostEqual(2 ** S.loc["P1:3 -- P1:11", "c"], 80)
        P = metrics.log_matrix(df, ["a", "b", "c"])
        self.assertTrue(np.isfinite(P.to_numpy()).all())
        self.assertGreater(P.loc["P1:3 -- P1:11", "b"], P.loc["P1:3 -- P1:11", "a"])
        with self.assertRaises(ValueError):
            metrics.log_matrix(df, ["a"], rollup="mean")

    def test_null_calls(self):
        rng = np.random.default_rng(1)
        runs = [f"r{i}" for i in range(10)]
        M = pd.DataFrame(20 + rng.normal(0, 0.3, (200, 10)), columns=runs, index=[f"k{i}" for i in range(200)])
        out = metrics.null_calls(M, {"rep": runs})["rep"]
        self.assertEqual(out["tested"], 200)
        self.assertEqual(out["false_calls"], 0)
        shifted = M.copy()
        shifted[metrics.split_halves(runs)[0]] += 2.0
        self.assertEqual(metrics.null_calls(shifted, {"rep": runs})["rep"]["false_calls"], 200)

    def test_null_calls_under_drift(self):
        rng = np.random.default_rng(3)
        runs = [f"r{i}" for i in range(8)]
        self.assertEqual(metrics.split_halves(runs), (["r0", "r3", "r4", "r7"], ["r1", "r2", "r5", "r6"]))
        drift = 0.3 * np.arange(8)
        M = pd.DataFrame(20 + drift + rng.normal(0, 0.01, (200, 8)), columns=runs, index=[f"k{i}" for i in range(200)])
        self.assertEqual(metrics.null_calls(M, {"rep": runs})["rep"]["false_calls"], 0)

    def test_missing_values_of_nearly_complete_residue_pairs_by_level(self):
        runs = ["a1", "a2", "b1", "b2"]
        level_of = {"a1": 0.1, "a2": 0.1, "b1": 1.0, "b2": 1.0}
        M = pd.DataFrame({"a1": [1.0, np.nan, np.nan, np.nan], "a2": [1.0, np.nan, 1.0, np.nan],
                          "b1": [1.0, 1.0, 1.0, np.nan], "b2": [1.0, 1.0, 1.0, 1.0]},
                         index=["full", "two", "one", "only"])
        out = metrics.missing_by_level(M, level_of)
        self.assertEqual(out["complete"], 1)
        self.assertEqual(out["residue_pairs"], 3, "a pair three runs short is nearly complete, a full one is not")
        self.assertEqual(out["missing"], {"0.1": 5, "1": 1})

    def test_transfers(self):
        df = pd.DataFrame({
            "run": ["lib", "lib", "lib", "lib", "all"],
            "residue_pair": ["A:1 -- A:2", "B:1 -- B:2", "B:3 -- B:4", "B:1 -- B:2", "B:1 -- B:2"],
            "evidence": ["transferred", "transferred", "transferred", "identified", "transferred"],
            "quant_q": [0.001, 0.02, 0.001, np.nan, 0.001],
        })
        absent = lambda r: None if r["run"] == "all" else r["residue_pair"].startswith("B")  # noqa: E731
        t = metrics.transfers(df, absent)
        self.assertEqual((t["transferred"], t["false_transfers"], t["identified_absent"]), (3, 2, 1))
        self.assertAlmostEqual(t["false_transfer_rate"], 0.6667, places=4)
        self.assertEqual(t["at_quant_q"]["0.01"], {"transferred": 2, "false_transfers": 1, "false_transfer_rate": 0.5})


class Arms(unittest.TestCase):
    def test_filters(self):
        base, f = evaluate.parse_kind("skyline?min_isotope_dotp=0.9&evidence=identified")
        self.assertEqual((base, f), ("skyline", {"min_isotope_dotp": "0.9", "evidence": "identified"}))
        df = pd.DataFrame({"evidence": ["identified", "transferred", "transferred"],
                           "quant_q": [np.nan, 0.001, 0.2]})
        self.assertEqual(len(evaluate.apply_filters(df, {"max_quant_q": "0.01"})), 2)
        lost = pd.DataFrame({"evidence": ["identified", "transferred", "transferred"],
                             "quant_q": [np.nan, 0.01, np.nan]})
        kept = evaluate.apply_filters(lost, {"max_quant_q": "0.05"})
        self.assertEqual(list(kept["evidence"]), ["identified", "transferred"],
                         "a transfer without a q-value lost to its decoy")
        self.assertEqual(len(evaluate.apply_filters(lost, {"min_quant_q": "0"})), 2)
        with self.assertRaises(ValueError):
            evaluate.apply_filters(df, {"min_idotp": "0.9"})
        with self.assertRaisesRegex(ValueError, "identifed"):
            evaluate.apply_filters(df, {"evidence": "identifed"})

    def test_transfer_scoped_filters_keep_every_identification(self):
        df = pd.DataFrame({"evidence": ["identified", "identified", "transferred", "transferred"],
                           "feature_score": [0.001, 0.5, 0.002, 0.3]})
        kept = evaluate.apply_filters(df, {"transferred_min_feature_score": "0.01"})
        self.assertEqual(list(kept["feature_score"]), [0.001, 0.5, 0.3])
        self.assertEqual(len(evaluate.apply_filters(df, {"min_feature_score": "0.01"})), 2)
        self.assertEqual(len(evaluate.apply_filters(df, {"transferred_max_feature_score": "0.01"})), 3)
        with self.assertRaises(ValueError):
            evaluate.apply_filters(df, {"transferred_min_score": "0.1"})

    def test_match_runs(self):
        dataset = {"runs": [{"run": "HSA_BS3_1x_DDA_001"}]}
        df = pd.DataFrame({"run": ["/x/hsa-bs3-1x-dda-001.mzML", "other"]})
        kept, dropped = design.match_runs(df, dataset)
        self.assertEqual(list(kept["run"]), ["HSA_BS3_1x_DDA_001"])
        self.assertEqual(dropped, ["other"])
        windows = pd.DataFrame({"run": [r"C:\\data\\HSA_BS3_1x_DDA_001.raw"]})
        self.assertEqual(list(design.match_runs(windows, dataset)[0]["run"]), ["HSA_BS3_1x_DDA_001"])
        twice = pd.DataFrame({"run": ["HSA_BS3_1x_DDA_001.raw", "HSA-BS3-1x-DDA-001.mzML"]})
        with self.assertRaisesRegex(ValueError, "more than once"):
            design.match_runs(twice, dataset)


class RejectedTransfers(unittest.TestCase):
    """A transfer the tool rejected is not a transfer of the tool: one true transfer that was
    accepted and one into a run where the residue pair cannot be, which lost to its decoy."""

    def table(self, tmp):
        df = pd.DataFrame({
            "run": ["lib", "lib"], "precursor": ["p1", "p2"],
            "residue_pair": ["A:1 -- A:2", "B:1 -- B:2"], "quantity": [5.0, 7.0],
            "evidence": ["transferred", "transferred"],
            "accepted": [True, False], "quant_q": [0.01, np.nan]})
        path = Path(tmp) / "features.parquet"
        df.to_parquet(path)
        return path

    def rate(self, kind, path):
        df, _ = evaluate.read_arm(kind, path, {"name": "x"}, ".")
        return metrics.transfers(df, lambda r: r["residue_pair"].startswith("B"))

    def test_the_default_arm_scores_the_accepted_transfers(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = self.rate("table", self.table(tmp))
            self.assertEqual((t["transferred"], t["false_transfers"], t["false_transfer_rate"]), (1, 0, 0.0))

    def test_every_attempt_is_a_view_of_its_own_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = self.table(tmp)
            t = self.rate("table-attempts", path)
            self.assertEqual((t["transferred"], t["false_transfer_rate"]), (2, 0.5))
            filtered = self.rate("table-attempts?max_quant_q=0.05", path)
            self.assertEqual((filtered["transferred"], filtered["false_transfer_rate"]), (1, 0.0),
                             "a q-value filter does not keep a transfer without a q-value")


class AnotherLinker(unittest.TestCase):
    """Runs of the same library cross-linked with another reagent hold none of the searched
    cross-links: every transfer into them is false, whatever its residue pair, and the share of
    them among the accepted transfers at a q-value limit is a lower bound of the false share.
    Run `own` has the truth of the library, where `B:1 -- B:2` is not a library pair; run
    `other` has the truth `none`."""
    MANIFEST = [{"name": "toy", "design": "absence", "fasta": {"file": "x.fasta"},
                 "runs": [{"run": "own", "truth": "lib:toy"}, {"run": "other", "truth": "none"}]}]

    def setUp(self):
        ev = design._xl_eval(".")
        truth = ev.LibTruth.__new__(ev.LibTruth)
        truth.is_true = lambda r: r.alpha_peptide == "AK"
        ev.truth_for = lambda spec: truth
        self.loader, design._xl_eval = design._xl_eval, lambda data_dir: ev

    def tearDown(self):
        design._xl_eval = self.loader

    def rows(self):
        def row(run, key, peptide, evidence, q):
            return {"run": run, "precursor": f"{peptide}/3", "residue_pair": key, "quantity": 5.0,
                    "evidence": evidence, "quant_q": q, "alpha_peptide": peptide, "alpha_site": 2,
                    "beta_peptide": peptide, "beta_site": 2}
        return pd.DataFrame([
            row("own", "A:1 -- A:2", "AK", "identified", np.nan),
            row("own", "A:1 -- A:2", "AK", "transferred", 0.01),
            row("own", "B:1 -- B:2", "BK", "transferred", 0.2),
            row("other", "A:1 -- A:2", "AK", "transferred", 0.05),
            row("other", "A:1 -- A:2", "AK", "identified", np.nan),
            row("other", "C:1 -- C:2", "AK", "transferred", 0.5),
        ])

    def test_the_runs_of_a_design_without_a_dataset_entry_keep_their_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp, "m.json")
            manifest.write_text(json.dumps(self.MANIFEST))
            self.assertEqual([r["run"] for r in design.load("toy", manifest)["runs"]], ["own", "other"])

    def test_every_value_in_a_run_of_another_linker_is_absent(self):
        absent = design.absence(self.MANIFEST[0], ".")
        flags = [absent(r) for _, r in self.rows().iterrows()]
        self.assertEqual(flags, [False, False, True, True, True, True])

    def test_an_unresolved_group_is_absent_only_when_no_site_is_in_the_library(self):
        """The library pair is AKAKA linked at K4 to GKQ at K2. A group whose sites are not
        resolved, with K2/K2 as its representative and only candidate, may still be the library
        cross-link, so it is not false; resolved at K2/K2 it is, and so is an unresolved group of
        a peptide pair that is no library pair at any site."""
        ev = design._xl_eval(".")
        ev.truth_for("lib:toy").is_true = lambda r: (r.alpha_peptide, r.alpha_site, r.beta_peptide, r.beta_site) == (
            "AKAKA", 4, "GKQ", 2)
        absent = design.absence(self.MANIFEST[0], ".")

        def row(resolved, beta="GKQ"):
            return {"run": "own", "residue_pair": "P1:3 -- P2:2", "alpha_peptide": "AKAKA", "alpha_site": 2,
                    "beta_peptide": beta, "beta_site": 2, "site_resolved": resolved,
                    "site_candidates": "sp|P1|ONE:3 -- sp|P2|TWO:2"}
        self.assertFalse(absent(row(False)))
        self.assertFalse(absent(row(np.False_)), "the flag as Parquet gives it")
        self.assertTrue(absent(row(True)), "a resolved group is its representative")
        self.assertTrue(absent(row(False, beta="GRQ")))

    def test_reported_values_are_not_swept_and_candidates_are(self):
        """Four transfers, the threshold of the run 0.05: present at q 0.02 (accepted), absent at
        0.10 (above the threshold), absent at 0.03 (lost its peak to another group) and absent at
        0.01 (accepted). The reported values are the two accepted ones, counted at the run's
        threshold only; the candidates are all four, at every limit."""
        manifest = [dict(self.MANIFEST[0], search={"xl": "DSSO", "xl_fdr": 0.01, "transfer_fdr": 0.05})]

        def row(run, peptide, q, accepted, claimed_by=None):
            return {"run": run, "precursor": f"{peptide}{q}/3", "residue_pair": "A:1 -- A:2", "quantity": 5.0,
                    "evidence": "transferred", "quant_q": q, "accepted": accepted, "claimed_by": claimed_by,
                    "alpha_peptide": peptide, "alpha_site": 2, "beta_peptide": peptide, "beta_site": 2}
        rows = pd.DataFrame([row("own", "AK", 0.02, True), row("other", "AK", 0.10, False),
                             row("other", "AK", 0.03, False, claimed_by="g7"), row("other", "AK", 0.01, True)])
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(manifest))
            rows.to_parquet(Path(tmp, "f.parquet"))
            with contextlib.redirect_stderr(io.StringIO()):
                evaluate.main(["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")),
                               "--arm", "reported:table:f.parquet", "--arm", "candidates:table-attempts:f.parquet",
                               "--out", str(Path(tmp, "r.json"))])
            r = json.loads(Path(tmp, "r.json").read_text())
        reported = r["arms"]["reported"]["own"]["transfers"]
        self.assertEqual((reported["transferred"], reported["false_transfers"]), (2, 1))
        self.assertNotIn("at_quant_q", reported, "the values of a run at 0.05 say nothing about 0.2")
        self.assertEqual(reported["view"], "reported values")
        candidates = r["arms"]["candidates"]["own"]["transfers"]
        at = {lim: (v["transferred"], v["false_transfers"]) for lim, v in candidates["at_quant_q"].items()}
        self.assertEqual((at["0.01"], at["0.05"], at["0.2"]), ((1, 1), (3, 2), (4, 3)))
        self.assertTrue(candidates["view"].startswith("candidates"))

    def test_false_transfers_are_counted_at_each_limit_and_per_run(self):
        t = metrics.transfers(self.rows(), design.absence(self.MANIFEST[0], "."), metrics.ABSENCE_Q_LEVELS)
        self.assertEqual((t["transferred"], t["false_transfers"], t["identified_absent"]), (4, 3, 1))
        at = {lim: (v["transferred"], v["false_transfers"]) for lim, v in t["at_quant_q"].items()}
        self.assertEqual(at["0.01"], (1, 0))
        self.assertEqual(at["0.05"], (2, 1))
        self.assertEqual(at["0.2"], (3, 2))
        self.assertEqual(at["1"], (4, 3))
        self.assertEqual(t["by_run"]["other"],
                         {"transferred": 2, "false_transfers": 2, "identified": 1, "identified_absent": 1})
        self.assertEqual(t["by_run"]["own"]["false_transfers"], 1)


class OtherLibrary(unittest.TestCase):
    """Two libraries, one per run: run `a` holds the pairs of library one (peptide AK), run `b`
    those of library two (BK). A transfer of BK into `a` is a false peak; one of CK, in neither
    library, is a wrong identification as well. The identity truth (either library) tells them
    apart."""
    MANIFEST = [{"name": "toy", "design": "absence", "fasta": {"file": "x.fasta"},
                 "runs": [{"run": "a", "truth": "lib:one", "identity_truth": "lib:one+lib:two"},
                          {"run": "b", "truth": "lib:two", "identity_truth": "lib:one+lib:two"}]}]

    def setUp(self):
        ev = design._xl_eval(".")

        def truth_for(spec):
            truth = ev.LibTruth.__new__(ev.LibTruth)
            peptide = {"lib:one": "AK", "lib:two": "BK"}[spec]
            truth.is_true = lambda r: r.alpha_peptide == peptide
            return truth
        ev.truth_for = truth_for
        self.loader, design._xl_eval = design._xl_eval, lambda data_dir: ev

    def tearDown(self):
        design._xl_eval = self.loader

    def test_false_peaks_and_wrong_identities_are_counted_apart(self):
        def row(run, peptide):
            return {"run": run, "precursor": f"{peptide}/3", "residue_pair": f"{peptide[0]}:1 -- {peptide[0]}:2",
                    "quantity": 5.0, "evidence": "transferred", "accepted": True, "alpha_peptide": peptide,
                    "alpha_site": 2, "beta_peptide": peptide, "beta_site": 2}
        rows = pd.DataFrame([row("a", "AK"), row("a", "BK"), row("a", "CK"), row("b", "BK"), row("b", "AK")])
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(self.MANIFEST))
            rows.to_parquet(Path(tmp, "f.parquet"))
            with contextlib.redirect_stderr(io.StringIO()):
                evaluate.main(["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")),
                               "--arm", "andes:table:f.parquet", "--out", str(Path(tmp, "r.json"))])
            own = json.loads(Path(tmp, "r.json").read_text())["arms"]["andes"]["own"]
        self.assertEqual((own["transfers"]["transferred"], own["transfers"]["false_transfers"]), (5, 3))
        self.assertEqual(own["identities"]["false_transfers"], 1)
        self.assertEqual(own["identities"]["by_run"]["a"]["false_transfers"], 1)


class RunnerThresholds(unittest.TestCase):
    """The runner passes the dataset's transfer threshold to the quantification step and runs one
    more quantification step per threshold of the sweep, each with its own output."""

    def test_one_quantification_step_per_threshold(self):
        from xlq import andes as runner
        manifest = [{"name": "toy", "design": "absence", "fasta": {"file": "x.fasta"},
                     "search": {"xl": "DSSO", "xl_fdr": 0.01, "transfer_fdr": 0.05, "transfer_fdr_sweep": [0.2]},
                     "runs": [{"run": "r1", "truth": "none"}]}]
        commands = {}

        def fake(cmd, log):
            commands[Path(log).stem] = [str(c) for c in cmd]
            pin = [c for i, c in enumerate(cmd) if i and cmd[i - 1] == "--output-pin"]
            if pin:
                Path(str(pin[0]).removesuffix(".pin") + ".xl.features.parquet").write_bytes(b"x")
            return {"exit": 0, "wall_s": 0.0}

        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(manifest))
            Path(tmp, "raw").mkdir()
            Path(tmp, "raw", "r1.raw").write_bytes(b"x")
            binary = Path(tmp, "andes")
            binary.write_text("#!/bin/sh\necho andes 0\n")
            binary.chmod(0o755)
            measured, runner.run_measured = runner.run_measured, fake
            try:
                with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                    runner.main(["--dataset", "toy", "--data", tmp, "--andes", str(binary), "--tag", "t",
                                 "--manifest", str(Path(tmp, "m.json")), "--commit", "c"])
            finally:
                runner.run_measured = measured
            record = json.loads(Path(tmp, "results", "t", "toy", "run.json").read_text())
        self.assertEqual(list(commands), ["search", "fdr", "quant", "quant_t0.2"])

        def threshold(cmd):
            return [cmd[i + 1] for i, c in enumerate(cmd) if c == "--quant-transfer-fdr"]
        self.assertEqual(threshold(commands["quant"]), ["0.05"])
        self.assertEqual(threshold(commands["quant_t0.2"]), ["0.2"])
        self.assertTrue(commands["quant_t0.2"][commands["quant_t0.2"].index("--output-pin") + 1].endswith("quant_t0.2.pin"))
        self.assertEqual(list(record["sweep_features_sha256"]), ["0.2"])
        self.assertNotIn("--sdrf", commands["quant"], "no sample field, no SDRF")

    def test_the_runs_of_one_sample_share_a_source_name_in_the_sdrf_of_the_quantification(self):
        from xlq import andes as runner
        runs = [{"run": "a1", "level": 0.1}, {"run": "a2", "level": 0.1}, {"run": "b1", "level": 1.0},
                {"run": "c1"}]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp, "s.sdrf.tsv")
            runner.write_samples_sdrf(path, runs, [Path(tmp, f"{r['run']}.raw") for r in runs], "level")
            rows = [line.split("\t") for line in path.read_text().splitlines()]
        self.assertEqual(rows[0], ["source name", "comment[label]", "comment[data file]"])
        self.assertEqual([(r[0], r[2]) for r in rows[1:]],
                         [("level=0.1", "a1.raw"), ("level=0.1", "a2.raw"), ("level=1.0", "b1.raw"),
                          ("run=c1", "c1.raw")])

    def test_a_wrong_binary_path_is_an_error_before_any_output(self):
        from xlq import andes as runner
        manifest = [{"name": "toy", "design": "absence", "fasta": {"file": "x.fasta"},
                     "search": {"xl": "DSSO", "xl_fdr": 0.01}, "runs": [{"run": "r1", "truth": "none"}]}]
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(manifest))
            Path(tmp, "raw").mkdir()
            Path(tmp, "raw", "r1.raw").write_bytes(b"x")
            with self.assertRaises(SystemExit) as stop:
                runner.main(["--dataset", "toy", "--data", tmp, "--andes", str(Path(tmp, "no-andes")), "--tag", "t",
                             "--manifest", str(Path(tmp, "m.json"))])
            self.assertIn("--andes", str(stop.exception))
            self.assertFalse(Path(tmp, "results").exists())


class RunMeasured(unittest.TestCase):
    """Every step record has the keys the rendered cost table reads, measured or null."""

    def test_a_step_records_its_exit_code_time_and_memory(self):
        from xlq import andes as runner
        with tempfile.TemporaryDirectory() as tmp:
            usage = runner.run_measured([sys.executable, "-c", "pass"], Path(tmp, "step.log"))
        self.assertEqual(usage["exit"], 0)
        self.assertEqual(set(usage), {"exit", "wall_s", "cpu_s", "max_rss_mb"})
        if hasattr(os, "wait4"):
            self.assertGreater(usage["max_rss_mb"], 0)

    def test_without_wait4_cpu_time_and_memory_are_null_and_rendered_as_a_dash(self):
        import importlib.util
        from xlq import andes as runner
        saved = getattr(os, "wait4", None)
        if saved is not None:
            del os.wait4
        try:
            with tempfile.TemporaryDirectory() as tmp:
                usage = runner.run_measured([sys.executable, "-c", "pass"], Path(tmp, "step.log"))
        finally:
            if saved is not None:
                os.wait4 = saved
        self.assertEqual((usage["exit"], usage["cpu_s"], usage["max_rss_mb"]), (0, None, None))
        spec = importlib.util.spec_from_file_location("render", Path(__file__).resolve().parents[3] / "render.py")
        render = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(render)
        text = render.xlq_andes_run({"xl_quant_hsa_dilution_andes_run": {"steps": {"search": usage}}})
        self.assertEqual(text.splitlines()[-1].split("|")[3:5], [" — ", " — "])


class Fetch(unittest.TestCase):
    def test_an_unknown_dataset_name_is_an_error(self):
        from xlq import fetch
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()) as err:
            with self.assertRaises(SystemExit) as stop:
                fetch.main([tmp, "--only", "hsa_dilutoin", "--references-only"])
        self.assertEqual(stop.exception.code, 2)
        self.assertIn("unknown dataset(s) hsa_dilutoin", err.getvalue())

    def test_references_are_the_published_entries_with_a_url(self):
        from unittest import mock
        from xlq import fetch
        got = []
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(fetch, "small", lambda url, path: got.append((url, path))):
            fetch.main([tmp, "--references-only"])
        datasets = json.loads((Path(fetch.HERE) / "datasets.json").read_text(encoding="utf-8"))
        references = {e["url"] for d in datasets for e in d.get("published", {}).values() if isinstance(e, dict) and "url" in e}
        self.assertTrue(references)
        self.assertLessEqual(references, {url for url, _ in got})


class UnresolvedSites(unittest.TestCase):
    """Accepted values whose link sites are not resolved are not quantities of a residue pair:
    site A stays at 100 and site B goes from 100 to 900, and the one peak both share goes from
    200 to 1000 under the representative key of A."""

    def table(self, tmp, with_resolved_pair=False):
        rows = {
            "run": ["r1", "r2"], "precursor": ["shared/3#1", "shared/3#1"],
            "residue_pair": ["A:10 -- X:5", "A:10 -- X:5"], "quantity": [200.0, 1000.0],
            "evidence": ["identified", "identified"], "accepted": [True, True],
            "site_resolved": [False, False]}
        df = pd.DataFrame(rows)
        if with_resolved_pair:
            df = pd.concat([df, pd.DataFrame({
                "run": ["r1", "r2"], "precursor": ["other/3", "other/3"],
                "residue_pair": ["C:1 -- C:9", "C:1 -- C:9"], "quantity": [50.0, 50.0],
                "evidence": ["identified", "transferred"], "accepted": [True, True],
                "site_resolved": [True, True]})], ignore_index=True)
        path = Path(tmp) / "features.parquet"
        df.to_parquet(path)
        return path

    def test_the_default_arm_has_no_residue_pair_for_them(self):
        with tempfile.TemporaryDirectory() as tmp:
            df, counts = evaluate.read_arm("table", self.table(tmp), {"name": "x"}, ".")
            self.assertEqual(len(df), 0)
            self.assertEqual((counts["site_unresolved"], counts["residue_pairs_only_unresolved"]), (2, 1))
            M = metrics.log_matrix(df, ["r1", "r2"], "sum")
            self.assertEqual(len(M), 0, "no five-fold change of a residue pair that was not measured")

    def test_they_are_dropped_before_roll_up_and_counted(self):
        with tempfile.TemporaryDirectory() as tmp:
            df, counts = evaluate.read_arm("table", self.table(tmp, with_resolved_pair=True), {"name": "x"}, ".")
            self.assertEqual(sorted(set(df["residue_pair"])), ["C:1 -- C:9"])
            self.assertEqual((counts["site_unresolved"], counts["residue_pairs_only_unresolved"]), (2, 1))
            self.assertNotIn("site_unresolved_scored", counts)
            M = metrics.log_matrix(df, ["r1", "r2"], "sum")
            self.assertEqual(list(M.index), ["C:1 -- C:9"])
            self.assertAlmostEqual(float(M.loc["C:1 -- C:9", "r2"] - M.loc["C:1 -- C:9", "r1"]), 0.0)

    def test_the_peptide_pair_level_is_a_diagnostic_view_of_its_own_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = self.table(tmp, with_resolved_pair=True)
            df, counts = evaluate.read_arm("table-any-site", path, {"name": "x"}, ".")
            self.assertTrue(counts["site_unresolved_scored"])
            M = metrics.log_matrix(df, ["r1", "r2"], "sum")
            self.assertAlmostEqual(float(M.loc["A:10 -- X:5", "r2"] - M.loc["A:10 -- X:5", "r1"]), np.log2(5.0))
            every, _ = evaluate.read_arm("table-attempts", path, {"name": "x"}, ".")
            self.assertEqual(len(every), 4)

    def test_a_table_without_the_column_is_scored_whole(self):
        df = long_table([1.0, 2.0], ["a", "b"])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "t.tsv"
            df.to_csv(path, sep="\t", index=False)
            kept, counts = table.read(path)
            self.assertEqual(len(kept), 2)
            self.assertNotIn("site_unresolved", counts)
            odd = Path(tmp) / "odd.tsv"
            df.assign(site_resolved=["maybe", "true"]).to_csv(odd, sep="\t", index=False)
            with self.assertRaisesRegex(ValueError, "site_resolved"):
                table.read(odd)


class ClasenTransfers(unittest.TestCase):
    """The truth of a transfer design reads the proteins an arm reported, whatever other arms are
    scored next to it. The known interaction group is {B, X}; `A:10 -- X:5` is outside it, while
    `A:10;B:57 -- X:5` and `B:57 -- X:5` are inside."""
    SHORT, LONG, OTHER = "A:10 -- X:5", "A:10;B:57 -- X:5", "B:57 -- X:5"
    MANIFEST = [{"name": "toy", "design": "absence", "fasta": {"file": "x.fasta"},
                 "runs": [{"dataset": "cla_b1", "truth": "clasen:batch1"}, {"dataset": "cla_b4", "truth": "clasen:batch4"}]}]

    def setUp(self):
        ev = design._xl_eval(".")
        truth = ev.ClasenTruth.__new__(ev.ClasenTruth)
        truth.groups = {"g1_batch1": {"B", "X"}}
        truth.batch_prots = {"B", "X"}
        ev.truth_for = lambda spec: truth
        self.loader, design._xl_eval = design._xl_eval, lambda data_dir: ev

    def tearDown(self):
        design._xl_eval = self.loader

    def rates(self, arms):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp, "m.json")
            manifest.write_text(json.dumps(self.MANIFEST))
            run = design.load("toy", manifest)["runs"][0]["run"]
            argv = ["--dataset", "toy", "--data", tmp, "--manifest", str(manifest), "--out", str(Path(tmp, "r.json"))]
            for name, key in arms.items():
                pd.DataFrame([{"run": run, "precursor": "p/4", "residue_pair": key, "quantity": 5.0,
                               "evidence": "transferred"}]).to_csv(Path(tmp, f"{name}.tsv"), sep="\t", index=False)
                argv += ["--arm", f"{name}:table:{name}.tsv"]
            with contextlib.redirect_stderr(io.StringIO()):
                evaluate.main(argv)
            r = json.loads(Path(tmp, "r.json").read_text())
        own = {name: a["own"]["transfers"]["false_transfer_rate"] for name, a in r["arms"].items()}
        common = {name: a["common"]["transfers"]["false_transfer_rate"] for name, a in r["arms"].items() if "common" in a}
        return own, common, r

    def test_rate_is_invariant_to_other_arms(self):
        self.assertEqual(self.rates({"two": self.LONG})[0], {"two": 0.0})
        own, common, r = self.rates({"one": self.SHORT, "two": self.LONG})
        self.assertEqual(own, {"one": 1.0, "two": 0.0})
        self.assertEqual(common, {"one": 1.0, "two": 0.0})
        self.assertEqual(r["common_residue_pairs"], 1)
        own, _, _ = self.rates({"one": self.SHORT, "two": self.LONG, "three": self.OTHER})
        self.assertEqual(own, {"one": 1.0, "two": 0.0, "three": 0.0})

    def test_a_dilution_with_a_truth_counts_the_values_outside_it(self):
        runs = [{"run": f"d{n}", "level": lvl, "truth": "clasen:batch1"}
                for n, lvl in enumerate([0.5, 1.0])]
        manifest = [{"name": "toy", "design": "dilution", "reference_level": 1.0, "injections_per_level": 1,
                     "fasta": {"file": "x.fasta"}, "runs": runs}]
        rows = [{"run": r["run"], "precursor": f"p{key}/3", "residue_pair": key, "quantity": 2.0 ** (20 + r["level"]),
                 "evidence": evidence}
                for r in runs for key, evidence in ((self.OTHER, "identified"), (self.SHORT, "transferred"))]
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(manifest))
            pd.DataFrame(rows).to_csv(Path(tmp, "a.tsv"), sep="\t", index=False)
            with contextlib.redirect_stderr(io.StringIO()):
                evaluate.main(["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")),
                               "--arm", "a:table:a.tsv", "--out", str(Path(tmp, "r.json"))])
            own = json.loads(Path(tmp, "r.json").read_text())["arms"]["a"]["own"]
        self.assertEqual((own["identities"]["identified"], own["identities"]["identified_absent"]), (2, 0))
        self.assertEqual((own["identities"]["transferred"], own["identities"]["false_transfers"]), (2, 2))
        self.assertNotIn("precision", own, "one injection per level has no replicate CV")
        self.assertEqual(own["dilution"]["residue_pairs_at_every_level"], 2)

    def test_chained_keys_are_not_one_common_residue_pair(self):
        _, _, r = self.rates({"one": self.SHORT, "two": self.LONG, "three": self.OTHER})
        self.assertEqual(r["common_residue_pairs"], 0)
        self.assertEqual((r["key_matching"]["matched_sets"], r["key_matching"]["ambiguous_sets"]), (0, 1))


class PdResult(unittest.TestCase):
    """A Proteome Discoverer result with MS Annika cross-links and apQuant features."""
    PROTEINS = {"P1": "MAKSSAARGLSAKSFDGRVSAKGMR", "P2": "QQKAGFVTR"}

    def write(self, path, crosslinks, features, links):
        import sqlite3
        with contextlib.closing(sqlite3.connect(path)) as db, db:
            db.execute("CREATE TABLE Crosslinks (ID, SequenceA, PositionA, SequenceB, PositionB, Confidence, Decoy)")
            db.execute("CREATE TABLE CSMAqFeatures (Id, charge, mz, Modification, Area, PeakApex, PeakStart, PeakEnd)")
            db.execute("CREATE TABLE CrosslinksCSMAqFeatures (CrosslinksID, CrosslinksWorkflowId, "
                       "CSMAqFeaturesWorkflowID, CSMAqFeaturesId)")
            db.executemany("INSERT INTO Crosslinks VALUES (?, ?, ?, ?, ?, ?, ?)", crosslinks)
            db.executemany("INSERT INTO CSMAqFeatures VALUES (?, ?, 600.5, ?, ?, 20.5, 20.25, 21.0)", features)
            db.executemany("INSERT INTO CrosslinksCSMAqFeatures VALUES (?, -1, -1, ?)", links)

    def test_only_high_confidence_targets_with_an_area_are_read(self):
        crosslinks = [(1, "[K]SSAAR", 1, "GLSA[K]SFDGR", 5, 3, 0), (2, "VSA[K]GMR", 4, "QQ[K]AGFVTR", 3, 3, 1),
                      (3, "VSA[K]GMR", 4, "[K]SSAAR", 1, 2, 0), (4, "[K]SSAAR", 1, "GLSA[K]SFDGR", 5, 3, 0)]
        features = [(10, 3, "", 5e5), (11, 3, "", 7e5), (12, 4, "", 0.0), (13, 3, "", 1e5), (14, 3, "", 9e5),
                    (15, 3, "", 2e5)]
        links = [(1, 10), (1, 14), (2, 11), (3, 13), (1, 12), (4, 10), (1, 15)]
        with tempfile.TemporaryDirectory() as tmp:
            self.write(Path(tmp, "run_a.pdResult"), crosslinks, features, links)
            df, counts = pdresult.read_results(tmp, self.PROTEINS)
        self.assertEqual((counts["decoy"], counts["not_high"], counts["zero_area"]), (1, 1, 1))
        self.assertEqual(counts["feature_of_two_cross_links"], 1)
        self.assertEqual(counts["smaller_feature_of_a_precursor"], 2, "features 10 and 15 lose to 14")
        self.assertEqual(len(df), 1)
        row = df.iloc[0]
        self.assertEqual((row["run"], row["quantity"], row["evidence"]), ("run_a", 9e5, "identified"))
        self.assertEqual(row["residue_pair"], "P1:13 -- P1:3")
        self.assertEqual((row["alpha_peptide"], row["alpha_site"], row["beta_site"]), ("KSSAAR", 1, 5))
        self.assertEqual((row["charge"], row["apex_rt_s"], row["rt_start_s"], row["rt_stop_s"]),
                         (3, 1230.0, 1215.0, 1260.0), "apQuant gives minutes")
        with tempfile.TemporaryDirectory() as tmp, self.assertRaisesRegex(ValueError, "no .pdResult"):
            pdresult.read_results(tmp, self.PROTEINS)

    def test_a_feature_of_cross_links_at_different_sites_is_left_out(self):
        crosslinks = [(1, "[K]SSAAR", 1, "GLSA[K]SFDGR", 5, 3, 0), (2, "VSA[K]GMR", 4, "[K]SSAAR", 1, 3, 0),
                      (3, "GLSA[K]SFDGR", 5, "[K]SSAAR", 1, 3, 0), (4, "VSA[K]GMR", 4, "QQ[K]AGFVTR", 3, 3, 0)]
        features = [(20, 3, "", 5e5), (21, 3, "", 4e5), (22, 3, "", 3e5)]
        links = [(1, 20), (2, 20), (1, 21), (3, 21), (4, 22)]
        with tempfile.TemporaryDirectory() as tmp:
            self.write(Path(tmp, "run_a.pdResult"), crosslinks, features, links)
            df, counts = pdresult.read_results(tmp, self.PROTEINS)
        self.assertEqual(counts["feature_of_conflicting_cross_links"], 2, "both rows of feature 20")
        self.assertEqual(counts["feature_of_two_cross_links"], 1, "one cross-link in either order is one")
        self.assertEqual(sorted(df["quantity"]), [3e5, 4e5])
        self.assertEqual(sorted(df["residue_pair"]), ["P1:13 -- P1:3", "P1:22 -- P2:3"])


class Signal(unittest.TestCase):
    def write(self, path, rts, totals):
        import pyarrow as pa
        import pyarrow.parquet as pq
        mz = [[400.0, 500.0] for _ in rts]
        intensity = [[t / 2, t / 2] for t in totals]
        pq.write_table(pa.table({"native_id": [f"scan={i}" for i in range(len(rts))], "rt_s": rts,
                                 "mz": mz, "intensity": pa.array(intensity, pa.list_(pa.float32()))}), path)

    def test_the_signal_of_a_run_is_its_median_scan_inside_the_elution_window(self):
        rts = [float(t) for t in range(100)]
        top = [1.0] * 10 + [1000.0] * 80 + [1.0] * 10
        with tempfile.TemporaryDirectory() as tmp:
            self.write(Path(tmp, "hi.ms1.parquet"), rts, top)
            self.write(Path(tmp, "lo.ms1.parquet"), rts, [v / 8 if 10 <= i < 90 else 50.0 for i, v in enumerate(top)])
            scans = {r: signal.scan_signal(Path(tmp, f"{r}.ms1.parquet")) for r in ("hi", "lo")}
        self.assertEqual(list(scans["hi"][1][:2]), [1.0, 1.0])
        out = signal.run_signals(scans, ["hi"])
        self.assertEqual(out["window_s"], [17.0, 82.0], "the middle 80 % of the summed signal")
        self.assertEqual(out["log2_against_reference"], {"hi": 0.0, "lo": -3.0})

    def test_a_run_without_signal_has_no_ratio(self):
        rts = np.arange(100, dtype=float)
        top = np.array([1.0] * 10 + [1000.0] * 80 + [1.0] * 10)
        sparse = np.zeros(100)
        sparse[[20, 80]] = 10.0
        scans = {"hi": (rts, top), "dead": (rts, np.zeros(100)), "late": (rts + 500.0, top)}
        with contextlib.redirect_stderr(io.StringIO()) as err:
            out = signal.run_signals(scans, ["hi"])
        self.assertEqual(out["log2_against_reference"], {"hi": 0.0, "dead": None, "late": None})
        self.assertEqual((out["median_scan_signal"]["dead"], out["median_scan_signal"]["late"]), (0.0, None))
        self.assertIn("dead, late", err.getvalue())
        json.dumps(out, allow_nan=False)
        with contextlib.redirect_stderr(io.StringIO()) as err:
            out = signal.run_signals({"sparse": (rts, sparse), "hi": (rts, top)}, ["sparse"])
        self.assertEqual(out["log2_against_reference"], {"sparse": None, "hi": None},
                         "a reference whose median scan in the window is zero")
        self.assertIn("no reference run", err.getvalue())
        with self.assertRaisesRegex(ValueError, "dead: no MS1 signal"):
            signal.run_signals(scans, ["dead"])
        nan = top.copy()
        nan[40:60] = np.nan
        with contextlib.redirect_stderr(io.StringIO()):
            out = signal.run_signals({"hi": (rts, top), "nan": (rts, nan)}, ["hi"])
        self.assertEqual((out["median_scan_signal"]["nan"], out["log2_against_reference"]["nan"]),
                         (None, None), "a median that is not finite is missing")
        json.dumps(out, allow_nan=False)


def strict_json(text):
    """Parse a result file as strict JSON: NaN and Infinity are refused."""
    def refuse(token):
        raise ValueError(f"{token} in a result file")
    return json.loads(text, parse_constant=refuse)


class EndToEnd(unittest.TestCase):
    runs = [f"d{lvl}_{k}" for lvl in ("05", "1") for k in range(3)]
    level = {r: 0.5 if r.startswith("d05") else 1.0 for r in runs}

    def rows(self, offsets=None, key="sp|P1|X:{i} -- sp|P1|X:{j}", suffix=".raw"):
        offsets = offsets or {}
        return [{"run": r + suffix, "precursor": f"p{i}/3", "residue_pair": key.format(i=i, j=i + 40),
                 "quantity": 2 ** (20 + np.log2(self.level[r]) + offsets.get(r, 0.0) + 0.01 * (i % 3)),
                 "evidence": "identified"} for i in range(12) for r in self.runs]

    def evaluate(self, tmp, arms, tables, **dataset):
        manifest = [dict({"name": "toy", "design": "dilution", "reference_level": 1.0, "fasta": {"file": "db/x.fasta"},
                          "runs": [{"run": r, "level": self.level[r]} for r in self.runs]}, **dataset)]
        Path(tmp, "m.json").write_text(json.dumps(manifest))
        for name, rows in tables.items():
            pd.DataFrame(rows).to_csv(Path(tmp, name), sep="\t", index=False)
        out = Path(tmp, "r.json")
        argv = ["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")), "--out", str(out)]
        for arm in arms:
            argv += ["--arm", arm]
        with contextlib.redirect_stderr(io.StringIO()) as err:
            evaluate.main(argv)
        return strict_json(out.read_text()), err.getvalue()

    def test_evaluate(self):
        with tempfile.TemporaryDirectory() as tmp:
            r, _ = self.evaluate(tmp, ["a:table:t.tsv", "b:table?evidence=identified:t.tsv"], {"t.tsv": self.rows()})
        own = r["arms"]["a"]["own"]
        self.assertEqual(own["depth"]["residue_pairs"], 12)
        self.assertLess(abs(own["dilution"]["levels"]["0.5"]["median_error"]), 1e-9)
        self.assertEqual(r["common_residue_pairs"], 12)
        self.assertEqual((r["arms"]["a"]["runs_dropped"], r["arms"]["a"]["runs_without_rows"]), ([], []))
        self.assertEqual(r["key_matching"]["matched_sets"], 0)
        self.assertLess(own["run_offsets"]["1"]["spread"], 1e-9)
        self.assertEqual(own["dilution_against"], {})
        self.assertEqual(own["identified_per_run"], {r: 12 for r in self.runs})

    def test_other_reference_level_reads_the_level_that_lost_signal_apart(self):
        offsets = {r: -0.7 for r in self.runs if self.level[r] == 1.0}
        with tempfile.TemporaryDirectory() as tmp:
            r, _ = self.evaluate(tmp, ["a:table:t.tsv"], {"t.tsv": self.rows(offsets)}, other_reference_levels=[0.5])
        own = r["arms"]["a"]["own"]
        self.assertAlmostEqual(own["dilution"]["levels"]["0.5"]["median_error"], 0.7, delta=0.05)
        against = own["dilution_against"]["0.5"]
        self.assertEqual(against["reference_level"], 0.5)
        self.assertAlmostEqual(against["levels"]["1"]["median_error"], -0.7, delta=0.05)

    def test_normalise(self):
        offsets = {"d1_1": 1.5}
        with tempfile.TemporaryDirectory() as tmp:
            raw, _ = self.evaluate(tmp, ["a:table:t.tsv"], {"t.tsv": self.rows(offsets)})
        with tempfile.TemporaryDirectory() as tmp:
            norm, _ = self.evaluate(tmp, ["a:table:t.tsv"], {"t.tsv": self.rows(offsets)}, normalise=True)
        self.assertAlmostEqual(raw["arms"]["a"]["own"]["run_offsets"]["1"]["spread"], 1.5, places=3)
        self.assertLess(norm["arms"]["a"]["own"]["run_offsets"]["1"]["spread"], 1e-6)
        self.assertGreater(raw["arms"]["a"]["own"]["precision"]["1"]["median_cv_complete"], 0.5)
        self.assertLess(norm["arms"]["a"]["own"]["precision"]["1"]["median_cv_complete"], 1e-6)

    def test_keys_join_across_arms(self):
        other = self.rows(key="P1:{i};Q9:{i} -- P1:{j}")
        with tempfile.TemporaryDirectory() as tmp:
            r, _ = self.evaluate(tmp, ["andes:table:a.tsv", "other:table:b.tsv"], {"a.tsv": self.rows(), "b.tsv": other})
        self.assertEqual(r["key_matching"]["matched_sets"], 12)
        self.assertEqual(r["common_residue_pairs"], 12)
        self.assertEqual(r["arms"]["other"]["common"]["depth"]["residue_pairs"], 12)

    def test_own_scores_do_not_depend_on_other_arms(self):
        other = self.rows(key="P1:{i};Q9:{i} -- P1:{j}")
        with tempfile.TemporaryDirectory() as tmp:
            alone, _ = self.evaluate(tmp, ["other:table:b.tsv"], {"b.tsv": other})
        with tempfile.TemporaryDirectory() as tmp:
            both, _ = self.evaluate(tmp, ["andes:table:a.tsv", "other:table:b.tsv"], {"a.tsv": self.rows(), "b.tsv": other})
        self.assertEqual(both["arms"]["other"]["own"], alone["arms"]["other"]["own"])

    def test_arm_without_rows_is_an_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit) as stop:
                self.evaluate(tmp, ["a:table:t.tsv"], {"t.tsv": self.rows(suffix="_other.raw")})
            self.assertIn("none of its runs", str(stop.exception))
            with self.assertRaises(SystemExit) as stop:
                self.evaluate(tmp, ["a:table?evidence=transferred:t.tsv"], {"t.tsv": self.rows()})
            self.assertIn("filters keep no row", str(stop.exception))

    def test_missing_runs_are_named(self):
        rows = [r for r in self.rows() if not r["run"].startswith("d1_2")]
        with tempfile.TemporaryDirectory() as tmp:
            r, err = self.evaluate(tmp, ["a:table:t.tsv"], {"t.tsv": rows})
        self.assertEqual(r["arms"]["a"]["runs_without_rows"], ["d1_2"])
        self.assertIn("no row for 1 of the 6 runs", err)

    def test_published(self):
        cv = ("File Name,Peptide Modified Sequence,Product Charge,Fragment Ion,Cv Area\n"
              "a.raw,PEPK,3,precursor,10%\na.raw,PEPR,3,precursor,30%\n")
        psms = "isTT,Protein1,ProteinLinkPos1,Protein2,ProteinLinkPos2\ntrue,P1,3,P1,11\ntrue,P1,5,P1,9\n"
        manifest = [{"name": "toy", "design": "replicates", "fasta": {"file": "x.fasta"}, "runs": [],
                     "published": {"skyline_cv_injection": {"file": "cv.csv"},
                                   "skyline_document": {"file": "doc.sky", "spacer_mod": "Kxlink", "site_mod": "LinkSite"},
                                   "xifdr_psms": {"file": "psm.csv"}}}]
        with tempfile.TemporaryDirectory() as tmp:
            for name, text in (("m.json", json.dumps(manifest)), ("cv.csv", cv), ("psm.csv", psms),
                               ("doc.sky", SKY), ("x.fasta", f">sp|P1|X\n{PROTEIN}\n")):
                Path(tmp, name).write_text(text, encoding="utf-8")
            out = Path(tmp, "p.json")
            with contextlib.redirect_stderr(io.StringIO()):
                published.main(["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")), "--out", str(out)])
            r = strict_json(out.read_text())
        self.assertEqual(r["cv_reports"]["injection"]["median_cv"], {"precursor": 0.2})
        check = r["skyline_document"]["xifdr_psms"]
        self.assertEqual((check["residue_pairs_document"], check["residue_pairs_xifdr"], check["shared"]), (2, 2, 1))
        self.assertEqual(r["skyline_document"]["site_isomers"]["site_isomer_sets"], 1)


class Labelled(unittest.TestCase):
    """A reagent family (light channel 1, heavy channel 2) mixed at known ratios per run."""
    levels = {"0": 0.0, "1": 1.0, "2": 2.0}
    runs = [f"m{lvl}_{rep}" for lvl in ("0", "1", "2") for rep in ("I", "II", "III")]
    level_of = dict(zip(runs, [0.0] * 3 + [1.0] * 3 + [2.0] * 3))
    replicate_of = dict(zip(runs, ["I", "II", "III"] * 3))
    bias = -0.4

    def rows(self):
        """Five residue pairs; each has charge 3 in both channels and charge 4 in the heavy one
        only, which is louder than charge 3, so a quotient of channel sums would be wrong."""
        out = []
        for i in range(5):
            for r in self.runs:
                lvl = self.level_of[r]
                for ch, z, q in ((1, 3, 20.0 + i), (2, 3, 20.0 + i + lvl + self.bias), (2, 4, 23.0 + i)):
                    out.append({"run": r, "precursor": f"p{i}/{z}", "residue_pair": f"P1:{i} -- P1:{i + 50}",
                                "quantity": 2 ** q, "evidence": "identified", "channel": ch})
        return pd.DataFrame(out)

    def test_the_channels_of_a_precursor_are_rows_of_the_matrices(self):
        df = self.rows()
        P = metrics.precursor_matrix(df, self.runs)
        self.assertEqual(len(P), 15)
        self.assertEqual(sorted(P.index)[:2], ["p0/3#channel=1", "p0/3#channel=2"])
        self.assertEqual(len(metrics.log_matrix(df, self.runs)), 5)
        label_free = df[df["channel"] == 1].assign(channel=None)
        self.assertEqual(list(metrics.precursor_matrix(label_free, self.runs).index)[:1], ["p0/3"])

    def test_ratios_are_taken_within_one_precursor_and_run(self):
        r = metrics.labelled(self.rows(), self.runs, self.level_of, self.replicate_of, 1, 2)
        for view in ("precursor", "residue_pair"):
            for key, lvl in self.levels.items():
                got = r[view]["levels"][key]
                self.assertAlmostEqual(got["median"], lvl + self.bias, places=6)
                self.assertAlmostEqual(got["median_abs_deviation_from_expected"], abs(self.bias), places=6)
                self.assertEqual(got["replicate_median_sd"], 0.0)
            fit = r[view]["fit_level_medians"]
            self.assertAlmostEqual(fit["slope"], 1.0, places=6)
            self.assertAlmostEqual(fit["intercept"], self.bias, places=6)
        self.assertEqual((r["precursor"]["values"], r["residue_pair"]["residue_pairs"]), (45, 5))
        self.assertEqual(r["values_per_channel"]["2"][self.runs[0]], 10)

    def test_a_table_without_channels_is_refused(self):
        with self.assertRaisesRegex(ValueError, "channel"):
            metrics.labelled(self.rows().drop(columns="channel"), self.runs, self.level_of, self.replicate_of, 1, 2)

    def test_evaluate_scores_a_labelled_design(self):
        manifest = [{"name": "toy", "design": "labelled", "reference_channel": 1, "ratio_channel": 2,
                     "fasta": {"file": "x.fasta"},
                     "runs": [{"run": r, "level": self.level_of[r], "replicate": self.replicate_of[r]} for r in self.runs]}]
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "m.json").write_text(json.dumps(manifest))
            self.rows().assign(accepted=True, site_resolved=True).to_csv(Path(tmp, "t.tsv"), sep="\t", index=False)
            out = Path(tmp, "r.json")
            with contextlib.redirect_stderr(io.StringIO()):
                evaluate.main(["--dataset", "toy", "--data", tmp, "--manifest", str(Path(tmp, "m.json")),
                               "--arm", "a:table:t.tsv", "--out", str(out)])
            own = strict_json(out.read_text())["arms"]["a"]["own"]
        self.assertAlmostEqual(own["labelled"]["precursor"]["levels"]["2"]["median"], 2 + self.bias, places=4)
        self.assertEqual(own["depth"]["precursors"], 10)

    def test_a_ratio_the_tool_withheld_is_not_scored(self):
        df = self.rows()
        heavy = (df["channel"] == 2) & (df["precursor"] == "p0/3")
        df["log2_ratio"] = np.where(heavy & (df["run"] == self.runs[0]), np.nan, np.where(df["channel"] == 2, 1.0, np.nan))
        r = metrics.labelled(df, self.runs, self.level_of, self.replicate_of, 1, 2)
        self.assertEqual((r["precursor"]["values"], r["ratios_withheld"]), (44, 1))
        r = metrics.labelled(df.drop(columns="log2_ratio"), self.runs, self.level_of, self.replicate_of, 1, 2)
        self.assertEqual((r["precursor"]["values"], r["ratios_withheld"]), (45, 0))

    def test_a_missing_ratio_of_a_channel_that_is_not_identified_is_scored(self):
        df = self.rows().assign(channel_status="identified")
        below = (df["channel"] == 2) & (df["precursor"] == "p0/3") & (df["run"] == self.runs[0])
        df.loc[below, "channel_status"] = "below_detection"
        df["log2_ratio"] = np.where((df["channel"] == 2) & ~below, 1.0, np.nan)
        r = metrics.labelled(df, self.runs, self.level_of, self.replicate_of, 1, 2)
        self.assertEqual((r["precursor"]["values"], r["ratios_withheld"]), (45, 0))
        r = metrics.labelled(df.assign(channel_status="identified"), self.runs, self.level_of, self.replicate_of, 1, 2)
        self.assertEqual((r["precursor"]["values"], r["ratios_withheld"]), (44, 1))

    def test_a_ratio_between_two_channels_after_the_first_is_scored(self):
        df = self.rows().assign(channel=lambda d: d["channel"] + 1, channel_status="identified", log2_ratio=np.nan)
        r = metrics.labelled(df, self.runs, self.level_of, self.replicate_of, 2, 3)
        self.assertEqual((r["precursor"]["values"], r["ratios_withheld"]), (45, 0))
        self.assertAlmostEqual(r["precursor"]["levels"]["2"]["median"], 2 + self.bias, places=6)

    def test_an_empty_common_view_scores_no_ratio(self):
        dataset = {"design": "labelled", "reference_channel": 1, "ratio_channel": 2,
                   "runs": [{"run": r, "level": self.level_of[r], "replicate": self.replicate_of[r]} for r in self.runs]}
        out = evaluate.score(self.rows(), dataset, ".", "median-polish", keep=set())
        self.assertEqual((out["labelled"]["precursor"]["values"], out["labelled"]["residue_pair"]["values"]), (0, 0))
        with self.assertRaisesRegex(ValueError, "channel"):
            metrics.labelled(self.rows().assign(channel=None), self.runs, self.level_of, self.replicate_of, 1, 2)

    def test_an_alignment_without_distinct_reference_times_has_no_fit(self):
        ident = pd.DataFrame({"site_resolved": True, "elution_group_key": list("abcabc"), "charge": 3,
                              "run": ["r1"] * 3 + ["r2"] * 3, "t1": [100.0, 100.0, 100.0, 90.0, 95.0, 99.0]})
        r = labelled.alignment_check(ident)
        self.assertEqual(r["runs"]["r2"], {"ions": 3, "fit": None})
        self.assertIsNone(r["median_residual_robust_sd_s"])

    def test_a_se_check_without_a_complete_level_is_rendered_as_unavailable(self):
        import importlib.util
        here = Path(__file__).resolve().parents[3]
        spec = importlib.util.spec_from_file_location("render", here / "render.py")
        render = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(render)
        data = json.loads((here / "results" / "xl_quant_label_fischer_andes.json").read_text(encoding="utf-8"))
        for a in data["arms"].values():
            a["quantification"]["se_calibration_accepted"] = {"precursor_levels": 0}
        text = render.xlq_label_checks({"xl_quant_label_fischer_andes": data})
        self.assertIn("no precursor with a ratio in all 3 runs of a level", text)

    def test_replicate_scatter_against_the_reported_se(self):
        w = pd.DataFrame({"precursor": ["a"] * 3 + ["b"] * 2, "run": ["r1", "r2", "r3", "r1", "r2"],
                          "level": [1.0] * 5, "log2_ratio": [0.9, 1.0, 1.1, 1.0, 1.2],
                          "log2_ratio_se": [0.025, 0.025, 0.025, 0.01, 0.01]})
        r = labelled.se_calibration(w, pd.Series(True, index=w.index), {"r1": 1.0, "r2": 1.0, "r3": 1.0})
        self.assertEqual(r["precursor_levels"], 1)
        self.assertAlmostEqual(r["sd_over_se"]["median"], 4.0, places=4)

    def test_a_ratio_needs_both_channels_identified_not_only_a_value(self):
        w = pd.DataFrame({"channel_status_1": ["identified", "identified", "not_quantifiable", None],
                          "channel_status_2": ["identified", "not_quantifiable", "identified", "identified"],
                          "rt_shift_level": ["ion", "pooled", "pooled", "pooled"]})
        c = labelled.channel_counts(w)
        self.assertEqual(c["rows_both_channels_with_value"], 3)
        self.assertEqual(c["rows_both_channels_identified"], 1)
        self.assertEqual(c["rt_shift_level"], {"ion": 1, "pooled": 2})

    def test_isotope_envelope_and_peak_clusters(self):
        small, large = labelled.isotope_shares(1000.0), labelled.isotope_shares(4000.0)
        self.assertLess(small[3], 0.05)
        self.assertGreater(large[3], small[3])
        self.assertGreater(large[4], 0.2)
        ids = labelled.single_linkage(np.array([100.0, 10.0, 30.0, 500.0]), 92.0)
        self.assertEqual(ids.tolist(), [0, 0, 0, 1])


if __name__ == "__main__":
    warnings.simplefilter("ignore", RuntimeWarning)
    unittest.main()
