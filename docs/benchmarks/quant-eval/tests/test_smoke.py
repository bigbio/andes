#!/usr/bin/env python3
"""Smoke test on synthetic data (a few seconds):
  1. the lineage guard refuses a cross-run join and accepts a same-run one;
  2. the quant_q -> p recovery inverts the running mean;
  3. scorecard fixes: same-family BH, TP at matched FDP, per-pair AUC, design-consistent detection, absence table, RT-local
     normalisation, the weights-bias reader, se-scaled weights and the null-species normalisation (unit tests on small
     synthetic inputs);
  4. the whole downstream (andes finalize parquet + MaxQuant evidence, design and amounts files) finds the changing species
     (sign-aware TP > 0), no false positive in the null species, and a small precursor error.

    python3 tests/test_smoke.py
"""
import contextlib
import io
import json
import os
import random
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from quant_eval import de as DE  # noqa: E402
from quant_eval import downstream, metrics, readers, rollup, scorecard  # noqa: E402
from quant_eval.design import Design  # noqa: E402
from quant_eval import runguard as G  # noqa: E402

RUNS = ["A_1", "A_2", "A_3", "B_1", "B_2", "B_3"]
AA = "ADEFGHKLMNPQRSTVWY"   # no C: MaxQuant keys add the fixed carbamidomethyl


def make_dataset(tmp):
    rnd = random.Random(1)
    rng = np.random.default_rng(1)
    fasta, peptides = [], []
    for sp, n in (("HUMAN", 150), ("YEAST", 20)):   # human majority keeps the all-species run median on the null species
        for i in range(n):
            peps = ["".join(rnd.choice(AA) for _ in range(9)) + "K" for _ in range(3)]
            fasta.append(f">sp|P{sp[0]}{i}|P{sp[0]}{i}_{sp} protein\n{''.join(peps)}\n")
            peptides += [(sp, p, 6 + rng.normal(0, 2)) for p in peps]
    with open(f"{tmp}/db.fasta", "w") as f:
        f.write("".join(fasta))
    with open(f"{tmp}/design.tsv", "w") as f:
        f.write("run\tcondition\n" + "".join(f"{r}\t{r[0]}\n" for r in RUNS))
    with open(f"{tmp}/amounts.tsv", "w") as f:
        f.write("species\tcondition\tamount\nHUMAN\t*\t1\nYEAST\tA\t1\nYEAST\tB\t2\n")
    rows, ev = [], []
    for sp, pep, base in peptides:
        for r in RUNS:
            lq = base + (1.0 if (sp == "YEAST" and r[0] == "B") else 0.0) + rng.normal(0, 0.2)
            rows.append((pep + "/2", r, "identified_ms2", 2.0 ** lq, 0.0, 0.0, 0.0))
            ev.append((pep, r, "MULTI-MSMS", 2.0 ** lq, ""))
    pd.DataFrame(rows, columns=["precursor_key", "run", "evidence_type", "quantity", "quant_q", "transfer_q", "library_q"]).to_parquet(f"{tmp}/final.parquet")
    with open(f"{tmp}/evidence.txt", "w") as f:
        f.write("Modified sequence\tCharge\tRaw file\tType\tIntensity\tReverse\tPotential contaminant\n")
        for pep, r, t, q, _ in ev:
            f.write(f"_{pep}_\t2\t{r}\t{t}\t{q}\t\t\n")
    return tmp


def ups_design(tmp):
    """UPS1-like design: 6 levels x 2 replicates, amounts = level for UPS, constant for YEAST."""
    levels = [1, 2, 4, 8, 16, 32]
    runs = [f"L{lv}_{i}" for lv in levels for i in (1, 2)]
    with open(f"{tmp}/d.tsv", "w") as f:
        f.write("run\tcondition\tblank\tabsent_species\n" + "".join(f"{r}\t{r[1:].split('_')[0]}\t\t\n" for r in runs) + "BLANK\t\ttrue\t\n")
    with open(f"{tmp}/a.tsv", "w") as f:
        f.write("species\tcondition\tamount\nUPS\t*\t=condition\nYEAST\t*\t1\n")
    return Design(f"{tmp}/d.tsv", f"{tmp}/a.tsv", "YEAST", ("UPS", "YEAST"), low_max=8.0), runs


class Fixes(unittest.TestCase):
    def test_union_view(self):
        # padding adds p = 1 tests, keeps the species and never lowers a q value of the original proteins
        T = pd.DataFrame({"sp": ["UPS"] * 4 + ["YEAST"] * 4, "fc": 1.0, "p": [1e-6, 1e-4, 1e-3, 0.5, 0.9, 0.04, 0.6, 0.8],
                          "ex": [1.0] * 4 + [0.0] * 4}, index=[f"P{i}" for i in range(8)])
        T["q"] = DE.bh(T.p.values)
        uni = DE.union_view(T, {f"P{i}" for i in range(8)} | {"X1", "X2"}, {"X1": "UPS", "X2": "YEAST"})
        self.assertEqual(len(uni), 10)
        self.assertEqual(float(uni.loc["X1", "p"]), 1.0)
        self.assertEqual(uni.loc["X1", "sp"], "UPS")
        self.assertTrue((uni.q.loc[T.index].values >= T.q.values - 1e-12).all())

    def test_matched_fdp_and_auc(self):
        sp = ["UPS"] * 10 + ["YEAST"] * 10
        p = np.r_[np.linspace(1e-6, 1e-3, 9), 0.2, 0.01, np.linspace(0.3, 0.9, 9)]   # one YEAST hit among the top 11
        T = pd.DataFrame({"sp": sp, "p": p, "fc": 1.0, "q": 1.0, "ex": 1.0})
        tp, fp = DE.tp_at_fdp([T], "YEAST", (0.01, 0.10, 0.5))
        self.assertEqual((tp["1"], fp["1"]), (9, 0))                   # ranked: 9 UPS, the YEAST hit, then the 10th UPS
        self.assertEqual((tp["10"], fp["10"]), (10, 1))                # FDP 1/11 <= 10 % keeps the hit and the next UPS
        self.assertGreaterEqual(tp["50"], tp["10"])
        a = DE.auc_changed_vs_null(T, "YEAST")
        self.assertTrue(0.9 < a < 1.0)
        T2 = T.assign(p=np.r_[np.linspace(1e-6, 1e-3, 10), np.linspace(0.3, 0.9, 10)])
        self.assertEqual(DE.auc_changed_vs_null(T2, "YEAST"), 1.0)

    def test_design_detection_counts_consistent_precursors_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            design, runs = ups_design(tmp)
            rng = np.random.default_rng(5)
            rows, sp = [], {}
            for k in range(300):                                           # yeast background fixes the run offsets
                sp[f"Y{k}"] = "YEAST"
                for r in runs:
                    rows.append((f"Y{k}", r, 2.0 ** (20 + rng.normal(0, 0.05)), False))
            for k in range(20):                                            # 20 consistent UPS precursors (quantity follows the level)
                sp[f"U{k}"] = "UPS"
                for r, lv in zip(runs, [float(r[1:].split("_")[0]) for r in runs]):
                    rows.append((f"U{k}", r, 2.0 ** (10 + np.log2(lv) + rng.normal(0, 0.1)), lv < 8 and k % 2 == 0))
            for k in range(20, 30):                                        # 10 flat precursors: seen at every level, not design-consistent
                sp[f"U{k}"] = "UPS"
                for r in runs:
                    rows.append((f"U{k}", r, 2.0 ** (14 + rng.normal(0, 0.1)), False))
            raw = pd.DataFrame(rows, columns=["key", "run", "quantity", "is_transfer"])
            out = metrics.design_detection(raw, design, pd.Series(sp), ref_skip=3)
        lowest = out["1"]
        self.assertEqual(lowest["any"], 30)                                # raw detection counts every UPS precursor with a reference
        self.assertEqual(lowest["t1.0"], 20)                               # only the design-consistent ones remain
        self.assertGreaterEqual(out["32"]["t1.0"], 20)                     # at the top level the flat ones may also fall within 2x
        self.assertLess(out["1"]["t1.0"], out["1"]["any"])

    def test_rt_local_normalisation_removes_an_rt_trend(self):
        rng = np.random.default_rng(2)
        runs = ["A_1", "A_2", "B_1", "B_2"]
        keys = [f"K{i}/2" for i in range(1500)]
        rt = pd.Series(rng.uniform(0, 100, len(keys)), index=keys)
        base = pd.Series(rng.normal(20, 1, len(keys)), index=keys)
        rows = []
        for r in runs:
            trend = 0.8 * np.sin(rt.values / 15) if r == "B_2" else 0.0 * rt.values     # one run with an RT-dependent response
            lq = base.values + trend + rng.normal(0, 0.05, len(keys))
            rows += [(k, r, 2.0 ** v, False) for k, v in zip(keys, lq)]
        raw = pd.DataFrame(rows, columns=["key", "run", "quantity", "is_transfer"])
        g, _, _ = rollup.normalise(raw, runs)
        loc, flag, nref = rollup.normalise_rt_local(raw, runs, rt)
        self.assertEqual(flag, "rtlocal")
        resid = lambda d: (d.n - d.groupby("key").n.transform("median"))[d.run == "B_2"].abs().median()
        self.assertGreater(resid(g), 0.3)
        self.assertLess(resid(loc), 0.1)
        # keys without an RT proxy still get a (global) shift and no NaN
        part = rollup.normalise_rt_local(raw, runs, rt.iloc[:500])[0]
        self.assertTrue(np.isfinite(part.n).all())

    def test_absence_table_is_separate(self):
        with tempfile.TemporaryDirectory() as tmp:
            design, runs = ups_design(tmp)
            raw = pd.DataFrame({"key": ["Y1", "Y2"], "run": ["BLANK", "L1_1"], "quantity": [1.0, 2.0], "is_transfer": [True, False]})
            o = metrics.absence(raw, design, pd.Series({"Y1": "YEAST", "Y2": "YEAST"}))
        self.assertEqual(o["blank"]["blank_rows"], 1)
        self.assertEqual(o["blank"]["blank_transferred"], 1)
        res = {"arms": {"andes": {"absence_dummy": 0}}, "arm_roles": {"andes": {"kind": "andes"}}, "primary": "andes",
               "absence": {"andes": o}, "classes": []}
        sec = scorecard.Section(res)
        rows = sec.absence_rows()
        self.assertFalse(any("blank-run" in r for r in rows))                              # carry-over is not part of the absence score
        self.assertTrue(any("blank-run rows" in r for r in scorecard.Section(res).carry_over_rows()))
        self.assertFalse(any("blank-run" in r for r in scorecard.Section(res).build()))   # nor mixed into the main table


def p14_design(tmp):
    """Six runs: H1-H3 contain no YEAST (absent_species), M1-M2 contain it, BLANK is a blank run."""
    with open(f"{tmp}/d.tsv", "w") as f:
        f.write("run\tabsent_species\tblank\nH1\tYEAST\t\nH2\tYEAST\t\nH3\tYEAST\t\nM1\t\t\nM2\t\t\nBLANK\t\ttrue\n")
    return Design(f"{tmp}/d.tsv", None, None, ("HUMAN", "YEAST"))


class Rates(unittest.TestCase):
    SP = pd.Series({"h1": "HUMAN", "h2": "HUMAN", "h3": "HUMAN", "y1": "YEAST", "y2": "YEAST"})

    def table(self):
        rows = [  # key, run, is_transfer, tq, thr
            ("h1", "H1", True, 0.001, 0.002), ("h2", "H1", True, 0.004, 0.02), ("h3", "H2", True, 0.002, 0.001), ("y1", "H2", True, 0.008, 0.03),
            ("h1", "H3", False, 0.0, 0.0), ("y2", "H3", False, 0.0, 0.0),                               # identified rows: not transfers
            ("y1", "M1", True, 0.003, 0.004), ("y2", "M2", True, 0.002, 0.001), ("h1", "M1", False, 0.0, 0.0),
            ("y2", "BLANK", True, 0.001, 0.001), ("h2", "BLANK", False, 0.0, 0.0)]
        d = pd.DataFrame(rows, columns=["key", "run", "is_transfer", "tq", "thr"])
        d["quantity"] = 1.0
        return d

    def test_false_transfer_rates(self):
        from quant_eval import rates
        with tempfile.TemporaryDirectory() as tmp:
            design = p14_design(tmp)
        o = rates.false_transfer_rates(self.table(), design, self.SP)["YEAST"]
        self.assertEqual((o["transfers_in_absent_runs"], o["false_transfers"]), (4, 1))
        self.assertAlmostEqual(o["rate"], 0.25)
        self.assertEqual(o["genuine_transfers_of_species"], 2)
        self.assertAlmostEqual(o["yeast_ratio"], 0.5)
        self.assertEqual(o["identified_in_absent_runs"], 1)                      # y2 identified in H3: reported, not a transfer
        self.assertAlmostEqual(o["species_share_identified"], 0.5)             # identified keys outside the blank run: h1, y2
        self.assertEqual(o["transfers_all_runs"], 6)                              # the blank-run transfer is carry-over, not counted
        self.assertEqual(rates.carry_over(self.table(), design, self.SP), {"blank_runs": 1, "rows": 2, "transferred": 1, "precursors": 2})

    def test_depth_curve_and_matched_depth(self):
        from quant_eval import rates
        with tempfile.TemporaryDirectory() as tmp:
            design = p14_design(tmp)
        d = self.table()
        cur = rates.depth_curve(d, design, self.SP, "tq", grid=[0.001, 0.003, 0.01])
        self.assertEqual([c["transfers"] for c in cur], [1, 4, 6])             # blank-run transfer never counts
        self.assertEqual([c["YEAST"]["false"] for c in cur], [0, 0, 1])
        self.assertAlmostEqual(cur[2]["YEAST"]["rate"], 0.25)
        self.assertEqual(rates.matched_depth(cur, "YEAST", 0.10, min_n=0), (0.003, 4))   # loosest threshold with rate <= 10 %
        self.assertEqual(rates.matched_depth(cur, "YEAST", 0.25, min_n=0), (0.01, 6))
        self.assertIsNone(rates.matched_depth(cur, "YEAST", 0.25))                                                     # fewer than 1000 absent-run transfers: no match
        self.assertIsNone(rates.matched_depth(rates.depth_curve(d, design, self.SP, "tq", grid=[0.0001]), "YEAST", 0.5, min_n=0))   # nothing kept: no rate, no match

    def test_scorecard_tables(self):
        from quant_eval import rates
        with tempfile.TemporaryDirectory() as tmp:
            design = p14_design(tmp)
        d = self.table()
        res = {"rates": {"V": rates.false_transfer_rates(d, design, self.SP), "FP": rates.false_transfer_rates(d.iloc[:7], design, self.SP)},
               "depth_curves": {"V": {k: rates.depth_curve(d, design, self.SP, c) for k, c in (("transfer_q", "tq"), ("quant_q", "thr"))}}}
        rt = "\n".join(scorecard.rates_table(res))
        self.assertIn("| V | 4 | 1 | 25.00 |", rt)
        dt = "\n".join(scorecard.depth_table(res))
        self.assertIn("| FP |", dt)
        self.assertNotIn("| V |", dt)


class FlashReader(unittest.TestCase):
    def test_read_flashlfq(self):
        hdr = ["File Name", "Full Sequence", "Precursor Charge", "Peak intensity", "Peak Detection Type", "PIP Q-Value", "Decoy Peptide", "Random RT"]
        rows = [["r_1", "PEPTIDEK", "2", "100", "MSMS", "", "False", "False"], ["r_1", "AAAAK", "2", "50", "MBR", "0.004", "False", "False"],
                ["r_2", "AAAAK", "2", "60", "MBR", "0.03", "False", "False"], ["r_2", "AAAAK", "3", "40", "MBR", "0.001", "True", "False"],
                ["r_2", "CCCCK", "2", "30", "MBR", "0.002", "False", "True"], ["r_2", "PEPTIDEK", "2", "0", "MSMS", "", "False", "False"], ["r_2", "AAAAK|CCCCK", "2", "90", "MSMS", "", "False", "False"]]
        with tempfile.TemporaryDirectory() as tmp:
            p = f"{tmp}/QuantifiedPeaks.tsv"
            with open(p, "w") as f:
                f.write("\t".join(hdr) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
            d = readers.read_flashlfq(p, ["r_1", "r_2"])
            d1 = readers.read_flashlfq(p, ["r_1", "r_2"], pip_q=0.01)
        self.assertEqual(sorted(zip(d.key, d.run, d.is_transfer)), [("AAAAK/2", "r_1", True), ("AAAAK/2", "r_2", True), ("PEPTIDEK/2", "r_1", False)])
        self.assertEqual(sorted(d.loc[d.is_transfer, "tq"]), [0.004, 0.03])                      # PIP q-value kept for transfers; decoy / random-RT / ambiguous / zero rows dropped
        self.assertEqual(sorted(d1.key + d1.run), ["AAAAK/2r_1", "PEPTIDEK/2r_1"])               # pip_q = 0.01 drops the 0.03 peak
        self.assertTrue((d.loc[~d.is_transfer, "tq"] == 0).all())


class LibraryGate(unittest.TestCase):
    def test_library_q_limit_per_arm(self):
        d = pd.DataFrame({"precursor_key": ["AAAAK/2", "CCCCK/2"], "run": ["r_1", "r_1"], "evidence_type": ["identified_ms2", "identified_ms2"],
                          "quantity": [1.0, 2.0], "quant_q": [0.0, 0.0], "transfer_q": [0.0, 0.0], "library_q": [0.004, 0.03]})
        with tempfile.TemporaryDirectory() as tmp:
            p = f"{tmp}/f.parquet"
            d.to_parquet(p)
            a = readers.read_andes(p, ["r_1"], "default")
            b = readers.read_andes(p, ["r_1"], "default", library_q=0.05)
            args = downstream.parse_args(["--name", "x", "--design", "d", "--andes", f"wide:default@0.05:{p}", "--out", "o"])
            tabs, kinds = downstream.load_arms(args, ["r_1"])
        self.assertEqual(list(a.key), ["AAAAK/2"])
        self.assertEqual(sorted(b.key), ["AAAAK/2", "CCCCK/2"])
        self.assertEqual(len(tabs["wide"]), 2)
        self.assertEqual(kinds["wide"], {"kind": "andes", "rule": "default", "library_q": 0.05})


class BiasAndNullViews(unittest.TestCase):
    def test_weights_bias_reader(self):
        d = pd.DataFrame({"precursor_key": ["AAAAK/2", "CCCCK/2", "DDDDK/2"], "run": ["r_1"] * 3,
                          "evidence_type": ["identified_ms2", "transfer_ms1", "transfer_ms1"], "quantity": [8.0, 8.0, 8.0],
                          "quant_q": [0.0, 0.01, 0.02], "transfer_q": [0.0, 0.001, 0.001], "library_q": [0.0, 0.0, 0.0],
                          "quantity_bias": [np.nan, -1.0, np.nan], "quantity_bias_se": [np.nan, 0.2, np.nan]})
        with tempfile.TemporaryDirectory() as tmp:
            p = f"{tmp}/f.parquet"
            d.to_parquet(p)
            b = readers.read_andes(p, ["r_1"], "weights-bias").set_index("key")
            w = readers.read_andes(p, ["r_1"], "weights").set_index("key")
            p2 = f"{tmp}/g.parquet"
            d.drop(columns=["quantity_bias", "quantity_bias_se"]).to_parquet(p2)
            nb = readers.read_andes(p2, ["r_1"], "weights-bias").set_index("key")
        self.assertAlmostEqual(b.quantity["CCCCK/2"], 16.0)       # 8 / 2**-1
        self.assertAlmostEqual(b.se["CCCCK/2"], 0.2)
        self.assertAlmostEqual(b.quantity["DDDDK/2"], 8.0)        # no bias given: unchanged
        self.assertAlmostEqual(b.quantity["AAAAK/2"], 8.0)        # identified rows never corrected
        self.assertTrue(np.isnan(b.se["AAAAK/2"]))
        self.assertNotIn("se", w.columns)
        self.assertTrue(np.allclose(nb.quantity.values, w.quantity.values))
        self.assertTrue(nb.se.isna().all())

    def test_se_scales_transfer_weights(self):
        rng = np.random.default_rng(4)
        runs = [f"r{i}" for i in range(6)]
        rows = []
        for p in range(80):
            for k in range(4):
                for r in runs:
                    tr = k >= 1 and r in ("r3", "r4", "r5")
                    rows.append((f"P{p}K{k}", r, 10 + rng.normal(0, 0.1 if not tr else 0.3), tr,
                                 rng.uniform(0, 0.05) if tr else np.nan, (0.1 if p % 2 else 0.4) if tr else np.nan, f"prot{p}"))
        d = pd.DataFrame(rows, columns=["key", "run", "n", "is_transfer", "p", "se", "prot"])
        prot = d.drop_duplicates("key").set_index("key").prot
        w0, _ = rollup.learn_weights(d.drop(columns=["se"]), prot, runs)
        w1, _ = rollup.learn_weights(d, prot, runs)
        t = w1.is_transfer.values
        lo = w1.w.values[t & (w1.se.values == 0.1)].mean()
        hi = w1.w.values[t & (w1.se.values == 0.4)].mean()
        self.assertGreater(lo, hi)
        self.assertTrue(np.allclose(w0.w.values[~t], w1.w.values[~t]))

    def test_null_species_normalisation(self):
        # run B has a 2x loading of the changing species only; the all-species median moves, the null-species one does not
        rng = np.random.default_rng(5)
        rows = []
        for i in range(300):
            sp = "YEAST" if i < 100 else "UPS"
            for r in ("A", "B"):
                rows.append((f"K{i}", r, 2.0 ** (10 + rng.normal(0, 0.05) + (1.0 if sp == "UPS" and r == "B" else 0.0)), sp))
        d = pd.DataFrame(rows, columns=["key", "run", "quantity", "sp"])
        null_keys = set(d.key[d.sp == "YEAST"])
        a, flag_a, _ = rollup.normalise(d, ["A", "B"])
        b, flag_b, nref = rollup.normalise(d, ["A", "B"], null_keys)
        off = lambda x: x[(x.sp == "YEAST") & (x.run == "B")].n.median() - x[(x.sp == "YEAST") & (x.run == "A")].n.median()
        self.assertGreater(abs(off(a)), 0.5)
        self.assertLess(abs(off(b)), 0.05)
        self.assertIn(flag_b, ("null", "null-fb90"))
        self.assertEqual(nref, 100)


class RollupArms(unittest.TestCase):
    @staticmethod
    def _cells(seed=6, off=-0.5):
        # 2 conditions x 3 runs; precursors transferred in some runs read `off` low (selection), the truth is equal levels
        rng = np.random.default_rng(seed)
        runs = ["A_1", "A_2", "A_3", "B_1", "B_2", "B_3"]
        cond = {r: r[0] for r in runs}
        rows = []
        for p in range(60):
            for k in range(4):
                base = rng.normal(20, 1)
                for r in runs:
                    tr = (k + int(r[-1])) % 3 == 0 or (r[0] == "B" and k == 0)
                    rows.append((f"P{p}K{k}", r, base + rng.normal(0, 0.05) + (off if tr else 0.0), tr, f"prot{p}"))
        d = pd.DataFrame(rows, columns=["key", "run", "n", "is_transfer", "prot"])
        return d, d.drop_duplicates("key").set_index("key").prot, runs, cond

    def test_celltype_offset_is_learned_and_removed(self):
        d, prot, runs, cond = self._cells()
        off, info = rollup.celltype_offsets(d, cond)
        self.assertAlmostEqual(info["delta0"], -0.5, delta=0.05)
        self.assertTrue(np.allclose(off.values, -0.5, atol=0.1))
        P0 = rollup.rollup(d, prot, runs)
        P1 = rollup.rollup(rollup.apply_celltype(d, off), prot, runs)
        fc = lambda P: (P[["B_1", "B_2", "B_3"]].mean(1) - P[["A_1", "A_2", "A_3"]].mean(1)).abs().median()
        self.assertLess(fc(P1), fc(P0))
        self.assertLess(fc(P1), 0.05)
        raw = d.assign(quantity=np.exp2(d.n))
        adj = rollup.adjust_raw(raw, off)
        t = raw.is_transfer.values
        self.assertTrue(np.allclose(np.log2(adj.quantity.values[t]) - raw.n.values[t], -off.reindex(raw.key[t]).values))
        self.assertTrue(np.allclose(adj.quantity.values[~t], raw.quantity.values[~t]))

    def test_no_offset_without_transfer_bias(self):
        d, _, _, cond = self._cells(off=0.0)
        off, info = rollup.celltype_offsets(d, cond)
        self.assertLess(abs(info["delta0"]), 0.02)
        self.assertTrue(np.all(np.abs(off.values) < 0.05))

    def test_censored_rollup(self):
        d, prot, runs, cond = self._cells(off=0.0)
        sig = rollup.identified_sigma(d, prot, runs)
        self.assertAlmostEqual(sig, 0.05, delta=0.02)
        P0 = rollup.rollup(d, prot, runs)
        P1 = rollup.rollup(d, prot, runs, sig)
        P2 = rollup.rollup(d.assign(is_transfer=False), prot, runs, sig)
        self.assertTrue(np.allclose(P2.values, P0.values))                  # no transfer: same as median polish
        self.assertLess((P1.values - P0.values).mean(), 0.0)                 # censored-low cells pull the protein down
        self.assertLess(np.abs(P1.values - P0.values).max(), 4 * sig)

    def test_balance_equalises_transfer_share(self):
        d, prot, runs, cond = self._cells()
        b = rollup.balance_weights(d, prot, cond)
        b["p"] = b.key.map(prot)
        b["c"] = b.run.map(cond)
        b["wt"] = np.where(b.is_transfer, b.w, 0.0)
        s_pc = b.groupby(["p", "c"]).wt.sum() / b.groupby(["p", "c"]).w.sum()
        s_p = b.groupby("p").wt.sum() / b.groupby("p").w.sum()
        u = d.assign(p=d.key.map(prot), c=d.run.map(cond))
        s0 = u.groupby(["p", "c"]).is_transfer.mean()
        self.assertGreater(s0.groupby(level=0).agg(lambda v: v.max() - v.min()).max(), 0.05)   # shares differ before
        dev = (s_pc - s_p.reindex(s_pc.index.get_level_values(0)).values).abs()
        self.assertLess(dev.max(), 1e-9)                                                       # equal after
        self.assertTrue(np.allclose(b.w.values[~b.is_transfer.values], 1.0))


class Smoke(unittest.TestCase):
    def test_guard(self):
        a = G.tagged(pd.DataFrame({"k": [1, 2], "x": [1.0, 2.0]}), "A:1")
        b = G.tagged(pd.DataFrame({"k": [1, 2], "y": [3.0, 4.0]}), "B:1")
        with self.assertRaises(AssertionError):
            G.join(a, b, "k")
        self.assertEqual(G.join(a, G.tagged(b, "A:1"), "k").shape[0], 2)
        with self.assertRaises(AssertionError):
            G.assert_cols_agree([1.0, 2.0], [1.0, 3.0], tol=1e-6, what="demo")

    def test_recover_p(self):
        p = np.array([0.1, 0.3, 0.5])
        tr = pd.DataFrame({"run": "r", "quant_q": np.cumsum(p) / np.arange(1, 4)})
        self.assertTrue(np.allclose(readers.recover_p(tr).values, p))
        # rows in any order: p must stay attached to its own row
        p2 = np.array([0.05, 0.2, 0.9])
        tr2 = pd.concat([tr.assign(p=p), pd.DataFrame({"run": "r2", "quant_q": np.cumsum(p2) / np.arange(1, 4), "p": p2})])
        tr2 = tr2.sample(frac=1, random_state=3).reset_index(drop=True)
        self.assertTrue(np.allclose(readers.recover_p(tr2).values, tr2.p.values))
        # rows with equal p share the running mean at the end of their step (as finalize writes it): every row gets its p back
        p3 = np.array([0.1, 0.2, 0.2, 0.2, 0.5, 0.5])
        ends = {0.1: 1, 0.2: 4, 0.5: 6}
        q3 = np.array([np.sort(p3)[:ends[v]].mean() for v in p3])
        tr3 = pd.DataFrame({"run": "r", "quant_q": q3, "p": p3}).sample(frac=1, random_state=5).reset_index(drop=True)
        self.assertTrue(np.allclose(readers.recover_p(tr3).values, tr3.p.values))
        # a table with measurement_q: p comes from that column over every accepted transfer (shared-feature rows are part of
        # the running mean), whatever quant_q holds; other rows get none
        m = pd.DataFrame({"run": "r", "evidence_type": ["transfer_ms1", "shared_feature", "transfer_ms2", "transfer_ms1",
                                                        "below_threshold", "identified"],
                          "measurement_q": [0.1, 0.175, 0.175, 0.175, np.nan, np.nan],
                          "quant_q": [0.3, 0.175, 0.4, 0.175, 0.6, 0.001]})
        got = readers.transfer_p(m, set(m.columns))
        self.assertTrue(np.allclose(got.values[:4], [0.1, 0.2, 0.2, 0.2]) and got.iloc[4:].isna().all())
        old = m.drop(columns="measurement_q").assign(quant_q=m.measurement_q.fillna(m.quant_q))
        self.assertTrue(np.allclose(readers.transfer_p(old, set(old.columns)).values[:4], [0.1, 0.2, 0.2, 0.2]))

    def test_downstream(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_dataset(tmp)
            out = f"{tmp}/res.json"
            downstream.main(["--name", "synthetic", "--design", f"{tmp}/design.tsv", "--amounts", f"{tmp}/amounts.tsv",
                             "--fasta", f"{tmp}/db.fasta", "--classes", "HUMAN,YEAST", "--null", "HUMAN",
                             "--andes", f"andes:default:{tmp}/final.parquet", "--andes", f"andes_V:weights:{tmp}/final.parquet",
                             "--andes", f"andes_Vb:weights-bias:{tmp}/final.parquet",
                             "--maxquant", f"MQ:{tmp}/evidence.txt", "--norm-null", "--out", out])
            with open(out) as f:
                res = json.load(f)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                scorecard.main(["--results", out])
        self.assertIn("DE TP, no cut, andes", buf.getvalue())
        for title in ("DE by BH family", "True positives at matched FDP", "intersection family", "null-species normalisation"):
            self.assertIn(title, buf.getvalue())
        self.assertEqual(res["families"]["intersection"], 170)
        for arm in ("andes", "MQ"):
            fam = res["arms"][arm]["de_family"]
            self.assertEqual(fam["inter"]["tested"], fam["own"]["tested"])          # identical protein sets here
            self.assertGreater(fam["inter"]["auc_mean"], 0.9)
            self.assertLessEqual(fam["inter"]["tp_at_fdp"]["1"], fam["inter"]["tp_at_fdp"]["10"])
        for arm in ("andes", "andes_V", "MQ"):
            de = res["arms"][arm]["de"]
            self.assertGreaterEqual(de["TPs"], 15, arm)      # 20 changing proteins, sign-correct
            self.assertEqual(de["TPs"], de["TP"], arm)
            self.assertLessEqual(de["FP"], 3, arm)           # null species: at most chance-level calls
            self.assertEqual(de["FP5"], 0, arm)
            acc = res["arms"][arm]["acc_own_sp"]["_all"]
            self.assertLess(acc["share_gt1"], 0.01, arm)
            self.assertEqual(res["arms"][arm]["proteins_ge2"], 170, arm)
        self.assertEqual(res["shared_cells"], 170 * 3 * len(RUNS))
        self.assertEqual(res["nullnorm_families"]["null"], "HUMAN")
        for arm in ("andes", "andes_Vb", "MQ"):
            nn = res["arms"][arm]["nullnorm"]
            self.assertEqual(nn["reference_precursors"], 450, arm)   # 150 human proteins x 3 precursors
            self.assertGreaterEqual(nn["de"]["TPs"], 15, arm)
        self.assertEqual(res["rollup"], "median-polish")

    def test_downstream_rollup_arms(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_dataset(tmp)
            for how in ("celltype", "balance", "celltype+balance", "censored"):
                out = f"{tmp}/res_{how}.json"
                downstream.main(["--name", "synthetic", "--design", f"{tmp}/design.tsv", "--amounts", f"{tmp}/amounts.tsv",
                                 "--fasta", f"{tmp}/db.fasta", "--classes", "HUMAN,YEAST", "--null", "HUMAN",
                                 "--andes", f"andes:default:{tmp}/final.parquet", "--andes", f"andes_V:weights:{tmp}/final.parquet",
                                 "--maxquant", f"MQ:{tmp}/evidence.txt", "--norm-null", "--rollup", how, "--out", out])
                with open(out) as f:
                    res = json.load(f)
                self.assertEqual(res["rollup"], how)
                for arm in ("andes", "andes_V", "MQ"):
                    de = res["arms"][arm]["de"]
                    self.assertGreaterEqual(de["TPs"], 15, (how, arm))
                    self.assertLessEqual(de["FP"], 3, (how, arm))
                    self.assertGreaterEqual(res["arms"][arm]["nullnorm"]["de"]["TPs"], 15, (how, arm))
                    if "celltype" in how:
                        self.assertIn("delta0", res["arms"][arm]["celltype"])
                    if how == "censored":
                        self.assertGreater(res["arms"][arm]["censor_sigma"], 0)


class SuiteParts(unittest.TestCase):
    def test_suite_board_gate_and_helpers(self):
        from quant_eval import board, gate, masked, matched, proteobench, suite
        with tempfile.TemporaryDirectory() as tmp:
            make_dataset(tmp)
            man = {"reference_build": "main", "builds": ["main", "cand"], "datasets": {
                "syn": {"label": "synthetic", "design": f"{tmp}/design.tsv", "amounts": f"{tmp}/amounts.tsv", "fasta": f"{tmp}/db.fasta",
                        "classes": "HUMAN,YEAST", "null": "HUMAN", "tools": {"maxquant": {"MQ": f"{tmp}/evidence.txt"}},
                        "andes": {b: {"42": {"finalize": f"{tmp}/final.parquet"}} for b in ("main", "cand")}},
                "ho": {"label": "held", "held_out": True, "design": f"{tmp}/design.tsv", "fasta": f"{tmp}/db.fasta", "classes": "HUMAN"}}}
            json.dump(man, open(f"{tmp}/m.json", "w"))
            out = f"{tmp}/res"
            with self.assertRaises(SystemExit):                      # held-out sets are refused outside the explicit mode
                suite.main(["--manifest", f"{tmp}/m.json", "--out", out, "--only", "ho", "--seeds", "42"])
            suite.main(["--manifest", f"{tmp}/m.json", "--out", out, "--seeds", "42"])
            r = json.load(open(f"{out}/syn_s42.json"))
            self.assertIn("cell_accuracy", r)
            self.assertLess(r["cell_accuracy"]["arms"]["main"]["bad"], 1.0)
            self.assertIn("main_H", r["arms"])
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                board.main(["--results", out])
            self.assertIn("andes main V", buf.getvalue())
            res = gate.run({"syn": {"42": r}}, "cand", "main")
            unmeasured = {"wrong_peak", "ups1_within2x", "matched_depth", "cost"}    # no masked run, UPS set or timing files here
            self.assertEqual({k for k, v in res.items() if not v["pass"]}, unmeasured, res)
            bad = json.loads(json.dumps(r))
            bad["arms"]["cand"]["ident_rows"] -= 1
            self.assertFalse(gate.run({"syn": {"42": bad}}, "cand", "main")["identified"]["pass"])
            ho = dict(r, held_out=True)
            json.dump(ho, open(f"{out}/x_s1.json", "w"))
            json.dump(dict(ho, suite_dataset="x", seed="1"), open(f"{out}/x_s1.json", "w"))
            with self.assertRaises(SystemExit):
                gate.main(["--results", out, "--candidate", "cand"])
            # ProteoBench custom input
            proteobench.main(["--finalize", f"{tmp}/final.parquet", "--design", f"{tmp}/design.tsv", "--fasta", f"{tmp}/db.fasta", "--out-prefix", f"{tmp}/pb"])
            pb = pd.read_csv(f"{tmp}/pb_custom_input.tsv", sep="\t")
            self.assertEqual(list(pb.columns[:4]), ["Sequence", "Proforma", "Charge", "Proteins"])
            self.assertEqual(len(pb), 510)
        self.assertEqual(proteobench.proforma("AC[+57.02146]M[+15.99491]K/2"), ("AC[Carbamidomethyl]M[Oxidation]K", 2))
        self.assertEqual(proteobench.proforma("M[+42.01057]PEK/3")[0], "[Acetyl]-MPEK")
        # masked curve and matched cut
        lt = pd.DataFrame({"run_stem": "r", "quant_q": np.linspace(0.0005, 0.1, 4000), "levelA": False})
        lt["wrong"] = (lt.quant_q > 0.03)
        cur = masked.wrong_curve(lt)
        self.assertEqual(masked.tau_for_rate(cur, 0.0), 0.03)
        ref = masked.wrong_curve(lt.assign(wrong=lt.quant_q > 0.01))
        self.assertEqual(matched.matched_cut("c", "r", {"c": cur, "r": ref}, {})["tau"], 0.03)
        self.assertEqual(matched.matched_cut("r", "r", {}, {})["tau"], 0.01)
        # noise-aware: a rate above the reference's by less than the reference's own seed spread does not tighten the cut
        sparse = masked.wrong_curve(lt.assign(wrong=(np.arange(len(lt)) % 333 == 0)))
        clean = masked.wrong_curve(lt.assign(wrong=False))
        self.assertIsNone(matched.matched_cut("c", "r", {"c": sparse, "r": clean}, {})["tau"])
        self.assertEqual(matched.matched_cut("c", "r", {"c": sparse, "r": clean}, {}, tol={"wrong": 0.004})["tau"], 0.1)
        self.assertIsNone(matched.matched_cut("c", "r", {"c": sparse, "r": clean}, {}, tol={"wrong": 0.002})["tau"])


def gate_result():
    """A suite result in which every gate criterion has data and the candidate equals the baseline."""
    fam = {"TP": 100, "FP": 2, "TP5": 80, "FP5": 1}
    arm = {"ident_rows": 1000, "de_family": {"inter": fam}, "precursors": 900, "transfer_rows": 300,
           "ups_design": {"1": {"t1.0": 20}}}
    peak = {"n": 500, "wrong": 5}
    builds = ["main", "cand"]
    return {"builds": builds, "classes": ["UPS", "YEAST"],
            "arms": {b + v: dict(arm) for b in builds for v in ("", "_V", "_H", "_M")},
            "cell_accuracy": {"arms": {b: {"bad": 1.0, "bad_bright": 0.5, "rep_sd_top": 0.1} for b in builds}},
            "wrong_peak": {b: [dict(peak, tau=0.01, A=dict(peak), B=dict(peak))] for b in builds},
            "cost": {b: {"cpu_s": 10.0, "rss_gb": 2.0, "wall_s": 5.0, "files": 1} for b in builds}}


class GateNeedsData(unittest.TestCase):
    def failed(self, result):
        from quant_eval import gate
        return {k for k, v in gate.run({"syn": {"42": result}}, "cand", "main").items() if not v["pass"]}

    def test_complete_result_passes(self):
        self.assertEqual(self.failed(gate_result()), set())

    def test_empty_results_folder_fails_and_says_so(self):
        from quant_eval import gate
        with tempfile.TemporaryDirectory() as tmp:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf), self.assertRaises(SystemExit) as stop:
                gate.main(["--results", tmp, "--candidate", "cand"])
        self.assertNotIn(stop.exception.code, (0, None))
        self.assertIn("no suite result", buf.getvalue() + str(stop.exception.code))

    def test_missing_build_fails(self):
        r = gate_result()
        r["builds"] = ["main"]
        self.assertTrue(self.failed(r))

    def test_criterion_without_data_fails(self):
        for criterion, drop in (("identified", "cell_accuracy"), ("wrong_peak", "wrong_peak"), ("cost", "cost")):
            r = gate_result()
            del r[drop]
            self.assertIn(criterion, self.failed(r), criterion)
        for criterion, key in (("ups1_within2x", "ups_design"), ("de", "de_family")):
            r = gate_result()
            for arm in r["arms"].values():
                del arm[key]
            self.assertIn(criterion, self.failed(r), criterion)
        r = gate_result()
        del r["arms"]["cand_M"]
        self.assertIn("matched_depth", self.failed(r))


class MaskedTruth(unittest.TestCase):
    def test_an_identified_fit_without_ms1_support_is_no_reference(self):
        """As the program's pseudo-transfer comparison: llr not above zero gives no apex to compare with."""
        from quant_eval import masked
        cols = ["precursor", "run", "kind", "role", "t0", "w", "llr", "quantity", "ms2_n_matched", "ms2_angle"]
        with tempfile.TemporaryDirectory() as tmp:
            for name, role, rows in (("full", 0, [(100.0, 25.0), (100.0, 0.0), (100.0, -3.0)]),
                                     ("masked", 1, [(100.0, 9.0), (160.0, 9.0), (160.0, 9.0)])):
                os.mkdir(f"{tmp}/{name}")
                pd.DataFrame({"run": [0], "stem": ["r"]}).to_parquet(f"{tmp}/{name}/alignment.parquet")
                pd.DataFrame({"key": ["a/2", "b/2", "c/2"]}).to_parquet(f"{tmp}/{name}/library.parquet")
                pd.DataFrame([(i, 0, 0, role, t0, 5.0, llr, 1.0, 0, 0.0) for i, (t0, llr) in enumerate(rows)],
                             columns=cols).to_parquet(f"{tmp}/{name}/r.extract.parquet")
            pd.DataFrame({"precursor": ["a/2", "b/2", "c/2"], "run": ["r"] * 3}).to_parquet(f"{tmp}/pairs.parquet")
            pd.DataFrame({"precursor_key": ["a/2", "b/2", "c/2"], "run": ["r"] * 3, "evidence_type": ["transfer"] * 3,
                          "quant_q": [0.001] * 3}).to_parquet(f"{tmp}/fin.parquet")
            lt = masked.labelled_transfers(f"{tmp}/full", f"{tmp}/masked", f"{tmp}/pairs.parquet", f"{tmp}/fin.parquet")
        self.assertEqual(len(lt), 1)
        self.assertEqual(int(lt.wrong.sum()), 0)


if __name__ == "__main__":
    unittest.main()
