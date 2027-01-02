#!/usr/bin/env python3
"""Tests for the TMT known-ratio scorer (../tmt_ratios.py) on simulated tables with known answers.

Needs numpy and pandas. No network:  python3 -I docs/benchmarks/tests/test_tmt_ratios.py
"""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import render  # noqa: E402
import tmt_ratios as tr  # noqa: E402

CONFIG = json.loads(tr.CONFIG.read_text())
DESIGNS = CONFIG["designs"]
PROTEINS = 1500
CHANGED = 400


def simulate(design, noise, kept=1.0, seed=1):
    rng = np.random.default_rng(seed)
    background = np.arange(PROTEINS) >= CHANGED
    amounts = np.array([a or 0.001 for a in design["amounts"]], float)
    signal = np.where(background[:, None], 0, kept * np.log2(amounts))
    values = 2 ** (15 + signal + rng.normal(0, noise, signal.shape))
    return tr.measure_amounts(values, background, design["amounts"], design["compare"]), background


def median(m, key, background):
    return np.nanmedian(m[key][~background])


class Measures(unittest.TestCase):
    def test_exact_ratios_have_no_error_and_no_compression(self):
        for name, design in DESIGNS.items():
            if "plexes" in design:
                continue
            m, b = simulate(design, 1e-8)
            self.assertLess(np.nanmax(m["error"]), 1e-6, name)
            self.assertAlmostEqual(median(m, "kept", b), 1, 6, name)
            self.assertTrue(m["quantified"].all(), name)

    def test_noise_raises_the_error_and_compression_lowers_the_slope(self):
        design = DESIGNS["PXD020815"]
        (good, b), (noisy, _), (half, _) = simulate(design, 0.1), simulate(design, 0.3), simulate(design, 0.1, 0.5)
        self.assertGreater(median(noisy, "error", b), 2 * median(good, "error", b))
        self.assertAlmostEqual(median(half, "kept", b), 0.5, 1)
        one = np.ones(PROTEINS)
        self.assertGreater(tr.found(good, b, one), tr.found(noisy, b, one))
        self.assertLess(tr.error_ratio(good, noisy, b, one), np.log(0.5))
        self.assertEqual(tr.error_ratio(good, good, b, one), 0)

    def test_without_a_change_the_cut_passes_its_share_of_one_direction(self):
        design = DESIGNS["PXD020815"]
        m, b = simulate(design, 0.3, 0)
        share = tr.found(m, b, np.ones(PROTEINS)) / (CHANGED * len(design["compare"]))
        self.assertAlmostEqual(share, np.mean(tr.CUTS) / 2, delta=0.012)

    def test_a_protein_without_a_value_at_one_amount_is_not_quantified(self):
        design = DESIGNS["PXD040449"]
        background = np.array([False, True, True, True])
        values = np.random.default_rng(2).uniform(90, 110, (4, 16))
        values[0, [i for i, a in enumerate(design["amounts"]) if a == 12]] = 0
        m = tr.measure_amounts(values, background, design["amounts"], design["compare"])
        self.assertEqual(m["quantified"][:, 0].tolist(), [False, True, True, True])

    def test_amounts_of_different_media_are_not_compared(self):
        rng = np.random.default_rng(3)
        plexes = {int(p): c for p, c in DESIGNS["PXD036799"]["plexes"].items()}
        background = np.arange(PROTEINS) >= CHANGED
        media = {m: rng.normal(0, 2, PROTEINS) for c in plexes.values() for _, m in c}
        values = {}
        for p, channels in plexes.items():
            signal = np.stack([np.log2(a or 0.001) + media[m] for a, m in channels], 1)
            values[p] = 2 ** np.where(background[:, None], 15, 15 + signal)
        m = tr.measure_media(values, background, plexes)
        self.assertEqual(m["error"].shape, (PROTEINS, len(plexes)))
        self.assertLess(m["error"][~background].max(), 1e-6)
        self.assertAlmostEqual(median(m, "kept", background), 1, 6)


class Tables(unittest.TestCase):
    """One acquisition of PXD040449 in the three tools' own formats."""

    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.root = Path(self.folder.name)
        design = DESIGNS["PXD040449"]
        rng = np.random.default_rng(5)
        self.names = [(f"P{i:04d}", "YEAST" if i < 60 else "HUMAN") for i in range(300)]
        amounts = np.array([a or 1 for a in design["amounts"]], float)
        base = np.where(np.array([s == "YEAST" for _, s in self.names])[:, None], np.log2(amounts), 0) + 15
        self.values = {s: 2 ** (base + rng.normal(0, 0.1, base.shape)) for s in ("42", "1", "FragPipe", "MaxQuant")}
        entries = [f">sp|{a}|{a}_{s} text GN={a}G" for a, s in self.names]
        self.write("database.fasta", [x for e in entries for x in (e, "PEPTIDE", e.replace("|P", "|ENTRAP_P"), "EPPTIDE")])
        for seed in ("42", "1"):
            self.write(f"andes/{seed}/ratios.csv", ["protein," + ",".join(f"P1C{c:02d}" for c in range(16))] + [
                f"{a}," + ",".join(map(str, v)) for (a, _), v in zip(self.names, self.values[seed])])
            q = lambda i: 0.02 if i == 299 else 0.001
            self.write(f"andes/{seed}/protein_groups.tsv", ["lead\taccessions\tprotein_q"] + [
                f"sp|{a}|{a}_{s}\tsp|{a}|{a}_{s}\t{q(i)}" for i, (a, s) in enumerate(self.names)]
                + ["sp|ENTRAP_P0001|X_HUMAN\tsp|ENTRAP_P0001|X_HUMAN\t0.005", "XXX_P1\tXXX_P1\t0.001"])
        self.write("fragpipe/protein.tsv", ["Protein"] + [f"sp|{a}|{a}_{s}" for a, s in self.names])
        self.write("fragpipe/abundance_gene_MD.tsv", ["ProteinID\t" + "\t".join(f"plex1_{c + 1:02d}" for c in range(16))] + [
            a + "\t" + "\t".join(map(str, np.log2(v))) for (a, _), v in zip(self.names, self.values["FragPipe"])])
        flags = "Reverse\tPotential contaminant\tOnly identified by site"
        self.write("maxquant/proteinGroups.txt", [f"Majority protein IDs\t{flags}\t" + "\t".join(
            f"Reporter intensity corrected {c + 1} p1" for c in range(16))] + [
            f"X{a};{a}\t{'+' if i == 0 else ''}\t\t\t" + "\t".join(map(str, v))
            for i, ((a, _), v) in enumerate(zip(self.names, self.values["MaxQuant"]))])

    def tearDown(self):
        self.folder.cleanup()

    def write(self, name, lines):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines) + "\n")

    def test_each_tool_is_read_from_its_own_table_after_its_own_filter(self):
        names, background, m, groups = tr.load(self.root, DESIGNS["PXD040449"], ("42", "1"))
        self.assertEqual(len(names), 300)
        self.assertEqual(int(background.sum()), 240)
        self.assertEqual({k: int(v["quantified"].sum()) for k, v in m.items()},
                         {"42": 299, "1": 299, "FragPipe": 300, "MaxQuant": 299})
        self.assertEqual(groups["42"], (300, 1))
        self.assertLess(median(m["MaxQuant"], "error", background), 0.15)

    def test_two_proteins_of_one_gene_count_once_for_every_tool(self):
        """FragPipe's table has one row per gene; P0060 and P0061 are two human proteins of one gene."""
        fasta = (self.root / "database.fasta").read_text()
        self.write("database.fasta", [fasta.replace("GN=P0061G", "GN=P0060G").rstrip("\n")])
        table = (self.root / "fragpipe/abundance_gene_MD.tsv").read_text().splitlines()
        self.write("fragpipe/abundance_gene_MD.tsv", [x for x in table if not x.startswith("P0061\t")])
        names, _, m, _ = tr.load(self.root, DESIGNS["PXD040449"], ("42", "1"))
        self.assertEqual(len(names), 299)
        self.assertEqual({k: int(v["quantified"].sum()) for k, v in m.items()},
                         {"42": 298, "1": 298, "FragPipe": 299, "MaxQuant": 298})

    def test_the_report_holds_every_seed_and_tool(self):
        block = dict(name="one", acquisitions=[dict(id=".", design="PXD040449")])
        scored = tr.score_block((block, DESIGNS, str(self.root), ("42", "1"), 20, 1))
        result = tr.report([scored])
        self.assertEqual(set(result["blocks"][0]["tools"]), {"42", "1", "FragPipe", "MaxQuant"})
        self.assertAlmostEqual(result["pooled"]["FragPipe"]["quantified"]["ratio"], 299 / 300, 4)
        for value in result["pooled"]["MaxQuant"].values():
            self.assertLessEqual(value["seeds"][0], value["ratio"])
            self.assertLessEqual(value["ratio"], value["seeds"][1])


class Representatives(unittest.TestCase):
    """Several groups of one table can carry one gene: the best measured one stands for it."""

    def table(self, *rows):
        groups = [[a] for a, _ in rows]
        species = {a: tr.BACKGROUND if a.startswith("B") else tr.CHANGED for a, _ in rows}
        names = {a: a.split("-")[0] for a, _ in rows}
        values = {1: np.array([v for _, v in rows], float)}
        out = tr.by_protein(dict(andes=(groups, values, None), FragPipe=([], {1: np.zeros((0, 2))}, None),
                                 MaxQuant=([], {1: np.zeros((0, 2))}, None)), species, names)
        return {name: list(v) for (name, _), v in out["andes"][1].iterrows()}

    def test_a_group_without_values_does_not_hide_a_measured_one(self):
        rows = [("G-1", [0, 0]), ("G-2", [100, 200]), ("B", [100, 100])]
        expected = {"G": [100, 200], "B": [100, 100]}
        self.assertEqual(self.table(*rows), expected)
        self.assertEqual(self.table(*rows[::-1]), expected)

    def test_the_most_complete_then_the_most_intense_group_is_taken_in_any_order(self):
        rows = [("G-1", [900, 0]), ("G-2", [100, 200]), ("G-3", [100, 300]), ("B", [100, 100])]
        for order in (rows, rows[::-1]):
            self.assertEqual(self.table(*order)["G"], [100, 300])


class Configuration(unittest.TestCase):
    def test_compared_amounts_step_through_the_wide_range(self):
        for name in ("PXD008259 32-fold", "PXD008259 32-fold, reversed labels"):
            self.assertEqual(DESIGNS[name]["compare"], [[1, 2], [2, 4], [4, 8], [8, 16], [16, 32]])

    def test_every_acquisition_has_a_design_and_every_comparison_two_scored_amounts(self):
        ids = [a["id"] for b in CONFIG["blocks"] for a in b["acquisitions"]]
        self.assertEqual(len(ids), len(set(ids)))
        for b in CONFIG["blocks"]:
            for a in b["acquisitions"]:
                self.assertIn(a["design"], DESIGNS)
        for name, d in DESIGNS.items():
            if "amounts" in d:
                self.assertEqual(len(d["amounts"]), d["channels"], name)
                self.assertTrue(all(x in d["amounts"] and y in d["amounts"] and x < y for x, y in d["compare"]), name)


class Verdicts(unittest.TestCase):
    def test_a_ratio_is_judged_at_the_end_of_the_seed_range_nearest_one(self):
        for seeds, lower_is_better, verdict in (((0.80, 0.90), True, "🟢 ahead"), ((0.80, 0.92), True, "🟡 on par"),
                                                ((0.97, 1.30), True, "🟡 on par"), ((1.12, 1.20), True, "🔴 behind"),
                                                ((1.12, 1.20), False, "🟢 ahead"), ((1.55, 1.70), False, "🟢 well ahead"),
                                                ((0.50, 0.60), False, "🔴 well behind")):
            self.assertEqual(render.ratio_verdict(seeds, lower_is_better), verdict)


if __name__ == "__main__":
    unittest.main()
