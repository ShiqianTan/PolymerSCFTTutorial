"""Check archived SCFT states, double extrapolation, shape selection and convexity."""
from collections import defaultdict
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import numpy as np

from pscfpp.cell import ROOT, V0
from pscfpp.cmc import settings, tag
from pscfpp.cmc_report import derive, extrapolate, load, phase_tables, verify

DATA = ROOT/"data/cmc"


class MicelleThermodynamics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.roots = load(DATA/"roots.csv")
        cls.trials = load(DATA/"trials.csv")

    def test_root_brackets(self):
        self.assertEqual({r["id"] for r in self.roots}, {tag(x) for x in settings()})
        history = defaultdict(list)
        for trial in load(DATA/"steps.csv"):
            history[trial["id"]].append(trial)
            R = trial["R"]
            M = {"S": 4*np.pi*R**3/3, "C": np.pi*R**2, "L": R}[trial["g"]]/V0
            self.assertAlmostEqual(trial["omega"], -trial["dp"]*M, delta=1e-8)
            self.assertAlmostEqual(trial["excess"], (trial["c"]-trial["bulk"])*M, delta=1e-7)
        for r in self.roots:
            self.assertTrue(r["olo"] > 0 > r["ohi"])
            self.assertTrue(r["lo"] < r["c"] < r["hi"])
            self.assertLess(abs(r["omega"]), 1e-6)
            self.assertEqual(r["bulk"], history[r["id"]][-1]["bulk"])

    def test_final_states(self):
        with TemporaryDirectory() as name, ZipFile(DATA/"checks.zip") as archive:
            archive.extractall(name)
            for r in self.roots:
                verify(Path(name)/"roots"/r["id"], r, True)
            for r in self.trials:
                if r["best"] and r["m"] == 2 and r["c"] == .7 and r["f"] in (.125, .3, .425):
                    verify(Path(name)/"phase"/f"m2_{r['f']:.3f}_0.700_{r['g']}", r, False)

    def test_limits(self):
        limits = extrapolate(self.roots)
        results = {r["g"]:r["both_limit"] for r in limits
                   if (r["R"], r["dr_fine"], r["ds_fine"]) == (4, .005, .000625)}
        np.testing.assert_allclose([results[g] for g in "SCL"],
                                   [.00470633, .00538346, .01377873], atol=1e-8)
        for r in limits:
            if (r["g"] == "S" and r["both_limit"] and r["dr_fine"] <= .005
                    and r["ds_fine"] <= .000625):
                self.assertLess(abs(r["both_limit"] - results["S"]), 3e-8)

    def test_cell_minima(self):
        curves = defaultdict(list)
        for t in self.trials:
            curves[t["f"], t["c"], t["g"], t["m"]].append(t)
            self.assertLess(t["packing"], 1e-6)
            self.assertLess(t["residual"], t["tol"])
        self.assertEqual(len(curves), 852)
        for curve in curves.values():
            best, = [t for t in curve if t["best"]]
            self.assertEqual(best["F"], min(t["F"] for t in curve))
            self.assertTrue(min(t["R"] for t in curve) < best["R"] < max(t["R"] for t in curve))

    def test_comparison_and_hull(self):
        points, bounds = phase_tables(self.trials)
        self.assertEqual((len(points), len(bounds)), (102, 12))
        self.assertTrue(all(r["winner1"] == r["winner2"] for r in points))
        self.assertTrue(all(b["lo"] <= b["refined2"] <= b["hi"] for b in bounds))
        self.assertEqual(sum(r["above_hull"] > 0 for r in points), 37)
        layer = {r["c"]:r for r in points if r["f"] == .425}
        tie = -1 + (.7/.85)*(layer[.85]["F"]+1)
        self.assertAlmostEqual(layer[.7]["F"]-tie, layer[.7]["above_hull"])

    def test_offline_tables(self):
        with TemporaryDirectory() as name:
            derive(DATA, Path(name))
            for table in ("limits.csv", "phases.csv", "boundaries.csv"):
                with (DATA/table).open() as original, (Path(name)/table).open() as regenerated:
                    self.assertEqual(list(csv.reader(original)), list(csv.reader(regenerated)))
