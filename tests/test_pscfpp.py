"""Replay saved PSCF++ outputs, without a compiler or external packages beyond NumPy."""
import csv
from pathlib import Path
import unittest
import zipfile

import numpy as np

from pscfpp.report import audit, iterations, weights

DATA = Path(__file__).resolve().parents[1]/"data/pscfpp"


class PSCFPlusPlus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with zipfile.ZipFile(DATA/"results.zip") as z:
            cls.tables = audit(zipfile.Path(z))

    def test_saved_tables(self):
        for table, rows in self.tables.items():
            with (DATA/(table+".csv")).open() as f:
                stored = list(csv.DictReader(f))
            self.assertEqual(len(stored), len(rows))
            self.assertEqual(set(stored[0]), set(rows[0]))
            self.assertEqual([r["case"] for r in stored], [r["case"] for r in rows])
            for key in rows[0]:
                if key not in ("case", "mesh"):
                    np.testing.assert_allclose([float(r[key]) for r in stored],
                                               [r[key] for r in rows], rtol=1e-10, atol=1e-13)

    def test_radial_geometry_and_refinement(self):
        points = {row["case"]: row for row in self.tables["micelles"]}
        for name, radius, moment in (("sphere", .47642, .6), ("cylinder", .30881, .5)):
            w = weights(401, name == "sphere")
            self.assertAlmostEqual(w @ np.linspace(0, 1, 401)**2, moment, delta=1e-5)
            base = points[name]
            self.assertAlmostEqual(base["R_half"], radius, delta=1e-5)
            self.assertAlmostEqual(base["R_half"], points[name+"_nr"]["R_half"], delta=1e-7)
            self.assertAlmostEqual(base["R_half"], points[name+"_fine"]["R_half"], delta=5e-5)
            self.assertGreater(abs(base["omega_ex"]-points[name+"_fine"]["omega_ex"]), .03)

    def test_sweeps(self):
        rows = self.tables["sweeps"]
        self.assertEqual(len(rows), 402)
        self.assertAlmostEqual(rows[200]["deltaV"], rows[201]["deltaV"], delta=.001)
        self.assertEqual(np.argmin([r["phi"] for r in rows[201:]]), 31)
        self.assertTrue(all(r["R_half"] > s["R_half"] for r, s in zip(rows[201:], rows[202:])))

    def test_periodic_agreement(self):
        rows = self.tables["matched"]
        for key in ("delta", "delta_old"):
            self.assertEqual([r["case"] for r in sorted(rows, key=lambda r: r[key])],
                             ["match_gyr", "match_hex", "match_lam", "match_bcc"])
        self.assertLess(max(r["abs_dF"] for r in rows), 2e-7)
        self.assertLess(max(r["abs_da"] for r in rows), 2e-8)

    def test_reject_incomplete_run(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/"log").write_text("Iteration 1, error = 1e-12\nConverged\n")
            with self.assertRaises(ValueError):
                iterations(d)
