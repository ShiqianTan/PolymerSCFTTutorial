import csv
from pathlib import Path
import unittest

import numpy as np

from examples.lamella import solve as solve_1d
from examples.scft_nd import Cell, grid, solve, CASES
from examples.morphology import components, interpolate, render
from examples.phase_scan import optimize, point
from examples.boundary import crossing


class CellTests(unittest.TestCase):
    def test_constant_and_gauge(self):
        for phase in CASES:
            cell = Cell(phase, 4., 12, 40, .3)
            p = np.ones_like(cell.seed)
            a, b, Q, cut = cell.propagate(2*p, p)
            self.assertAlmostEqual(Q, np.exp(-2.4))
            np.testing.assert_allclose(a, .3)
            np.testing.assert_allclose(b, .7)
            self.assertLess(cut, 1e-12)
            a1, b1, Q1, _ = cell.propagate(3*p, p)
            np.testing.assert_allclose([a, b], [a1, b1])
            self.assertAlmostEqual(Q1, Q/np.e)

    def test_orbits_vs_full_fft(self):
        # Random symmetric fields exercise all retained harmonics, not only the seed.
        rng = np.random.default_rng(36)
        for phase in CASES:
            cell = Cell(phase, 5., 12, 20, .35)
            full = Cell(phase, 5., 12, 20, .35, "fft")
            p, u = rng.normal(size=(2, len(cell.weights)))
            a, b, Q, cut = cell.propagate(p, u)
            x, y, Z, _ = full.propagate(p[cell.ids].ravel(), u[cell.ids].ravel())
            np.testing.assert_allclose(a[cell.ids].ravel(), x, atol=2e-12, rtol=0)
            np.testing.assert_allclose(b[cell.ids].ravel(), y, atol=2e-12, rtol=0)
            self.assertAlmostEqual(Q, Z)
            self.assertLess(cut, 2e-12)

    def test_leading_wave_numbers(self):
        for phase, k2 in [("LAM", 1), ("HEX", 4/3), ("BCC", 2), ("G", 6)]:
            wave, spectrum, *_ = grid(phase, 16)
            modes = abs(np.fft.fftn(wave)) > 1e-7
            self.assertAlmostEqual(spectrum[modes].min()/(2*np.pi)**2, k2)

    def test_old_lamellar_convention(self):
        old = solve_1d(nx=32)
        new = solve("LAM", chi_n=15, edge=3.6, n=32)
        self.assertAlmostEqual(new.energy, old.energy, places=6)
        np.testing.assert_allclose(new.a, old.a, atol=1e-6)

    def test_ordered_solutions(self):
        for phase, delta in [("G", -.6693246), ("BCC", -.0212793), ("HEX", -.391716)]:
            state = solve(phase)
            self.assertEqual(state.status, "ordered")
            self.assertAlmostEqual(state.delta, delta, places=6)
            self.assertAlmostEqual(state.a.mean(), state.f)
            self.assertLess(abs(state.a+state.b-1).max(), 1e-7)
            self.assertLess(state.history[-1].max(), 1e-7)
            self.assertLess(state.cut_error, 1e-11)

    def test_invalid_mesh_and_nonconvergence(self):
        for kwargs in [dict(n=13), dict(f=.355), dict(edge=0), dict(backend="X")]:
            with self.assertRaises(ValueError):
                solve("G", **kwargs)
        with self.assertRaises(RuntimeError):
            solve("HEX", max_iter=1)
        self.assertEqual(solve("BCC", seed=0).status, "uniform")


class PhaseTests(unittest.TestCase):
    def test_saved_topology_and_rendering(self):
        for phase in ("HEX", "BCC", "G"):
            with np.load(Path(__file__).resolve().parents[1]/"data/fields"/(phase+".npz")) as d:
                a = d["a"]
                self.assertLess(d["history"][-1].max(), 1e-7)
            for level in (.45, .5, .55):
                parts = components(a > level)
                self.assertEqual([rank for _, rank in parts], [3, 3] if phase=="G" else [0, 0])
            np.testing.assert_allclose(interpolate(a, 2)[(slice(None,None,2),)*a.ndim], a, atol=1e-12)
            image = render(a, phase, pixels=36)
            self.assertTrue(np.isfinite(image).all() and np.ptp(image) > .3)

    def test_optimisation_and_ranking(self):
        s, logs, status = optimize("HEX", .30, 20)
        self.assertEqual(status, "bracketed")
        self.assertTrue(4.1 < s.edge < 4.2)
        self.assertAlmostEqual(s.delta, min(t["delta"] for t in logs if t["status"] == "ordered"))
        row, _ = point((20, .36, 24, 24, 100))
        self.assertEqual(row["best"], "G")
        self.assertGreater(row["gap"], .004)

    def test_bisection(self):
        lo, hi, rows = crossing(n=16, ns=100, xtol=.05)
        self.assertTrue(lo <= 19.02 <= hi)
        self.assertLessEqual(hi-lo, .05)
        self.assertLess(rows[0]["difference"]*rows[1]["difference"], 0)
        with self.assertRaises(ValueError):
            crossing(left="DIS", right="DIS")

    def test_reference_tables(self):
        for name, count in [("scan", 76), ("refined", 11)]:
            path = Path(__file__).resolve().parents[1]/"data"/name
            with (path/"phases.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), count)
            for r in rows:
                values = [(float(r[p]), p) for p in ["DIS", *CASES] if r[p]]
                self.assertEqual(min(values), (float(r["delta"]), r["best"]))


if __name__ == "__main__":
    unittest.main()
