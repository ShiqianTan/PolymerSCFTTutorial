import csv
from pathlib import Path
import unittest
from zipfile import ZipFile

import numpy as np


DATA = Path(__file__).resolve().parents[1]/"data/pscf"


def rows(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


class PSCFTests(unittest.TestCase):
    def test_archive_matches_tables(self):
        with ZipFile(DATA/"results.zip") as archive:
            self.assertIsNone(archive.testzip())
            for folder, name, count in [("upstream", "upstream", 70),
                                        ("matched", "matched", 24),
                                        ("refine", "refinement", 2)]:
                records = rows(name+".csv")
                self.assertEqual(len(records), count)
                for r in records:
                    case = folder+"/"+r["case"]+"/"
                    self.assertEqual(archive.read(case+"exitcode").strip(), b"0")
                    self.assertTrue(archive.read(case+"log").strip().endswith(b"FINISH"))
                    step = r["step"]+"." if "sweep" in case or folder=="matched" else ""
                    f = archive.read(case+"out/"+step+"out").decode()
                    lines = [s.strip() for s in f.splitlines()]
                    E = float(lines[lines.index("f_Helmholtz")+1])
                    E0 = float(lines[lines.index("f_homo")+1])
                    self.assertAlmostEqual(E-E0, float(r["delta"]), places=9)
                    self.assertLessEqual(float(r["final_error"]), float(r["tolerance"]))
                    self.assertLess(float(r["mean_error"]), 1e-8)

    def test_consistent_ranking(self):
        points = rows("crosscheck.csv")
        for column in ["pscf_delta", "python_delta"]:
            order = [r["phase"] for r in sorted(points, key=lambda x:float(x[column]))]
            self.assertEqual(order, ["G", "HEX", "LAM", "BCC"])
        self.assertLess(max(float(r["abs_diff"]) for r in points), .0003)

    def test_solution_profile(self):
        grid = np.loadtxt(DATA/"solution_lam.csv", delimiter=",", skiprows=1)[:,1:]
        np.testing.assert_allclose(grid.mean(0), [.175, .325, .5], atol=1e-8)
        np.testing.assert_allclose(grid.sum(1), 1., atol=2e-9, rtol=0)


if __name__ == "__main__":
    unittest.main()
