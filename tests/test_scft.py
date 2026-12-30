import unittest

import numpy as np

from examples.lamella import propagate, propagators, solve
from examples.rpa import spinodal, threshold


class TheoryChecks(unittest.TestCase):
    def test_rpa(self):
        k, chi = spinodal()
        self.assertAlmostEqual(k, 1.94557, places=5)
        self.assertAlmostEqual(chi, 10.49487, places=5)
        self.assertAlmostEqual(spinodal(.35)[1], spinodal(.65)[1], places=9)

    def test_constant_fields(self):
        a, b, Q, cuts = propagate(np.full(17, 1.), np.full(17, -2.), 4, 50, .4)
        np.testing.assert_allclose(Q, np.exp(.8))
        np.testing.assert_allclose(cuts, Q)
        np.testing.assert_allclose(a, .4)
        np.testing.assert_allclose(b, .6)

    def test_lamellar_junction(self):
        sol = solve(length=3.7)
        q, back, junction = propagators(sol.p-sol.u, sol.p+sol.u, 3.7, 100, .5)
        self.assertEqual(junction, 50)
        np.testing.assert_array_equal(q[0], 1.)
        np.testing.assert_array_equal(back[-1], 1.)
        # Exchanging A and B translates the symmetric profile by half a period.
        period = q.shape[1]
        np.testing.assert_allclose(q, np.roll(back[::-1], period//2, axis=1), atol=1e-7)
        relative = q*back/q[-1].mean()
        np.testing.assert_allclose(relative.mean(axis=1), 1., atol=1e-12, rtol=0.)
        at_centers_and_interface = relative[[25, junction, 75], :][:, [0, period//4, period//2]]
        np.testing.assert_allclose(at_centers_and_interface,
                                   [[2.26, .82, .06], [.48, 1.66, .48], [.06, .82, 2.26]],
                                   atol=.005)

    def test_cut_and_gauge(self):
        x = np.arange(32)*2*np.pi/32
        wa, wb = np.sin(x), 2*np.cos(x)
        a, b, Q, cuts = propagate(wa, wb, 3., 60, .3)
        a1, b1, Q1, _ = propagate(wa+1, wb+1, 3., 60, .3)
        np.testing.assert_allclose(cuts, Q, rtol=1e-12)
        np.testing.assert_allclose([a.mean(), b.mean()], [.3, .7])
        np.testing.assert_allclose([a, b], [a1, b1])
        self.assertAlmostEqual(Q1, Q/np.e)

    def test_rpa_linear_response(self):
        # Linear response of phi_A-phi_B to u=epsilon*cos(kx), at f=1/2.
        k, eps = 1.8, 1e-4
        wave = np.cos(2*np.pi*np.arange(32)/32)
        a, b, _, _ = propagate(-eps*wave, eps*wave, 2*np.pi/k, 400, .5)
        response = 2*np.mean(wave*(a-b))/eps
        self.assertAlmostEqual(response*threshold(k)/2, 1., delta=5e-5)

    def test_both_branches(self):
        dis = solve(seed=0.)
        lam = solve()
        self.assertAlmostEqual(dis.energy, 3.75)
        self.assertAlmostEqual(lam.energy, 3.43094625, places=6)
        self.assertTrue(np.ptp(lam.a) > .8)
        self.assertLess(np.max(abs(lam.a+lam.b-1)), 1e-8)
        self.assertLess(lam.history[-1].max(), 1e-8)

    def test_low_chi(self):
        self.assertLess(np.ptp(solve(chi_n=9).a), 1e-6)

    def test_bad_inputs_and_nonconvergence(self):
        with self.assertRaises(ValueError):
            solve(ns=51)
        with self.assertRaises(RuntimeError):
            solve(max_iter=1)


if __name__ == "__main__":
    unittest.main()
