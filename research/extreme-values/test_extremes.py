"""Finite numerical diagnostics for pages 11–13. These do not prove the limit."""
from math import erf, erfc, exp, log, log1p, pi, sqrt
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import hyp1f1

from check import integral, inverse_m
from curves import CRITICAL, GRIDS, ROOT, rate


def eigenvalue(z):
    # The even solution of Lf = -lambda f with f(0)=1 is
    # 1F1(-lambda, 1/2, x^2/2). For z>1 it has a root in lambda in (0,1).
    return brentq(lambda lam: hyp1f1(-lam, .5, z*z/2), 0., 1., xtol=1e-16)


def refined_bounds(delta, k):
    """Numerically evaluate the two bounds used for the faster rate."""
    s = k*log(10)
    p = .5+delta
    u = exp(delta*s)
    eta = (16*sqrt(s)+3*s)*exp(-p*s)
    v = u*(1-eta)
    D = erf(v/sqrt(2))
    overlap = 1-D*(inverse_m(v, 2)/inverse_m(v, 1)-1)
    lo = overlap*exp(-integral(v, 2, delta))-2*erfc(v/sqrt(2))

    v = u*(1+eta)
    # Integrate the full wall over positive log time in two pieces.
    # Stopping at z=12 discards positive hazard and increases the upper bound.
    def hazard(t):
        b = v*exp(delta*t+p*log1p(exp(-t)))
        return inverse_m(b, 1)

    cutoff = log(12/v)/delta
    parts = [quad(hazard, a, b, epsabs=1e-12, epsrel=1e-11)[0]
             for a, b in [(0., 32.), (32., cutoff)]]
    hi = exp(-sum(parts))+4*(exp(-4*s)+exp(-3*s)/3)
    return max(0., lo), min(1., hi)


class ExtremeValueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = np.loadtxt(ROOT/'curves.csv', delimiter=',', skiprows=1)

    def test_order_and_initial_overlap(self):
        # Independent of the integral representation of the eigenfunctions.
        x = np.linspace(0, 5.6, 1001)
        previous = np.zeros_like(x)
        for z in (1.4, 1.8, 2.2, 2.4, 2.9, 3.5, 4., 4.8, 5.6):
            lam = eigenvalue(z)
            r1, r2 = (inverse_m(z, j) for j in (1, 2))
            self.assertTrue(r1 <= lam <= r2)
            f = np.where(x < z, hyp1f1(-lam, .5, x*x/2), 0.)
            self.assertTrue(np.all(f >= previous-1e-10))
            self.assertTrue(np.all(np.diff(f) <= 1e-10))
            previous = f
            mean = sqrt(2/pi)*quad(
                lambda t: exp(-t*t/2)*hyp1f1(-lam, .5, t*t/2), 0., z)[0]
            self.assertGreaterEqual(mean, 1-erf(z/sqrt(2))*(r2/r1-1)-1e-12)

    def test_curve_inputs_and_gaps(self):
        for (delta, start), expected in zip(GRIDS, [(2.678, 2.676),
                                                   (1.204, 1.200), (.552, .544)]):
            rows = self.data[self.data[:, 0] == delta]
            grid, local = rows[rows[:, 1] == 256], rows[rows[:, 1] == 512]
            self.assertEqual((len(grid), len(local)), (91, 9))
            np.testing.assert_allclose(grid[:, 3]*delta, start+.005*np.arange(91))
            self.assertTrue(np.all(np.diff(grid[:, 4]) > 0))
            if delta == .01:
                original = np.loadtxt(CRITICAL/'curve.csv', delimiter=',', skiprows=1)
                np.testing.assert_array_equal(grid[:, 3:5], original[:, :2])
            for series, peak in zip((grid, local), expected):
                np.testing.assert_allclose(series[:, 6],
                                           100*(series[:, 4]-series[:, 5]), atol=1e-12)
                self.assertAlmostEqual(np.max(abs(series[:, 6])), peak, delta=.000501)
                for row in series[::4]:
                    self.assertAlmostEqual(row[5], rate(row[3], delta), delta=1e-12)

    def test_refined_bounds_near_transition(self):
        for delta, _ in GRIDS:
            rows = self.data[(self.data[:, 0] == delta) & (self.data[:, 1] == 256)]
            for q in (.1, .25, .5, .65, .75, .9):
                row = rows[np.argmin(abs(rows[:, 4]-q))]
                low, high = refined_bounds(delta, row[3])
                self.assertTrue(low < row[4] < high, (delta, row[3], low, row[4], high))

    def test_rate_median(self):
        k = brentq(lambda x: rate(x, .01)-.5, 30., 48.)
        self.assertAlmostEqual(k, 38.37110, places=5)


if __name__ == '__main__':
    unittest.main()
