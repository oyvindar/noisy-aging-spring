"""Regression checks for the working paper and its probability animation."""
import json
from math import log
from pathlib import Path
import shutil
import subprocess
import unittest

import numpy as np
from scipy.stats import kstwobign

from compare import quiet, wall_gaps
from verify import check
from bounds import bounds
from ou_check import proxy

HERE = Path(__file__).resolve().parent


class CriticalLimitTests(unittest.TestCase):
    def test_bounds_at_all_four_ages(self):
        for epsilon, offset in [(1., 0), (.1, 100)]:
            with self.subTest(epsilon=epsilon):
                _, upper = bounds(.01, (30 + offset) * log(10), eps=epsilon)
                lower, _ = bounds(.01, (48 + offset) * log(10), eps=epsilon)
                self.assertLess(upper, .412)
                self.assertGreater(lower, .55)

    def test_brownian_bridge(self):
        for u in (.55, .85, 1.2):
            actual = proxy(2 * np.log10(u), delta=.5, N=256, dt=.05)
            self.assertAlmostEqual(actual, kstwobign.cdf(u), delta=2e-5)

    def test_proxy_table(self):
        rows = np.loadtxt(HERE / 'ou_check.csv', delimiter=',', skiprows=1)
        early, late, median = rows[-1, 3:]
        self.assertAlmostEqual(early, .114552, places=6)
        self.assertAlmostEqual(late, .910146, places=6)
        self.assertAlmostEqual(median, 37.95275, places=5)
        self.assertLess(abs(median - rows[-2, -1]), 1e-5)
        self.assertAlmostEqual(proxy(median, N=256, dt=.05), .5, delta=.0001)

    def test_curve_and_plot_markers(self):
        time, cdf, low, high = np.loadtxt(
            HERE / 'curve.csv', delimiter=',', skiprows=1).T
        self.assertTrue(np.all(np.diff(time) > 0))
        self.assertTrue(np.all(np.diff(cdf) > 0))
        self.assertTrue(np.all((0 <= low) & (low <= cdf) & (cdf <= high) & (high <= 1)))
        np.testing.assert_allclose(np.interp([30, 48], time, cdf),
                                   [.114552, .910146], atol=.0001)
        self.assertAlmostEqual(np.interp(.5, cdf, time), 37.953, delta=.005)

    def test_one_sided_quadrature(self):
        check()

    def test_quiet_cutoff(self):
        for horizon in (1000., 2000., 5000.):
            self.assertAlmostEqual(quiet(horizon), 17.79602060, places=7)

    def test_wall_sensitivity(self):
        data = np.loadtxt(HERE / 'wall_gaps.csv', delimiter=',', skiprows=1)
        for n, dt, last in [(256, .06, 60), (512, .03, 21)]:
            rows = data[data[:, 0] == n]
            np.testing.assert_array_equal(rows[:, 1], np.arange(15, last+.5, .5))
            gaps = abs(rows[:, 3:])
            self.assertLess(gaps.max(), 5.5e-9)
            self.assertGreater(gaps[0].max(), 5.3e-9)
            self.assertEqual(gaps.max(axis=1).argmax(), 0)
            np.testing.assert_allclose(rows[0, 2:], wall_gaps(15, n, dt), atol=2e-13)

    @unittest.skipUnless(shutil.which('ffprobe'), 'ffprobe unavailable')
    def test_animation_specs(self):
        slug, seconds = 'kick-probability', 20
        for ext, fps, width in [('gif', 12, 864), ('mp4', 24, 1280)]:
            with self.subTest(name=slug, ext=ext):
                filename = HERE / 'animations' / f'{slug}.{ext}'
                streams = json.loads(subprocess.check_output([
                    'ffprobe', '-v', 'error', '-show_streams', '-of',
                    'json', str(filename)]))['streams']
                self.assertEqual(len(streams), 1)
                self.assertEqual(streams[0]['width'], width)
                self.assertEqual(int(streams[0]['nb_frames']), fps * seconds)
                self.assertAlmostEqual(float(streams[0]['duration']), seconds, places=2)


if __name__ == '__main__':
    unittest.main()
