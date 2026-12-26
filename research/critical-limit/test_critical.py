"""Regression checks for the working paper and its two animations."""
import json
from math import log
from pathlib import Path
import shutil
import subprocess
import unittest

import numpy as np
from scipy.stats import kstwobign

from animate import walls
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

    def test_illustrative_trace(self):
        s, y, early, late = walls()
        np.testing.assert_allclose(np.diff(s), .005)
        np.testing.assert_allclose(late / early, 10**.18)
        self.assertTrue(np.any(y > early))
        self.assertTrue(np.all(y < late))

    @unittest.skipUnless(shutil.which('ffprobe'), 'ffprobe unavailable')
    def test_animation_specs(self):
        for slug, seconds in [('brownian-rise', 16), ('kick-probability', 20)]:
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
