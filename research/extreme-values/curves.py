"""Compare the integrated exit rate with the moving-wall PDE at finite delta.

Run with the same Python environment as ../critical-limit. Each curve has
91 locations, equally spaced in log age. Use only log10(a), even for a > 1e308.
"""
import csv
from math import exp
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
CRITICAL = ROOT.parent / 'critical-limit'
sys.path.insert(0, str(CRITICAL))
from ou_check import proxy
from check import integral

GRIDS = [(.01, .15), (.003, .24), (.001, .30)]


def rate(k, delta):
    return exp(-integral(10**(delta*k), 1, delta))


def compare(delta, start):
    k = (start + .005*np.arange(91))/delta
    if delta == .01:
        # Reuse exactly the published PDE values, including the animation knots.
        original = np.loadtxt(CRITICAL/'curve.csv', delimiter=',', skiprows=1)
        np.testing.assert_allclose(k, original[:, 0], rtol=1e-13)
        k, pde = original[:, 0], original[:, 1]
    else:
        pde = np.array([proxy(x, delta=delta, N=256, dt=.06, wall=9.) for x in k])
    approx = np.array([rate(x, delta) for x in k])
    i = np.argmax(abs(pde-approx))
    assert 2 <= i < len(k)-2
    print('delta, peak k, gap (pp), rate log10 median, PDE endpoints',
          delta, k[i], 100*abs(pde[i]-approx[i]),
          brentq(lambda x: rate(x, delta)-.5, k[0], k[-1]), pde[0], pde[-1],
          flush=True)
    rows = []
    for x, truth, estimate in zip(k, pde, approx):
        rows.append((delta, 256, .06, x, truth, estimate, 100*(truth-estimate)))
    # Half steps in log age and twice the space and time resolution near the peak.
    for x in np.linspace(k[i-2], k[i+2], 9):
        refined = proxy(x, delta=delta, N=512, dt=.03, wall=9.)
        estimate = rate(x, delta)
        rows.append((delta, 512, .03, x, refined, estimate, 100*(refined-estimate)))
    print('Refined peak (pp)', max(abs(row[-1]) for row in rows[-9:]), flush=True)
    return rows


def main():
    rows = [r for d, start in GRIDS for r in compare(d, start)]
    with (ROOT/'curves.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['delta', 'cells', 'max_step', 'log10_age', 'pde', 'rate_cdf',
                      'pde_minus_rate_pp'])
        out.writerows(rows)


if __name__ == '__main__':
    main()
