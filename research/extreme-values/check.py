"""Check the two proposed Gumbel normalizations at unit strengths.

Numerical quadrature of the bounds, not simulation or interval arithmetic.
Run from this directory with the critical-limit Python environment.
"""
import csv
from functools import lru_cache
from math import erf, erfc, exp, log, log1p, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent


@lru_cache(maxsize=65536)
def inverse_m(z, j):
    """Compute 1/M_j(z), removing the large exponential before integration."""
    def integrand(t):
        return exp((t-z)*(t+z)/2)*erf(t/sqrt(2))**j

    scaled, _ = quad(integrand, 0, z, epsabs=1e-14, epsrel=5e-13)
    return exp(-z*z/2)/(sqrt(2*pi)*scaled)


def integral(u, j, delta, end=16.):
    """I_j(u), with tail at most 2*Psi(end)/delta by page 7."""
    assert 0 < u < end and end >= 2.25
    value, _ = quad(lambda z: inverse_m(z, j)/(delta*z), u, end,
                    epsabs=2e-14, epsrel=5e-13)
    return value


def bounds(delta, u):
    """Pages 6-7 with p=.5+delta and c=sigma=1, using log age."""
    s = log(u)/delta
    assert s > 2 and 0 < delta < .5
    p = .5+delta
    eta = (16*sqrt(s)+3*s)*exp(-p*s)
    error = 4*(exp(-4*s)+exp(-3*s)/3)
    left = u*(1-eta)
    right = u*(1+eta)*exp(-delta*log(2*delta)+p*log1p(2*delta))
    ell = inverse_m(left, 2)
    if 2*ell < 1:
        penalty = sqrt(2*ell/(1-2*ell))
        lower = exp(-(sqrt(integral(left, 2, delta))+penalty)**2)
        lower = max(0., lower-2*erfc(left/sqrt(2)))
    else:
        lower = 0.
    upper = min(1., exp(-integral(right, 1, delta))+error)
    assert 0 <= lower <= upper <= 1
    return lower, upper


def row(power, x):
    delta = 10.**(-power)
    L = -log(delta)
    center = L-.5*log(4*pi*L)
    target = exp(-exp(-x))
    u_linear = sqrt(2*(center+x))
    u_rate = brentq(lambda z: integral(z, 1, delta)-exp(-x), 1.1, 12.,
                    xtol=1e-14, rtol=1e-14)
    # Check the implicit quantile with a different integration horizon.
    assert abs(integral(u_rate, 1, delta, end=18.)-exp(-x)) < 1e-11
    # The relative eigenvalue gap falls below floating-point resolution.
    assert 0 < inverse_m(u_rate, 1) <= inverse_m(u_rate, 2)*(1+1e-13)
    low, high = bounds(delta, u_rate)
    direct_low, direct_high = bounds(delta, u_linear)
    assert low <= target+1e-12 and target <= high+1e-12
    return (power, x, target, u_rate, low, high, u_linear, direct_low, direct_high)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks")
    rows = [row(power, x) for power in (2, 3, 4, 6, 8, 10, 12, 16, 20)
            for x in (-1., 0., 1.)]
    for result in rows:
        power, x, target, _, low, high, _, first, last = result
        if x == 0:
            print(f"10^-{power:2d}  rate [{low:.9f}, {high:.9f}]"
                  f"  centered [{first:.9f}, {last:.9f}]")
        if power == 20:
            assert high-low < 1e-7
            assert max(abs(first-target), abs(last-target)) < .03
    with (ROOT/'limits.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['minus_log10_delta', 'x', 'gumbel', 'u_rate', 'rate_lower',
                      'rate_upper', 'u_centered', 'centered_lower', 'centered_upper'])
        out.writerows(rows)


if __name__ == '__main__':
    main()
