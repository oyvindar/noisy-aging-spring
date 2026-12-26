"""Brownian no-turn bounds from pages 6–8, evaluated in log time."""
from math import exp, log, log1p, pi, sqrt

from scipy.special import ndtr


def bounds(delta, log_a, eps=1.0, sigma=1.0):
    """Return the two conservative expressions in floating point.

    Use verify.py for the exact arithmetic checks at the four reported ages.
    """
    if not (0 < delta < .5 and log_a >= 2 and eps > 0 and sigma > 0):
        raise ValueError("Require positive strengths, log age >= 2 and 0 < delta < .5")
    p = .5 + delta
    u = eps / sigma * exp(delta * log_a)
    eta = (16 * sqrt(log_a) + 3 * log_a / sigma) * (sigma / eps) * exp(-p * log_a)
    if eta >= 1:
        return 0., 1.
    minus = u * (1 - eta)
    plus = u * (1 + eta) * exp(delta * log(.5 / delta) + p * log1p(2 * delta))
    upper = exp(-ndtr(-plus) / (2 * delta)) + 4 * (exp(-4 * log_a) + exp(-3 * log_a) / 3)
    lower = 0.
    if minus >= 2.25:
        lam = 2 * minus * exp(-.5 * minus**2) / sqrt(2 * pi)
        integral = 2 * ndtr(-minus) / delta
        lower = exp(-(sqrt(integral) + sqrt(2 * lam / (1 - 2 * lam)))**2) - 4 * ndtr(-minus)
    return max(0., lower), min(1., upper)


if __name__ == '__main__':
    for strength, ages in [(1., (30, 48)), (.1, (130, 148))]:
        for k in ages:
            lo, hi = bounds(.01, k * log(10), eps=strength)
            print(f"eps={strength:g}, a=10^{k}  [{lo:.6f}, {hi:.6f}]")
