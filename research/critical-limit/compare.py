"""Check the deterministic cutoff and the effect of both Brownian wall shifts."""
from math import exp, log, sqrt
import csv

from scipy.integrate import solve_ivp

from ou_check import proxy, OUT


def quiet(horizon=2000.):
    """Last zero when integrating the bounded solution backward from rest."""
    def equation(t, z):
        x, y = z
        return y, -exp(-t**.51)*x

    def zero(t, z):
        return z[0]

    zero.terminal = True
    result = solve_ivp(equation, [horizon, 0.], [1., 0.], method="DOP853",
                       events=zero, rtol=1e-12, atol=1e-14)
    if result.status != 1:
        raise RuntimeError(result.message)
    return result.t[-1]


def wall_gaps(k, cells, dt):
    """Numerical wall sensitivity at a=10^k. Not a certified error estimate."""
    x = k*log(10)
    eta = (16*sqrt(x)+3*x)*exp(-.51*x)
    values = [proxy(k, ratio=1+t*eta, N=cells, dt=dt, wall=9.) for t in (-1, 0, 1)]
    return values[1], values[1]-values[0], values[2]-values[1]


if __name__ == '__main__':
    for h in (500, 1000, 2000, 5000):
        print('Quiet cutoff', h, quiet(h))
    with (OUT/'wall_gaps.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['cells', 'log10_age', 'unshifted', 'gap_lower', 'gap_upper'])
        for cells, dt, last in [(256, .06, 60), (512, .03, 21)]:
            largest = 0.
            for i in range(30, 2*last+1):
                p, left, right = wall_gaps(i/2, cells, dt)
                largest = max(largest, abs(left), abs(right))
                w.writerow([cells, i/2, p, left, right])
            print(cells, 'cells, largest observed shift', largest)
