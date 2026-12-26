"""Brownian crossover at the median of the limiting Gumbel law.

S = 8 delta L^2 log a. Compute two sufficient probability tests on this
scale. These are floating point diagnostics of the analytic bounds.
"""
import csv
from math import erf, exp, log, log1p, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
YM = -log(log(2.))


def scaled_m(z, j):
    # M_j(z) * exp(-z^2/2) / sqrt(2 pi).
    def kernel(t):
        return exp(.5*(t-z)*(t+z))*erf(t/sqrt(2.))**j
    return quad(kernel, 0., z, epsabs=1e-13, epsrel=2e-12)[0]


def integral(u, L, j, end=48.):
    # v=(z^2-u^2)/2 avoids overflow in 1/delta and a very narrow peak at z=u.
    def kernel(v):
        z = sqrt(u*u+2*v)
        return exp(-v)/(z*z*scaled_m(z,j))
    return exp(L-.5*u*u)/sqrt(2*pi)*quad(kernel,0.,end,epsabs=5e-14,epsrel=2e-12)[0]


def bounds(S, L, end=48.):
    d = exp(-L)
    K, p = L**8, .5+d
    if S < 8*d*L**2*log(K)-1.e-14:
        raise ValueError("The uniform error bound assumes age >= K")
    c = sqrt(2*L-log(4*pi*L)+2*YM)
    eta = (16*sqrt(log(K))/c+3*log(K))/K**p
    E = 4*(K**(-4)+K**(-3)/3)
    u = c*exp(S/(8*L**2))
    lo, hi = u*(1-eta), u*(1+eta)
    q = max(0.,1-2*max(0.,scaled_m(lo,1)/scaled_m(lo,2)-1))
    lower = q*exp(-(1+2*d)*integral(lo,L,2,end))
    v = hi*exp(d*L+p*log1p(d))
    upper = exp(-integral(v,L,1,end))+E
    return lower,upper


def crossings(L, end=48.):
    approx = log(4*pi*L)-2*YM-4
    minimum = 8*exp(-L)*L**2*(8*log(L))
    def root(i):
        return brentq(lambda S: bounds(S,L,end)[i]-.5, minimum, 12., xtol=1e-10)
    return approx, root(1), root(0)


def main():
    with (HERE/'median.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['L','asymptotic_S','upper_CDF_crossing','lower_CDF_crossing'])
        for L in [32,64,128,256,512]:
            row = crossings(L)
            other = crossings(L,64.)
            assert max(abs(a-b) for a,b in zip(row,other)) < 1e-7
            print(L, *row, flush=True)
            writer.writerow([L,*row])


if __name__ == '__main__':
    main()
