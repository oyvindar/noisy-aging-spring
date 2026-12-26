"""Large-noise scale and finite bounds on the exponential Brownian example."""
import csv
from math import log, exp, expm1, log1p, sqrt, ceil
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import kstwobign
from kick import moment, ROOT


def clock(p, H, L, alpha):
    """Solve -log K_L(d) = alpha*d^H using the logarithm of d."""
    if not (p > H > 0 and H < 1 and L > 0 and alpha > 0):
        raise ValueError("need p>H, 0<H<1, L>0 and alpha>0")
    t = p*L/(2*moment(p,L))
    def balance(x):
        v = p*log1p(exp(x)/t)
        return log(L)+log(expm1(v))-log(alpha)-H*x
    d = exp(brentq(balance,-200,200))
    return d,d/t


def limit(x):
    """Probability that the maximum absolute Brownian bridge is <= sqrt(x)."""
    return kstwobign.cdf(sqrt(x)) if x>0 else 0.


def bracket(d,x):
    if not (d>=4 and x>=0):
        raise ValueError('requires d>=4, x>=0')
    h = d**-2
    R = 8*log(d)
    N = ceil(R/h)+1
    q = 4*sqrt(h*log(4*N*d**2))
    eta = 1/d
    lo = limit((1-eta)*(x-log(1/(2*eta))/d))
    hi = limit(x+2*q+log(d)/d)+1/d**2+4*ndtr(-sqrt(R))
    return lo,min(1.,hi)


def main():
    x = kstwobign.ppf(.5)**2
    with (ROOT/'strong.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['d','alpha','x','lower_expression','limit','upper_expression'])
        for d in (100,1000,10000,100000,1000000):
            lo,hi = bracket(d,x)
            row = [d,2*sqrt(d),x,lo,limit(x),hi]
            print(*row)
            w.writerow(row)


if __name__=='__main__':
    main()
