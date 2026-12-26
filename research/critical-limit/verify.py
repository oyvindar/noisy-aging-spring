"""One-sided quadrature for the finite median bounds, using integers only.

Python 3.12, standard library. This checks arithmetic, not the OU proof.
All quantities rounded by // or ceil_div are positive or zero.
"""
from fractions import Fraction as Q
from math import factorial

N = 1000                 # cells per unit of z
B = 10**24               # integer representation of one


def ceil_div(x, y):
    return (x + y - 1) // y


def exponential(x, n):
    return sum(x**k / factorial(k) for k in range(n + 1))


def integrated(x, n):
    """Integrated Taylor polynomial for the unnormalized normal density."""
    return x * sum((-x*x/2)**j / (factorial(j)*(2*j+1)) for j in range(n + 1))


def atan(x, n):
    return sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n + 1))


def derivative_bounds(i):
    """At z=i/N return upper M1' and lower M2', both scaled by B.

    g = exp(z²/2) int_0^z exp(-t²/2)dt = sum z^(2k+1)/(2k+1)!!
    M1'=2g and M2'=4g²/(sqrt(2*pi)*exp(z²/2)).
    After term 96 the ratios of both positive series are below 1/5.
    """
    assert 0 <= i <= 6*N and B % N == 0
    term_lo = term_hi = g_lo = g_hi = i*(B//N)
    e = e_term = B
    for k in range(1, 97):
        den = N*N*(2*k+1)
        term_lo = term_lo*i*i // den
        term_hi = ceil_div(term_hi*i*i, den)
        e_term = ceil_div(e_term*i*i, 2*k*N*N)
        g_lo += term_lo
        g_hi += term_hi
        e += e_term
    g_hi += ceil_div(term_hi, 4)
    e += ceil_div(e_term, 4)
    return 2*g_hi, (4*g_lo*g_lo*100000) // (250663*e)


def integrals():
    """Lower I1(2.407), upper I2(2.691) and upper 1/M2(2.691), delta=.01."""
    m1 = m2 = i1 = i2 = previous = 0
    for i in range(1, 6*N + 1):
        upper, lower = derivative_bounds(i)
        # Increasing derivatives. Right sums for M1 and left sums for M2.
        # The accumulators carry scale B*N.
        m1 += upper
        m2 += previous
        previous = lower
        # Each integrand 1/(z*M_j(z)) decreases. Include the factor 1/delta.
        if i > 2407:
            i1 += (100*B*B*N) // (i*m1)
        if i == 2691:
            lam = Q(B*N, m2)
        if 2691 <= i < 6*N:
            i2 += ceil_div(100*B*B*N, i*m2)
    # Discard the positive I1 tail. For I2 the tail is below 200*Psi(6).
    return Q(i1,B), Q(i2,B) + Q(1, 10**6), lam


def check():
    if not __debug__:
        raise RuntimeError("Run without -O to enable arithmetic checks")
    pilo = 16*atan(Q(1,5),9) - 4*atan(Q(1,239),10)
    pihi = 16*atan(Q(1,5),10) - 4*atan(Q(1,239),9)
    slo, shi = Q('2.50662'), Q('2.50663')
    assert slo*slo < 2*pilo < 2*pihi < shi*shi
    # Tail bounds use Mills' inequality and the estimate on page 7.
    assert 1 - 2/(Q('1.5')*slo*exponential(Q('1.125'),8)) > Q('.82')
    assert Q('.82')**2*(1-1/exponential(Q('2.25')*Q('.75'),8)) > Q('.5')
    assert 200/(6*slo*exponential(Q(18),40)) < Q(1,10**6)

    # Four ages 10^36, 10^43, 10^136, 10^143. Here 2 < log 10 < 3.
    assert exponential(Q(2),8)+Q(2)**9/factorial(9)*Q(5,4) < 10 < exponential(Q(3),4)
    eta = Q(1,10**9)
    assert (16*22+3*444)*10*10**9 < 10**18
    assert 4*(Q(1,10**144)+Q(1,3*10**108)) < Q(1,10**80)
    # Raising to power 100 removes fractional powers from the wall factors.
    assert 10**36*(1+eta)**100*50*Q('1.02')**51 < Q('2.407')**100
    assert 10**43*(1-eta)**100 > Q('2.691')**100

    lo, hi, lam = integrals()
    assert lo > Q('.7157') and hi < Q('.3266') and lam < Q('.02682')
    assert 1/exponential(Q('.7157'),10)+Q(1,10**80) < Q('.489')
    assert 4*(Q(1,2)-integrated(Q('2.691'),31)/shi) < Q('.0143')
    assert Q('.5715')**2 > hi and Q('.2381')**2 > 2*lam/(1-2*lam)
    assert exponential(-Q('.810')**2,9)-Q('.0143') > Q('.504')
    return lo, hi, lam


if __name__ == '__main__':
    print('One-sided quadrature (rounded for display only)', [float(x) for x in check()])
    print('Passed. At unit strengths F(10^36) < 0.489 and F(10^43) > 0.504.')
