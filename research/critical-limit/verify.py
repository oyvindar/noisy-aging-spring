"""Check the finite examples on page 8 with exact rational arithmetic."""
from fractions import Fraction as Q
from math import factorial


def exponential(x, n):
    return sum(x**k / factorial(k) for k in range(n + 1))


def integrated(x, n):
    """Integrated Taylor polynomial for the unnormalized normal density."""
    return x * sum((-x*x/2)**j / (factorial(j)*(2*j+1)) for j in range(n + 1))


def atan(x, n):
    return sum((-1)**j * x**(2*j+1) / (2*j+1) for j in range(n + 1))


def check():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the arithmetic checks")
    # Enclose sqrt(2*pi) using Machin's formula and alternating series.
    pilo = 16*atan(Q(1, 5), 9) - 4*atan(Q(1, 239), 10)
    pihi = 16*atan(Q(1, 5), 10) - 4*atan(Q(1, 239), 9)
    slo, shi = Q('2.50662'), Q('2.50663')
    assert slo*slo < 2*pilo < 2*pihi < shi*shi

    # 2 < log(10) < 3. The exponential series tail ratio is at most 2/10.
    assert exponential(Q(2), 8) + Q(2)**9/factorial(9)*Q(5, 4) < 10 < exponential(Q(3), 4)
    # For all four ages 60 < log(a) < 444. Bound eta and the exceptional set.
    small = Q(1, 10**9)
    assert (16*22+3*444)*10*10**9 < 10**15
    assert 4*(Q(1, 10**120) + Q(1, 3*10**90)) < Q(1, 10**80)

    # Raise both sides to the 100th power. Changing epsilon from 1 to .1
    # and multiplying the age by 10^100 leaves epsilon*a^.01 unchanged.
    assert 10**30*(1+small)**100*50*Q('1.02')**51 < Q('2.1')**100
    assert 10**48*(1-small)**100 > 3**100

    # Bounds on Psi(2.1), Psi(3) and phi(3) by Taylor remainders.
    assert Q(1, 2) - integrated(Q('2.1'), 24)/slo > Q('.0178')
    assert Q(1, 2) - integrated(Q(3), 31)/shi < Q('.00136')
    assert 1/(slo*exponential(Q('4.5'), 23)) < Q('.00444')

    # Upper and lower bounds for F in the two examples.
    assert 1/exponential(Q('.89'), 8) + Q(1, 10**80) < Q('.412')
    lam = 6*Q('.00444')
    assert Q('.522')**2 > 200*Q('.00136')
    assert Q('.238')**2 > 2*lam/(1-2*lam)
    assert exponential(-Q('.760')**2, 9) - 4*Q('.00136') > Q('.55')

    # Conservative constants in the mean exit estimates on page 7.
    assert 1 - 2/(Q('1.5')*slo*exponential(Q('1.125'), 8)) > Q('.82')
    assert Q('.82')**2*(1-1/exponential(Q('2.25')*Q('.75'), 8)) > Q('.5')


if __name__ == '__main__':
    check()
    print('Arithmetic checks passed at both strengths, for both early and late kicks.')
