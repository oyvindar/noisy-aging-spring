"""A coupled Brownian check for the first displacement of the turning threshold."""
from pathlib import Path
import csv
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import j0, j1, jn_zeros

ROOT = Path(__file__).resolve().parent
J = jn_zeros(0, 1)[0]
S0 = -math.log(J)
C = J*j1(J)
D = 1/C**2-S0**2
VAR = quad(lambda z: z*j0(z)**2*j1(z)**2, 0., J, epsabs=1e-14)[0]/C**4
SEED = 20261226


def moment(p, L):
    """z*kappa/(2*omega) at log stiffness loss L."""
    return quad(lambda r: math.exp(-r)*(1+2*r/L)**(1/p-1), 0., np.inf,
                epsabs=2e-14, epsrel=2e-14)[0]


def profile(p, L, s):
    """Exact scaled stiffness, centered at remaining phase z=1."""
    if p == 1:
        return np.exp(-2*s)
    return np.exp(-L*np.expm1(p*np.log1p(2*moment(p, L)*np.asarray(s)/(p*L))))


def simulate(n=4096, steps=512, end=14.5):
    # Common Brownian increments for all cases. The second pass uses pairs
    # of increments of the same path. No independent discretization noise.
    rng = np.random.default_rng(SEED)
    cases = [(1., 20., a) for a in (.2, .1, .05, .025)]
    cases += [(2., L, 1/L) for L in (10., 20., 40.)]
    cases += [(.75, L, 1/L) for L in (10., 20., 40.)]
    m = len(cases)
    alpha = np.array([a for p, L, a in cases])[:, None]
    h = 1/steps
    assert (end+1.5)*steps % 2 == 0
    grid = end-h*np.arange(int((end+1.5)*steps)+1)
    W = [np.ones((m,n)), np.ones((m,n))]
    P = [np.zeros((m,n)), np.zeros((m,n))]
    hits = [np.full((m,n), np.nan) for _ in range(2)]
    coef = []
    for stride in (1, 2):
        mid = grid[:-1:stride]-h*stride/2
        freq = np.sqrt([profile(p, L, mid) for p, L, a in cases])
        angle = freq*h*stride
        coef.append((np.cos(angle), np.sin(angle)/freq, freq*np.sin(angle)))
    # Draw backwards with B(end)=0. Only differences enter the equation.
    B = np.zeros(n)
    shift = np.zeros(n)
    for i, t in enumerate(grid[:-1]):
        inc = math.sqrt(h)*rng.standard_normal(n)
        if i % 2 == 0:
            pair_start = B
        next_b = B+inc
        z = math.exp(-t+h/2)
        if t-h/2 > S0:
            shift -= j0(z)*z*j1(z)/C**2*inc
        for r in range(1+(i%2)):
            stride = 1+r
            count = i//stride
            left_b = pair_start if r else B
            exponential = np.exp(alpha*((left_b+next_b)/2))
            c, d, e = (a[:,count,None] for a in coef[r])
            w, y = W[r], P[r]
            # Exact backward matrix on a step with frozen midpoint B and k.
            wn = c*w-d*y/exponential
            P[r] = e*w*exponential+c*y
            if t < 0.5:
                rows, cols = np.where((wn <= 0) & (w > 0) & np.isnan(hits[r]))
                if len(rows):
                    f = w[rows,cols]/(w[rows,cols]-wn[rows,cols])
                    hits[r][rows,cols] = t+(stride-1)*h-stride*h*f
            else:
                assert np.min(wn) > 0
            W[r] = wn
        B = next_b
    assert np.all(np.isfinite(hits)), "Increase the simulated time range"
    out = []
    for i, (p, L, a) in enumerate(cases):
        prediction = S0+(1-1/p)*D/L+a*shift
        exact = hits[0][i]
        rms = lambda x: np.sqrt(np.mean(x*x))
        row = (p, L, a, n, steps, np.std(exact,ddof=1)/a,
               rms(exact-prediction), rms(exact-hits[1][i]),
               np.corrcoef(prediction, exact)[0,1], np.std(shift,ddof=1))
        print(' '.join(f'{x:.7g}' for x in row), flush=True)
        out.append(row)
    return out


if __name__ == '__main__':
    print('j, s0, D, Brownian variance, sd:', J, S0, D, VAR, math.sqrt(VAR))
    rows = simulate()
    with (ROOT/'brownian.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['p','L','alpha','paths','steps_per_unit','sd_over_alpha',
                         'rms_first_order','rms_grid_change','correlation','sd_linear'])
        writer.writerows(rows)
