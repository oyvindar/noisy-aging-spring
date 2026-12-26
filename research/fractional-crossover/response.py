"""Local finite-horizon response at p = H. No last-exit probabilities here.

We compare the last zero of a backward solution with its first variation
on exactly the same paths. The deterministic grid bias is subtracted.
"""
import csv
from math import exp, sqrt
from pathlib import Path
import numpy as np
from numba import njit
from scipy.fft import rfft, irfft
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
HURST = (.4, .5, .7)
STRENGTHS = np.array([.04, .02, .01])
SEED = 20261226


def embedding(H, n, h):
    """First row of the 2n circulant and its nonnegative eigenvalues."""
    k = np.arange(n + 2, dtype=np.float64)
    cov = np.r_[1., .5*np.diff(k**(2*H), n=2)] * h**(2*H)
    row = np.r_[cov, cov[-2:0:-1]]
    spectrum = rfft(row).real
    if spectrum.min() < 0.:
        raise ArithmeticError('embedding is not positive semidefinite')
    return row, spectrum


def bounded_mode(H, end):
    def zero(t, q):
        return q[0]
    zero.terminal = True
    def rhs(t, q):
        return q[1], -exp(-t**H)*q[0]
    sol = solve_ivp(rhs, [end, 0.], [1., 0.], events=zero, method='DOP853',
                    rtol=1.e-12, atol=2.e-15, dense_output=True)
    assert sol.status == 1
    return sol.t[-1], sol.y[1,-1], sol.sol


@njit(cache=True)
def zeros(increments, sigmas, c, d, e, h):
    """Backward propagation using midpoint M and k on each grid cell."""
    batch, n = increments.shape
    results = np.full((batch, len(sigmas)), np.nan)
    for i in range(batch):
        for j in range(len(sigmas)):
            w, y, b = 1., 0., 0.
            for m in range(n-1,-1,-1):
                # Fix B(end) = 0. Only differences of B enter.
                inc = increments[i,m]
                weight = exp(sigmas[j]*(b-.5*inc))
                b -= inc
                new = c[m]*w - d[m]*y/weight
                if new <= 0:
                    results[i,j] = h*(m+1-w/(w-new))
                    break
                y = e[m]*w*weight + c[m]*y
                w = new
    return results


def grid(H, n, end):
    h = end/n
    t = h*(np.arange(n)+.5)
    freq = np.exp(-.5*t**H)
    sn = np.sin(freq*h)
    return np.cos(freq*h), sn/freq, freq*sn, h


def simulate(H, paths=2048, n=16384, seed=SEED):
    if n%2 or paths < 2:
        raise ValueError('n must be even and at least two paths are needed')
    rng = np.random.default_rng(seed + round(100*H))
    end = 28**(1/H)
    t0, slope, w = bounded_mode(H,end)
    fine, coarse = grid(H,n,end), grid(H,n//2,end)
    h = end/n
    sigmas = STRENGTHS/t0**H
    t = (np.arange(n)+.5)*h
    weights = np.zeros(n)
    active = t>t0
    x, v = w(t[active])
    weights[active] = x*v/slope**2
    _, spec = embedding(H,n,h)
    # Exact variance of the discrete linear functional by FFT multiplication.
    projected = irfft(spec*rfft(weights,2*n))[:n]
    sd = sqrt(weights@projected)
    baseline = zeros(np.zeros((1,n)),np.zeros(1),*fine)[0,0]
    baseline2 = zeros(np.zeros((1,n//2)),np.zeros(1),*coarse)[0,0]
    fine_hit, coarse_hit, Z = [], [], []
    for offset in range(0, paths, 64):
        b = min(64, paths-offset)
        noise = rng.standard_normal((b,2*n))
        inc = irfft(rfft(noise,axis=1)*np.sqrt(spec),axis=1)[:,:n].copy()
        Z.append(inc@weights)
        fine_hit.append(zeros(inc, sigmas, *fine)-baseline)
        coarse_hit.append(zeros(inc[:,::2]+inc[:,1::2], sigmas, *coarse)-baseline2)
    change, paired = np.vstack(fine_hit), np.vstack(coarse_hit)
    if not np.isfinite(change).all() or not np.isfinite(paired).all():
        raise ArithmeticError('missing zero on a simulated interval')
    z = np.concatenate(Z)
    def rms(x):
        return np.sqrt(np.mean(x*x,axis=0))
    rows = []
    for j, sigma in enumerate(sigmas):
        rows.append([H, paths, n, end, t0, baseline, STRENGTHS[j], sigma, sd, z.std(ddof=1),
                     change[:,j].std(ddof=1)/sigma, rms(change[:,j]-sigma*z),
                     rms(change[:,j]-paired[:,j]), np.corrcoef(z, change[:,j])[0,1]])
    return np.array(rows)


def main():
    rows = []
    for H in HURST:
        a = simulate(H)
        print('H =', H, 'linear sd, observed sd, error, mesh difference, correlation')
        print(a[:,[8,10,11,12,13]],flush=True)
        rows.extend(a)
    with (HERE/'response.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['H','paths','cells','horizon','truncated_t0','grid_t0','sigma_t0_to_H',
                    'sigma','sd_discrete_Z','sd_sample_Z','sd_shift_over_sigma',
                    'rms_linear_error','rms_grid_change','correlation'])
        w.writerows(rows)


if __name__ == '__main__':
    main()
