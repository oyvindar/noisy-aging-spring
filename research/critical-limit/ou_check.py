"""Independent finite-difference check of the Brownian drawup CDF.
This solves the continuous-monitoring OU boundary problem on a truncated
log-time window. It is a numerical estimate of the proxy, not a certified CDF.
"""
import numpy as np
from scipy.linalg import solve_banded
from scipy.integrate import simpson
from scipy.optimize import brentq
from scipy.special import expit
from pathlib import Path
import csv
OUT = Path(__file__).resolve().parent


def proxy(log10_age, delta=.01, ratio=1., N=256, dt=.025, wall=10.):
    # ratio = epsilon/sigma. Log age is log10(a), s=log(r/a).
    # g(s)=u exp[p log(1+exp(s))-s/2]; p=.5+delta.
    u = ratio*10**(delta*log10_age)
    p = .5+delta
    if u>=wall: raise ValueError("Use a larger wall")
    left = -2*np.log(wall/u)
    right = np.log(wall/u)/delta
    steps = int(np.ceil((right-left)/dt))
    dt = (right-left)/steps
    grid = np.arange(N,dtype=float)/N
    ab = np.zeros((3,N))
    f = np.ones(N)
    # Rannacher smoothing of terminal discontinuity with 2 backward Euler half steps.
    for i in range(-1,steps):
        if i<=0:
            h = .5*dt
            theta = 1.
            s = right-(i+1.5)*h
        else:
            h = dt
            theta = .5
            s = right-(i+.5)*dt
        b = u*np.exp(p*np.logaddexp(0.,s)-.5*s)
        a = N*N/(2*b*b)
        v = (.5*N*p*expit(s))*grid
        up = a-v
        lo = a+v
        up[0]=2*a # reflection at zero
        assert np.all(up>=0), "Refine the spatial grid or reduce wall"
        rhs = (1-2*(1-theta)*h*a)*f
        rhs[1:]+=(1-theta)*h*lo[1:]*f[:-1]
        rhs[:-1]+=(1-theta)*h*up[:-1]*f[1:]
        ab[0,1:]=-h*theta*up[:-1]
        ab[1,:]=1+2*h*theta*a
        ab[2,:-1]=-h*theta*lo[1:]
        f = solve_banded((1,1),ab,rhs,overwrite_b=True,check_finite=False)
    b = u*np.exp(p*np.logaddexp(0.,left)-.5*left)
    vals = np.r_[f*np.exp(-.5*(grid*b)**2),0.]
    return np.sqrt(2/np.pi)*b*simpson(vals,dx=1/N)


def main():
    rows = []
    for N,h,wall in [(128,.1,9.),(256,.05,9.),(512,.025,9.),(512,.025,10.)]:
        settings = dict(N=N,dt=h,wall=wall)
        median = brentq(lambda x:proxy(x,**settings)-.5,30.,48.,xtol=1e-6)
        row = (N,h,wall,proxy(30,**settings),proxy(48,**settings),median)
        rows.append(row)
        print(row,flush=True)
    with (OUT/'ou_check.csv').open('w',newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['space_cells','max_step','wall','F_30','F_48','log10_proxy_median'])
        w.writerows(rows)


if __name__=='__main__':
    main()
