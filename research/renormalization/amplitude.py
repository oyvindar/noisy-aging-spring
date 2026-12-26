"""A Brownian amplitude check using the exact p=1 Bessel propagator.

A (columns labeled C in the tables) is the random coefficient vector after factoring out the deterministic
evolution of the weighted state. Time in this code is t/t_star in [0,1].
"""
import csv
from math import exp
import numpy as np
from numba import njit
from scipy.special import j0, j1, y0, y1
from scipy.stats import kstest
from kick import ROOT


def fundamental(z):
    a = np.stack([j0(z), y0(z), j1(z), y1(z)],axis=-1)
    return np.sqrt(np.asarray(z))[...,None,None]*a.reshape(a.shape[:-1]+(2,2))


def clock(Z, refinement=1):
    """Resolve changes both in remaining phase and in physical time."""
    z = np.linspace(1.,Z,4*refinement*(Z-1)+1)
    t = np.unique(np.r_[np.linspace(0.,1.,512*refinement+1),1.-np.log(z)/np.log(Z)])
    dt = np.diff(t)
    r = np.log(Z)*(1.-.5*(t[1:]+t[:-1]))
    G = fundamental(np.exp(r))@np.linalg.inv(fundamental(float(Z)))
    # N = G^{-1} diag(0,1) G is a rank-one projector.
    P = np.linalg.inv(G)[:,:,1,None]*G[:,None,1,:]
    return dt, P


@njit(cache=True)
def propagate(P, factors):
    """Apply exp(a N) = I + expm1(a) N to initially horizontal vectors."""
    out = np.empty((len(factors),2))
    for i in range(len(factors)):
        x,y = 1.,0.
        for k in range(len(P)):
            a = factors[i,k]
            x,y = (x+a*(P[k,0,0]*x+P[k,0,1]*y),
                   y+a*(P[k,1,0]*x+P[k,1,1]*y))
        out[i,0],out[i,1] = x,y
    return out


def mean(Z, tau, refinement):
    dt,P = clock(Z,refinement)
    return propagate(P,np.expm1(.5*tau*dt)[None,:])[0]


def evaluate(Z, tau=1., count=4096):
    dt,P = clock(Z)
    rng = np.random.default_rng(82612+Z)
    logs = []
    for start in range(0, count, 32):
        # Draw -dB instead of dB, which has the same law.
        noise = rng.standard_normal((min(32,count-start),len(P)))
        result = propagate(P,np.expm1(np.sqrt(dt*tau)*noise))
        logs.append(np.log(np.linalg.norm(result,axis=1)))
    log_norm = np.concatenate(logs)
    me = mean(Z,tau,2)
    return [Z,tau,count,*me,exp(tau/4),np.linalg.norm(mean(Z,tau,1)-me),
            log_norm.mean(),log_norm.var(ddof=1),tau/8,3*tau/8,
            kstest((log_norm-tau/8)/np.sqrt(3*tau/8),'norm').statistic]


def main():
    with (ROOT/'amplitude.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['Z','tau','paths','mean_C1','mean_C2','limit_C1','mean_mesh_difference',
                         'log_mean','log_variance','limit_log_mean','limit_log_variance','KS'])
        for Z in (16,128,1024,8192):
            row = evaluate(Z)
            print(*row,flush=True)
            writer.writerow(row)
    with (ROOT/'running.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['Z','tau','fine_mean_C1','fine_mean_C2','first_order','resummed','mesh_difference'])
        for tau in np.arange(0,4.01,.125):
            m = mean(8192,tau,2)
            writer.writerow([8192,tau,*m,1+tau/4,exp(tau/4),
                             np.linalg.norm(m-mean(8192,tau,1))])


if __name__ == '__main__':
    main()
