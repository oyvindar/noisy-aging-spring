"""A two-mode comparison and the deterministic last zero. Units use s=omega_*(t-t_*)."""
from math import exp, log, sqrt
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import j0, j1, y0, y1, gammaincc

from kick import ROOT, moment, S0, D


def rhs(p,L):
    center = p*L/(2*moment(p,L))
    def stiffness(s):
        pwr = max(0., 1+s/center)
        return exp(L*(1-pwr**p))
    return center, stiffness


def early(p, L):
    c, K = rhs(p,L)
    Z = 1/gammaincc(1/p,L/2)
    m = moment(p,L)
    at_star = np.array([[j0(1), y0(1)],
                        [j1(1)+(m-1)*j0(1)/2, y1(1)+(m-1)*y0(1)/2]])
    def ode(s, y):
        return [y[2],y[3],-K(s)*y[0],-K(s)*y[1]]
    y = solve_ivp(ode,[0,-c],at_star.ravel(),method='DOP853',rtol=1e-12,
                  atol=3e-14,t_eval=[-c])
    assert y.success
    true = y.y[:,-1].reshape(2,2)/np.exp([[-L/4],[L/4]])
    rg = sqrt(Z)*np.array([[j0(Z), y0(Z)],[j1(Z), y1(Z)]])
    R = sqrt(Z*exp(-L/2))
    rel = lambda x: np.linalg.norm(x-true)/np.linalg.norm(true)
    return Z, rel(rg/R), rel((1+log(R))*rg/R), rel(rg)


def layer(p,L,end=40.):
    c,K = rhs(p,L)
    q = 1-1/p
    # Six entries per mode: reference solution and two orders.
    def equation(s, y):
        x,v,b,w,h,k = y.reshape(6,2)
        g = exp(-2*s)
        return np.array([v,-K(s)*x,w,-g*b,k,-g*(h+2*(2*s-s*s)*b)]).ravel()
    eye, zero = np.eye(2), np.zeros((2,2))
    start = np.vstack([eye,eye,zero]).ravel()
    gap, leading, data = [], [], []
    for endpt in (-1.25, end):
        s = np.linspace(0,endpt,1201)
        sol = solve_ivp(equation,[0,endpt],start,t_eval=s,method='DOP853',
                        rtol=2e-12,atol=1e-14)
        assert sol.success
        t,b,h = sol.y.reshape(3,2,2,-1)
        correct = b+q*h/L
        scale = np.stack([1+np.maximum(s,0), np.ones_like(s)])[:,None,:]
        gap.append(np.max(abs((t-correct)/scale)))
        leading.append(np.max(abs((t-b)/scale)))
        data.extend(zip(s,t[0,0],b[0,0],correct[0,0],t[1,0],correct[1,0]))
    return max(leading), max(gap), np.array(sorted(data))


def last_zero(p,L,end=55.):
    _,K = rhs(p,L)
    def crossing(s,y):
        return y[0]
    crossing.terminal = True
    sol = solve_ivp(lambda s,y:(y[1],-K(s)*y[0]),[end,-1.25],[1.,0.],
                    events=crossing,method='DOP853',rtol=3e-13,atol=3e-15)
    assert sol.status == 1
    return sol.t[-1]


def main():
    rows = []
    for p in (.51,.75,1.,2.):
        for L in (10.,20.,40.,80.):
            lead, gap, traj = layer(p,L)
            s = last_zero(p,L)
            assert abs(s-last_zero(p,L,85.)) < 2e-10
            pred = S0+(1-1/p)*D/L
            rows.append([p,L,lead,gap,s,pred,abs(s-S0),abs(s-pred)])
            print(' '.join(f'{v:.7g}' for v in rows[-1]),flush=True)
    with (ROOT/'layer.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['p','L','leading_error','corrected_error','last_zero','prediction',
                    'zero_error_lead','zero_error_corrected'])
        w.writerows(rows)
    with (ROOT/'early.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['p','L','Z','bare_error','linear_error','RG_error'])
        for p in (.51,.75,1.,2.):
            for L in (6.,8.,10.,12.):
                row = (p,L,*early(p,L))
                print('early',row,flush=True)
                w.writerow(row)


if __name__ == '__main__':
    main()
