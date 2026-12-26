"""Numerical illustrations of the Brownian slice of the crossover conjecture.
The bound expressions use quadrature, without directed rounding.
Run Python 3 with scipy, numpy and matplotlib.
"""
from math import exp, log, sqrt, erf, pi, log1p
from pathlib import Path
from scipy.integrate import solve_ivp, quad
from scipy.special import ndtr
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def critical_mode(end):
    def first(t, y):
        return y[0]
    first.terminal = True
    def rhs(t, y):
        w, v, a = y
        return v, -exp(-sqrt(t))*w, -(w*v)**2
    sol = solve_ivp(rhs, (end, 0.), [1., 0., 0.], events=first, method='DOP853',
                    rtol=3e-13, atol=2e-16, max_step=.5)
    assert sol.status == 1
    w, v, integral = sol.y[:, -1]
    return sol.t[-1], sqrt(integral)/v**2


def rate(z, j):
    # 1/M_j with the exponential scale removed inside quadrature
    if z > 14:
        return 0.
    val = quad(lambda t: exp((t*t-z*z)/2)*erf(t/sqrt(2))**j,
               0.,z,epsabs=1e-13,epsrel=1e-12)[0]
    return exp(-z*z/2)/sqrt(2*pi)/val


def integrated_rate(u, d, j, split):
    def wall(s):
        return u*exp(d*s+(.5+d)*log1p(exp(-s)))
    main = quad(lambda s: rate(wall(s), j), -8.,split,
                points=[0.,4.,12.],epsabs=1e-12,epsrel=1e-11)[0]
    # On the right tail use the exponential envelope after the split.
    tail = quad(lambda z: rate(z,j)/(d*z), u*exp(d*split), 14.,
                epsabs=1e-12,epsrel=1e-11)[0]
    return main+tail


def comparison(L, split=40.):
    d = exp(-L)
    c = sqrt(2*L-log(4*pi*L))
    p, K = .5+d, L**8
    eta = (16*sqrt(log(K))+3*c*log(K))/(c*K**p)
    E = 4*(K**(-4)+K**(-3)/3.)
    u = c*K**d
    lo, hi = u*(1-eta), u*(1+eta)
    m = lo*exp(-d*log(2*d)+p*log1p(2*d))
    q = max(0., 1-2*erf(m/sqrt(2))*max(0.,rate(m,2)/rate(m,1)-1))
    lower = q*exp(-integrated_rate(lo,d,2,split))
    upper = exp(-integrated_rate(hi,d,1,split))+E
    assert 0 < lower < upper < 1
    return lower,upper


def chart():
    ink, teal, rust = '#15364e','#00746b','#b04320'
    plt.rcParams.update({'font.size':11,'text.color':ink,'axes.titlecolor':ink,
                         'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.edgecolor':'#bacad4',
                         'axes.axisbelow':True,'grid.color':'#dce6ed',
                         'xtick.major.size':0,'ytick.major.size':0})
    fig,axes = plt.subplots(1,2,figsize=(9,3.0),gridspec_kw={'wspace':.27})
    z = np.linspace(-4,4,301)
    w = np.linspace(0.,5.,301)
    mass = exp(-1)
    for ax in axes:
        ax.grid(axis='y')
        ax.set_ylim(-.02,1.04)
        ax.set_yticks([0,mass,1],['0%','36.8%','100%'])
        ax.axhline(mass,ls='--',color='#889aa8',lw=1.2)
    ax,bx=axes
    ax.set_title('Near the deterministic cutoff',loc='left',weight='bold',pad=10,fontsize=12)
    ax.plot(z,mass*ndtr(z),color=teal,lw=3)
    ax.set_xlabel(r'Local displacement  $(a-t_0)/(\sigma\,\mathrm{sd}(Z))$',labelpad=7)
    ax.set_xticks([-4,-2,0,2,4])
    ax.text(0,.66,'36.8% in the local group',color=teal,ha='center',weight='bold',fontsize=10.5)
    bx.set_title('On the much longer time scale',loc='left',weight='bold',pad=10,fontsize=12)
    bx.plot(w,np.exp(-np.exp(-w)),color=rust,lw=3)
    bx.scatter([0],[mass],s=45,zorder=3,color=teal)
    bx.set_xlim(-.12,5.)
    bx.set_xticks([0,1,2,3,4,5])
    bx.text(2.55,.14,'63.2% in the late group',color=rust,ha='center',weight='bold',fontsize=10.5)
    bx.set_xlabel(r'Logarithmic age  $2\delta L\log a$',labelpad=7)
    fig.savefig(HERE/'two-scales.png',dpi=220,bbox_inches='tight',pad_inches=.07)
    plt.close(fig)


if __name__=='__main__':
    a,b=critical_mode(1600),critical_mode(4000)
    assert max(abs(x-y) for x,y in zip(a,b)) < 1e-8
    print('t0 and sd of the linear response:',b)
    for L in [8,12,16,24,32,48]:
        vals = comparison(L)
        assert max(abs(a-b) for a,b in zip(vals, comparison(L,32.)))<1e-9
        print('%2d  %.9f  %.9f'%(L,*vals))
    chart()
