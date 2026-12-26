"""Generate the proxy curve, the solver benchmark and the paper figure."""
import csv

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import kstwobign
from matplotlib.ticker import PercentFormatter
from ou_check import proxy, OUT
from bounds import bounds

navy = '#12354C'
teal = '#006F67'
rust = '#AA451B'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.edgecolor':'#AAC0CA','axes.labelcolor':navy,'axes.titlecolor':navy,
    'text.color':navy,'ytick.color':navy,'xtick.color':navy,'axes.axisbelow':True,
    'ytick.major.size':0,'xtick.major.size':3,'grid.color':'#DFE8ED','grid.linewidth':.8,'legend.frameon':False})


def benchmark():
    with (OUT/'bridge_test.csv').open('w',newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(['cells','max_step','u','PDE','bridge_law','error'])
        for n,dt in [(128,.1),(256,.05),(512,.025)]:
            for u in [.55,.85,1.2]:
                estimate = proxy(2*np.log10(u),delta=.5,N=n,dt=dt)
                truth = kstwobign.cdf(u)
                out.writerow([n,dt,u,estimate,truth,estimate-truth])
                print(n,u,estimate-truth,flush=True)
                if n==512: assert abs(estimate-truth)<.0003


def data():
    with (OUT/'curve.csv').open('w',newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['log10_age','PDE_proxy','conservative_lower','conservative_upper'])
        for j in np.arange(15.,60.1,.5):
            y = proxy(j,delta=.01,N=256,dt=.06,wall=9.)
            lo,hi = bounds(.01,float(j)*np.log(10))
            assert lo-1e-4<=y<=hi+1e-4
            w.writerow([j,y,lo,hi])


def make():
    t,y,lo,hi = np.loadtxt(OUT/'curve.csv',delimiter=',',skiprows=1).T
    proxy_median = np.loadtxt(OUT/'ou_check.csv',delimiter=',',skiprows=1)[-1,-1]
    fig,ax = plt.subplots(figsize=(7.35,3.25))
    ax.grid(axis='y')
    ax.axhline(.5,color=navy,lw=1,ls=(0,(4,3)))
    ax.axvspan(30,48,color='#E3F2EF',alpha=.95,zorder=0)
    ax.plot(t,y,lw=2.5,color=teal)
    ax.plot([proxy_median],[.5],marker='o',ms=7,mec='white',color=teal)
    ax.annotate('Numerical proxy\nmedian near $10^{38}$',(proxy_median,.5),xytext=(43,.315),ha='left',va='top',color=teal,arrowprops=dict(arrowstyle='-',lw=1,color=teal))
    for x,lbl,val in [(30,'Upper bound',.412),(48,'Lower bound',.55)]:
        ax.plot([x,x],[0 if x==30 else 1,val],lw=1.4,color=rust,ls=':')
        ax.scatter(x,val,s=60,color=rust,marker='v' if x==30 else '^',zorder=4)
        ax.annotate(lbl,(x,val),xytext=(-8,-12) if x==30 else (7,12),textcoords='offset points',ha='right' if x==30 else 'left',color=rust,fontsize=9.4)
    ax.text(39,.968,'Median bounds',ha='center',va='top',fontsize=9.6,color=navy)
    ax.set_ylim(0,1.02)
    ax.set_yticks([0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
    ax.set_xlim(16,60)
    xs = [20,25,30,35,40,45,48,55,60]
    ax.set_xticks(xs,['$10^{%d}$'%v for v in xs])
    ax.set_xlabel('Kick time $a$ in model units, logarithmic scale',labelpad=6)
    ax.set_ylabel('Probability of no future turn',labelpad=7)
    fig.savefig(OUT/'median.png',dpi=260,bbox_inches='tight',pad_inches=.07)
    plt.close(fig)


if __name__=='__main__':
    benchmark()
    data()
    make()
