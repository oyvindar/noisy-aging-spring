"""Regenerate the research-note figures from tables and exact model parameters."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from deterministic import layer
from kick import profile, moment, ROOT
INK,TEAL,BLUE,RED,GRAY = '#17354d','#006f68','#4955a2','#af4223','#617587'
plt.rcParams.update({'font.size':10.8,'text.color':INK,'axes.titlecolor':INK,
                     'axes.labelcolor':INK,'xtick.color':GRAY,'ytick.color':GRAY,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.edgecolor':'#b3c2ca',
                     'axes.axisbelow':True,'grid.color':'#dbe6eb','legend.frameon':False,
                     'xtick.major.size':0,'ytick.major.size':0,'axes.titleweight':'bold'})


def save(fig, name):
    fig.savefig(ROOT/(name+'.png'),dpi=210,bbox_inches='tight',pad_inches=.06)
    plt.close(fig)


def crossover():
    p,L=2.,12.
    a=layer(p,L,7.)[2]
    s = np.unique(a[:,0])
    x,b,h = (np.interp(s,a[:,0],a[:,i]) for i in [1,2,3])
    K=profile(p,L,s)
    phi=cumulative_trapezoid(np.sqrt(K),s,initial=0)
    phi-=np.interp(0,s,phi)
    wkb=K**(-.25)*(np.cos(phi)-.5*moment(p,L)*np.sin(phi))
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.2,3.35),gridspec_kw={'width_ratios':[1.55,1],'wspace':.22})
    ax.set_title('An oscillation turns into drift',loc='left',pad=10,fontsize=12)
    ax.axhline(0,color=GRAY,lw=.8)
    ax.plot(s,x,color=TEAL,lw=3,label='Direct solution')
    ax.plot(s,h,color=BLUE,ls='--',lw=1.9,label='First correction')
    ax.plot(s,wkb,color=RED,ls=':',lw=2.4,label='Leading WKB')
    ax.set_xlim(-1.25,6.2)
    ax.set_ylim(-2.35,5.4)
    ax.set_xlabel(r'Scaled time  $s=\omega_*(t-t_*)$',labelpad=6)
    ax.grid(axis='y')
    ax.legend(loc='upper left',fontsize=9.3)
    bx.set_title('Error through the transition',loc='left',pad=10,fontsize=12)
    q=np.loadtxt(ROOT/'layer.csv',delimiter=',',skiprows=1)
    Ls=q[q[:,0]==2]
    for i,col,txt in [(2,RED,'Leading'),(3,BLUE,'Corrected')]:
        bx.loglog(Ls[:,1],Ls[:,i],'-o',color=col,label=txt,lw=2,ms=5)
    bx.set_xticks(Ls[:,1],['10','20','40','80'])
    bx.minorticks_off()
    bx.grid(axis='y')
    bx.set_xlabel(r'Log stiffness loss  $L_*$')
    bx.legend(loc='lower left',fontsize=9.3)
    save(fig,'transition')


def weak():
    a=np.loadtxt(ROOT/'brownian.csv',delimiter=',',skiprows=1)
    a=a[a[:,0]==1.]
    fig,ax=plt.subplots(figsize=(7.7,2.3))
    ax.set_title('Halving the noise cuts the prediction error by about four',loc='left',pad=8,fontsize=11.5)
    x=a[:,2]
    ax.plot(x,a[:,6]*1000,'o',ms=7,color=TEAL,label='Coupled simulation')
    y=np.linspace(0,.207,101)
    ax.plot(y,(a[0,6]*1000)*(y/x[0])**2,color=BLUE,ls='--',lw=1.6,label='Quadratic reference')
    ax.set_xticks(sorted([0,*list(x)]))
    ax.set_ylabel('RMS error × 1,000')
    ax.grid(axis='y')
    ax.set_xlabel(r'Scaled noise  $\alpha$')
    ax.legend(loc='upper left',fontsize=9.7)
    save(fig,'weak')


def running():
    r = np.loadtxt(ROOT/'running.csv',delimiter=',',skiprows=1)
    a = np.loadtxt(ROOT/'finite.csv',delimiter=',',skiprows=1)
    b = a[a[:,0]==.5]
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.7,3.1),gridspec_kw={'wspace':.28})
    ax.set_title('Mean of the first coefficient',loc='left',pad=10,fontsize=12)
    for j,col,ls,txt in [(2,TEAL,'-','Mean equation'),(5,BLUE,'--','Resummed'),(4,RED,':','First order')]:
        ax.plot(r[:,1],r[:,j],ls=ls,lw=2.4,label=txt,color=col)
    ax.set_xlabel(r'Accumulated noise  $\tau_*=\sigma^2 t_*$')
    ax.set_xlim(0,4)
    ax.grid(axis='y')
    ax.legend(loc='upper left',fontsize=9.2)
    bx.set_title('RMS error in the kick threshold',loc='left',pad=10,fontsize=12)
    for j,col,txt in [(6,RED,'Leading'),(7,TEAL,'Corrected'),(8,BLUE,'Grid effect')]:
        bx.semilogy(range(3),b[:,j],'-o',color=col,lw=2,ms=5,label=txt)
    bx.minorticks_off()
    bx.set_xticks(range(3),['12','24','48'])
    bx.set_xlabel(r'Log stiffness loss  $L_*$')
    bx.set_ylim(3e-5,.08)
    bx.grid(axis='y')
    bx.legend(loc='upper center',fontsize=8.7,ncol=3,columnspacing=.82,handlelength=1.5,handletextpad=.4)
    save(fig,'amplitude')


if __name__ == '__main__':
    crossover()
    weak()
    running()
