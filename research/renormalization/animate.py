"""Compare the two-mode approximation with leading WKB from common initial data."""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from scipy.integrate import solve_ivp
from scipy.special import gammaincc, j0, j1, y0, y1

from kick import ROOT, moment


def sample(p=2., L=12., start=-4., stop=5.):
    m, q = moment(p,L), 1-1/p
    ell = lambda s: L*(1+2*m*s/(p*L))**p
    k = lambda s: np.exp(L-ell(s))
    z = lambda s: gammaincc(1/p,ell(s)/2)/gammaincc(1/p,L/2)
    # Choose the reference solution with a maximum at s=0.
    def ref(s,y):
        return [y[1],-k(s)*y[0]]
    xi,vi = solve_ivp(ref,(0,start),[1.,0.],method='DOP853',rtol=1e-12,atol=1e-14).y[:,-1]
    s = np.linspace(start,stop,3601)
    sol = solve_ivp(ref,(start,stop),[xi,vi],dense_output=True,method='DOP853',rtol=1e-12,atol=1e-14)
    assert sol.success and abs(sol.sol(0)[0]-1.)<2.e-10
    true = sol.sol(s)[0]
    # WKB matches both initial coordinates, including the amplitude derivative.
    Ki = k(start)
    loss = 2*m*(ell(start)/L)**q
    A = xi*Ki**.25
    B = (vi-.25*loss*xi)*Ki**(-.25)
    theta = z(start)-z(s)
    wkb = k(s)**(-.25)*(A*np.cos(theta)+B*np.sin(theta))
    # Map the same data through the matrix on pp. 2-3.
    def matrix(t):
        zz = z(t)
        b = moment(p,ell(t))-1 if ell(t)>=L/2 else 0.
        F = np.array([j0(zz),y0(zz)])
        return np.sqrt(zz)*np.stack((F, np.array([j1(zz),y1(zz)])+b*F/(2*zz)))
    C = np.linalg.solve(matrix(start),[xi*Ki**.25,vi*Ki**(-.25)])
    x0,v0 = matrix(0)@C
    def transition(t,y):
        g=np.exp(-2*t)
        return [y[1],-g*y[0],y[3],-g*(y[2]+(4*t-2*t*t)*y[0])]
    layer = solve_ivp(transition,(0,stop),[x0,v0,0.,0.],method='DOP853',
                      dense_output=True,rtol=1e-12,atol=1e-14)
    assert layer.success
    approx = np.empty_like(s)
    early = s<=0
    zz=z(s[early])
    approx[early] = np.sqrt(zz)*k(s[early])**(-.25)*(C[0]*j0(zz)+C[1]*y0(zz))
    u,v,h,w = layer.sol(s[~early])
    approx[~early] = u+q*h/L
    return s,true,approx,wkb


def draw():
    s,ref,rg,wkb=sample()
    print('s, direct, matched RG, WKB at the right edge:',s[-1],ref[-1],rg[-1],wkb[-1])
    print('Maximum displayed absolute RG error:',max(abs(ref-rg)))
    ink,teal,blue,rust,gray='#142f47','#00675e','#5250ae','#b14c1f','#506577'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'text.color':ink,
                         'xtick.color':gray,'ytick.color':gray,
                         'axes.spines.top':False,'axes.spines.left':False,
                         'axes.spines.right':False,'axes.spines.bottom':False,
                         'xtick.major.size':0,'ytick.major.size':0})
    fig=plt.figure(figsize=(10.4,5.2),dpi=100,facecolor='white')
    fig.text(.047,.903,'From oscillations to free drift',fontsize=22,weight='bold')
    fig.text(.05,.842,'Same starting position and velocity   /   No friction',fontsize=13,color=gray)
    fig.text(.95,.905,r'$p=2\qquad L_*=12$',ha='right',fontsize=15)
    ax=fig.add_axes([.085,.205,.87,.505])
    ax.set_xlim(-4,5)
    ax.set_ylim(-1.45,1.68)
    ax.set_yticks([-1,0,1])
    ax.set_xticks(range(-4,6))
    ax.set_ylabel('Displacement',labelpad=9,color=gray)
    ax.set_xlabel(r'Scaled time   $s=\omega_*(t-t_*)$',labelpad=7,color=gray)
    ax.axvspan(0,5,color='#edf6f5')
    for t in [-1,0,1]:
        ax.axhline(t,lw=1,color='#c6d1d9' if t else '#98aab9')
    ax.axvline(0,ls=(0,(4,4)),color=gray,lw=1.1)
    ax.text(.06,1.45,'One radian left',color=gray,va='center',fontsize=11.5)
    ax.plot(s,ref,color='#c1dad6',lw=2,zorder=1)
    exact,=ax.plot([],[],lw=4,color=teal,label='Direct solution')
    asym,=ax.plot([],[],lw=2.4,ls=(0,(4,3)),color=blue,label='RG + transition correction')
    outer,=ax.plot([],[],lw=2.3,ls=(0,(1.2,1.8)),color=rust,label='Leading WKB')
    dot,=ax.plot([],[],'o',ms=9,color=teal,mec='white',mew=1.2,zorder=6)
    ax.legend(ncol=3,loc='lower center',bbox_to_anchor=(.5,.985),
              frameon=False,fontsize=12.5,handlelength=3)
    caption=fig.text(.5,.022,'',ha='center',weight='bold',color=ink)
    images, delays = [],[]
    def update(t):
        i=np.searchsorted(s,t,side='right')
        for line,x in [(exact,ref),(asym,rg),(outer,wkb)]:
            line.set_data(s[:i],x[:i])
        dot.set_data(s[i-1:i],ref[i-1:i])
        caption.set_text('The frequency falls as the spring weakens.' if t<-.95 else
                         'The remaining phase reaches one radian at s = 0.' if t<1.4 else
                         'The spring approaches constant velocity. Leading WKB leaves the plot.')
        fig.canvas.draw()
        return Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())
    still=update(5.)
    still.save(ROOT/'drift.png',optimize=True)
    palette=still.quantize(colors=128)
    for t in np.r_[np.linspace(-4,0,68),np.linspace(0,5,54)[1:]]:
        rgb=update(t)
        images.append(rgb.quantize(palette=palette,dither=Image.Dither.NONE))
        delays.append(2800 if t==5 else 1100 if t==0 else 70)
    images[0].save(ROOT/'drift.gif',save_all=True,append_images=images[1:],
                   duration=delays,loop=0,disposal=1,optimize=True)
    plt.close(fig)


if __name__=='__main__':
    draw()
