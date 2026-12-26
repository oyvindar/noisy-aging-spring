"""Animate the limiting CDFs of the crossover as the noise parameter changes."""
from math import exp, log, cos, pi
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.special import ndtr

HERE = Path(__file__).resolve().parent
INK, MUTED, TEAL, ORANGE = '#15364e','#496275','#006e64','#ac4121'
YM = -log(log(2.))


def cdfs(y, z, w):
    """Left and right limiting CDFs on their own scales, with w >= 0."""
    mass = exp(-exp(-y))
    return mass, mass*ndtr(z), np.exp(-np.exp(-y-w))


def frames():
    # The pauses at y=0 and the median transition are intentional.
    return [(start+(end-start)*(.5-.5*cos(pi*i/steps)),
             hold if i==0 else 70)
            for start,end,steps,hold in [(0,YM,14,2600),(YM,1.6,22,1600),
                                          (1.6,-1,43,1150),(-1,0,22,1250)]
            for i in range(steps)]


def draw():
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,
                         'axes.labelcolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,
                         'font.size':12.5,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.edgecolor':'#bacad4',
                         'axes.axisbelow':True,'grid.color':'#dce6ed',
                         'xtick.major.size':0,'ytick.major.size':0})
    fig = plt.figure(figsize=(10,5),dpi=100,facecolor='white')
    fig.text(.04,.915,'When does a kick stop turning back?',fontsize=20,weight='bold')
    fig.text(.04,.85,'Limiting probability of no turn   /   Larger y means weaker noise',color=MUTED)
    badge = fig.text(.957,.912,'',fontsize=17,ha='right',weight='bold',color=INK)
    z,w = np.linspace(-4,4,301), np.linspace(0,5,301)
    ax,bx = (fig.add_axes([x,.24,.39,.41]) for x in [.088,.565])
    for a, lim, ticks, label in [(ax,(-4,4),[-4,-2,0,2,4],r'Local shift  $(a-t_0)/(\sigma\,\mathrm{sd}(Z))$'),
                                 (bx,(0,5),range(6),r'Log age  $2\delta L\log a$')]:
        a.set_xlim(*lim)
        a.set_xticks(ticks)
        a.set_ylim(0,1.015)
        a.set_yticks([0,.5,1],['0%','50%','100%'])
        a.grid(axis='y')
        a.axhline(.5,ls='--',color='#91a6b4',lw=1.25)
        a.set_xlabel(label,labelpad=7)
        a.tick_params(labelsize=11)
    first = fig.text(.088,.714,'',color=TEAL,fontsize=15,weight='bold')
    second = fig.text(.565,.714,'',color=ORANGE,fontsize=15,weight='bold')
    msg = fig.text(.5,.032,'',ha='center',fontsize=13,weight='bold')
    l, = ax.plot(z,z*0,color=TEAL,lw=3.8)
    r, = bx.plot(w,w*0,color=ORANGE,lw=3.8)
    bar = bx.axvline(0,0,0,color=TEAL,lw=4,clip_on=False)
    dot, = bx.plot([0],[0],'o',color=TEAL,ms=9,clip_on=False)
    images,durations = [],[]
    for y,delay in frames():
        p,a,b = cdfs(y,z,w)
        badge.set_text(f'y = {y:.3f}'.replace('-', '−'))
        first.set_text(f'Near the deterministic age   {100*p:.1f}%')
        second.set_text(f'At much later ages   {100*(1-p):.1f}%')
        l.set_ydata(a)
        r.set_ydata(b)
        bar.set_ydata([0,p/1.015])
        dot.set_ydata([p])
        if abs(y-YM)<1e-9:
            msg.set_text('At the 50–50 split, the median needs a finer scale.')
        elif p>.5:
            msg.set_text('The median stays near the deterministic age.')
        else:
            msg.set_text('The median grows without bound.')
        fig.canvas.draw()
        rgb = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy())
        if not images:
            palette = rgb.quantize(colors=96,method=Image.Quantize.MEDIANCUT)
        images.append(rgb.quantize(palette=palette,dither=Image.Dither.NONE))
        durations.append(delay)
    plt.close(fig)
    images[0].save(HERE/'crossover.gif',save_all=True,append_images=images[1:],
                   duration=durations,loop=0,disposal=1,optimize=True)


if __name__=='__main__':
    draw()
