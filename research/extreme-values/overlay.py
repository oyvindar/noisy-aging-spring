"""Render the finite-parameter comparison from curves.csv."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent
NAVY, TEAL, RUST, BLUE = '#12354C', '#006F67', '#AC421D', '#4A55A6'


def make():
    rows = np.loadtxt(ROOT/'curves.csv', delimiter=',', skiprows=1)
    grid = rows[rows[:, 1] == 256]
    plt.rcParams.update({'font.family':'DejaVu Sans', 'text.color':NAVY,
                         'axes.labelcolor':NAVY, 'xtick.color':NAVY, 'ytick.color':NAVY,
                         'mathtext.default':'regular', 'axes.titlecolor':NAVY})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.52))
    fig.subplots_adjust(left=.084, right=.973, bottom=.19, top=.82, wspace=.29)
    for ax in (left, right):
        ax.spines[['top', 'left', 'right']].set_visible(False)
        ax.spines['bottom'].set_color('#A9C0C9')
        ax.tick_params(length=0, pad=7, labelsize=11)
        ax.grid(axis='y', color='#DAE4E8', lw=.85)
        ax.set_axisbelow(True)
    _, _, _, age, pde, theory, _ = grid[grid[:, 0] == .01].T
    left.set_title('Can the formula trace the curve?', loc='left', pad=20,
                   fontsize=14.5, fontweight='bold')
    left.plot(age, pde, color=TEAL, lw=3, label='Numerical solution')
    left.plot(age, theory, color=BLUE, dashes=(4, 2), lw=2,
              label=r'Formula   $\exp(-I_1)$')
    left.set(xlim=(15, 60), ylim=(-.022, 1.035), yticks=np.arange(5)/4)
    left.set_xticks([15, 25, 35, 45, 55], [rf'$10^{{{t}}}$' for t in [15, 25, 35, 45, 55]])
    left.set_xlabel(r'Kick time at $p=0.51$', labelpad=10, size=12)
    left.set_ylabel('Chance of no turn', labelpad=7, size=12)
    left.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    left.legend(frameon=False, loc='upper left', fontsize=11, borderaxespad=.72)
    right.set_title('Where is the difference largest?', loc='left', pad=20,
                    fontsize=14.5, fontweight='bold')
    for delta, color, style, symbol in [(.01, RUST, '-', 'o'), (.003, BLUE, '--', 's'),
                                        (.001, TEAL, '-.', 'D')]:
        _, _, _, _, pde, _, gap = grid[grid[:, 0] == delta].T
        idx = abs(gap).argmax()
        right.plot(pde, gap, color=color, lw=2.25, ls=style,
                   label=rf'$\delta={delta:g}$')
        right.plot(pde[idx], gap[idx], symbol, ms=7, mec='white', color=color)
        right.annotate(f'{gap[idx]:.2f}', (pde[idx], gap[idx]), (0, 7),
                       textcoords='offset points', ha='center', size=11,
                       color=color, weight='bold')
    right.set(xlim=(0, 1), ylim=(-.5, 3.17), yticks=[0, 1, 2, 3], xticks=np.arange(5)/4)
    right.axhline(0, lw=.85, color='#8EA6B0')
    right.xaxis.set_major_formatter(PercentFormatter(xmax=1))
    right.set_ylabel('Numerical minus formula (pp)', labelpad=7, size=12)
    right.set_xlabel('Numerical chance of no turn', labelpad=10, size=12)
    right.legend(frameon=False, loc='upper left', fontsize=11, borderaxespad=.72)
    fig.savefig(ROOT/'comparison.png', dpi=200)
    plt.close(fig)


if __name__ == '__main__':
    make()
