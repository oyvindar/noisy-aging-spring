"""Compare how well the two normalizations locate the Gumbel CDF."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
INK, TEXT, TEAL, RUST = '#12354C', '#465F72', '#006F67', '#B3431C'


def make():
    data = np.loadtxt(ROOT/'limits.csv', delimiter=',', skiprows=1)
    rows = data[data[:, 1] == 0]
    powers, _, target, _, low, high, _, l2, h2 = rows.T
    fig, ax = plt.subplots(figsize=(9.6, 5.3))
    fig.subplots_adjust(left=.112, bottom=.21, right=.96, top=.77)
    fig.text(.035, .903, 'How close are the bounds to the Gumbel limit?',
             size=18, color=INK, weight='bold')
    fig.text(.036, .83, 'At x = 0 the target probability is 1/e. Each point shows the larger distance from the two bounds.',
             size=11, color=TEXT)
    for lower, upper, label, color, marker in [
            (l2, h2, 'Standard centering', RUST, 's'),
            (low, high, 'Integrated exit rate', TEAL, 'o')]:
        gap = np.maximum(abs(lower-target), abs(upper-target))
        ax.semilogy(powers, gap, color=color, marker=marker, lw=2.3,
                    ms=7.5, mec='white', label=label)
    ax.set_xticks(powers, [rf'$10^{{-{int(p)}}}$' for p in powers])
    ax.set_yticks([10.**(-p) for p in range(0, 10, 2)])
    ax.set_ylim(5e-10, 1.)
    ax.spines[['left', 'right', 'top']].set_visible(False)
    ax.spines['bottom'].set_color('#AAC0CA')
    ax.grid(axis='y', color='#d9e4e8')
    ax.tick_params(axis='both', which='both', colors=TEXT, length=0, pad=6, labelsize=11)
    ax.set_ylabel('Absolute probability gap', color=INK, labelpad=9, size=11)
    ax.set_xlabel(r'Distance to the threshold   $\delta=p-1/2$', color=INK, size=12, labelpad=9)
    ax.legend(frameon=False, loc='lower left', labelcolor=INK, fontsize=11)
    fig.text(.036, .025, 'Unit strengths   /   Numerical evaluation of the inequalities on pages 6–7   /   Smaller is closer',
             size=10, color=TEXT)
    fig.savefig(ROOT/'convergence.png', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    make()
