"""Draw the figure of the paper."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

import aging_spring as spring
from checks import gumbel

OUT = Path(__file__).resolve().parent.parent / "paper" / "threshold-and-law.png"
NOISE, QUIET, MATRIX = "#1F4E8C", "#6B6B6B", "#C2560F"


def draw_law(ax, n=20000, matrices=20000, size=40):
    u = np.linspace(-3.2, 5.1, 400)
    no_noise = np.log(4 / 2.404825557695773**2)
    ax.plot([-3.2, no_noise, no_noise, 5.1], [0, 0, 1, 1], color=QUIET, lw=1.5, ls=(0, (4, 2)), label="No noise")
    ax.plot(u, gumbel(u), color=NOISE, lw=1.8)
    kick = np.arange(-2, 4.01, 0.5)
    share = np.array([spring.share_never_turning(x, n=n, seed=i) for i, x in enumerate(kick)])
    ax.errorbar(kick, share, yerr=1.96 * np.sqrt(share * (1 - share) / n), fmt="o", color=NOISE, ms=5.5, lw=1,
                label="Noisy springs", zorder=4)
    rng = np.random.default_rng(1)
    g = rng.normal(size=(2, matrices, size, size)) / np.sqrt(2)
    s = np.linalg.svd(g[0] + 1j * g[1], compute_uv=False)[:, -1]
    at = np.arange(-1.75, 4.3, 0.5)
    ax.plot(at, [np.mean(size * s**2 > np.exp(-x)) for x in at], "s", mfc="white", mec=MATRIX, mew=1.4, ms=5.5,
            label="Random matrices", zorder=3)
    ax.text(0.85, 0.505, r"$\exp\!\left(-e^{-\varepsilon(t-t^*)}\right)$", color=NOISE, fontsize=12, va="center")
    ax.text(0.85, 0.405, "exact, nothing fitted", color=NOISE, fontsize=11, va="center")
    ax.set(xlim=(-3.3, 5.2), ylim=(-0.04, 1.06), xlabel=r"Time of the kick, $\varepsilon(t-t^*)$",
           ylabel="Chance that it never turns back")
    ax.set_title(r"$p=1$, $\sigma^2=2\varepsilon$: a random-matrix law", loc="left", pad=9)
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(x) for x in ("Noisy springs", "Random matrices", "No noise")]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower left",
              bbox_to_anchor=(0.475, 0.03), frameon=False, handlelength=1.8, borderaxespad=0)


def draw_threshold(ax, springs=6):
    end = np.array([1e6])
    y = 0.0
    for p, verdict in ((0.4, "never\nstops"), (0.5, "never\nstops"), (0.75, "stops")):
        top = y
        ax.vlines(spring.swing(p, 1.0, 0.0, end / 10, dt=0.01)[2], y - 0.4, y + 0.4, color=QUIET, lw=1.4)
        with ThreadPoolExecutor() as pool:
            for zeros in pool.map(lambda i: spring.swing(p, 1.0, 2.0, end, seed=i)[2], range(springs)):
                y -= 1
                ax.vlines(zeros, y - 0.4, y + 0.4, color=NOISE, lw=0.9)
        ax.text(0.6, (top + y) / 2, f"$p={p}$", ha="right", va="center", fontsize=12)
        ax.text(1.7e6, top, "no noise", va="center", fontsize=10, color=QUIET)
        ax.text(1.7e6, (top + y - 1) / 2, verdict, va="center", fontsize=11, color=NOISE)
        y -= 2.1
    ax.set(xscale="log", xlim=(0.8, 1.35e6), ylim=(y + 1.1, 0.9), yticks=[],
           xlabel="Time $t$, for $\\varepsilon=1$ and $\\sigma=2$\n(each row is a spring, each tick a zero crossing)")
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.spines["left"].set_visible(False)
    ax.set_title(r"Friction noise keeps it swinging forever when $p\leq 1/2$", loc="left", pad=9)


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 12, "xtick.labelsize": 10,
                         "ytick.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.9, 4.45), gridspec_kw=dict(
        width_ratios=[1, 1.12], wspace=0.27, left=0.07, right=0.93, top=0.92, bottom=0.18))
    draw_law(left)
    draw_threshold(right)
    fig.savefig(OUT, dpi=300)
    print("wrote", OUT)
