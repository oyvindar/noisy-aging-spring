"""Regenerate the paper and README figures from the same models as checks.py."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter

import aging_spring as spring
from checks import gumbel, matrix_sample

OUT = Path(__file__).resolve().parent.parent / "paper"
BLUE, QUIET, ORANGE, INK = "#17568E", "#565F6C", "#B74818", "#142E42"


def draw_law(ax, n=20000, matrices=20000, size=40):
    u = np.linspace(-3.2, 5.1, 400)
    cutoff = np.log(4 / 2.404825557695773**2)
    ax.plot([-3.2, cutoff, cutoff, 5.1], [0, 0, 1, 1], color=QUIET, lw=1.4,
            ls=(0, (4, 2)), label="No friction")
    ax.plot(u, gumbel(u), color=BLUE, lw=1.8, label="Exact probability")
    kick = np.arange(-2, 4.01, 0.5)
    share = np.array([spring.share_still_going(x, n=n, seed=i) for i, x in enumerate(kick)])
    # Pointwise Wilson intervals for the finite-horizon indicator.
    z = 1.96
    scale = 1 + z**2 / n
    center = (share + z**2 / (2*n)) / scale
    radius = z * np.sqrt(share * (1 - share) / n + z**2 / (4*n**2)) / scale
    ax.errorbar(kick, share, yerr=[share-center+radius, center+radius-share],
                fmt="o", color=BLUE, ms=4.7, lw=1, capsize=2.6, label="No turn observed", zorder=4)
    values = matrix_sample(matrices, size)
    at = np.arange(-1.75, 4.3, 0.5)
    ax.plot(at, [np.mean(values <= x) for x in at], "s", mfc="white", mec=ORANGE,
            mew=1.25, ms=5.1, label="Random matrices", zorder=3)
    ax.set(xlim=(-3.3, 5.2), ylim=(-0.04, 1.06),
           xlabel=r"Kick time  $u=\varepsilon(t-t^*)$", ylabel="Probability")
    ax.set_title(r"A   Kick at $p=1$,  $\sigma^2=2\varepsilon$", loc="left")
    ax.annotate(r"$1/e$", xy=(0, np.exp(-1)), xytext=(-2.3, .49), fontsize=12,
                color=BLUE, arrowprops=dict(arrowstyle="->", color=BLUE, lw=1))
    ax.legend(loc="lower right", frameon=False, handlelength=1.7, fontsize=10)


def draw_threshold(ax, springs=6):
    end = np.array([1e6])
    y = 0.0
    for p in (0.4, 0.5, 0.75):
        top = y
        ax.axhline(y, lw=.7, color="#E0E5EB", zorder=0)
        ax.vlines(spring.swing(p, 1.0, 0.0, end, dt=0.01)[2], y - 0.4, y + 0.4, color=QUIET, lw=1.65)
        with ThreadPoolExecutor() as pool:
            for zeros in pool.map(lambda i: spring.swing(p, 1.0, 2.0, end, seed=i)[2], range(springs)):
                y -= 1
                ax.vlines(zeros, y - 0.4, y + 0.4, color=BLUE, lw=0.85)
        ax.text(0.64, (top + y) / 2, f"$p={p}$", ha="right", va="center", fontsize=11)
        y -= 2.1
    ax.set(xscale="log", xlim=(0.8, 1.35e6), ylim=(y + 1.1, 0.9), yticks=[], xlabel="Time $t$ (log scale)")
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.spines["left"].set_visible(False)
    ax.set_title("B   Simulated zero crossings", loc="left")
    ax.plot([], [], "|", color=QUIET, ms=10, mew=2.3, label="No friction")
    ax.plot([], [], "|", color=BLUE, ms=10, mew=2.3, label=r"Noise  $\sigma=2$")
    ax.legend(loc="lower right", frameon=False, handlelength=1, fontsize=10)


def draw_scales(ax):
    t = np.geomspace(1, 1e4, 300)
    ax.loglog(t, t**0.25, lw=2.4, color=BLUE)
    ax.loglog(t, t**-0.5, lw=2.4, color=ORANGE)
    ax.text(2, 6.5, r"Local   $g(t)/g(1)=t^{1/4}$", color=BLUE)
    ax.text(2, .015, r"Accumulated   $h(t)/h(1)=t^{-1/2}$", color=ORANGE)
    ax.set(xlim=(1, 1e4), ylim=(.006, 18), xlabel="Time $t$ (log scale)", ylabel="Relative noise measure")
    ax.set_title(r"A   Two scales at $p=3/4$", loc="left")
    ax.grid(which="major", color="#E7ECF1")
    ax.minorticks_off()


def draw_speed(ax):
    t, v, y = spring.late_kick(seed=6)
    if t[-1] != 1020:
        raise RuntimeError("The selected example turned during the simulation")
    ax.plot(t-20, v / np.log(10), lw=0.70, color=BLUE, label=r"Speed  $x'$")
    ax.plot(t-20, y / np.log(10), lw=1.9, color=ORANGE, label=r"Weighted speed  $Mx'$")
    ax.set(xlim=(0, 1000), ylim=(-8, 9), ylabel=r"$\log_{10}$ of speed", xlabel="Time since the kick")
    ax.set_title("B   One path after a late kick", loc="left")
    ax.grid(axis="y", color="#E7ECF1")
    ax.legend(loc="upper left", ncol=2, frameon=False, handlelength=1.2, columnspacing=1, fontsize=10)


def save_pair(name, first, second, height, gap):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.0, height),
                                      gridspec_kw=dict(wspace=gap, left=.076, right=.972, top=.852, bottom=.19))
    first(left)
    second(right)
    fig.savefig(OUT / name, dpi=280)
    plt.close(fig)
    print("wrote", name)


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                         "axes.titlepad": 12, "axes.labelsize": 11, "xtick.labelsize": 10,
                         "ytick.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#97A6B3", "text.color": INK, "axes.labelcolor": INK})
    save_pair("scales-and-speed.png", draw_scales, draw_speed, 3.8, .31)
    save_pair("threshold-and-law.png", draw_law, draw_threshold, 4.35, .33)
