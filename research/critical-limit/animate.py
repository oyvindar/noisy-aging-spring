"""Two silent data animations for the near-critical kick experiment.

Requires ffmpeg with libx264. Run ou_check.py and plot.py before this script
to regenerate the plotted curve. The committed tables are sufficient.
"""
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import PercentFormatter
import numpy as np
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
OUT = HERE / "animations"
INK = "#12354C"
TEAL = "#006F67"
RUST = "#B3431C"
BLUE = "#235C9D"
TEXT = "#465F72"
GRID = "#D9E4E8"
LIGHT = "#EDF6F4"
FPS = 24
plt.rcParams.update({
    "font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": TEXT,
    "xtick.color": TEXT, "ytick.color": TEXT, "axes.edgecolor": "#91AAB6",
    "xtick.labelsize": 13, "ytick.labelsize": 13, "axes.spines.top": False,
    "axes.spines.left": False, "axes.spines.right": False, "ytick.major.size": 0,
    "axes.axisbelow": True, "mathtext.default": "regular"
})


def canvas(number, title, subtitle):
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100, facecolor="white")
    fig.text(.045, .93, "THE AGING SPRING     /     " + number,
             weight="bold", size=13, color=TEAL)
    fig.text(.952, .93, r"Brownian friction     $p=0.51$      $\varepsilon=\sigma=1$",
             ha="right", color=TEXT, size=14)
    fig.text(.042, .842, title, weight="bold", size=26)
    fig.text(.045, .78, subtitle, size=16, color=TEXT)
    fig.add_artist(Rectangle((.735, .192), .225, .526, transform=fig.transFigure,
                             color=LIGHT, lw=0, zorder=-1))
    fig.add_artist(Line2D([.045, .955], [.124, .124], color=GRID, lw=1.4,
                          transform=fig.transFigure))
    caption = fig.text(.045, .05, "", size=15, color=INK, weight="bold")
    ax = fig.add_axes([.091, .255, .607, .432])
    ax.grid(axis="y", color=GRID, lw=.9)
    ax.tick_params(axis="x", pad=7)
    return fig, ax, caption


def walls(seed=193):
    """Sample the stationary OU process exactly at grid points in log time.

    In law its absolute value is the Brownian rise divided by sqrt(r).
    This seed is illustrative. We use the same standardized trace twice.
    """
    s = np.arange(-200, 6001) / 200.
    decay = np.exp(-np.log(10.) / 400.)
    z = np.random.default_rng(seed).standard_normal(len(s))
    z[1:] *= np.sqrt(1 - decay**2)
    y = np.abs(lfilter([1.], [1., -decay], z))
    h = np.log(10.) * s
    shape = np.exp(.51 * np.logaddexp(0., h) - .5 * h)
    return s, y, 10**.30 * shape, 10**.48 * shape


def rise():
    fig, ax, caption = canvas(
        "01    A SINGLE TRACE", "Can the noise rise above the boundary?",
        "The same normalized Brownian rise faces a higher boundary for a later kick.")
    s, y, early, late = walls()
    ax.set(xlim=(-1, 30), ylim=(0, 5.6))
    ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30])
    ax.set_ylabel("Normalized rise", size=14, labelpad=10)
    ax.set_xlabel(r"Elapsed time relative to kick age    $\log_{10}(r/a)$", size=14, labelpad=9)
    ax.plot(s, late, color=BLUE, lw=2.6, ls=(0, (6, 3)))
    ax.plot(s, early, color=RUST, lw=2.6)
    # A fine reference shows the complete observation window, even in the first frame.
    ax.plot(s, y, color="#D9E6E5", lw=.85)
    trace, = ax.plot([], [], lw=1.15, color=TEAL)
    dot, = ax.plot([], [], "o", color=TEAL, ms=8, mec="white", mew=1, clip_on=False)
    tip = ax.axvline(0, color="#7AA2A1", lw=1, zorder=1)
    over = np.flatnonzero(y > early)
    peaks, = ax.plot([], [], "o", ms=3.7, color=RUST, zorder=4)
    fig.text(.758, .652, "KICK AGE", size=13, weight="bold", color=TEXT)
    labels = []
    for y0, power, color, style in [(.566, 30, RUST, "-"), (.368, 48, BLUE, "--")]:
        fig.add_artist(Line2D([.758, .806], [y0, y0], color=color, lw=3, ls=style,
                              transform=fig.transFigure))
        fig.text(.821, y0, rf"$10^{{{power}}}$", va="center", color=color, size=23)
        labels.append(fig.text(.758, y0-.088, "", color=INK, size=15, weight="bold"))
    cross = [np.flatnonzero(y > line) for line in (early, late)]

    def draw(t):
        # Eleven seconds to sweep, then a hold for reading the outcome.
        j = int(np.interp(t, [0., 1., 12.5], [520, 520, len(s)-1]))
        trace.set_data(s[:j+1], y[:j+1])
        tip.set_xdata([s[j]]*2)
        dot.set_data([s[j]], [y[j]])
        inds = over[over <= j]
        peaks.set_data(s[inds], y[inds])
        for artist, idx in zip(labels, cross):
            artist.set_text("Crossed" if len(idx) and idx[0] <= j else "None seen yet")
        if t < 2.65:
            text = "Each step of 5 along the axis multiplies elapsed time by 100,000."
        elif t < 9.8:
            text = "Orange dots mark sampled rises above the earlier boundary."
        else:
            text = "A finite trace can show a crossing. It cannot rule out a later one."
        caption.set_text(text)

    return fig, draw, 16.


def probability():
    fig, ax, caption = canvas(
        "02    MANY POSSIBLE FUTURES", "Will the kick ever turn back?",
        "The teal curve estimates the chance of no turn using the Brownian boundary problem.")
    data = np.loadtxt(HERE / "curve.csv", delimiter=",", skiprows=1)
    t, value = data[:, 0], data[:, 1]
    ax.set(xlim=(15, 60), ylim=(0, 1.04))
    ax.set_xticks([15, 22, 30, 38, 48, 55, 60],
                  [rf"$10^{{{v}}}$" for v in (15, 22, 30, 38, 48, 55, 60)])
    ax.set_yticks(np.arange(5) / 4)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("Kick age in model units, logarithmic scale", size=14, labelpad=8)
    ax.axvspan(30, 48, color=LIGHT, zorder=-1)
    ax.axhline(.5, ls=(0, (4, 4)), color=INK, lw=1.3)
    ax.text(39, .97, "Median bounds", color=INK, ha="center", va="top", size=13)
    ax.plot(t, value, color="#A8CFCA", lw=2.2)
    active, = ax.plot([], [], color=TEAL, lw=3)
    head, = ax.plot([], [], "o", ms=11, mec="white", mew=1.5, color=TEAL, zorder=6, clip_on=False)
    guide, = ax.plot([], [], color=TEAL, lw=1.5, ls=":")
    for x, y, direction, label, dx, dy in [(30, .412, "v", "Upper bound", -1, -.093),
                                           (48, .55, "^", "Lower bound", 1, .085)]:
        ax.plot([x, x], [0 if x == 30 else 1, y], ls=":", lw=1.5, color=RUST)
        ax.plot([x], [y], marker=direction, ms=10, color=RUST)
        ax.text(x+dx, y+dy, label, ha="right" if dx<0 else "left", va="center",
                size=12, color=RUST)
    fig.text(.759, .65, "KICK AGE", size=13, color=TEXT, weight="bold")
    clock = fig.text(.759, .548, "", size=29, color=INK)
    fig.text(.759, .458, "PROXY ESTIMATE", size=13, color=TEXT, weight="bold")
    meter = fig.text(.759, .347, "", size=33, color=TEAL, weight="bold")
    fig.text(.759, .272, "chance of no turn", size=14, color=INK)
    stops = [0, 1, 4, 6.5, 8.6, 10.6, 13.4, 16, 18, 20]
    powers = [15, 15, 30, 30, 38, 38, 48, 48, 60, 60]

    def draw(seconds):
        x = np.interp(seconds, stops, powers)
        p = np.interp(x, t, value)
        before = t < x
        active.set_data(np.r_[t[before], x], np.r_[value[before], p])
        head.set_data([x], [p])
        guide.set_data([x, x], [0, p])
        clock.set_text(r"$10^{" + f"{x:.1f}" + "}$")
        meter.set_text(f"{100*p:.1f}%")
        if seconds < 3.5:
            msg = "Orange triangles bound the actual spring probability at two kick ages."
        elif seconds < 6.8:
            msg = "At 10³⁰ the spring has less than a 41.2% chance of no turn."
        elif seconds < 11.5:
            msg = "The proxy reaches 50% near 10³⁸. Its median is a numerical estimate."
        elif seconds < 16:
            msg = "At 10⁴⁸ the spring has more than a 55% chance of no turn."
        else:
            msg = "Together, the bounds put the spring’s median cutoff between 10³⁰ and 10⁴⁸."
        caption.set_text(msg)

    return fig, draw, 20.


def film(name, scene):
    fig, draw, duration = scene()
    mp4 = OUT / (name + ".mp4")
    width, height = fig.canvas.get_width_height()
    base = ["ffmpeg", "-nostdin", "-loglevel", "error", "-y"]
    command = base + ["-f", "rawvideo", "-pix_fmt", "rgba", "-s", f"{width}x{height}",
                      "-r", str(FPS), "-i", "pipe:0", "-an", "-c:v", "libx264",
                      "-threads", "3", "-pix_fmt", "yuv420p", "-crf", "16",
                      "-preset", "veryfast", "-movflags", "+faststart", str(mp4)]
    with subprocess.Popen(command, stdin=subprocess.PIPE) as proc:
        for frame in range(round(duration * FPS)):
            draw(frame / FPS)
            fig.canvas.draw()
            proc.stdin.write(fig.canvas.buffer_rgba())
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError(f"ffmpeg failed on {name}")
    plt.close(fig)
    graph = ("fps=12,scale=864:-2:flags=lanczos,split[x][y];"
             "[x]palettegen=max_colors=128[p];[y][p]paletteuse=dither=none")
    subprocess.run(base + ["-i", str(mp4), "-filter_complex_threads", "2",
                           "-filter_complex", graph, "-loop", "0", str(OUT / (name + ".gif"))],
                   check=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    film("brownian-rise", rise)
    film("kick-probability", probability)
