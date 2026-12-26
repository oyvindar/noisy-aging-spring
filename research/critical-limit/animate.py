"""Silent probability animation for the near-critical kick experiment.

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

HERE = Path(__file__).resolve().parent
OUT = HERE / "animations"
INK = "#12354C"
TEAL = "#006F67"
RUST = "#B3431C"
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
    fig.text(.045, .78, subtitle, size=15, color=TEXT)
    fig.add_artist(Rectangle((.735, .192), .225, .526, transform=fig.transFigure,
                             color=LIGHT, lw=0, zorder=-1))
    fig.add_artist(Line2D([.045, .955], [.124, .124], color=GRID, lw=1.4,
                          transform=fig.transFigure))
    caption = fig.text(.045, .05, "", size=15, color=INK, weight="bold")
    ax = fig.add_axes([.091, .255, .607, .432])
    ax.grid(axis="y", color=GRID, lw=.9)
    ax.tick_params(axis="x", pad=7)
    return fig, ax, caption


def probability():
    fig, ax, caption = canvas(
        "KICK EXPERIMENT", "Will the kick ever turn back?",
        "Without noise the cutoff is 17.8. The teal curve estimates the no-turn probability with noise.")
    data = np.loadtxt(HERE / "curve.csv", delimiter=",", skiprows=1)
    t, value = data[:, 0], data[:, 1]
    ax.set(xlim=(15, 60), ylim=(0, 1.04))
    ax.set_xticks([15, 22, 30, 36, 43, 50, 60],
                  [rf"$10^{{{v}}}$" for v in (15, 22, 30, 36, 43, 50, 60)])
    ax.set_yticks(np.arange(5) / 4)
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.set_xlabel("Kick age in model units, logarithmic scale", size=14, labelpad=8)
    ax.axvspan(36, 43, color=LIGHT, zorder=-1)
    ax.axhline(.5, ls=(0, (4, 4)), color=INK, lw=1.3)
    ax.text(39.5, .97, "Median", color=INK, ha="center", va="top", size=13)
    ax.plot(t, value, color="#A8CFCA", lw=2.2)
    active, = ax.plot([], [], color=TEAL, lw=3)
    head, = ax.plot([], [], "o", ms=11, mec="white", mew=1.5, color=TEAL, zorder=6, clip_on=False)
    guide, = ax.plot([], [], color=TEAL, lw=1.5, ls=":")
    for x, y, direction, label, dx, dy in [(36, .489, "v", "Upper bound", -1.2, .11),
                                           (43, .504, "^", "Lower bound", 1.2, -.115)]:
        ax.plot([x, x], [0 if x == 36 else 1, y], ls=":", lw=1.5, color=RUST)
        ax.plot([x], [y], marker=direction, ms=10, color=RUST)
        ax.text(x+dx, y+dy, label, ha="right" if dx<0 else "left", va="center",
                size=12, color=RUST)
    fig.text(.759, .65, "KICK AGE", size=13, color=TEXT, weight="bold")
    clock = fig.text(.759, .548, "", size=29, color=INK)
    fig.text(.759, .458, "ESTIMATE", size=13, color=TEXT, weight="bold")
    meter = fig.text(.759, .347, "", size=33, color=TEAL, weight="bold")
    fig.text(.759, .272, "chance of no turn", size=14, color=INK)
    stops = [0, 1, 4, 6.5, 8.6, 10.6, 13.4, 16, 18, 20]
    powers = [15, 15, 36, 36, 38, 38, 43, 43, 60, 60]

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
            msg = "Each step of one in the exponent makes the kick ten times later."
        elif seconds < 6.8:
            msg = "At 10³⁶ the no-turn probability is below 48.9%. The median comes later."
        elif seconds < 11.5:
            msg = "The curve reaches 50% near 10³⁸. This is the estimated median cutoff."
        elif seconds < 16:
            msg = "At 10⁴³ the no-turn probability exceeds 50.4%. The median comes earlier."
        else:
            msg = "Together, the bounds put the spring’s median cutoff between 10³⁶ and 10⁴³."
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
    film("kick-probability", probability)
