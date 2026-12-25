"""Render the two animations as MP4 and GIF. Needs ffmpeg."""
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

import aging_spring as spring

OUT = Path(__file__).resolve().parent.parent / "animations"
FPS = 30
NOISE, QUIET, TURNED = "#17568E", "#565F6C", "#B74818"
INK, MUTED = "#142E42", "#42586A"
plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#9FADB7",
                     "xtick.color": MUTED, "ytick.color": MUTED})


def film(name, fig, draw, frames, hold):
    """Pipe draw(0), ..., draw(frames - 1) to ffmpeg, then hold the last frame."""
    width, height = fig.canvas.get_width_height()
    graph = ("[0]split[a][b];[a]format=yuv420p[mp4];"
             "[b]fps=15,scale=800:-2:flags=lanczos,split[c][d];"
             "[c]palettegen=max_colors=64[p];[d][p]paletteuse=dither=none[gif]")
    pipe = subprocess.Popen(
        ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba",
         "-s", f"{width}x{height}", "-r", str(FPS), "-i", "-", "-filter_complex", graph,
         "-map", "[mp4]", "-c:v", "libx264", "-crf", "18", "-preset", "veryfast",
         "-movflags", "+faststart", str(OUT / f"{name}.mp4"),
         "-map", "[gif]", str(OUT / f"{name}.gif")], stdin=subprocess.PIPE)
    for i in range(frames):
        draw(i)
        fig.canvas.draw()
        image = bytes(fig.canvas.buffer_rgba())
        pipe.stdin.write(image)
    for _ in range(int(hold * FPS)):
        pipe.stdin.write(image)
    pipe.stdin.close()
    if pipe.wait():
        sys.exit(f"ffmpeg failed on {name}")


def displacement(times, sigma, seed, dt):
    """Compressed displacement with separately recorded numerical crossings.

    Every swing is scaled to height 1 at its turning point. The noise makes
    log|x| vary by about sigma*sqrt(t), so later swings are drawn as a small
    power of |x|. The display preserves signs. Markers use the original simulation grid.
    """
    times = np.ceil(times / dt - 1e-9) * dt
    sign, logx, zeros, turns, peaks = spring.swing(0.5, 1.0, sigma, times, dt, seed)
    turns, peaks = np.r_[0, turns], np.r_[0, peaks]
    k = np.searchsorted(turns, times, side="right") - 1
    before_crossing = sign == (-1.0) ** k
    height = np.where(before_crossing, peaks[k], np.append(peaks[1:], np.inf)[k])
    power = 1 / np.maximum(1, sigma * np.sqrt(times) / 3)
    y = np.exp(power * np.minimum(logx - height, 0))
    last = np.isinf(height)  # a swing without a turning point approaches 1
    y[last] = np.exp(-power * np.logaddexp(0, peaks[k] - logx))[last]
    return times, sign * y, zeros


def two_springs(seconds=13, per_frame=4, seed=2):
    frames = seconds * FPS
    times = np.geomspace(1, 1e6, (frames - 1) * per_frame + 1)
    rows = [("No friction", QUIET, *displacement(times, 0.0, 0, 0.01)),
            (r"Random friction  $\sigma=2$", NOISE, *displacement(times, 2.0, seed, 0.02))]

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    fig.text(0.04, 0.934, "Can noise keep a fading spring swinging?", fontsize=23, weight="bold")
    fig.text(0.04, 0.874, r"Same stiffness $k(t)=e^{-\sqrt{t}}$   •   Rescaled displacement   •   Ticks mark simulated zeros",
             fontsize=14, color=MUTED)
    clock = fig.text(0.964, 0.927, "", fontsize=16, va="center", ha="right")
    coil_y = np.linspace(0, 1, 25)
    coil_x = np.r_[0, 0, 0.3 * (-1.0) ** np.arange(21), 0, 0]
    artists = []
    for row, (label, color, grid, y, zeros) in enumerate(rows):
        bottom = 0.495 - 0.38 * row
        left = fig.add_axes([0.03, bottom, 0.10, 0.335], xlim=(-1, 1), ylim=(-1.35, 2.35))
        left.axis("off")
        left.plot([-0.7, 0.7], [2.2, 2.2], color="0.25", lw=4)
        coil, = left.plot([], [], color=color, solid_joinstyle="round")
        mass, = left.plot([], [], "o", color=color, ms=25)
        ax = fig.add_axes([0.15, bottom, 0.70, 0.335], xlim=(1, 1e6), ylim=(-1.35, 2.35), xscale="log")
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.spines["bottom"].set_visible(row == 1)
        ax.set_yticks([])
        ax.minorticks_off()
        ax.tick_params(axis="x", labelsize=14, bottom=row == 1, labelbottom=row == 1)
        ax.axhline(0, color="0.8", lw=1, zorder=0)
        ax.text(1.05, 1.95, label, color=color, fontsize=17, weight="bold", va="center")
        trace, = ax.plot([], [], color=color, lw=2)
        head, = ax.plot([], [], "o", color=color, ms=9, clip_on=False)
        ticks, = ax.plot([], [], "|", color="black", ms=13, mew=1.8)
        note = ax.text(9.5e5, 1.95, "", color=color, fontsize=16, ha="right", va="center")
        count = fig.text(0.925, bottom + 0.165, "", color=color, fontsize=44, ha="center", va="center")
        fig.text(0.925, bottom + 0.075, "crossings", color=color, fontsize=14, ha="center", va="center")
        artists.append((coil, mass, trace, head, ticks, note, count))
    ax.set_xlabel("Time $t$   (log scale)", fontsize=14)

    def draw(i):
        j = i * per_frame
        t = times[j]
        log_k = -np.sqrt(t) / np.log(10)
        clock.set_text(rf"$t=10^{{{np.log10(t):.1f}}}$     $k\approx 10^{{{log_k:.1f}}}$")
        for (label, color, grid, y, zeros), (coil, mass, trace, head, ticks, note, count) in zip(rows, artists):
            t = grid[j]
            top, tip = 2.2, y[j] + 0.1
            coil.set_data(coil_x, top + (tip - top) * coil_y)
            coil.set_linewidth(0.9 + 3 * np.exp(-np.sqrt(t) / 4))
            mass.set_data([0], [y[j]])
            trace.set_data(grid[:j + 1], y[:j + 1])
            head.set_data([t], [y[j]])
            passed = zeros[zeros <= t]
            shown = passed[passed >= 1]
            ticks.set_data(shown, 0 * shown)
            count.set_text(f"{len(passed)}")
            if color == QUIET and zeros.size and t > 1.6 * zeros[-1]:
                note.set_text(rf"Last observed zero at $t\approx {zeros[-1]:.1f}$")
            if color == NOISE and i == frames - 1:
                note.set_text("Infinitely many zeros by Theorem 1")
    return fig, draw, frames


def fair_game(seconds=16, shown=100, n=100000, s_max=24.0, seed=1):
    frames = seconds * FPS + 1
    s, chance, going, first_turn = spring.fair_game_paths(
        n, s_max, frames - 1, seed=seed, return_turn_indices=True)
    average = chance.mean(0)
    paths = chance[:shown]
    turned_at = first_turn[:shown]
    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    fig.text(0.046, 0.929, "Will the spring ever turn back?", weight="bold", fontsize=24)
    fig.text(0.046, 0.865, r"Kick at $t^*$ with $p=1$ and $\sigma^2=2\varepsilon$. Each line tracks the chance of never turning back.",
             fontsize=15, color=MUTED)
    fig.text(0.96, 0.934, f"{shown} of {n:,} paths shown", fontsize=14, ha="right", color=MUTED)
    ax = fig.add_axes([0.08, 0.15, 0.635, 0.635], xlim=(0, s_max), ylim=(-0.023, 1.023))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=13)
    ax.set_xticks(np.linspace(0, s_max, 7))
    ax.set_xlabel(r"Scaled time since the kick  $s=\varepsilon(t-t^*)$", fontsize=15, labelpad=7)
    ax.set_ylabel("Conditional probability", fontsize=15, labelpad=9)
    ax.grid(axis="y", color="#E7ECF1", lw=1)
    lines = LineCollection([], linewidths=1.2)
    ax.add_collection(lines)
    mean, = ax.plot([], [], color=INK, lw=3, solid_capstyle="round", zorder=5)
    ax.axhline(np.exp(-1), color=INK, ls=(0, (3, 4)), lw=1.3, zorder=3)
    ax.text(0.98, 0.407, r"Expectation  $1/e\approx0.3679$", transform=ax.transAxes, ha="right",
            fontsize=13, bbox=dict(fc="white", ec="none", alpha=0.9, pad=2))
    fig.text(0.76, 0.763, "OBSERVED SO FAR", fontsize=13, weight="bold", color=MUTED)
    clock = fig.text(0.76, 0.70, "", fontsize=17)
    bar = fig.add_axes([0.76, 0.62, 0.2, 0.04], xlim=(0, 1), ylim=(0, 1))
    bar.axis("off")
    bar.barh(0.5, 1, 1, color=TURNED)
    active = bar.barh(0.5, 1, 1, color=NOISE)[0]
    fig.text(0.76, 0.554, "Still going", color=NOISE, fontsize=15)
    fig.text(0.76, 0.486, "Turned back", color=TURNED, fontsize=15)
    high = fig.text(0.96, 0.554, "", color=NOISE, fontsize=16, weight="bold", ha="right")
    low = fig.text(0.96, 0.486, "", color=TURNED, fontsize=16, weight="bold", ha="right")
    fig.text(0.76, 0.346, "SAMPLE MEAN", color=MUTED, fontsize=13, weight="bold")
    average_label = fig.text(0.76, 0.255, "", fontsize=29, weight="bold")
    fig.text(0.76, 0.191, f"All {n:,} probabilities", color=MUTED, fontsize=13)
    fig.text(0.76, 0.14, "A late turn is still possible.", color=MUTED, fontsize=12)

    def draw(i):
        done = turned_at <= i
        lines.set_segments([np.c_[s[:min(i, t) + 1], p[:min(i, t) + 1]] for p, t in zip(paths, turned_at)])
        lines.set_color([(*matplotlib.colors.to_rgb(TURNED), 0.26) if d
                         else (*matplotlib.colors.to_rgb(NOISE), 0.55) for d in done])
        mean.set_data(s[:i+1], average[:i+1])
        clock.set_text(f"s = {s[i]:.2f}")
        active.set_width(going[i])
        average_label.set_text(f"{average[i]:.4f}")
        low.set_text(f"{100*(1-going[i]):.2f}%")
        high.set_text(f"{100*going[i]:.2f}%")
    return fig, draw, frames


SCENES = {"two-springs": (two_springs, 3), "fair-game": (fair_game, 3)}

if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for name in sys.argv[1:] or SCENES:
        scene, hold = SCENES[name]
        film(name, *scene(), hold)
        print("wrote", OUT / name)
