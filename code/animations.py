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
NOISE, QUIET, TURNED = "#1F4E8C", "#6B6B6B", "#C2560F"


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
    pipe.stdin.write(image * int(hold * FPS))
    pipe.stdin.close()
    if pipe.wait():
        sys.exit(f"ffmpeg failed on {name}")


def displacement(times, sigma, seed, dt):
    """Displacement on a compressed scale, and the exact zero crossings.

    Every swing is scaled to height 1 at its turning point. The noise makes
    log|x| vary by about sigma*sqrt(t), so later swings are drawn as a small
    power of |x|. Signs, crossings and turning points are not affected.
    """
    sign, logx, zeros, turns, peaks = spring.swing(0.5, 1.0, sigma, times, dt, seed)
    turns, peaks = np.r_[0, turns], np.r_[0, peaks]
    k = np.searchsorted(turns, times, side="right") - 1
    before_crossing = sign == (-1.0) ** k
    height = np.where(before_crossing, peaks[k], np.append(peaks[1:], np.inf)[k])
    power = 1 / np.maximum(1, sigma * np.sqrt(times) / 3)
    y = np.exp(power * np.minimum(logx - height, 0))
    last = np.isinf(height)  # a swing without a turning point approaches 1
    y[last] = np.exp(-power * np.logaddexp(0, peaks[k] - logx))[last]
    return sign * y, zeros


def two_springs(seconds=13, per_frame=4, seed=2):
    frames = seconds * FPS
    times = np.geomspace(1, 1e6, frames * per_frame)
    rows = [("No noise", QUIET, *displacement(times, 0.0, 0, 0.01)),
            ("Random friction, zero on average", NOISE, *displacement(times, 2.0, seed, 0.02))]

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    fig.text(0.045, 0.935, r"An aging spring:  $x''+\sigma\,\xi(t)\,x'+e^{-\sqrt{t}}\,x=0$", fontsize=21, va="center")
    clock = fig.text(0.60, 0.935, "", fontsize=17, va="center")
    coil_y = np.linspace(0, 1, 25)
    coil_x = np.r_[0, 0, 0.3 * (-1.0) ** np.arange(21), 0, 0]
    artists = []
    for row, (label, color, y, zeros) in enumerate(rows):
        bottom = 0.515 - 0.395 * row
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
        fig.text(0.925, bottom + 0.075, "zero crossings", color=color, fontsize=13.5, ha="center", va="center")
        artists.append((coil, mass, trace, head, ticks, note, count))
    ax.set_xlabel("Time $t$", fontsize=15)

    def draw(i):
        j = i * per_frame + per_frame - 1
        t = times[j]
        log_k = -np.sqrt(t) / np.log(10)
        clock.set_text(rf"$t=10^{{{np.log10(t):.1f}}}$      stiffness $10^{{{log_k:.{1 if log_k > -10 else 0}f}}}$")
        for (label, color, y, zeros), (coil, mass, trace, head, ticks, note, count) in zip(rows, artists):
            top, tip = 2.2, y[j] + 0.1
            coil.set_data(coil_x, top + (tip - top) * coil_y)
            coil.set_linewidth(0.9 + 3 * np.exp(-np.sqrt(t) / 4))
            mass.set_data([0], [y[j]])
            trace.set_data(times[:j + 1], y[:j + 1])
            head.set_data([t], [y[j]])
            passed = zeros[zeros <= t]
            shown = passed[passed >= 1]
            ticks.set_data(shown, 0 * shown)
            count.set_text(f"{len(passed)}")
            if color == QUIET and t > 1.6 * zeros[-1]:
                note.set_text(f"last crossing at $t={zeros[-1]:.0f}$")
            if color == NOISE and i == frames - 1:
                note.set_text("never stops")
    return fig, draw, frames


def fair_game(seconds=10, shown=100, n=100000, s_max=12.0, seed=1):
    frames = seconds * FPS
    chance = spring.fair_game(n, s_max, frames - 1, seed=seed)
    s = np.linspace(0, s_max, frames)
    going = (chance > 0).mean(0)
    average = chance.mean(0)
    paths = chance[:shown]
    turned_at = np.where((paths == 0).any(1), (paths == 0).argmax(1), frames)

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    fig.text(0.065, 0.945, r"Kick the noisy spring at time $t^*$ ($p=1$, $\sigma^2=2\varepsilon$). Does it ever turn back?",
             fontsize=20, va="center")
    fig.text(0.065, 0.885, "Each line is one spring's chance of never turning back, given its past. This is a fair game: the average cannot move.",
             fontsize=14, va="center", color="0.25")
    fig.text(0.98, 0.035, f"{shown} of {n:,} springs drawn", fontsize=11, ha="right", color="0.45")
    ax = fig.add_axes([0.065, 0.115, 0.70, 0.71], xlim=(0, s_max), ylim=(-0.015, 1.015))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=14)
    ax.set_xlabel(r"Time since the kick, in units of $1/\varepsilon$", fontsize=15)
    ax.set_ylabel("Chance of never turning back", fontsize=15)
    lines = LineCollection([], linewidths=1.1)
    ax.add_collection(lines)
    mean, = ax.plot([], [], color="black", lw=4, solid_capstyle="round", zorder=5)
    mean_text = ax.text(s_max, 0.40, "", fontsize=15, ha="right", va="bottom", zorder=6,
                        bbox=dict(fc="white", ec="none", alpha=0.85, pad=2))
    bar = fig.add_axes([0.815, 0.115, 0.075, 0.71], xlim=(0, 1), ylim=(-0.015, 1.015))
    bar.axis("off")
    low = bar.bar(0.5, 1, 1, color=TURNED)[0]
    high = bar.bar(0.5, 1, 1, color=NOISE)[0]
    low_text = fig.text(0.90, 0.3, "", color=TURNED, fontsize=15, va="center", linespacing=1.3)
    high_text = fig.text(0.90, 0.7, "", color=NOISE, fontsize=15, va="center", linespacing=1.3)

    def draw(i):
        done = turned_at <= i
        lines.set_segments([np.c_[s[:min(i, t) + 1], p[:min(i, t) + 1]] for p, t in zip(paths, turned_at)])
        lines.set_color([(*matplotlib.colors.to_rgb(TURNED), 0.22) if d
                         else (*matplotlib.colors.to_rgb(NOISE), 0.55) for d in done])
        mean.set_data(s[:i + 1], average[:i + 1])
        mean_text.set_text(rf"average of all springs: {average[i]:.2f}" + (r" $=1/e$" if i == frames - 1 else ""))
        back = 1 - going[i]
        low.set_height(back)
        high.set_y(back)
        high.set_height(going[i])
        y0, h = 0.115 + 0.71 * 0.015, 0.71 * 0.97
        low_text.set_position((0.90, y0 + h * max(back / 2, 0.04)))
        high_text.set_position((0.90, y0 + h * (1 - going[i] / 2)))
        low_text.set_text(f"turned back\n{100 * back:.0f} %")
        high_text.set_text(("never\n" if i == frames - 1 else "still going\n") + f"{100 * going[i]:.0f} %")
    return fig, draw, frames


SCENES = {"two-springs": (two_springs, 3), "fair-game": (fair_game, 3)}

if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for name in sys.argv[1:] or SCENES:
        scene, hold = SCENES[name]
        film(name, *scene(), hold)
        print("wrote", OUT / name)
