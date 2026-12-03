#!/usr/bin/env python3
"""Draw the sweep of the scenario runs, and a movie of one of its runs.

    plot_scenario_runs.py SWEEP [--movie NAME] [--figures DIR] [--mp4 FILE]

SWEEP is the --out directory of tools/run_scenarios.py for sweep.csv,
after run and gather (README.md, How to run). Writes, in --figures
(default Docs/sphinx_doc/figures):

- scenario_runs.png: (a) the water level at breaker_1, the lowest pad,
  over time in the four 100-year runs, one per river peak; (b) the time
  each asset stood above its critical level in the same runs, up to the
  end of the 3 h run, where the flooded ones are still above it
  (assets.csv); (c) the highest
  water over each critical level, per river peak: the median of the two
  storms, and their range (spread_assets.csv).
- scenario_runs_movie.gif: the depth over the site in run NAME (default
  peak2_6_ari100, the river 0.3 m over the wall), one frame per plotfile
  (the sweep is run with flume.plot_int = 400), beside the water level at
  breaker_1. With --mp4, the same frames as an MP4 file (needs ffmpeg).

Needs matplotlib, pillow for the GIF, and Tests/check_plotfile.py.
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in the source tree
import matplotlib
matplotlib.use("Agg")
import matplotlib.lines  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "Substation"))
import check_plotfile as cp  # noqa: E402
import prepare_substation as site  # noqa: E402
from prepare_scenario_runs import FLOOD_MARGIN, PEAKS  # noqa: E402

# Categorical slots 1 to 4, one per river peak, in the order of PEAKS.
COLORS = ("#257de0", "#f47230", "#00b894", "#f2a600")
SHORT = {"transformer_1": "T1", "transformer_2": "T2", "transformer_3": "T3",
         "breaker_1": "B1", "breaker_2": "B2", "door": "door"}
LOWEST = "breaker_1"
INK, GRID = "#333333", "#dddddd"


def run_name(peak, ari):
    return f"peak{peak:g}".replace(".", "_") + f"_ari{ari}"


def gauge(folder, name):
    rows = [ln.split() for ln in (folder / f"gauge_{name}.txt").read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]
    return np.array([float(r[1]) for r in rows]), np.array([float(r[3]) for r in rows])


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def summary(sweep, out):
    assets = read(sweep / "assets.csv")
    spread = read(sweep / "spread_assets.csv")
    names = [n for n, _, _ in site.critical_levels()]
    level = {n: lv + FLOOD_MARGIN for n, _, lv in site.critical_levels()}
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.0))
    fig.subplots_adjust(wspace=0.32, left=0.05, right=0.99, bottom=0.14, top=0.78)

    a = ax[0]
    for peak, c in zip(PEAKS, COLORS):
        t, eta = gauge(sweep / run_name(peak, 100), LOWEST)
        a.plot(t / 3600, eta, color=c, lw=2, label=f"river {peak:g} m")
    a.axhline(level[LOWEST], color=INK, lw=1, ls="--")
    a.text(0.05, level[LOWEST] + 0.03, f"top of the pad + {FLOOD_MARGIN:g} m", fontsize=7,
           color=INK)
    a.set_xlabel("time (h)")
    a.set_ylabel("surface elevation (m)")
    a.set_xlim(0, 3)
    a.text(1.6, level[LOWEST] + 0.10,
           "1.7 and 2.2 m: under the wall crest,\nthe two lines lie on each other",
           fontsize=7, color=INK)
    a.set_title(f"(a) Water level at {LOWEST}, the lowest pad\n100-year 1-hour storm",
                fontsize=9)
    style(a)

    a = ax[1]
    w = 0.2
    for k, (peak, c) in enumerate(zip(PEAKS, COLORS)):
        rows = {r["asset"]: r for r in assets if r["scenario"] == run_name(peak, 100)}
        hours = [float(rows[n]["time_above"]) / 3600 for n in names]
        x = np.arange(len(names)) + (k - 1.5) * w
        a.bar(x, hours, w * 0.9, color=c)
        for xi, hi in zip(x, hours):
            if hi == 0.0:
                a.text(xi, 0.03, "0", ha="center", fontsize=6, color=INK)
    a.set_xticks(range(len(names)))
    a.set_xticklabels([SHORT[n] for n in names])
    a.set_ylabel("time above the critical level (h)")
    a.set_title("(b) Time above the critical level by the end of\nthe 3 h run, "
                "100-year storm (assets.csv)", fontsize=9)
    style(a)

    a = ax[2]
    for k, (peak, c) in enumerate(zip(PEAKS, COLORS)):
        rows = {r["asset"]: r for r in spread if r["group"] == f"peak{peak:g}"}
        x = np.arange(len(names)) + (k - 1.5) * w
        med = np.array([float(rows[n]["max_over_level_median"]) for n in names])
        lo = np.array([float(rows[n]["max_over_level_min"]) for n in names])
        hi = np.array([float(rows[n]["max_over_level_max"]) for n in names])
        a.errorbar(x, med, yerr=[med - lo, hi - med], fmt="o", ms=5, color=c, lw=1.5,
                   capsize=2)
    a.axhline(0, color=INK, lw=1)
    a.set_xticks(range(len(names)))
    a.set_xticklabels([SHORT[n] for n in names])
    a.set_ylabel("highest water over the critical level (m)")
    a.set_title("(c) Median and range over the 10- and 100-year\nstorms (spread_assets.csv)",
                fontsize=9)
    style(a)
    handles = [matplotlib.lines.Line2D([], [], color=c, lw=6) for c in COLORS]
    fig.legend(handles, [f"river peak {p:g} m" for p in PEAKS], loc="upper center", ncol=4,
               frameon=False, fontsize=8, title=f"wall crest {site.WALL_CREST:g} m",
               title_fontsize=8)
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print(f"plot_scenario_runs: {out}")


def depth_frames(folder):
    """(time, depth on the grid as rows of y) of each plotfile of a run."""
    frames = []
    # plt<step> only: not the plt<step>.old.<n> that AMReX leaves when a run
    # writes over an earlier one
    plts = [d for d in folder.iterdir() if d.is_dir() and re.fullmatch(r"plt\d{5,}", d.name)]
    for p in sorted(plts, key=lambda d: int(d.name[3:])):
        head = cp.read_header(p / "Header")
        k = head["vars"].index("depth")
        _, fabs = cp.read_cell_h(p / "Level_0" / "Cell_H")
        cells, _ = cp.read_cell_data(p / "Level_0", fabs)
        nx = head["domain_hi"][0] - head["domain_lo"][0] + 1
        ny = head["domain_hi"][1] - head["domain_lo"][1] + 1
        h = np.zeros((ny, nx))
        for (i, j), v in cells.items():
            h[j, i] = v[k]
        frames.append((head["time"], h))
    if len(frames) < 2:
        sys.exit(f"{folder}: {len(frames)} plotfiles; run the sweep with flume.plot_int = 400")
    return frames


def movie(sweep, name, gif, mp4):
    folder = sweep / name
    if not folder.is_dir():
        sys.exit(f"--movie {name}: no folder {folder}")
    frames = depth_frames(folder)
    t_g, eta = gauge(folder, LOWEST)
    level = next(lv for n, _, lv in site.critical_levels() if n == LOWEST) + FLOOD_MARGIN
    blues = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blues", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
    blues.set_under("#f2efe9")              # dry: below 1 cm
    blues.set_bad("#9c9c9c")                # the control house
    house = np.array([[site.building((i + 0.5) * 4.0, (j + 0.5) * 4.0)
                       for i in range(frames[0][1].shape[1])]
                      for j in range(frames[0][1].shape[0])])
    vmax = 2.0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pngs = []
        for n, (t, h) in enumerate(frames):
            fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.6),
                                   gridspec_kw={"width_ratios": [1.45, 1]})
            fig.subplots_adjust(left=0.06, right=0.98, bottom=0.15, top=0.85, wspace=0.28)
            a = ax[0]
            im = a.imshow(np.ma.masked_where(house, h), origin="lower", cmap=blues,
                          vmin=0.01, vmax=vmax, extent=(0, site.LX, 0, site.LY))
            x0, x1, y0, y1 = site.YARD
            a.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=INK, lw=1.8))
            for _, (bx0, bx1, by0, by1), _ in site.PADS:
                a.add_patch(Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fill=False, ec=INK,
                                      lw=0.6))
            gx, gy = next(p for nm, p, _ in site.critical_levels() if nm == LOWEST)
            a.plot(gx, gy, marker="^", color=INK, ms=5)
            a.set_xlabel("x (m)", fontsize=8)
            a.set_ylabel("y (m)", fontsize=8)
            a.tick_params(labelsize=7)
            a.set_title(f"Depth (m), t = {t / 3600:4.2f} h; river on the side y = 0",
                        fontsize=9)
            cb = fig.colorbar(im, ax=a, fraction=0.035, extend="both")
            cb.ax.tick_params(labelsize=7)
            a = ax[1]
            a.plot(t_g / 3600, eta, color="#c9c9c9", lw=1.5)
            done = t_g <= t
            a.plot(t_g[done] / 3600, eta[done], color=COLORS[0], lw=2)
            a.axhline(level, color=INK, lw=1, ls="--")
            a.text(0.05, level + 0.03, f"top of the pad + {FLOOD_MARGIN:g} m", fontsize=7,
                   color=INK)
            a.set_xlim(0, 3)
            a.set_ylim(min(eta) - 0.05, max(eta) + 0.15)
            a.set_xlabel("time (h)", fontsize=8)
            a.set_ylabel("surface elevation (m)", fontsize=8)
            a.tick_params(labelsize=7)
            a.set_title(f"Water level at {LOWEST} (triangle)", fontsize=9)
            style(a)
            fig.suptitle(f"Scenario {name}", fontsize=9, y=0.98)
            png = tmp / f"f{n:04d}.png"
            fig.savefig(png, dpi=80)
            plt.close(fig)
            pngs.append(png)
        from PIL import Image
        imgs = [Image.open(p).convert("P", palette=Image.ADAPTIVE, colors=64) for p in pngs]
        imgs[0].save(gif, save_all=True, append_images=imgs[1:], duration=120, loop=0,
                     optimize=True)
        print(f"plot_scenario_runs: {gif} ({len(imgs)} frames)")
        if mp4 is not None:
            ffmpeg = shutil.which("ffmpeg")
            if ffmpeg is None:
                sys.exit("--mp4: ffmpeg not found")
            subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-framerate", "8", "-i",
                            str(tmp / "f%04d.png"), "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
                            "-pix_fmt", "yuv420p", "-c:v", "libx264", str(mp4)], check=True)
            print(f"plot_scenario_runs: {mp4}")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("sweep", type=Path)
    p.add_argument("--movie", default=run_name(2.6, 100))
    p.add_argument("--figures", type=Path,
                   default=HERE.parent.parent / "Docs" / "sphinx_doc" / "figures")
    p.add_argument("--mp4", type=Path)
    a = p.parse_args()
    for f in ("assets.csv", "spread_assets.csv"):
        if not (a.sweep / f).is_file():
            sys.exit(f"{a.sweep}: no {f}; run tools/run_scenarios.py gather first")
    summary(a.sweep, a.figures / "scenario_runs.png")
    movie(a.sweep, a.movie, a.figures / "scenario_runs_movie.gif", a.mp4)


if __name__ == "__main__":
    main()
