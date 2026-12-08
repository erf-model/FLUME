#!/usr/bin/env python3
"""Draw the figure of the burned-catchment case from its four runs.

    plot_burn_scar.py --runs UNBURNED LOW HALF HIGH [--out FILE]

Each argument is the directory of a run on cells of 5 m (the CTests
burn_scar_unburned, burn_scar_low, burn_scar_half and burn_scar_high, in
<build>/Tests/run/). Draws three panels: the highest depth of the high
run on the bed, with the road, the culvert and the gauges; the rain over
the outflow through the southern side of each run (mean over 60 s, as
check_burn_scar.py); and the time each asset stood above its critical
level in each run. Writes FILE (default
Docs/sphinx_doc/figures/burn_scar.png). Needs numpy and matplotlib.
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import check_burn_scar as chk  # noqa: E402
import check_plotfile as cp  # noqa: E402
import prepare_burn_scar as case  # noqa: E402

RUNS = ("unburned", "low", "half burned", "high")
# One blue, light to dark, in the order of the runs (validated as an
# ordinal ramp on white).
COLOURS = ("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
ASSETS = (("road", "road overtopped"), ("pad", "pad flooded"), ("pole", "pole flooded"))


def hydrograph(d):
    eps, log = chk.read_log(Path(d) / "water_balance.txt")
    t = np.array(log["time"])
    v = np.array(log["out_outlet"])
    tt = np.arange(chk.WINDOW, t[-1], 10.0)
    q = (np.interp(tt, t, v) - np.interp(tt - chk.WINDOW, t, v)) / chk.WINDOW
    return tt - 0.5 * chk.WINDOW, q


def assets(d):
    a = chk.read_assets(Path(d) / "asset_levels.txt")
    return {n: a[n]["time_above"] for n, _ in ASSETS}


def max_depth(d):
    plt_dir = sorted(p for p in Path(d).glob("plt*") if (p / "Header").is_file())[-1]
    names = cp.read_header(plt_dir / "Header")["vars"]
    h, cells, _ = cp.read_plotfile(plt_dir, names)
    nx, ny = h["domain_hi"][0] + 1, h["domain_hi"][1] + 1
    md = np.zeros((ny, nx))
    bed = np.zeros((ny, nx))
    km, kb = names.index("max_depth"), names.index("bed_elevation")
    for (i, j), v in cells.items():
        md[j, i] = v[km]
        bed[j, i] = v[kb]
    return md, bed


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.yaxis.label.set_color(INK2)
    ax.xaxis.label.set_color(INK2)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--runs", nargs=4, type=Path, required=True)
    p.add_argument("--out", type=Path,
                   default=HERE.parent.parent / "Docs" / "sphinx_doc" / "figures" / "burn_scar.png")
    a = p.parse_args()

    fig = plt.figure(figsize=(11.0, 6.2), dpi=150)
    gs = fig.add_gridspec(2, 3, width_ratios=[0.9, 1.6, 1.2], height_ratios=[1, 3.2],
                          wspace=0.45, hspace=0.12, left=0.05, right=0.98, top=0.9, bottom=0.1)

    # (a) map
    ax = fig.add_subplot(gs[:, 0])
    md, bed = max_depth(a.runs[3])
    x = (np.arange(md.shape[1]) + 0.5) * 5.0
    y = (np.arange(md.shape[0]) + 0.5) * 5.0
    ax.contour(x, y, bed, levels=np.arange(0, 100, 5), colors=GRID, linewidths=0.6)
    shown = np.ma.masked_less(md, 0.01)
    im = ax.pcolormesh(np.arange(md.shape[1] + 1) * 5.0, np.arange(md.shape[0] + 1) * 5.0, shown,
                       cmap="Blues", vmin=0.0, vmax=1.0, shading="flat")
    ax.axhspan(case.ROAD[0], case.ROAD[1], xmin=0.43, xmax=0.57, color="#9c9c9c", lw=0)
    for name, (gx, gy) in case.GAUGES:
        if name == "upstream":
            continue
        ax.plot(gx, gy, "o", ms=4, mfc="white", mec=INK, mew=1.0)
        ax.annotate(name, (gx, gy), xytext=(14, 0), textcoords="offset points", fontsize=8,
                    color=INK, va="center")
    ax.set_xlim(60, 240)
    ax.set_ylim(0, 600)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    style(ax)
    cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03, extend="max")
    cb.set_label("highest depth, high (m)", color=INK2, fontsize=8)
    cb.ax.tick_params(colors=INK2, labelsize=7)
    cb.outline.set_edgecolor(AXIS)
    ax.set_title("(a) catchment, road and gauges", fontsize=9, color=INK, loc="left")

    # (b) rain and hydrographs
    axr = fig.add_subplot(gs[0, 1])
    t_r = [t for t, _ in case.RAIN] + [7200.0]
    r = [v for _, v in case.RAIN] + [0.0]
    axr.step(np.array(t_r) / 60.0, r, where="post", color="#9c9c9c", lw=1.5)
    axr.fill_between(np.array(t_r) / 60.0, r, step="post", color=GRID)
    axr.set_ylabel("rain\n(mm/h)", fontsize=8)
    axr.set_xlim(0, 120)
    axr.set_ylim(0, 70)
    plt.setp(axr.get_xticklabels(), visible=False)
    style(axr)
    axr.set_title("(b) the same storm on the four catchments", fontsize=9, color=INK, loc="left")
    axq = fig.add_subplot(gs[1, 1], sharex=axr)
    for d, name, c in zip(a.runs, RUNS, COLOURS):
        t, q = hydrograph(d)
        axq.plot(t / 60.0, q, color=c, lw=2.0, label=name)
        k = int(np.argmax(q))
        axq.annotate(f"{q[k]:.2f}", (t[k] / 60.0, q[k]), xytext=(4, 3), textcoords="offset points",
                     fontsize=7.5, color=INK2)
    axq.set_xlabel("time (min)")
    axq.set_ylabel("outflow through the southern side (m$^3$/s)", fontsize=8)
    axq.set_ylim(0, 1.25)
    axq.grid(axis="y", color=GRID, lw=0.6)
    axq.set_axisbelow(True)
    style(axq)
    leg = axq.legend(frameon=False, fontsize=8, loc="upper right")
    for txt in leg.get_texts():
        txt.set_color(INK)

    # (c) time above the critical levels
    axa = fig.add_subplot(gs[:, 2])
    vals = [assets(d) for d in a.runs]
    h = 0.18
    for k, (name, c) in enumerate(zip(RUNS, COLOURS)):
        ys = np.arange(len(ASSETS)) + (k - 1.5) * (h + 0.02)
        w = [vals[k][n] / 60.0 for n, _ in ASSETS]
        axa.barh(ys, w, height=h, color=c, label=name, edgecolor="white", linewidth=1.0)
        for yy, ww in zip(ys, w):
            axa.text(ww + 0.6, yy, f"{ww:.0f}" if ww > 0 else "0", va="center", fontsize=7, color=INK2)
    axa.set_yticks(np.arange(len(ASSETS)))
    axa.set_yticklabels([label for _, label in ASSETS], fontsize=8, color=INK)
    axa.invert_yaxis()
    axa.set_xlabel("time above the critical level (min)")
    axa.set_xlim(0, 40)
    axa.grid(axis="x", color=GRID, lw=0.6)
    axa.set_axisbelow(True)
    style(axa)
    axa.set_title("(c) time each asset stands flooded", fontsize=9, color=INK, loc="left")

    fig.suptitle("Synthetic burned catchment: one storm, four burn states (clear water only)",
                 fontsize=10.5, color=INK, x=0.05, ha="left")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out)
    print(f"plot_burn_scar: wrote {a.out}")


if __name__ == "__main__":
    main()
