#!/usr/bin/env python3
"""Plot the burn grid tools/prepare_burn.py --source flare wrote from a FLARE run.

    plot_flare_burn.py TOOLS INITIAL FINAL BURN_DIR OUT.png T1 T2 T3

INITIAL and FINAL are the fire plotfiles given to the tool, BURN_DIR its
--out (burn_severity.asc and burn.txt), T1 T2 T3 its --thresholds. Three
panels: the fraction consumed f = 1 - w_end/w_0 on the fire grid; f of each
burned fire cell against the time since the front reached it (from
fire_arrival_time), with 1 - exp(-age/tau) for the median tau; the classes on
FLUME's grid. Not a CTest: the figure of Docs/sphinx_doc/Preprocessing.rst
(Burn severity from an observed map or a FLARE run) was made with it from a
FLARE run (Tests/BurnPrep/README.md).
"""
import sys
from pathlib import Path

import numpy as np


def main():
    tools, first, last, burn, png = (Path(a) for a in sys.argv[1:6])
    t = [float(v) for v in sys.argv[6:9]]
    sys.path.insert(0, str(tools))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from flume_prep import plotfile
    from flume_prep.grid import read_asc

    h0, a = plotfile.read(first, "FLARE fire")
    h1, b = plotfile.read(last, "FLARE fire")
    w0, w1, arr = a["fire_fuel_load"], b["fire_fuel_load"], b["fire_arrival_time"]
    f = np.where(w0 > 0.0, 1.0 - w1 / np.where(w0 > 0.0, w0, 1.0), 0.0)
    (x0, y0), (x1, y1) = h1["prob_lo"][:2], h1["prob_hi"][:2]
    rep = dict(ln.split(" ", 1) for ln in (burn / "burn.txt").read_text().splitlines())
    ox, oy = (float(v) for v in rep["offset"].split())
    g, cls = read_asc(burn / "burn_severity.asc")
    cls = cls.astype(int)

    ink, muted, grid_ink = "#1f2328", "#59636e", "#d0d7de"
    blues = ["#84b9f3", "#257de0", "#0f4a96"]          # classes 1 to 3 (ordinal ramp)
    plt.rcParams.update({"font.size": 9, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": grid_ink, "xtick.color": muted,
                         "ytick.color": muted})
    fig, ax = plt.subplots(1, 3, figsize=(13.0, 4.2), constrained_layout=True)

    burned = arr >= 0.0
    jj, ii = np.nonzero(burned)
    dx, dy = (x1 - x0) / f.shape[1], (y1 - y0) / f.shape[0]
    pad = 10.0
    box = (x0 + ii.min() * dx - pad, x0 + (ii.max() + 1) * dx + pad,
           y0 + jj.min() * dy - pad, y0 + (jj.max() + 1) * dy + pad)

    im = ax[0].imshow(f, origin="lower", extent=(x0, x1, y0, y1), cmap="Blues",
                      vmin=0.0, vmax=1.0, interpolation="nearest")
    ax[0].set_xlim(box[:2]); ax[0].set_ylim(box[2:])
    ax[0].set_title(f"Fraction consumed, fire cells {dx:g} m", loc="left")
    ax[0].set_xlabel("x in FLARE (m)"); ax[0].set_ylabel("y in FLARE (m)")
    fig.colorbar(im, ax=ax[0], shrink=0.85, label="f = 1 - w_end / w_0")

    age = h1["time"] - arr[burned]
    fb = f[burned]
    ok = (fb > 0.0) & (fb < 1.0) & (age > 0.0)
    tau = float(np.median(age[ok] / -np.log1p(-fb[ok])))
    ax[1].scatter(age, fb, s=9, color="#257de0", edgecolors="white", linewidths=0.4,
                  label="burned fire cells", zorder=3)
    s = np.linspace(0.0, age.max(), 200)
    ax[1].plot(s, 1.0 - np.exp(-s / tau), color=ink, lw=1.5,
               label=f"1 - exp(-age / {tau:.2f} s)", zorder=2)
    for v in t:
        ax[1].axhline(v, color=muted, lw=0.8, ls="--", zorder=1)
        ax[1].text(0.97 * age.max(), v - 0.015, f"T = {v:g}", va="top", ha="right",
                   color=muted, fontsize=8)
    ax[1].set_xlabel("time since the front reached the cell (s)")
    ax[1].set_ylabel("fraction consumed f")
    ax[1].set_title(f"f against time since arrival (FLARE at {h1['time']:g} s)", loc="left")
    ax[1].legend(frameon=False, loc="lower right")
    ax[1].grid(color=grid_ink, lw=0.6); ax[1].set_axisbelow(True)
    for side in ("top", "right"):
        ax[1].spines[side].set_visible(False)

    cmap = ListedColormap(["#f0f2f4", *blues])
    gx0, gy0 = g["xllcorner"] - ox, g["yllcorner"] - oy        # back in FLARE's frame
    gx1, gy1 = gx0 + g["ncols"] * g["cellsize"], gy0 + g["nrows"] * g["cellsize"]
    ax[2].imshow(cls, origin="upper", extent=(gx0, gx1, gy0, gy1), cmap=cmap,
                 norm=BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], 4), interpolation="nearest")
    ax[2].set_xlim(box[:2]); ax[2].set_ylim(box[2:])
    ax[2].set_title(f"Classes on FLUME's grid, cells {g['cellsize']:g} m", loc="left")
    ax[2].set_xlabel("x in FLARE (m)")
    names = ["0 unburned", "1 low", "2 moderate", "3 high"]
    count = np.bincount(cls.ravel(), minlength=4)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, ec=grid_ink)
               for c in ["#f0f2f4", *blues]]
    ax[2].legend(handles, [f"{n} ({k} cells)" for n, k in zip(names, count)], frameon=False,
                 loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8)
    fig.savefig(png, dpi=150)
    print(f"tau {tau:.3f} s; classes {count.tolist()}; wrote {png}")


if __name__ == "__main__":
    main()
