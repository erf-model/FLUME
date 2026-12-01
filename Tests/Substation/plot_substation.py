#!/usr/bin/env python3
"""Draw the substation and its floods: Docs/sphinx_doc/figures/substation.png.

    plot_substation.py SETUP BASELINE WALLED NO_PUMP GATE_OPEN OVERTOPPED [OUT.png]

SETUP is the directory prepare_substation.py wrote; the other five are the
directories of the five runs (the substation_* tests leave them in
Tests/run of the build). Top left: the bed of the site, the wall, the
pads, the control house, the pump and the outfall, and the gauges. Top
right: the river levels and the rain. Bottom left: the water level at the
lowest pad (breaker_1) in each run, against the top of the pad. Bottom
right: how long each asset stood flooded (0.01 m or more above its
critical level) in each run. Needs matplotlib and Tests/check_plotfile.py.
"""
import os
import sys

sys.dont_write_bytecode = True  # no __pycache__ in the source tree
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_substation as chk  # noqa: E402
import prepare_substation as site  # noqa: E402

SHORT = {"transformer_1": "T1", "transformer_2": "T2", "transformer_3": "T3",
         "breaker_1": "B1", "breaker_2": "B2", "door": "door"}
RUNS = (("baseline", "tab:gray"), ("walled", "tab:blue"), ("no pump", "tab:cyan"),
        ("gate open", "tab:orange"), ("overtopped", "tab:red"))


def series(path):
    rows = [ln.split() for ln in Path(path).read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]
    return [float(r[0]) for r in rows], [float(r[1]) for r in rows]


def in_run(d, fn):
    here = Path.cwd()
    try:
        os.chdir(d)
        return fn()
    finally:
        os.chdir(here)


def box(ax, b, **kw):
    x0, x1, y0, y1 = b
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, **kw))


def plan(ax, dx=2.0):
    nx, ny = round(site.LX / dx), round(site.LY / dx)
    g = [[site.bed((i + 0.5) * dx, (j + 0.5) * dx) for i in range(nx)] for j in range(ny)]
    for j in range(ny):
        for i in range(nx):
            if site.building((i + 0.5) * dx, (j + 0.5) * dx):
                g[j][i] = float("nan")
    im = ax.imshow(g, origin="lower", extent=(0, site.LX, 0, site.LY), cmap="terrain",
                   vmin=-0.5, vmax=2.5)
    ax.set_facecolor("#555555")
    box(ax, site.YARD, edgecolor="black", lw=2.0)
    for _, b, _ in site.PADS:
        box(ax, b, edgecolor="black", lw=0.6)
    ax.plot(*zip(site.CULVERT_END1, site.CULVERT_END2), color="red", lw=1.5)
    ax.annotate("", site.PUMP_OUTLET, site.PUMP_INTAKE,
                arrowprops=dict(arrowstyle="->", color="purple", lw=1.2))
    for name, (x, y), _ in site.critical_levels():
        ax.plot(x, y, "k^", ms=4)
        ax.annotate(SHORT[name], (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6)
    for name, (x, y) in site.OUTSIDE:
        ax.plot(x, y, "kv", ms=3)
    ax.text(150, 8, "river level (stage)", ha="center", fontsize=7)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title("Bed (m); wall (thick), pads (T, B), house (grey),\n"
                 "outfall (red), pump (purple), gauges", fontsize=8)
    plt.colorbar(im, ax=ax, fraction=0.03)


def flooded_time(log, name, level):
    return sum(log.t[k + 1] - log.t[k] for k in range(log.n - 1)
               if log.eta[name][k + 1] - level >= chk.FLOOD_MARGIN)


def main():
    if len(sys.argv) not in (7, 8):
        sys.exit(__doc__)
    setup = Path(sys.argv[1])
    dirs = [Path(d) for d in sys.argv[2:7]]
    out = Path(sys.argv[7]) if len(sys.argv) == 8 else (
        HERE.parent.parent / "Docs" / "sphinx_doc" / "figures" / "substation.png")
    logs = [in_run(d, chk.Log) for d in dirs]

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    fig.subplots_adjust(wspace=0.35, hspace=0.35)
    plan(ax[0, 0])

    a = ax[0, 1]
    for f, lab, st in (("stage_design.txt", "design flood", "-"),
                       ("stage_extreme.txt", "extreme flood", "--")):
        t, z = series(setup / f)
        t, z = t + [chk.END_TIME], z + [z[-1]]      # the last level holds to the end
        a.plot([v / 3600 for v in t], z, st, color="navy", label=lab)
    a.set_xlim(0, chk.END_TIME / 3600)
    a.axhline(site.WALL_CREST, color="black", lw=0.8, ls=":", label="wall crest")
    a.set_xlabel("time (h)")
    a.set_ylabel("river level (m)")
    a.set_ylim(0, 3.0)
    a.legend(fontsize=7, loc="upper right")
    r = a.twinx()
    t, q = series(setup / "rain.txt")
    r.fill_between([v / 3600 for v in t], q, color="grey", alpha=0.3)
    r.set_ylim(0, 90)
    r.set_ylabel("rain (mm/h)", fontsize=8)
    a.set_title("River and rain", fontsize=8)

    a = ax[1, 0]
    name, _, level = next(c for c in site.critical_levels() if c[0] == "breaker_1")
    for (lab, c), log in zip(RUNS, logs):
        a.plot([v / 3600 for v in log.t], log.eta[name], color=c, lw=1, label=lab)
    a.axhline(level, color="black", lw=0.8, ls="--", label="top of the pad")
    a.set_ylim(1.2, 2.8)
    a.set_xlabel("time (h)")
    a.set_ylabel("surface elevation (m)")
    a.legend(fontsize=7, loc="upper right")
    a.set_title(f"Water level at {name}, the lowest pad", fontsize=8)

    a = ax[1, 1]
    assets = site.critical_levels()
    w = 0.16
    for r_, ((lab, c), log) in enumerate(zip(RUNS, logs)):
        hours = [flooded_time(log, n, lv) / 3600 for n, _, lv in assets]
        a.bar([k + (r_ - 2) * w for k in range(len(assets))], hours, w, color=c, label=lab)
    a.set_xticks(range(len(assets)))
    a.set_xticklabels([SHORT[n] for n, _, _ in assets], fontsize=7)
    a.set_ylabel("time flooded (h)")
    a.set_ylim(0, 2.9)
    a.legend(fontsize=7)
    a.set_title("Time each asset stood 0.01 m or more over its level\n"
                "(0 for walled and no pump)", fontsize=8)

    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
