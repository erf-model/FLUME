#!/usr/bin/env python3
"""Draw the tide-and-rain town and its floods: Docs/sphinx_doc/figures/tide_rain.png.

    plot_tide_rain.py SETUP TIDE_ONLY RAIN_ONLY COMPOUND NO_GATES [OUT.png]

SETUP is the directory prepare_tide_rain.py wrote; the other four are the
directories of the four runs (the tide_rain_* tests leave them in
Tests/run of the build). Top left: the bed, the buildings, the outfalls and
the gauges. Top middle: the sea level of the king tide and of mean sea, the
creek at creek_low in the compound run, and the rain. Top right: the depth
at the lowland gauge in the runs with rain. Bottom: the largest depth over
each run with rain (max_depth), with the tide alone written in the title.
Needs matplotlib and Tests/check_plotfile.py.
"""
import os
import sys

sys.dont_write_bytecode = True  # no __pycache__ in the source tree
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_tide_rain as chk  # noqa: E402
import prepare_tide_rain as town  # noqa: E402

GAUGES = {"lowland": (275, 365), "lowland_up": (355, 445), "creek_mouth": (55, 405),
          "creek_low": (255, 405), "creek_up": (705, 405), "upland": (595, 245)}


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


def grid(maps, dx, k):
    nx, ny = round(town.LX / dx), round(town.LY / dx)
    g = [[float("nan")] * nx for _ in range(ny)]
    for (i, j), v in maps.items():
        g[j][i] = v[k]
    return g


def blank_buildings(g, dx):
    for j, row in enumerate(g):
        for i in range(len(row)):
            if town.building((i + 0.5) * dx, (j + 0.5) * dx):
                row[i] = float("nan")
    return g


def plan(ax, maps, dx):
    g = blank_buildings(grid(maps, dx, 0), dx)
    im = ax.imshow(g, origin="lower", extent=(0, town.LX, 0, town.LY), cmap="terrain",
                   vmin=-2.0, vmax=12.0)
    ax.set_facecolor("#555555")
    for x in town.OUTFALL_X:
        for s in (-1, 1):
            ax.plot([x, x], [town.CREEK_Y + s * 25, town.CREEK_Y + s * 5], color="red", lw=1.5)
    for name, (x, y) in GAUGES.items():
        ax.plot(x, y, "k^", ms=4)
        ax.annotate(name, (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6)
    ax.text(30, 740, "sea", rotation=90, fontsize=8, color="white")
    ax.annotate("creek inflow", (990, 400), xytext=(820, 520), fontsize=7,
                arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_title("Bed (m), buildings (grey), outfalls (red)", fontsize=8)
    plt.colorbar(im, ax=ax, fraction=0.035)


def depth_map(ax, maps, dx, title, cmap):
    g = blank_buildings(grid(maps, dx, 1), dx)
    g = [[(v if v >= chk.KERB else float("nan")) for v in row] for row in g]
    bed = blank_buildings(grid(maps, dx, 0), dx)
    ax.imshow(bed, origin="lower", extent=(0, town.LX, 0, town.LY), cmap="Greys",
              vmin=-6.0, vmax=14.0)
    im = ax.imshow(g, origin="lower", extent=(0, town.LX, 0, town.LY), cmap=cmap,
                   vmin=chk.KERB, vmax=1.0)
    ax.set_facecolor("#555555")
    ax.set_xlim(0, 600)
    ax.set_title(title, fontsize=8)
    return im


def main():
    if len(sys.argv) not in (6, 7):
        sys.exit(__doc__)
    setup, tide_only, rain_only, compound, no_gates = map(Path, sys.argv[1:6])
    out = Path(sys.argv[6]) if len(sys.argv) == 7 else (
        HERE.parent.parent / "Docs" / "sphinx_doc" / "figures" / "tide_rain.png")

    def load(d):
        maps, dx = in_run(d, chk.read_maps)
        low = chk.lowland_cells(maps, dx)
        return maps, dx, chk.flooded_area(low, dx)

    runs = {k: load(d) for k, d in (("tide only", tide_only), ("rain only", rain_only),
                                    ("compound", compound), ("no gates", no_gates))}

    fig, ax = plt.subplots(2, 3, figsize=(14, 7.6))
    fig.subplots_adjust(wspace=0.5, hspace=0.3)
    maps, dx, _ = runs["compound"]
    plan(ax[0, 0], maps, dx)

    a = ax[0, 1]
    for f, lab, st in (("tide_high.txt", "king tide (sea)", "-"), ("tide_mean.txt", "mean sea", ":")):
        t, z = series(setup / f)
        a.plot([v / 3600 for v in t], z, st, color="navy", label=lab)
    cr = in_run(compound, lambda: chk.gauge("creek_low"))
    a.plot([v[0] / 3600 for v in cr], [v[2] for v in cr], color="teal", lw=1,
           label="creek_low, compound")
    a.axhline(town.PIT, color="red", lw=0.8, ls="--", label="pit floor")
    a.set_xlabel("time (h)")
    a.set_ylabel("level (m)")
    a.legend(fontsize=6, loc="upper right")
    r = a.twinx()
    t, q = series(setup / "rain.txt")
    r.fill_between([v / 3600 for v in t], q, color="grey", alpha=0.3)
    r.set_ylim(0, 100)
    r.set_ylabel("rain (mm/h)", fontsize=8)
    a.set_title("Sea, creek and rain", fontsize=8)

    a = ax[0, 2]
    for lab, d, c in (("rain only", rain_only, "tab:green"), ("compound", compound, "tab:blue"),
                      ("no gates", no_gates, "tab:red")):
        g = in_run(d, lambda: chk.gauge("lowland"))
        a.plot([v[0] / 3600 for v in g], [v[1] for v in g], color=c, label=lab)
    a.axhline(chk.KERB, color="black", lw=0.6, ls=":")
    a.set_xlabel("time (h)")
    a.set_ylabel("depth (m)")
    a.legend(fontsize=7)
    a.set_title("Depth at the lowland gauge", fontsize=8)

    cmap = ListedColormap(plt.get_cmap("Blues")(range(80, 256)))
    for k, name in enumerate(("rain only", "compound", "no gates")):
        maps, dx, area = runs[name]
        im = depth_map(ax[1, k], maps, dx,
                       f"{name}: {area / 1000:.1f}e3 m$^2$ at 0.15 m or more",
                       cmap)
    plt.colorbar(im, ax=ax[1, :].tolist(), fraction=0.02, label="largest depth (m)")
    fig.suptitle(f"Bottom: largest depth, x < 600 m. Tide alone: "
                 f"{runs['tide only'][2]:.0f} m$^2$ flooded", fontsize=9)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, bbox_inches="tight")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
