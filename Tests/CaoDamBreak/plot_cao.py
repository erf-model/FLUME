#!/usr/bin/env python3
"""Plot the dam break over an erodible bed (Tests/CaoDamBreak/README.md).

    plot_cao.py RUN_DIR [RUN_DIR ...] [--out cao.png] [--digitised CSV]

Each RUN_DIR holds a run of inputs_cao (its last plotfile cao<step> is
read). The figure has two panels: the bed and the surface, and the
concentration, along x, one line per run, labelled with its grain, time
and cell count.

--digitised CSV overlays curves read by the user from the published figures
(columns: label, quantity (surface, bed or concentration), x in m, value).
No such file is in the repository: the figures of Benkhaldoun et al. (2012)
and Cao et al. (2004) are under the publisher's copyright.
"""
import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import check_plotfile as cp  # noqa: E402


def read_row(run):
    f = cp.plotfile_dirs("cao", run)[-1]
    h = cp.read_header(f / "Header")
    _, fab = cp.read_cell_h(f / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(f / "Level_0", fab)
    iv = {v: i for i, v in enumerate(h["vars"])}
    nx = h["domain_hi"][0] + 1
    dx = (h["prob_hi"][0] - h["prob_lo"][0]) / nx
    x = [(i + 0.5) * dx / 1000.0 for i in range(nx)]
    row = [cells[(i, 0)] for i in range(nx)]
    grain = ""
    out = Path(run) / "run.out"
    if out.is_file():
        for line in out.read_text().splitlines():
            if line.startswith("FLUME: sediment: erosion"):
                grain = line.split(" grain ")[1].split(" m")[0]
    label = f"d = {float(grain) * 1000:g} mm, " if grain else ""
    label += f"t = {h['time'] / 60:g} min, {nx} cells"
    return label, x, {k: [r[iv[k]] for r in row]
                      for k in ("surface_elevation", "bed_elevation", "concentration")}


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("runs", nargs="+")
    p.add_argument("--out", default="cao.png")
    p.add_argument("--digitised", default=None)
    a = p.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    for n, run in enumerate(a.runs):
        label, x, v = read_row(run)
        color = f"C{n}"
        ax1.plot(x, v["surface_elevation"], color=color, lw=1.5, label=label)
        ax1.plot(x, v["bed_elevation"], color=color, lw=1.5, ls="--")
        ax2.plot(x, v["concentration"], color=color, lw=1.5, label=label)
    if a.digitised:
        pts = {}
        with open(a.digitised) as fh:
            for row in csv.reader(r for r in fh if not r.startswith("#")):
                pts.setdefault((row[0], row[1]), []).append((float(row[2]) / 1000.0, float(row[3])))
        for (label, q), xy in pts.items():
            ax = ax2 if q == "concentration" else ax1
            ax.plot(*zip(*sorted(xy)), "k:", lw=1, label=f"{label} (digitised)")
    ax1.set_xlabel("x (km)")
    ax1.set_ylabel("elevation (m): surface solid, bed dashed")
    ax2.set_xlabel("x (km)")
    ax2.set_ylabel("volumetric concentration")
    for ax in (ax1, ax2):
        ax.set_xlim(15, 45)
        ax.grid(color="0.9")
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(a.out, dpi=150)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
