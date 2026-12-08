#!/usr/bin/env python3
"""Run the steep-plane sweep and draw the figure of the case (README.md).

    plot_steep_slopes.py --flume BIN [--launcher "mpiexec -n 2"]
                         [--work DIR] [--out FILE]

Runs inputs_steep_plane at 30, 45 and 60 % on cells of 5, 2.5, 1.25, 0.625
and 0.3125 m at order 1, at order 1 with flume.subcell_reconstruction = 1
and at order 2 (45 runs), and once more at 45 % on
2.5 m with flume.sources_in_stages = 0, each in its own directory under
DIR (default ./steep_slopes_runs, which must not exist yet), and checks
each with check_steep_slopes.py plane, whose steep_summary.txt gives the
largest storage error. Draws two panels: the largest storage error against
the cell size, and the outflow at 45 % on 2.5 m against the closed form.
Writes FILE (default Docs/sphinx_doc/figures/steep_slopes.png) and
steep_slopes.csv in DIR. About 30 s on 2 ranks. Needs matplotlib.
"""
import argparse
import math
import shlex
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check_steep_slopes as chk  # noqa: E402

SLOPES = (30, 45, 60)
CELLS = (5.0, 2.5, 1.25, 0.625, 0.3125)
LENGTH = 100.0
# Categorical slots 1 to 4 of the reference palette (validated on white):
# one colour per scheme in both panels.
SCHEMES = {"order 2": "#257de0", "order 1": "#f47230", "order 2, sources after stages": "#00b894",
           "order 1, subcell": "#8a5cd1"}
# The keys of each scheme of the sweep.
SWEEP = {"order 1": ["flume.order=1"],
         "order 1, subcell": ["flume.order=1", "flume.subcell_reconstruction=1"],
         "order 2": ["flume.order=2"]}
MARKERS = {30: "o", 45: "s", 60: "^"}
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"


def run(flume, launcher, d, keys, slope):
    d.mkdir(parents=True)
    with open(d / "run.out", "w") as f:
        r = subprocess.run([*launcher, flume, str(HERE / "inputs_steep_plane"), *keys],
                           cwd=d, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        sys.exit(f"FAIL: the run in {d} exited with {r.returncode}; see {d / 'run.out'}")
    r = subprocess.run([sys.executable, str(HERE / "check_steep_slopes.py"), "plane",
                        "--deck", str(HERE / "inputs_steep_plane"), "--slope", f"{slope / 100}",
                        # Order 1 is far off by design; the bound only checks the run is sane.
                        "--storage-max", "10"], cwd=d, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"FAIL: check_steep_slopes.py in {d}:\n{r.stdout}")
    vals = dict(line.split() for line in (d / chk.SUMMARY).read_text().splitlines())
    return float(vals["storage_error"])


def cell_keys(dx, slope):
    nx = round(LENGTH / dx)
    return [f"flume.n_cell={nx} 2", f"flume.prob_hi={LENGTH} {2 * dx}",
            f"flume.max_grid_size={max(8, -(-nx // 4))}",
            f"flume.bed.elevation={slope}", f"flume.bed.slope=-{slope / 100} 0"]


def outflow(d, width, window=20.0):
    """Outflow per metre of width (l/s per m), mean over window s, from the log."""
    rows = [r for r in (line.split() for line in (d / "water_balance.txt").read_text().splitlines())
            if r and not r[0].startswith("#")]
    t = [float(r[1]) for r in rows]
    v = [float(r[4]) for r in rows]
    out_t, out_q = [], []
    k0 = 0
    # The last step is cut to the stop time; a window ending on it is left out.
    for k in range(len(t) - 1):
        while t[k] - t[k0] > window:
            k0 += 1
        if t[k] - t[k0] > 0.5 * window:
            out_t.append(0.5 * (t[k] + t[k0]))
            out_q.append(1e3 * (v[k] - v[k0]) / (t[k] - t[k0]) / width)
    return out_t, out_q


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--flume", required=True)
    p.add_argument("--launcher", default="mpiexec -n 2")
    p.add_argument("--work", default="steep_slopes_runs")
    p.add_argument("--out", default=str(HERE.parent.parent / "Docs/sphinx_doc/figures/steep_slopes.png"))
    a = p.parse_args()
    work = Path(a.work)
    if work.exists():
        sys.exit(f"FAIL: {work} exists; give a new --work directory")
    launcher = shlex.split(a.launcher)
    err = {}
    tags = {"order 1": "order1", "order 1, subcell": "subcell", "order 2": "order2"}
    for name, extra in SWEEP.items():
        for s in SLOPES:
            for dx in CELLS:
                d = work / f"{tags[name]}_s{s}_dx{dx:g}"
                err[(name, s, dx)] = run(a.flume, launcher, d, [*cell_keys(dx, s), *extra], s)
                print(f"{name}, {s} %, {dx:g} m: largest storage error {err[(name, s, dx)]:.5f}")
    split = work / "split_s45_dx2.5"
    run(a.flume, launcher, split, [*cell_keys(2.5, 45), "flume.sources_in_stages=0"], 45)
    with open(work / "steep_slopes.csv", "w") as f:
        f.write("scheme,slope_percent,cell_m,largest_storage_error\n")
        for (name, s, dx), e in sorted(err.items()):
            f.write(f"{name},{s},{dx:g},{e!r}\n")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=150)
    for name in ("order 2", "order 1, subcell", "order 1"):
        for s in SLOPES:
            ys = [100 * err[(name, s, dx)] for dx in CELLS]
            ax1.plot(CELLS, ys, color=SCHEMES[name], linewidth=2, marker=MARKERS[s], markersize=8,
                     markeredgecolor="white", markeredgewidth=1.5,
                     label=f"{name}, {s} %")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xticks(CELLS)
    ax1.set_xticklabels([f"{c:g}" for c in CELLS])
    ax1.invert_xaxis()
    ax1.set_xlim(7.5, 0.25)
    ax1.set_xlabel("cell size (m)", color=INK2, fontsize=9)
    ax1.set_ylabel("largest storage error (% of equilibrium storage)", color=INK2, fontsize=9)
    ax1.set_title("Storage error against cell size", loc="left", fontsize=11, color=INK)
    style(ax1)
    ax1.legend(fontsize=7, frameon=False, ncol=3, loc="center", bbox_to_anchor=(0.55, 0.70))

    i = 100.0 / 3.6e6
    alpha = math.sqrt(0.45) / 0.06
    t_e = (LENGTH / (alpha * i ** (2.0 / 3.0))) ** 0.6
    tt = [k * 2.0 for k in range(301)]
    qq = [1e3 * (alpha * (i * t) ** (5.0 / 3.0) if t < t_e else i * LENGTH) for t in tt]
    ax2.plot(tt, qq, color=INK, linewidth=1.2, linestyle=(0, (4, 3)), zorder=5,
             label="kinematic wave (exact)")
    for d, name in ((work / "order2_s45_dx2.5", "order 2"), (work / "order1_s45_dx2.5", "order 1"),
                    (work / "subcell_s45_dx2.5", "order 1, subcell"),
                    (split, "order 2, sources after stages")):
        t, q = outflow(d, 2 * 2.5)
        ax2.plot(t, q, color=SCHEMES[name], linewidth=2, label=name)
    ax2.set_xlim(0, 600)
    ax2.set_ylim(0, 3.4)
    ax2.set_xlabel("time (s)", color=INK2, fontsize=9)
    ax2.set_ylabel("outflow (l/s per metre of width)", color=INK2, fontsize=9)
    ax2.set_title("Outflow at 45 %, cells of 2.5 m", loc="left", fontsize=11, color=INK)
    style(ax2)
    ax2.legend(fontsize=8, frameon=False, loc="lower right")
    fig.tight_layout()
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out)
    print(f"wrote {a.out} and {work / 'steep_slopes.csv'}")


if __name__ == "__main__":
    main()
