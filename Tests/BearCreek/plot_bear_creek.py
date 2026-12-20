#!/usr/bin/env python3
"""Draw the figure of the Bear Creek case from its runs.

    plot_bear_creek.py --case DIR --runs DIR [DIR ...] [--out FILE]

--case and --runs as for compare_bear_creek.py; each run is labelled by the
name of its directory. Above: the hourly rain on the basin (the rain that
reached the basin's ground, from water_balance.txt of the first run).
Below: the discharge at gauge 06710385, observed and observed less its
starting flow (the event flow), and of each run (mean over 900 s, as
compare_bear_creek.py). Time in hours from the start of the case (the
line start of case.txt: 18:00 UTC on 12 September 2013 for the 42 hours
around the peak, 00:00 UTC on 9 September for the whole storm). Writes FILE (default Docs/sphinx_doc/figures/bear_creek.png).
Needs numpy and matplotlib.
"""
import argparse
import datetime as dt
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_bear_creek as cmp  # noqa: E402

# Categorical slots 1 to 4 of the reference palette (light): one per run.
COLOURS = ["#257de0", "#f47230", "#2aa775", "#8f5bd1"]
RAIN = "#8a8a8a"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", required=True)
    p.add_argument("--runs", required=True, nargs="+")
    p.add_argument("--out", help="default: the figure of the docs, bear_creek.png or, for a "
                                 "case of --window storm, bear_creek_storm.png")
    a = p.parse_args()
    kv = cmp.read_kv(Path(a.case) / "case.txt")
    if a.out is None:
        name = "bear_creek_storm.png" if kv.get("window") == "storm" else "bear_creek.png"
        a.out = str(HERE.parents[1] / "Docs" / "sphinx_doc" / "figures" / name)
    area = float(kv["basin_area_km2"]) * 1e6
    obs = np.loadtxt(Path(a.case) / "observed.txt", comments="#", ndmin=2)
    obs_t, obs_q = obs[:, 0], obs[:, 1]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.2), sharex=True,
                                   gridspec_kw={"height_ratios": [1, 2.4]})
    log = cmp.read_log(Path(a.runs[0]) / "water_balance.txt")
    hours = np.arange(0.0, log["time"][-1] + 1.0, 3600.0)
    ground = np.interp(hours, log["time"], log["rain"] - log["intercepted"]) / area * 1000.0
    ax1.bar(hours[:-1] / 3600.0, np.diff(ground), width=1.0, align="edge", color=RAIN)
    ax1.set_ylabel("rain on the basin\n(mm/h)", color=INK2, fontsize=8)
    style(ax1)

    ax2.plot(obs_t / 3600.0, obs_q, color=INK, lw=1.6, label="observed, USGS 06710385")
    ax2.plot(obs_t / 3600.0, obs_q - obs_q[0], color=INK, lw=1.0, ls="--",
             label=f"observed less the starting {obs_q[0]:.1f} m$^3$/s")
    if len(a.runs) > len(COLOURS):
        cmp.fail(f"--runs: {len(a.runs)} runs, at most {len(COLOURS)} are drawn")
    for run, colour in zip(a.runs, COLOURS):
        lg = cmp.read_log(Path(run) / "water_balance.txt")
        t, q, _ = cmp.gauge_discharge(lg, obs_t)
        ax2.plot(t / 3600.0, q, color=colour, lw=1.6, label=f"FLUME, {Path(run).name}")
    start = dt.datetime.strptime(kv["start"], "%Y-%m-%dT%H:%MZ")
    ax2.set_xlabel(f"hours from {start:%H:%M} UTC, {start.day} {start:%B %Y}", color=INK2,
                   fontsize=8)
    ax2.set_ylabel("discharge (m$^3$/s)", color=INK2, fontsize=8)
    ax2.legend(frameon=False, fontsize=8, loc="upper right")
    style(ax2)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
