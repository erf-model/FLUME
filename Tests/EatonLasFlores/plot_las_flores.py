#!/usr/bin/env python3
"""Draw the figure of the Las Flores case from its eight runs.

    plot_las_flores.py --case DIR --runs DIR [DIR ...] [--out FILE]

--case and --runs as for compare_las_flores.py. One column for each rain
(the design storm, the two gauges, MRMS): above, the basin-mean rain
intensity; below, the discharge at the road crossing (mean over 60 s, as
compare_las_flores.py), burned and unburned. Writes FILE (default
Docs/sphinx_doc/figures/las_flores.png). Needs numpy and matplotlib.
"""
import argparse
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import compare_las_flores as cmp  # noqa: E402

ORDER = ("design2yr", "eatc1", "dvlc1", "mrms")
TITLES = {"design2yr": "2-year 1-hour design storm", "eatc1": "Eaton Canyon gauge",
          "dvlc1": "Devils Gate gauge", "mrms": "MRMS radar"}
# Categorical slots 1 and 2 of the reference palette (light), validated.
COLOURS = {"unburned": "#257de0", "burned": "#f47230"}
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
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--runs", required=True, nargs="+", type=Path)
    p.add_argument("--out", type=Path,
                   default=HERE.parent.parent / "Docs" / "sphinx_doc" / "figures" / "las_flores.png")
    a = p.parse_args()
    runs = {}
    for r in a.runs:
        m = re.fullmatch(r"(mrms|eatc1|dvlc1|design2yr)_(burned|unburned)", r.name)
        if not m:
            cmp.fail(f"{r}: the name is not <rain>_<state>")
        runs[m.groups()] = r
    rains = [x for x in ORDER if any(k[0] == x for k in runs)]
    fig, axes = plt.subplots(2, len(rains), figsize=(3.2 * len(rains), 5.0), squeeze=False,
                             gridspec_kw={"height_ratios": (1, 2)}, sharex="col")
    qmax = 0.0
    for c, rain in enumerate(rains):
        top, bot = axes[0, c], axes[1, c]
        t, d = cmp.rain_series(a.case, rain)
        rate = np.diff(d) / np.diff(t) * 3600.0
        top.stairs(rate, t / 3600.0, color=RAIN, linewidth=1.2, fill=True, alpha=0.5)
        top.set_title(TITLES[rain], fontsize=9, color=INK)
        for state in ("unburned", "burned"):
            if (rain, state) in runs:
                tq, q = cmp.crossing_discharge(cmp.read_log(runs[(rain, state)] / "water_balance.txt"))
                bot.plot(tq / 3600.0, q, color=COLOURS[state], linewidth=2.0, label=state)
                k = int(np.argmax(q))
                bot.annotate(f"{q[k]:.1f}", (tq[k] / 3600.0, q[k]), xytext=(4, 2),
                             textcoords="offset points", fontsize=7, color=INK2)
                qmax = max(qmax, float(q.max()))
        stop = float(cmp.read_inputs(a.case / f"rain_{rain}.inputs")["flume.stop_time"])
        bot.set_xlim(0.0, stop / 3600.0)
        bot.set_xlabel("hours after 13 Feb 2025 18:00 UTC" if rain != "design2yr" else "hours",
                       fontsize=8, color=INK2)
        for ax in (top, bot):
            style(ax)
    for c in range(len(rains)):
        axes[1, c].set_ylim(0.0, 1.12 * qmax)
    axes[0, 0].set_ylabel("basin rain, mm/h", fontsize=8, color=INK2)
    axes[1, 0].set_ylabel("discharge at the crossing, m3/s", fontsize=8, color=INK2)
    axes[1, 0].legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)
    print(f"plot_las_flores.py: wrote {a.out}")


if __name__ == "__main__":
    main()
