#!/usr/bin/env python3
"""Score one run each of several storms, in one table and one figure (README.md).

    compare_storms.py --cases DIR [DIR ...] --runs DIR [DIR ...]
                      [--table FILE] [--figure FILE]

--cases are cases of prepare_bear_creek.py and --runs their runs, in the
same order (the table names each run beside its case's start); the scores and the checks of each run are those of
compare_bear_creek.py. Volumes are depths over the basin: the record's is
that of its event flow (the flow less the flow at the start), which can be
near 0 or below it when the creek was falling from earlier rain. The volume
ratio (run over record) is given only where the record's is above 1 mm.
Needs numpy, and matplotlib for the figure.
"""
import argparse
import datetime as dt
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_scores as cmp  # noqa: E402

PROG = "compare_storms.py"
COLUMNS = ("run", "start", "cell_m", "rain_mm", "record_mm", "run_mm", "volume_ratio",
           "record_peak_m3_s", "run_peak_m3_s", "peak_ratio", "record_peak_h", "run_peak_h",
           "NSE_event")


def row(kv, s):
    """The table's values of a storm from case.txt and basin_scores.score."""
    mm = 1.0e-3 / float(kv["basin_area_km2"])                   # m3 to mm over the basin
    record = s["obs_event_volume_m3"] * mm
    run = s["run_event_volume_m3"] * mm                         # at the record's times
    return (s["run"], kv["start"][:10], f"{float(kv['cell']):g}", f"{s['rain_mm']:.1f}", f"{record:.2f}",
            f"{run:.2f}", f"{run / record:.2f}" if record > cmp.LEAST_MM else "-",
            f"{s['obs_event_peak']:.2f}", f"{s['q_peak']:.2f}",
            f"{s['q_peak'] / s['obs_event_peak']:.2f}", f"{s['obs_t_peak_h']:.2f}",
            cmp.number(s["t_peak_h"], ".2f"), f"{s['nse_event']:.2f}")


def figure(path, storms):
    """The event flow of the record and the flow of the run, a panel a storm."""
    from flume_prep.basin_plot import COLOURS, INK, INK2, pyplot, style
    plt = pyplot()
    n = -(-len(storms) // 3)
    fig, axes = plt.subplots(n, 3, figsize=(9.0, 2.2 * n), sharex=True, squeeze=False)
    for ax in axes.flat[len(storms):]:
        ax.set_visible(False)
    for ax, (kv, t, q, tr, qr) in zip(axes.flat, storms):
        ax.plot(t / 3600.0, q - q[0], color=INK, lw=1.4, label="record less its starting flow")
        ax.plot(tr / 3600.0, qr, color=COLOURS[0], lw=1.4, label="FLUME")
        day = dt.datetime.strptime(kv["start"], "%Y-%m-%dT%H:%MZ")
        ax.set_title(f"from {day.day} {day:%B %Y}, start {q[0]:.1f} m$^3$/s", fontsize=8,
                     color=INK2)
        ax.set_xticks(range(0, 181, 48))
        style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("m$^3$/s", color=INK2, fontsize=8)
    fig.supxlabel("hours from the start", color=INK2, fontsize=8)
    fig.legend(*axes.flat[0].get_legend_handles_labels(), frameon=False, fontsize=8, ncol=2,
               loc="upper center")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 1.0 - 0.3 / (2.2 * n)))
    fig.savefig(path, dpi=150)


def main(argv=None):
    cmp.PROG = PROG
    p = argparse.ArgumentParser(prog=PROG, description="Score one run each of several storms.")
    p.add_argument("--cases", required=True, nargs="+", type=Path)
    p.add_argument("--runs", required=True, nargs="+", type=Path)
    p.add_argument("--table", type=Path)
    p.add_argument("--figure", type=Path)
    a = p.parse_args(argv)
    if len(a.cases) != len(a.runs):
        cmp.fail(f"{len(a.cases)} --cases and {len(a.runs)} --runs: one run for each case")
    lines, storms = ["  ".join(COLUMNS)], []
    for case, run in zip(a.cases, a.runs):
        kv = cmp.read_kv(case / "case.txt")
        t, q = np.loadtxt(case / "observed.txt", comments="#", ndmin=2).T[:2]
        stop = float(cmp.read_inputs(case / "case.inputs")["flume.stop_time"])
        cmp.check_record(t, stop)
        lines.append("  ".join(row(kv, cmp.score(case, run, kv, t, q))))
        tr, qr, _ = cmp.gauge_discharge(cmp.read_log(run / "water_balance.txt"), t,
                                        cmp.outlet_of(kv)[0])
        storms.append((kv, t, q, tr, qr))
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        a.table.write_text(text)
    if a.figure:
        figure(a.figure, storms)


if __name__ == "__main__":
    main()
