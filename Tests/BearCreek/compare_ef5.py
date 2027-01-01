#!/usr/bin/env python3
"""Score EF5 (the model behind NOAA's FLASH) and FLUME against the gauge, storm by storm (README.md).

    compare_ef5.py --cases DIR [DIR ...]
                   --ef5 NAME DIR [DIR ...] [--ef5 NAME DIR [DIR ...]] ...
                   [--runs NAME DIR [DIR ...]] ... [--table FILE] [--figure FILE]

--cases are cases of prepare_bear_creek.py. Each --ef5 is a name and the
output folders of EF5 (prepare_ef5.py; one ts.*.csv and results.json in
each), each --runs a name and its FLUME runs, all in the order of the cases.

All scores are of the whole flow, the starting flow included, at the times
of the gauge's record: EF5's flow, like FLUME's, is the mean over 900 s
centred on each time. A line "<name>_moved" is EF5's flow moved by a
constant so that it equals the gauge at the first time, with what falls
below 0 set to 0. (FLUME's lower soil store is set from the gauge's flow, but
its channels start dry, so its flow starts at 0.) A run's end that has no whole 900 s takes the
nearest value that has. Volumes are areas under straight lines between the
values of the record.

Stops on an EF5 run that had no rain file for a step, does not cover the
case, has a flow that is not a number, or is of another gauge. Needs numpy, and matplotlib for the
figure.
"""
import argparse
import datetime as dt
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_scores as cmp  # noqa: E402

PROG = "compare_ef5.py"
COLUMNS = ("start", "source", "rain_mm", "start_m3_s", "peak_m3_s", "peak_ratio", "peak_h",
           "hours_after_gauge", "volume_ratio", "NSE", "from")
TIME, FLOW, RAIN = "Time", "Discharge(m^3 s^-1)", "Precip(mm h^-1)"


def read_ef5(folder, start, stop, gauge):
    """(times in s from `start`, flow in the step that ends there, rain of the case in mm)."""
    files = sorted(folder.glob("ts.*.csv"))
    if len(files) != 1:
        cmp.fail(f"{folder}: {len(files)} ts.*.csv files, not 1")
    if files[0].name.split(".")[1] != gauge:
        cmp.fail(f"{files[0]}: not of gauge {gauge}")
    try:
        missing = json.loads((folder / "results.json").read_text()).get("missingQPE")
    except json.JSONDecodeError:
        cmp.fail(f"{folder}/results.json: not complete")
    if missing != 0:
        cmp.fail(f"{folder}/results.json: {missing} steps had no rain file (EF5 takes them as dry)")
    lines = files[0].read_text().splitlines()
    if len(lines) < 3:
        cmp.fail(f"{files[0]}: not complete")
    head = lines[0].split(",")
    if any(c not in head for c in (TIME, FLOW, RAIN)):
        cmp.fail(f"{files[0]}: no column {TIME}, {FLOW} or {RAIN}")
    rows = [line.split(",") for line in lines[1:]]
    if any(len(r) != len(head) for r in rows):
        cmp.fail(f"{files[0]}: not complete")
    at = np.array([r[head.index(TIME)].strip().replace(" ", "T") for r in rows], dtype="datetime64[s]")
    t = (at - np.datetime64(start.replace(tzinfo=None), "s")).astype(float)
    step = t[1] - t[0]
    if step <= 0.0 or (np.diff(t) != step).any():
        cmp.fail(f"{files[0]}: the time steps are not all equal")
    if t[0] > step or t[-1] < stop:
        cmp.fail(f"{files[0]}: {at[0]} to {at[-1]} does not cover the case")
    q = np.array([float(r[head.index(FLOW)]) for r in rows])
    if not np.isfinite(q).all():
        cmp.fail(f"{files[0]}: a flow is not a number")
    inside = (t > 0.0) & (t <= stop)
    rain = sum(float(r[head.index(RAIN)]) for r, k in zip(rows, inside) if k) * step / 3600.0
    return t, q, rain


def means(t, q, times):
    """The mean of q, constant over the step that ends at each t, over cmp.WINDOW s centred on `times`."""
    step = t[1] - t[0]
    edges = np.append(t[0] - step, t)
    volume = np.append(0.0, np.cumsum(q)) * step
    half = 0.5 * cmp.WINDOW
    keep = (times - half >= edges[0]) & (times + half <= edges[-1])
    tt = times[keep]
    return np.interp(times, tt, (np.interp(tt + half, edges, volume)
                                 - np.interp(tt - half, edges, volume)) / cmp.WINDOW)


def moved(r, q):
    """r moved by a constant to q's first value, not below 0."""
    return np.maximum(r + q[0] - r[0], 0.0)


def area(y, t):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(t)))


def storm(case, ef5, runs):
    """(rows of the table, what the figure draws) of one case, its [(name, EF5 folder)] and [(name, run)]."""
    kv = cmp.read_kv(case / "case.txt")
    t, q = np.loadtxt(case / "observed.txt", comments="#", ndmin=2).T[:2]
    stop = float(cmp.read_inputs(case / "case.inputs")["flume.stop_time"])
    cmp.check_record(t, stop)
    if t[-1] > stop:
        cmp.fail(f"{case}/observed.txt ends at {t[-1]:g} s, after the run ({stop:g} s)")
    if not np.isfinite(q).all() or q.max() <= 0.0:
        cmp.fail(f"{case}/observed.txt: a flow is not a number, or none is above 0")
    start = dt.datetime.fromisoformat(kv["start"].replace("Z", "+00:00"))
    when = t[q.argmax()]

    def line(source, y, rain, origin):
        at = t[y.argmax()] if y.max() > 0.0 else np.nan
        scores = (("-", "-") if origin is case else
                  (f"{area(y, t) / area(q, t):.2f}", f"{cmp.nse(y, q):.2f}"))
        return (kv["start"][:10], source.replace(" ", "_"), cmp.number(rain, ".1f"), f"{y[0]:.2f}",
                f"{y.max():.2f}", f"{y.max() / q.max():.2f}", cmp.number(at / 3600.0, ".2f"),
                cmp.number((at - when) / 3600.0, "+.2f"), *scores, f"{origin.parent.name}/{origin.name}")
    rows, curves = [line("gauge", q, np.nan, case)], []
    for name, run in runs:
        s = cmp.score(case, run, kv, t, q)                      # stops on a run that is not whole
        tr, qr, _ = cmp.gauge_discharge(cmp.read_log(run / "water_balance.txt"), t,
                                        cmp.outlet_of(kv)[0])
        r = np.interp(t, tr, qr)
        rows.append(line(f"FLUME {name}", r, s["rain_mm"], run))
        curves.append((f"FLUME, {name}", r))
    for name, folder in ef5:
        ends, qe, rain = read_ef5(folder, start, stop, kv["gauge"].split()[0].removeprefix("USGS-"))
        r = means(ends, qe, t)
        rows += [line(f"EF5 {name}", r, rain, folder), line(f"EF5 {name} moved", moved(r, q), rain, folder)]
        curves.append((f"EF5, {name}", r))
    return rows, (start, t, q, curves)


def figure(path, storms):
    """The flow of the gauge, of the FLUME runs and of EF5, a panel a storm."""
    from flume_prep.basin_plot import COLOURS, INK, INK2, pyplot, style
    plt = pyplot()
    n = -(-len(storms) // 3)
    fig, axes = plt.subplots(n, 3, figsize=(9.0, 2.2 * n + 0.3), sharex=True, squeeze=False)
    for ax in axes.flat[len(storms):]:
        ax.set_visible(False)
    for ax, (start, t, q, curves) in zip(axes.flat, storms):
        ax.plot(t / 3600.0, q, color=INK, lw=1.4, label="gauge")
        for (name, r), c in zip(curves, COLOURS):
            ax.plot(t / 3600.0, r, color=c, lw=1.2, label=name)
        ax.set_title(f"from {start.day} {start:%B %Y}", fontsize=8, color=INK2)
        ax.set_xticks(range(0, 181, 48))
        ax.set_ylim(bottom=0.0)
        style(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("m$^3$/s", color=INK2, fontsize=8)
    fig.supxlabel("hours from the start", color=INK2, fontsize=8)
    fig.legend(*axes.flat[0].get_legend_handles_labels(), frameon=False, fontsize=8,
               ncol=1 + len(storms[0][3]), loc="upper center")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 1.0 - 0.3 / (2.2 * n + 0.3)))
    fig.savefig(path, dpi=150)


def main(argv=None):
    cmp.PROG = PROG
    p = argparse.ArgumentParser(prog=PROG, description="Score EF5 and FLUME against the gauge.")
    p.add_argument("--cases", required=True, nargs="+", type=Path, help="cases of prepare_bear_creek.py")
    p.add_argument("--ef5", required=True, nargs="+", action="append", metavar=("NAME", "DIR"),
                   help="a name and EF5's output folders, in the order of --cases; may be repeated")
    p.add_argument("--runs", nargs="+", action="append", default=[], metavar=("NAME", "DIR"),
                   help="a name and its FLUME runs, in the order of --cases; may be repeated")
    p.add_argument("--table", type=Path, help="also write the table to this file")
    p.add_argument("--figure", type=Path, help="draw the flows (4 --runs and --ef5 at most)")
    a = p.parse_args(argv)
    for option, sets in (("--ef5", a.ef5), ("--runs", a.runs)):
        for name, *dirs in sets:
            if len(dirs) != len(a.cases):
                cmp.fail(f"{option} {name}: {len(dirs)} folders for {len(a.cases)} --cases")
        if len({s[0] for s in sets}) != len(sets):
            cmp.fail(f"{option}: a name is given twice")
    for option, out in (("--table", a.table), ("--figure", a.figure)):
        if out and not out.parent.is_dir():
            cmp.fail(f"{option} {out}: no such folder")
    if a.figure:
        if len(a.runs) + len(a.ef5) > 4:
            cmp.fail(f"--figure: {len(a.runs) + len(a.ef5)} --runs and --ef5; at most 4 have a colour")
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            cmp.fail("--figure needs matplotlib")
    try:
        lines, storms = ["  ".join(COLUMNS)], []
        for k, case in enumerate(a.cases):
            rows, drawn = storm(case, *([(s[0], Path(s[k + 1])) for s in sets] for sets in (a.ef5, a.runs)))
            lines += ["  ".join(r) for r in rows]
            storms.append(drawn)
    except FileNotFoundError as e:
        cmp.fail(f"{e.filename or e}: no such file")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        a.table.write_text(text, encoding="utf-8")
    if a.figure:
        figure(a.figure, storms)


if __name__ == "__main__":
    main()
