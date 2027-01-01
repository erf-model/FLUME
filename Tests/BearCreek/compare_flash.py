#!/usr/bin/env python3
"""Set the peaks of FLASH and of FLUME runs beside the gauge's, storm by storm (README.md).

    compare_flash.py --cases DIR [DIR ...] --flash FILE.csv [FILE.csv ...]
                     --runs NAME DIR [DIR ...] [--runs NAME DIR [DIR ...]] ...
                     [--table FILE] [--figure FILE]

--cases are cases of prepare_bear_creek.py. --flash are tables of
tools/read_flash.py over the one cell of the gauge, and each --runs a name
and its runs, all in the order of the cases: the last column names the table
or the run folder of each line, to check that order. All flows are whole
flows, the starting flow included.

FLASH's archive keeps no hydrograph. The value of a file is the highest flow
from 30 min before the model run to 12 h after it, so it holds while the
peak is ahead and falls once the peak is more than 30 min past. Here the peak
is the highest value of the files, and its time that of the last file within
1 % of it, less 30 min. It is "-" when the files cannot give it: the first
or the last file of the table holds the peak, or the file after the last that
holds it is missing. A run's peak is the highest of its means over 900 s at
the times of the record; of equal values the first counts. Needs numpy,
matplotlib for the figure, and pyproj to check that the table's cell is the
gauge's (without it a line says that this was not checked).
"""
import argparse
import csv
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import basin_scores as cmp  # noqa: E402

PROG = "compare_flash.py"
MODELS = ("CREST_Q", "SAC_Q", "HP_Q")
BEFORE_S = 1800.0                   # s, a file's value starts this long before its model run
NEAR = 0.99                         # of the peak: a file that still holds it
COLUMNS = ("start", "source", "peak_m3_s", "ratio", "peak_h", "hours_after_gauge", "NSE",
           "volume_ratio", "files", "from")


def start_of(kv, case):
    """The case's start, with its time zone."""
    try:
        start = dt.datetime.fromisoformat(kv.get("start", "").replace("Z", "+00:00"))
    except ValueError:
        start = None
    if start is None or start.tzinfo is None:
        cmp.fail(f"{case}/case.txt: start {kv.get('start')!r} is not a time in UTC (YYYY-MM-DDTHH:MMZ)")
    return start


def check_cell(path, notes, kv):
    """Stop unless the table is of one cell, that of the gauge (the cell with pyproj only)."""
    head = [line for line in notes if ": 1 x 1 cells " in line and line.startswith("# FLASH over ")]
    if not head:
        cmp.fail(f"{path}: not a table of read_flash.py over one cell (give it a --box inside the gauge's cell)")
    try:
        from pyproj import Transformer
    except ImportError:
        print(f"{PROG}: no pyproj: not checked that {path} is of the gauge's cell")
        return
    box = [float(w) for w in head[0].split(":")[0].split()[-4:]]
    lon, lat = Transformer.from_crs(kv["crs"], "EPSG:4326", always_xy=True).transform(
        *(float(w) for w in kv["gauge"].split()[1:3]))
    if any(math.floor(50.0 * (box[k] + box[k + 2])) != math.floor(100.0 * v)
           for k, v in enumerate((lon, lat))):
        cmp.fail(f"{path}: the box {' '.join(f'{v:g}' for v in box)} is not in the gauge's cell "
                 f"(the gauge is at {lon:.4f} {lat:.4f})")


def read_flash(path, start, kv):
    """{model: (times in s from `start`, values)} of a one-cell table; nan where a file had none."""
    lines = Path(path).read_text().splitlines()
    notes = [line for line in lines if line.startswith("#")]
    check_cell(path, notes, kv)
    rows = list(csv.DictReader(line for line in lines if not line.startswith("#")))
    out = {}
    for m in MODELS:
        if not rows or f"{m}_max" not in rows[0]:
            continue
        if not any(f"{m} m3/s" in [w.strip() for w in line.removeprefix("# units:").split(",")]
                   for line in notes):
            cmp.fail(f"{path}: {m} is not in m3/s")
        t, v = [], []
        for r in rows:
            try:
                t.append((dt.datetime.fromisoformat(r["time_utc"].replace("Z", "+00:00"))
                          - start).total_seconds())
                v.append(float(r[f"{m}_max"] or "nan"))
            except (TypeError, ValueError):
                cmp.fail(f"{path}: the line of {r['time_utc']} is not complete")
        t, v = np.array(t), np.array(v)
        if not (v > 0.0).any():
            cmp.fail(f"{path}: {m} has no value above 0")
        out[m] = (t, v)
    if not out:
        cmp.fail(f"{path}: none of {', '.join(MODELS)} (read_flash.py --products)")
    return out


def flash_peak(t, v):
    """(highest value, time in s it stands for, or nan where the files cannot give it)."""
    top = np.nanmax(v)
    near = np.flatnonzero(v >= NEAR * top)                      # a missing file (nan) is not near
    k, have = near[-1], np.flatnonzero(np.isfinite(v))
    known = near[0] > have[0] and k < have[-1] and np.isfinite(v[k + 1])
    return float(top), t[k] - BEFORE_S if known else np.nan


def storm(case, flash, runs):
    """(rows of the table, what the figure draws) of one case, its FLASH table and its [(name, run)]."""
    kv = cmp.read_kv(case / "case.txt")
    t, q = np.loadtxt(case / "observed.txt", comments="#", ndmin=2).T[:2]
    stop = float(cmp.read_inputs(case / "case.inputs")["flume.stop_time"])
    cmp.check_record(t, stop)
    if t[-1] > stop:
        cmp.fail(f"{case}/observed.txt ends at {t[-1]:g} s, after the run ({stop:g} s)")
    if not np.isfinite(q).all() or q.max() <= 0.0:
        cmp.fail(f"{case}/observed.txt: a flow is not a number, or none is above 0")
    start = start_of(kv, case)
    day, top, when = kv["start"][:10], q.max(), t[q.argmax()]

    def line(source, peak, at, *rest):
        return (day, source.replace(" ", "_"), f"{peak:.2f}", f"{peak / top:.2f}",
                cmp.number(at / 3600.0, ".2f"), cmp.number((at - when) / 3600.0, "+.2f"), *rest)
    rows = [line("gauge", top, when, "-", "-", "-", case.name)]
    marks, curves = {}, []
    for m, (tf, v) in read_flash(flash, start, kv).items():
        if not tf[0] <= when <= tf[-1]:
            cmp.fail(f"{flash}: its files do not cover the gauge's peak at {when / 3600.0:.2f} h")
        peak, at = flash_peak(tf, v)
        marks[m] = (peak, at)
        rows.append(line(f"FLASH_{m[:-2]}", peak, at, "-", "-",
                         f"{np.isfinite(v).sum()}/{len(v)}", flash.name))
    for name, run in runs:
        cmp.score(case, run, kv, t, q)                          # stops on a run that is not whole
        tr, qr, _ = cmp.gauge_discharge(cmp.read_log(run / "water_balance.txt"), t,
                                        cmp.outlet_of(kv)[0])
        r = np.interp(t, tr, qr)                                # the two ends of the record
        volume = [float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(t))) for y in (r, q)]
        rows.append(line(f"FLUME {name}", r.max(), t[r.argmax()] if r.max() > 0.0 else np.nan,
                         f"{cmp.nse(r, q):.2f}", f"{volume[0] / volume[1]:.2f}", "-", run.name))
        curves.append((name, t, r))
    return rows, (start, t, q, marks, curves)


def figure(path, storms):
    """The flow of the gauge and of the runs and FLASH's CREST peak, a panel a storm."""
    from flume_prep.basin_plot import COLOURS, INK, INK2, pyplot, style
    plt = pyplot()
    top = max(max(q.max(), marks.get("CREST_Q", (0.0,))[0], *(r.max() for _, _, r in curves))
              for _, _, q, marks, curves in storms)
    fig, axes = plt.subplots(1, len(storms), figsize=(3.0 * len(storms), 2.9), sharex=True,
                             sharey=True, squeeze=False)
    for ax, (start, t, q, marks, curves) in zip(axes[0], storms):
        ax.plot(t / 3600.0, q, color=INK, lw=1.4, label="gauge")
        for (name, tr, r), c in zip(curves, COLOURS):
            ax.plot(tr / 3600.0, np.where(r > 0.0, r, np.nan), color=c, lw=1.2, label=f"FLUME, {name}")
        if "CREST_Q" in marks and np.isnan(marks["CREST_Q"][1]):
            print(f"{PROG}: {path}: no time for the CREST peak from {start:%Y-%m-%d}: not drawn")
        elif "CREST_Q" in marks:
            ax.plot(marks["CREST_Q"][1] / 3600.0, marks["CREST_Q"][0], "D", color=INK2, ms=6,
                    label="FLASH, CREST peak")
        ax.set_yscale("log")
        ax.set_ylim(0.5, max(400.0, 2.0 * top))
        ax.set_title(f"from {start.day} {start:%B %Y}", fontsize=8, color=INK2)
        ax.set_xticks(range(0, 181, 48))
        style(ax)
    axes[0, 0].set_ylabel("m$^3$/s", color=INK2, fontsize=8)
    fig.supxlabel("hours from the start", color=INK2, fontsize=8)
    seen = {}
    for ax in axes[0]:
        for h, name in zip(*ax.get_legend_handles_labels()):
            seen.setdefault(name, h)
    fig.legend(seen.values(), seen.keys(), frameon=False, fontsize=8, ncol=len(seen),
               loc="upper center")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.92))
    fig.savefig(path, dpi=150)


def main(argv=None):
    cmp.PROG = PROG
    p = argparse.ArgumentParser(prog=PROG, description="Peaks of FLASH and of FLUME beside the gauge's.")
    p.add_argument("--cases", required=True, nargs="+", type=Path,
                   help="cases of prepare_bear_creek.py")
    p.add_argument("--flash", required=True, nargs="+", type=Path,
                   help="tables of read_flash.py over the gauge's cell, in the order of --cases")
    p.add_argument("--runs", required=True, nargs="+", action="append", metavar=("NAME", "DIR"),
                   help="a name and its runs, in the order of --cases; may be repeated")
    p.add_argument("--table", type=Path, help="also write the table to this file")
    p.add_argument("--figure", type=Path, help="draw the flows and FLASH's CREST peak (4 --runs at most)")
    a = p.parse_args(argv)
    if len(a.flash) != len(a.cases):
        cmp.fail(f"{len(a.cases)} --cases and {len(a.flash)} --flash: one table for each case")
    for name, *runs in a.runs:
        if len(runs) != len(a.cases):
            cmp.fail(f"--runs {name}: {len(runs)} runs for {len(a.cases)} --cases")
    if len({r[0] for r in a.runs}) != len(a.runs):
        cmp.fail("--runs: a name is given twice")
    for option, out in (("--table", a.table), ("--figure", a.figure)):
        if out and not out.parent.is_dir():
            cmp.fail(f"{option} {out}: no such folder")
    if a.figure:
        if len(a.runs) > 4:
            cmp.fail(f"--figure: {len(a.runs)} --runs; at most 4 have a colour")
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            cmp.fail("--figure needs matplotlib")
    try:
        compare(a)
    except FileNotFoundError as e:
        cmp.fail(f"{e.filename or e}: no such file")


def compare(a):
    lines, storms = ["  ".join(COLUMNS)], []
    for k, (case, flash) in enumerate(zip(a.cases, a.flash)):
        rows, drawn = storm(case, flash, [(r[0], Path(r[k + 1])) for r in a.runs])
        lines += ["  ".join(r) for r in rows]
        storms.append(drawn)
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        a.table.write_text(text, encoding="utf-8")
    if a.figure:
        figure(a.figure, storms)


if __name__ == "__main__":
    main()
