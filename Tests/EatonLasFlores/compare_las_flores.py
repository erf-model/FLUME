#!/usr/bin/env python3
"""Compare the runs of the Las Flores case (README.md).

    compare_las_flores.py --case DIR --runs DIR [DIR ...] [--table FILE]

Each run directory is named <rain>_<state> (rain one of mrms, eatc1, dvlc1,
design2yr; state burned or unburned) and holds the gauge files and
water_balance.txt of a run of inputs_las_flores. --case is the directory
prepare_las_flores.py wrote (case.txt, case.inputs, the rain files).

For each run it prints: the rain on the basin, the peak 15- and 30-minute
intensities of that rain, the peak discharge at the road crossing and its
time, the volume through the crossing, the deepest water and fastest
speed at the crossing gauge, the water left through the other sides of
the domain, and the relative residual of the water balance. The domain
starts at the row of the crossing, so the discharge there is the water
that leaves across the south side: the peak is the largest mean of
out_south over WINDOW s of the water-balance log. It then prints the ratio
of burned to unburned peak discharge for each rain, and the peak of the
design run against the 2-year estimates of the Eaton Fire WERT report
(Table 2, pour point PP-10, Las Flores Canyon); the WERT values are for
clear water, bulked flow or debris flow as each label says, while FLUME's
are clear water.

Fails (exit 1) if a run stopped before its stop time or if a balance
residual exceeds 1e-9 of the rain. Needs numpy.
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

CFS = 0.0283168466                 # m3/s per ft3/s
# Eaton Fire WERT report (CAL FIRE / CGS, 4 Feb 2025), Table 2, PP-10
# Las Flores Canyon: 2-year peak flows (ft3/s).
WERT_Q2 = {"prefire, regression": 25, "prefire, rational C = 0.3": 129,
           "postfire, BAER clear water": 147, "postfire, LA MODRAT bulked": 341,
           "postfire, Kean et al. 2016 debris flow": 1373}
RAINS = {"mrms": "MRMS PrecipRate", "eatc1": "Eaton Canyon gauge", "dvlc1": "Devils Gate gauge",
         "design2yr": "2-year 1-hour design storm"}
REL_RESIDUAL = 1e-9
WINDOW = 60.0                      # s, the mean of the peak discharge


def fail(msg):
    print(f"compare_las_flores.py: FAIL: {msg}")
    sys.exit(1)


def read_kv(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.strip():
            k, _, v = line.partition(" ")
            out[k] = v
    return out


def read_inputs(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].strip()
        if "=" in line:
            k, v = (s.strip() for s in line.split("=", 1))
            out[k] = v
    return out


def read_gauge(path):
    a = np.loadtxt(path, comments="#", ndmin=2)
    return a[:, 1], a[:, 2], a[:, 4], a[:, 5]          # time, depth, u, v


def read_log(path):
    cols, rows = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith("# step"):
            cols = line[2:].split()
        elif line and not line.startswith("#"):
            rows.append([float(v) for v in line.split()])
    if cols is None or len(rows) < 2:
        fail(f"{path}: no header or lines")
    a = np.array(rows)
    return {c: a[:, k] for k, c in enumerate(cols)}


def rain_series(case, rain):
    """Basin-mean rain of a case rain: times (s), cumulative depth (mm)."""
    inp = read_inputs(Path(case) / f"rain_{rain}.inputs")
    path = Path(inp["flume.rain.file"])
    if inp["flume.rain.type"] == "hyetograph":
        a = np.loadtxt(path, comments="#", ndmin=2)
        t, r = a[:, 0], a[:, 1]
    else:  # gridded: each basin cell of the run takes the rain cell over its centre
        kv = read_kv(Path(case) / "case.txt")
        x0, y0, cell = float(kv["x0"]), float(kv["y0"]), float(kv["cell"])
        y_run = float(kv["run_lower_y"].split()[0])
        cap = np.loadtxt(Path(case) / "capacity.asc", skiprows=5)[::-1]
        jj, ii = np.nonzero(cap == 0.0)
        keep = y0 + (jj + 0.5) * cell > y_run
        xc, yc = x0 + (ii[keep] + 0.5) * cell, y0 + (jj[keep] + 0.5) * cell
        t, r = [], []
        for line in path.read_text().splitlines():
            p = line.split()
            if not p or p[0].startswith("#"):
                continue
            gpath = path.parent / p[1]
            head = read_asc_header(gpath)
            g = np.loadtxt(gpath, skiprows=len(head), ndmin=2)[::-1]
            gi = np.floor((xc - head["xllcorner"]) / head["cellsize"]).astype(int)
            gj = np.floor((yc - head["yllcorner"]) / head["cellsize"]).astype(int)
            if gi.min() < 0 or gj.min() < 0 or gi.max() >= g.shape[1] or gj.max() >= g.shape[0]:
                fail(f"{gpath}: the rain grid does not hold the basin")
            t.append(float(p[0]))
            r.append(float(g[gj, gi].mean()))
        t, r = np.array(t), np.array(r)
    c = np.concatenate([[0.0], np.cumsum(r[:-1] * np.diff(t) / 3600.0)])
    return t, c


def window_peak(t, c, window):
    best = 0.0
    for a in np.concatenate([t, t - window]):
        if a < t[0] or a + window > t[-1]:
            continue
        best = max(best, (np.interp(a + window, t, c) - np.interp(a, t, c)) * 3600.0 / window)
    return best


def read_asc_header(path):
    head = {}
    with open(path) as f:
        for line in f:
            k = line.split()[0].lower() if line.split() else ""
            if k not in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "nodata_value"):
                break
            head[k] = float(line.split()[1])
    return head


def crossing_discharge(log):
    """Mean discharge (m3/s) across the south side over WINDOW s, every
    10 s, at the middle of each window, from the cumulative out_south."""
    t, v = log["time"], log["out_south"]
    tt = np.arange(WINDOW, t[-1] + 1e-9, 10.0)
    q = (np.interp(tt, t, v) - np.interp(tt - WINDOW, t, v)) / WINDOW
    return tt - 0.5 * WINDOW, q


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", required=True)
    p.add_argument("--runs", required=True, nargs="+")
    p.add_argument("--table")
    a = p.parse_args()
    rows, peaks = [], {}
    for run in a.runs:
        name = Path(run).name
        m = re.fullmatch(r"(mrms|eatc1|dvlc1|design2yr)_(burned|unburned)", name)
        if not m:
            fail(f"{run}: the name is not <rain>_<state>")
        rain, state = m.groups()
        stop = float(read_inputs(Path(a.case) / f"rain_{rain}.inputs")["flume.stop_time"])
        log = read_log(Path(run) / "water_balance.txt")
        if abs(log["time"][-1] - stop) > 1e-6 * stop:
            fail(f"{run}: stopped at {log['time'][-1]} s, not {stop} s")
        rel = np.max(np.abs(log["residual"])) / max(log["rain"][-1], 1e-30)
        if rel > REL_RESIDUAL:
            fail(f"{run}: balance residual {rel:.2e} of the rain")
        out = sum(log[k][-1] for k in log if k.startswith("out_") and k != "out_south")
        t, q = crossing_discharge(log)
        k = int(np.argmax(q))
        vol = float(log["out_south"][-1])
        tc, hc, uc, vc = read_gauge(Path(run) / "gauge_crossing.txt")
        rt, rc = rain_series(a.case, rain)
        rows.append((name, rc[-1], window_peak(rt, rc, 900), window_peak(rt, rc, 1800),
                     q[k], t[k] / 3600.0, vol, hc.max(), np.hypot(uc, vc).max(), out, rel))
        peaks[(rain, state)] = q[k]
    head = ("run", "rain_mm", "I15_mm_h", "I30_mm_h", "Qpeak_m3_s", "t_peak_h", "V_crossing_m3",
            "h_cross_max_m", "speed_cross_max_m_s", "out_other_sides_m3", "residual_rel")
    lines = ["  ".join(head)]
    for r in rows:
        lines.append(f"{r[0]}  {r[1]:.2f}  {r[2]:.2f}  {r[3]:.2f}  {r[4]:.4f}  {r[5]:.3f}  "
                     f"{r[6]:.1f}  {r[7]:.4f}  {r[8]:.3f}  {r[9]:.2f}  {r[10]:.1e}")
    for rain in RAINS:
        b, u = peaks.get((rain, "burned")), peaks.get((rain, "unburned"))
        if b is not None and u is not None:
            ratio = b / u if u > 0 else math.inf
            lines.append(f"ratio_burned_unburned {rain} {ratio:.3f}")
    if ("design2yr", "burned") in peaks:
        for what, cfs in WERT_Q2.items():
            lines.append(f"wert_pp10 {what.replace(' ', '_')} {cfs} cfs = {cfs * CFS:.3f} m3/s; "
                         f"design2yr_burned {peaks[('design2yr', 'burned')]:.3f} m3/s "
                         f"= {peaks[('design2yr', 'burned')] / CFS:.0f} cfs")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        Path(a.table).write_text(text)


if __name__ == "__main__":
    main()
