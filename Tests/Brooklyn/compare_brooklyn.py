#!/usr/bin/env python3
"""Compare a Brooklyn run with the FloodNet sensors.

usage: compare_brooklyn.py <events.csv> <figure.png> <case>:<run>[:<label>] ...

  events.csv  rows of "FloodNet: Street Flooding Events Measured by FloodNet
              Sensors" (NYC Open Data, aq7i-eu5q) for the sensors of the basin
  case        a directory written by prepare_brooklyn.py
  run         the directory FLUME ran in for that case

Prints, for each run and sensor, the metrics of Appendix B of Annis, Badas
and Mascaro (2026): the correlation CC, the root mean square error RMSE and
the mean bias MBE of the depth, and the errors of the peak depth and of its
time; and CC, RMSE and MBE over the minutes with a measured depth above 0
alone. Prints the water balance in mm over the basin. Draws the hydrographs.
The second column is the label of a run, or its sewer without one.
Needs numpy and matplotlib.

The measured depth is put on steps of 1 min over the 18 h of the run: the
profile of each flood event, interpolated linearly, and 0 between events
(an event is a series of depths above 10 mm). The simulated depth is taken
every 5 min, as the output of the paper, and interpolated linearly to the
same times.
"""
import csv
import datetime as dt
import json
import re
import sys
from pathlib import Path

import numpy as np

INCH = 0.0254
EDT = dt.timedelta(hours=-4)   # the event times are in GMT; the storms fell in EDT
OBS_STEP = 60.0
SIM_STEP = 300.0
RAIN_CLOSE = 0.02              # mm, a run against its case (which has 2 decimals)


def fail(msg):
    sys.exit("compare_brooklyn.py: " + msg)


def split_run(text):
    """The parts of <case>:<run>[:<label>]. In the case and the run, one letter,
    a colon and a slash are a Windows drive, not a part."""
    path = r"((?:[A-Za-z]:(?=[\\/]))?[^:]*)"
    m = re.fullmatch(path + ":" + path + "(?::(.*))?", text)
    return [w for w in m.groups() if w is not None] if m else [text]


def read_case(path):
    if not path.is_file():
        fail(f"{path} is missing: is this a directory written by prepare_brooklyn.py?")
    out, gauges = {}, []
    for line in path.read_text().split("\n"):
        w = line.split()
        if not w:
            continue
        if w[0] == "gauge":
            gauges.append((w[1], w[2]))
        else:
            out[w[0]] = w[1]
    return out, gauges


def observed(events, ident, start, stop_time):
    """Depth in m every minute from `start` (local time), and the events used."""
    t = np.arange(0.0, stop_time + 0.5 * OBS_STEP, OBS_STEP)
    h = np.zeros_like(t)
    used = 0
    for r in events:
        if r["sensor_id"] != ident:
            continue
        t0 = (dt.datetime.strptime(r["flood_start_time"][:19], "%Y-%m-%dT%H:%M:%S") + EDT
              - start).total_seconds()
        et = t0 + np.array(json.loads(r["flood_profile_time_secs"]), dtype=float)
        eh = INCH * np.array(json.loads(r["flood_profile_depth_inches"]), dtype=float)
        if et.size != eh.size or et.size < 2 or (np.diff(et) <= 0).any():
            fail(f"the event of {ident} at {r['flood_start_time']} has a bad profile")
        if et[-1] < 0.0 or et[0] > stop_time:
            continue
        inside = (t >= et[0]) & (t <= et[-1])
        h[inside] = np.interp(t[inside], et, eh)
        used += 1
    return t, h, used


def simulated(run, name, t_obs, stop_time):
    path = run / f"gauge_{name}.txt"
    if not path.is_file():
        fail(f"{path} is missing")
    g = np.loadtxt(path, ndmin=2)
    if g[-1, 1] < stop_time * (1.0 - 1e-9):
        fail(f"{run}: the run stopped at {g[-1, 1]:g} s, before {stop_time:g} s")
    t5 = np.arange(0.0, stop_time + 0.5 * SIM_STEP, SIM_STEP)
    return np.interp(t_obs, t5, np.interp(t5, g[:, 1], g[:, 2])), g


def metrics(t, hs, ho):
    cc = float("nan")
    if hs.std() > 0.0 and ho.std() > 0.0:
        cc = float(np.corrcoef(hs, ho)[0, 1])
    rmse = float(np.sqrt(np.mean((hs - ho) ** 2)))
    mbe = float(np.mean(hs - ho))
    ks, ko = int(np.argmax(hs)), int(np.argmax(ho))
    return cc, rmse, mbe, float(hs[ks] - ho[ko]), float((t[ks] - t[ko]) / 60.0), float(ho[ko]), float(hs[ks])


def balance(run, area, stop_time, rain):
    """The last line of the water-balance log (m3), in mm over the basin."""
    path = run / "water_balance.txt"
    if not path.is_file():
        fail(f"{path} is missing")
    lines = path.read_text().split("\n")
    names = [ln for ln in lines if ln.startswith("#")][-1].lstrip("# ").split()
    last = [ln for ln in lines if ln and not ln.startswith("#")][-1].split()
    if names[:2] != ["step", "time"] or len(names) != len(last):
        fail(f"{path}: the columns are not those of the water-balance log")
    if float(last[1]) < stop_time * (1.0 - 1e-9):
        fail(f"{run}: the run stopped at {float(last[1]):g} s, before {stop_time:g} s")
    out = {n: float(v) / area * 1000.0 for n, v in zip(names[2:], last[2:])}
    if abs(out.get("rain", 0.0) - rain) > RAIN_CLOSE:
        fail(f"{run}: {out.get('rain', 0.0):.2f} mm of rain, and its case has {rain:.2f} mm: "
             "the run is not of this case")
    return out


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    csv.field_size_limit(10 ** 9)
    if not Path(sys.argv[1]).is_file():
        fail(f"{sys.argv[1]} is missing")
    with open(sys.argv[1], newline="") as f:
        events = list(csv.DictReader(f))
    for k in ("sensor_id", "flood_start_time", "flood_profile_depth_inches",
              "flood_profile_time_secs"):
        if not events or k not in events[0]:
            fail(f"{sys.argv[1]} has no column '{k}' or no row")
    figure = Path(sys.argv[2])
    runs = []
    for a in sys.argv[3:]:
        w = split_run(a)
        if len(w) not in (2, 3):
            fail(f"'{a}' is not <case>:<run>[:<label>]")
        runs.append((Path(w[0]), Path(w[1]), w[2] if len(w) == 3 else None))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    panels = {}
    print("| Storm | Sewer | Sensor | Measured peak (m) | Simulated peak (m) | CC | RMSE (m) "
          "| MBE (m) | Peak error (m) | Peak time error (min) |")
    print("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    flows, notes, alone = [], [], []
    for case, run, label in runs:
        info, gauges = read_case(case / "case.txt")
        shown = label or info["sewer"]
        start = dt.datetime.strptime(info["start_edt"], "%Y-%m-%dT%H:%M:%S")
        stop_time = float(info["stop_time"])
        for name, ident in gauges:
            t, ho, used = observed(events, ident, start, stop_time)
            hs, raw = simulated(run, name, t, stop_time)
            if used == 0:
                notes.append(f"{info['storm']}, {shown}, {name}: no event in the FloodNet table "
                             f"in the 18 h; simulated peak {hs.max():.2f} m")
                continue
            cc, rmse, mbe, dh, dtp, po, ps = metrics(t, hs, ho)
            print(f"| {info['storm']} | {shown} | {name} | {po:.2f} | {ps:.2f} | {cc:.2f} "
                  f"| {rmse:.3f} | {mbe:+.3f} | {dh:+.2f} | {dtp:+.0f} |")
            wet = ho > 0.0
            cc, rmse, mbe = metrics(t[wet], hs[wet], ho[wet])[:3]
            alone.append(f"| {info['storm']} | {shown} | {name} | {wet.sum()} | {cc:.2f} "
                         f"| {rmse:.3f} | {mbe:+.3f} |")
            panels.setdefault((info["storm"], name, start), {"obs": (t, ho), "sim": []})["sim"].append(
                (shown, raw[:, 1], raw[:, 2]))
        flows.append((info, shown, balance(run, float(info["basin_area_m2"]), stop_time,
                                           float(info["basin_rain_mm"]))))

    print("\nOver the minutes with a measured depth above 0:\n")
    print("| Storm | Sewer | Sensor | Minutes | CC | RMSE (m) | MBE (m) |")
    print("| --- | --- | --- | --- | --- | --- | --- |")
    print("\n".join(alone))
    for n in notes:
        print("\n" + n, end="")
    print("\n" if notes else "")
    keys = []
    for _, _, b in flows:
        keys += [k for k in b if k not in keys]
    print("| Storm | Sewer | " + " | ".join(f"{k} (mm)" for k in keys) + " |")
    print("| --- | --- | " + " | ".join("---" for _ in keys) + " |")
    for info, name, b in flows:
        print(f"| {info['storm']} | {name} | "
              + " | ".join(f"{b[k]:.1f}" if k in b else "-" for k in keys) + " |")

    n = len(panels)
    if n == 0:
        fail("no sensor has a flood event in the time of a run")
    cols = min(n, 2)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(6.0 * cols, 3.2 * rows), squeeze=False)
    for ax, ((storm, name, start), p) in zip(axes.flat, sorted(panels.items())):
        t, ho = p["obs"]
        ax.plot(t / 3600.0, ho, color="0.5", lw=3, label="FloodNet")
        for label, ts, hs in p["sim"]:
            ax.plot(ts / 3600.0, hs, lw=1.2, label=f"FLUME, {label}")
        ax.set_title(f"{storm.capitalize()}, {name}; hours from {start:%d %b %Y %H:%M} EDT",
                     fontsize=9)
        ax.set_xlabel("time (h)")
        ax.set_ylabel("depth (m)")
        ax.set_xlim(0, 18)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    for ax in axes.flat[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(figure, dpi=120)
    print(f"\nwrote {figure}")


if __name__ == "__main__":
    main()
