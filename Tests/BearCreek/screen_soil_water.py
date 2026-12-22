#!/usr/bin/env python3
"""Score values of the soil-water keys for the Bear Creek storm, without a
FLUME run (README.md).

    screen_soil_water.py --case DIR [--percolation P ...] [--return-time K ...]
                         [--deep-fraction D ...] [--table FILE]

--case is a directory that prepare_bear_creek.py --window storm --soil-water
wrote. For every combination of the values given, the script steps the two
stores of flume.soil_water.type = column on every cell of the basin, with
the case's rain and soil capacity, and adds up what reaches the surface:
the rain that finds the upper store full, plus the water the lower store
returns. That sum, with no travel time to the gauge, is compared with the
observed discharge less its starting flow: Nash-Sutcliffe efficiency,
volume ratio and peak.

It is a screen, not the model. It leaves out the surface flow (travel
time, water that infiltrates again downslope) and lets a cell take all its
rain while its upper store has room: in the Green-Ampt run of this case
the rain above the infiltration capacity infiltrates again downslope and
0.0002 of the rain reaches the gauge. It steps in STEP s, with the lower
store stepped after the upper one (a splitting; within 0.5 % of the
coupled solution for the values tried). The rows are printed best
Nash-Sutcliffe efficiency first. A good score here does not carry over to
FLUME: with (2 mm/h, 240 h, 0) the screen gives 0.756 and the FLUME run of
flume.soil_water.type = column gives -1.47, because the returned water
infiltrates again downslope (README.md). Only the scores of FLUME runs
(compare_bear_creek.py) are results. The case must start with an empty
soil layer (--initial-saturation 0). Needs numpy.
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import basin_scores as cmp  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

cmp.PROG = "screen_soil_water.py"   # the name in the messages of its helpers
STEP = 900.0                       # s, the step of the USGS record


def fail(msg):
    print(f"screen_soil_water.py: FAIL: {msg}")
    sys.exit(1)


def read_rain(case, shape, cell):
    """Times (s) and rain grids (mm/h) of the case on the solver's cells."""
    folder = Path(case) / "rain" / "rain"
    times, grids = [], []
    for line in (folder / "index.txt").read_text().splitlines():
        w = line.split("#")[0].split()
        if len(w) < 2:
            continue
        head, a = read_asc(folder / w[1])
        k = int(round(head["cellsize"] / cell))
        if k < 1 or a.shape[0] * k != shape[0] or a.shape[1] * k != shape[1]:
            fail(f"{folder / w[1]} does not cover the case's grid in whole cells")
        times.append(float(w[0]))
        grids.append(a)
    if not times:
        fail(f"{folder / 'index.txt'} names no rain grid")
    return np.array(times), grids, k


def column(rain, cap, dt, percolation, return_time, deep):
    """Water reaching the surface (mm per step, mean over the cells) from the
    two stores of each cell. rain: (steps, cells) mm/h; cap mm; dt h.
    The upper store takes the rain up to its room and loses
    percolation * S / cap; the lower store loses G / return_time, of which
    1 - deep returns. Each loss over a step is the exponential decay of the
    store as it stands: the upper one after the rain, the lower one after
    the percolation of the step (a splitting, not the coupled solution)."""
    cap = np.asarray(cap, dtype=float)
    s = np.zeros_like(cap)
    g = np.zeros_like(cap)
    out = np.zeros(len(rain))
    with np.errstate(divide="ignore", invalid="ignore"):
        f_up = np.where(cap > 0, 1.0 - np.exp(-percolation * dt / cap), 1.0)
    f_low = 1.0 - np.exp(-dt / return_time)
    for n, r in enumerate(rain):
        take = np.minimum(r * dt, cap - s)
        s += take
        perc = f_up * s
        s -= perc
        g += perc
        back = f_low * g
        g -= back
        out[n] = np.mean(r * dt - take + (1.0 - deep) * back)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", required=True)
    p.add_argument("--percolation", type=float, nargs="+", default=[82.9], help="mm/h")
    p.add_argument("--return-time", type=float, nargs="+", default=[24.0], help="h")
    p.add_argument("--deep-fraction", type=float, nargs="+", default=[0.0])
    p.add_argument("--table", help="also write the table to this file")
    a = p.parse_args()
    try:
        screen(a)
    except PrepError as e:
        fail(str(e))


def screen(a):
    if (min(a.percolation) < 0 or min(a.return_time) <= 0
            or not all(0 <= d <= 1 for d in a.deep_fraction)):
        fail("--percolation must be >= 0, --return-time > 0, --deep-fraction from 0 to 1")
    case = Path(a.case)
    kv = cmp.read_kv(case / "case.txt")
    if not (case / "soil_capacity.asc").is_file():
        fail(f"{case} has no soil_capacity.asc: prepare it with --soil-water")
    cell = float(kv["cell"])
    head, hold = read_asc(case / "capacity.asc")
    basin = hold == 0.0                         # the canopy store is 0 inside the basin only
    cap = read_asc(case / "soil_capacity.asc")[1][basin]
    if np.any(read_asc(case / "soil_initial.asc")[1][basin] != 0.0):
        fail(f"{case / 'soil_initial.asc'} is not 0 in the basin: the screen starts with an "
             "empty soil layer")
    times, grids, k = read_rain(case, basin.shape, cell)
    obs = np.loadtxt(case / "observed.txt", comments="#", ndmin=2)
    if obs[0, 0] != 0.0 or not np.all(np.diff(obs[:, 0]) == STEP):
        fail(f"observed.txt does not start at time 0 or is not every {STEP:g} s")
    event = obs[1:, 1] - obs[0, 1]              # m3/s at the end of each step
    steps = len(event)
    which = np.clip(np.searchsorted(times, STEP * np.arange(steps), side="right") - 1, 0, None)
    fine = {}                                    # only the grids of the window, once each
    for w in which:
        if w not in fine:
            fine[w] = np.repeat(np.repeat(grids[w], k, axis=0), k, axis=1)[basin]
    rain = [fine[w] for w in which]
    area = float(kv["basin_area_km2"]) * 1e6
    to_q = area / 1000.0 / STEP                  # mm per step to m3/s
    lines = [f"rain_mm {sum(r.mean() for r in rain) * STEP / 3600.0:.2f} capacity_mm "
             f"{cap.mean():.1f} observed_event_mm {event.sum() / to_q:.2f} "
             f"observed_event_peak_m3s {event.max():.2f}",
             "percolation_mm_h  return_time_h  deep_fraction  NSE  volume_ratio  Qpeak_m3_s"]
    rows = []
    for perc, rt, deep in itertools.product(a.percolation, a.return_time, a.deep_fraction):
        q = to_q * column(rain, cap, STEP / 3600.0, perc, rt, deep)
        rows.append((cmp.nse(q, event), f"{perc:g}  {rt:g}  {deep:g}  {cmp.nse(q, event):.3f}  "
                     f"{q.sum() / event.sum():.3f}  {q.max():.2f}"))
    lines += [text for _, text in sorted(rows, key=lambda r: -r[0])]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        Path(a.table).write_text(text)


if __name__ == "__main__":
    main()
