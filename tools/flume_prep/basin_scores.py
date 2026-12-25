"""Score the runs of a gauged-basin case (gauged_basin.py) against its USGS
gauge: the scores shared by Tests/BearCreek and Tests/NorthClearCreek. A
case script calls main() with its own name:

    compare_<case>.py --case DIR --runs DIR [DIR ...] [--table FILE]

Each run directory holds water_balance.txt and gauge_<name>.txt of a run
of the case's deck; --case is the directory the prepare script wrote
(case.txt, case.inputs, observed.txt).

The domain ends at the gauge, on the side case.txt names (outlet_side;
east for a case written before that line existed), so the modelled
discharge at the gauge is the water that leaves across that side: the
mean of out_east (out_south) over WINDOW s centred on each observation. The run starts
with dry channels and no groundwater, while the creek already carried
observed_start_m3s at time 0 from the rain of the days before. The
modelled discharge is therefore scored against the observed discharge less
that starting flow (the event flow, below), and the table gives both. A
run given water in its lower store to supply that starting flow
(flume.soil_water.lower_initial) should be read against the observed
discharge itself: the event flow has the starting flow taken out.

For each run: the rain on the basin ((rain - intercepted) / basin area:
the canopy store holds all the rain outside the basin and none inside),
the depth infiltrated, the depth the soil kept (infiltrated less
soil_return, the water the soil layer gave back to the surface; with no
soil layer it equals the depth infiltrated; water the stores held at the
start, flume.soil_water.initial and lower_initial, returns without having
infiltrated, so it lowers this number, below 0 if enough returns), the volume through the gauge and its ratio to the
rain, the peak discharge and its time against the observed peak and the
observed event peak, the Nash-Sutcliffe efficiency and the volume bias
against the event flow, the deepest water and fastest speed at the gauge
cell, the water left through the other sides as a fraction of the rain on
the basin, and the relative residual of the water balance.

Fails (exit 1) if a run stopped before its stop time, a balance residual
exceeds 1e-9 of the rain, or more than 1e-3 of the rain on the basin left
through another side. Rain falls only on the D8 basin, but on the ground
water can cross its divide where the 2-D flow and the D8 directions
differ; on Bear Creek with no infiltration 7.3e-4 of it leaves through
the other three sides.

A record with a value every 15 minutes from time 0 sums each value times
15 minutes. One with other steps (older records are hourly) or with lost
values is taken too, if it starts within GAP of time 0, ends within GAP
of the end of the run and has no step above GAP: its volumes, and those of
the run at the same times, are areas under straight lines between the
values, and a line of the output says so. Needs numpy.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

REL_RESIDUAL = 1e-9
REL_OTHER_SIDES = 1e-3        # of the rain on the basin
WINDOW = 900.0                     # s, the step of the USGS record
LEAST_MM = 1.0      # mm over the basin: no volume bias on a smaller event volume
GAP = 3600.0                       # s, the longest step of a record that is scored


PROG = "basin_scores"
SIDES = ("east", "south", "north", "west")


def fail(msg):
    print(f"{PROG}: FAIL: {msg}")
    sys.exit(1)


def outlet_of(kv):
    """(side, gauge name) of a case.txt; east and evergreen for a case
    written before the line outlet_side existed."""
    w = kv.get("outlet_side", "east gauge_name evergreen").split()
    if (len(w) < 3 or w[0] not in ("east", "south") or w[1] != "gauge_name"
            or not w[2].isidentifier()):
        fail(f"case.txt: outlet_side {' '.join(w)!r} is not 'east|south gauge_name NAME'")
    return w[0], w[2]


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


def read_log(path):
    cols, rows = None, []
    for n, line in enumerate(Path(path).read_text().splitlines(), 1):
        if line.startswith("# step"):
            cols = line[2:].split()
        elif line and not line.startswith("#"):
            try:
                rows.append([float(v) for v in line.split()])
            except ValueError:
                rows.append([])
            if cols is not None and len(rows[-1]) != len(cols):
                fail(f"{path}: line {n} is not complete (is the run still going?)")
    if cols is None or len(rows) < 2:
        fail(f"{path}: no header or lines")
    a = np.array(rows)
    return {c: a[:, k] for k, c in enumerate(cols)}


def gauge_discharge(log, times, side):
    """Mean discharge (m3/s) across the outlet side over WINDOW s centred on
    each of `times`, from the cumulative out_<side>; times whose window is
    not inside the run are dropped."""
    t, v = log["time"], log["out_" + side]
    keep = (times - 0.5 * WINDOW >= t[0]) & (times + 0.5 * WINDOW <= t[-1] + 1e-9)
    tt = times[keep]
    q = (np.interp(tt + 0.5 * WINDOW, t, v) - np.interp(tt - 0.5 * WINDOW, t, v)) / WINDOW
    return tt, q, keep


def widths(t):
    """The time (s) each value of a record stands for: WINDOW for values
    every WINDOW, else half the way to the value on either side."""
    d = np.diff(t)
    if np.all(d == WINDOW):
        return np.full(len(t), WINDOW)
    return 0.5 * (np.append(d, 0.0) + np.insert(d, 0, 0.0))


def check_record(t, stop):
    """Stop for a record too sparse to score over a run of `stop` s; True
    for one with a value every WINDOW from time 0."""
    if len(t) < 2 or np.any(np.diff(t) <= 0.0):
        fail("observed.txt: at least two values, at times that rise")
    if t[0] < 0.0 or t[0] > GAP:
        fail(f"observed.txt starts at {t[0]:g} s, not within {GAP:g} s after time 0")
    if np.diff(t).max() > GAP:
        k = int(np.argmax(np.diff(t)))
        fail(f"observed.txt has no value from {t[k]:g} to {t[k + 1]:g} s, longer than {GAP:g} s")
    if t[-1] < stop - GAP:
        fail(f"observed.txt ends at {t[-1]:g} s, more than {GAP:g} s before the run ({stop:g} s)")
    return bool(t[0] == 0.0 and np.all(np.diff(t) == WINDOW))


def number(v, form):
    """v in the format, or - where it has no value (nan)."""
    return "-" if np.isnan(v) else format(v, form)


def nse(sim, obs):
    """Nash-Sutcliffe efficiency; each value of the record counts once, whatever its step."""
    return 1.0 - np.sum((sim - obs) ** 2) / np.sum((obs - obs.mean()) ** 2)


def score(case, run, kv, obs_t, obs_q):
    stop = float(read_inputs(Path(case) / "case.inputs")["flume.stop_time"])
    log = read_log(Path(run) / "water_balance.txt")
    if abs(log["time"][-1] - stop) > 1e-6 * stop:
        fail(f"{run}: stopped at {log['time'][-1]} s, not {stop} s")
    rain = log["rain"][-1]
    rel = np.max(np.abs(log["residual"])) / max(rain, 1e-30)
    if rel > REL_RESIDUAL:
        fail(f"{run}: balance residual {rel:.2e} of the rain")
    area = float(kv["basin_area_km2"]) * 1e6
    basin_rain = log["rain"][-1] - log["intercepted"][-1]
    side, gauge = outlet_of(kv)
    others = [s for s in SIDES if s != side]
    other = sum(log["out_" + s][-1] for s in others)
    if other > REL_OTHER_SIDES * basin_rain:
        fail(f"{run}: {other:.1f} m3 left through the {others[0]}, {others[1]} or "
             f"{others[2]} side, {other / basin_rain:.1e} of the rain on the basin")
    # a run with no infiltration has no infiltrated column
    infiltrated = log["infiltrated"][-1] if "infiltrated" in log else 0.0
    # with flume.soil_water the infiltrated column is gross: part returns
    returned = log["soil_return"][-1] if "soil_return" in log else 0.0
    t, q, keep = gauge_discharge(log, obs_t, side)
    q0 = obs_q[0]
    event = obs_q[keep] - q0
    k, ko = int(np.argmax(q)), int(np.argmax(obs_q))
    a = np.loadtxt(Path(run) / f"gauge_{gauge}.txt", comments="#", ndmin=2)
    vol = float(log["out_" + side][-1])
    w = widths(t)
    obs_event_vol, run_event_vol = float(np.sum(event * w)), float(np.sum(q * w))
    # no bias on a volume near 0 or below it (a creek falling from earlier rain)
    biased = 1000.0 * obs_event_vol / area > LEAST_MM
    return dict(
        run=Path(run).name, rain_mm=1000.0 * basin_rain / area,
        infiltrated_mm=1000.0 * infiltrated / area,
        kept_mm=1000.0 * (infiltrated - returned) / area, volume_m3=vol,
        runoff_ratio=vol / basin_rain, q_peak=q[k],
        t_peak_h=t[k] / 3600.0 if q[k] > 0.0 else np.nan,
        obs_peak=obs_q[ko], obs_t_peak_h=obs_t[ko] / 3600.0, obs_event_peak=obs_q[ko] - q0,
        obs_event_volume_m3=obs_event_vol, run_event_volume_m3=run_event_vol, nse_event=nse(q, event),
        volume_bias=(run_event_vol - obs_event_vol) / obs_event_vol if biased else np.nan,
        h_max=a[:, 2].max(), speed_max=np.hypot(a[:, 4], a[:, 5]).max(),
        other_rel=other / basin_rain,
        residual=rel)


def main(prog, argv=None):
    global PROG
    PROG = prog
    p = argparse.ArgumentParser(prog=prog, description="Score the runs of the case against "
                                                       "its gauge.")
    p.add_argument("--case", required=True)
    p.add_argument("--runs", required=True, nargs="+")
    p.add_argument("--table")
    a = p.parse_args(argv)
    kv = read_kv(Path(a.case) / "case.txt")
    obs = np.loadtxt(Path(a.case) / "observed.txt", comments="#", ndmin=2)
    obs_t, obs_q = obs[:, 0], obs[:, 1]
    even = check_record(obs_t, float(read_inputs(Path(a.case) / "case.inputs")["flume.stop_time"]))
    rows = [score(a.case, r, kv, obs_t, obs_q) for r in a.runs]
    lines = [f"observed {kv['gauge'].split()[0]}: start {obs_q[0]:.3f} m3/s, peak "
             f"{obs_q.max():.3f} m3/s at {obs_t[np.argmax(obs_q)] / 3600.0:.2f} h, event "
             f"peak {obs_q.max() - obs_q[0]:.3f} m3/s, event volume "
             f"{rows[0]['obs_event_volume_m3'] if rows else 0:.0f} m3"]
    if not even:
        lines.append(f"record: {len(obs_t)} values, steps of {np.diff(obs_t).min():g} to "
                     f"{np.diff(obs_t).max():g} s; volumes between the values by straight lines")
    head = ("run", "rain_mm", "infiltrated_mm", "soil_kept_mm", "V_gauge_m3", "runoff_ratio",
            "Qpeak_m3_s", "t_peak_h", "NSE_event", "volume_bias", "h_max_m", "speed_max_m_s",
            "out_other_rel", "residual_rel")
    lines.append("  ".join(head))
    for r in rows:
        lines.append(f"{r['run']}  {r['rain_mm']:.2f}  {r['infiltrated_mm']:.2f}  "
                     f"{r['kept_mm']:.2f}  {r['volume_m3']:.0f}  {r['runoff_ratio']:.4f}  "
                     f"{r['q_peak']:.3f}  {number(r['t_peak_h'], '.2f')}  {r['nse_event']:.3f}  "
                     f"{number(r['volume_bias'], '+.3f')}  "
                     f"{r['h_max']:.3f}  {r['speed_max']:.3f}  {r['other_rel']:.1e}  "
                     f"{r['residual']:.1e}")
    text = "\n".join(lines) + "\n"
    print(text, end="")
    if a.table:
        Path(a.table).write_text(text)
