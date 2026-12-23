#!/usr/bin/env python3
"""The volume a gauge passed in the weeks after the storm of September 2013
and the time constants of its recession (README.md).

    check_long_record.py --site USGS-<number> --area-km2 A --rain-mm R
                         --data DIR [--download] [--table FILE]
                         [--runs DIR [DIR ...] --side east|south]

Reads the discharge of the site from 1 July to 1 November 2013 (USGS Water
Data APIs; with --download the record is fetched into --data once). With
time from 00:00 UTC on 9 September, the start of the storm cases, it
prints:

  * the volume passed from 0 h to 180, 300, 600 and 1272 h, in mm over
    --area-km2 and as a share of --rain-mm, in whole and less the flow at
    0 h;
  * the time constant k of Q = Q0 exp(-t / k) fitted to the record over
    180-300, 300-600 and 600-1272 h (a least-squares line through ln Q).

--area-km2 and --rain-mm are the basin area and the rain on the basin of
the prepared case (case.txt and the compare script). A gap in the record
is crossed with a straight line in a volume and holds no value of a fit.
Each row gives the longest time without a value in its window
(longest_gap_h), and each fit the number of values and the hours they
span: a row with a long gap rests on fewer hours than its window says.

With --runs, also the water that left each FLUME run across --side (the
side of the gauge: out_<side> of its water_balance.txt) between those
times, up to the last one the run reaches, beside the record less its flow
at 0 h. A run past the end of the case's rain has no rain there.
Needs numpy.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import basin_scores as scores  # noqa: E402
from flume_prep import usgs  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

PROG = "check_long_record.py"
UTC = dt.timezone.utc
FROM, TO = dt.datetime(2013, 7, 1, tzinfo=UTC), dt.datetime(2013, 11, 1, tzinfo=UTC)
ZERO = dt.datetime(2013, 9, 9, tzinfo=UTC)
ENDS = (180.0, 300.0, 600.0, 1272.0)            # h; 1272 h is 1 November
FITS = ((180.0, 300.0), (300.0, 600.0), (600.0, 1272.0))


def fail(msg):
    print(f"{PROG}: FAIL: {msg}")
    sys.exit(1)


def volume_mm(t, q, area_km2, end, base=0.0):
    """Depth (mm over the area) of the flow above `base` from 0 to `end` h;
    t in h, q in m3/s, by the trapezoid rule with the ends interpolated."""
    if t[0] > 0.0 or t[-1] < end:
        raise PrepError(f"the record covers {t[0]:g} to {t[-1]:g} h, not 0 to {end:g} h")
    inside = (t > 0.0) & (t < end)
    tt = np.concatenate(([0.0], t[inside], [end]))
    qq = np.concatenate(([np.interp(0.0, t, q)], q[inside], [np.interp(end, t, q)])) - base
    return float(np.sum(0.5 * (qq[1:] + qq[:-1]) * np.diff(tt)) * 3600.0 / (area_km2 * 1.0e3))


def longest_gap(t, a, b):
    """The longest time (h) without a value in [a, b], its two ends counted
    as if they held one."""
    inside = t[(t > a) & (t < b)]
    return float(np.max(np.diff(np.concatenate(([a], inside, [b])))))


def recession_time(t, q, a, b):
    """k (h) of Q = Q0 exp(-t / k) over [a, b] h: minus one over the slope of
    the least-squares line through ln Q. Infinite for a flow that does not
    fall."""
    w = (t >= a) & (t <= b)
    if w.sum() < 3 or np.any(q[w] <= 0.0):
        raise PrepError(f"fewer than 3 values, or a flow of 0, from {a:g} to {b:g} h")
    slope = np.polyfit(t[w], np.log(q[w]), 1)[0]
    return math.inf if slope >= 0.0 else float(-1.0 / slope)


def run_volumes(log, side, area_km2):
    """[(from h, to h, mm)] of the water a run passed across `side`, between
    0 h and the times of ENDS the run reaches."""
    if f"out_{side}" not in log:
        raise PrepError(f"water_balance.txt has no column out_{side}")
    t, v = log["time"] / 3600.0, log[f"out_{side}"] / (area_km2 * 1.0e3)
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(v)) and np.all(np.diff(t) > 0.0)):
        raise PrepError("water_balance.txt holds a value that is not finite, or times that "
                        "do not rise")
    if t[0] != 0.0:
        raise PrepError(f"water_balance.txt starts at {t[0]:g} h, not at 0")
    if any(log[f"out_{s}"][-1] > log[f"out_{side}"][-1] for s in scores.SIDES if f"out_{s}" in log):
        raise PrepError(f"more water left through another side than the {side}: is --side right?")
    ends = [e for e in ENDS if e <= t[-1] * (1.0 + 1.0e-9)]
    if not ends:
        raise PrepError(f"the run stops at {t[-1]:g} h, before {ENDS[0]:g} h")
    at = np.interp([0.0] + ends, t, v)
    return [(a, b, float(y - x)) for a, b, x, y in zip([0.0] + ends, ends, at, at[1:])]


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Volumes and recession of a gauge "
                                                       "after the storm.")
    p.add_argument("--site", required=True)
    p.add_argument("--area-km2", required=True, type=float)
    p.add_argument("--rain-mm", required=True, type=float)
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--table", type=Path, help="also write the table to this file")
    p.add_argument("--runs", nargs="+", type=Path, help="FLUME runs to set beside the record")
    p.add_argument("--side", choices=("east", "south"), help="the side of the gauge, with --runs")
    a = p.parse_args(argv)
    if bool(a.runs) != bool(a.side):
        fail("--runs and --side go together")
    names = [run.resolve().name for run in a.runs or ()]
    if len(set(names)) != len(names):
        fail("two of --runs have the same folder name: " + " ".join(names))
    scores.PROG = PROG
    for name, v in (("--area-km2", a.area_km2), ("--rain-mm", a.rain_mm)):
        if not (math.isfinite(v) and v > 0.0):
            fail(f"{name} {v}: must be finite and above 0")
    try:
        usgs.check_site_id(a.site, "--site")
        path = a.data / usgs.record_name(a.site, usgs.DISCHARGE, FROM, TO)
        if not path.is_file():
            if not a.download:
                fail(f"{path} is missing: run with --download")
            a.data.mkdir(parents=True, exist_ok=True)
            usgs.download(a.site, usgs.DISCHARGE, FROM, TO, path)
        rec = usgs.load(path, a.site, usgs.DISCHARGE, FROM, TO)
        t, q, provisional, _ = usgs.series(rec, path, ZERO)
        t, q = np.array(t) / 3600.0, np.array(q)
        if t.size < 2:
            fail(f"{path}: fewer than 2 values")
        q0 = float(np.interp(0.0, t, q))
        gap = int(np.argmax(np.diff(t)))
        lines = [f"{a.site}: {t.size} values, {provisional} provisional, flow at 0 h {q0:.3f} "
                 f"m3/s, longest gap {t[gap + 1] - t[gap]:.2f} h from {t[gap]:.2f} h",
                 "to_h volume_mm share_of_rain event_volume_mm event_share flow_at_end_m3_s "
                 "longest_gap_h"]
        for end in ENDS:
            v = volume_mm(t, q, a.area_km2, end)
            e = volume_mm(t, q, a.area_km2, end, q0)
            lines.append(f"{end:.0f} {v:.1f} {v / a.rain_mm:.3f} {e:.1f} {e / a.rain_mm:.3f} "
                         f"{np.interp(end, t, q):.2f} {longest_gap(t, 0.0, end):.2f}")
        lines.append("fit_from_h fit_to_h recession_time_h values first_h last_h longest_gap_h")
        for lo, hi in FITS:
            w = t[(t >= lo) & (t <= hi)]
            lines.append(f"{lo:.0f} {hi:.0f} {recession_time(t, q, lo, hi):.0f} {w.size} "
                         f"{w[0]:.2f} {w[-1]:.2f} {longest_gap(t, lo, hi):.2f}")
        if a.runs:
            lines.append("run from_h to_h run_mm record_event_mm")
        for name, run in zip(names, a.runs or ()):
            path = run / "water_balance.txt"
            if not path.is_file():
                fail(f"{path} is missing")
            try:
                volumes = run_volumes(scores.read_log(path), a.side, a.area_km2)
            except PrepError as e:
                fail(f"{run}: {e}")
            for lo, hi, mm in volumes:
                rec_mm = volume_mm(t, q, a.area_km2, hi, q0)
                rec_mm -= volume_mm(t, q, a.area_km2, lo, q0) if lo > 0.0 else 0.0
                lines.append(f"{name} {lo:.0f} {hi:.0f} {mm:.2f} {rec_mm:.2f}")
    except PrepError as e:
        fail(str(e))
    print("\n".join(lines))
    if a.table:
        a.table.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
