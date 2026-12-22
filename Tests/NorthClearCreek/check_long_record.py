#!/usr/bin/env python3
"""The volume a gauge passed in the weeks after the storm of September 2013
and the time constants of its recession (README.md).

    check_long_record.py --site USGS-<number> --area-km2 A --rain-mm R
                         --data DIR [--download] [--table FILE]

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


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Volumes and recession of a gauge "
                                                       "after the storm.")
    p.add_argument("--site", required=True)
    p.add_argument("--area-km2", required=True, type=float)
    p.add_argument("--rain-mm", required=True, type=float)
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--table", type=Path, help="also write the table to this file")
    a = p.parse_args(argv)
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
    except PrepError as e:
        fail(str(e))
    print("\n".join(lines))
    if a.table:
        a.table.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
