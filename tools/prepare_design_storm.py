#!/usr/bin/env python3
"""Write a design-storm hyetograph for FLUME from NOAA Atlas 14 depths.

usage: prepare_design_storm.py --pfds FILE --ari YEARS --out DIR
                               [--duration HOURS] [--pattern nrcs|atlas14]
                               [--temporal FILE --quartile Q [--percent P]]
                               [--step S] [--start S]
                               [--download --lat LAT --lon LON [--area N]]

--pfds is the point precipitation-frequency CSV of the NOAA Atlas 14
Precipitation Frequency Data Server (PFDS): depths, partial-duration
series, in inches. --ari picks the return period (years), one of the
file's columns. The storm lasts --duration hours (default 24) and holds the
Atlas 14 depth of that duration and return period.

--pattern nrcs (default): the NRCS nested distribution of NEH 630.0407,
built from the 5-minute to 24-hour depths of the return period at 0.1 h;
a duration under 24 h is its middle (NEH Example 4-5). Durations 1, 2, 3,
6, 12 or 24 h; --step a multiple of 360 s (default 360).

--pattern atlas14: an Atlas 14 temporal distribution, --temporal FILE (the
PFDS CSV of an area and duration), --quartile first|second|third|fourth|all
and --percent (decile, 10 to 90, default 50). Durations 6, 12, 24 or 96 h;
--step a multiple of the file's step (default that step).

--download fetches --pfds for --lat --lon and, with --area N (1 to 4, the
temporal areas of Atlas 14 Volume 8, Midwestern States), --temporal, from
the PFDS, keeping a file already there if a record beside it shows the same
request.

The storm begins at --start s (default 0) of the run. DIR receives
hyetograph.txt (time s, rate mm/h, held to the next time; FLUME's
flume.rain.file), rain.inputs (the FLUME keys) and design_storm.txt (the
sources and the numbers). See tools/README.md.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import design_storm as ds  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_design_storm.py",
                                description=__doc__.split("\n")[0])
    p.add_argument("--pfds", type=Path, required=True)
    p.add_argument("--ari", type=float, required=True)
    p.add_argument("--duration", type=float, default=24.0)
    p.add_argument("--pattern", choices=("nrcs", "atlas14"), default="nrcs")
    p.add_argument("--temporal", type=Path)
    p.add_argument("--quartile", choices=ds.QUARTILES)
    p.add_argument("--percent", type=int)
    p.add_argument("--step", type=float)
    p.add_argument("--start", type=float, default=0.0)
    p.add_argument("--download", action="store_true")
    p.add_argument("--lat", type=float)
    p.add_argument("--lon", type=float)
    p.add_argument("--area", type=int)
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _check(a):
    """The options that go together, and their ranges."""
    if not (math.isfinite(a.start) and 0.0 <= a.start <= MAX_START):
        raise PrepError(f"--start {a.start!r}: from 0 to {MAX_START:g} s")
    if '"' in str(a.out.resolve()):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME deck")
    if a.pattern == "nrcs":
        given = [o for o, v in (("--temporal", a.temporal), ("--quartile", a.quartile),
                                ("--percent", a.percent), ("--area", a.area)) if v is not None]
        if given:
            raise PrepError(f"{', '.join(given)}: only with --pattern atlas14")
        if a.duration not in ds.NRCS_DURATIONS:
            raise PrepError(f"--duration {a.duration!r}: with --pattern nrcs one of "
                            f"{', '.join(map(str, ds.NRCS_DURATIONS))} h")
    else:
        if a.duration not in ds.ATLAS14_DURATIONS:
            raise PrepError(f"--duration {a.duration!r}: with --pattern atlas14 one of "
                            f"{', '.join(map(str, ds.ATLAS14_DURATIONS))} h")
        if a.temporal is None:
            raise PrepError("--temporal FILE is required with --pattern atlas14")
        if a.quartile is None:
            raise PrepError("--quartile is required with --pattern atlas14 "
                            f"({'|'.join(ds.QUARTILES)})")
        if a.percent is None:
            a.percent = 50
        if a.percent not in ds.PERCENTS:
            raise PrepError(f"--percent {a.percent}: one of 10, 20, ..., 90")
    if a.download:
        if a.lat is None or a.lon is None:
            raise PrepError("--download needs --lat and --lon")
        if not -90.0 <= a.lat <= 90.0:
            raise PrepError(f"--lat {a.lat!r}: from -90 to 90")
        if not -180.0 <= a.lon <= 180.0:
            raise PrepError(f"--lon {a.lon!r}: from -180 to 180")
        if a.pattern == "atlas14" and a.area is None:
            raise PrepError("--download with --pattern atlas14 needs --area (1 to 4, the "
                            "temporal areas of Atlas 14 Volume 8)")
        if a.area is not None and a.area not in (1, 2, 3, 4):
            raise PrepError(f"--area {a.area}: 1, 2, 3 or 4 (Atlas 14 Volume 8)")
    else:
        given = [o for o, v in (("--lat", a.lat), ("--lon", a.lon), ("--area", a.area))
                 if v is not None]
        if given:
            raise PrepError(f"{', '.join(given)}: only with --download")


MAX_START = 1e9    # s: times up to 1e9 s keep steps of 1 s apart in the file and in FLUME


def _seconds(s):
    return str(int(s)) if float(s).is_integer() else repr(float(s))


def _fetch(a, log, open_url):
    """--download: the PFDS file and the temporal file. The facts of what was done."""
    facts = []
    lat, lon = f"{a.lat:.4f}", f"{a.lon:.4f}"
    url = (f"{ds.PFDS_URL}?lat={lat}&lon={lon}&data=depth&units=english&series=pds")
    got = ds.download(a.pfds, "--pfds", url, {"lat": lat, "lon": lon, "data": "depth",
                                               "units": "english", "series": "pds"},
                      open_url, log, check=ds.Pfds)
    facts.append(("pfds_source", f"{'downloaded' if got else 'kept'} {url}"))
    if a.pattern == "atlas14":
        volume = ds.Pfds(a.pfds).volume
        if volume != "8":
            raise PrepError(f"--download --area {a.area}: the temporal files are fetched for "
                            f"Atlas 14 Volume 8 only, and --pfds {a.pfds} is Volume "
                            f"{volume}; give --temporal of that volume without --download")
        url = ds.TEMPORAL_URL.format(area=a.area, hours=int(a.duration))
        got = ds.download(a.temporal, "--temporal", url,
                          {"area": a.area, "hours": int(a.duration)}, open_url, log,
                          check=lambda p: ds.Temporal(p, int(a.duration)))
        facts.append(("temporal_source", f"{'downloaded' if got else 'kept'} {url}"))
    return facts


def _write(path, text):
    try:
        path.write_text(text)
    except OSError as e:
        raise PrepError(f"--out: cannot write {path} ({e})")


def run(a, log=print, open_url=None):
    _check(a)
    facts = []
    if a.download:
        if open_url is None:
            from flume_prep import fetch
            open_url = fetch._open
        facts += _fetch(a, log, open_url)
    pfds = ds.Pfds(a.pfds)
    pfds.check_ari(a.ari)
    hours = a.duration
    label = ds.PFDS_ROW[int(hours)]
    depth_in = pfds.get(label, a.ari)
    notes = []
    if a.pattern == "nrcs":
        depths = ds.nrcs_depths(pfds, a.ari)
        t24, crr = ds.nrcs_curve(depths)
        if np.any(np.diff(crr) < 0.0):
            k = int(np.argmax(np.diff(crr) < 0.0))
            raise PrepError(f"--pfds {a.pfds}: the NEH 630.0407 curve of {a.ari:g} years "
                            f"falls from {t24[k]:.1f} h to {t24[k + 1]:.1f} h "
                            f"({ds.fall_reason(t24[k])}), so a rate would be below 0; "
                            f"NEH gives no rule for it. Use --pattern atlas14")
        t, frac = ds.extract(t24, crr, hours) if hours < 24 else (t24, crr)
        base = 360.0
        for lab, i0, i1 in ds.rises(depths):
            notes.append(f"the incremental intensity rises at {lab}, {i0:.4g} to "
                         f"{i1:.4g} in/h (NEH 630.0406 calls these data unsmoothed)")
    else:
        tf = ds.Temporal(a.temporal, int(hours))
        if tf.volume != pfds.volume:
            raise PrepError(f"--temporal {a.temporal}: Atlas 14 Volume {tf.volume}, and "
                            f"--pfds {a.pfds} is Volume {pfds.volume}")
        t, frac = tf.curve(a.quartile, a.percent, hours)
        base = round((t[1] - t[0]) * 3600.0, 6)
    step = base if a.step is None else a.step
    ratio = step / base
    n = round(hours * 3600.0 / step) if math.isfinite(step) and step > 0 else 0
    if (not math.isfinite(step) or step <= 0.0 or abs(ratio - round(ratio)) > 1e-9
            or abs(n * step - hours * 3600.0) > 1e-6):
        raise PrepError(f"--step {step!r}: a multiple of {base:g} s that divides "
                        f"--duration {hours:g} h")
    k = round(ratio)
    step = k * base                       # the multiple, not a value within 1e-9 of it
    depth_mm = depth_in * ds.MM_PER_IN
    cum = frac[::k] * depth_mm
    ts = np.arange(cum.size) * step       # the times of the curve, k steps of base apart
    rate = np.diff(cum) / (step / 3600.0)

    out = a.out.resolve()
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--out {a.out}: cannot make the directory ({e})")
    rows = ["# Design storm by tools/prepare_design_storm.py: "
            f"{a.ari:g}-year {hours:g}-hour, {depth_mm:.6g} mm, pattern {a.pattern}\n",
            "# time (s)  rate (mm/h), held until the next time\n"]
    if a.start > 0.0:
        rows.append("0 0   # no rain before --start\n")
    for s, r in zip(ts[:-1], rate):
        rows.append(f"{_seconds(a.start + s)} {r:.10g}\n")
    rows.append(f"{_seconds(a.start + ts[-1])} 0   # the storm ends\n")
    today = dt.date.today().isoformat()
    _write(out / "hyetograph.txt", "".join(rows))
    _write(out / "rain.inputs",
        f"# Written by tools/prepare_design_storm.py on {today}\n"
        f"# {a.ari:g}-year {hours:g}-hour design storm from {pfds.title}\n"
        "flume.rain.type = hyetograph\n"
        f"flume.rain.file = \"{out / 'hyetograph.txt'}\"\n"
        "# keep step: each rate is the mean of the interval that follows its time\n"
        "flume.rain.interpolation = step\n")
    i = int(np.argmax(rate))
    lines = [f"date {today}\n", f"pfds {a.pfds.resolve()}\n", f"atlas {pfds.title}\n",
             f"latitude {pfds.lat}\n", f"longitude {pfds.lon}\n"]
    lines += [f"{key} {val}\n" for key, val in facts]
    lines += [f"ari_years {a.ari:g}\n", f"duration_h {hours:g}\n",
              f"depth_in {depth_in:g}\n", f"depth_mm {depth_mm:.6g}\n",
              f"pattern {a.pattern}\n"]
    if a.pattern == "nrcs":
        middle = f", middle {hours:g} h (NEH Example 4-5)" if hours < 24 else ""
        lines.append(f"method NEH 630.0407 nested distribution at 0.1 h{middle}\n")
    else:
        lines += [f"temporal {a.temporal.resolve()}\n", f"temporal_title {tf.title}\n",
                  f"quartile {a.quartile}\n", f"percent {a.percent}\n"]
    lines += [f"step_s {step:g}\n", f"start_s {_seconds(a.start)}\n",
              f"end_s {_seconds(a.start + ts[-1])}\n",
              f"rate_max_mm_h {rate[i]:.6g}\n",
              f"rate_max_from_s {_seconds(a.start + ts[i])}\n"]
    lines += [f"note {x}\n" for x in notes]
    _write(out / "design_storm.txt", "".join(lines))
    for x in notes:
        log(f"prepare_design_storm.py: note: {x}")
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_design_storm.py: {e}")
    print((out / "design_storm.txt").read_text(), end="")


if __name__ == "__main__":
    main()
