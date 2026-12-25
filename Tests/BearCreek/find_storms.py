#!/usr/bin/env python3
"""Find the rain floods in the record of a case's gauge, by one rule (README.md).

    find_storms.py --case DIR --data DIR [--download] [--count N]
                   [--first-year Y] [--last-year Y] [--table FILE]

--case is a case of prepare_bear_creek.py (its case.txt and capacity.asc
give the gauge and the basin). --data holds the discharge of each year (USGS
Water Data APIs), the AORC rain and the snow water equivalent of the
National Water Model retrospective v3.0; --download fetches what is missing
(about 20 MB a storm looked at). The discharge of a year is fetched once:
delete the file of the present year to bring it up to date.

The rule:

 1. The rise at a time is the discharge less the lowest of the 48 h before.
    Peaks are taken from the highest rise down, each more than 7 days from
    every peak taken before it.
 2. The window of a peak is the 180 h from 00:00 UTC four days before its
    day (UTC): that of the storm of September 2013 in the case.
 3. A peak is left out, with the reason, if its window goes past an end of
    the model's archive (February 1979 to 1 February 2023: no starting
    moisture for the case), if the record has a step above 1 h in the window, or if the
    basin mean of the snow water equivalent is above 1 mm at the start or
    the end of the window (snowmelt, which FLUME does not model).
 4. The first N that are left are the storms.

Each line gives the peak and its rise, the flow at the start of the window,
the volume above that flow in mm over the basin, the AORC rain, their
ratio, the largest basin-mean rain in an hour, and the snow. Needs numpy,
rasterio, pyproj and the tools of the repository.
"""
import argparse
import datetime as dt
import json
import sys
import warnings
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import aorc, moisture, usgs  # noqa: E402
from flume_prep.basin_scores import read_kv  # noqa: E402
from flume_prep.fetch import _open  # noqa: E402
from flume_prep.files import write_whole  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

PROG = "find_storms.py"
UTC = dt.timezone.utc
HOUR = 3600.0
BEFORE_H = 48.0                    # the rise is above the lowest flow of these hours
APART_D = 7.0                      # days between two peaks
DAYS_BEFORE, WINDOW_H = 4, 180     # the window: from 00:00 UTC of this many days before
SNOW_MM = 1.0
GAP_H = 1.0
FETCHES = 6                        # files fetched at a time
SNOW = "SNEQV"
SNOW_URL = f"{moisture.RETRO_URL}/CONUS/zarr/ldasout.zarr"
SNOW_FIRST = dt.datetime(1979, 2, 1, 3, tzinfo=UTC)      # time 0 of the store
SNOW_TIME = "hours since 1979-02-01T03:00:00"


def rises(t, q, before=BEFORE_H * HOUR):
    """q less its lowest value over [t - before, t], for rising times t (s)."""
    low, wait = np.empty(len(q)), deque()
    for i, v in enumerate(q):
        while wait and q[wait[-1]] >= v:
            wait.pop()
        wait.append(i)
        while t[wait[0]] < t[i] - before:
            wait.popleft()
        low[i] = q[wait[0]]
    return q - low


def peaks(t, rise, apart=APART_D * 24 * HOUR):
    """Indices of the highest rises, highest first, each more than `apart` s
    from those before it; of equal rises the first in time comes first."""
    left = np.ones(len(t), bool)
    order = np.argsort(-rise, kind="stable")
    for i in order:
        if rise[i] <= 0.0:
            return
        if left[i]:
            yield int(i)
            left &= np.abs(t - t[i]) > apart


def window_of(peak):
    """(start, end) of the window of a peak at the UTC time `peak`."""
    day = dt.datetime(peak.year, peak.month, peak.day, tzinfo=UTC)
    start = day - dt.timedelta(days=DAYS_BEFORE)
    return start, start + dt.timedelta(hours=WINDOW_H)


def largest_step(t, lo, hi):
    """The longest time (h) without a value from lo to hi, ends included."""
    w = t[(t >= lo) & (t <= hi)]
    return float(np.diff(np.concatenate([[lo], w, [hi]])).max()) / HOUR


def left_out(start, end, step):
    """Why a window cannot be a case, before its rain and snow are read, or None."""
    if start < SNOW_FIRST:
        return "before_the_moisture_archive"
    if end > moisture.RETRO_LAST:
        return "past_the_moisture_archive"
    return f"gap_of_{step:.2f}_h" if step > GAP_H else None


def volume_mm(t, q, lo, hi, km2):
    """Volume above the first flow in [lo, hi], straight lines between values."""
    k = (t >= lo) & (t <= hi)
    tt, e = t[k], q[k] - q[k][0]
    return float(np.sum(0.5 * (e[1:] + e[:-1]) * np.diff(tt))) / (km2 * 1.0e3)


def record(data, site, first, last, download, log=print):
    """(t, q): every instantaneous discharge (s since 1970, m3/s) of the years."""
    folder, epoch = data / "usgs", dt.datetime(1970, 1, 1, tzinfo=UTC)
    ts, qs = [], []
    for y in range(first, last + 1):
        a = dt.datetime(y, 1, 1, tzinfo=UTC)
        b = dt.datetime(y, 12, 31, 23, 59, tzinfo=UTC)
        path = folder / usgs.record_name(site, usgs.DISCHARGE, a, b)
        if not path.is_file():
            if not download:
                raise PrepError(f"{path} is missing: run with --download")
            folder.mkdir(parents=True, exist_ok=True)
            usgs.download(site, usgs.DISCHARGE, a, b, path, log)
        rec = usgs.without_removed(usgs.load(path, site, usgs.DISCHARGE, a, b))
        t, q, _, _ = usgs.series(rec, path, epoch)
        ts += t
        qs += q
    return np.array(ts), np.array(qs)


def basin_points(case):
    """(lon, lat, x, y) of the basin's cell centres, x and y on the National
    Water Model's grid, and the area (km2)."""
    from pyproj import Transformer
    kv = read_kv(case / "case.txt")
    with open(case / "capacity.asc") as f:
        head = dict(f.readline().split() for _ in range(5))
        cap = np.loadtxt(f, ndmin=2)
    cell = float(head["cellsize"])
    r, c = np.nonzero(cap == 0.0)      # rows north first; 0 inside the basin
    if not r.size:
        raise PrepError(f"{case}/capacity.asc: no cell of the basin (capacity 0)")
    x = float(head["xllcorner"]) + (c + 0.5) * cell
    y = float(head["yllcorner"]) + (cap.shape[0] - r - 0.5) * cell
    lon, lat = Transformer.from_crs(kv["crs"], 4326, always_xy=True).transform(x, y)
    nx, ny = Transformer.from_crs(kv["crs"], moisture.NWM_CRS, always_xy=True).transform(x, y)
    return kv, (lon, lat, nx, ny), r.size * cell * cell / 1e6


def cells_of(col, row):
    """The distinct (row, col) and the share of the points in each."""
    rc, n = np.unique(np.c_[np.floor(row), np.floor(col)].astype(int), axis=0,
                      return_counts=True)
    return rc, n / n.sum()


class _Cells:
    """The window of AORC cells around the basin, as aorc.Store.read takes it."""

    def __init__(self, rc):
        self.row0, self.col0 = rc.min(axis=0)
        self.nrow, self.ncol = rc.max(axis=0) - rc.min(axis=0) + 1


def rain(folder, lon, lat, start, end, download, log=print):
    """Basin-mean AORC rain (mm) of each hour of (start, end]."""
    hours, out, stores = aorc.hours(start, end), [], {}
    for y in sorted({aorc.year_of(t) for t in hours}):
        if download:
            aorc.download_meta(folder, y, log)
        s = aorc.Store(folder, y)
        col, row = ~s.transform * (lon, lat)
        rc, w = cells_of(col, row)
        cells = _Cells(rc)
        if download:
            names = s.chunks([s.index(t) for t in hours if aorc.year_of(t) == y], cells)
            at_once(lambda n, y=y: aorc.download_chunks(folder, y, [n], log), names)
        stores[y] = (s, cells, (rc[:, 0] - cells.row0) * cells.ncol + rc[:, 1] - cells.col0, w)
    for t in hours:
        s, cells, k, w = stores[aorc.year_of(t)]
        out.append(float(s.read(t, cells)[k] @ w))
    return np.array(out)


def snow_mm(folder, x, y, when, download, log=print):
    """Basin-mean snow water equivalent (mm) of the retrospective at `when`."""
    import rasterio
    from rasterio.windows import Window
    root = folder / "ldasout.zarr"
    names = [".zgroup", f"{SNOW}/.zarray", f"{SNOW}/.zattrs", "time/.zattrs"]

    def have(name):
        p = root / name
        if not p.is_file():
            if not download:
                raise PrepError(f"{p} is missing: run with --download")
            log(f"NWM {name}")
            raw = _open(f"{SNOW_URL}/{name}", timeout=180)
            p.parent.mkdir(parents=True, exist_ok=True)
            write_whole(p, lambda f: f.write(raw), "wb")
        return p
    group, meta, attrs, times = (have(n) for n in names)
    meta, attrs, times = (json.loads(p.read_text()) for p in (meta, attrs, times))
    if times.get("units") != SNOW_TIME or attrs.get("units") != "kg m-2":
        raise PrepError(f"{root}: time in {times.get('units')!r} and {SNOW} in "
                        f"{attrs.get('units')!r}, not {SNOW_TIME!r} and 'kg m-2'")
    nt, ny, nx = meta["shape"]
    if (ny, nx) != (moisture.NWM_NY, moisture.NWM_NX):
        raise PrepError(f"{root}: {SNOW} of {ny} x {nx} cells")
    k, part = divmod((when - SNOW_FIRST).total_seconds(), moisture.RETRO_STEP_H * HOUR)
    if part or not 0 <= k < nt:
        raise PrepError(f"{root}: no snow at {when:%Y-%m-%dT%H:%M} UTC")
    k = int(k)
    south = moisture.NWM_NORTH - 1000.0 * moisture.NWM_NY       # rows of the store: south first
    rc, w = cells_of((x - moisture.NWM_WEST) / 1000.0, (y - south) / 1000.0)
    (r0, c0), (r1, c1) = rc.min(axis=0), rc.max(axis=0)
    ct, cy, cx = meta["chunks"]
    at_once(have, [f"{SNOW}/{k // ct}.{i}.{j}" for i in range(r0 // cy, r1 // cy + 1)
                   for j in range(c0 // cx, c1 // cx + 1)])
    with warnings.catch_warnings():
        # the array has no geotransform, which rasterio warns of
        warnings.simplefilter("ignore", rasterio.errors.NotGeoreferencedWarning)
        with rasterio.open(f'ZARR:"{root}":/{SNOW}:{k}') as f:
            a = f.read(1, window=Window(c0, r0, c1 - c0 + 1, r1 - r0 + 1))
    v = a[rc[:, 0] - r0, rc[:, 1] - c0].astype(float)
    if (v == attrs["missing_value"]).any():
        raise PrepError(f"{root}: missing snow in the basin at {when:%Y-%m-%dT%H:%M} UTC")
    return float((v * attrs["scale_factor"] + attrs["add_offset"]) @ w)


def at_once(call, items):
    """call(item) for each, FETCHES at a time; the first error is raised."""
    with ThreadPoolExecutor(FETCHES) as pool:
        list(pool.map(call, items))


def fail(msg):
    sys.exit(f"{PROG}: {msg}")


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Rain floods of a gauge's record.")
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--count", type=int, default=9, help="storms to find (default 9)")
    p.add_argument("--first-year", type=int, default=1986,
                   help="a year with values of the gauge (default 1986)")
    p.add_argument("--last-year", type=int, default=2026)
    p.add_argument("--table", type=Path, help="also write the table to this file")
    a = p.parse_args(argv)
    if a.count < 1:
        fail(f"--count {a.count}: must be at least 1")
    if not 1979 <= a.first_year <= a.last_year <= dt.datetime.now(UTC).year:
        fail(f"--first-year {a.first_year} --last-year {a.last_year}: from 1979 to this year, "
             "in order")
    quiet = lambda *_: None  # noqa: E731
    try:
        kv, (lon, lat, x, y), km2 = basin_points(a.case)
        t, q = record(a.data, kv["gauge"].split()[0], a.first_year, a.last_year, a.download)
        rise = rises(t, q)
        lines = ["peak_utc peak_m3_s rise_m3_s start_m3_s event_mm rain_mm ratio "
                 "wettest_hour_mm snow_start_mm snow_end_mm storm"]
        print(lines[0])
        found = 0
        for i in peaks(t, rise):
            when = dt.datetime.fromtimestamp(t[i], UTC)
            start, end = window_of(when)
            lo, hi = start.timestamp(), end.timestamp()
            step = largest_step(t, lo, hi)
            head = f"{when:%Y-%m-%dT%H:%M} {q[i]:.1f} {rise[i]:.1f}"
            why = left_out(start, end, step)
            if why:
                lines.append(f"{head} - - - - - - - no:{why}")
                print(lines[-1], flush=True)
                continue
            r = rain(a.data / "aorc", lon, lat, start, end, a.download, quiet)
            snow = [snow_mm(a.data / "nwm", x, y, w, a.download, quiet) for w in (start, end)]
            mm = volume_mm(t, q, lo, hi, km2)
            ok = max(snow) <= SNOW_MM
            found += ok
            ratio = f"{mm / r.sum():.3f}" if r.sum() > 0.0 else "-"
            lines.append(f"{head} {q[t >= lo][0]:.1f} {mm:.2f} {r.sum():.1f} {ratio} "
                         f"{r.max():.1f} {snow[0]:.1f} {snow[1]:.1f} "
                         f"{found if ok else 'no:snow'}")
            print(lines[-1], flush=True)
            if found == a.count:
                break
    except PrepError as e:
        fail(str(e))
    if found < a.count:
        print(f"{PROG}: {found} storms found, not {a.count}: no peak is left", file=sys.stderr)
    if a.table:
        a.table.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
