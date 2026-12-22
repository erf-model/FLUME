#!/usr/bin/env python3
"""Set the storm rain of a prepared case beside the daily rain gauges of
GHCN-Daily that lie on its rain grid (README.md).

    check_rain_gauges.py --case DIR --ghcnd DIR [--download] [--table FILE]

--case is a directory that prepare_north_clear_creek.py or
prepare_bear_creek.py wrote with --window storm. --ghcnd holds
ghcnd-stations.txt and one <station>.csv per station; with --download the
script fetches what is missing there from NOAA NCEI (the station list is
about 11 MB).

For each station on the rain grid the script adds up the daily
precipitation (PRCP) of the 8 dates from 9 to 16 September 2013 and the
multi-day totals reported on them (MDPR, over the DAPR days that end on
its date), and reads the case's rain, summed over the run, at the
station's cell. A station is used when its daily values and multi-day
totals cover each of the 8 dates once and no total reaches before 9
September. A value with a quality flag is no report. Printed: one line
per station used, then the counts of stations, the mean of the gauges,
the mean of the case's rain at them and their ratio.

Limits. Most stations are of volunteer observers (CoCoRaHS, read near
07:00 local time), so the 8 dates run from about 13:00 UTC on 8 September
to 13:00 UTC on 16 September, not the case's 00:00 UTC on 9 September to
12:00 UTC on 16 September. A gauge is a point and the case's rain a cell
of AORC (about 1 km). A station of the list with no file at NCEI (HTTP
404) is left out and counted; any other failed download stops the script. Needs numpy, and pyproj for the station positions.
"""
import argparse
import csv
import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep.grid import PrepError, read_asc  # noqa: E402

PROG = "check_rain_gauges.py"
NCEI = "https://www.ncei.noaa.gov"
STATIONS = NCEI + "/pub/data/ghcn/daily/ghcnd-stations.txt"
ACCESS = NCEI + "/data/global-historical-climatology-network-daily/access/"
DATES = tuple(f"2013-09-{d:02d}" for d in range(9, 17))


def fail(msg):
    print(f"{PROG}: FAIL: {msg}")
    sys.exit(1)


def station_of(line):
    """(id, latitude, longitude, name) of a line of ghcnd-stations.txt (fixed
    columns: id 1-11, latitude 13-20, longitude 22-30, name 42-71)."""
    try:
        return line[:11], float(line[12:20]), float(line[21:30]), line[41:71].strip()
    except ValueError:
        raise PrepError(f"ghcnd-stations.txt: not a station line: {line.rstrip()!r}")


def reported(row, name):
    """The value of element `name` in a row of a station's csv, as text; ""
    for no report or a value with a quality flag (the second field of
    <name>_ATTRIBUTES)."""
    v = (row.get(name) or "").strip()
    flags = (row.get(name + "_ATTRIBUTES") or "").split(",")
    return "" if len(flags) > 1 and flags[1].strip() else v


def storm_total(rows, dates=DATES):
    """(dates covered, mm, clean) of a station over `dates`, which follow one
    another day by day, from the rows of its csv ({DATE, PRCP, DAPR, MDPR and
    their _ATTRIBUTES}; PRCP and MDPR in tenths of mm). A daily value covers
    its date; a multi-day total covers the DAPR dates that end on its own.
    `clean` is False when a total has no day count, reaches before the first
    date, or covers a date that is covered already."""
    by_date = {r.get("DATE"): r for r in rows}
    covered, total, clean = [False] * len(dates), 0.0, True
    for k, d in enumerate(dates):
        r = by_date.get(d) or {}
        p, m, n = reported(r, "PRCP"), reported(r, "MDPR"), reported(r, "DAPR")
        try:
            span = []
            if p:
                total += float(p) / 10.0
                span = [k]
            if m:
                total += float(m) / 10.0
                days = int(n) if n else 0
                first = k - days + 1
                if days < 1 or first < 0 or p:
                    clean = False
                span = list(range(max(first, 0), k + 1))
        except ValueError:
            raise PrepError(f"{d}: PRCP {p!r}, MDPR {m!r} or DAPR {n!r} is not a number")
        for c in span:
            clean = clean and not covered[c]
            covered[c] = True
    return sum(covered), total, clean


def used(days, clean, dates=DATES):
    """Whether a station's storm total covers each date once."""
    return clean and days == len(dates)


def case_rain(case):
    """Header and the rain of the case summed over its run (mm), on its rain
    cells, row 0 = south."""
    folder = Path(case) / "rain" / "rain"
    rows = [w for w in (line.split("#")[0].split()
                        for line in (folder / "index.txt").read_text().splitlines())
            if len(w) >= 2]
    if len(rows) < 2:
        raise PrepError(f"{folder / 'index.txt'}: fewer than 2 rain grids")
    times = [float(w[0]) for w in rows]
    total, head = None, None
    for n, w in enumerate(rows[:-1]):           # a grid holds from its time to the next
        head, a = read_asc(folder / w[1])
        part = a * (times[n + 1] - times[n]) / 3600.0
        total = part if total is None else total + part
    return head, total[::-1]                    # read_asc gives the north row first


def value_at(head, grid, x, y):
    """The value of `grid` (row 0 = south) at the point (x, y), or None
    outside it."""
    i = int(np.floor((x - head["xllcorner"]) / head["cellsize"]))
    j = int(np.floor((y - head["yllcorner"]) / head["cellsize"]))
    if not (0 <= i < grid.shape[1] and 0 <= j < grid.shape[0]):
        return None
    return float(grid[j, i])


def fetch(url, path):
    """Download `url` to `path`. False when the server has no such file
    (HTTP 404); any other failure stops."""
    try:
        data = urllib.request.urlopen(url, timeout=300).read()
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return False
        raise PrepError(f"download of {url} failed: {e}")
    except (urllib.error.URLError, OSError) as e:
        raise PrepError(f"download of {url} failed: {e}")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return True


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Daily rain gauges beside a case's rain.")
    p.add_argument("--case", required=True, type=Path)
    p.add_argument("--ghcnd", required=True, type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--table", type=Path, help="also write the table to this file")
    a = p.parse_args(argv)
    from pyproj import Transformer
    try:
        if not (a.case / "case.txt").is_file():
            fail(f"--case {a.case}: no case.txt there")
        kv = {}
        for line in (a.case / "case.txt").read_text().splitlines():
            w = line.split(None, 1)
            if len(w) == 2:
                kv[w[0]] = w[1]
        if kv.get("window") != "storm":
            fail(f"{a.case}: not a case of --window storm (the 8 dates are the storm's)")
        if "crs" not in kv:
            fail(f"--case {a.case}: case.txt has no crs")
        head, rain = case_rain(a.case)
        to_xy = Transformer.from_crs(4326, kv["crs"], always_xy=True).transform
        listing = a.ghcnd / "ghcnd-stations.txt"
        if not listing.is_file():
            if not a.download:
                fail(f"{listing} is missing: run with --download")
            if not fetch(STATIONS, listing):
                fail(f"{STATIONS}: not found (HTTP 404)")
        lines = ["station gauge_mm case_mm case_over_gauge x y name"]
        pairs, on_grid, no_file, incomplete = [], 0, 0, 0
        for line in listing.read_text().splitlines():
            if not line.startswith("US"):
                continue
            sid, lat, lon, name = station_of(line)
            x, y = to_xy(lon, lat)
            here = value_at(head, rain, x, y)
            if here is None:
                continue
            on_grid += 1
            f = a.ghcnd / f"{sid}.csv"
            gone = a.ghcnd / f"{sid}.404"         # the list names it, NCEI has no file
            if gone.is_file():
                no_file += 1
                continue
            if not f.is_file():
                if not a.download:
                    fail(f"{f} is missing: run with --download")
                if not fetch(ACCESS + f"{sid}.csv", f):
                    gone.write_text("")
                    no_file += 1
                    continue
            with open(f, newline="", encoding="utf-8") as fh:
                days, g, clean = storm_total(list(csv.DictReader(fh)))
            if not used(days, clean):
                incomplete += 1
                continue
            if g <= 0.0:
                fail(f"{f}: a storm total of {g} mm")
            pairs.append((g, here))
            lines.append(f"{sid} {g:.1f} {here:.1f} {here / g:.2f} {x:.0f} {y:.0f} {name}")
    except (PrepError, OSError, csv.Error, UnicodeDecodeError) as e:
        fail(str(e))
    if not pairs:
        fail("no station with a storm total on the rain grid")
    g, c = np.array(pairs).T
    lines.append(f"stations_on_grid {on_grid} no_file {no_file} without_the_8_dates {incomplete} "
                 f"used {len(pairs)}")
    lines.append(f"stations {len(pairs)} gauge_mean_mm {g.mean():.1f} case_mean_mm {c.mean():.1f} "
                 f"ratio_of_means {c.mean() / g.mean():.3f} median_ratio {np.median(c / g):.3f}")
    print("\n".join(lines))
    if a.table:
        a.table.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
