#!/usr/bin/env python3
"""The evaporation table and the capacity grid for a long warm-up of the soil
stores of a case with tools/prepare_soil_start.py (README.md).

    prepare_warm_up.py --case DIR --data DIR [--download] --start DAY --end DAY
                       --out DIR

Writes into --out:
  evaporation.txt    times (s from 00:00 UTC of --start) and rates (mm/h), one
                     for each day to --end, which it does not hold: the daily
                     grass reference evapotranspiration of gridMET, mean of its
                     points inside the basin, spread evenly over the day. The
                     last line, at --end, repeats the last rate. For
                     --evaporation-file.
  soil_capacity.asc  the soil layer of the case, and 0 outside the basin. No
                     rain falls there in the run, so no water may start there:
                     with no layer the tool leaves both stores empty. For
                     --capacity.
gridMET is read for the days of the warm-up, one file for each point. A file
whose days are not all there stops the script; --download fetches it again. The
case may be one of --seal-streams: its stream cells keep their capacity of 0.
Needs numpy, and pyproj with --download.
"""
import argparse
import datetime as dt
import http.client
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "tools")]
import fit_dry_weather as dry  # noqa: E402
from flume_prep import basin_scores as scores  # noqa: E402
from flume_prep.files import temporary  # noqa: E402
from flume_prep.grid import PrepError, read_asc  # noqa: E402

PROG = "prepare_warm_up.py"
FIRST = dt.date(1979, 1, 1)
DAY_S = 86400


def day(text):
    return dt.date.fromisoformat(text)


def write_table(path, start, rates):
    """One line for each day's rate (mm/h), and the last one again at the end."""
    lines = [f"# gridMET daily grass reference evapotranspiration, basin mean, t = 0 at "
             f"{start}T00:00 UTC", "# time (s)  rate (mm/h), held until the next time"]
    lines += [f"{n * DAY_S} {r:.6f}" for n, r in enumerate([*rates, rates[-1]])]
    path.write_text("\n".join(lines) + "\n")


def write_capacity(path, case):
    """soil_capacity.asc of the case with 0 outside the basin; its basin mean, mm."""
    _, canopy = read_asc(case / "capacity.asc")
    _, soil = read_asc(case / "soil_capacity.asc")
    inside = np.asarray(canopy) == 0.0      # the canopy keeps the rain off the rest
    soil = np.asarray(soil)
    if soil.shape != inside.shape or not inside.any():
        raise PrepError(f"{case}: capacity.asc and soil_capacity.asc do not match")
    head = (case / "soil_capacity.asc").read_text().splitlines()[:5]
    rows = [" ".join(f"{v:.17g}" for v in row) for row in np.where(inside, soil, 0.0)]
    path.write_text("\n".join(head + rows) + "\n")
    return float(soil[inside].mean())


def whole(path, days, factor):
    """True if the gridMET file is there with all of `days`."""
    try:
        dry.read_gridmet([path], days, factor)
    except (PrepError, ValueError, IndexError):
        return False
    return True


def fetch(url, path, days, factor):
    """The gridMET file at `path`, unless a whole one is there; none that lacks a day is kept."""
    if whole(path, days, factor):
        return
    path.unlink(missing_ok=True)
    dry.fetch(url, path)
    if not whole(path, days, factor):
        path.unlink()
        raise PrepError(f"gridMET did not give every day from {days[0]} to {days[-1]}: the last "
                        "ones may not be out yet, or the download stopped")


def run(a):
    if not FIRST <= a.start < a.end:
        raise PrepError(f"--start {a.start} --end {a.end}: from {FIRST} (gridMET), rising")
    for p in (a.out, a.data):
        if p.exists() and not p.is_dir():
            raise PrepError(f"{p}: an existing file, not a directory")
    if a.out.exists() and a.out.samefile(a.case):
        raise PrepError("--out is the case: its soil_capacity.asc would be replaced")
    kv = scores.read_kv(a.case / "case.txt")
    for name in ("gauge", "soil_water"):
        if name not in kv:
            raise PrepError(f"{a.case / 'case.txt'} has no line {name}: not a case of --soil-water")
    site = kv["gauge"].split()[0].split("-")[-1]
    last = a.end - dt.timedelta(1)
    days = [a.start + dt.timedelta(n) for n in range((a.end - a.start).days)]
    span = f"{a.start}_{last}"
    listed = a.data / f"gridmet_points_{site}_{span}.txt"
    name, factor = dry.VARIABLES["pet"]
    if a.download:
        inside = np.asarray(read_asc(a.case / "capacity.asc")[1]) == 0.0
        points = dry.basin_points(a.case, kv, inside)
        a.data.mkdir(parents=True, exist_ok=True)
        jobs = [(dry.GRIDMET.format("pet", name, *p, a.start, last),
                 dry.point_file(a.data, "pet", site, span, p)) for p in points]
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda j: fetch(*j, days, factor), jobs))
        listed.write_text("".join(f"{la:.4f} {lo:.4f}\n" for la, lo in points))
    points = dry.read_points(listed)
    mm = dry.read_gridmet([dry.point_file(a.data, "pet", site, span, p) for p in points], days,
                          factor)
    a.out.mkdir(parents=True, exist_ok=True)
    table, capacity = a.out / "evaporation.txt", a.out / "soil_capacity.asc"
    with temporary(table) as t, temporary(capacity) as c:   # both or none
        write_table(t, a.start, mm / 24.0)
        mean = write_capacity(c, a.case)
        t.replace(table)
        c.replace(capacity)
    print(f"days {mm.size} from {a.start} to {last}, gridmet_points {len(points)}\n"
          f"evaporation_mm {mm.sum():.1f} mm_a_day mean {mm.mean():.3f} least {mm.min():.3f} "
          f"most {mm.max():.3f}\nbasin_capacity_mm {mean:.1f}")


def main(argv=None):
    p = argparse.ArgumentParser(prog=PROG, description="Evaporation and capacity for a long "
                                                       "warm-up of the soil stores.")
    p.add_argument("--case", required=True, type=Path, help="a case of prepare_bear_creek.py "
                                                            "--soil-water")
    p.add_argument("--data", required=True, type=Path, help="the folder of the downloads")
    p.add_argument("--download", action="store_true", help="fetch what is not in --data")
    p.add_argument("--start", required=True, type=day, metavar="YYYY-MM-DD")
    p.add_argument("--end", required=True, type=day, metavar="YYYY-MM-DD",
                   help="the first day after the warm-up")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args(argv)
    scores.PROG = PROG
    try:
        run(a)
    except (PrepError, OSError, http.client.HTTPException) as e:
        print(f"{PROG}: FAIL: {e or type(e).__name__}")
        sys.exit(1)


if __name__ == "__main__":
    main()
