#!/usr/bin/env python3
"""Write what NOAA's FLASH showed over a small area, file by file, as a table.

usage: read_flash.py --box LON0 LAT0 LON1 LAT1 --start YYYY-MM-DDTHH:MM
                     --end YYYY-MM-DDTHH:MM --data DIR --out FILE.csv
                     [--download] [--every MIN] [--products NAME ...]

FLASH (Flooded Locations and Simulated Hydrographs) runs over the
conterminous US on cells of 0.01 degree with MRMS radar rain. Its files are
in the NOAA Open Data Dissemination bucket on AWS from 14 October 2020.
This tool reads the cells that touch --box (degrees, west negative) in the
files from --start to --end (UTC, both read), one every --every minutes
(default 10; --end must fall on one of them), and writes one line for each time: for each product the
highest and the lowest value over the cells and the number of cells with a
missing value (below 0). It makes no forecast and no map, and it compares
nothing with FLUME.

--download fetches the files into DIR/<product>/, keeping any file already
there. A file that the bucket does not have leaves its fields empty and is
named on the screen. Without --download a file that is not in DIR stops.

Products (--products; default: CREST_UNITQ SAC_UNITQ HP_UNITQ ARI01H FFG01H):

  CREST_UNITQ SAC_UNITQ HP_UNITQ   highest flow from 30 min before the run of
                                   the model to 12 h after it, over the
                                   drained area, m3/s/km2, of the CREST, SAC
                                   and HP (no infiltration) water balances
  CREST_Q SAC_Q HP_Q               the same as a flow, m3/s
  ARI30M ARI01H ARI03H ARI06H      return period of the rain of the last 30 min,
  ARI12H ARI24H                    1, 3, 6, 12 and 24 h, years (200 at most)
  FFG01H FFG03H FFG06H             rain of the last 1, 3 and 6 h over the flash
                                   flood guidance, percent

The time in a file is its valid time. The archive does not say when a
forecaster could see the file.
"""
import argparse
import datetime as dt
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from flume_prep import mrms
from flume_prep.files import write_whole
from flume_prep.grid import PrepError

# short name: (name in the bucket, step s, GRIB unit, unit written)
SHORT = {
    "CREST_UNITQ": ("FLASH_CREST_MAXUNITSTREAMFLOW", 600, "[m^3/s/km^2]", "m3/s/km2"),
    "SAC_UNITQ": ("FLASH_SAC_MAXUNITSTREAMFLOW", 600, "[m^3/s/km^2]", "m3/s/km2"),
    "HP_UNITQ": ("FLASH_HP_MAXUNITSTREAMFLOW", 600, "[m^3/s/km^2]", "m3/s/km2"),
    "CREST_Q": ("FLASH_CREST_MAXSTREAMFLOW", 600, "[m^3/s]", "m3/s"),
    "SAC_Q": ("FLASH_SAC_MAXSTREAMFLOW", 600, "[m^3/s]", "m3/s"),
    "HP_Q": ("FLASH_HP_MAXSTREAMFLOW", 600, "[m^3/s]", "m3/s"),
    **{f"ARI{h}": (f"FLASH_QPE_ARI{h}", 120, "[years]", "years")
       for h in ("30M", "01H", "03H", "06H", "12H", "24H")},
    **{f"FFG{h}": (f"FLASH_QPE_FFG{h}", 120, "[non-dim]", "percent")
       for h in ("01H", "03H", "06H")},
}
DEFAULT = ("CREST_UNITQ", "SAC_UNITQ", "HP_UNITQ", "ARI01H", "FFG01H")
# the table mrms.read and mrms.download take: name: (step, kind, unit, category)
PRODUCTS = {v[0]: (v[1], "value", v[2], None) for v in SHORT.values()}
MAX_CELLS = 10000
THREADS = 4


def parse(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--box", nargs=4, type=float, required=True,
                   metavar=("LON0", "LAT0", "LON1", "LAT1"))
    p.add_argument("--start", required=True, help="first time, UTC")
    p.add_argument("--end", required=True, help="last time, UTC")
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--every", type=int, default=10, metavar="MIN")
    p.add_argument("--products", nargs="+", default=list(DEFAULT), metavar="NAME")
    return p.parse_args(argv)


def check_box(box):
    if not all(math.isfinite(v) for v in box):
        raise PrepError(f"--box {box}: a value is not finite")
    if not (-180.0 <= box[0] < box[2] <= 180.0 and -90.0 <= box[1] < box[3] <= 90.0):
        raise PrepError(f"--box {box}: must be LON0 LAT0 LON1 LAT1 in degrees with "
                        f"LON0 < LON1 and LAT0 < LAT1")


def times_of(start, end, every, products):
    """The times from start to end, both included, every `every` minutes."""
    if every < 1:
        raise PrepError(f"--every {every}: must be 1 minute or more")
    step = every * 60
    for name in products:
        have = SHORT[name][1]
        if step % have:
            raise PrepError(f"--every {every}: {name} is every {have // 60} min")
        if int(start.timestamp()) % have:
            raise PrepError(f"--start {start:%Y-%m-%dT%H:%M:%S}: {name} is every "
                            f"{have // 60} min from midnight")
    if end < start:
        raise PrepError("--end is before --start")
    if int((end - start).total_seconds()) % step:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M}: not a whole number of --every {every} "
                        f"min after --start")
    n = int((end - start).total_seconds()) // step + 1
    if n * len(products) > mrms.MAX_FILES:
        raise PrepError(f"{n * len(products)} files; at most {mrms.MAX_FILES}")
    return [start + dt.timedelta(seconds=step * i) for i in range(n)]


def window_of(box, transform, shape):
    """The window of cells that touch the box: more than an edge in common.
    The west edge of the files is -129.999996, 0.0004 cell off a hundredth of
    a degree; `eps` is in cells (about 1 m)."""
    c, f, d, eps = transform.c, transform.f, mrms.CELL_DEG, 1e-3
    col0, col1 = math.floor((box[0] - c) / d + eps), math.ceil((box[2] - c) / d - eps)
    row0, row1 = math.floor((f - box[3]) / d + eps), math.ceil((f - box[1]) / d - eps)
    if col0 < 0 or row0 < 0 or col1 > shape[1] or row1 > shape[0]:
        raise PrepError(f"--box {box}: not inside the FLASH grid (longitudes {c:.2f} to "
                        f"{c + shape[1] * d:.2f}, latitudes {f - shape[0] * d:.2f} to {f:.2f})")
    if (col1 - col0) * (row1 - row0) > MAX_CELLS:
        raise PrepError(f"--box {box}: {(col1 - col0) * (row1 - row0)} cells; at most {MAX_CELLS}")
    return SimpleNamespace(col0=col0, row0=row0, ncol=col1 - col0, nrow=row1 - row0,
                           shape=shape, transform=transform)


def fetch(folder, product, t):
    """The file of `product` at `t`, downloaded when it is not there, or
    None when the bucket does not have it (HTTP 404). Any other failure stops."""
    p = mrms.local_file(folder, product, t)
    if p is not None:
        return p
    p = folder / mrms.file_name(product, t)
    try:
        mrms.download(product, t, p, PRODUCTS)
    except PrepError as e:
        if getattr(e.__context__, "code", None) == 404:
            return None
        raise
    return p


def run(a, log=print):
    check_box(a.box)
    for name in a.products:
        if name not in SHORT:
            raise PrepError(f"--products {name}: must be one of {', '.join(SHORT)}")
    if len(set(a.products)) != len(a.products):
        raise PrepError("--products: a name is given twice")
    start, end = mrms.parse_time(a.start, "--start"), mrms.parse_time(a.end, "--end")
    times = times_of(start, end, a.every, a.products)
    if a.out.is_dir():
        raise PrepError(f"--out {a.out} is a directory")
    a.out.unlink(missing_ok=True)       # no table of an earlier run beside a stop
    data, columns, window = a.data.resolve(), {}, None
    for name in a.products:
        product = SHORT[name][0]
        folder = data / product
        if a.download:
            folder.mkdir(parents=True, exist_ok=True)
            with ThreadPoolExecutor(THREADS) as pool:
                files = list(pool.map(lambda t: fetch(folder, product, t), times))
        else:
            files = [mrms.local_file(folder, product, t) for t in times]
            lost = [t for t, p in zip(times, files) if p is None]
            if lost:
                raise PrepError(f"--data {folder}: no file for {len(lost)} of {len(times)} "
                                f"times (first {lost[0]:%Y-%m-%dT%H:%M}); give --download")
        absent = [t for t, p in zip(times, files) if p is None]
        for t in absent:
            log(f"{name}: the bucket has no file of {t:%Y-%m-%dT%H:%M}")
        if len(absent) == len(times):
            raise PrepError(f"{product}: the bucket has no file from --start to --end")
        rows = []
        for t, p in zip(times, files):
            if p is None:
                rows.append(None)
                continue
            if window is None:
                _, tr, shape = mrms.read(p, product, t, products=PRODUCTS)
                window = window_of(a.box, tr, shape)
            v, _, _ = mrms.read(p, product, t, window, PRODUCTS)
            good = v[np.isfinite(v) & (v >= 0.0)]
            rows.append((float(good.max()) if good.size else None,
                         float(good.min()) if good.size else None, int(v.size - good.size)))
        columns[name] = rows
        top = [(r[0], t) for r, t in zip(rows, times) if r is not None and r[0] is not None]
        if top:
            best = max(v for v, _ in top)
            log(f"{name}: highest {best:.4g} {SHORT[name][3]}, first at "
                f"{next(t for v, t in top if v == best):%Y-%m-%dT%H:%M} UTC")
        else:
            log(f"{name}: no value over the box")

    def cell(v):
        return "" if v is None else f"{v:.6g}"
    lines = [f"# FLASH over {a.box[0]:g} {a.box[1]:g} {a.box[2]:g} {a.box[3]:g}: "
             f"{window.ncol} x {window.nrow} cells of 0.01 degree; highest, lowest and "
             f"number missing\n",
             "# units: " + ", ".join(f"{n} {SHORT[n][3]}" for n in a.products) + "\n",
             "time_utc," + ",".join(f"{n}_max,{n}_min,{n}_missing" for n in a.products) + "\n"]
    for i, t in enumerate(times):
        w = [f"{t:%Y-%m-%dT%H:%M:%S}Z"]
        for n in a.products:
            r = columns[n][i]
            w += ["", "", ""] if r is None else [cell(r[0]), cell(r[1]), str(r[2])]
        lines.append(",".join(w) + "\n")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    write_whole(a.out, lambda f: f.write("".join(lines)))
    log(f"wrote {a.out}: {len(times)} times")
    return a.out


def main(argv=None):
    try:
        run(parse(argv))
    except PrepError as e:
        sys.exit(f"read_flash.py: {e}")


if __name__ == "__main__":
    main()
