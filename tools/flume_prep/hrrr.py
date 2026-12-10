"""HRRR forecast rain as gridded rain for FLUME.

The High-Resolution Rapid Refresh (HRRR) of NOAA is a 3 km forecast model
over the conterminous US, started every hour. Its files are on the NOAA
Open Data Dissemination bucket on AWS from 2014-07-30
(https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.YYYYMMDD/conus/). Two
steps of rain are taken, both the total precipitation (APCP, kg m-2 = mm)
of one interval:

- 60 minutes: the message '{h-1}-{h} hour acc fcst' of
  hrrr.tCCz.wrfsfcfHH.grib2, the depth of forecast hour h;
- 15 minutes: the message '{m-15}-{m} min acc fcst' of
  hrrr.tCCz.wrfsubhfHH.grib2, HH the hour that holds minute m; these are
  in the files from 2 December 2020 (HRRR version 4) on, to 18 h.

Only the rain message is fetched, by a byte range read from the .idx file
beside the GRIB2 file: about 0.5 MB in place of 130 MB. Each message is
checked when it is read: the element, the unit, the reference time (the
cycle), the start of its interval (GRIB_FORECAST_SECONDS) and its end
(GRIB_VALID_TIME), and cells of 3 km.

A member is one cycle. Members of a time-lagged ensemble are successive
cycles over the same period: the newest cycle and those 1, 2, ... hours
before it, each read at the leads that cover the period.
"""
import datetime as dt
import re

import numpy as np
from affine import Affine

from .files import write_whole
from .grid import PrepError

BUCKET = "https://noaa-hrrr-bdp-pds.s3.amazonaws.com"
FIRST_DAY = dt.datetime(2014, 7, 30, tzinfo=dt.timezone.utc)   # first day in the bucket
SUBHOURLY_FROM = dt.datetime(2020, 12, 2, tzinfo=dt.timezone.utc)   # 15-min APCP from here
CELL_M = 3000.0
MAX_LEAD_H = 48            # the longest HRRR forecast (00, 06, 12 and 18 UTC since v4)
MAX_SUBHOURLY_LEAD_H = 18  # the 15-minute files (wrfsubhf) stop at f18 in every cycle
MAX_MEMBERS = 24
UNIT = "[kg/(m^2)]"
# step in minutes: (file kind, label of one interval ending at minute m of the forecast)
STEPS = {
    60: ("wrfsfc", lambda m: f"{m // 60 - 1}-{m // 60} hour acc fcst"),
    15: ("wrfsubh", lambda m: f"{m - 15}-{m} min acc fcst"),
}


def check_cycle(t, what="--hrrr"):
    if t.minute or t.second or t.microsecond:
        raise PrepError(f"{what} {t:%Y-%m-%dT%H:%M}: an HRRR cycle starts on a whole hour")
    if t < FIRST_DAY:
        raise PrepError(f"{what} {t:%Y-%m-%dT%H:%M}: the HRRR bucket starts on "
                        f"{FIRST_DAY:%Y-%m-%d}")
    if t > dt.datetime.now(dt.timezone.utc):
        raise PrepError(f"{what} {t:%Y-%m-%dT%H:%M}: in the future")


def intervals(cycle, start, end, step):
    """The rain intervals of one cycle that cover (start, end]: a list of
    (t0, t1, file lead hour, message label), each `step` minutes long."""
    if step not in STEPS:
        raise PrepError(f"--hrrr-step {step}: 60 or 15 (minutes)")
    if start < cycle:
        raise PrepError(f"--start {start:%Y-%m-%dT%H:%M} is before the HRRR cycle "
                        f"{cycle:%Y-%m-%dT%H:%M}, which has no rain before it starts")
    d = dt.timedelta(minutes=step)
    for t, what in ((start, "--start"), (end, "--end")):
        if (t - cycle) % d:
            raise PrepError(f"{what} {t:%Y-%m-%dT%H:%M:%S}: not on the {step}-minute steps of "
                            f"the HRRR cycle {cycle:%Y-%m-%dT%H:%M}")
    if step == 15 and cycle < SUBHOURLY_FROM:
        raise PrepError(f"--hrrr-step 15: the HRRR files hold 15-minute rain from "
                        f"{SUBHOURLY_FROM:%Y-%m-%d} (HRRR version 4); the cycle "
                        f"{cycle:%Y-%m-%dT%H:%M} is earlier, use --hrrr-step 60")
    m0 = int((start - cycle) / d) * step
    m1 = int((end - cycle) / d) * step
    if m1 > 60 * MAX_LEAD_H:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M} is {m1 / 60:g} h after the HRRR cycle "
                        f"{cycle:%Y-%m-%dT%H:%M}; HRRR forecasts are at most {MAX_LEAD_H} h")
    if step == 15 and m1 > 60 * MAX_SUBHOURLY_LEAD_H:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M} is {m1 / 60:g} h after the HRRR cycle "
                        f"{cycle:%Y-%m-%dT%H:%M}; the 15-minute rain of HRRR goes to "
                        f"{MAX_SUBHOURLY_LEAD_H} h, use --hrrr-step 60")
    label = STEPS[step][1]
    return [(cycle + dt.timedelta(minutes=m - step), cycle + dt.timedelta(minutes=m),
             -(-m // 60), label(m)) for m in range(m0 + step, m1 + 1, step)]


def file_url(cycle, step, lead):
    kind = STEPS[step][0]
    return f"{BUCKET}/hrrr.{cycle:%Y%m%d}/conus/hrrr.t{cycle:%H}z.{kind}f{lead:02d}.grib2"


def file_name(cycle, step, t1):
    """The local file of the rain message of the interval ending at `t1`."""
    m = int((t1 - cycle).total_seconds()) // 60
    return f"hrrr.{cycle:%Y%m%d}.t{cycle:%H}z.apcp{step:02d}m.m{m:04d}.grib2"


def byte_range(idx_text, label, where):
    """The byte range of the APCP message `label` in a GRIB2 file, from its .idx."""
    lines = [ln for ln in idx_text.splitlines() if ln.strip()]
    starts = []
    for ln in lines:
        f = ln.split(":")
        if len(f) < 7 or not f[1].isdigit():
            raise PrepError(f"{where}: not an index of a GRIB2 file (line {ln[:80]!r})")
        starts.append(int(f[1]))
    want = f":APCP:surface:{label}:"
    hits = [i for i, ln in enumerate(lines) if want in ln + ":"]
    if len(hits) == 2 and label.startswith("0-"):
        # files of 2014-2016 list the hour from the cycle twice: the total since
        # the cycle and the rain of the hour, here the same interval
        hits = hits[:1]
    if len(hits) != 1:
        found = [ln.split(":", 3)[3] for ln in lines if ":APCP:" in ln]
        raise PrepError(f"{where}: {len(hits)} messages APCP '{label}' (APCP here: "
                        f"{'; '.join(found) or 'none'})")
    i = hits[0]
    return starts[i], (starts[i + 1] - 1 if i + 1 < len(starts) else None)


def index_text(cycle, step, lead):
    """The .idx file of a GRIB2 file of the bucket; a missing file stops with its address."""
    from .fetch import _open
    url = file_url(cycle, step, lead)
    try:
        return url, _open(url + ".idx", timeout=120).decode("ascii", "replace")
    except PrepError as e:
        if "HTTP Error 404" in str(e) or "HTTP Error 403" in str(e):
            raise PrepError(f"no HRRR file {url} (cycle {cycle:%Y-%m-%dT%H:%M}, lead "
                            f"{lead} h): HRRR runs to 18 h every hour (15 h in 2014-2016) "
                            f"and to {MAX_LEAD_H} h at 00, 06, 12 and 18 UTC since "
                            f"December 2020 (36 h from July 2018); its 15-minute files go "
                            f"to {MAX_SUBHOURLY_LEAD_H} h; the bucket also lacks some "
                            f"files ({e})")
        raise


def check_available(cycle, step, lead, label):
    """Stop unless the bucket holds the rain message `label` of the file of `lead`:
    run on each member's last file before any download."""
    url, idx = index_text(cycle, step, lead)
    byte_range(idx, label, url + ".idx")


def message_length(raw):
    """The length a GRIB2 message gives itself (section 0), or None."""
    if len(raw) < 16 or raw[:4] != b"GRIB" or raw[7] != 2:
        return None
    return int.from_bytes(raw[8:16], "big")


def download(cycle, step, lead, label, path):
    """Fetch the one rain message of an interval, by a byte range from its .idx."""
    from .fetch import _open
    url, idx = index_text(cycle, step, lead)
    lo, hi = byte_range(idx, label, url + ".idx")
    raw = _open(url, timeout=120, headers={"Range": f"bytes={lo}-{'' if hi is None else hi}"})
    n = message_length(raw)
    if n is None or n != len(raw) or raw[-4:] != b"7777" or (hi is not None
                                                              and len(raw) != hi - lo + 1):
        raise PrepError(f"{url} bytes {lo}-{hi}: not one whole GRIB2 message "
                        f"({len(raw)} bytes received)")
    write_whole(path, lambda f: f.write(raw), "wb")


def read(path, cycle, t0, t1, weights=None):
    """One HRRR rain message, checked: its depth (mm) over the window of
    `weights` (flattened, north first) or None, its transform, shape and CRS.

    The element must be APCP in kg m-2, the reference time the cycle, the
    interval [t0, t1] (GRIB_FORECAST_SECONDS from the cycle to t0, the valid
    time t1), the cells 3 km. GDAL places the corner from the first grid
    point in micro-degrees, a few centimetres off the 3 km lattice; the
    corner is kept as GDAL gives it, the same in every file.
    """
    import rasterio
    from rasterio.io import MemoryFile
    try:
        raw = path.read_bytes()
    except OSError as e:
        raise PrepError(f"{path}: not readable ({e})")
    if message_length(raw) != len(raw) or raw[-4:] != b"7777":
        raise PrepError(f"{path}: not one whole GRIB2 message; delete it, or download it "
                        f"again")
    try:
        with MemoryFile(raw) as mem, mem.open() as r:
            tags, tr, shape, crs, drv, count = (r.tags(1), r.transform, r.shape, r.crs,
                                                r.driver, r.count)
            a = None
            if weights is not None and drv == "GRIB" and r.shape == weights.shape:
                from rasterio.windows import Window
                a = r.read(1, window=Window(weights.col0, weights.row0, weights.ncol,
                                            weights.nrow)).astype(np.float64).ravel()
    except (rasterio.errors.RasterioError, ValueError) as e:
        raise PrepError(f"{path}: not readable as GRIB2 ({e})")
    if drv != "GRIB" or count != 1:
        raise PrepError(f"{path}: not one GRIB2 message")
    if not tags.get("GRIB_ELEMENT", "").startswith("APCP"):
        raise PrepError(f"{path}: holds {tags.get('GRIB_ELEMENT')!r}, not APCP")
    if tags.get("GRIB_UNIT") != UNIT:
        raise PrepError(f"{path}: unit {tags.get('GRIB_UNIT')!r}, not {UNIT}")

    def num(key):
        m = re.match(r"\s*(-?\d+)", tags.get(key, ""))
        return None if m is None else int(m.group(1))
    want = {"GRIB_REF_TIME": int(cycle.timestamp()),
            "GRIB_FORECAST_SECONDS": int((t0 - cycle).total_seconds()),
            "GRIB_VALID_TIME": int(t1.timestamp())}
    for key, v in want.items():
        if num(key) != v:
            raise PrepError(f"{path}: {key} {tags.get(key)!r}, not {v} (the rain of "
                            f"{t0:%Y-%m-%dT%H:%M} to {t1:%Y-%m-%dT%H:%M} of the cycle "
                            f"{cycle:%Y-%m-%dT%H:%M})")
    if (abs(tr.a - CELL_M) > 1e-3 or abs(tr.e + CELL_M) > 1e-3 or tr.b != 0.0
            or tr.d != 0.0):
        raise PrepError(f"{path}: cells of {tr.a!r} x {-tr.e!r} m, not {CELL_M:g} m")
    if crs is None or "lcc" not in crs.to_proj4():
        raise PrepError(f"{path}: not on HRRR's Lambert conformal grid ({crs})")
    tr = Affine(CELL_M, 0.0, tr.c, 0.0, -CELL_M, tr.f)
    if weights is not None and (shape != weights.shape
                                or not np.allclose(tuple(tr)[:6], tuple(weights.transform)[:6],
                                                   rtol=0.0, atol=1e-6)):
        raise PrepError(f"{path}: grid {shape} at {tuple(tr)[:6]}, not that of the first "
                        f"file, {weights.shape} at {tuple(weights.transform)[:6]}")
    return a, tr, shape, crs
