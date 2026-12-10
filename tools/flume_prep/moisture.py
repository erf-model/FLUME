"""The Green-Ampt starting moisture deficit of each cell, from National Water Model soil moisture.

FLUME reads the deficit per cell from flume.infiltration.green_ampt.deficit_file:
the porosity less the starting moisture content (Rossman and Huber 2016,
section 4.4.1, theta_d = theta_s - theta_i). The moisture content comes from
SOIL_M of a land output file of the National Water Model (NOAA Office of
Water Prediction): the volumetric soil moisture of the Noah-MP land model in
four layers on its 1 km grid. The porosity is the user's: one value, a grid
on the run's grid, or a table by soil key over the soil.asc of
tools/prepare_rasters.py. No porosity is built in.

Two archives are public, with no login, on NOAA's Open Data Dissemination
buckets:

- operational analysis (analysis_assim, land, tm00), hourly, on noaa-nwm-pds,
  from 2025-01-01 when read on 10 December 2026 (the AWS registry calls the
  bucket a rolling four-week archive, so older files may go);
- retrospective v3.0 (LDASOUT), every 3 hours from 1979-02-01 to 2023-02-01,
  on noaa-nwm-retrospective-3-0-pds.

Layer thicknesses are those of the Noah-MP namelist of WRF-Hydro, the code of
the NWM (soil_thick_input = 0.10, 0.30, 0.60, 1.00 m); the NWM output page
gives the top two layers as 0.4 m, which agrees. The files do not hold them.
"""
import datetime as dt
import http.client
import math
import urllib.error
import urllib.request

import numpy as np

from .files import temporary
from .grid import PrepError, check_metric_crs, iso_time

#: Noah-MP layer thicknesses of the NWM (m), top first.
LAYERS = (0.10, 0.30, 0.60, 1.00)
DEPTH_MAX = sum(LAYERS)
VARIABLE = "SOIL_M"
LAYER_DIM = "soil_layers_stag"
OPERATIONAL_URL = "https://noaa-nwm-pds.s3.amazonaws.com"
OPERATIONAL_FIRST = dt.datetime(2025, 1, 1, tzinfo=dt.timezone.utc)
RETRO_URL = "https://noaa-nwm-retrospective-3-0-pds.s3.amazonaws.com"
RETRO_FIRST = dt.datetime(1979, 2, 1, tzinfo=dt.timezone.utc)
RETRO_LAST = dt.datetime(2023, 2, 1, tzinfo=dt.timezone.utc)
#: The CONUS land grid of both archives: Lambert conformal on a sphere,
#: 4608 x 3840 cells of 1000 m from its crs:GeoTransform (north-west corner).
NWM_CRS = ("+proj=lcc +lat_1=30 +lat_2=60 +lat_0=40 +lon_0=-97 +x_0=0 +y_0=0 "
           "+a=6370000 +b=6370000 +units=m +no_defs")
NWM_WEST, NWM_NORTH, NWM_NX, NWM_NY = -2303999.17655, 1919999.66329, 4608, 3840
RETRO_STEP_H = 3
SOURCES = ("operational", "retrospective")
AGENT = "flume-prep/1"
#: NWM x and y are float32 values (stored as float64), off the 1000 m grid by
#: at most half a float32 step (0.125 m; 0.087 m off the fit on the real
#: files); taken up to 2e-4 of a cell (0.2 m), and fitted by least squares.
COORD_TOL = 2e-4
CHUNK = 1 << 20


def weights(depth):
    """The weight of each layer in the mean moisture of the top `depth` m.

    A layer counts by the part of it above `depth`; the weights add to 1.
    """
    if not (isinstance(depth, (int, float)) and math.isfinite(depth)
            and 0.0 < depth <= DEPTH_MAX):
        raise PrepError(f"--depth {depth!r}: must be greater than 0 and at most "
                        f"{DEPTH_MAX:g} m (the bottom of the NWM soil)")
    w, top = [], 0.0
    for dz in LAYERS:
        w.append(max(0.0, min(depth, top + dz) - top) / depth)
        top += dz
    return tuple(w)


def utc_time(text):
    """--time as an aware UTC time on a whole hour."""
    try:
        t = iso_time(text)
    except (ValueError, TypeError, AttributeError):
        raise PrepError(f"--time {text!r}: not an ISO 8601 time (as 2013-09-12T00:00Z)")
    if t.tzinfo is None:
        raise PrepError(f"--time {text}: give the offset (Z for UTC); NWM times are UTC")
    t = t.astimezone(dt.timezone.utc)
    if (t.minute, t.second, t.microsecond) != (0, 0, 0):
        raise PrepError(f"--time {text}: NWM land files are on whole hours")
    return t


def url_of(source, t):
    """The URL of the NWM land file valid at `t` (UTC) in archive `source`."""
    if source == "operational":
        if t > dt.datetime.now(dt.timezone.utc):
            raise PrepError(f"--time {t:%Y-%m-%dT%H:%MZ}: in the future")
        if t < OPERATIONAL_FIRST:
            raise PrepError(f"--time {t:%Y-%m-%dT%H:%MZ}: the operational archive on "
                            f"noaa-nwm-pds starts on {OPERATIONAL_FIRST:%Y-%m-%d}; use "
                            f"--source retrospective up to {RETRO_LAST:%Y-%m-%d}, or "
                            f"a file of your own")
        return (f"{OPERATIONAL_URL}/nwm.{t:%Y%m%d}/analysis_assim/"
                f"nwm.t{t:%H}z.analysis_assim.land.tm00.conus.nc")
    if source == "retrospective":
        if not RETRO_FIRST <= t <= RETRO_LAST:
            raise PrepError(f"--time {t:%Y-%m-%dT%H:%MZ}: the retrospective v3.0 runs from "
                            f"{RETRO_FIRST:%Y-%m-%d} to {RETRO_LAST:%Y-%m-%d}")
        if t.hour % RETRO_STEP_H:
            raise PrepError(f"--time {t:%Y-%m-%dT%H:%MZ}: the retrospective is every "
                            f"{RETRO_STEP_H} hours (00, 03, ... 21 UTC)")
        return f"{RETRO_URL}/CONUS/netcdf/LDASOUT/{t:%Y}/{t:%Y%m%d%H%M}.LDASOUT_DOMAIN1"
    raise PrepError(f"--source {source}: one of {', '.join(SOURCES)}")


def check_coverage(grid):
    """Stop before a download when the grid is not inside the NWM CONUS grid."""
    from pyproj import Transformer
    tr = Transformer.from_crs(grid.crs, NWM_CRS, always_xy=True)
    s = np.linspace(0.0, 1.0, 33)
    w, h = grid.nx * grid.cell, grid.ny * grid.cell
    xs = np.concatenate([grid.x0 + s * w, np.full_like(s, grid.x0 + w),
                         grid.x0 + s[::-1] * w, np.full_like(s, grid.x0)])
    ys = np.concatenate([np.full_like(s, grid.y0), grid.y0 + s * h,
                         np.full_like(s, grid.y0 + h), grid.y0 + s[::-1] * h])
    x, y = tr.transform(xs, ys)
    x, y = np.asarray(x), np.asarray(y)
    inside = (np.isfinite(x) & np.isfinite(y) & (x >= NWM_WEST)
              & (x <= NWM_WEST + 1000.0 * NWM_NX)
              & (y <= NWM_NORTH) & (y >= NWM_NORTH - 1000.0 * NWM_NY))
    if not inside.all():
        raise PrepError("the grid is not inside the NWM CONUS land grid (the lower 48 "
                        "states); nothing downloaded")


def file_name(source, t):
    return f"nwm_{source}_land_{t:%Y%m%d%H}.nc"


def download(url, path, log=print):
    """Stream `url` to `path` through a temporary file: a stopped run leaves no file."""
    log(f"downloading {url}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": AGENT})
        with temporary(path) as tmp:
            got = 0
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
                size = r.headers.get("Content-Length")
                while True:
                    b = r.read(CHUNK)
                    if not b:
                        break
                    f.write(b)
                    got += len(b)
            # http.client ends a read early without an error when the server
            # closes the connection: a short file is not kept.
            if size is not None and got != int(size):
                raise PrepError(f"download of {url} stopped after {got} of {size} bytes")
            tmp.replace(path)
    except urllib.error.HTTPError as e:
        raise PrepError(f"download of {url} failed: HTTP {e.code} (no file at that time?)")
    except (urllib.error.URLError, http.client.HTTPException, OSError, ValueError) as e:
        raise PrepError(f"download of {url} failed: {e!r}")


def valid_time(ds):
    """The valid time of a land file (UTC), from its time variable."""
    import netCDF4
    if "time" not in ds.variables or ds.variables["time"].size != 1:
        raise PrepError("the file has no single valid time (variable 'time')")
    v = ds.variables["time"]
    try:
        t = netCDF4.num2date(v[:].item(), v.units,
                             calendar=getattr(v, "calendar", "standard"),
                             only_use_cftime_datetimes=False,
                             only_use_python_datetimes=True)
    except (AttributeError, ValueError, TypeError) as e:
        raise PrepError(f"cannot read the time of the file ({e})")
    return t.replace(tzinfo=dt.timezone.utc)


def read(grid, path, depth):
    """Mean SOIL_M of the top `depth` m at each grid cell centre, and a record.

    A grid cell takes the NWM cell that holds its centre (FLUME's rule; a
    1 km cell is much larger than a FLUME cell, so the field is blocky).
    A cell on NWM's no-data (water, outside the domain) stops the run.
    Returns the moisture (rows, columns; north first, float64) and a dict.
    """
    from .landcover import _at_centres
    from .netcdf import _dataset, _layout, _slab
    check_metric_crs(grid.crs, "--crs")
    what = "--moisture"
    w = weights(depth)
    ds = _dataset(path, what)
    with ds:
        if VARIABLE not in ds.variables:
            raise PrepError(f"{what} {path}: no variable {VARIABLE}; not an NWM land file?")
        v = ds.variables[VARIABLE]
        dims = list(v.dimensions)
        if LAYER_DIM not in dims or ds.dimensions[LAYER_DIM].size != len(LAYERS):
            raise PrepError(f"{what} {path}: {VARIABLE} has no dimension {LAYER_DIM} of "
                            f"{len(LAYERS)} layers (dimensions: {', '.join(dims)})")
        keep = [d for d in dims if d != LAYER_DIM and ds.dimensions[d].size > 1]
        other = [d for d in dims if d not in keep and d != LAYER_DIM]
        if len(keep) != 2:
            raise PrepError(f"{what} {path}: {VARIABLE} has {len(keep)} dimensions of more "
                            f"than one value besides the layers ({', '.join(keep)}); "
                            f"one time is taken, as in an NWM land file")
        L = _layout(ds, v, keep, grid, what, path, COORD_TOL)
        when = valid_time(ds)
        version = str(getattr(ds, "NWM_version_number", "")
                      or getattr(ds, "code_version", "") or "not given")
        units = str(getattr(v, "units", ""))
        if units != "m3 m-3":
            raise PrepError(f"{what} {path}: {VARIABLE} in '{units}', not 'm3 m-3'")
        theta = np.zeros(grid.shape)
        layer_ranges = []
        for k, wk in enumerate(w):
            if wk == 0.0:
                continue            # below --depth: not read
            z = _slab(v, L, {LAYER_DIM: k, **{d: 0 for d in other}})
            n = np.arange(z.size, dtype=np.int64).reshape(z.shape)
            cell = _at_centres(n, L.transform, L.crs, grid, path, what)
            if (cell < 0).any():
                raise PrepError(f"{what} {path}: {int((cell < 0).sum())} grid cells are "
                                f"outside the file")
            vals = z.astype(np.float64).filled(np.nan).ravel()[cell]
            bad = ~np.isfinite(vals)
            if bad.any():
                raise PrepError(f"{what} {path}: {int(bad.sum())} grid cells are on no-data "
                                f"of {VARIABLE} layer {k + 1} (water or outside the NWM "
                                f"land domain)")
            out = (vals < 0.0) | (vals > 1.0)
            if out.any():
                raise PrepError(f"{what} {path}: {VARIABLE} layer {k + 1} holds "
                                f"{float(vals[out][0]):g} under {int(out.sum())} grid cells, "
                                f"outside 0 to 1 m3 m-3 (a lost _FillValue or scale_factor?)")
            layer_ranges.append((k + 1, float(vals.min()), float(vals.max())))
            theta += wk * vals
        nwm_cells = len(np.unique(cell))
    rec = {"valid_time": when, "version": version, "weights": w, "how": L.how,
           "layer_ranges": layer_ranges, "nwm_cells": nwm_cells}
    return theta, rec


def porosity_grid(grid, value=None, file=None, table=None, soil=None):
    """The porosity of each cell: one value, an ESRI ASCII grid on the run's
    grid, or a table `key,porosity` over soil.asc and soil_keys.txt of
    tools/prepare_rasters.py. Each value above 0 and at most 1."""
    from .grid import apply_table, read_asc, read_table
    given = [o for o, x in (("--porosity", value), ("--porosity-file", file),
                            ("--porosity-table", table)) if x is not None]
    if len(given) != 1:
        raise PrepError("give one of --porosity, --porosity-file and --porosity-table "
                        f"(got {', '.join(given) or 'none'})")
    if (table is None) != (soil is None):
        raise PrepError("--porosity-table and --soil go together")
    if value is not None:
        phi, how = np.full(grid.shape, float(value)), f"value {value!r}"
    elif file is not None:
        try:
            head, phi = read_asc(file)
        except (OSError, ValueError, KeyError) as e:
            raise PrepError(f"--porosity-file {file}: not an ESRI ASCII grid ({e})")
        _same_grid(head, grid, f"--porosity-file {file}")
        how = f"file {file}"
    else:
        try:
            head, ids = read_asc(soil / "soil.asc")
            keys = [line.split(None, 1)[1].strip() for line in
                    (soil / "soil_keys.txt").read_text().splitlines()
                    if line.strip() and not line.startswith("#")]
        except (OSError, ValueError, KeyError, IndexError) as e:
            raise PrepError(f"--soil {soil}: no soil.asc and soil_keys.txt of "
                            f"prepare_rasters.py ({e})")
        _same_grid(head, grid, f"--soil {soil}/soil.asc")
        ids = ids.astype(np.int64)
        if ids.min() < 0 or ids.max() >= len(keys):
            raise PrepError(f"--soil {soil}: soil.asc holds values with no key")
        tab = read_table(table, "key", "porosity", str, 0.0, "--porosity-table")
        for key, val in tab.items():
            if not 0.0 < val <= 1.0:
                raise PrepError(f"--porosity-table {table}: porosity {val:g} of '{key}' is "
                                f"not above 0 and at most 1")
        phi = apply_table(ids, keys, tab, "--porosity-table", table)
        how = f"table {table} over {soil / 'soil.asc'}"
    bad = ~(np.isfinite(phi) & (phi > 0.0) & (phi <= 1.0))
    if bad.any():
        raise PrepError(f"porosity ({how}): {int(bad.sum())} cells are not above 0 and at "
                        f"most 1")
    return phi, how


def _same_grid(head, grid, what):
    want = {"ncols": grid.nx, "nrows": grid.ny, "xllcorner": grid.x0,
            "yllcorner": grid.y0, "cellsize": grid.cell}
    off = [k for k, v in want.items() if not math.isclose(head.get(k, math.nan), v,
                                                          rel_tol=0.0, abs_tol=1e-9 * max(1.0, abs(v)))]
    if off:
        raise PrepError(f"{what}: not on the run's grid ({', '.join(off)} differ)")


def deficit(theta, phi, wet_as_saturated=False):
    """theta_d = phi - theta, and the number of cells wetter than their porosity.

    A cell where the NWM moisture is above the user's porosity (the two soils
    disagree) stops, unless `wet_as_saturated`: it then starts saturated
    (deficit 0) and is counted.
    """
    d = phi - theta
    wet = d < 0.0
    n = int(wet.sum())
    if n and not wet_as_saturated:
        raise PrepError(f"{n} cells hold more NWM moisture than their porosity (by up to "
                        f"{float(-d.min()):.3g}); check the porosity, or give "
                        f"--wet-as-saturated to start them saturated")
    return np.where(wet, 0.0, d), n
