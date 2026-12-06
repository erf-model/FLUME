"""Burn severity classes on the grid of a run (tools/prepare_burn.py).

FLUME's classes (flume.burn.severity_file, Docs/sphinx_doc/Inputs.rst):
0 unburned, 1 low, 2 moderate, 3 high. Three kinds of source raster:

mtbs
    The MTBS thematic burn severity (the _dnbr6.tif of a fire bundle, or
    a state or national mosaic). The codes are those of the MTBS FAQ
    (https://www.mtbs.gov/faqs, "What are the MTBS thematic burn severity
    data class descriptions?"): 0 Background/No Data (outside the burned
    area boundary), 1 Unburned to Low, 2 Low, 3 Moderate, 4 High,
    5 Increased Greenness, 6 Non-Processing Mask (clouds, smoke, shadow,
    snow, sensor problems). MTBS_CLASSES maps them; code 6 and any code
    outside 0 to 6 stop the run. Code 0 is unburned even when the file
    tags it as no data, since a run domain wider than the fire holds it.

barc
    Any raster of whole-number codes, BARC4 among them, with the user's
    code-to-class table (--class-map, `code,class`). The BAER pages
    (https://burnseverity.cr.usgs.gov/baer/) name the four BARC classes but
    not their pixel values, so none are built in.

dnbr
    A continuous severity index (dNBR, RdNBR, BARC256 or any other) with
    three thresholds of the user, in the raster's own units: a value below
    T1 is class 0, from T1 to below T2 class 1, from T2 to below T3 class 2,
    T3 and above class 3. A value on a threshold takes the higher class. No
    thresholds are built in.

Each raster cell is turned into a class first; the classes are then put on
the grid by landcover.classes_on_grid: on a finer grid the class of the
raster cell that holds the centre, on a coarser one the class that covers
the largest part of the cell.
"""
import math

import numpy as np

from .grid import PrepError, read_table
from .landcover import MISSING, classes_on_grid

SOURCES = ("mtbs", "barc", "dnbr")
N_CLASSES = 4
CLASS_NAMES = ("unburned", "low", "moderate", "high")

#: MTBS thematic code -> FLUME class (6, Non-Processing Mask, stops)
MTBS_CLASSES = {0: 0, 1: 0, 2: 1, 3: 2, 4: 3, 5: 0}
MTBS_MASK = 6
MTBS_LABELS = {0: "Background/No Data", 1: "Unburned to Low", 2: "Low", 3: "Moderate",
               4: "High", 5: "Increased Greenness", 6: "Non-Processing Mask"}

#: values of the converted raster that stop the run (landcover.classes_on_grid)
MASKED = -2
UNKNOWN = -3


def read_class_map(path):
    """A CSV `code,class` as a dict of whole-number codes to classes 0 to 3."""
    table = read_table(path, "code", "class", int, 0.0, "--class-map")
    out = {}
    for code, c in table.items():
        if c != math.floor(c) or c > N_CLASSES - 1:
            raise PrepError(f"--class-map {path}: class {c:g} of code {code} must be "
                            f"0, 1, 2 or 3")
        out[code] = int(c)
    return out


def check_thresholds(t):
    """Three finite thresholds, strictly increasing."""
    if len(t) != 3 or not all(math.isfinite(v) for v in t):
        raise PrepError(f"--thresholds {' '.join(map(str, t))}: three finite numbers")
    if not t[0] < t[1] < t[2]:
        raise PrepError(f"--thresholds {' '.join(f'{v:g}' for v in t)}: must increase "
                        f"strictly (T1 < T2 < T3)")
    return [float(v) for v in t]


def _whole(raw, path):
    if raw.dtype.kind not in "iu" or raw.dtype == np.uint64:
        raise PrepError(f"severity {path}: values of type {raw.dtype}, not codes")
    return raw.astype(np.int64)


def _nodata_code(nodata, path):
    """The no-data tag of a code raster as a whole number, or None."""
    if nodata is None or not math.isfinite(nodata):
        return None
    if nodata != math.floor(nodata):
        raise PrepError(f"severity {path}: the no-data value {nodata!r} of a raster of "
                        f"codes is not a whole number")
    return int(nodata)


def _codes(raw, nodata, path, table, mask=None):
    """Codes to classes by `table`; no data -1, `mask` MASKED, any other code UNKNOWN.

    A code with a row in `table` is read even when the file tags it as no
    data (its class is written last): MTBS code 0 (Background) is tagged so
    in some files, and a class map may give it a class.
    """
    codes = _whole(raw, path)
    out = np.full(codes.shape, UNKNOWN, dtype=np.int64)
    tag = _nodata_code(nodata, path)
    if tag is not None:
        out[codes == tag] = MISSING
    if mask is not None:
        out[codes == mask] = MASKED
    for code, c in table.items():
        out[codes == code] = c
    return out


def _dnbr(raw, nodata, thresholds):
    """Classes of a continuous index. A float raster is compared in its own type, so
    that a value written as a threshold (0.7 in float32) takes the higher class."""
    kind = raw.dtype.type if raw.dtype.kind == "f" else np.float64
    v = raw.astype(kind)
    out = np.searchsorted(np.asarray(thresholds, dtype=kind), v, side="right").astype(np.int64)
    bad = ~np.isfinite(v)
    if nodata is not None:
        bad |= (v == kind(nodata)) if math.isfinite(nodata) else np.isnan(v)
    out[bad] = MISSING
    return out


def _convert(path, source, class_map, thresholds):
    """The converter of landcover.classes_on_grid for `source`, and its refused values."""
    if source == "mtbs":
        def convert(raw, nodata):
            return _codes(raw, nodata, path, MTBS_CLASSES, MTBS_MASK)
        return convert, {MASKED: f"MTBS code {MTBS_MASK} ({MTBS_LABELS[MTBS_MASK]}: no "
                                 f"severity)",
                         UNKNOWN: "a code that is not an MTBS thematic code (0 to 6)"}
    if source == "barc":
        def convert(raw, nodata):
            return _codes(raw, nodata, path, class_map)
        return convert, {UNKNOWN: "a code with no row in --class-map"}
    if source == "dnbr":
        def convert(raw, nodata):
            return _dnbr(raw, nodata, thresholds)
        return convert, {}
    raise PrepError(f"--source {source}: one of {', '.join(SOURCES)}")


def classes(grid, path, source, class_map=None, thresholds=None, var=None):
    """The class of each grid cell (rows, columns; north first), and how it was taken."""
    convert, refused = _convert(path, source, class_map, thresholds)
    return classes_on_grid(grid, path, var, "severity", "--var", convert, refused,
                           classes=source != "dnbr")


def raster_inside(grid, path, source, thresholds=None, var=None):
    """The raster cells whose centre lies inside the grid, counted for the report.

    For mtbs and barc the count of each code; for dnbr the count of each
    class. The grid's own classes can then be set beside the raster's, to
    see what the sampling did. Called after classes(), so no raster cell
    inside the grid holds no data.
    """
    from pyproj import Transformer
    from rasterio.windows import transform as window_transform
    from .netcdf import open_raster
    from .terrain import _window
    with open_raster(path, "severity", grid, var, "--var",
                     classes=source != "dnbr") as (r, _):
        win = _window(r, grid, 1)
        t = window_transform(win, r.transform)
        raw = r.read(1, window=win)
        a = _dnbr(raw, r.nodata, thresholds) if source == "dnbr" else _whole(raw, path)
        rows, cols = np.indices(a.shape)
        x, y = t * (cols + 0.5, rows + 0.5)
        if r.crs != grid.crs:
            x, y = Transformer.from_crs(r.crs, grid.crs, always_xy=True).transform(x, y)
    inside = (x >= grid.x0) & (x < grid.x1) & (y >= grid.y0) & (y < grid.y1)
    u, c = np.unique(a[inside], return_counts=True)
    return {int(k): int(n) for k, n in zip(u, c)}
