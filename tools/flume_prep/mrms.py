"""NOAA MRMS radar rain as gridded rain for FLUME.

MRMS (Multi-Radar/Multi-Sensor System) grids are GRIB2 files on cells of
0.01 degree in longitude and latitude over the conterminous US. Three
products are taken:

- MultiSensor_QPE_01H_Pass2: the depth (mm) of the hour that ends at the
  time of the file, radar with gauges, about 2 hours after the hour;
- RadarOnly_QPE_15M: the depth (mm) of the 15 minutes that end at the time
  of the file, radar only;
- PrecipRate: the rate (mm/h) at the time of the file, every 2 minutes.

Each file at time T is taken to hold over (T - step, T]: a depth over that
interval becomes the rate depth * 3600 / step, and a PrecipRate snapshot is
held over the 2 minutes before it (tools/README.md shows the check of this
against the 15-minute depths).

Each grid is written on cells of the run's coordinate system: the value of
a cell is the mean of the MRMS cells over it, weighted by the exact area
each shares with it (`Weights`). The rain volume over the rain grid is then
that of MRMS over the same area.
"""
import datetime as dt
import gzip
import math
import re
import zlib

import numpy as np
from affine import Affine

from .files import write_whole
from .grid import Grid, PrepError

BUCKET = "https://noaa-mrms-pds.s3.amazonaws.com/CONUS"
FIRST_DAY = dt.datetime(2020, 10, 14, tzinfo=dt.timezone.utc)   # first day in the bucket
CELL_DEG = 0.01
MAX_FILES = 50000
# name: (step s, depth or rate, GRIB unit, GRIB parameter category and number)
PRODUCTS = {
    "MultiSensor_QPE_01H_Pass2": (3600, "depth", "[mm]", (6, 37)),
    "RadarOnly_QPE_15M": (900, "depth", "[mm]", (6, 45)),
    "PrecipRate": (120, "rate", "[mm/hr]", (6, 1)),
}
EDGE_POINTS = 8      # points on each edge of an MRMS cell drawn in the run's system
MARGIN_DEG = 1e-6    # a rain cell this close to an MRMS cell edge is cut exactly


def parse_time(text, what):
    """A UTC time from 'YYYY-MM-DDTHH:MM[:SS]' with an optional 'Z' or '+00:00'."""
    s = text.strip()
    if not re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}(:\d{2})?(Z|\+00:00)?", s):
        raise PrepError(f"{what} '{text}' is not a time YYYY-MM-DDTHH:MM[:SS] in UTC "
                        f"(with 'Z' or '+00:00' if you like)")
    if s.endswith("Z"):
        s = s[:-1]
    try:
        t = dt.datetime.fromisoformat(s)
    except ValueError:
        raise PrepError(f"{what} '{text}' is not a time YYYY-MM-DDTHH:MM (UTC)")
    t = t.replace(tzinfo=None)
    return t.replace(tzinfo=dt.timezone.utc)


def file_times(product, start, end):
    """The times of the files that cover (start, end]: start + step, ..., end."""
    if product not in PRODUCTS:
        raise PrepError(f"--product {product}: must be one of {', '.join(PRODUCTS)}")
    step = PRODUCTS[product][0]
    for t, what in ((start, "--start"), (end, "--end")):
        if int(t.timestamp()) % step or t.microsecond:
            raise PrepError(f"{what} {t:%Y-%m-%dT%H:%M:%S}: {product} is every {step} s, "
                            f"so the time must be a whole multiple of {step} s past midnight")
    if end <= start:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M} must be after --start "
                        f"{start:%Y-%m-%dT%H:%M}")
    n = int((end - start).total_seconds()) // step
    if n > MAX_FILES:
        raise PrepError(f"--start to --end: {n} files of {product}; at most {MAX_FILES}")
    return [start + dt.timedelta(seconds=step * (i + 1)) for i in range(n)]


def file_name(product, t):
    return f"MRMS_{product}_00.00_{t:%Y%m%d-%H%M%S}.grib2.gz"


def url(product, t):
    return f"{BUCKET}/{product}_00.00/{t:%Y%m%d}/{file_name(product, t)}"


def local_file(folder, product, t):
    """The file of `product` at `t` in `folder`, .grib2.gz or .grib2, or None."""
    gz = folder / file_name(product, t)
    plain = gz.with_suffix("")
    have = [p for p in (gz, plain) if p.is_file()]
    if len(have) == 2:
        raise PrepError(f"--data {folder}: both {gz.name} and {plain.name}; keep one")
    return have[0] if have else None


def download(product, t, path, products=PRODUCTS):
    """Fetch one file from the NOAA Open Data Dissemination bucket on AWS."""
    from .fetch import _open
    if t < FIRST_DAY + dt.timedelta(seconds=products[product][0]):
        raise PrepError(f"--download: the bucket starts on {FIRST_DAY:%Y-%m-%d}; "
                        f"{file_name(product, t)} is earlier")
    raw = _open(url(product, t), timeout=120)
    try:   # the whole file, so that a cut download is not kept
        gzip.decompress(raw)
    except (OSError, EOFError, zlib.error) as e:
        raise PrepError(f"{url(product, t)}: not a whole gzip file ({e}; {raw[:200]!r})")
    write_whole(path, lambda f: f.write(raw), "wb")


def read(path, product, t, weights=None, products=PRODUCTS):
    """One MRMS file, checked: its transform, its shape and, with `weights`,
    the values of the window those weights read (flattened, north first).

    The GRIB2 element, unit and valid time must be those of `product` at
    `t`, and the cells 0.01 degree. GDAL finds the cell from the first and
    last points, which carry rounding: the cell is set to 0.01 degree and
    the corner to the nearest micro-degree, the unit of GRIB2. The GRIB2
    earth is a spheroid close to WGS 84; the longitudes and latitudes are
    taken as WGS 84 (a shift of about 0.3 m, see tools/README.md).
    `products` is the table that holds `product` (read_flash.py has its own).
    """
    import rasterio
    unit = products[product][2]
    from rasterio.io import MemoryFile
    try:
        if path.suffix == ".gz":
            with gzip.open(path) as f:
                raw = f.read()
        else:
            raw = path.read_bytes()
    except (OSError, EOFError, zlib.error) as e:
        what = "not a gzip file, or a damaged one" if path.suffix == ".gz" else "not readable"
        raise PrepError(f"{path}: {what} ({e}); delete it, or download it again")
    if not raw:
        raise PrepError(f"{path}: empty; delete it, or download it again")
    try:
        # read from memory: a file name GDAL has opened before could come from its cache
        with MemoryFile(raw) as mem, mem.open() as r:
            tags, tr, shape, drv = r.tags(1), r.transform, r.shape, r.driver
            a = None
            if weights is not None and drv == "GRIB" and r.shape == weights.shape:
                from rasterio.windows import Window
                a = r.read(1, window=Window(weights.col0, weights.row0, weights.ncol,
                                            weights.nrow)).astype(np.float64).ravel()
    except (rasterio.errors.RasterioError, ValueError) as e:
        raise PrepError(f"{path}: not readable as GRIB2 ({e})")
    if drv != "GRIB":
        raise PrepError(f"{path}: a {drv} file, not GRIB2")
    if tags.get("GRIB_ELEMENT") != product:
        raise PrepError(f"{path}: holds {tags.get('GRIB_ELEMENT')!r}, not {product}")
    if tags.get("GRIB_UNIT") != unit:
        raise PrepError(f"{path}: unit {tags.get('GRIB_UNIT')!r}, not {unit}")
    m = re.match(r"\s*(-?\d+)", tags.get("GRIB_VALID_TIME", ""))
    if not m or int(m.group(1)) != int(t.timestamp()):
        raise PrepError(f"{path}: valid time {tags.get('GRIB_VALID_TIME')!r}, not "
                        f"{int(t.timestamp())} ({t:%Y-%m-%dT%H:%M:%S} UTC)")
    if (abs(tr.a - CELL_DEG) > 1e-6 or abs(tr.e + CELL_DEG) > 1e-6
            or tr.b != 0.0 or tr.d != 0.0):
        raise PrepError(f"{path}: cells of {tr.a!r} x {-tr.e!r} degree, not {CELL_DEG}")
    tr = Affine(CELL_DEG, 0.0, round(tr.c * 1e6) / 1e6, 0.0, -CELL_DEG, round(tr.f * 1e6) / 1e6)
    if weights is not None and (shape != weights.shape
                                or not np.allclose(tuple(tr)[:6], tuple(weights.transform)[:6],
                                                   rtol=0.0, atol=1e-9)):
        raise PrepError(f"{path}: grid {shape} at {tuple(tr)[:6]}, not that of the first "
                        f"file, {weights.shape} at {tuple(weights.transform)[:6]}")
    return a, tr, shape


class Weights:
    """Exact area weights from the MRMS cells to the cells of a rain grid.

    The source cells may also be those of any regular grid in another
    system (`src_crs`, `transform` north up), as for a NetCDF file; `label`
    names them in messages and `missing` says which values stop.

    The rain grid has cells of `rain.cell` m in the run's system. Each MRMS
    cell (a longitude-latitude rectangle) is drawn in that system as a
    polygon with EDGE_POINTS points on each edge, adjacent cells sharing
    their edge points, so the polygons tile the plane. A rain cell whose
    corners are all inside one MRMS cell, by more than MARGIN_DEG, takes
    that cell's value; any other rain cell takes the area-weighted mean of
    the MRMS cells it meets, the areas from polygon intersection. The MRMS
    cells tried for such a cell are those its corners fall in and one more
    on each side: a straight edge of a rain cell is not straight in
    latitude, and a wide cell's edge can bow into the row beyond its corners.
    """

    CHUNK = 200000   # rain cells and MRMS cells intersected at a time

    def __init__(self, rain, transform, shape, src_crs="EPSG:4326", label="MRMS",
                 missing="missing (below 0: -1 missing, -3 no coverage) or not finite"):
        from pyproj import Transformer
        self.rain, self.transform, self.shape = rain, transform, shape
        self.src_crs, self.label, self.missing = src_crs, label, missing
        to_ll = Transformer.from_crs(rain.crs, src_crs, always_xy=True)
        tr = transform
        # rain-cell corners as fractional MRMS columns and rows
        xc = rain.x0 + np.arange(rain.nx + 1) * rain.cell
        yc = rain.y1 - np.arange(rain.ny + 1) * rain.cell
        X, Y = np.meshgrid(xc, yc)
        lon, lat = to_ll.transform(X, Y)
        u = (lon - tr.c) / tr.a
        v = (lat - tr.f) / tr.e
        if not (np.isfinite(u).all() and np.isfinite(v).all()):
            raise PrepError(f"--crs: the rain grid does not map to the {label} grid's system")
        m = MARGIN_DEG / CELL_DEG
        ulo, uhi = np.floor(u - m).astype(np.int64), np.floor(u + m).astype(np.int64)
        vlo, vhi = np.floor(v - m).astype(np.int64), np.floor(v + m).astype(np.int64)

        def corners(a, f):
            return f(f(a[:-1, :-1], a[:-1, 1:]), f(a[1:, :-1], a[1:, 1:]))
        c0, c1 = corners(ulo, np.minimum), corners(uhi, np.maximum)
        r0, r1 = corners(vlo, np.minimum), corners(vhi, np.maximum)
        del X, Y, lon, lat, u, v, ulo, uhi, vlo, vhi
        if c0.min() < 0 or r0.min() < 0 or c1.max() >= shape[1] or r1.max() >= shape[0]:
            if label != "MRMS":
                raise PrepError(f"the rain grid, with one {label} cell around it, is not "
                                f"inside the {label} cells read (x {tr.c:.10g} to "
                                f"{tr.c + shape[1] * tr.a:.10g}, y "
                                f"{tr.f + shape[0] * tr.e:.10g} to {tr.f:.10g}); the "
                                f"{label} cells end within one cell of the grid")
            raise PrepError("the rain grid is not inside the MRMS grid (CONUS, longitudes "
                            f"{tr.c:.2f} to {tr.c + shape[1] * tr.a:.2f}, latitudes "
                            f"{tr.f + shape[0] * tr.e:.2f} to {tr.f:.2f})")
        inside = (c0 == c1) & (r0 == r1)
        cell = np.arange(rain.nx * rain.ny).reshape(rain.ny, rain.nx)
        ei = cell[~inside]
        # an edge cell tries one MRMS cell more on each side (see above)
        ec0 = np.maximum(c0[~inside] - 1, 0)
        ec1 = np.minimum(c1[~inside] + 1, shape[1] - 1)
        er0 = np.maximum(r0[~inside] - 1, 0)
        er1 = np.minimum(r1[~inside] + 1, shape[0] - 1)
        # the MRMS cells read: a window over every candidate
        self.col0 = int(min(c0.min(), ec0.min() if ei.size else c0.min()))
        self.row0 = int(min(r0.min(), er0.min() if ei.size else r0.min()))
        self.ncol = int(max(c1.max(), ec1.max() if ei.size else 0)) - self.col0 + 1
        self.nrow = int(max(r1.max(), er1.max() if ei.size else 0)) - self.row0 + 1
        self.in_cell = cell[inside]
        self.in_src = ((r0 - self.row0) * self.ncol + (c0 - self.col0))[inside]
        del c0, c1, r0, r1, cell, inside
        pc, ps, pw = [], [], []
        for s0 in range(0, ei.size, self.CHUNK):
            sl = slice(s0, s0 + self.CHUNK)
            a, b, w = self._cut(ei[sl], ec0[sl], ec1[sl], er0[sl], er1[sl])
            pc.append(a)
            ps.append(b)
            pw.append(w)
        if ei.size:
            pc, ps, pw = np.concatenate(pc), np.concatenate(ps), np.concatenate(pw)
            total = np.bincount(pc, weights=pw, minlength=rain.nx * rain.ny)[ei]
            err = np.abs(total - 1.0)
            if err.max() > 1e-6:
                raise PrepError(f"rain grid: the {label} cells cover {total[err.argmax()]:.9f} "
                                f"of a rain cell, not 1 (a cell outside the {label} grid?)")
        self.edge_cell = np.asarray(pc, dtype=np.int64)
        self.edge_src = np.asarray(ps, dtype=np.int64)
        self.edge_w = np.asarray(pw, dtype=np.float64)
        self.n_edge = int(ei.size)

    def _cut(self, ei, ec0, ec1, er0, er1):
        """Rain cells `ei` against the MRMS cells of their ranges: the pairs that
        share area, as (rain cell, window cell, share of the rain cell)."""
        import shapely
        rain = self.rain
        span_c, span_r = int((ec1 - ec0).max()), int((er1 - er0).max())
        cand_cell, cand_col, cand_row = [], [], []
        for dr in range(span_r + 1):
            for dc in range(span_c + 1):
                ok = (er0 + dr <= er1) & (ec0 + dc <= ec1)
                cand_cell.append(ei[ok])
                cand_col.append(ec0[ok] + dc)
                cand_row.append(er0[ok] + dr)
        cand_cell = np.concatenate(cand_cell)
        cand_src = ((np.concatenate(cand_row) - self.row0) * self.ncol
                    + np.concatenate(cand_col) - self.col0)
        need = np.unique(cand_src)
        src = self._mrms_polygons(need)[np.searchsorted(need, cand_src)]
        ri, ci = np.divmod(cand_cell, rain.nx)
        boxes = shapely.box(rain.x0 + ci * rain.cell, rain.y1 - (ri + 1) * rain.cell,
                            rain.x0 + (ci + 1) * rain.cell, rain.y1 - ri * rain.cell)
        frac = shapely.area(shapely.intersection(boxes, src)) / rain.cell ** 2
        keep = frac > 0.0
        return cand_cell[keep], cand_src[keep], frac[keep]

    def _mrms_polygons(self, src):
        """Polygons, in the run's system, of the window cells numbered `src`."""
        import shapely
        from pyproj import Transformer
        to_run = Transformer.from_crs(self.src_crs, self.rain.crs, always_xy=True)
        tr, k = self.transform, EDGE_POINTS
        r, c = np.divmod(src, self.ncol)
        s = np.arange(k) / k
        # the ring, in (column, row) offsets from the cell's north-west corner
        du = np.concatenate([s, np.ones(k), 1.0 - s, np.zeros(k), [0.0]])
        dv = np.concatenate([np.zeros(k), s, np.ones(k), 1.0 - s, [0.0]])
        uu = (self.col0 + c)[:, None] + du[None, :]
        vv = (self.row0 + r)[:, None] + dv[None, :]
        x, y = to_run.transform(tr.c + uu * tr.a, tr.f + vv * tr.e)
        return shapely.polygons(np.stack([x, y], axis=-1))

    def window(self, a):
        """The window of a full MRMS array that the weights read, flattened."""
        if a.shape != self.shape:
            raise PrepError(f"{self.label} grid of {a.shape} cells, not {self.shape}")
        return a[self.row0:self.row0 + self.nrow, self.col0:self.col0 + self.ncol].ravel()

    def missing_under(self, w, what):
        """Of the window values `w` (see window), those that are missing under
        the rain grid: their places in the window (sorted) and the number of
        rain cells that share area with one. A value is missing when it is
        below 0 or not finite; one outside the cells the weights use is not
        counted."""
        if w.shape != (self.nrow * self.ncol,):
            raise PrepError(f"{what}: {w.shape} window values, not {self.nrow * self.ncol}")
        src = np.concatenate([self.in_src, self.edge_src])
        bad = ~np.isfinite(w[src]) | (w[src] < 0.0)
        if not bad.any():
            return np.empty(0, dtype=np.int64), 0
        cells = np.concatenate([self.in_cell, self.edge_cell])[bad]
        return np.unique(src[bad]), int(np.unique(cells).size)

    def apply(self, w, what):
        """The rain grid (rows north first) of the window values `w` (see window).

        A value below 0 is missing in MRMS (-1 missing, -3 no coverage), so
        a rain cell that shares area with one stops, as do values that are
        not finite (in a NetCDF file, the fill values). For MRMS, Fill
        replaces such values first when --missing asks for it.
        """
        bad, n_rain = self.missing_under(w, what)
        if bad.size:
            raise PrepError(f"{what}: {bad.size} {self.label} cells under "
                            f"{n_rain} rain cells are {self.missing}")
        out = np.zeros(self.rain.nx * self.rain.ny)
        out[self.in_cell] = w[self.in_src]
        out += np.bincount(self.edge_cell, weights=self.edge_w * w[self.edge_src],
                           minlength=out.size)
        return out.reshape(self.rain.shape)


MISSING = ("stop", "zero", "previous")   # --missing: what a missing MRMS value does


class Fill:
    """The missing MRMS values under the rain grid, filled (--missing).

    `how` is "zero" or "previous" ("stop" needs no Fill: Weights.apply
    stops). With "zero" a missing MRMS cell takes 0. With "previous" it
    takes the value the same MRMS cell had in the file before, as used: a
    value that was itself filled is carried on, for as many files as the
    cell stays missing. The first file has no file before it, so a missing
    value there stops. The fill is made on the MRMS cells, before the area
    weights: a rain cell cut by an MRMS edge mixes filled and read values.

    `files` lists every file with a fill: (what, MRMS cells, rain cells).
    With "previous", `longest` is the largest number of files in a row
    over which one MRMS cell was filled, so the oldest value used was read
    `longest` files before the file it stood in for. A cell that is read
    again starts from 0.
    """

    def __init__(self, weights, how):
        if how not in MISSING[1:]:
            raise PrepError(f"--missing {how}: must be one of {', '.join(MISSING)}")
        self.weights, self.how = weights, how
        self.reset()

    def reset(self):
        """Before the first file of a pass over the files."""
        self.prev, self.files, self.age, self.longest = None, [], None, 0

    def fill(self, w, what):
        """The window values `w` of the file `what` with its missing values filled."""
        bad, n_rain = self.weights.missing_under(w, what)
        if bad.size:
            w = w.copy()
            if self.how == "zero":
                w[bad] = 0.0
            elif self.prev is None:
                raise PrepError(f"{what}: {bad.size} {self.weights.label} cells under {n_rain} "
                                f"rain cells are {self.weights.missing}, and --missing previous "
                                f"has no file before the first; start one step later, or "
                                f"give --missing zero")
            else:
                w[bad] = self.prev[bad]
            self.files.append((what, int(bad.size), n_rain))
        if self.how == "previous":
            # a copy: the caller may change the array it gets
            self.prev = w.copy()
            # the files in a row each cell has been filled over, this one included
            age = np.zeros(w.size, dtype=np.int64)
            if bad.size:
                age[bad] = self.age[bad] + 1
                self.longest = max(self.longest, int(age.max()))
            self.age = age
        return w


def rain_grid(grid, rain_cell):
    """The rain grid: cells of `rain_cell` from the run's corner over the whole run."""
    if rain_cell is None:
        rain_cell = grid.cell
    if not isinstance(rain_cell, (int, float)) or not math.isfinite(rain_cell):
        raise PrepError(f"--rain-cell must be a finite number (got {rain_cell!r})")
    k = rain_cell / grid.cell
    if k < 1.0 - 1e-9 or abs(k - round(k)) > 1e-9:
        raise PrepError(f"--rain-cell {rain_cell:g}: must be a whole multiple of the run "
                        f"cell {grid.cell:g} m")
    k = int(round(k))
    return Grid(grid.crs, grid.x0, grid.y0, -(-grid.nx // k), -(-grid.ny // k),
                grid.cell * k), k


def rate_of(a, product):
    """The rate (mm/h) of an MRMS value: depths over the step, rates as they are."""
    step, kind = PRODUCTS[product][:2]
    return a * (3600.0 / step) if kind == "depth" else a
