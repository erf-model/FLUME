"""AORC hourly rain as gridded rain for FLUME.

The Analysis of Record for Calibration (AORC) of the NOAA Office of Water
Prediction is an hourly analysis of surface weather over the conterminous
US on a longitude-latitude grid of 0.008333 degree (about 1 km), from
February 1979 on; it forces the retrospective runs of the National Water
Model. Version 1.1 is on the NOAA Open Data Dissemination bucket on AWS as
one Zarr store per year (https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/
<year>.zarr/). Its rain is APCP_surface: the total precipitation of one
hour, kg m-2 (1 mm), packed as 16-bit integers times a scale factor.

The time of a value is the end of its hour: the time coordinate is the
verification time of wgrib2, which for an accumulation is the end of the
interval (tools/README.md gives the check against a rain gauge). The
store of a year holds the hours that end in it, from 00:00 on 1 January.

--download copies into <data>/aorc/<year>.zarr/ the metadata of the store
(not its consolidated .zmetadata, which GDAL does not need), its coordinate
arrays whole (time, latitude, longitude: about 100 small
files) and the chunks of APCP_surface that hold the rain grid in the hours
wanted (each chunk is a block of hours by 128 x 256 cells, 0.1 to 2 MB),
keeping any file already there. GDAL's Zarr driver (through rasterio) reads
that local copy. A chunk that is not there stops the read: GDAL would fill
it with the fill value.

Each hour is checked when it is read: its time in the store's time array,
the axes and units of the variable, evenly spaced latitudes and
longitudes, and no missing value in the cells read.
"""
import datetime as dt
import json

import numpy as np

from .files import write_whole
from .grid import PrepError

BUCKET = "https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com"
UTC = dt.timezone.utc
FIRST_HOUR = dt.datetime(1979, 2, 1, 1, tzinfo=UTC)   # end of the first hour of the record
VARIABLE = "APCP_surface"
COORDS = ("time", "latitude", "longitude")
DIMS = ["time", "latitude", "longitude"]
UNITS = "kg/m^2"
CELL_DEG = 0.008333        # the spacing of both axes in every store
SPACING_TOL = 1e-6         # degrees: each coordinate within this of the even lattice
HOUR = dt.timedelta(hours=1)


def hours(start, end):
    """The ends of the AORC hours from start to end, in order: both on whole
    hours, as the AORC hours are."""
    for t, opt in ((start, "--start"), (end, "--end")):
        if (t.minute, t.second, t.microsecond) != (0, 0, 0):
            raise PrepError(f"{opt} {t:%Y-%m-%dT%H:%M:%S}: AORC rain needs whole hours")
    if start < FIRST_HOUR - HOUR:
        raise PrepError(f"--start {start:%Y-%m-%dT%H:%M}: AORC starts with the hour ending "
                        f"{FIRST_HOUR:%Y-%m-%dT%H:%M} UTC")
    if end > dt.datetime.now(UTC):
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M}: in the future")
    t = start + HOUR
    out = []
    while t - HOUR < end:
        out.append(t)
        t += HOUR
    return out


def year_of(t1):
    """The year of the store that holds the hour ending at t1."""
    return t1.year


def store_dir(folder, year):
    return folder / f"{year}.zarr"


def _json(path, what):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError) as e:
        raise PrepError(f"{path}: {what} not readable ({e}); give --download or delete it")


def _fetch(url, path):
    from .fetch import _open
    raw = _open(url, timeout=180)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_whole(path, lambda f: f.write(raw), "wb")


def _chunk_count(shape, chunks):
    return [-(-n // c) for n, c in zip(shape, chunks)]


def chunk_names(meta, t_index, rows, cols):
    """The chunk files of the variable that hold time indices t_index, latitude
    indices rows (lo, hi exclusive) and longitude indices cols."""
    sep = meta.get("dimension_separator", ".")
    ct, cy, cx = meta["chunks"]
    names = []
    for kt in sorted({i // ct for i in t_index}):
        for ky in range(rows[0] // cy, (rows[1] - 1) // cy + 1):
            for kx in range(cols[0] // cx, (cols[1] - 1) // cx + 1):
                names.append(sep.join(str(k) for k in (kt, ky, kx)))
    return names


def download_meta(folder, year, log=print):
    """The metadata and the whole coordinate arrays of one year's store;
    returns the number of files fetched."""
    root = store_dir(folder, year)
    base = f"{BUCKET}/{year}.zarr"
    n = 0
    for name in (".zgroup", ".zattrs"):
        if not (root / name).is_file():
            _fetch(f"{base}/{name}", root / name)
            n += 1
    for var in COORDS + (VARIABLE,):
        for name in (".zarray", ".zattrs"):
            if not (root / var / name).is_file():
                _fetch(f"{base}/{var}/{name}", root / var / name)
                n += 1
    for var in COORDS:
        meta = _json(root / var / ".zarray", "the array metadata")
        for k in range(_chunk_count(meta["shape"], meta["chunks"])[0]):
            if not (root / var / str(k)).is_file():
                _fetch(f"{base}/{var}/{k}", root / var / str(k))
                n += 1
    if n:
        log(f"AORC {year}: {n} metadata and coordinate files")
    return n


def download_chunks(folder, year, names, log=print):
    root = store_dir(folder, year)
    n = 0
    for name in names:
        p = root / VARIABLE / name
        if not p.is_file():
            log(f"AORC {year} {VARIABLE}/{name}")
            _fetch(f"{BUCKET}/{year}.zarr/{VARIABLE}/{name}", p)
            n += 1
    return n


def _read_1d(root, var):
    import warnings

    import rasterio
    try:
        with warnings.catch_warnings():
            # a coordinate array has no geotransform, which rasterio warns of
            warnings.simplefilter("ignore", rasterio.errors.NotGeoreferencedWarning)
            with rasterio.open(f'ZARR:"{root}":/{var}') as r:
                a = r.read(1).astype(np.float64)
    except rasterio.errors.RasterioError as e:
        raise PrepError(f"{root}/{var}: not readable ({e}); give --download or delete it")
    if a.shape[0] != 1:
        raise PrepError(f"{root}/{var}: not one axis ({a.shape})")
    return a[0]


def _axis(a, what, root):
    """First value and spacing of an evenly spaced axis, checked."""
    step = (a[-1] - a[0]) / (a.size - 1)
    if abs(step - CELL_DEG) > SPACING_TOL:
        raise PrepError(f"{root}: {what} spacing {float(step)!r}, not {CELL_DEG} degree")
    off = np.abs(a - (a[0] + step * np.arange(a.size))).max()
    if off > SPACING_TOL:
        raise PrepError(f"{root}: {what} not evenly spaced ({off:.3g} degree off)")
    return a[0], step


class Store:
    """The local copy of one year's store: its grid, times and rain metadata."""

    def __init__(self, folder, year):
        self.year = year
        self.root = root = store_dir(folder, year)
        if not (root / VARIABLE / ".zarray").is_file():
            raise PrepError(f"--data {folder}: no AORC store {root.name}; give --download")
        self.meta = meta = _json(root / VARIABLE / ".zarray", "the array metadata")
        attrs = _json(root / VARIABLE / ".zattrs", "the array attributes")
        if attrs.get("_ARRAY_DIMENSIONS") != DIMS:
            raise PrepError(f"{root}/{VARIABLE}: axes {attrs.get('_ARRAY_DIMENSIONS')}, "
                            f"not {DIMS}")
        if attrs.get("units") != UNITS:
            raise PrepError(f"{root}/{VARIABLE}: units {attrs.get('units')!r}, not {UNITS!r}")
        if meta.get("dtype") != "<i2":
            raise PrepError(f"{root}/{VARIABLE}: values of {meta.get('dtype')}, not <i2")
        self.scale = float(attrs.get("scale_factor", 1.0))
        self.offset = float(attrs.get("add_offset", 0.0))
        self.missing = {int(attrs[k]) for k in ("_FillValue", "missing_value") if k in attrs}
        nt, ny, nx = meta["shape"]
        tu = _json(root / "time" / ".zattrs", "the attributes of time").get("units")
        if tu != "seconds since 1970-01-01":
            raise PrepError(f"{root}/time: units {tu!r}, not 'seconds since 1970-01-01'")
        self.time = _read_1d(root, "time")
        if np.any(np.diff(self.time) <= 0):
            raise PrepError(f"{root}/time: not increasing")
        lat, lon = _read_1d(root, "latitude"), _read_1d(root, "longitude")
        if (self.time.size, lat.size, lon.size) != (nt, ny, nx):
            raise PrepError(f"{root}: axes of {self.time.size}, {lat.size}, {lon.size} values "
                            f"for {VARIABLE} of {meta['shape']}")
        lat0, dlat = _axis(lat, "latitude", root)
        lon0, dlon = _axis(lon, "longitude", root)
        if lat[-1] <= lat0 or lon[-1] <= lon0:
            raise PrepError(f"{root}: latitudes or longitudes not increasing")
        self.dlat, self.dlon = dlat, dlon
        self.shape = (ny, nx)
        # north up for the weights: row 0 is the northern row of cells
        from affine import Affine      # here: the rest of the module needs numpy only
        self.transform = Affine(dlon, 0.0, lon0 - dlon / 2.0,
                                0.0, -dlat, lat0 + (ny - 0.5) * dlat)

    def same_grid(self, other):
        return (self.shape == other.shape
                and np.allclose(tuple(self.transform)[:6], tuple(other.transform)[:6],
                                rtol=0.0, atol=1e-9))

    def index(self, t1):
        """The time index of the hour ending at t1, checked against the time array."""
        stamp = t1.timestamp()
        i = int(np.searchsorted(self.time, stamp))
        if not i < self.time.size or self.time[i] != stamp:
            raise PrepError(f"{self.root}: no hour ending {t1:%Y-%m-%dT%H:%M} UTC in its time "
                            f"axis ({_stamp(self.time[0])} to {_stamp(self.time[-1])})")
        return i

    def window_rows(self, weights):
        """Latitude indices (lo, hi) of the weights' window, which is north first."""
        ny = self.shape[0]
        return ny - (weights.row0 + weights.nrow), ny - weights.row0

    def chunks(self, t_index, weights):
        cols = (weights.col0, weights.col0 + weights.ncol)
        return chunk_names(self.meta, t_index, self.window_rows(weights), cols)

    def read(self, t1, weights):
        """The depth (mm) of the hour ending at t1 over the window of `weights`,
        flattened north first."""
        import rasterio
        from rasterio.windows import Window
        i = self.index(t1)
        missing = [c for c in self.chunks([i], weights)
                   if not (self.root / VARIABLE / c).is_file()]
        if missing:
            raise PrepError(f"{self.root}: no {VARIABLE} chunk {missing[0]} (the hour ending "
                            f"{t1:%Y-%m-%dT%H:%M} UTC); give --download")
        r0, r1 = self.window_rows(weights)
        try:
            with rasterio.open(f'ZARR:"{self.root}":/{VARIABLE}:{i}') as r:
                if r.shape != self.shape:
                    raise PrepError(f"{self.root}: {VARIABLE} of {r.shape}, not {self.shape}")
                raw = r.read(1, window=Window(weights.col0, r0, weights.ncol, r1 - r0))
        except rasterio.errors.RasterioError as e:
            raise PrepError(f"{self.root}: {VARIABLE} at {t1:%Y-%m-%dT%H:%M} not readable ({e})")
        raw = raw[::-1]
        bad = np.isin(raw, list(self.missing))
        if bad.any():
            raise PrepError(f"{self.root}: {int(bad.sum())} missing values in the hour ending "
                            f"{t1:%Y-%m-%dT%H:%M} UTC over the rain grid")
        return (raw.astype(np.float64) * self.scale + self.offset).ravel()


def _stamp(s):
    return dt.datetime.fromtimestamp(float(s), UTC).strftime("%Y-%m-%dT%H:%M")
