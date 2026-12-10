"""A raster from a file of any GDAL format, or from a CF NetCDF file read without GDAL.

A NetCDF file is read with the netCDF4 library, not with GDAL's netCDF
driver. The variable, its axes, its coordinate system (CF grid_mapping),
its packing (scale_factor, add_offset) and its missing values (_FillValue,
missing_value, valid_min, valid_max, valid_range) are read by the rules of
the CF conventions. The part over the grid is then handed on as an
in-memory GeoTIFF, north up, so that the bed and the land cover take the
same path whatever the format.
"""
import contextlib
import math

import numpy as np

from .grid import PrepError

CLASSIC = (b"CDF\x01", b"CDF\x02", b"CDF\x05")
HDF5 = b"\x89HDF\r\n\x1a\n"
NETCDF4_SUFFIXES = (".nc", ".nc4", ".netcdf", ".cdf")
X_NAMES, Y_NAMES = {"x", "lon", "longitude"}, {"y", "lat", "latitude"}
X_STANDARD = {"projection_x_coordinate", "longitude", "grid_longitude"}
Y_STANDARD = {"projection_y_coordinate", "latitude", "grid_latitude"}
# metres in one unit of a projected coordinate
LENGTH_UNITS = {"m": 1.0, "metre": 1.0, "meter": 1.0, "metres": 1.0, "meters": 1.0,
                "km": 1000.0, "kilometre": 1000.0, "kilometer": 1000.0,
                "kilometres": 1000.0, "kilometers": 1000.0,
                "ft": 0.3048, "foot": 0.3048, "feet": 0.3048,
                "us_survey_foot": 1200.0 / 3937.0, "us_survey_feet": 1200.0 / 3937.0}
CLASS_NODATA = np.iinfo(np.int32).min
PAD = 3   # source cells kept around the grid; the bed and land cover use 2


def is_netcdf(path):
    """True for a NetCDF-3 file, or an HDF5 file with a NetCDF suffix (NetCDF-4)."""
    with open(path, "rb") as f:
        head = f.read(8)
    if head[:4] in CLASSIC:
        return True
    return head == HDF5 and str(path).lower().endswith(NETCDF4_SUFFIXES)


def _degree_way(u):
    """'E', 'N', '' (plain degrees) or None for a units string, by the CF spellings."""
    key = u.strip().lower().replace(" ", "_")
    for head in ("degrees", "degree"):
        if key.startswith(head):
            return {"": "", "_east": "E", "_e": "E", "e": "E",
                    "_north": "N", "_n": "N", "n": "N"}.get(key[len(head):])
    return None


def _attrs(v):
    return {k: v.getncattr(k) for k in v.ncattrs()}


def _text(a, key):
    s = a.get(key)
    return s.strip() if isinstance(s, str) else ""


def _axis(name, cv):
    """'X', 'Y' or None for the coordinate variable `cv` of the dimension `name`."""
    a = _attrs(cv)
    axis = _text(a, "axis").upper()
    sn = _text(a, "standard_name")
    way = _degree_way(_text(a, "units"))
    if axis == "X" or sn in X_STANDARD or way == "E":
        return "X"
    if axis == "Y" or sn in Y_STANDARD or way == "N":
        return "Y"
    if name.lower() in X_NAMES:
        return "X"
    if name.lower() in Y_NAMES:
        return "Y"
    return None


def _is_lonlat(cv):
    """True for true longitude or latitude (standard_name or degrees_east / _north)."""
    a = _attrs(cv)
    return (_text(a, "standard_name") in ("longitude", "latitude")
            or _degree_way(_text(a, "units")) in ("E", "N"))


def _in_degrees(cv):
    """True for longitude, latitude, or rotated-pole grid_longitude / grid_latitude."""
    a = _attrs(cv)
    return (_is_lonlat(cv) or _degree_way(_text(a, "units")) == ""
            or _text(a, "standard_name") in ("grid_longitude", "grid_latitude"))


def _skip_names(ds):
    """The names that are not data variables: the dimensions, and the
    grid_mapping, bounds and coordinates that the variables name."""
    skip = set(ds.dimensions)
    for v in ds.variables.values():
        a = _attrs(v)
        skip |= set(_text(a, "grid_mapping").replace(":", " ").split()[:1])
        skip |= set(_text(a, "bounds").split())
        skip |= set(_text(a, "coordinates").split())
    return skip


def _choose(ds, var, what, path, opt):
    """The data variable: `var`, or the only one with two axes of more than one value."""
    if var is not None:
        if var not in ds.variables:
            raise PrepError(f"{what} {path}: no variable '{var}' (it has "
                            f"{', '.join(sorted(ds.variables)) or 'none'})")
        return ds.variables[var]
    skip = _skip_names(ds)
    found = [n for n, v in ds.variables.items()
             if n not in skip and sum(ds.dimensions[d].size > 1 for d in v.dimensions) == 2]
    if len(found) != 1:
        names = ", ".join(sorted(found)) if found else "none"
        raise PrepError(f"{what} {path}: {len(found)} variables could be the raster "
                        f"({names}); give {opt}")
    return ds.variables[found[0]]


def _crs(ds, v, lonlat, degrees, length, what, path):
    """The coordinate system of `v` (pyproj) and how it was found.

    `length` is metres in one unit of the projected coordinates (None in
    degrees). CF gives false_easting and false_northing in those units;
    without crs_wkt, pyproj builds the system in metres, so they are
    brought to metres first.
    """
    from pyproj import CRS
    gm = _text(_attrs(v), "grid_mapping")
    if not gm:
        if lonlat:
            return (CRS.from_epsg(4326),
                    "no grid_mapping, longitude and latitude taken on WGS 84")
        if degrees:
            raise PrepError(f"{what} {path}: variable '{v.name}' has no grid_mapping and its "
                            f"coordinates are not marked as longitude and latitude "
                            f"(standard_name longitude / latitude, or units degrees_east / "
                            f"degrees_north), so no coordinate system")
        raise PrepError(f"{what} {path}: variable '{v.name}' has no grid_mapping, "
                        f"so no coordinate system")
    name = gm.split(":")[0].split()[0]
    if name not in ds.variables:
        raise PrepError(f"{what} {path}: grid_mapping '{name}' is not a variable of the file")
    cf = _attrs(ds.variables[name])
    if not ("crs_wkt" in cf or "spatial_ref" in cf) and length not in (None, 1.0):
        for k in ("false_easting", "false_northing"):
            if k in cf:
                cf[k] = float(cf[k]) * length
    try:
        crs = CRS.from_cf(cf)
    except Exception as e:   # pyproj raises several kinds on a mapping it cannot read
        raise PrepError(f"{what} {path}: grid_mapping '{name}' is not a coordinate system "
                        f"pyproj can read ({e})")
    if crs.is_geographic != degrees:
        raise PrepError(f"{what} {path}: grid_mapping '{name}' is "
                        f"{'geographic' if crs.is_geographic else 'projected'} but the "
                        f"coordinates are {'in degrees' if degrees else 'not in degrees'}")
    return crs, f"coordinate system from grid_mapping '{name}'"


def _length(cvx, cvy, degrees, what, path):
    """Metres in one unit of the projected coordinates: None in degrees or with no units."""
    if degrees:
        return None
    got = []
    for cv in (cvx, cvy):
        u = _text(_attrs(cv), "units")
        key = u.lower().replace(" ", "_")
        if key and key not in LENGTH_UNITS:
            raise PrepError(f"{what} {path}: coordinate '{cv.name}' in '{u}', not a length "
                            f"this script knows ({', '.join(sorted(LENGTH_UNITS))})")
        got.append(LENGTH_UNITS.get(key))
    if got[0] != got[1]:
        raise PrepError(f"{what} {path}: coordinates '{cvx.name}' and '{cvy.name}' are in "
                        f"different units")
    return got[0]


def _factor(cv, crs, length, what, path):
    """Units of the coordinate system in one unit of the coordinate variable `cv`."""
    u = _text(_attrs(cv), "units")
    if crs.is_geographic:
        if u and _degree_way(u) is None:
            raise PrepError(f"{what} {path}: coordinate '{cv.name}' in '{u}', not degrees")
        return 1.0
    if length is None:
        return 1.0
    return length / crs.axis_info[0].unit_conversion_factor


def _spacing(raw, factor, name, what, path, tol=1e-6):
    """The regular centres of the coordinate `raw` times `factor`, and their step.

    The step and the first centre are fitted to all values (least squares),
    so that values rounded in storage do not move the grid; exact centres
    keep the step of their end values.
    A coordinate stored with a resolution (one unit in the last place)
    above 1% of the step is refused: its cells cannot be placed. A centre
    more than `tol` steps (and two units in the last place) off the fit is
    refused too.
    """
    dtype = raw.dtype
    c = np.ma.filled(raw, np.nan).astype(np.float64) * factor
    if c.size < 2:
        raise PrepError(f"{what} {path}: coordinate '{name}' has {c.size} value; "
                        f"the cell size needs two or more")
    if not np.isfinite(c).all():
        raise PrepError(f"{what} {path}: coordinate '{name}' has values that are not finite")
    d = (c[-1] - c[0]) / (c.size - 1)
    big = np.abs(c).max() / abs(factor)
    ulp = (float(np.spacing(np.array(big, dtype=dtype))) * abs(factor)
           if np.issubdtype(dtype, np.floating) else 0.0)
    if d == 0.0:
        raise PrepError(f"{what} {path}: coordinate '{name}' is not evenly spaced; "
                        f"only a regular grid is taken")
    if ulp > 0.01 * abs(d):
        raise PrepError(f"{what} {path}: coordinate '{name}' is stored as {dtype}, whose "
                        f"step near {big:.6g} is {ulp:.3g}, more than 1% of the cell "
                        f"{abs(d):.6g}; write the coordinates as float64")
    i = np.arange(c.size, dtype=np.float64)
    ii = i - i.mean()
    step = np.dot(ii, c - c[0]) / np.dot(ii, ii)       # least squares over all centres
    if abs(step - d) > 1e-12 * abs(d):
        d = step
    off = np.mean(c - c[0] - i * d)
    if abs(off) <= 1e-9 * abs(d):
        off = 0.0          # exact centres stay exact
    fit = c[0] + off + i * d
    if np.abs(c - fit).max() > tol * abs(d) + 2.0 * ulp:
        raise PrepError(f"{what} {path}: coordinate '{name}' is not evenly spaced; "
                        f"only a regular grid is taken")
    return fit, d


def _span(c, d, lo, hi):
    """Index slice of `c` (step d) holding [lo, hi] and PAD cells each side, or None."""
    f0, f1 = sorted(((lo - c[0]) / d, (hi - c[0]) / d))
    i0, i1 = max(math.floor(f0) - PAD, 0), min(math.floor(f1) + PAD + 2, c.size)
    return slice(i0, i1) if i1 > i0 else None


class Layout:
    """Where the grid lies in a variable: its x and y dimensions, the coordinate
    system, the slices that cover the grid and the transform of what they read."""


def _dataset(path, what):
    """The netCDF4 Dataset of `path`, with a message for each way it can fail."""
    try:
        import netCDF4
    except ImportError:
        raise PrepError(f"{what} {path}: a NetCDF file needs the Python package netCDF4")
    try:
        return netCDF4.Dataset(path)
    except OSError as e:
        raise PrepError(f"{what} {path}: not a NetCDF file netCDF4 can read ({e})")


def _layout(ds, v, keep, grid, what, path, tol=1e-6):
    """The Layout of variable `v` over `grid`; `keep` names its two x and y dimensions.

    `tol` is how far, in steps, a coordinate may lie off a regular grid (_spacing).
    """
    from rasterio.crs import CRS as RioCRS
    from rasterio.transform import from_origin
    from rasterio.warp import transform_bounds
    axes = {}
    for d in keep:
        if d not in ds.variables or ds.variables[d].ndim != 1:
            raise PrepError(f"{what} {path}: dimension '{d}' has no coordinate variable; "
                            f"only a grid with 1-D x and y coordinates is taken")
        ax = _axis(d, ds.variables[d])
        if ax is None or ax in axes:
            raise PrepError(f"{what} {path}: cannot tell x from y in "
                            f"({', '.join(keep)}); give their coordinates axis, "
                            f"standard_name or units attributes")
        axes[ax] = d
    cvx, cvy = ds.variables[axes["X"]], ds.variables[axes["Y"]]
    lonlat = _is_lonlat(cvx) and _is_lonlat(cvy)
    degrees = _in_degrees(cvx) and _in_degrees(cvy)
    length = _length(cvx, cvy, degrees, what, path)
    crs, how = _crs(ds, v, lonlat, degrees, length, what, path)
    cx, dx = _spacing(cvx[:], _factor(cvx, crs, length, what, path), cvx.name, what, path,
                      tol)
    cy, dy = _spacing(cvy[:], _factor(cvy, crs, length, what, path), cvy.name, what, path,
                      tol)
    rcrs = RioCRS.from_wkt(crs.to_wkt())
    b = transform_bounds(grid.crs, rcrs, grid.x0, grid.y0, grid.x1, grid.y1,
                         densify_pts=41)
    shift = 0.0
    if crs.is_geographic:
        if b[0] > b[2]:
            raise PrepError(f"{what} {path}: the grid crosses the 180 degree meridian; "
                            f"such a grid is not taken")
        lo, hi = min(cx[0], cx[-1]), max(cx[0], cx[-1])
        for s in (0.0, 360.0, -360.0, None):   # longitudes 0 to 360 or -180 to 180
            if s is None:
                raise PrepError(f"{what} {path}: the raster does not cover the grid (its "
                                f"longitudes run from {lo:g} to {hi:g}; a grid across "
                                f"the file's own seam is not taken)")
            if b[0] + s >= lo - abs(dx) / 2 and b[2] + s <= hi + abs(dx) / 2:
                shift = s
                break
    sx = _span(cx, dx, b[0] + shift, b[2] + shift)
    sy = _span(cy, dy, b[1], b[3])
    if sx is None or sy is None:
        raise PrepError(f"{what} {path}: the raster does not cover the grid")
    x = cx[sx] - shift
    y = cy[sy]
    L = Layout()
    L.dims, L.x, L.y, L.sx, L.sy = list(v.dimensions), axes["X"], axes["Y"], sx, sy
    L.flip_x, L.flip_y = dx < 0, dy > 0
    x0 = x[-1] if L.flip_x else x[0]
    y0 = y[-1] if L.flip_y else y[0]
    L.crs, L.how = rcrs, how
    L.transform = from_origin(x0 - abs(dx) / 2.0, y0 + abs(dy) / 2.0, abs(dx), abs(dy))
    return L


def _slab(v, L, fixed=None):
    """The values of `v` under the Layout L, masked, rows north first.

    `fixed` gives the index of each other dimension; one not given is 0.
    """
    fixed = fixed or {}
    index = tuple(L.sx if d == L.x else L.sy if d == L.y else fixed.get(d, 0)
                  for d in L.dims)
    v.set_auto_maskandscale(True)
    z = np.ma.masked_invalid(np.ma.asarray(v[index]))   # the integer index drops dims
    if L.dims.index(L.y) > L.dims.index(L.x):
        z = z.T
    if L.flip_x:
        z = z[:, ::-1]
    if L.flip_y:
        z = z[::-1, :]
    return z


def _read(path, var, grid, what, opt, classes):
    """The values over the grid (north first), the rasterio CRS, transform, units, note."""
    if var is not None and not var.strip():
        raise PrepError(f"{opt} must not be empty")
    ds = _dataset(path, what)
    with ds:
        v = _choose(ds, var, what, path, opt)
        dims = list(v.dimensions)
        empty = [d for d in dims if ds.dimensions[d].size == 0]
        if empty:
            raise PrepError(f"{what} {path}: variable '{v.name}' has dimensions with no "
                            f"value ({', '.join(empty)})")
        keep = [d for d in dims if ds.dimensions[d].size > 1]
        if len(keep) != 2:
            raise PrepError(f"{what} {path}: variable '{v.name}' has {len(keep)} dimensions "
                            f"of more than one value ({', '.join(keep) or 'none'}); "
                            f"a raster needs 2")
        L = _layout(ds, v, keep, grid, what, path)
        a = _attrs(v)
        if classes:
            if not np.issubdtype(v.dtype, np.integer):
                raise PrepError(f"{what} {path}: variable '{v.name}' holds values of type "
                                f"{v.dtype}, not classes")
            packed = [k for k in ("scale_factor", "add_offset") if k in a]
            if packed:
                raise PrepError(f"{what} {path}: variable '{v.name}' has "
                                f"{' and '.join(packed)}; classes are whole numbers as stored")
        z = _slab(v, L)
        if classes:
            vals = z.compressed()
            if vals.size and (vals.min() <= CLASS_NODATA or vals.max() > np.iinfo(np.int32).max):
                raise PrepError(f"{what} {path}: classes outside the 32-bit integers")
            out = z.astype(np.int64).filled(CLASS_NODATA).astype(np.int32)
        else:
            out = z.astype(np.float64).filled(np.nan)
        units = _text(a, "units") or None
        name = v.name
    squeezed = [d for d in dims if d not in keep]
    note = f"NetCDF variable '{name}', {L.how}" + (
        f", dimensions of one value dropped: {', '.join(squeezed)}" if squeezed else "")
    return out, L.crs, L.transform, units, note


@contextlib.contextmanager
def open_raster(path, what, grid, var=None, opt="--var", classes=False):
    """A rasterio dataset of `path`, and a note: '' for GDAL, how a NetCDF file was read.

    `var` names the NetCDF variable; with a file GDAL reads it must be None.
    With `classes`, a NetCDF variable must hold whole numbers, not packed;
    its missing values become the no-data value -2147483648.
    """
    import rasterio
    from rasterio.io import MemoryFile
    if not is_netcdf(path):
        if var is not None:
            raise PrepError(f"{opt} is for a NetCDF file; {path} is neither NetCDF-3 nor "
                            f"HDF5 named {', '.join(NETCDF4_SUFFIXES)} (NetCDF-4)")
        try:
            r = rasterio.open(path)
        except rasterio.errors.RasterioIOError as e:
            raise PrepError(f"{what} {path}: not a raster ({e})")
        with r:
            yield r, ""
        return
    a, crs, t, units, note = _read(path, var, grid, what, opt, classes)
    with MemoryFile() as mem:
        with mem.open(driver="GTiff", width=a.shape[1], height=a.shape[0], count=1,
                      dtype=a.dtype, crs=crs, transform=t,
                      nodata=CLASS_NODATA if classes else np.nan) as w:
            w.write(a, 1)
            if units:
                w.units = (units,)
        with mem.open() as r:
            yield r, note
