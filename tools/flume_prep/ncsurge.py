"""Wind and air pressure for FLUME from a CF NetCDF file, read without GDAL.

Each variable has a time dimension and two dimensions in x and y (any other
dimension must have one value). Its grid, coordinate system, packing and
missing values are read as for a NetCDF bed (netcdf.py), its times as for
NetCDF rain (ncrain.py). Each value is taken at its time (a point in time):
FLUME runs between the entries of an index, so a mean over an interval
(cell_methods 'time: mean') is refused.

The values are sampled at the centres of an output grid on the run's
coordinate system by bilinear interpolation between the centres of the
file's cells, the way FLUME samples a grid at its own cells. The output
grid covers the domain and one more cell on each side, so FLUME's own
interpolation near the edge of the domain reads cells of the file, not the
edge cells held.

Wind: the two components are turned onto the x and y axes of the run.
The frame of the file's components comes from their standard_name
(eastward_wind / northward_wind: east and north; x_wind / y_wind: the axes
of the file's grid), from the file's coordinates when they are longitude and
latitude (then east and north are the axes), or from --wind-frame. At each
output cell the unit vectors of the two directions of that frame are taken
in the run's system from the projection by central differences, and the
wind is u e1 + v e2. The speed is kept where e1 and e2 are at right angles:
in any conformal map (UTM, Lambert conformal, polar stereographic, Mercator)
and for east and north in most conic maps. A model grid on a sphere taken
into a run on WGS84 is a little off (about 0.1 degree); surge.txt records
the largest angle off a right angle.

Pressure: the air pressure at mean sea level (FLUME's datum), not at the
ground: a pressure at the ground falls with the height of the ground (about
12 Pa per m) and would push the water uphill, towards the lower pressure on
high ground, where the air at rest does not.
"""
import datetime as dt
import math
import re
from pathlib import Path

import numpy as np

from . import ncrain, netcdf
from .grid import Grid, PrepError

UTC = dt.timezone.utc
WIND_MAX = 200.0                         # m/s in x and in y, as FLUME checks
PRESSURE_MIN, PRESSURE_MAX = 80000.0, 110000.0   # Pa, as FLUME checks
HEIGHT = 10.0                            # m: FLUME's wind is at 10 m
U_NAMES = ("eastward_wind", "x_wind", "grid_eastward_wind")
V_NAMES = ("northward_wind", "y_wind", "grid_northward_wind")
EARTH = {"eastward_wind": "earth", "northward_wind": "earth", "x_wind": "grid",
         "y_wind": "grid", "grid_eastward_wind": "grid", "grid_northward_wind": "grid"}
MSL_NAMES = ("air_pressure_at_mean_sea_level", "air_pressure_at_sea_level")
GROUND_NAMES = ("surface_air_pressure", "air_pressure")
# m/s in one unit of a speed
SPEED_UNITS = {}
for _f, _names in ((1.0, ("m/s", "m s-1", "m/sec", "meter/second", "metre/second",
                          "meters/second", "metres/second")),
                   (1.0 / 3.6, ("km/h", "km h-1", "km/hr", "km hr-1")),
                   (1852.0 / 3600.0, ("kt", "kts", "knot", "knots")),
                   (0.44704, ("mph", "mi/h", "mi h-1"))):
    for _n in _names:
        SPEED_UNITS[_n] = _f
# Pa in one unit of a pressure
PRESSURE_UNITS = {"pa": 1.0, "pascal": 1.0, "pascals": 1.0, "hpa": 100.0, "mbar": 100.0,
                  "millibar": 100.0, "millibars": 100.0, "mb": 100.0, "kpa": 1000.0}
FRAMES = ("earth", "grid")


def _check_name(name, opt):
    if name is not None and not name.strip():
        raise PrepError(f"{opt} must not be empty")


def _by_standard_name(ds, names):
    return sorted(n for n, v in ds.variables.items()
                  if netcdf._text(netcdf._attrs(v), "standard_name") in names)


def _cell(j):
    """Where output cell j (row, column) is, in the words of every message."""
    return (f"output cell row {j[0]} from the north, column {j[1]} from the west (row and "
            f"column 0 are the ring; see surge_x0 and surge_y0 in surge.txt)")


def _pick(ds, names, what, path, opt, kind, other):
    found = _by_standard_name(ds, names)
    if len(found) != 1:
        hint = f" (or --fields {other} if the file has none)" if not found else ""
        raise PrepError(f"{what} {path}: {len(found)} variables have the standard_name of "
                        f"{kind} ({', '.join(names)}"
                        f"{'; found ' + ', '.join(found) if found else ''}); give {opt}{hint}")
    return ds.variables[found[0]]


def _named(ds, name, what, path):
    if name not in ds.variables:
        raise PrepError(f"{what} {path}: no variable '{name}' (it has "
                        f"{', '.join(sorted(ds.variables)) or 'none'})")
    return ds.variables[name]


def _height(ds, v, what, path):
    """The height (m) of `v` from a coordinate with standard_name height, or None."""
    names = set(netcdf._text(netcdf._attrs(v), "coordinates").split())
    names |= {d for d in v.dimensions if ds.dimensions[d].size == 1}
    for n in sorted(names):
        if n not in ds.variables:
            continue
        c = ds.variables[n]
        a = netcdf._attrs(c)
        if netcdf._text(a, "standard_name") != "height":
            continue
        u = netcdf._text(a, "units")
        f = netcdf.LENGTH_UNITS.get(u.lower().replace(" ", "_"))
        if f is None:
            raise PrepError(f"{what} {path}: height '{n}' of '{v.name}' in "
                            f"'{u or 'no units'}', not a length")
        h = np.ma.filled(np.ma.asarray(c[:], dtype=np.float64), np.nan).ravel()
        if h.size != 1 or not np.isfinite(h).all():
            raise PrepError(f"{what} {path}: height '{n}' of '{v.name}' is not one finite "
                            f"value")
        return float(h[0]) * f
    return None


class _Field:
    """One NetCDF variable: its times (s from --start), its layout over the output
    grid and the factor to SI units. `values(i)` is the slab at time index i in SI
    units, north first, NaN where missing."""

    def __init__(self, ds, v, out, start, end, units, si, what, path):
        self.v, self.name = v, v.name
        empty = [d for d in v.dimensions if ds.dimensions[d].size == 0]
        if empty:
            raise PrepError(f"{what} {path}: variable '{v.name}' has dimensions with no "
                            f"value ({', '.join(empty)})")
        self.tdim = ncrain._time_dim(ds, v, what, path)
        keep = [d for d in v.dimensions if d != self.tdim and ds.dimensions[d].size > 1]
        if len(keep) != 2:
            raise PrepError(f"{what} {path}: variable '{v.name}' has {len(keep)} dimensions "
                            f"of more than one value besides time '{self.tdim}' "
                            f"({', '.join(keep) or 'none'}); it needs 2")
        a = netcdf._attrs(v)
        u = netcdf._text(a, "units")
        k = ncrain._key(u)
        if k not in units:
            raise PrepError(f"{what} {path}: variable '{v.name}' in '{u or 'no units'}', "
                            f"not {si} ({', '.join(sorted(units))})")
        self.units, self.factor = u, units[k]
        cm = netcdf._text(a, "cell_methods")
        cv = ds.variables[self.tdim]
        # CF names a dimension in cell_methods by its own name or by the
        # standard_name of its coordinate
        tnames = {self.tdim, netcdf._text(netcdf._attrs(cv), "standard_name") or self.tdim}
        alt = "|".join(re.escape(n) for n in sorted(tnames))
        m = re.search(rf"(?:^|\s)(?:{alt})\s*:(?:\s*\w+\s*:)*\s*(\w+)", cm)
        if m and m.group(1) != "point":
            raise PrepError(f"{what} {path}: variable '{v.name}' has cell_methods '{cm}', a "
                            f"{m.group(1)} over an interval; FLUME runs between values at "
                            f"points in time")
        self.cell_methods = (cm if cm else "none: taken as values at points in time")
        t, _, _, tol = ncrain._seconds(ds, cv, start, what, path)
        T = (end - start).total_seconds()

        def when(s):
            return f"{start + dt.timedelta(seconds=float(s)):%Y-%m-%dT%H:%M:%S}"
        if t[0] > tol or t[-1] < T - tol:
            raise PrepError(f"{what} {path}: '{v.name}' covers {when(t[0])} to "
                            f"{when(t[-1])} UTC, not --start to --end ({when(0)} to "
                            f"{when(T)})")
        # the last time at or before --start to the first at or after --end
        i0 = int(np.nonzero(t <= tol)[0][-1])
        i1 = int(np.nonzero(t >= T - tol)[0][0])
        self.t, self.entries = t, list(range(i0, i1 + 1))
        self.layout = netcdf._layout(ds, v, keep, out, what, path)
        self.squeezed = [d for d in v.dimensions if d != self.tdim and d not in keep]

    def values(self, i):
        z = netcdf._slab(self.v, self.layout, {self.tdim: i})
        return z.astype(np.float64).filled(np.nan) * self.factor


class Sampler:
    """Bilinear interpolation of a slab under a Layout at the centres of `out`.

    The output centres are taken to the file's system; each lies between four
    centres of the file's cells, and its value is their bilinear mean. A
    centre outside the file's centres, or one whose four cells hold a missing
    value with a weight above 0, stops the run.
    """

    def __init__(self, L, out, what, path, name):
        from pyproj import CRS, Transformer
        self.what, self.path, self.name = what, path, name
        src = CRS.from_wkt(L.crs.to_wkt())
        X, Y = out.centres()
        tr = Transformer.from_crs(CRS.from_user_input(out.crs), src, always_xy=True)
        sx, sy = tr.transform(X, Y)
        t = L.transform
        if src.is_geographic:
            sx = np.asarray(sx)
            mid = t.c + t.a * (L.sx.stop - L.sx.start) / 2.0
            sx = sx + 360.0 * np.round((mid - sx) / 360.0)   # onto the file's longitudes
        ny, nx = L.sy.stop - L.sy.start, L.sx.stop - L.sx.start
        fc = (np.asarray(sx) - t.c) / t.a - 0.5
        fr = (np.asarray(sy) - t.f) / t.e - 0.5
        eps = 1e-9
        bad = (fc < -eps) | (fc > nx - 1 + eps) | (fr < -eps) | (fr > ny - 1 + eps)
        if nx < 2 or ny < 2:
            raise PrepError(f"{what} {path}: '{name}' has {ny} x {nx} cells over the output "
                            f"grid; bilinear interpolation needs 2 or more each way")
        if bad.any():
            raise PrepError(f"{what} {path}: '{name}' does not cover the output grid and its "
                            f"ring of one cell ({int(bad.sum())} of {bad.size} output centres "
                            f"lie outside the centres of the file's cells)")
        fc, fr = np.clip(fc, 0.0, nx - 1), np.clip(fr, 0.0, ny - 1)
        self.c0 = np.minimum(np.floor(fc).astype(int), nx - 2)
        self.r0 = np.minimum(np.floor(fr).astype(int), ny - 2)
        self.wc, self.wr = fc - self.c0, fr - self.r0
        self.shape = (ny, nx)

    def __call__(self, z, label):
        if z.shape != self.shape:
            raise PrepError(f"{self.what} {self.path}: '{self.name}' {label}: slab of "
                            f"{z.shape}, expected {self.shape}")
        r0, c0, wr, wc = self.r0, self.c0, self.wr, self.wc
        out = np.zeros(r0.shape)
        for dr, dc, w in ((0, 0, (1 - wr) * (1 - wc)), (0, 1, (1 - wr) * wc),
                          (1, 0, wr * (1 - wc)), (1, 1, wr * wc)):
            v = z[r0 + dr, c0 + dc]
            miss = ~np.isfinite(v) & (w > 0.0)
            if miss.any():
                j = np.argwhere(miss)[0]
                raise PrepError(f"{self.what} {self.path}: '{self.name}' {label}: a missing "
                                f"value of the file is read by {_cell(j)}")
            out += np.where(w > 0.0, v, 0.0) * w
        return out


def frame_vectors(out, frame_crs, step):
    """Unit vectors (in the run's x and y) of the two axes of `frame_crs` at the
    centres of `out`: arrays e1x, e1y, e2x, e2y of the output's shape.

    Central differences of +-`step` (in the frame's units) along each axis of
    the frame are taken back to the run's system and made unit length. The
    earth frame is taken on WGS 84 longitude and latitude whatever the datum
    of the file: east and north differ between datums by micro-radians.
    """
    from pyproj import CRS, Transformer
    run = CRS.from_user_input(out.crs)
    fwd = Transformer.from_crs(run, frame_crs, always_xy=True)
    back = Transformer.from_crs(frame_crs, run, always_xy=True)
    X, Y = out.centres()
    a, b = fwd.transform(X, Y)
    a, b = np.asarray(a), np.asarray(b)
    vecs = []
    for da, db in ((step, 0.0), (0.0, step)):
        xp, yp = back.transform(a + da, b + db)
        xm, ym = back.transform(a - da, b - db)
        ex, ey = np.asarray(xp) - np.asarray(xm), np.asarray(yp) - np.asarray(ym)
        n = np.hypot(ex, ey)
        vecs += [ex / n, ey / n]
    return vecs


def out_grid(grid, cell):
    """The output grid: cells of `cell` m from one cell west and south of the
    run's corner, over the run and one cell more on each side."""
    if not isinstance(cell, (int, float)) or not math.isfinite(cell) or cell <= 0.0:
        raise PrepError(f"--surge-cell must be a finite number above 0 (got {cell!r})")
    nx = math.ceil(grid.nx * grid.cell / cell - 1e-9) + 2
    ny = math.ceil(grid.ny * grid.cell / cell - 1e-9) + 2
    if nx * ny > 2 ** 26:
        raise PrepError(f"--surge-cell {cell:g}: {nx} x {ny} cells per grid; give a larger "
                        f"--surge-cell")
    return Grid(grid.crs, grid.x0 - cell, grid.y0 - cell, nx, ny, float(cell))


def source_spacing(ds, v, grid, what, path):
    """The smaller spacing (m, in the run's system) of the cells of `v` at the
    centre of the run, for the default --surge-cell."""
    from pyproj import CRS, Transformer
    tdim = ncrain._time_dim(ds, v, what, path)
    keep = [d for d in v.dimensions if d != tdim and ds.dimensions[d].size > 1]
    if len(keep) != 2:
        raise PrepError(f"{what} {path}: variable '{v.name}' has {len(keep)} dimensions "
                        f"of more than one value besides time '{tdim}' "
                        f"({', '.join(keep) or 'none'}); it needs 2")
    L = netcdf._layout(ds, v, keep, grid, what, path)
    src = CRS.from_wkt(L.crs.to_wkt())
    run = CRS.from_user_input(grid.crs)
    xc, yc = (grid.x0 + grid.x1) / 2.0, (grid.y0 + grid.y1) / 2.0
    a, b = Transformer.from_crs(run, src, always_xy=True).transform(xc, yc)
    back = Transformer.from_crs(src, run, always_xy=True)
    d = []
    for da, db in ((L.transform.a, 0.0), (0.0, -L.transform.e)):
        x1, y1 = back.transform(a + da / 2, b + db / 2)
        x0, y0 = back.transform(a - da / 2, b - db / 2)
        d.append(math.hypot(x1 - x0, y1 - y0))
    return min(d)


class Surge:
    """Wind and pressure variables of a NetCDF file over a run, from --start to --end.

    Inside a with-block: `wind` and `pressure` are None or a dict of what was
    found (names, units, frame, height, entries, note); `wind_grids()` yields
    (t s from --start, utc time, wx, wy) and `pressure_grids()` (t, utc, p),
    on `out`, north first, in m/s and Pa.
    """

    def __init__(self, path, grid, start, end, wind=True, pressure=True, wind_vars=None,
                 pressure_var=None, frame=None, cell=None, what="--netcdf"):
        self.path, self.grid, self.start, self.end = path, grid, start, end
        self.want_wind, self.want_pressure = wind, pressure
        self.wind_vars, self.pressure_var, self.frame = wind_vars, pressure_var, frame
        self.cell, self.what = cell, what

    def __enter__(self):
        path, what = self.path, self.what
        if not Path(path).is_file():
            raise PrepError(f"{what} {path}: no such file")
        if not netcdf.is_netcdf(path):
            raise PrepError(f"{what} {path}: neither NetCDF-3 nor HDF5 named "
                            f"{', '.join(netcdf.NETCDF4_SUFFIXES)} (NetCDF-4)")
        self.ds = netcdf._dataset(path, what)
        try:
            self._open()
        except BaseException:
            self.ds.close()
            raise
        return self

    def __exit__(self, *exc):
        self.ds.close()
        return False

    def _open(self):
        ds, path, what = self.ds, self.path, self.what
        if not (self.want_wind or self.want_pressure):
            raise PrepError("nothing to write: neither wind nor pressure")
        if (self.end - self.start).total_seconds() <= 0:
            raise PrepError(f"--end {self.end:%Y-%m-%dT%H:%M:%S} must be after --start "
                            f"{self.start:%Y-%m-%dT%H:%M:%S}")
        if self.frame is not None and self.frame not in FRAMES:
            raise PrepError(f"--wind-frame {self.frame}: must be earth or grid")
        if not self.want_wind:
            given = [o for o, x in (("--wind-vars", self.wind_vars),
                                    ("--wind-frame", self.frame)) if x is not None]
            if given:
                raise PrepError(f"{', '.join(given)}: for the wind, which is not written")
        if not self.want_pressure and self.pressure_var is not None:
            raise PrepError("--pressure-var: for the pressure, which is not written")
        uv = pv = None
        if self.want_wind:
            if self.wind_vars is not None:
                for n in self.wind_vars:
                    _check_name(n, "--wind-vars")
                uv = [_named(ds, n, what, path) for n in self.wind_vars]
                if uv[0].name == uv[1].name:
                    raise PrepError(f"--wind-vars: the same variable '{uv[0].name}' twice")
            else:
                uv = [_pick(ds, U_NAMES, what, path, "--wind-vars", "the wind in x",
                            "pressure"),
                      _pick(ds, V_NAMES, what, path, "--wind-vars", "the wind in y",
                            "pressure")]
        if self.want_pressure:
            if self.pressure_var is not None:
                _check_name(self.pressure_var, "--pressure-var")
                pv = _named(ds, self.pressure_var, what, path)
            else:
                ground = _by_standard_name(ds, GROUND_NAMES)
                if not _by_standard_name(ds, MSL_NAMES) and len(ground) == 1:
                    pv = ds.variables[ground[0]]    # refused below, with the reason
                else:
                    pv = _pick(ds, MSL_NAMES, what, path, "--pressure-var",
                               "the pressure at mean sea level", "wind")
        first = uv[0] if uv else pv
        raw = source_spacing(ds, first, self.grid, what, path)
        self.spacing = raw
        if self.cell is None:
            # a quarter of the file's spacing: the second bilinear step (FLUME's,
            # from these grids to its cells) then smooths little more than the first
            self.cell = max(self.grid.cell, float(math.floor(raw / 4.0)))
            self.cell_how = (f"a quarter of the file's spacing at the run's centre "
                             f"({raw:.6g} m), in whole m, at least --cell")
        else:
            self.cell_how = "--surge-cell"
            if isinstance(self.cell, (int, float)) and self.cell > raw * (1.0 + 1e-6):
                raise PrepError(f"--surge-cell {self.cell:g}: coarser than the file's "
                                f"spacing at the run's centre ({raw:.6g} m); the cells of the "
                                f"file between the output centres would be skipped")
        self.out = out_grid(self.grid, self.cell)
        self.wind = self._open_wind(uv) if uv else None
        self.pressure = self._open_pressure(pv) if pv else None

    def _open_wind(self, uv):
        from pyproj import CRS
        ds, path, what, out = self.ds, self.path, self.what, self.out
        f = [_Field(ds, v, out, self.start, self.end, SPEED_UNITS, "a speed", what, path)
             for v in uv]
        if not np.array_equal(f[0].t, f[1].t):
            raise PrepError(f"{what} {path}: '{f[0].name}' and '{f[1].name}' have different "
                            f"times")
        sn = [netcdf._text(netcdf._attrs(v), "standard_name") for v in uv]
        frames = {EARTH[s] for s in sn if s in EARTH}
        for s, want, n in zip(sn, (U_NAMES, V_NAMES), (f[0].name, f[1].name)):
            other = V_NAMES if want is U_NAMES else U_NAMES
            if s in other:
                raise PrepError(f"{what} {path}: '{n}' has standard_name '{s}', the other "
                                f"component; --wind-vars takes x (east) first, then y")
        if len(frames) > 1:
            raise PrepError(f"{what} {path}: '{f[0].name}' and '{f[1].name}' are in different "
                            f"frames (standard_name {sn[0]} and {sn[1]})")
        src = CRS.from_wkt(f[0].layout.crs.to_wkt())
        src1 = CRS.from_wkt(f[1].layout.crs.to_wkt())
        if src != src1:
            raise PrepError(f"{what} {path}: '{f[0].name}' and '{f[1].name}' are on different "
                            f"coordinate systems")
        geo = src.is_geographic and netcdf._is_lonlat(ds.variables[f[0].layout.x])
        if frames:
            frame = frames.pop()
            how = f"standard_name {sn[0]} / {sn[1]}"
            # --wind-frame wins: some converters label winds relative to a
            # model grid eastward_wind; on longitude and latitude axes the two
            # frames are the same
            if self.frame is not None and self.frame != frame and not geo:
                frame, how = self.frame, f"--wind-frame, over the {how}"
        elif self.frame is not None:
            frame, how = self.frame, "--wind-frame"
        elif geo:
            frame, how = "earth", "longitude and latitude axes"
        else:
            raise PrepError(f"{what} {path}: '{f[0].name}' and '{f[1].name}' have no "
                            f"standard_name of a wind and the grid is not in longitude and "
                            f"latitude, so the direction of their axes is not known; give "
                            f"--wind-frame earth (east and north) or grid (the file's x and y)")
        if frame == "earth" or geo:
            fcrs, step = CRS.from_epsg(4326), 1e-5
        else:
            fcrs, step = src, 1e-3 * abs(f[0].layout.transform.a)
        e1x, e1y, e2x, e2y = frame_vectors(out, fcrs, step)
        if not all(np.isfinite(e).all() for e in (e1x, e1y, e2x, e2y)):
            raise PrepError(f"{what} {path}: the directions of the {frame} frame cannot be "
                            f"found at every output cell (the projection gave values that "
                            f"are not finite)")
        self.rot = (e1x, e1y, e2x, e2y)
        heights = [_height(ds, v, what, path) for v in uv]
        for h, x in zip(heights, f):
            if h is not None and abs(h - HEIGHT) > 1e-6:
                raise PrepError(f"{what} {path}: '{x.name}' is the wind at {h:g} m; FLUME's "
                                f"wind is at {HEIGHT:g} m above the water")
        self.wf = f
        self.ws = [Sampler(x.layout, out, what, path, x.name) for x in f]
        angle = np.degrees(np.arctan2(e1y, e1x))
        between = np.degrees(np.arccos(np.clip(e1x * e2x + e1y * e2y, -1.0, 1.0)))
        sq = [d for x in f for d in x.squeezed]
        return {"vars": f"{f[0].name} {f[1].name}", "units": f"{f[0].units}, {f[1].units}",
                "frame": f"{frame} ({how})",
                "turn_deg": f"{angle.min():.6g} to {angle.max():.6g}",
                "axes_off_right_angle_deg": f"{np.abs(between - 90.0).max():.3g}",
                "height_m": (f"{heights[0]:g}" if heights[0] is not None
                             else "not given in the file; taken as 10"),
                "cell_methods": f"{f[0].cell_methods}; {f[1].cell_methods}",
                "entries": len(f[0].entries),
                "note": f"{f[0].layout.how}" + (f", dimensions of one value dropped: "
                                                f"{', '.join(sorted(set(sq)))}" if sq else "")}

    def _open_pressure(self, pv):
        ds, path, what, out = self.ds, self.path, self.what, self.out
        sn = netcdf._text(netcdf._attrs(pv), "standard_name")
        if sn in GROUND_NAMES:
            raise PrepError(f"{what} {path}: '{pv.name}' has standard_name '{sn}', the "
                            f"pressure at the ground; FLUME needs the pressure at mean sea "
                            f"level ({MSL_NAMES[0]}), since the pressure at the ground falls "
                            f"with the height of the ground and would push the water uphill")
        f = _Field(ds, pv, out, self.start, self.end, PRESSURE_UNITS, "a pressure", what, path)
        self.pf = f
        self.ps = Sampler(f.layout, out, what, path, f.name)
        return {"var": f.name, "units": f.units,
                "standard_name": sn or "none (taken as the pressure at mean sea level)",
                "cell_methods": f.cell_methods,
                "entries": len(f.entries),
                "note": f"{f.layout.how}" + (f", dimensions of one value dropped: "
                                             f"{', '.join(f.squeezed)}" if f.squeezed else "")}

    def _utc(self, s):
        return self.start + dt.timedelta(seconds=float(s))

    def wind_grids(self):
        fu, fv = self.wf
        e1x, e1y, e2x, e2y = self.rot
        for i in fu.entries:
            label = f"time index {i}"
            u = self.ws[0](fu.values(i), label)
            v = self.ws[1](fv.values(i), label)
            wx, wy = u * e1x + v * e2x, u * e1y + v * e2y
            for name, w in (("x", wx), ("y", wy)):
                bad = ~(np.abs(w) <= WIND_MAX)      # NaN too
                if bad.any():
                    j = np.argwhere(bad)[0]
                    raise PrepError(f"{self.what} {self.path}: {label} "
                                    f"({self._utc(fu.t[i]):%Y-%m-%dT%H:%M:%S} UTC): a wind of "
                                    f"{w[j[0], j[1]]:.6g} m/s in {name} at {_cell(j)}; "
                                    f"FLUME takes -{WIND_MAX:g} to {WIND_MAX:g}")
            yield float(fu.t[i]), self._utc(fu.t[i]), wx, wy

    def pressure_grids(self):
        f = self.pf
        for i in f.entries:
            label = f"time index {i}"
            p = self.ps(f.values(i), label)
            bad = ~((p >= PRESSURE_MIN) & (p <= PRESSURE_MAX))   # NaN too
            if bad.any():
                j = np.argwhere(bad)[0]
                raise PrepError(f"{self.what} {self.path}: '{f.name}' {label} "
                                f"({self._utc(f.t[i]):%Y-%m-%dT%H:%M:%S} UTC): a pressure of "
                                f"{p[j[0], j[1]]:.10g} Pa at {_cell(j)}; FLUME takes "
                                f"{PRESSURE_MIN:g} to {PRESSURE_MAX:g} (is the unit "
                                f"'{f.units}' right?)")
            yield float(f.t[i]), self._utc(f.t[i]), p
