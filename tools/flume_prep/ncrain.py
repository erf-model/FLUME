"""Gridded rain for FLUME from a CF NetCDF file, read without GDAL.

The rain variable has a time dimension and two dimensions in x and y (any
other dimension must have one value). Its grid, coordinate system, packing
and missing values are read as for a NetCDF bed (netcdf.py). Its units say
whether it is a rate or a depth per interval:

- rates: mm/h, mm/s, mm/day, m/s, kg m-2 s-1 (1 kg of water per m2 is 1 mm),
  in/h;
- depths: mm, cm, m, kg m-2, in.

Each value holds over an interval of time. The interval comes from the
time bounds of the file (CF `bounds` on the time coordinate) or, in a file
without them, from --time-label: `end` holds each value over the step that
ends at its time (as MRMS files), `start` over the step that begins there;
the step is the spacing of the times, which must be even. A depth becomes
the rate depth / interval; a rate is held as it is. The intervals must
follow one another with no gap and no overlap and cover --start to --end.
"""
import datetime as dt
import re
from pathlib import Path

import numpy as np

from . import netcdf
from .grid import PrepError

UTC = dt.timezone.utc


def _key(u):
    """A units string in one spelling: lower case, single spaces, no '**' or '^',
    and the UDUNITS dot between units (kg.m-2.s-1) as a space."""
    u = re.sub(r"(?<=[a-z0-9])\.(?=[a-z])", " ", u.lower())
    return " ".join(u.replace("**", "").replace("^", "").split())


# mm/h in one unit of a rate; 1 kg of water over 1 m2 is 1 mm
RATE_UNITS = {}
for _f, _names in ((1.0, ("mm/h", "mm/hr", "mm/hour", "mm h-1", "mm hr-1", "mm hour-1")),
                   (3600.0, ("mm/s", "mm s-1", "kg m-2 s-1", "kg/m2/s", "kg m-2/s",
                             "kg/(m2 s)", "kg/m2 s")),
                   (1.0 / 24.0, ("mm/day", "mm/d", "mm day-1", "mm d-1")),
                   (3.6e6, ("m/s", "m s-1")),
                   (1000.0, ("m/h", "m/hr", "m h-1", "m hr-1")),
                   (25.4, ("in/h", "in/hr", "in h-1", "in hr-1"))):
    for _n in _names:
        RATE_UNITS[_n] = _f
# mm in one unit of a depth
DEPTH_UNITS = {}
for _f, _names in ((1.0, ("mm", "kg m-2", "kg/m2")), (10.0, ("cm",)),
                   (1000.0, ("m",)), (25.4, ("in", "inch", "inches"))):
    for _n in _names:
        DEPTH_UNITS[_n] = _f
# seconds in one unit of a CF time coordinate
TIME_UNITS = {}
for _f, _names in ((1.0, ("seconds", "second", "secs", "sec", "s")),
                   (60.0, ("minutes", "minute", "mins", "min")),
                   (3600.0, ("hours", "hour", "hrs", "hr", "h")),
                   (86400.0, ("days", "day", "d"))):
    for _n in _names:
        TIME_UNITS[_n] = _f
CALENDARS = ("standard", "gregorian", "proleptic_gregorian")
TIME_TOL = 1e-6   # s: bounds closer than this meet; times this close are even
ULPS = 8          # times stored as large numbers carry this many units of rounding
SINCE = re.compile(r"^\s*([A-Za-z]+)\s+since\s+(\S.*)$")


def _since(cv):
    """The (unit, reference) of a time coordinate's units, or None."""
    m = SINCE.match(netcdf._text(netcdf._attrs(cv), "units"))
    return (m.group(1), m.group(2)) if m else None


def _time_dim(ds, v, what, path):
    """The one dimension of `v` whose coordinate is a CF time ('<unit> since <date>')."""
    found = [d for d in v.dimensions
             if d in ds.variables and ds.variables[d].ndim == 1
             and _since(ds.variables[d]) is not None]
    if len(found) != 1:
        raise PrepError(f"{what} {path}: variable '{v.name}' has {len(found)} time "
                        f"dimensions (a coordinate with units '<unit> since <date>'"
                        f"{': ' + ', '.join(found) if found else ''}); it needs one")
    return found[0]


def _choose(ds, var, what, path, opt):
    """The rain variable: `var`, or the only one with a time and two other axes."""
    if var is not None:
        if not var.strip():
            raise PrepError(f"{opt} must not be empty")
        if var not in ds.variables:
            raise PrepError(f"{what} {path}: no variable '{var}' (it has "
                            f"{', '.join(sorted(ds.variables)) or 'none'})")
        return ds.variables[var]
    skip = set(ds.dimensions)
    for v in ds.variables.values():
        a = netcdf._attrs(v)
        skip |= set(netcdf._text(a, "grid_mapping").replace(":", " ").split()[:1])
        skip |= set(netcdf._text(a, "bounds").split())
        skip |= set(netcdf._text(a, "coordinates").split())
    found = []
    for n, v in ds.variables.items():
        if n in skip:
            continue
        times = [d for d in v.dimensions if d in ds.variables
                 and ds.variables[d].ndim == 1 and _since(ds.variables[d]) is not None]
        others = [d for d in v.dimensions if d not in times and ds.dimensions[d].size > 1]
        if len(times) == 1 and len(others) == 2:
            found.append(n)
    if len(found) != 1:
        names = ", ".join(sorted(found)) if found else "none"
        hint = "" if found else (" (none has a time coordinate with units '<unit> since "
                                 "<date>' and two other axes)")
        raise PrepError(f"{what} {path}: {len(found)} variables could be the rain "
                        f"({names}){hint}; give {opt}")
    return ds.variables[found[0]]


def _seconds(ds, cv, start, what, path):
    """Seconds from `start` of the values of time coordinate `cv`, of its bounds
    (n x 2, or None), the bounds variable's name and the tolerance of the times.

    A time stored as a large number (days since 1800, say) carries float
    rounding of up to a few of its units in the last place: a time within
    that tolerance of a whole second is set to it, others to the microsecond.
    """
    import netCDF4
    unit, ref = _since(cv)
    factor = TIME_UNITS.get(unit.lower())
    a = netcdf._attrs(cv)
    if factor is None:
        raise PrepError(f"{what} {path}: time '{cv.name}' in '{netcdf._text(a, 'units')}'; "
                        f"the unit must be seconds, minutes, hours or days")
    cal = (netcdf._text(a, "calendar") or "standard").lower()
    if cal not in CALENDARS:
        raise PrepError(f"{what} {path}: time '{cv.name}' has calendar '{cal}'; only "
                        f"{', '.join(CALENDARS)} are real dates")
    try:
        t0 = netCDF4.num2date(0, f"seconds since {ref}", cal,
                              only_use_cftime_datetimes=False,
                              only_use_python_datetimes=True)
    except (ValueError, TypeError) as e:
        raise PrepError(f"{what} {path}: time '{cv.name}': the date '{ref}' cannot be "
                        f"read ({e})")
    # whole seconds and microseconds apart, so no rounding through float days
    off = (dt.datetime(t0.year, t0.month, t0.day, t0.hour, t0.minute, t0.second,
                       t0.microsecond, tzinfo=UTC) - start).total_seconds()

    def raw(v):
        x = np.ma.filled(np.ma.asarray(v[:], dtype=np.float64), np.nan)
        if not np.isfinite(x).all():
            raise PrepError(f"{what} {path}: '{v.name}' has values that are missing or not "
                            f"finite")
        return x * factor

    bname = netcdf._text(a, "bounds")
    xt = raw(cv)
    xb = raw(ds.variables[bname]) if bname and bname in ds.variables else None
    big = max(np.abs(xt).max(initial=0.0), np.abs(xb).max(initial=0.0) if xb is not None
              else 0.0, abs(off))
    tol = max(TIME_TOL, ULPS * float(np.spacing(big)))

    def snap(x):
        s = off + x
        r = np.round(s)
        return np.where(np.abs(s - r) <= tol, r, np.round(s, 6))

    t = snap(xt)
    if t.size > 1 and not (np.diff(t) > 0).all():
        raise PrepError(f"{what} {path}: time '{cv.name}' does not increase")
    if not bname:
        return t, None, None, tol
    if bname not in ds.variables:
        raise PrepError(f"{what} {path}: time bounds '{bname}' is not a variable of the file")
    bv = ds.variables[bname]
    if bv.ndim != 2 or bv.shape != (t.size, 2):
        raise PrepError(f"{what} {path}: time bounds '{bname}' is {bv.shape}, not "
                        f"({t.size}, 2)")
    bunits = netcdf._text(netcdf._attrs(bv), "units")
    if bunits and _key(bunits) != _key(netcdf._text(a, "units")):
        raise PrepError(f"{what} {path}: time bounds '{bname}' in '{bunits}', not in the units "
                        f"of '{cv.name}' (CF: the same, or none)")
    return t, snap(xb), bname, tol


def _intervals(t, b, bname, label, cname, what, path, tol=TIME_TOL):
    """(start, end) of each value's interval, s from --start, and how they were found."""
    if b is not None:
        if label is not None:
            raise PrepError(f"--time-label: {path} has time bounds '{bname}', which give "
                            f"the intervals; leave --time-label out")
        b0, b1 = b[:, 0], b[:, 1]
        if not (b1 > b0).all():
            raise PrepError(f"{what} {path}: time bounds '{bname}' with an end not after "
                            f"its start")
        if ((t < b0 - tol) | (t > b1 + tol)).any():
            raise PrepError(f"{what} {path}: a time of '{cname}' outside its bounds "
                            f"'{bname}'")
        gap = np.abs(b0[1:] - b1[:-1]) > tol
        if gap.any():
            i = int(np.argmax(gap))
            kind = "a gap" if b0[i + 1] > b1[i] else "an overlap"
            raise PrepError(f"{what} {path}: time bounds '{bname}' have {kind} between "
                            f"intervals {i + 1} and {i + 2} (end {b1[i]:.9g} s, start "
                            f"{b0[i + 1]:.9g} s from --start)")
        b0 = np.concatenate([b0[:1], b1[:-1]])   # meet exactly
        return b0, b1, f"time bounds '{bname}'"
    if label is None:
        raise PrepError(f"{what} {path}: time '{cname}' has no bounds; give --time-label "
                        f"end (each value holds over the step that ends at its time) or "
                        f"start (over the step that begins at it)")
    if t.size < 2:
        raise PrepError(f"{what} {path}: one time and no bounds, so no interval; give the "
                        f"file time bounds")
    step = (t[-1] - t[0]) / (t.size - 1)
    if np.abs(np.diff(t) - step).max() > 2.0 * tol:
        raise PrepError(f"{what} {path}: time '{cname}' is not evenly spaced and has no "
                        f"bounds; give the file time bounds")
    edges = t[0] + step * np.arange(-1, t.size) if label == "end" else \
        t[0] + step * np.arange(0, t.size + 1)
    return edges[:-1], edges[1:], f"--time-label {label}, step {step:.9g} s"


class Rain:
    """A NetCDF rain variable over a run's grid, from --start to --end.

    Inside a with-block: `transform`, `shape` and `crs` of what each slab
    reads, `entries` [(index, t0, t1)] of the intervals that meet the run
    (s from --start), `kind`, `units`, `how` and `note`; `rate(i, t0, t1)`
    is the rate in mm/h of the value at time index i over its interval
    [t0, t1], north first, NaN where missing.
    """

    def __init__(self, path, var, grid, start, end, label, what="--netcdf",
                 opt="--rain-var"):
        self.path, self.var, self.grid = path, var, grid
        self.start, self.end, self.label, self.what, self.opt = start, end, label, what, opt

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
        v = _choose(ds, self.var, what, path, self.opt)
        self.v, self.name = v, v.name
        empty = [d for d in v.dimensions if ds.dimensions[d].size == 0]
        if empty:
            raise PrepError(f"{what} {path}: variable '{v.name}' has dimensions with no "
                            f"value ({', '.join(empty)})")
        self.tdim = _time_dim(ds, v, what, path)
        keep = [d for d in v.dimensions if d != self.tdim and ds.dimensions[d].size > 1]
        if len(keep) != 2:
            raise PrepError(f"{what} {path}: variable '{v.name}' has {len(keep)} dimensions "
                            f"of more than one value besides time '{self.tdim}' "
                            f"({', '.join(keep) or 'none'}); rain needs 2")
        a = netcdf._attrs(v)
        u = netcdf._text(a, "units")
        k = _key(u)
        if k in RATE_UNITS:
            self.kind, self.factor = "rate", RATE_UNITS[k]
        elif k in DEPTH_UNITS:
            self.kind, self.factor = "depth", DEPTH_UNITS[k]
        else:
            raise PrepError(f"{what} {path}: variable '{v.name}' in "
                            f"'{u or 'no units'}', neither a rate ("
                            f"{', '.join(sorted(RATE_UNITS))}) nor a depth "
                            f"({', '.join(sorted(DEPTH_UNITS))})")
        self.units = u
        cm = netcdf._text(a, "cell_methods")
        if self.kind == "depth" and re.search(rf"\b{re.escape(self.tdim)}\s*:\s*point\b", cm):
            raise PrepError(f"{what} {path}: variable '{v.name}' is a depth ('{u}') with "
                            f"cell_methods '{cm}'; a depth needs an interval, not a point "
                            f"in time")
        cv = ds.variables[self.tdim]
        t, b, bname, tol = _seconds(ds, cv, self.start, what, path)
        t0, t1, self.how = _intervals(t, b, bname, self.label, cv.name, what, path, tol)
        T = (self.end - self.start).total_seconds()
        if T <= 0:
            raise PrepError(f"--end {self.end:%Y-%m-%dT%H:%M:%S} must be after --start "
                            f"{self.start:%Y-%m-%dT%H:%M:%S}")
        if t0[0] > tol or t1[-1] < T - tol:
            def when(s):
                return f"{self.start + dt.timedelta(seconds=float(s)):%Y-%m-%dT%H:%M:%S}"
            raise PrepError(f"{what} {path}: the rain covers {when(t0[0])} to {when(t1[-1])} "
                            f"UTC ({self.how}), not --start to --end ({when(0)} to "
                            f"{when(T)})")
        self.T = T
        self.entries = [(i, float(t0[i]), float(t1[i])) for i in range(t.size)
                        if t1[i] > tol and t0[i] < T - tol]
        self.layout = netcdf._layout(ds, v, keep, self.grid, what, path)
        self.transform, self.crs = self.layout.transform, self.layout.crs
        self.shape = (self.layout.sy.stop - self.layout.sy.start,
                      self.layout.sx.stop - self.layout.sx.start)
        # packed values: netCDF4 unpacks a stored 0 as packed * scale_factor +
        # add_offset, which can come out a hair below 0; within one step of the
        # packing such a value is a 0, not a missing one
        sf = a.get("scale_factor")
        self.packing = abs(float(np.asarray(sf).ravel()[0])) if sf is not None else 0.0
        self.zeroed = 0
        squeezed = [d for d in v.dimensions if d != self.tdim and d not in keep]
        self.note = (f"NetCDF variable '{v.name}' ({self.kind}, '{u}'), {self.layout.how}, "
                     f"intervals from {self.how}"
                     + (f", dimensions of one value dropped: {', '.join(squeezed)}"
                        if squeezed else ""))

    def rate(self, i, t0, t1):
        """The rate (mm/h) of time index i over [t0, t1] (its whole interval)."""
        z = netcdf._slab(self.v, self.layout, {self.tdim: i})
        a = z.astype(np.float64).filled(np.nan)
        if self.packing:
            near = (a < 0.0) & (a >= -self.packing)
            self.zeroed += int(near.sum())
            a[near] = 0.0
        if self.kind == "rate":
            return a * self.factor
        return a * (self.factor * 3600.0 / (t1 - t0))
