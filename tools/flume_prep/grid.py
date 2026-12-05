"""The grid of a FLUME run and the ESRI ASCII grids FLUME reads.

Every raster written here is on the grid of the run itself: the same lower
corner, the same cell and the same number of cells. FLUME then reads each
value at its own cell centre, with no interpolation, for the bed (bilinear
at a raster centre gives the value of that cell) as for the other maps.
"""
import datetime as dt
import math
from dataclasses import dataclass

import numpy as np

MAX_CELLS = 2 ** 30   # the largest ncols or nrows FLUME's reader takes
OPTION = {"x0": "--lower X0", "y0": "--lower Y0", "nx": "--cells NX", "ny": "--cells NY",
          "cell": "--cell"}


class PrepError(Exception):
    """A check of an input failed; the message names the option or file."""


def iso_time(text):
    """The time of ISO 8601 text, aware if it has an offset; a trailing Z is
    UTC, which fromisoformat reads only from Python 3.11. Raises ValueError
    (TypeError or AttributeError if `text` is not a string)."""
    return dt.datetime.fromisoformat(text[:-1] + "+00:00" if text.endswith("Z") else text)


def seconds_text(s):
    """A time of an index file (s): whole seconds as an integer, otherwise in full."""
    return str(int(s)) if float(s).is_integer() else repr(float(s))


def time_stamp(t):
    """`t` in a file name: YYYYMMDD-HHMMSS, and -microseconds if any."""
    return f"{t:%Y%m%d-%H%M%S}{f'-{t.microsecond:06d}' if t.microsecond else ''}"


@dataclass(frozen=True)
class Grid:
    """Cells of size `cell` (m), `nx` x `ny`, lower left corner (x0, y0), in `crs`."""
    crs: str
    x0: float
    y0: float
    nx: int
    ny: int
    cell: float

    def __post_init__(self):
        for name in ("x0", "y0", "cell"):
            v = getattr(self, name)
            if not isinstance(v, (int, float)) or not math.isfinite(v):
                raise PrepError(f"{OPTION[name]} must be a finite number (got {v!r})")
        if self.cell <= 0.0:
            raise PrepError(f"--cell must be greater than 0 (got {self.cell!r})")
        for name in ("nx", "ny"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, (int, np.integer)) or not 1 <= v <= MAX_CELLS:
                raise PrepError(f"{OPTION[name]} must be a whole number from 1 to 2^30 (got {v!r})")
        check_metric_crs(self.crs, "--crs")

    @property
    def x1(self):
        return self.x0 + self.nx * self.cell

    @property
    def y1(self):
        return self.y0 + self.ny * self.cell

    @property
    def shape(self):
        """(rows, columns), the northern row first, as the arrays here are held."""
        return (self.ny, self.nx)

    @property
    def transform(self):
        from rasterio.transform import from_origin
        return from_origin(self.x0, self.y1, self.cell, self.cell)

    def centres(self):
        """x and y of the cell centres, arrays of shape (rows, columns), north first."""
        x = self.x0 + (np.arange(self.nx) + 0.5) * self.cell
        y = self.y1 - (np.arange(self.ny) + 0.5) * self.cell
        return np.meshgrid(x, y)

    def same_as(self, other):
        """Whether `other` (a dict of the fields) is this grid."""
        from pyproj import CRS
        try:
            same_crs = CRS.from_user_input(other["crs"]) == CRS.from_user_input(self.crs)
        except Exception:
            return False
        return same_crs and all(other.get(k) == getattr(self, k)
                                for k in ("x0", "y0", "nx", "ny", "cell"))

    def fields(self):
        return {k: getattr(self, k) for k in ("crs", "x0", "y0", "nx", "ny", "cell")}

    def deck(self):
        """The FLUME keys of the domain."""
        return (f"flume.prob_lo = {self.x0!r} {self.y0!r}\n"
                f"flume.prob_hi = {self.x1!r} {self.y1!r}\n"
                f"flume.n_cell = {self.nx} {self.ny}\n")


def check_metric_crs(crs, what):
    """Stop unless `crs` is a projected system with both axes in metres."""
    from pyproj import CRS
    from pyproj.exceptions import CRSError
    try:
        c = CRS.from_user_input(crs)
    except CRSError as e:
        raise PrepError(f"{what}: '{crs}' is not a coordinate system ({e})")
    units = {a.unit_name for a in c.axis_info}
    if not c.is_projected or units != {"metre"}:
        raise PrepError(f"{what}: '{crs}' is not a projected system in metres "
                        f"(FLUME runs on metres; units {sorted(units)})")
    return c


def write_asc(path, a, grid, fmt):
    """Write `a` (rows, columns; north first) as an ESRI ASCII grid on `grid`.

    No NODATA_value: every value must be finite, since FLUME stops on a
    cell that reads NODATA.
    """
    a = np.asarray(a)
    if a.shape != grid.shape:
        raise PrepError(f"{path}: {a.shape} values for a grid of {grid.shape}")
    if a.dtype.kind == "f" and not np.isfinite(a).all():
        raise PrepError(f"{path}: {int((~np.isfinite(a)).sum())} values are not finite")
    with open(path, "w") as f:
        f.write(f"ncols {grid.nx}\nnrows {grid.ny}\nxllcorner {grid.x0!r}\n"
                f"yllcorner {grid.y0!r}\ncellsize {grid.cell!r}\n")
        np.savetxt(f, a, fmt=fmt)


def read_asc(path):
    """An ESRI ASCII grid written by write_asc: the header and the values, north first."""
    head = {}
    with open(path) as f:
        for _ in range(5):
            k, v = f.readline().split()
            head[k.lower()] = float(v)
        a = np.loadtxt(f, ndmin=2)
    if a.shape != (int(head["nrows"]), int(head["ncols"])):
        raise PrepError(f"{path}: {a.shape} values for a header of "
                        f"{head['nrows']:g} x {head['ncols']:g}")
    return head, a


def read_table(path, key_name, value_name, key_type, low, what):
    """A two-column CSV, `key_name,value_name`, as a dict.

    Lines starting with # and blank lines are skipped. Keys of type str are
    taken in lower case with the spaces at the ends removed. Every value
    must be finite and at least `low`; a key given twice stops.
    """
    import csv
    out = {}
    try:
        f = open(path, newline="")
    except OSError as e:
        raise PrepError(f"{what} {path}: {e.strerror}")
    with f:
        rows = [r for r in csv.reader(f) if r and not r[0].lstrip().startswith("#")
                and any(c.strip() for c in r)]
    if not rows or [c.strip().lower() for c in rows[0]] != [key_name, value_name]:
        raise PrepError(f"{what} {path}: the first line must be '{key_name},{value_name}'")
    for n, r in enumerate(rows[1:], start=2):
        if len(r) != 2:
            raise PrepError(f"{what} {path}: row {n} has {len(r)} columns, not 2")
        k, v = r[0].strip(), r[1].strip()
        try:
            k = key_type(k) if key_type is not str else k.lower()
            v = float(v)
        except ValueError:
            raise PrepError(f"{what} {path}: row {n} ('{r[0]}', '{r[1]}') is not a "
                            f"{key_name} and a number")
        if not math.isfinite(v) or v < low:
            raise PrepError(f"{what} {path}: {value_name} {r[1].strip()} of '{k}' must be "
                            f"finite and at least {low:g}")
        if k in out:
            raise PrepError(f"{what} {path}: '{k}' is given twice")
        out[k] = v
    if not out:
        raise PrepError(f"{what} {path}: no rows after the header")
    return out


def apply_table(ids, names, table, what, path):
    """The value of `table` at each cell; `ids` index `names`, the keys.

    Stops on a key on the grid with no row; the message lists every such
    key with its number of cells.
    """
    count = np.bincount(np.asarray(ids).ravel(), minlength=len(names))
    missing = [(k, int(c)) for k, c in zip(names, count) if c and k not in table]
    if missing:
        listed = ", ".join(f"'{k}' ({c} cells)" for k, c in missing)
        raise PrepError(f"{what} {path}: no row for {listed}")
    vals = np.array([table.get(k, np.nan) for k in names], dtype=float)
    return vals[ids]
