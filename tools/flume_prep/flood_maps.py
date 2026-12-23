"""The flood maps of a FLUME plotfile written as GeoTIFF files.

With flume.flood_maps = 1 every plotfile holds, per cell, what the run has
reached up to that plotfile: max_depth, max_speed, max_depth_speed and
arrival_time (Docs/sphinx_doc/Running.rst, Flood maps). This module writes
them, and the highest water level bed_elevation + max_depth, as single-band
GeoTIFF files on the run's own grid, north up, for GIS. On request the
building cells are left out of every map, and the plot field channel_depth
(the water in the sub-grid channels at the plotfile's time) is written too.
Every check that fails raises PrepError with a message that names the option or the file.
"""
from dataclasses import dataclass

import numpy as np

from .grid import Grid, PrepError, check_metric_crs, read_asc

NODATA = -9999.0
MAPS = ("max_depth", "max_surface_elevation", "max_speed", "max_depth_speed", "arrival_time")
NEEDED = ("bed_elevation", "max_depth", "max_speed", "max_depth_speed", "arrival_time")
CHANNEL = "channel_depth"      # the map of --channel-depth


def read_rasters_record(path):
    """The Grid (crs, x0, y0, nx, ny, cell) of the rasters.txt of
    prepare_rasters.py, and its bed_vertical_datum line (None without)."""
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--rasters {path}: {e}")
    rec = {}
    for s in lines:
        w = s.split(None, 1)
        if (len(w) == 2 and w[0] in ("crs", "x0", "y0", "nx", "ny", "cell", "bed_vertical_datum")
                and w[0] not in rec):
            rec[w[0]] = w[1].strip()
    datum = rec.pop("bed_vertical_datum", None)
    if set(rec) != {"crs", "x0", "y0", "nx", "ny", "cell"}:
        raise PrepError(f"--rasters {path}: not a rasters.txt of prepare_rasters.py (needs the "
                        f"lines crs, x0, y0, nx, ny and cell)")
    check_metric_crs(rec["crs"], f"--rasters {path}: crs")
    try:
        return Grid(rec["crs"], float(rec["x0"]), float(rec["y0"]), int(rec["nx"]),
                    int(rec["ny"]), float(rec["cell"])), datum
    except ValueError as e:
        raise PrepError(f"--rasters {path}: {e}")


@dataclass(frozen=True)
class MapGrid:
    """The grid of the maps: corners in m on crs, nx by ny cells. FLUME's
    cells may be longer in x than in y (only channels need them square)."""
    crs: str
    x0: float
    y0: float
    x1: float
    y1: float
    nx: int
    ny: int

    @property
    def dx(self):
        return (self.x1 - self.x0) / self.nx

    @property
    def dy(self):
        return (self.y1 - self.y0) / self.ny

    @property
    def transform(self):
        from rasterio.transform import from_origin
        return from_origin(self.x0, self.y1, self.dx, self.dy)

    @classmethod
    def of(cls, g):
        """The MapGrid of a Grid of prepare_rasters.py."""
        return cls(g.crs, g.x0, g.y0, g.x1, g.y1, g.nx, g.ny)


def plotfile_grid(path, head, crs):
    """The MapGrid of a plotfile from its header."""
    nj, ni = head["shape"]
    (x0, y0), (x1, y1) = head["prob_lo"][:2], head["prob_hi"][:2]
    if not (x1 > x0 and y1 > y0):
        raise PrepError(f"{path}: the domain ({x0!r}, {y0!r}) to ({x1!r}, {y1!r}) is empty")
    return MapGrid(crs, float(x0), float(y0), float(x1), float(y1), int(ni), int(nj))


def same_grid(plot, ref, real_size):
    """Whether the plotfile's grid is the reference grid. A FLUME built in
    single precision (real_size 4) holds its corners rounded to float32, so
    for it the float32-rounded reference also counts."""
    if (plot.nx, plot.ny) != (ref.nx, ref.ny):
        return False
    tol = 1e-9 * max(ref.x1 - ref.x0, ref.y1 - ref.y0)
    rounds = [float] + ([lambda v: float(np.float32(v))] if real_size == 4 else [])
    for r in rounds:
        if max(abs(plot.x0 - r(ref.x0)), abs(plot.y0 - r(ref.y0)),
               abs(plot.x1 - r(ref.x1)), abs(plot.y1 - r(ref.y1))) <= tol:
            return True
    return False


def read_buildings(path, grid, real_size):
    """Where the grid has a building, [j, i] from the south: the cells of
    flume.buildings.file (an ESRI ASCII grid, 0 or more) above 0, as FLUME
    takes them. The file must be on the grid of the plotfile."""
    try:
        head, a = read_asc(path)
        x0, y0, cell = head["xllcorner"], head["yllcorner"], head["cellsize"]
    except OSError as e:
        raise PrepError(f"--buildings {path}: {e}")
    except (ValueError, KeyError) as e:
        raise PrepError(f"--buildings {path}: not an ESRI ASCII grid as prepare_rasters.py "
                        f"writes it (ncols, nrows, xllcorner, yllcorner, cellsize, then the "
                        f"values; {e})")
    ny, nx = a.shape
    ref = MapGrid(grid.crs, x0, y0, x0 + nx * cell, y0 + ny * cell, nx, ny)
    if not same_grid(grid, ref, real_size):
        raise PrepError(f"--buildings {path}: {nx} x {ny} cells of {cell!r} m from ({x0!r}, "
                        f"{y0!r}), not the plotfile's {grid.nx} x {grid.ny} cells of "
                        f"{grid.dx!r} by {grid.dy!r} m from ({grid.x0!r}, {grid.y0!r})")
    a = np.flipud(a)
    bad = ~(np.isfinite(a) & (a >= 0.0))
    if bad.any():
        j, i = np.argwhere(bad)[0]
        raise PrepError(f"--buildings {path}: {a[j, i]!r} in cell ({i}, {j}); every value "
                        f"must be finite and at least 0")
    if (a > 0.0).all():
        raise PrepError(f"--buildings {path}: every cell is a building cell; no map is left")
    return a > 0.0


def maps(fields, wet_depth, buildings=None, channel=False):
    """{name: array [j, i] from the south}, NODATA where a map has no value:
    the highest water level where the cell was never wet (max_depth not
    above wet_depth), the arrival time where water never arrived (-1).
    With `channel`, also channel_depth, NODATA where it is 0 (no channel, or
    one without water). `buildings` (bool [j, i]) is NODATA in every map and
    not wet."""
    for v in NEEDED + ((CHANNEL,) if channel else ()):
        a = fields[v]
        if not np.isfinite(a).all():
            j, i = np.argwhere(~np.isfinite(a))[0]
            raise PrepError(f"{v} is not finite in cell ({i}, {j})")
        big = np.abs(a) > np.finfo(np.float32).max
        if big.any():
            j, i = np.argwhere(big)[0]
            raise PrepError(f"{v} is {a[j, i]!r} in cell ({i}, {j}), beyond float32")
    wet = fields["max_depth"] > wet_depth
    out = {"max_depth": fields["max_depth"],
           "max_surface_elevation": np.where(wet, fields["bed_elevation"] + fields["max_depth"],
                                             NODATA),
           "max_speed": fields["max_speed"],
           "max_depth_speed": fields["max_depth_speed"],
           "arrival_time": np.where(fields["arrival_time"] >= 0.0, fields["arrival_time"],
                                    NODATA)}
    if channel:
        out[CHANNEL] = np.where(fields[CHANNEL] > 0.0, fields[CHANNEL], NODATA)
    if buildings is not None:
        if channel and (buildings & (out[CHANNEL] != NODATA)).any():
            j, i = np.argwhere(buildings & (out[CHANNEL] != NODATA))[0]
            raise PrepError(f"cell ({i}, {j}) holds a channel and a building of --buildings, "
                            f"which FLUME does not allow: not the buildings of this run")
        wet = wet & ~buildings
        out = {n: np.where(buildings, NODATA, a) for n, a in out.items()}
    return out, wet


def write(out_dir, grid, arrays, tag, record):
    """Each map as out_dir/<name>.tif, float32, north up, NODATA set, and
    record as out_dir/flood_maps.txt. Everything is written to .part files
    first; the old flood_maps.txt is removed and the parts renamed only once
    all are written, so a failure while writing leaves the files there as
    they were, and a failure while renaming is reported with the files it
    replaced. No .part file is left either way. A channel_depth.tif of an
    earlier export is removed when this one has none."""
    import rasterio
    parts = [out_dir / f"{n}.tif.part" for n in arrays] + [out_dir / "flood_maps.txt.part"]
    try:
        for name, p in zip(arrays, parts):
            with rasterio.open(p, "w", driver="GTiff", width=grid.nx, height=grid.ny, count=1,
                               dtype="float32", crs=grid.crs, transform=grid.transform,
                               nodata=NODATA, compress="deflate") as dst:
                dst.write(np.flipud(arrays[name]).astype(np.float32), 1)   # north first
                dst.update_tags(**tag, map=name)
                if name == CHANNEL:
                    dst.update_tags(note="at time_s, not the largest of the run")
        parts[-1].write_text(record)
    except Exception as e:
        _remove(parts)
        raise PrepError(f"--out {out_dir}: writing the maps failed ({e}); the files there "
                        f"are as they were") from e
    except BaseException:                   # an interrupt: leave no .part file
        _remove(parts)
        raise
    done = []
    try:
        (out_dir / "flood_maps.txt").unlink(missing_ok=True)   # never beside other maps
        if CHANNEL not in arrays:
            (out_dir / f"{CHANNEL}.tif").unlink(missing_ok=True)
        for p in parts:
            p.replace(p.with_suffix(""))
            done.append(p.with_suffix("").name)
    except OSError as e:
        _remove(parts)
        raise PrepError(f"--out {out_dir}: renaming the new files failed ({e}); replaced: "
                        f"{', '.join(done) or 'none'}; flood_maps.txt is not written, so the "
                        f"files there are not one set")


def _remove(paths):
    for p in paths:
        if p.is_file():
            p.unlink()


def summary(arrays, wet, grid):
    """Lines for flood_maps.txt."""
    area = grid.dx * grid.dy
    d = arrays["max_depth"]
    s = [f"wet_cells {int(wet.sum())}", f"wet_area_m2 {float(wet.sum()) * area!r}",
         f"max_depth_m {float(d.max())!r}", f"max_speed_mps {float(arrays['max_speed'].max())!r}"]
    arr = arrays["arrival_time"]
    hit = arr != NODATA
    s.append(f"arrived_cells {int(hit.sum())}")
    if hit.any():
        s.append(f"last_arrival_s {float(arr[hit].max())!r}")
    if CHANNEL in arrays:
        c = arrays[CHANNEL]
        hit = c != NODATA
        s.append(f"channel_cells_with_water {int(hit.sum())}")
        if hit.any():
            s.append(f"channel_depth_at_time_max_m {float(c[hit].max())!r}")
    return s
