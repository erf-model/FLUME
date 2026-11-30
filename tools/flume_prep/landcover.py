"""Land-cover classes on the grid of the run, and a Manning map from a table.

No class-to-Manning table is built in: the values come from the user's own
CSV (`class,manning`), so that every number in a run has a source the user
chose. A published table is planned once its paper is at hand.
"""
import math

import numpy as np

from .grid import PrepError, apply_table, check_metric_crs, read_table

CLASS_TYPES = ("int8", "uint8", "int16", "uint16", "int32", "uint32")


def _snap_floor(q):
    """floor(q), a q within 16 epsilons of a whole number counting as it (FLUME's rule)."""
    w = np.round(q)
    near = np.abs(q - w) <= 16.0 * np.finfo(float).eps * np.maximum(np.abs(q), 1.0)
    return np.floor(np.where(near, w, q)).astype(np.int64)


def _at_centres(src, t, src_crs, grid, path):
    """The raster cell holding each grid cell centre, FLUME's rule.

    A centre on a raster edge takes the cell to the east or the north of it,
    as FLUME does when it reads a map. Returns -1 outside the raster.
    """
    from pyproj import Transformer
    if t.b != 0.0 or t.d != 0.0 or t.a <= 0.0 or t.e >= 0.0:
        raise PrepError(f"land cover {path}: only a north-up raster is taken; warp it first")
    x, y = grid.centres()
    if src_crs != grid.crs:
        x, y = Transformer.from_crs(grid.crs, src_crs, always_xy=True).transform(x, y)
    rows, cols = src.shape
    col = _snap_floor((x - t.c) / t.a)
    # rows counted from the south edge, so that a centre on an edge goes north
    row = rows - 1 - _snap_floor((y - (t.f + rows * t.e)) / -t.e)
    ok = (col >= 0) & (col < cols) & (row >= 0) & (row < rows)
    out = np.full(grid.shape, -1, dtype=np.int64)
    out[ok] = src[row[ok], col[ok]]
    return out


def classes_on_grid(grid, path, var=None):
    """The class of each grid cell (rows, columns; north first), and how it was taken.

    On a grid finer than the raster, a cell takes the raster cell that
    holds its centre, with FLUME's own rule for a centre on a raster edge
    (the cell east or north of it). On a grid as coarse or coarser, it takes
    the most common class among the raster cells it covers (GDAL's mode; a
    tie goes to the class GDAL meets first). A grid cell that reads the
    raster's no-data value, covers any of it, or lies outside the raster,
    stops. A NetCDF file is read without GDAL (netcdf.open_raster); `var`
    names its variable (--landcover-var) and how it was read is added to
    the method.
    """
    from rasterio.warp import Resampling, reproject
    from rasterio.windows import transform as window_transform
    from .netcdf import open_raster
    from .terrain import _window, source_cell_on_grid
    with open_raster(path, "land cover", grid, var, "--landcover-var",
                     classes=True) as (r, note):
        if r.crs is None:
            raise PrepError(f"land cover {path}: no coordinate system")
        if r.dtypes[0] not in CLASS_TYPES:
            raise PrepError(f"land cover {path}: values of type {r.dtypes[0]}, not classes")
        check_metric_crs(r.crs, f"land cover {path}")
        win = _window(r, grid, 2)
        if win is None:
            raise PrepError(f"land cover {path}: the raster does not cover the grid")
        t = window_transform(win, r.transform)
        src = r.read(1, window=win).astype(np.int64)
        nodata = r.nodata
        fine = grid.cell < source_cell_on_grid(r, grid) * (1.0 - 1e-9)
        missing = -1
        if nodata is not None and math.isfinite(nodata):
            src = np.where(src == int(nodata), missing, src)
        if fine:
            out = _at_centres(src, t, r.crs, grid, path)
        else:
            out = np.full(grid.shape, missing, dtype=np.int64)
            reproject(src, out, src_transform=t, src_crs=r.crs, src_nodata=missing,
                      dst_transform=grid.transform, dst_crs=grid.crs, dst_nodata=missing,
                      resampling=Resampling.mode)
            # mode skips no-data cells; a grid cell that covers any is refused below
            hole = (src == missing).astype(np.float64)
            touched = np.zeros(grid.shape)
            reproject(hole, touched, src_transform=t, src_crs=r.crs,
                      dst_transform=grid.transform, dst_crs=grid.crs,
                      resampling=Resampling.max)
            out[touched > 0.0] = missing
    bad = out == missing
    if bad.any():
        raise PrepError(f"land cover {path}: {int(bad.sum())} grid cells read no data, cover "
                        f"some, or lie outside the raster")
    how = "cell that holds the centre" if fine else "most common class (mode)"
    return out, how + (f"; {note}" if note else "")


def manning_from_table(classes, table_path):
    """Manning's n (s/m^(1/3)) of each cell from a CSV `class,manning`; values at least 0."""
    table = read_table(table_path, "class", "manning", int, 0.0, "--manning-table")
    u, inv = np.unique(classes, return_inverse=True)
    return apply_table(inv.reshape(np.shape(classes)), [int(k) for k in u], table,
                       "--manning-table", table_path)
