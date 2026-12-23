"""Land-cover classes on the grid of the run, and maps of Manning's n and
of the canopy capacity from tables.

No class table is built in: the values come from the user's own CSV
(`class,manning` or `class,capacity`), so that every number in a run has a source the user
chose. A published table is planned once its paper is at hand.
"""
import math

import numpy as np

from .grid import PrepError, apply_table, check_metric_crs, read_table

CLASS_TYPES = ("int8", "uint8", "int16", "uint16", "int32", "uint32")
#: The class of a raster cell with no data, and of a grid cell outside the raster.
MISSING = -1
#: Area fractions of a grid cell closer than this are a tie.
TIE = 1e-6


def _snap_floor(q):
    """floor(q), a q within 16 epsilons of a whole number counting as it (FLUME's rule)."""
    w = np.round(q)
    near = np.abs(q - w) <= 16.0 * np.finfo(float).eps * np.maximum(np.abs(q), 1.0)
    return np.floor(np.where(near, w, q)).astype(np.int64)


def _at_centres(src, t, src_crs, grid, path, what="land cover"):
    """The raster cell holding each grid cell centre, FLUME's rule.

    A centre on a raster edge takes the cell to the east or the north of it,
    as FLUME does when it reads a map. Returns -1 outside the raster.
    """
    from pyproj import Transformer
    if t.b != 0.0 or t.d != 0.0 or t.a <= 0.0 or t.e >= 0.0:
        raise PrepError(f"{what} {path}: only a north-up raster is taken; warp it first")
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


def _window_cell(r, win, grid):
    """The raster's cell size over `win`, measured in the grid's coordinate system (m).

    The square root of the area of the window, its outline carried into the
    grid's system, per raster cell: over the window only, since across a
    national mosaic the projection stretches the cell, and by area, since a
    bounding box of a turned window is larger than the window.
    """
    from pyproj import Transformer
    from rasterio.windows import bounds
    x0, y0, x1, y1 = bounds(win, r.transform)
    k = np.linspace(0.0, 1.0, 41)
    x = np.concatenate([x0 + (x1 - x0) * k, np.full(41, x1), x1 - (x1 - x0) * k, np.full(41, x0)])
    y = np.concatenate([np.full(41, y0), y0 + (y1 - y0) * k, np.full(41, y1), y1 - (y1 - y0) * k])
    if r.crs != grid.crs:
        x, y = Transformer.from_crs(r.crs, grid.crs, always_xy=True).transform(x, y)
    area = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    return math.sqrt(area / (win.width * win.height))


def _pad_at_raster_edge(src, t, win, r):
    """`src` with a ring of MISSING on each side where the window meets the raster's edge.

    The area beyond the raster holds no cell, so a grid cell that reaches
    past the edge would otherwise take the class of the part inside.
    """
    from affine import Affine
    w = 1 if win.col_off == 0 else 0
    e = 1 if win.col_off + win.width == r.width else 0
    n = 1 if win.row_off == 0 else 0
    s = 1 if win.row_off + win.height == r.height else 0
    src = np.pad(src, ((n, s), (w, e)), constant_values=MISSING)
    return src, t * Affine.translation(-w, -n)


def classes_on_grid(grid, path, var=None, what="land cover", opt="--landcover-var",
                    convert=None, refused=None, classes=None, label=None,
                    coarse=False):
    """The class of each grid cell (rows, columns; north first), and how it was taken.

    On a grid finer than the raster (its cell measured over the part read),
    a cell takes the raster cell that holds its centre, with FLUME's own
    rule for a centre on a raster edge (the cell east or north of it). On a
    grid as coarse or coarser, it takes the class that covers the largest
    part of it: each class's area fraction is GDAL's average of a 0/1 mask
    of that class, and a tie goes to the lowest class. A grid cell that
    reads the raster's no-data value, covers any of it, or reaches outside
    the raster, stops. Across coordinate systems GDAL's footprint of a cell
    is approximate, so the masks of no data and refused values are first
    widened by one raster cell: a cell near one of them may stop that would
    not with exact areas, none that should is let through. A NetCDF file is
    read without GDAL (netcdf.open_raster); `var` names its variable
    (`opt`) and how it was read is added to the method.

    `convert(values, nodata)`, when given, turns the raster's values into
    classes before they are sampled (tools/flume_prep/burn.py): MISSING
    (-1) for no data, and any other negative value a key of `refused`,
    whose text names what it is; a grid cell that reads or covers one
    stops like no data, with that text. Without it the raster must hold
    whole numbers (CLASS_TYPES), taken as they are. `classes` (default:
    without `convert`) reads a NetCDF variable as whole numbers. `what`
    names the raster in messages, and `label` (default: `path`) the file:
    burn.flare_classes samples a temporary raster made from a plotfile.
    `coarse` takes the class of the largest area whatever the cell sizes
    (raster cells longer than a grid cell in one direction only).
    """
    shown = path if label is None else label
    from rasterio.warp import Resampling, reproject
    from rasterio.windows import transform as window_transform
    from scipy.ndimage import binary_dilation
    from .netcdf import open_raster
    from .terrain import _window
    refused = refused or {}
    if classes is None:
        classes = convert is None
    with open_raster(path, what, grid, var, opt, classes=classes) as (r, note):
        if r.crs is None:
            raise PrepError(f"{what} {shown}: no coordinate system")
        if convert is None and r.dtypes[0] not in CLASS_TYPES:
            raise PrepError(f"{what} {shown}: values of type {r.dtypes[0]}, not classes")
        check_metric_crs(r.crs, f"{what} {shown}")
        win = _window(r, grid, 2)
        if win is None:
            raise PrepError(f"{what} {shown}: the raster does not cover the grid")
        t = window_transform(win, r.transform)
        raw = r.read(1, window=win)
        nodata = r.nodata
        fine = not coarse and grid.cell < _window_cell(r, win, grid) * (1.0 - 1e-9)
        same_crs = r.crs == grid.crs
        if convert is not None:
            src = np.asarray(convert(raw, nodata), dtype=np.int64)
        else:
            src = raw.astype(np.int64)
            if nodata is not None and math.isfinite(nodata):
                src = np.where(src == int(nodata), MISSING, src)
        src_crs = r.crs
        if not fine:
            src, t = _pad_at_raster_edge(src, t, win, r)
    if fine:
        out = _at_centres(src, t, src_crs, grid, shown, what)
    else:
        def area(mask):
            """The fraction of each grid cell that `mask` covers (GDAL's average)."""
            f = np.zeros(grid.shape)
            reproject(mask.astype(np.float64), f, src_transform=t, src_crs=src_crs,
                      dst_transform=grid.transform, dst_crs=grid.crs,
                      resampling=Resampling.average)
            return f

        kinds = np.unique(src[src >= 0])
        out = np.full(grid.shape, MISSING, dtype=np.int64)
        if kinds.size:
            frac = np.stack([area(src == k) for k in kinds])
            # the first (lowest) class of a tie; GDAL rounds the fractions, so equal
            # areas can differ in the last digits
            out = kinds[np.argmax(frac >= frac.max(axis=0) - TIE, axis=0)]
        # a cell that no raster cell reaches (beyond the padded window)
        out[area(np.ones(src.shape, bool)) <= 0.0] = MISSING
        # a cell that covers any no-data or refused raster cell takes its
        # marker, MISSING last so that it wins
        markers = [m for m in (MISSING, *sorted(refused)) if (src == m).any()]
        for m in reversed(markers):
            hole = src == m
            if not same_crs:
                hole = binary_dilation(hole, np.ones((3, 3), bool))
            touched = np.zeros(grid.shape)
            reproject(hole.astype(np.float64), touched, src_transform=t, src_crs=src_crs,
                      dst_transform=grid.transform, dst_crs=grid.crs,
                      resampling=Resampling.max)
            out[touched > 0.0] = m
    bad = out == MISSING
    if bad.any():
        raise PrepError(f"{what} {shown}: {int(bad.sum())} grid cells read no data, cover "
                        f"some, or lie outside the raster")
    for m, text in sorted(refused.items()):
        bad = out == m
        if bad.any():
            how = "read" if fine else "read or cover"
            raise PrepError(f"{what} {shown}: {int(bad.sum())} grid cells {how} {text}")
    how = "cell that holds the centre" if fine else "class of the largest area"
    return out, how + (f"; {note}" if note else "")


def manning_from_table(classes, table_path):
    """Manning's n (s/m^(1/3)) of each cell from a CSV `class,manning`; values at least 0."""
    return _from_table(classes, table_path, "manning", "--manning-table")


def canopy_from_table(classes, table_path):
    """The canopy's storage capacity (mm) of each cell from a CSV `class,capacity`;
    values at least 0."""
    return _from_table(classes, table_path, "capacity", "--canopy-table")


def _from_table(classes, table_path, name, option):
    table = read_table(table_path, "class", name, int, 0.0, option)
    u, inv = np.unique(classes, return_inverse=True)
    return apply_table(inv.reshape(np.shape(classes)), [int(k) for k in u], table,
                       option, table_path)
