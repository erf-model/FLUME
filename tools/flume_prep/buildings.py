"""Building heights, or a mask, on the grid of the run from footprint polygons.

A grid cell is a building when its centre is inside a footprint or on its
edge (and not inside one of its holes). Where footprints overlap, the cell
takes the tallest. The grid written is the grid of the run, so FLUME reads
each cell's value back unchanged.
"""
import math

import numpy as np

from .grid import PrepError


def read_footprints(path, grid, height_field=None, height_scale=1.0, min_height=0.0):
    """Polygons over the grid on its coordinate system, and their heights (m).

    Without `height_field` every height is 1 (a mask, for
    flume.buildings.height). With it, a height is the field times
    `height_scale`, raised to `min_height`; a footprint with no value or a
    value that is not a number above 0 gets `min_height`, which must then be
    above 0.
    """
    import geopandas as gpd
    from shapely.geometry import box
    if not math.isfinite(height_scale) or height_scale <= 0.0:
        raise PrepError(f"--height-scale must be a finite number above 0 (got {height_scale!r})")
    if not math.isfinite(min_height) or min_height < 0.0:
        raise PrepError(f"--min-height must be a finite number, at least 0 (got {min_height!r})")
    if height_field is None and min_height != 0.0:
        raise PrepError("--min-height needs --height-field (a mask has no heights)")
    try:
        df = gpd.read_file(path)
    except Exception as e:  # fiona and pyogrio raise their own types
        raise PrepError(f"--buildings {path}: not a vector file ({e})")
    if df.crs is None:
        raise PrepError(f"--buildings {path}: no coordinate system")
    df = df[df.geometry.notna()]
    df = df[df.geometry.geom_type.isin(["Polygon", "MultiPolygon"])]
    if len(df) == 0:
        raise PrepError(f"--buildings {path}: no polygons in the file")
    if height_field is not None and height_field not in df.columns:
        raise PrepError(f"--height-field {height_field}: not a field of {path} "
                        f"(fields: {', '.join(c for c in df.columns if c != 'geometry')})")
    df = df.to_crs(grid.crs)
    df = df[df.intersects(box(grid.x0, grid.y0, grid.x1, grid.y1))]
    if len(df) == 0:
        raise PrepError(f"--buildings {path}: no footprint over the grid (is the file's "
                        f"coordinate system right?)")
    if height_field is None:
        h = np.ones(len(df))
        no_height = 0
    else:
        import pandas as pd
        raw = pd.to_numeric(df[height_field], errors="coerce").to_numpy(dtype=float)
        good = np.isfinite(raw) & (raw > 0.0)
        no_height = int((~good).sum())
        if no_height and min_height <= 0.0:
            raise PrepError(f"--height-field {height_field}: {no_height} footprints have no "
                            f"height above 0; give --min-height for them")
        h = np.where(good, raw * height_scale, min_height)
        h = np.maximum(h, min_height)
    return list(df.geometry), h, no_height


def _window(g, grid):
    """Column and row ranges (from the south) of the centres in g's bounding box."""
    x0, y0, x1, y1 = g.bounds
    i0 = max(int(np.ceil((x0 - grid.x0) / grid.cell - 0.5)), 0)
    i1 = min(int(np.floor((x1 - grid.x0) / grid.cell - 0.5)), grid.nx - 1)
    j0 = max(int(np.ceil((y0 - grid.y0) / grid.cell - 0.5)), 0)
    j1 = min(int(np.floor((y1 - grid.y0) / grid.cell - 0.5)), grid.ny - 1)
    return i0, i1, j0, j1


def rasterize(grid, geoms, heights):
    """Heights on the grid cells whose centre is inside a footprint or on its edge, 0 elsewhere.

    Returns the grid (rows, columns; north first) and the number of
    footprints that hold at least one cell centre.
    """
    import shapely
    out = np.zeros(grid.shape)
    hit = 0
    for g, h in zip(geoms, heights):
        i0, i1, j0, j1 = _window(g, grid)
        if i0 > i1 or j0 > j1:
            continue
        x, y = np.meshgrid(grid.x0 + (np.arange(i0, i1 + 1) + 0.5) * grid.cell,
                           grid.y0 + (np.arange(j0, j1 + 1) + 0.5) * grid.cell)
        inside = shapely.intersects_xy(g, x, y)
        if not inside.any():
            continue
        hit += 1
        rows = grid.ny - 1 - np.arange(j0, j1 + 1)          # north first
        block = out[rows[:, None], np.arange(i0, i1 + 1)[None, :]]
        out[rows[:, None], np.arange(i0, i1 + 1)[None, :]] = np.where(
            inside, np.maximum(block, float(h)), block)
    return out, hit


def fill_gaps(height, gap_cells, close_at_edge=False):
    """Close groups of fewer than `gap_cells` open cells shut in by buildings.

    As in Tests/Gowanus/prepare_gowanus.py: footprints that almost touch
    leave slivers that take roof water and have no way out. A group of open
    cells joined by their sides, smaller than `gap_cells` and beside at
    least one building cell, gets the height of the lowest building cell
    beside it. A group that touches the edge of the domain is left open, as
    the street may go on beyond it, unless `close_at_edge` (the rule of
    prepare_gowanus.py). 0 closes nothing. Returns the new grid and the
    cells closed.
    """
    from scipy import ndimage
    if isinstance(gap_cells, bool) or not isinstance(gap_cells, int) or gap_cells < 0:
        raise PrepError(f"--gap-cells must be a whole number, at least 0 (got {gap_cells!r})")
    out = np.array(height, dtype=float)
    if gap_cells == 0:
        return out, 0
    lab, n = ndimage.label(out <= 0.0, structure=ndimage.generate_binary_structure(2, 1))
    size = np.bincount(lab.ravel(), minlength=n + 1)
    lowest = np.full(n + 1, np.inf)
    rows, cols = out.shape
    for dj, di in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        a = lab[max(dj, 0):rows + min(dj, 0), max(di, 0):cols + min(di, 0)]
        b = out[max(-dj, 0):rows + min(-dj, 0), max(-di, 0):cols + min(-di, 0)]
        m = (a > 0) & (b > 0.0)
        np.minimum.at(lowest, a[m], b[m])
    close = (size < gap_cells) & np.isfinite(lowest)
    close[0] = False
    if not close_at_edge:
        close[np.unique(np.concatenate((lab[0], lab[-1], lab[:, 0], lab[:, -1])))] = False
    shut = close[lab]
    out[shut] = lowest[lab[shut]]
    return out, int(shut.sum())
