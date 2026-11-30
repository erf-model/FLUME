"""The bed on the grid of the run, from an elevation raster (GeoTIFF or any GDAL format)."""
import math

import numpy as np

from .grid import PrepError

LOWEST, HIGHEST = -500.0, 9000.0   # m; an elevation outside is taken as missing data
METRE_NAMES = {"", "m", "metre", "meter", "metres", "meters"}


def _aligned_factor(src_t, src_crs, shape, grid):
    """k when the raster's cells tile the grid's cells k x k from the grid's corner, else 0."""
    from pyproj import CRS
    if src_crs is None or CRS.from_user_input(src_crs) != CRS.from_user_input(grid.crs):
        return 0
    if src_t.b != 0.0 or src_t.d != 0.0 or src_t.a <= 0.0 or src_t.e != -src_t.a:
        return 0
    k = grid.cell / src_t.a
    if abs(k - round(k)) > 1e-9 or round(k) < 1:
        return 0
    k = int(round(k))
    ci = (grid.x0 - src_t.c) / src_t.a
    ri = (src_t.f - grid.y1) / src_t.a
    if abs(ci - round(ci)) > 1e-6 or abs(ri - round(ri)) > 1e-6:
        return 0
    ci, ri = int(round(ci)), int(round(ri))
    if ci < 0 or ri < 0 or ci + grid.nx * k > shape[1] or ri + grid.ny * k > shape[0]:
        return 0
    return k, ri, ci


def _feet_like(r):
    """Why the raster's elevations may not be in metres, or None."""
    from pyproj import CRS
    c = CRS.from_user_input(r.crs)
    linear = {a.unit_name for a in c.axis_info} - {"degree"}
    if linear - {"metre"}:
        return f"its coordinate system is in {', '.join(sorted(linear - {'metre'}))}"
    unit = (r.units[0] or "").strip().lower() if r.units else ""
    if unit not in METRE_NAMES:
        return f"its band unit is '{r.units[0]}'"
    return None


def _window(r, grid, pad):
    """The part of the raster over the grid and `pad` source cells around it."""
    from rasterio.warp import transform_bounds
    from rasterio.windows import Window, from_bounds
    b = transform_bounds(grid.crs, r.crs, grid.x0, grid.y0, grid.x1, grid.y1, densify_pts=41)
    w = from_bounds(*b, transform=r.transform)
    c0, r0 = math.floor(w.col_off) - pad, math.floor(w.row_off) - pad
    c1 = math.ceil(w.col_off + w.width) + pad
    r1 = math.ceil(w.row_off + w.height) + pad
    c0, r0 = max(c0, 0), max(r0, 0)
    c1, r1 = min(c1, r.width), min(r1, r.height)
    if c1 <= c0 or r1 <= r0:
        return None
    return Window(c0, r0, c1 - c0, r1 - r0)


def source_cell_on_grid(r, grid):
    """The raster's cell size measured in the grid's coordinate system (m)."""
    from rasterio.warp import transform_bounds
    b = transform_bounds(r.crs, grid.crs, *r.bounds, densify_pts=41)
    return math.sqrt((b[2] - b[0]) / r.width * (b[3] - b[1]) / r.height)


def bed_from_raster(grid, path, z_scale=None, var=None):
    """The bed on each grid cell (rows, columns; north first) and how it was made.

    When the raster is on the run's coordinate system and its cells tile the
    grid cells k x k from the grid's corner, a cell's bed is the mean of its
    k x k raster cells (summed in float64). Otherwise, on a raster as fine
    as the grid or finer, GDAL's area-weighted average; on a coarser raster,
    GDAL's bilinear interpolation at the cell centres (an average would
    copy one raster cell onto several grid cells and make steps).

    The elevations are multiplied by `z_scale`. Without it they must be in
    metres: a raster whose coordinate system or band unit is in feet stops.
    A NetCDF file is read without GDAL (netcdf.open_raster); `var` names its
    variable (--bed-var) and how it was read is added to the method.
    A grid cell that touches a raster cell with no data, or an elevation
    outside -500 to 9000 m, stops.
    """
    from rasterio.warp import Resampling, reproject
    from rasterio.windows import transform as window_transform
    from .netcdf import open_raster
    if z_scale is not None and (not math.isfinite(z_scale) or z_scale <= 0.0):
        raise PrepError(f"--bed-z-scale must be a finite number above 0 (got {z_scale!r})")
    with open_raster(path, "bed", grid, var, "--bed-var") as (r, note):
        if r.crs is None:
            raise PrepError(f"bed {path}: no coordinate system")
        why = _feet_like(r)
        if why is not None and z_scale is None:
            raise PrepError(f"bed {path}: {why}, so the elevations may not be in metres; "
                            f"give --bed-z-scale (0.3048 for feet, 1 for metres)")
        win = _window(r, grid, 2)
        if win is None:
            raise PrepError(f"bed {path}: the raster does not cover the grid")
        t = window_transform(win, r.transform)
        a = r.read(1, masked=True, window=win)
        z = a.astype(np.float64).filled(np.nan)
        z *= 1.0 if z_scale is None else z_scale
        z[(z < LOWEST) | (z > HIGHEST)] = np.nan
        fit = _aligned_factor(t, r.crs, z.shape, grid)
        if fit:
            k, r0, c0 = fit
            part = z[r0:r0 + grid.ny * k, c0:c0 + grid.nx * k]
            bed = part.reshape(grid.ny, k, grid.nx, k).mean(axis=(1, 3))
            how = f"mean of {k} x {k} raster cells"
        else:
            coarse = source_cell_on_grid(r, grid) > grid.cell * (1.0 + 1e-9)
            way = Resampling.bilinear if coarse else Resampling.average
            bed = np.full(grid.shape, np.nan)
            reproject(z, bed, src_transform=t, src_crs=r.crs, src_nodata=np.nan,
                      dst_transform=grid.transform, dst_crs=grid.crs, dst_nodata=np.nan,
                      resampling=way)
            how = ("bilinear between raster cell centres (GDAL), the raster being coarser"
                   if coarse else "area-weighted average (GDAL)")
            # the resampling skips missing cells; a cell that uses any is refused below
            hole = np.isnan(z).astype(np.float64)
            touched = np.zeros(grid.shape)
            reproject(hole, touched, src_transform=t, src_crs=r.crs,
                      dst_transform=grid.transform, dst_crs=grid.crs,
                      resampling=Resampling.bilinear if coarse else Resampling.max)
            bed[touched > 0.0] = np.nan
    bad = ~np.isfinite(bed)
    if bad.any():
        j, i = np.argwhere(bad)[0]
        raise PrepError(f"bed {path}: {int(bad.sum())} grid cells have no elevation or touch "
                        f"missing data (first at row {j} from the north, column {i}); "
                        f"does the raster hold the whole grid?")
    return bed, how + (f"; {note}" if note else "")


def check_dem_cell(dem_cell):
    if not math.isfinite(dem_cell) or dem_cell <= 0.0:
        raise PrepError(f"--dem-cell must be a finite number above 0 (got {dem_cell!r})")
