"""The stream cells of a gridded bed, and a bed whose streams run downhill.

FLUME moves water through the four faces of a cell, so the streams here are
those of the four-neighbour drainage of basin.drainage: a cell is a stream
cell when at least `area` m2 of the grid drains through it. On a coarse
elevation model a stream is often crossed by cells higher than the bed
upstream of them (a road fill, a bridge deck, a canyon narrower than a
cell), and the water of a run must fill the hollow behind before it goes
on. breach() lowers such cells: along every stream, going downstream, no
cell is left higher than the one before it (a running minimum, so one low
cell sets the level of the stream until the bed falls below it; where
streams join, the lowest one does). numpy and the standard library.
"""
import math

import numpy as np

from .basin import FACES, drainage
from .grid import PrepError


def area_in_cells(area, cell):
    """`area` km2 in cells, less a part in 1e9: 123 cells asked as km2 come back
    as 123.00000000000001, and "at least" must still take a cell of 123."""
    return area * 1.0e6 / (cell * cell) * (1.0 - 1.0e-9)


def check_area(area, cell, opt="--stream-area"):
    """`area` in km2: finite and at least one cell."""
    if not (math.isfinite(area) and area_in_cells(area, cell) >= 1.0 - 1.0e-9):
        raise PrepError(f"{opt} {area:g}: must be finite and at least one cell "
                        f"({cell * cell / 1.0e6:g} km2)")


def check_manning(n, opt="--stream-manning"):
    """Manning's n of the stream cells: finite, above 0 and at most 1."""
    if not (math.isfinite(n) and 0.0 < n <= 1.0):
        raise PrepError(f"{opt} {n:g}: must be finite, above 0 and at most 1")


def stream_cells(bed, cell, area_km2, opt="--stream-area"):
    """The mask of the cells that at least `area_km2` drains through, with the
    drainage it comes from (filled levels, flood order, receivers)."""
    check_area(area_km2, cell, opt)
    filled, order, rec, acc = drainage(bed, cell, FACES, low_first=True)
    stream = acc >= area_in_cells(area_km2, cell)
    if not stream.any():
        raise PrepError(f"{opt} {area_km2:g}: no cell of the grid drains that much; the "
                        f"largest drainage area is {acc.max() * cell * cell / 1.0e6:g} km2")
    return stream, (filled, order, rec)


def breach(bed, stream, order, rec):
    """The bed with every stream cell at most as high as the stream cell that
    drains to it. Only stream cells change, and only downward."""
    out = np.array(bed, dtype=float)
    for c in reversed(order):           # a cell comes before its receiver here
        r = rec.get(c)
        if r is not None and stream[c] and out[r] > out[c]:
            out[r] = out[c]
    return out


def depression_volume(bed, cell, filled=None, mask=None):
    """m3 between the bed and its spill levels (over `mask` when given)."""
    if filled is None:
        filled = drainage(bed, cell, FACES)[0]
    d = filled - np.asarray(bed, dtype=float)
    return float((d if mask is None else d[mask]).sum() * cell * cell)
