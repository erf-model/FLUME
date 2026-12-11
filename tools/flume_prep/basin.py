"""The drainage basin of an outlet on a gridded bed: D8 directions after a
priority flood (Barnes, Lehman and Mulla 2014).

The flood starts from every edge cell and raises each cell it reaches to at
least the level it was reached from, so a closed hollow fills to its spill
level. Each cell drains to the steepest of the neighbours the flood reached
before it (slope over the distance between centres, the diagonal sqrt 2
cells long), so a filled flat drains along the order of the flood and every
path ends at the edge. Standard library and numpy.
"""
import heapq
import math

import numpy as np

from .grid import PrepError

NEIGHBOURS = ((-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1))


def priority_flood_basin(z, cell, outlet_ij, snap_cells):
    """Basin draining to the snapped outlet on D8 after a priority flood.

    z has row 0 = south and cells of `cell` m. The outlet (j, i) is snapped
    to the cell of largest drainage area in the square of half-width
    `snap_cells` around it. Returns the mask of the basin, the snapped
    (j, i) and the drainage area in cells of every cell."""
    ny, nx = z.shape
    rank = np.full(z.shape, -1, dtype=np.int64)
    w = z.astype(float).copy()
    pq = []
    for j in range(ny):
        for i in range(nx):
            if j in (0, ny - 1) or i in (0, nx - 1):
                heapq.heappush(pq, (w[j, i], j, i))
                rank[j, i] = -2
    order = []
    while pq:
        e, j, i = heapq.heappop(pq)
        rank[j, i] = len(order)
        order.append((j, i))
        for dj, di in NEIGHBOURS:
            jj, ii = j + dj, i + di
            if 0 <= jj < ny and 0 <= ii < nx and rank[jj, ii] == -1:
                rank[jj, ii] = -2
                w[jj, ii] = max(w[jj, ii], e)
                heapq.heappush(pq, (w[jj, ii], jj, ii))
    rec = {}
    for j, i in order:
        best = None
        for dj, di in NEIGHBOURS:
            jj, ii = j + dj, i + di
            if 0 <= jj < ny and 0 <= ii < nx and rank[jj, ii] < rank[j, i]:
                key = ((w[j, i] - w[jj, ii]) / (cell * math.hypot(dj, di)), -rank[jj, ii])
                if best is None or key > best[0]:
                    best = (key, jj, ii)
        if best:
            rec[(j, i)] = (best[1], best[2])
    acc = np.ones(z.shape)
    for j, i in reversed(order):
        if (j, i) in rec:
            acc[rec[(j, i)]] += acc[j, i]
    cj, ci = outlet_ij
    if not (0 <= cj < z.shape[0] and 0 <= ci < z.shape[1]):
        raise PrepError(f"outlet cell ({cj}, {ci}) outside the grid of {z.shape[0]} x "
                        f"{z.shape[1]} cells")
    r = snap_cells
    # the snap window, cut at the edges of the grid
    j0, i0 = max(cj - r, 0), max(ci - r, 0)
    sub = acc[j0:cj + r + 1, i0:ci + r + 1]
    a, b = np.unravel_index(int(sub.argmax()), sub.shape)
    oj, oi = j0 + a, i0 + b
    basin = np.zeros(z.shape, bool)
    basin[oj, oi] = True
    for j, i in order:          # a cell comes after its receiver in the flood order
        if (j, i) in rec and basin[rec[(j, i)]]:
            basin[j, i] = True
    return basin, (oj, oi), acc
