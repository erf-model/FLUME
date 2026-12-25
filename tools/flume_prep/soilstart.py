"""The water in the two soil stores of FLUME at the start of a storm, from the rain before it.

FLUME's soil water (flume.soil_water.*, Source/FLUME_SoilWater.H) is a soil
layer S over a lower store G below each cell. A run starts them from
flume.soil_water.initial and .lower_initial. Here both are stepped over the
rain of the days or weeks before the run, cell by cell, by the laws of
FLUME's type column in FLUME's order: in each step

1. the rain, and the water returned in the step before if it stays on its
   cell and did not evaporate, soak in, up to the room C - S and to the infiltration
   limit if one is given; what is left of them runs off and is gone;
2. S drains at P S / C to G, and G at G / k, of which d is lost deep and the
   rest returns to the surface (the exact solution of both over the step);
3. the returned water leaves the cell, or stays on it and meets the
   evaporation of the step first; the soil layer meets the rest at
   min(S / ((1 - p) C), 1) of it (exact), if p is given.

No water moves between cells: not over the surface, and not through the soil
(the lateral flow of type lateral is left out).

The stores are stepped twice, from empty and from full (S = C, and G = 0 in
both). Water in the soil layer never makes a later S smaller, so every start
between the two ends between them: their difference at the end says how much
of the unknown start is left.
"""
import math

import numpy as np

from .grid import PrepError

MM = 1.0e-3
HOUR = 3600.0
#: The sub-steps of a rain interval may be this much longer than --step (rounding).
STEP_SLACK = 1.0e-9
#: The header lines of a grid read here.
HEADER = ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "nodata_value")


def snap(q):
    """`q` with values within 1e-6 of a whole number set to it: a point on an
    edge up to rounding is on it."""
    near = np.round(q)
    return np.where(np.abs(q - near) <= 1.0e-6, near, q)


def raster_on(head, a, x, y, what):
    """The value of the raster cell that holds each point, as FLUME takes it.

    A point on the edge between two raster cells goes to the upper one, a
    point on the last edge to the last cell. A point outside stops.
    """
    dx = head["cellsize"]
    ny, nx = a.shape
    fi = snap((x - head["xllcorner"]) / dx)
    fj = snap((y - head["yllcorner"]) / dx)
    if fi.min() < 0.0 or fj.min() < 0.0 or fi.max() > nx or fj.max() > ny:
        raise PrepError(f"{what}: does not cover every cell of the grid")
    i = np.minimum(fi.astype(np.int64), nx - 1)
    j = np.minimum(fj.astype(np.int64), ny - 1)
    v = a[ny - 1 - j, i]
    nodata = head.get("nodata_value")
    if not np.isfinite(v).all() or (nodata is not None and (v == nodata).any()):
        raise PrepError(f"{what}: a cell of the grid has no value")
    return v


def read_raster(path, what):
    """Header (lower-case keys) and values, north first, of an ESRI ASCII grid
    with xllcorner and yllcorner, with or without NODATA_value."""
    head, n = {}, 0
    try:
        with open(path) as f:
            for line in f:
                w = line.split()
                if len(w) != 2 or w[0].lower() not in HEADER:
                    break
                head[w[0].lower()] = float(w[1])
                n += 1
        a = np.loadtxt(path, skiprows=n, ndmin=2)
    except OSError as e:
        raise PrepError(f"{what} {path}: {e.strerror}")
    except ValueError as e:
        raise PrepError(f"{what} {path}: not an ESRI ASCII grid ({e})")
    for k in HEADER[:5]:
        if k not in head:
            raise PrepError(f"{what} {path}: no {k} in the header")
    if a.shape != (int(head["nrows"]), int(head["ncols"])):
        raise PrepError(f"{what} {path}: {a.shape} values for a header of "
                        f"{head['nrows']:g} x {head['ncols']:g}")
    if not head["cellsize"] > 0.0:
        raise PrepError(f"{what} {path}: cellsize must be above 0")
    return head, a


def read_index(path):
    """[(time s, grid path)] of a FLUME rain index: time 0 first, times rising."""
    out = []
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--rain {path}: {e.strerror}")
    for n, line in enumerate(lines, start=1):
        w = line.split("#", 1)[0].split()
        if not w:
            continue
        try:
            t = float(w[0])
        except ValueError:
            t = math.nan
        if len(w) != 2 or not math.isfinite(t):
            raise PrepError(f"--rain {path}: line {n} is not a time (s) and a grid file")
        if out and not t > out[-1][0]:
            raise PrepError(f"--rain {path}: line {n}: the times must rise")
        out.append((t, path.parent / w[1]))
    if not out or out[0][0] != 0.0:
        raise PrepError(f"--rain {path}: the first time must be 0")
    return out


def column_step(s, g, a, b, dt):
    """soil_column_step of Source/FLUME_SoilWater.H on arrays: the stores after
    dt and the outflow of the lower one."""
    ea, eb = np.exp(-a * dt), np.exp(-b * dt)
    x = (b - a) * dt
    y = np.abs(x)
    small = y < 1.0e-8
    psi = np.where(small, 1.0 - 0.5 * y, -np.expm1(-y) / np.where(small, 1.0, y))
    s1 = s * ea
    g1 = g * eb + a * s * dt * np.where(x >= 0.0, ea, eb) * psi
    out = np.maximum((s - s1) + (g - g1), 0.0)
    return s1, s + g - s1 - out, out


def evaporation_step(s, limit, demand):
    """soil_evaporation_step of Source/FLUME_SoilEvaporation.H on arrays: the
    depth the layer loses to `demand`."""
    full = np.maximum(s - limit, 0.0)
    rest = np.maximum(demand - full, 0.0)
    y = rest / np.maximum(np.maximum(limit, rest / 700.0), np.finfo(float).tiny)
    return np.minimum(np.minimum(demand, full) + np.minimum(s, limit) * -np.expm1(-y), s)


class Stores:
    """The stores of every cell, m, and the sums over time that close them."""

    def __init__(self, soil, start):
        self.soil = soil
        self.start = np.array(start, dtype=float)
        self.s = self.start.copy()
        zero = np.zeros_like(self.s)
        self.g, self.film = zero.copy(), zero.copy()
        self.rain, self.runoff, self.deep = zero.copy(), zero.copy(), zero.copy()
        self.evaporated, self.left = zero.copy(), zero.copy()

    def step(self, rain, dt):
        """One step of dt s under `rain`, m/s."""
        q = self.soil
        water = rain * dt + self.film
        take = np.minimum(water, np.maximum(q["capacity"] - self.s, 0.0))
        if q["infiltration"] is not None:
            take = np.minimum(take, q["infiltration"] * dt)
        s, self.g, out = column_step(self.s + take, self.g, q["drain"], q["outflow"], dt)
        back = (1.0 - q["deep"]) * out
        demand = q["evaporation"] * dt
        # Returned water that leaves goes to the creek before it can evaporate.
        surface = 0.0 if q["leaves"] else np.minimum(back, demand)
        soil = np.zeros_like(s)
        if q["limit"] is not None:
            soil = evaporation_step(s, q["limit"], demand - surface)
        self.s = s - soil
        if q["leaves"]:
            self.left += back
        else:
            self.film = back - surface
        self.rain += rain * dt
        self.runoff += water - take
        self.deep += out - back
        self.evaporated += surface + soil

    def residual(self):
        """The largest error of the water of a cell, m: 0 but for rounding."""
        return float(np.abs(self.start + self.rain - self.s - self.g - self.film - self.runoff
                            - self.left - self.deep - self.evaporated).max())


def parameters(capacity, percolation, return_time, deep_fraction, evaporation, depletion,
               infiltration, leaves):
    """The arrays Stores steps with, from the units of the FLUME keys (mm,
    mm/h, h): a value of None is an option that was not given."""
    c = np.asarray(capacity, dtype=float) * MM
    has = c > 0.0
    drain = np.where(has, percolation * MM / HOUR / np.where(has, c, 1.0), 0.0)
    return {"capacity": c, "drain": drain, "outflow": 1.0 / (np.asarray(return_time) * HOUR),
            "deep": np.asarray(deep_fraction, dtype=float),
            "evaporation": evaporation * MM / HOUR,
            "limit": None if depletion is None else (1.0 - depletion) * c,
            "leaves": leaves, "infiltration": None if infiltration is None
            else np.asarray(infiltration) * MM / HOUR}


def spin(soil, index, stop, step, rain_of):
    """Step the stores from time 0 to `stop` s under the rain grids of
    `index`, each held until the next, in steps of at most `step` s; rain_of
    gives the rate of a grid file on the cells, m/s. Returns the stores
    started empty and started full."""
    runs = [Stores(soil, np.zeros_like(soil["capacity"])), Stores(soil, soil["capacity"])]
    times = [t for t, _ in index] + [math.inf]
    for n, (t0, path) in enumerate(index):
        t1 = min(times[n + 1], stop)
        if not t1 > t0:
            break
        rate = rain_of(path)
        m = max(1, math.ceil((t1 - t0) / step * (1.0 - STEP_SLACK)))
        for _ in range(m):
            for r in runs:
                r.step(rate, (t1 - t0) / m)
    return runs
