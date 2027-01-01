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

The stores are stepped twice, from empty and from full: S = C, and G = the
largest C of the grid. More water at the start never makes a later S or G
smaller, so every start between the two ends between them: their difference
at the end says how much of the unknown start is left.
"""
import bisect
import math
import re

import numpy as np

from .grid import PrepError

MM = 1.0e-3
HOUR = 3600.0
EPS = float(np.finfo(float).eps)
#: The sub-steps of a rain interval may be this much longer than --step (rounding).
STEP_SLACK = 1.0e-9
#: The header keywords of an ESRI ASCII grid, as Source/FLUME_Raster.cpp takes them.
HEADER = ("ncols", "nrows", "xllcorner", "xllcenter", "yllcorner", "yllcenter", "cellsize",
          "dx", "dy", "nodata_value")
#: FLUME stops on a rate of a store above this, 1/s.
RATE_MAX = 1.0e30


class Raster:
    """An ESRI ASCII grid, read by the rules of Source/FLUME_Raster.cpp: the
    south-west corner (x0, y0), the cell sizes dx and dy, and the values and
    the no-data flags, south first."""

    def __init__(self, path, what):
        self.name = f"{what} {path}"
        try:
            words = path.read_text(errors="replace").split()
        except OSError as e:
            raise PrepError(f"{self.name}: {e.strerror}")
        head, n = {}, 0
        while n < len(words) and words[n].lower() in HEADER:
            k = words[n].lower()
            v = self.number(words[n + 1]) if n + 1 < len(words) else math.nan
            if k in head or not math.isfinite(v):
                raise PrepError(f"{self.name}: header keyword {words[n]} is given twice or has "
                                "no finite number")
            head[k] = v
            n += 2
        size = [head.get(k, 0.0) for k in ("ncols", "nrows")]
        both = [("xllcorner" in head) != ("xllcenter" in head),
                ("yllcorner" in head) != ("yllcenter" in head),
                "cellsize" in head or ("dx" in head and "dy" in head),
                not ("cellsize" in head and ("dx" in head or "dy" in head))]
        self.dx = head.get("cellsize", head.get("dx", 0.0))
        self.dy = head.get("cellsize", head.get("dy", 0.0))
        if not (all(both) and self.dx > 0.0 and self.dy > 0.0
                and all(v >= 1.0 and v == math.floor(v) for v in size)):
            raise PrepError(f"{self.name}: not an ESRI ASCII grid: the header needs ncols, nrows "
                            "(whole numbers from 1), xllcorner or xllcenter, yllcorner or "
                            "yllcenter, and cellsize (or dx and dy) above 0")
        nx, ny = (int(v) for v in size)
        if len(words) - n != nx * ny:
            raise PrepError(f"{self.name}: {len(words) - n} values for a header of {ny} rows of "
                            f"{nx}")
        try:
            v = np.array(words[n:], dtype=float)
        except ValueError as e:
            raise PrepError(f"{self.name}: not an ESRI ASCII grid ({e})")
        if not np.isfinite(v).all():
            raise PrepError(f"{self.name}: a value is not a finite number")
        self.value = v.reshape(ny, nx)[::-1]
        self.nodata = self.value == head.get("nodata_value", math.nan)
        self.x0 = head["xllcorner"] if "xllcorner" in head else head["xllcenter"] - 0.5 * self.dx
        self.y0 = head["yllcorner"] if "yllcorner" in head else head["yllcenter"] - 0.5 * self.dy
        self.place = (self.x0, self.y0, self.dx, self.dy, nx, ny)

    @staticmethod
    def number(word):
        try:
            return float(word)
        except ValueError:
            return math.nan

    def positions(self, grid, at):
        """The points at (cell index + `at`) of the run's columns and rows, in
        raster cells from the raster's edge; one within round-off of a raster
        edge is put on it. Stops when the raster does not hold the grid."""
        out = []
        for lo, n, r0, d, m in ((grid.x0, grid.nx, self.x0, self.dx, self.value.shape[1]),
                                (grid.y0, grid.ny, self.y0, self.dy, self.value.shape[0])):
            hi, r1 = lo + n * grid.cell, r0 + m * d
            tol = 1.0e-6 * d + 4.0 * EPS * max(abs(lo), abs(hi), abs(r0), abs(r1))
            if not (lo >= r0 - tol and hi <= r1 + tol):
                raise PrepError(f"{self.name}: does not cover every cell of the grid")
            out.append(snap(((lo - r0) + (np.arange(n + (at == 0.0)) + at) * grid.cell) / d))
        return out

    def held(self, grid):
        """The value of the raster cell that holds each cell centre of the
        run, north first; a centre on a raster edge takes the cell above it."""
        i, j = (np.clip(np.floor(q).astype(np.int64), 0, n - 1)
                for q, n in zip(self.positions(grid, 0.5), self.value.shape[::-1]))
        if self.nodata[np.ix_(j, i)].any():
            raise PrepError(f"{self.name}: a cell of the grid has no value")
        return self.value[np.ix_(j, i)][::-1]

    def mean_weights(self, grid):
        """The parts of each run column (row) that lie in each raster column
        (row), as FLUME shares gridded rain: (rows, columns)."""
        out = []
        for q, n in zip(self.positions(grid, 0.0), self.value.shape[::-1]):
            c = np.arange(n)
            lo = np.maximum(q[:-1, None], np.where(c == 0, -math.inf, c))
            hi = np.minimum(q[1:, None], np.where(c == n - 1, math.inf, c + 1.0))
            w = np.maximum(hi - lo, 0.0)
            out.append(w / w.sum(axis=1, keepdims=True))
        return out[1], out[0]

    def mean(self, weights):
        """The area mean of the raster over each run cell, north first, from
        mean_weights."""
        wy, wx = weights
        if self.nodata.any() and ((wy > 0.0) @ self.nodata.astype(float)
                                  @ (wx > 0.0).T.astype(float) > 0.0).any():
            raise PrepError(f"{self.name}: a cell of the grid has no value")
        return (wy @ self.value @ wx.T)[::-1]


def snap(q):
    """`q`, or the whole number nearest to it when within 16 epsilons of it
    (snap_whole of Source/FLUME_Raster.cpp)."""
    near = np.round(q)
    return np.where(np.abs(q - near) <= 16.0 * EPS * np.maximum(np.abs(q), 1.0), near, q)


def read_lines(path, opt):
    try:
        return path.read_text(errors="replace").splitlines()
    except OSError as e:
        raise PrepError(f"{opt} {path}: {e.strerror}")


def read_index(path):
    """[(time s, grid path)] of a FLUME rain index: time 0 first, times rising."""
    out = []
    lines = read_lines(path, "--rain")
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


class Evaporation:
    """A rate of evaporation in time, mm/h: one value, or the table of a file
    of flume.evaporation.file with each rate held until the next time."""

    OPT = "--evaporation-file"
    # As Source/FLUME_TimeTable.cpp: lines end at a line feed, words part at ASCII blanks,
    # and a number has no underscore and no digit of another script.
    BLANK = re.compile(r"[ \t\r\v\f]+")
    NUMBER = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", re.ASCII)

    def __init__(self, rate=0.0, path=None):
        self.time, self.rate = [0.0], [rate]
        if path is not None:
            self.time, self.rate = [], []
            try:
                text = path.read_bytes().decode("utf-8", "replace")
            except OSError as e:
                raise PrepError(f"{self.OPT} {path}: {e.strerror}")
            for n, line in enumerate(text.split("\n"), start=1):
                w = [v for v in self.BLANK.split(line.split("#", 1)[0]) if v]
                if not w:
                    continue
                good = len(w) == 2 and all(self.NUMBER.fullmatch(v) for v in w)
                t, r = map(float, w) if good else (math.nan, math.nan)
                if not (math.isfinite(t) and math.isfinite(r) and r >= 0.0):
                    raise PrepError(f"{self.OPT} {path}: line {n} is not a time (s) and a rate "
                                    "(mm/h, at least 0)")
                if self.time and not t > self.time[-1]:
                    raise PrepError(f"{self.OPT} {path}: line {n}: the times must rise")
                self.time.append(t)
                self.rate.append(r)
            if not self.time:
                raise PrepError(f"{self.OPT} {path}: no time and rate")
        t, r = np.array(self.time), np.array(self.rate)
        self.sum = np.concatenate([[0.0], np.cumsum(r[:-1] * np.diff(t))])

    def integral(self, t):
        """The sum of rate times time from the first time of the table to t, mm/h s."""
        k = max(bisect.bisect_right(self.time, t) - 1, 0)
        return self.sum[k] + self.rate[k] * (t - self.time[k])

    def mean(self, t0, t1):
        """The mean rate from t0 to t1, mm/h."""
        if len(self.rate) == 1:
            return self.rate[0]
        return max((self.integral(t1) - self.integral(t0)) / (t1 - t0), 0.0)


def check_holds(opt, times, stop, longest):
    """Stop where one of `times` acts longer than `longest` s before the next, or `stop`."""
    ends = [*times[1:], math.inf]
    for t0, t1 in zip(times, ends):
        hold = min(t1, stop) - max(t0, 0.0)
        if hold > longest * (1.0 + STEP_SLACK):
            raise PrepError(f"{opt}: the entry of {t0:.10g} s holds for {hold:.10g} s, above "
                            f"--longest-hold {longest:g}: a time is missing after it")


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

    def __init__(self, soil, layer, lower):
        self.soil = soil
        zero = np.zeros_like(soil["capacity"])
        self.s, self.g, self.film = zero + layer, zero + lower, zero.copy()
        self.start = self.s + self.g
        self.rain, self.runoff, self.deep = zero.copy(), zero.copy(), zero.copy()
        self.evaporated, self.left = zero.copy(), zero.copy()

    def step(self, rain, dt, evaporation=0.0):
        """One step of dt s under `rain`, m/s, and `evaporation`, mm/h."""
        q = self.soil
        water = rain * dt + self.film
        take = np.minimum(water, np.maximum(q["capacity"] - self.s, 0.0))
        if q["infiltration"] is not None:
            take = np.minimum(take, q["infiltration"] * dt)
        s, self.g, out = column_step(self.s + take, self.g, q["drain"], q["outflow"], dt)
        back = (1.0 - q["deep"]) * out
        demand = evaporation * MM / HOUR * dt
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


def parameters(capacity, percolation, return_time, deep_fraction, depletion, infiltration,
               leaves):
    """The arrays Stores steps with, from the units of the FLUME keys (mm,
    mm/h, h): a value of None is an option that was not given."""
    c = np.asarray(capacity, dtype=float) * MM
    has = c > 0.0
    with np.errstate(over="ignore"):
        drain = np.where(has, percolation * MM / HOUR / np.where(has, c, 1.0), 0.0)
    with np.errstate(over="ignore"):
        outflow = 1.0 / (np.asarray(return_time) * HOUR)
    if max(drain.max(), outflow.max()) > RATE_MAX:
        raise PrepError(f"--percolation over --capacity, or 1 over --return-time, is above "
                        f"{RATE_MAX:g} 1/s in a cell, which FLUME refuses")
    return {"capacity": c, "drain": drain, "outflow": outflow,
            "deep": np.asarray(deep_fraction, dtype=float),
            "limit": None if depletion is None else (1.0 - depletion) * c,
            "leaves": leaves, "infiltration": None if infiltration is None
            else np.asarray(infiltration) * MM / HOUR}


def spin(soil, index, stop, step, rain_of, evaporation):
    """Step the stores from time 0 to `stop` s under the rain grids of
    `index`, each held until the next, in steps of at most `step` s; rain_of
    gives the rate of a grid file on the cells, m/s, and `evaporation` is an
    Evaporation. Returns the stores started empty and started full."""
    runs = [Stores(soil, 0.0, 0.0), Stores(soil, soil["capacity"], soil["capacity"].max())]
    times = [t for t, _ in index] + [math.inf]
    for n, (t0, path) in enumerate(index):
        t1 = min(times[n + 1], stop)
        if not t1 > t0:
            break
        rate = rain_of(path)
        m = max(1, math.ceil((t1 - t0) / step * (1.0 - STEP_SLACK)))
        dt = (t1 - t0) / m
        for i in range(m):
            e = evaporation.mean(t0 + i * dt, t0 + (i + 1) * dt)
            for r in runs:
                r.step(rate, dt, e)
    return runs
