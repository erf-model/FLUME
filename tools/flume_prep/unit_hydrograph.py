"""Inflow of a basin outside the domain from its rain: losses, then the NRCS
dimensionless unit hydrograph.

Source: USDA NRCS, National Engineering Handbook, Part 630 Hydrology,
Chapter 16 "Hydrographs" (210-VI-NEH, March 2007), here "the handbook".

The basin is one lumped area A with a time of concentration Tc. Time is cut
into blocks of dD (the handbook's 0.133 Tc, here 2/15 Tc, unless given):

1. the mean rain of the basin in each block (the rain held between its
   times, as FLUME holds it);
2. the rain excess of each block, by the runoff curve number on the
   accumulated rain (as the handbook's Example 16-1) or by Green-Ampt with
   no water stored on the ground;
3. the unit hydrograph of a block: time to peak Tp = dD/2 + 0.6 Tc
   (Eq. 16A-7 with the lag L = 0.6 Tc), peak qp = (PRF / 645.33) A Q / Tp (Eq. 16A-6 in SI:
   645.33 (ft3/s) h is one inch on one square mile), ordinates
   q(k dD) = qp r(k dD / Tp). r is the standard curve of Table 16-2 (peak
   rate factor PRF = 484), linear between its points, or, with a peak rate
   factor given, the gamma curve of Eq. 16-1,
   r(x) = e^m x^m e^(-m x), with m from PRF = 645.33 m^(m+1) / (e^m Gamma(m+1));
4. the ordinates are scaled by one factor so that their sum times dD is A
   times one unit of depth: the inflow then holds the rain excess times A
   to round-off (the handbook's hand-read ordinates held it to 0.2 %). The
   factor is reported;
5. the inflow at k dD is the sum over the blocks i of the excess of block
   i times the ordinate k - i (Example 16-1, steps 8 and 9): values at
   instants, linear between them.

No base flow, no routing in a channel and no snow. Unit-hydrograph theory
is linear: the handbook calls the assumption of a linear relationship
"not strictly true" and suggests subareas of at most 20 square miles.

Standard library and numpy.
"""
import json
import math

import numpy as np

from .grid import PrepError, read_asc

# Table 16-2 of the handbook: q/qp at t/Tp = 0, 0.1, ..., 5.0
DUH = (0.0, 0.03, 0.1, 0.19, 0.31, 0.47, 0.66, 0.82, 0.93, 0.99,
       1.0, 0.99, 0.93, 0.86, 0.78, 0.68, 0.56, 0.46, 0.39, 0.33,
       0.28, 0.2435, 0.207, 0.177, 0.147, 0.127, 0.107, 0.092, 0.077, 0.066,
       0.055, 0.0475, 0.04, 0.0345, 0.029, 0.025, 0.021, 0.018, 0.015, 0.013,
       0.011, 0.0098, 0.0086, 0.0074, 0.0062, 0.005, 0.004, 0.003, 0.002, 0.001,
       0.0)
DUH_STEP = 0.1
STANDARD_PRF = 484.0
UNIT_PEAK = 5280.0 ** 2 / (12.0 * 3600.0)   # 645.33 (ft3/s) h per (mi2 in)
PRF_RANGE = (100.0, 600.0)                  # the range the handbook tabulates (appendix 16B)
LAG_OF_TC = 0.6                             # lag L = 0.6 Tc (appendix 16A, from chapter 15)
STEP_OF_TC = 2.0 / 15.0                     # Tc + dD = 1.7 Tp, Tp = dD/2 + 0.6 Tc: Eq. 16A-13
MAX_STEP_OF_TP = 0.25                       # dD "no greater than 0.25 Tp" (appendix 16A)
MAX_PRODUCT = 1e10                          # blocks of rain times ordinates (a few seconds)
GAMMA_TAIL = 1e-6                           # the gamma curve is cut where it falls below this
MAX_VALUES = 1_000_000
NEH_MAX_AREA_KM2 = 20.0 * 2.589988110336    # 20 square miles


# --------------------------------------------------------------- unit hydrograph

def duh_ratio(x):
    """q/qp of the standard curve at t/Tp = x: Table 16-2, linear between its points."""
    x = np.asarray(x, float)
    return np.interp(x, np.arange(len(DUH)) * DUH_STEP, DUH, left=0.0, right=0.0)


def prf_of_m(m):
    """Peak rate factor of the gamma curve of exponent m (the area under
    e^m x^m e^(-m x) is e^m Gamma(m+1) / m^(m+1))."""
    return UNIT_PEAK * math.exp((m + 1.0) * math.log(m) - m - math.lgamma(m + 1.0))


def gamma_m(prf):
    """The exponent m of the gamma curve whose peak rate factor is prf."""
    lo, hi = 1e-3, 50.0             # prf_of_m rises with m: 0.6 at 1e-3, 1790 at 50
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if prf_of_m(mid) < prf:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def gamma_ratio(x, m):
    """q/qp of the gamma curve (Eq. 16-1) at t/Tp = x."""
    x = np.asarray(x, float)
    out = np.zeros(x.shape)
    pos = x > 0.0
    out[pos] = np.exp(m * (1.0 + np.log(x[pos]) - x[pos]))
    return out


def unit_hydrograph(area, tc, step, prf=None, normalize=True):
    """Ordinates of the unit hydrograph of a block of `step` s at 0, step,
    2 step, ... (m3/s per m of rain excess), for an area in m2 and a time of
    concentration in s. Returns (ordinates, Tp in s, the factor of point 4
    of the module text); normalize=False leaves the ordinates unscaled and
    returns the factor that would scale them."""
    tp = 0.5 * step + LAG_OF_TC * tc
    if step > MAX_STEP_OF_TP * tp * (1.0 + 1e-12):
        raise PrepError(f"step {step:g} s is above {MAX_STEP_OF_TP:g} Tp = "
                        f"{MAX_STEP_OF_TP * tp:g} s (Tp = step/2 + {LAG_OF_TC:g} Tc); the "
                        f"largest step for this Tc is {tc * 0.3 / 1.75:g} s")
    if prf is None:
        count = 5.0 * tp / step
        if not count <= MAX_VALUES:
            raise PrepError(f"a block of {step:g} s gives over {MAX_VALUES} ordinates of the "
                            f"unit hydrograph")
        n = int(math.ceil(count - 1e-9))
        r = duh_ratio(np.arange(n + 1) * (step / tp))
        peak_factor = STANDARD_PRF
    else:
        m = gamma_m(prf)
        # past the peak the curve falls below GAMMA_TAIL where x - ln x - 1 > -ln(tail) / m
        need = -math.log(GAMMA_TAIL) / m
        x_end = 2.0
        while x_end - math.log(x_end) - 1.0 <= need:
            x_end *= 1.5
        count = x_end * tp / step
        if not count <= MAX_VALUES:
            raise PrepError(f"a block of {step:g} s gives over {MAX_VALUES} ordinates of the "
                            f"unit hydrograph")
        n = int(math.ceil(count))
        r = gamma_ratio(np.arange(n + 1) * (step / tp), m)
        r[-1] = 0.0
        peak_factor = prf
    u = (peak_factor / UNIT_PEAK) * area / tp * r
    factor = area / (math.fsum(u) * step)
    if normalize:
        u = u * factor
    return u, tp, factor


def convolve(excess, u):
    """The inflow at 0, step, 2 step, ... from the rain excess of each block
    (m) and the ordinates of unit_hydrograph: block i starts at i step, and
    its ordinate k is at (i + k) step."""
    excess = np.asarray(excess, float)
    if excess.size == 0 or not excess.any():
        return np.zeros(1)
    if float(excess.size) * len(u) > MAX_PRODUCT:
        raise PrepError(f"{excess.size} blocks of rain times {len(u)} ordinates of the unit "
                        f"hydrograph is over {MAX_PRODUCT:g}")
    return np.convolve(excess, u)


# ------------------------------------------------------------------------ losses

def cn_excess(rain, cn, ia_ratio=0.2):
    """Rain excess of each block (mm) by the runoff curve number on the
    accumulated rain (mm): S = 25400 / CN - 254, Q = (P - Ia)^2 / (P - Ia + S)
    with Ia = ia_ratio S, 0 while P <= Ia."""
    p = np.cumsum(np.asarray(rain, float))
    s = 25400.0 / cn - 254.0
    ia = ia_ratio * s
    q = np.zeros(p.shape)
    wet = p > ia
    q[wet] = (p[wet] - ia) ** 2 / (p[wet] - ia + s)
    return np.diff(q, prepend=0.0)


def _ponded(f1, m, k_tau):
    """F2 with F2 - F1 - M ln((F2 + M) / (F1 + M)) = K tau: Green-Ampt under
    ponding for a time tau from an infiltrated depth F1."""
    if k_tau <= 0.0:
        return f1
    if m <= 0.0:
        return f1 + k_tau

    def g(f2):
        return f2 - f1 - m * math.log((f2 + m) / (f1 + m)) - k_tau

    lo = f1 + k_tau                 # g(lo) <= 0: the log term only adds infiltration
    hi = lo + m + math.sqrt(2.0 * m * k_tau) + k_tau
    for _ in range(2000):           # ends also where M and K tau are below the rounding of F
        if g(hi) >= 0.0:
            break
        hi = f1 + 2.0 * (hi - f1)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) < 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-15 * hi:
            break
    return 0.5 * (lo + hi)


def green_ampt_excess(rain, hours, k, suction, deficit):
    """Rain excess of each block (mm) by Green-Ampt: capacity
    K (1 + M / F), M = suction (mm) times deficit, F the depth infiltrated
    (mm), K in mm/h. The rain of a block (mm) falls at a constant rate over
    its `hours`; water above the capacity runs off at once (none is stored
    on the ground), and F does not recover in dry blocks."""
    m = suction * deficit
    f = 0.0
    out = []
    for depth in np.asarray(rain, float):
        rate = depth / hours
        if rate <= k:
            f += depth              # the soil takes all of it
            out.append(0.0)
            continue
        f_pond = k * m / (rate - k)     # the capacity falls to the rain rate at this F
        if f >= f_pond:
            dry_time = 0.0
        else:
            dry_time = (f_pond - f) / rate
        if dry_time >= hours:
            f += depth
            out.append(0.0)
            continue
        f_start = max(f, f_pond)
        f_end = _ponded(f_start, m, k * (hours - dry_time))
        f_end = min(f_end, f + depth)
        out.append(max(depth - (f_end - f), 0.0))
        f = f_end
    return np.array(out)


# -------------------------------------------------------------------------- rain

def block_depths(times, rates, step):
    """Rain depth (mm) of each block of `step` s from t = 0 for a rate
    (mm/h) held from each time (s) to the next; the first rate holds from 0
    when its time is later (as FLUME reads a hyetograph), and the last rate
    must be 0. The blocks reach the end of the last rate above 0."""
    times = np.asarray(times, float)
    rates = np.asarray(rates, float)
    if rates[-1] != 0.0:
        raise PrepError("the rain does not end: the last rate must be 0")
    if not rates.any():
        return np.zeros(0)
    # the rain ends at the time after its last rate above 0
    t_end = float(times[int(np.nonzero(rates)[0][-1]) + 1])
    if t_end <= 0.0:
        return np.zeros(0)
    count = t_end / step
    if not count <= MAX_VALUES:
        raise PrepError(f"a block of {step:g} s gives over {MAX_VALUES} blocks of rain to "
                        f"{t_end:g} s")
    n = int(math.ceil(count - 1e-12))
    # accumulated depth at the times, from 0
    t, r = times, rates
    if times[0] > 0.0:
        t = np.concatenate(([0.0], times))
        r = np.concatenate(([rates[0]], rates))
    acc = np.concatenate(([0.0], np.cumsum(r[:-1] * np.diff(t) / 3600.0)))
    edges = np.arange(n + 1) * step
    edges[-1] = max(edges[-1], t_end)
    return np.diff(np.interp(edges, t, acc))


def read_hyetograph(path):
    """Times (s) and rates (mm/h) of a hyetograph file of FLUME."""
    times, rates = [], []
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--hyetograph {path}: {e}")
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        try:
            if len(words) != 2:
                raise ValueError
            t, r = float(words[0]), float(words[1])
        except ValueError:
            raise PrepError(f"--hyetograph {path} line {n}: give a time (s) and a rate (mm/h)")
        if not (math.isfinite(t) and math.isfinite(r)) or r < 0.0:
            raise PrepError(f"--hyetograph {path} line {n}: the time must be finite and the "
                            f"rate finite and at least 0")
        if times and t <= times[-1]:
            raise PrepError(f"--hyetograph {path} line {n}: the times must increase")
        times.append(t)
        rates.append(r)
    if not times:
        raise PrepError(f"--hyetograph {path}: no line of a time and a rate")
    return times, rates


def read_rain_index(folder):
    """The gridded rain written by prepare_rain.py into `folder`: the times
    (s) and the grid files of rain/index.txt, and the crs and start of
    rain.txt."""
    index = folder / "rain" / "index.txt"
    facts = folder / "rain.txt"
    try:
        lines = index.read_text().splitlines()
        report = facts.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--rain {folder}: {e} (the out directory of prepare_rain.py)")
    times, files = [], []
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        try:
            if len(words) != 2:
                raise ValueError
            t = float(words[0])
        except ValueError:
            raise PrepError(f"{index} line {n}: give a time (s) and a grid file")
        if not math.isfinite(t) or (times and t <= times[-1]):
            raise PrepError(f"{index} line {n}: the times must be finite and increase")
        times.append(t)
        files.append(index.parent / words[1])
    if len(times) < 2:
        raise PrepError(f"{index}: fewer than two grids")
    found = dict(line.split(None, 1) for line in report if len(line.split(None, 1)) == 2)
    for key in ("crs", "start"):
        if key not in found:
            raise PrepError(f"{facts}: no line '{key}'")
    return times, files, found["crs"].strip(), found["start"].strip()


# ----------------------------------------------------------------------- polygons

def read_rings(path):
    """The rings of the polygons of a GeoJSON file, as (array of x y, sign),
    and the number of features left out. Sign +1 for an outer ring and -1
    for a hole. A Polygon or MultiPolygon, a Feature of one, or a
    FeatureCollection; in a FeatureCollection a feature of another kind
    (the outlet point that USGS StreamStats puts beside the basin) is left
    out and counted. The areas of all polygons are summed: they must not
    overlap."""
    try:
        doc = json.loads(path.read_text(encoding="utf-8-sig"))
    except OSError as e:
        raise PrepError(f"basin={path}: {e}")
    except ValueError as e:
        raise PrepError(f"basin={path}: not a GeoJSON file ({e})")
    geoms, skipped = [], [0]

    def take(g, depth=0):
        if not isinstance(g, dict):
            raise PrepError(f"basin={path}: not a GeoJSON object")
        kind = g.get("type")
        if kind == "FeatureCollection" and depth == 0:
            for f in g.get("features") or []:
                take(f, 1)
        elif kind == "Feature" and depth <= 1:
            inner = g.get("geometry")
            if depth == 1 and not (isinstance(inner, dict)
                                   and inner.get("type") in ("Polygon", "MultiPolygon")):
                skipped[0] += 1
            else:
                take(inner, 2)
        elif kind in ("Polygon", "MultiPolygon"):
            coords = g.get("coordinates")
            if not isinstance(coords, list):
                raise PrepError(f"basin={path}: a {kind} with no list of coordinates")
            if kind == "Polygon":
                geoms.append(coords)
            else:
                geoms.extend(coords)
        else:
            raise PrepError(f"basin={path}: '{kind}' is not a Polygon or MultiPolygon")

    take(doc)
    rings = []
    for poly in geoms:
        if not poly or not isinstance(poly, list):
            raise PrepError(f"basin={path}: a polygon with no ring")
        for k, ring in enumerate(poly):
            try:
                a = np.array([[float(p[0]), float(p[1])] for p in ring])
            except (TypeError, ValueError, IndexError, KeyError):
                raise PrepError(f"basin={path}: a ring whose points are not numbers")
            if len(a) >= 2 and (a[0] == a[-1]).all():
                a = a[:-1]
            if len(a) < 3 or not np.isfinite(a).all():
                raise PrepError(f"basin={path}: a ring needs 3 finite points or more")
            rings.append((a, 1.0 if k == 0 else -1.0))
    if not rings:
        raise PrepError(f"basin={path}: no polygon in the file")
    return rings, skipped[0]


def ring_area(a):
    """Signed area of a ring (shoelace), about its first point."""
    x = a[:, 0] - a[0, 0]
    y = a[:, 1] - a[0, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _clip(points, axis, bound, keep_above):
    """Sutherland-Hodgman: the part of a ring on one side of a line
    x = bound (axis 0) or y = bound (axis 1)."""
    out = []
    n = len(points)
    for i in range(n):
        p, q = points[i], points[(i + 1) % n]
        pin = (p[axis] >= bound) if keep_above else (p[axis] <= bound)
        qin = (q[axis] >= bound) if keep_above else (q[axis] <= bound)
        if pin != qin:
            t = (bound - p[axis]) / (q[axis] - p[axis])
            cut = [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]
            cut[axis] = bound
            if pin:
                out.append(cut)
            else:
                out.append(cut)
                out.append(q)
        elif qin:
            out.append(q)
    return out


def _area(points):
    s = 0.0
    x0, y0 = points[0]
    for i in range(1, len(points) - 1):
        s += ((points[i][0] - x0) * (points[i + 1][1] - y0)
              - (points[i + 1][0] - x0) * (points[i][1] - y0))
    return 0.5 * s


def cell_areas(rings, head):
    """Area of the polygons inside each cell of an ESRI ASCII grid of header
    `head` (rows north first), and the area of the polygons. Exact for
    straight edges: each ring is cut to the rows, then to the cells."""
    nx, ny = int(head["ncols"]), int(head["nrows"])
    x0, y0, cell = head["xllcorner"], head["yllcorner"], head["cellsize"]
    w = np.zeros((ny, nx))
    total = 0.0
    for a, sign in rings:
        full = ring_area(a)
        if full == 0.0:
            raise PrepError("a ring of the basin has no area")
        total += sign * abs(full)
        orient = sign * (1.0 if full > 0.0 else -1.0)
        pts = a.tolist()
        j0 = max(int(math.floor((a[:, 1].min() - y0) / cell)), 0)
        j1 = min(int(math.floor((a[:, 1].max() - y0) / cell)), ny - 1)
        for j in range(j0, j1 + 1):
            row = _clip(pts, 1, y0 + j * cell, True)
            if len(row) >= 3:
                row = _clip(row, 1, y0 + (j + 1) * cell, False)
            if len(row) < 3:
                continue
            xs = [p[0] for p in row]
            i0 = max(int(math.floor((min(xs) - x0) / cell)), 0)
            i1 = min(int(math.floor((max(xs) - x0) / cell)), nx - 1)
            for i in range(i0, i1 + 1):
                piece = _clip(row, 0, x0 + i * cell, True)
                if len(piece) >= 3:
                    piece = _clip(piece, 0, x0 + (i + 1) * cell, False)
                if len(piece) >= 3:
                    w[ny - 1 - j, i] += orient * _area(piece)
    return w, total


def _grid(path):
    """read_asc, with a message for a file that is missing or is not a grid
    of prepare_rain.py."""
    try:
        head, a = read_asc(path)
        for key in ("ncols", "nrows", "xllcorner", "yllcorner", "cellsize"):
            head[key]
    except (OSError, ValueError, KeyError) as e:
        raise PrepError(f"--rain: {path} is not a rain grid of prepare_rain.py ({e!r})")
    return head, a


def basin_rain(rings, times, files, what):
    """Mean rain rate (mm/h) of the polygons at each time of a gridded rain,
    weighted by the area of each rain cell inside them. Returns the rates,
    the area (m2) and the number of rain cells touched."""
    head, first = _grid(files[0])
    w, area = cell_areas(rings, head)
    if not area > 0.0:
        raise PrepError(f"{what}: the holes of the basin are as large as its outer rings")
    inside = float(w.sum())
    if abs(inside - area) > 1e-9 * area:
        lo = np.min([a.min(axis=0) for a, _ in rings], axis=0)
        hi = np.max([a.max(axis=0) for a, _ in rings], axis=0)
        raise PrepError(f"{what}: {100.0 * (1.0 - inside / area):.3g} % of the basin is outside "
                        f"the rain grid of {files[0].parent} (is the polygon on the coordinate "
                        f"system of the rain? see --basin-crs); the basin spans x {lo[0]:.10g} "
                        f"to {hi[0]:.10g} and y {lo[1]:.10g} to {hi[1]:.10g} on that system: "
                        f"write the rain on a grid that holds it")
    used = w != 0.0
    rates = []
    for k, f in enumerate(files):
        h, a = (head, first) if k == 0 else _grid(f)
        if h != head:
            raise PrepError(f"{f}: not on the grid of {files[0].name}")
        if not np.isfinite(a[used]).all() or (a[used] < 0.0).any():
            raise PrepError(f"{f}: a rate under the basin is not finite or is below 0")
        rates.append(float((a[used] * w[used]).sum() / inside))
    return rates, area, int(used.sum())
