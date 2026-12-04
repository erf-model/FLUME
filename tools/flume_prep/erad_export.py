"""FLUME results as the flood input of ERAD (NLR-Distribution-Suite/erad).

ERAD's flood hazard (erad.models.hazard.FloodModel) is a list of areas per
time; each area (FloodModelArea) is a polygon in longitude and latitude
with one absolute water elevation and one water speed. For an asset inside
an area ERAD takes the flood depth as that water elevation less the
asset's ground elevation (from its own elevation service) and height.

Here each area is one FLUME cell: the cell of a gauge (gauge_<name>.txt of
the run) or the cell that holds an asset of a list (sampled from
plotfiles). The water elevation is the cell's surface elevation and the
speed its sqrt(u^2 + v^2). A cell that is not wet (depth at or below the
wet depth) at a time is left out of that time, so ERAD sees no flood there.
Assets in one cell share one area. Every check that fails raises PrepError
with a message that names the option or the file.
"""
import csv
import datetime as dt
import json
import math
import re
from dataclasses import dataclass, field

import numpy as np

from . import plotfile
from .grid import PrepError

F32 = np.finfo(np.float32).eps


def f32(v):
    """v rounded to single precision, as a FLUME built so holds it."""
    return float(np.float32(v))


HEAD = re.compile(r"# FLUME gauge (\w+) at x = (\S+) m, y = (\S+) m, cell \((\d+), (\d+)\)")
COLUMNS = "# step time depth surface_elevation velocity_x velocity_y"


@dataclass
class Cell:
    """The record of one cell: the assets in it and its values at each time."""
    i: int
    j: int
    names: list
    points: list                    # (lon, lat) of each asset, as ERAD will test it
    t: np.ndarray = field(default=None)
    depth: np.ndarray = field(default=None)
    surface: np.ndarray = field(default=None)
    speed: np.ndarray = field(default=None)


def _index(x, lo, hi, n, eps=np.finfo(np.float64).eps):
    """FLUME's gauge_cell (Source/FLUME_Gauges.cpp): a point within 4
    epsilons of the build (of the largest coordinate, at most 1e-3 of a
    cell) of a face is on it and reads the cell above; the high edge reads
    the last cell."""
    f = (x - lo) / (hi - lo) * n
    big = max(abs(x), abs(lo), abs(hi))
    tol = min(4.0 * float(eps) * big / (hi - lo) * n, 1e-3)
    r = round(f)
    c = int(r) if abs(f - r) <= tol else int(math.floor(f))
    return min(max(c, 0), n - 1)


def cell_of(grid, x, y):
    """(i, j) of the cell that holds (x, y), as FLUME's gauges choose it;
    None outside the domain."""
    if not (grid.x0 <= x <= grid.x1 and grid.y0 <= y <= grid.y1):
        return None
    return _index(x, grid.x0, grid.x1, grid.nx), _index(y, grid.y0, grid.y1, grid.ny)


def read_gauge(path, grid):
    """A gauge file as a Cell; its point must lie in its cell on `grid`."""
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"{path}: {e}")
    m = HEAD.fullmatch(lines[0]) if lines else None
    if not m or len(lines) < 2 or not lines[1].startswith(COLUMNS):
        raise PrepError(f"{path}: not a FLUME gauge file (no '# FLUME gauge' and "
                        f"'{COLUMNS}' lines)")
    name, x, y, i, j = m.group(1), float(m.group(2)), float(m.group(3)), int(m.group(4)), \
        int(m.group(5))
    # FLUME's own rule on the grid as a double-precision build holds it, or
    # as a single-precision one does (corners rounded to float32)
    double = (_index(x, grid.x0, grid.x1, grid.nx), _index(y, grid.y0, grid.y1, grid.ny))
    single = (_index(x, f32(grid.x0), f32(grid.x1), grid.nx, F32),
              _index(y, f32(grid.y0), f32(grid.y1), grid.ny, F32))
    if (i, j) not in (double, single):
        raise PrepError(f"{path}: the gauge at x = {x!r} m, y = {y!r} m, cell ({i}, {j}) is not "
                        f"in that cell of the grid of --lower, --cells and --cell")
    rows = []
    last = max((n for n, s in enumerate(lines, 1) if s.split()), default=0)
    for n, s in enumerate(lines[2:], 3):
        w = s.split()
        if not w:
            continue
        try:
            v = [float(c) for c in w[1:6]]
        except ValueError:
            v = []
        if len(v) != 5 or not all(math.isfinite(c) for c in v):
            cut = " (the last line is cut short: a run stopped while writing it?)" \
                if n == last else ""
            raise PrepError(f"{path} line {n}: needs finite time, depth, surface_elevation, "
                            f"velocity_x and velocity_y{cut}")
        if rows and v[0] <= rows[-1][0]:
            raise PrepError(f"{path} line {n}: time {v[0]!r} s is not after {rows[-1][0]!r} s")
        rows.append(v)
    if not rows:
        raise PrepError(f"{path}: no values")
    a = np.array(rows)
    from pyproj import Transformer
    lonlat = Transformer.from_crs(grid.crs, "EPSG:4326", always_xy=True).transform(x, y)
    return Cell(i, j, [name], [lonlat], t=a[:, 0], depth=a[:, 1], surface=a[:, 2],
                speed=np.hypot(a[:, 3], a[:, 4]))


def read_assets(path, grid):
    """name, lon, lat of each asset (CSV with a header) and its point on `grid`."""
    from pyproj import Transformer
    try:
        with open(path, newline="", encoding="utf-8-sig") as f:  # a BOM from Excel
            reader = csv.DictReader(f)
            rows = list(reader)
            head = reader.fieldnames or []
    except (OSError, csv.Error, UnicodeDecodeError) as e:
        raise PrepError(f"--assets {path}: {e}")
    if not rows or not {"name", "lon", "lat"} <= set(head):
        raise PrepError(f"--assets {path}: needs a header with name, lon and lat and one row "
                        f"per asset")
    to_run = Transformer.from_crs("EPSG:4326", grid.crs, always_xy=True)
    out, seen = [], set()
    for n, r in enumerate(rows, 2):
        name = (r["name"] or "").strip()
        if not name or name in seen:
            raise PrepError(f"--assets {path} line {n}: the name '{name}' is empty or twice")
        seen.add(name)
        try:
            lon, lat = float(r["lon"]), float(r["lat"])
        except (TypeError, ValueError):
            raise PrepError(f"--assets {path} line {n}: lon and lat must be numbers")
        if not (-180.0 <= lon <= 180.0 and -90.0 <= lat <= 90.0):
            raise PrepError(f"--assets {path} line {n}: lon {lon!r}, lat {lat!r} out of range")
        x, y = to_run.transform(lon, lat)
        if cell_of(grid, x, y) is None:
            raise PrepError(f"--assets {path} line {n}: {name} at x = {x:.3f} m, "
                            f"y = {y:.3f} m is outside the domain")
        out.append((name, x, y, lon, lat))
    return out


def check_plotfile_grid(path, head, grid):
    nj, ni = head["shape"]
    lo, hi = head["prob_lo"], head["prob_hi"]
    tol = 1e-9 * max(grid.x1 - grid.x0, grid.y1 - grid.y0)

    def off(r):
        return max(abs(lo[0] - r(grid.x0)), abs(lo[1] - r(grid.y0)),
                   abs(hi[0] - r(grid.x1)), abs(hi[1] - r(grid.y1)))
    # a single-precision build holds its corners rounded to float32
    if (ni, nj) != (grid.nx, grid.ny) or min(off(float), off(f32)) > tol:
        raise PrepError(f"--plotfiles {path}: {ni} x {nj} cells from {lo[:2]} to {hi[:2]}, "
                        f"not the grid of --lower, --cells and --cell")


def sample_plotfiles(paths, assets, grid, wet_depth):
    """One Cell per cell that holds an asset, with its values in each plotfile."""
    cells = {}
    for name, x, y, lon, lat in assets:
        ij = cell_of(grid, x, y)
        c = cells.setdefault(ij, Cell(ij[0], ij[1], [], []))
        c.names.append(name)
        c.points.append((lon, lat))
    t, rows = [], []
    for p in paths:
        head, f = plotfile.read(p)
        check_plotfile_grid(p, head, grid)
        for v in ("depth", "surface_elevation", "discharge_x", "discharge_y"):
            if v not in f:
                raise PrepError(f"--plotfiles {p}: no {v}")
        if t and head["time"] <= t[-1]:
            raise PrepError(f"--plotfiles {p}: time {head['time']!r} s is not after "
                            f"{t[-1]!r} s of the plotfile before it")
        t.append(head["time"])
        r = []
        for (i, j) in cells:
            v = [float(f[k][j, i]) for k in ("depth", "surface_elevation", "discharge_x",
                                              "discharge_y")]
            if not all(math.isfinite(a) for a in v):
                raise PrepError(f"--plotfiles {p}: cell ({i}, {j}) holds a value that is not "
                                f"finite (depth, surface_elevation, discharge_x, discharge_y "
                                f"= {v})")
            h = v[0]
            r.append((h, v[1], math.hypot(v[2], v[3]) / h if h > wet_depth else 0.0))
        rows.append(r)
    a = np.array(rows).reshape(len(paths), len(cells), 3)
    for k, c in enumerate(cells.values()):
        c.t = np.array(t)
        c.depth, c.surface, c.speed = a[:, k, 0], a[:, k, 1], a[:, k, 2]
    return list(cells.values())


def merge_gauges(gauges):
    """Gauges in one cell become one Cell; every gauge must share the times."""
    cells = {}
    for g in gauges:
        if not np.array_equal(g.t, gauges[0].t):
            raise PrepError(f"gauge {g.names[0]}: its times are not those of gauge "
                            f"{gauges[0].names[0]} (files of one run share their times; a "
                            f"gauge added or dropped on a restart leaves a file of other "
                            f"times: name the gauges with --gauges)")
        c = cells.get((g.i, g.j))
        if c is None:
            cells[(g.i, g.j)] = g
        else:
            c.names += g.names
            c.points += g.points
    return list(cells.values())


def polygon(grid, c, to_lonlat):
    """The cell's corners in lon, lat, counter-clockwise, the first repeated."""
    x0, y0 = grid.x0 + c.i * grid.cell, grid.y0 + c.j * grid.cell
    xs = [x0, x0 + grid.cell, x0 + grid.cell, x0, x0]
    ys = [y0, y0, y0 + grid.cell, y0 + grid.cell, y0]
    lon, lat = to_lonlat.transform(xs, ys)
    return [[float(a), float(b)] for a, b in zip(lon, lat)]


def areas(cells, grid, start, wet_depth, peak):
    """The flood models: [(timestamp, time in s, [area dict, ...]), ...].

    peak: one model at the last time, each cell at the largest surface and
    the largest speed of its wet times (not always at the same time);
    otherwise one model per time.
    """
    from pyproj import Transformer
    from shapely.geometry import Point, Polygon
    to_lonlat = Transformer.from_crs(grid.crs, "EPSG:4326", always_xy=True)
    rings, on_edge = {}, []
    for c in cells:
        ring = polygon(grid, c, to_lonlat)
        rings[(c.i, c.j)] = ring
        poly = Polygon(ring)
        for name, (lon, lat) in zip(c.names, c.points):
            if not poly.contains(Point(lon, lat)):
                on_edge.append(name)
    t = cells[0].t
    # ERAD's engine stores timestamps without a zone: an aware start is
    # written in UTC without its offset
    if start.tzinfo is not None:
        start = start.astimezone(dt.timezone.utc).replace(tzinfo=None)
    stamp = lambda s: (start + dt.timedelta(seconds=float(s))).isoformat()  # noqa: E731

    def area(c, k, z, u, extra=None):
        d = {"assets": list(c.names), "cell": [c.i, c.j], "polygon": rings[(c.i, c.j)],
             "water_elevation_m": float(z), "water_velocity_mps": float(u),
             "depth_m": float(c.depth[k]), "bed_m": float(c.surface[k] - c.depth[k])}
        d.update(extra or {})
        return d

    models = []
    if peak:
        out = []
        for c in cells:
            wet = c.depth > wet_depth
            if not wet.any():
                continue
            k = int(np.flatnonzero(wet)[np.argmax(c.surface[wet])])
            ku = int(np.flatnonzero(wet)[np.argmax(c.speed[wet])])
            out.append(area(c, k, c.surface[k], c.speed[ku],
                            {"time_of_max_surface_s": float(c.t[k]),
                             "time_of_max_speed_s": float(c.t[ku])}))
        models.append((stamp(t[-1]), float(t[-1]), out))
    else:
        for k, s in enumerate(t):
            models.append((stamp(s), float(s),
                           [area(c, k, c.surface[k], c.speed[k]) for c in cells
                            if c.depth[k] > wet_depth]))
    return models, on_edge


def geojson(models, meta):
    """A GeoJSON FeatureCollection: one Feature per area and time."""
    feats = []
    for stamp, s, ars in models:
        for a in ars:
            props = {"timestamp": stamp, "time_s": s}
            props.update({k: v for k, v in a.items() if k != "polygon"})
            feats.append({"type": "Feature", "properties": props,
                          "geometry": {"type": "Polygon", "coordinates": [a["polygon"]]}})
    meta = dict(meta, timestamps=[m[0] for m in models])
    return {"type": "FeatureCollection", "flume_erad": meta, "features": feats}


def write_json(path, obj, what="--out"):
    tmp = path.with_name(path.name + ".part")
    try:
        tmp.write_text(json.dumps(obj, indent=1, allow_nan=False) + "\n")
        tmp.replace(path)
    except OSError as e:
        if tmp.is_file():
            tmp.unlink()
        raise PrepError(f"{what} {path}: {e}")


def hazard_system(models, label):
    """ERAD's HazardSystem holding one FloodModel per time (needs erad)."""
    try:
        from gdm.quantities import Distance
        from shapely.geometry import Polygon
        from erad.models.hazard import FloodModel, FloodModelArea
        from erad.quantities import Speed
        from erad.systems import HazardSystem
    except ImportError as e:
        raise PrepError(f"--hazard-system needs ERAD (pip install NREL-erad; Python 3.10 or "
                        f"later): {e}")
    system = HazardSystem(auto_add_composed_components=True)
    for stamp, s, ars in models:
        system.add_component(FloodModel(
            name=f"{label} t={s!r}", timestamp=dt.datetime.fromisoformat(stamp),
            affected_areas=[FloodModelArea(
                name=f"{label} t={s!r} cell {a['cell'][0]} {a['cell'][1]}",
                affected_area=Polygon(a["polygon"]),
                water_velocity=Speed(a["water_velocity_mps"], "meter/second"),
                water_elevation=Distance(a["water_elevation_m"], "meter")) for a in ars]))
    return system
