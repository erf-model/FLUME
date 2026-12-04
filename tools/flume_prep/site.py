"""The domain of a FLUME run around a site, and where rivers cross its edge.

A site is a point or a footprint (a substation, say). The domain is the
site's bounding box grown by a margin and snapped outward to whole cells.
The river network is a set of reaches, each a line with an id and the id of
the reach downstream of it, as in the streams files of the GEOGLOWS
Hydrological Model Version 2 (columns LINKNO and DSLINKNO). The direction of
flow along a reach comes from those links, not from the order of the line's
vertices, which the GEOGLOWS documents do not state. Walking each reach
downstream, a passage from outside the domain to inside is an inflow
crossing and one from inside to outside an outflow crossing.

Every check that fails raises PrepError with a message that names the
option or the file.
"""
import math
from dataclasses import dataclass, field

from .grid import Grid, PrepError

SIDES = ("xlo", "xhi", "ylo", "yhi")
SCREEN_BLOCK = 200000     # raster cells tested at a time in screen()


def _num(v):
    """A coordinate for a message: no exponent for a UTM northing."""
    return format(v, ".10g")


def _whole(q, tol, up):
    """q moved to the next whole number (up or down), unless it is within
    tol of one: round-off must not add a cell."""
    r = round(q)
    if abs(q - r) <= tol:
        return r
    return math.ceil(q) if up else math.floor(q)


def domain(crs, bounds, margin, cell):
    """The Grid that holds bounds = (minx, miny, maxx, maxy) with at least
    `margin` on every side, its corners on whole multiples of the cell. A
    side that falls on a cell line within round-off (8 units in the last
    place of the coordinate) stays on it."""
    minx, miny, maxx, maxy = bounds
    tol = 8.0 * math.ulp(max(abs(v) for v in bounds) + margin) / cell
    i0 = _whole((minx - margin) / cell, tol, up=False)
    j0 = _whole((miny - margin) / cell, tol, up=False)
    x0, y0 = i0 * cell, j0 * cell
    nx = _whole((maxx + margin - x0) / cell, tol, up=True)
    ny = _whole((maxy + margin - y0) / cell, tol, up=True)
    return Grid(crs, x0, y0, int(nx), int(ny), cell)


@dataclass
class Reach:
    """A reach: its id, the id downstream, a shapely LineString on the
    run's coordinate system, and its stream order (None without)."""
    id: int
    down: int
    line: object
    order: object = None


@dataclass
class Crossing:
    """A reach crossing the domain edge: kind 'inflow' or 'outflow', the
    point, the side and the distance along that side's axis (x for ylo and
    yhi, y for xlo and xhi)."""
    kind: str
    reach: int
    x: float
    y: float
    side: str
    along: float
    order: object = None
    name: str = ""
    notes: list = field(default_factory=list)


def _links(reaches):
    """({id: Reach}, {id: [ids of the reaches that drain into it]})."""
    by_id = {r.id: r for r in reaches}
    ups = {}
    for r in reaches:
        if r.down != r.id:                       # a reach linked to itself has no downstream
            ups.setdefault(r.down, []).append(r.id)
    return by_id, ups


def _orient(r, by_id, ups, snap):
    """The line of reach r running downstream, or None if no neighbour in
    the file tells its direction. The downstream end is the end within
    `snap` of its downstream reach; without that reach in the file, the end
    away from the reaches that drain into it."""
    from shapely.geometry import LineString, Point
    seen, k = {r.id}, r
    while k.down in by_id and k.down != k.id:    # the links below r must end
        k = by_id[k.down]
        if k.id in seen:
            raise PrepError(f"--rivers: the downstream links from reach {r.id} come back to "
                            f"reach {k.id}: a loop")
        seen.add(k.id)
    a, b = Point(r.line.coords[0]), Point(r.line.coords[-1])
    if r.down in by_id and r.down != r.id:
        other = by_id[r.down].line
        da, db = a.distance(other), b.distance(other)
        if min(da, db) > snap:
            raise PrepError(f"--rivers: reach {r.id} does not touch its downstream reach "
                            f"{r.down} (nearest end {min(da, db):g} m away, --snap {snap:g})")
        if max(da, db) <= snap and abs(da - db) <= 1e-6:
            raise PrepError(f"--rivers: both ends of reach {r.id} touch its downstream "
                            f"reach {r.down}, so its flow direction is unknown")
        flip = da < db                           # the first vertex is the downstream end
    elif ups.get(r.id):
        da = min(a.distance(by_id[u].line) for u in ups[r.id])
        db = min(b.distance(by_id[u].line) for u in ups[r.id])
        if min(da, db) > snap:
            raise PrepError(f"--rivers: reach {r.id} does not touch the reaches that drain "
                            f"into it (nearest end {min(da, db):g} m away, --snap {snap:g})")
        if max(da, db) <= snap and abs(da - db) <= 1e-6:
            raise PrepError(f"--rivers: both ends of reach {r.id} touch the reaches that "
                            f"drain into it, so its flow direction is unknown")
        flip = db < da                           # the last vertex is the upstream end
    else:
        return None
    return LineString(r.line.coords[::-1]) if flip else r.line


def orient(reaches, snap):
    """{id: LineString running downstream, or None where no neighbour in
    the file tells the direction}, for every reach."""
    by_id, ups = _links(reaches)
    return {r.id: _orient(r, by_id, ups, snap) for r in reaches}


def side_of(grid, x, y):
    """The side of the domain nearest to (x, y), and the distance along it."""
    d = {"xlo": abs(x - grid.x0), "xhi": abs(x - grid.x1),
         "ylo": abs(y - grid.y0), "yhi": abs(y - grid.y1)}
    side = min(SIDES, key=lambda s: d[s])
    return side, (y if side[0] == "x" else x)


def crossings(grid, reaches, snap, min_order=None):
    """(crossings, notes): the inflow and outflow crossings of the domain
    edge, in the order of the reaches and, along a reach, downstream; and
    notes for the record. The flow directions come from every reach of the
    file; with min_order, reaches of a lower order give no crossing.

    Only reaches with a part inside the domain are examined, so a fault
    elsewhere in the file does not stop the run. A junction that lies on
    the edge is one point of the network: it is an inflow if the reach
    below it runs inside and a reach above it comes from outside, an
    outflow the other way round, and nothing if both run inside."""
    from shapely.geometry import LineString, Point, box
    dom = box(grid.x0, grid.y0, grid.x1, grid.y1)
    edge = dom.exterior
    by_id, ups = _links(reaches)
    kept = [r for r in reaches if min_order is None or r.order >= min_order]
    kept_ids = {r.id for r in kept}
    tol = 1e-9 * max(grid.x1 - grid.x0, grid.y1 - grid.y0)
    found, notes = [], []
    first, last = {}, {}          # id: (point, on the edge) of the piece at the reach's start, end
    slots = {}                    # id: where its crossings sit in `found`, to add the junction ones
    for r in kept:
        if not r.line.intersects(dom):
            continue
        inter = r.line.intersection(dom)
        pieces = [g for g in getattr(inter, "geoms", [inter])
                  if isinstance(g, LineString) and g.length > tol]
        if not pieces:
            continue                             # it only touches the edge
        if not r.line.is_simple:
            raise PrepError(f"--rivers: reach {r.id} crosses itself, so the order of its "
                            f"crossings of the domain edge is unknown")
        line = _orient(r, by_id, ups, snap)
        if line is None:
            if r.line.within(dom):
                continue                         # all inside: no crossing either way
            raise PrepError(f"--rivers: reach {r.id} crosses the domain edge but the file "
                            f"holds neither its downstream reach nor a reach that drains "
                            f"into it, so its flow direction is unknown")
        spans = []
        for g in pieces:
            s0, s1 = line.project(Point(g.coords[0])), line.project(Point(g.coords[-1]))
            p0, p1 = (g.coords[0], g.coords[-1]) if s0 <= s1 else (g.coords[-1], g.coords[0])
            spans.append((min(s0, s1), max(s0, s1), p0, p1))
        slots[r.id] = [len(found), len(found)]
        for s0, s1, p0, p1 in sorted(spans):
            if s0 <= tol:                        # the piece starts where the reach starts
                first[r.id] = (p0, edge.distance(Point(p0)) <= tol)
            else:
                found.append(_crossing(grid, "inflow", r, p0))
            if s1 >= line.length - tol:          # the piece ends where the reach ends
                last[r.id] = (p1, edge.distance(Point(p1)) <= tol)
            else:
                found.append(_crossing(grid, "outflow", r, p1))
        slots[r.id][1] = len(found)

    # the junctions: where a reach starts or ends inside the domain or on its edge
    add = []                                     # (index in found, crossing)
    for r in kept:
        if r.id in first:
            p, on_edge = first[r.id]
            above = [u for u in ups.get(r.id, []) if u in kept_ids]
            outside = [u for u in above if u not in last]
            if not on_edge:
                if outside:
                    raise PrepError(f"--rivers: reach {r.id} starts inside the domain and "
                                    f"reach {outside[0]}, which drains into it, ends outside: "
                                    f"the gap between them holds the domain edge; change "
                                    f"--margin by a cell")
            elif not above:
                notes.append(f"reach {r.id} starts on the domain edge and no reach drains "
                             f"into it: no inflow there")
            elif len(outside) == len(above):
                add.append((slots[r.id][0], _crossing(grid, "inflow", r, p)))
            else:                                # some come from outside, some from inside
                for u in outside:
                    add.append((slots[r.id][0], _crossing(grid, "inflow", by_id[u], p)))
                    notes.append(f"reach {u} joins reach {r.id} on the domain edge from "
                                 f"outside: its inflow carries the id of reach {u}")
        if r.id in last:
            p, on_edge = last[r.id]
            below = by_id.get(r.down) if r.down != r.id else None
            if below is not None and below.id not in kept_ids:
                below = None
            if below is None:
                if on_edge:
                    notes.append(f"reach {r.id} ends on the domain edge and its downstream "
                                 f"reach is not in the file: no outflow there")
            elif below.id not in first:
                if not on_edge:
                    raise PrepError(f"--rivers: reach {r.id} ends inside the domain and its "
                                    f"downstream reach {below.id} starts outside: the gap "
                                    f"between them holds the domain edge; change --margin by "
                                    f"a cell")
                if not any(c.kind == "outflow" and c.reach in ups[below.id]
                           and math.hypot(c.x - p[0], c.y - p[1]) <= tol for _, c in add):
                    add.append((slots[r.id][1], _crossing(grid, "outflow", r, p)))
    for i, c in sorted(add, key=lambda t: t[0], reverse=True):
        found.insert(i, c)

    count = {}
    for c in found:
        n = count[(c.kind, c.reach)] = count.get((c.kind, c.reach), 0) + 1
        c.name = f"{'in' if c.kind == 'inflow' else 'out'}_{c.reach}" + (f"_{n}" if n > 1 else "")
    left = set()
    for c in found:                              # along a reach, an inflow after an outflow
        if c.kind == "outflow":
            left.add(c.reach)
        elif c.reach in left:
            note = (f"reach {c.reach} leaves the domain and comes back: a larger --margin "
                    f"may hold its bend")
            if note not in notes:
                notes.append(note)
    return found, notes


def _crossing(grid, kind, r, p):
    side, along = side_of(grid, p[0], p[1])
    return Crossing(kind, r.id, float(p[0]), float(p[1]), side, float(along), r.order)


def inflow_line(grid, c, width):
    """The line FLUME adds the water of an inflow crossing along: parallel to
    the crossed side, half a cell inside it, centred on the crossing, `width`
    long, cut at half a cell from the side's ends. (x0, y0, x1, y1)."""
    h = 0.5 * grid.cell
    lo, hi = ((grid.y0, grid.y1) if c.side[0] == "x" else (grid.x0, grid.x1))
    a, b = max(c.along - 0.5 * width, lo + h), min(c.along + 0.5 * width, hi - h)
    if b - a < grid.cell * (1.0 - 1e-6):     # a line of one cell, less round-off, fits
        raise PrepError(f"inflow {c.name}: the crossing at ({_num(c.x)}, {_num(c.y)}) is within a cell "
                        f"of a corner of the domain, so no inflow line fits; change --margin")
    if c.side == "xlo":
        return (grid.x0 + h, a, grid.x0 + h, b)
    if c.side == "xhi":
        return (grid.x1 - h, a, grid.x1 - h, b)
    if c.side == "ylo":
        return (a, grid.y0 + h, b, grid.y0 + h)
    return (a, grid.y1 - h, b, grid.y1 - h)


def outflow_segments(grid, outs, width):
    """[(name, side, range or None)]: with width None one segment per side
    that a river leaves through, the whole side; else one per crossing,
    `width` wide and centred on it, cut at the side's ends and at least two
    cells wide, those that overlap on a side joined."""
    if width is None:
        sides = [s for s in SIDES if any(c.side == s for c in outs)]
        return [(f"out_{s}", s, None) for s in sides]
    segs = []
    for s in SIDES:
        lo, hi = ((grid.y0, grid.y1) if s[0] == "x" else (grid.x0, grid.x1))
        spans = sorted((max(c.along - 0.5 * width, lo), min(c.along + 0.5 * width, hi), c.name)
                       for c in outs if c.side == s)
        joined = []
        for a, b, name in spans:
            # ends on cell lines, outward, so that the cells are those under the span
            a = lo + math.floor((a - lo) / grid.cell + 1e-9) * grid.cell
            b = min(hi, lo + math.ceil((b - lo) / grid.cell - 1e-9) * grid.cell)
            if b - a < 1.5 * grid.cell:          # cut at a corner to one cell: FLUME needs two
                a, b = (a, a + 2.0 * grid.cell) if b < hi else (b - 2.0 * grid.cell, b)
            if joined and a <= joined[-1][1]:
                joined[-1][1] = max(joined[-1][1], b)
            else:
                joined.append([a, b, name])
        segs += [(name, s, (a, b)) for a, b, name in joined]
    return segs


def check_apart(grid, ins, lines, segs):
    """Stop if an inflow line lies in the boundary cells of an outflow
    segment, on its own side or round a corner: its water would leave at
    once."""
    for c, ln in zip(ins, lines):
        a, b = (ln[1], ln[3]) if c.side[0] == "x" else (ln[0], ln[2])
        lo, hi = ((grid.y0, grid.y1) if c.side[0] == "x" else (grid.x0, grid.x1))
        for name, side, rng in segs:
            if side == c.side:
                if rng is None:
                    raise PrepError(f"inflow {c.name} enters through side {side}, which is all "
                                    f"outflow (segment {name}); give --outflow-width to bound "
                                    f"the outflow to the river")
                if a < rng[1] and rng[0] < b:
                    raise PrepError(f"inflow {c.name} ({_num(a)} to {_num(b)} m along side "
                                    f"{side}) overlaps outflow segment {name} ({_num(rng[0])} "
                                    f"to {_num(rng[1])} m); lower --outflow-width or "
                                    f"--inflow-width, or change --margin")
            elif side[0] != c.side[0]:
                # a side round the corner: the line is in its first row of cells if it
                # reaches within a cell of it, where that row belongs to the segment
                near = a < lo + grid.cell if side[1:] == "lo" else b > hi - grid.cell
                slo, shi = ((grid.y0, grid.y1) if side[0] == "x" else (grid.x0, grid.x1))
                at = slo if c.side[1:] == "lo" else shi      # the corner, along `side`
                covers = rng is None or (rng[0] <= at + 1e-9 if c.side[1:] == "lo"
                                         else rng[1] >= at - 1e-9)
                if near and covers:
                    raise PrepError(f"inflow {c.name} on side {c.side} reaches the corner "
                                    f"cells of outflow segment {name} on side {side}; change "
                                    f"--margin, or bound the outflow with --outflow-width")


def screen(path, geom_crs, geom, buffer, scale, min_depth):
    """The largest depth (m) of band 1 of the raster `path` over the site:
    every cell that the site geometry `geom` (on geom_crs), grown by
    `buffer`, touches. A cell of no-data holds no flood. Returns (wet,
    largest depth or None, cells read, cells of those with a value)."""
    import numpy as np
    import rasterio
    import shapely
    from pyproj import Transformer
    from shapely.ops import transform as shp_transform
    try:
        src = rasterio.open(path)
    except Exception as e:
        raise PrepError(f"--screen-depth {path}: {e}")
    with src:
        if src.crs is None:
            raise PrepError(f"--screen-depth {path}: the raster has no coordinate system")
        if src.count != 1:
            raise PrepError(f"--screen-depth {path}: the raster has {src.count} bands; give "
                            f"one with the depth alone")
        area = geom.buffer(buffer) if buffer > 0 else geom
        fwd = Transformer.from_crs(geom_crs, src.crs, always_xy=True).transform
        there = shp_transform(fwd, area if not area.is_empty else geom)
        minx, miny, maxx, maxy = there.bounds
        # the site's box in columns and rows, whichever way the raster's axes run
        inv = ~src.transform
        cr = [inv * xy for xy in ((minx, miny), (minx, maxy), (maxx, miny), (maxx, maxy))]
        cols, rows = [k[0] for k in cr], [k[1] for k in cr]
        if not (all(math.isfinite(v) for v in cols + rows) and min(cols) >= 0.0
                and max(cols) <= src.width and min(rows) >= 0.0 and max(rows) <= src.height):
            raise PrepError(f"--screen-depth {path}: the site with its buffer is not all "
                            f"inside the raster, so the screen cannot tell")
        # whole cells, outward and one more: rounding to the nearest would cut cells at the rim
        c0, r0 = max(math.floor(min(cols)) - 1, 0), max(math.floor(min(rows)) - 1, 0)
        c1 = min(math.ceil(max(cols)) + 1, src.width)
        r1 = min(math.ceil(max(rows)) + 1, src.height)
        win = rasterio.windows.Window(c0, r0, c1 - c0, r1 - r0)
        a = src.read(1, window=win, masked=True).astype(float)
        tr = src.window_transform(win)
        # every cell that the site (with its buffer) touches, tested on the raster's
        # own coordinate system, each cell as the polygon of its four corners; a
        # block of rows at a time, so that a large footprint does not fill the memory
        shapely.prepare(there)
        take = np.zeros(a.shape, dtype=bool)
        step = max(1, SCREEN_BLOCK // a.shape[1])
        for k in range(0, a.shape[0], step):
            rr, cc = np.indices((min(step, a.shape[0] - k), a.shape[1]))
            r, c = rr.ravel() + k, cc.ravel()
            corners = [tr * (c + dc, r + dr) for dc, dr in ((0, 0), (1, 0), (1, 1), (0, 1))]
            cells = shapely.polygons(np.stack([np.column_stack(q) for q in corners], axis=1))
            take[k:k + rr.shape[0]] = shapely.intersects(there, cells).reshape(rr.shape)
        vals = np.ma.masked_invalid(a[take]).compressed() * scale   # no-data: no flood there
        if vals.size == 0:
            return False, None, int(take.sum()), 0
        top = float(vals.max())
        return top > min_depth, top, int(take.sum()), int(vals.size)
