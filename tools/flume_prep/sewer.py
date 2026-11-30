"""A synthetic storm-sewer network under the streets, sized by the rational method.

The steps, each a function below:

1. Street lines over the grid (a vector file, or OpenStreetMap through
   flume_prep/osm.py), clipped to the domain and split where they cross.
2. Manholes at the street crossings, at the street ends and at most
   `max_length` apart along each street. Each manhole sits at the centre of
   its cell, and two in one cell are one manhole, so a cell holds at most
   one node (as flume.sewer.nodes_file needs with overflow).
3. A tree: in each connected street network the outfall is the lowest
   manhole on the edge of the domain (the lowest of all when none is on the
   edge), and every other manhole drains along the shortest street path to
   it. Streets that close a loop carry no pipe. An outfall that two or more
   manholes drain into becomes a junction, with one pipe of a cell's length
   to a new outfall in its cell (SWMM's dynamic wave allows one link at an
   outfall).
4. The area of each manhole: the cells nearer to it than to any other
   manhole that takes water (not an outfall, not in a building cell).
5. Pipes from the leaves down: the design flow is Q = C i A of the area
   upstream; each pipe is the smallest diameter of the list, at least that
   of the pipes into it, whose full-flow Manning capacity carries Q. Its
   crown is at least `cover` below the bed at both ends, its crown at most
   that of each pipe into it, and its slope at least `min_slope`. A flow
   too large for the largest diameter takes more barrels of it.

Everything here is on the grid of the run; the network is written by
write_inp as an EPA SWMM 5 input file in CMS units with depth offsets.
"""
import heapq
import math

import numpy as np

from .gauges import cell_of
from .grid import PrepError

# US nominal sizes of round concrete pipe, 12 to 96 in, in m (1 in = 0.0254 m)
DIAMETERS_IN = (12, 15, 18, 21, 24, 27, 30, 36, 42, 48, 54, 60, 66, 72, 78, 84, 90, 96)
DIAMETERS = tuple(round(d * 0.0254, 6) for d in DIAMETERS_IN)
SNAP = 0.01        # m, the grid the street lines are noded on
HIGHWAYS = ("motorway", "motorway_link", "trunk", "trunk_link", "primary", "primary_link",
            "secondary", "secondary_link", "tertiary", "tertiary_link", "unclassified",
            "residential", "living_street")


def full_flow(d, slope, n):
    """Manning's capacity of a round pipe flowing full, m3/s (SI units).

    Q = (1/n) A R^(2/3) S^(1/2), with A = pi d^2 / 4 and R = d / 4.
    """
    return (math.pi * d * d / 4.0) * (d / 4.0) ** (2.0 / 3.0) * math.sqrt(slope) / n


def rational_flow(c, intensity_mm_h, area_m2):
    """Q = C i A in m3/s, with i in mm/h and A in m2."""
    return c * intensity_mm_h * area_m2 / 3.6e6


def clip_lines(geoms, grid):
    """The lines over the domain, as shapely LineStrings split where they cross.

    Parts on the edge of the domain are kept (FLUME's edge is inside). Two
    lines that cross, or meet, end at that point; the parts between two
    crossings are joined into one line (shapely's linemerge). The points are
    rounded to `SNAP` (m), so an end that misses another line by less than
    half of it meets that line.
    """
    import shapely
    from shapely.geometry import box
    from shapely.ops import linemerge
    dom = box(grid.x0, grid.y0, grid.x1, grid.y1)
    parts = []
    for g in geoms:
        if g is None or g.is_empty:
            continue
        c = g.intersection(dom)
        for p in shapely.get_parts(c):
            if p.geom_type == "LineString" and p.length > 0.0:
                parts.append(p)
            elif p.geom_type == "MultiLineString":
                parts.extend(q for q in p.geoms if q.length > 0.0)
    if not parts:
        return []
    # noded on a 1 cm grid: a street that ends within half a centimetre of
    # another one meets it (vector files often miss a T by rounding)
    merged = linemerge(list(shapely.get_parts(shapely.union_all(parts, grid_size=SNAP))))
    return [p for p in shapely.get_parts(merged) if p.length > 0.0]


def street_graph(lines, grid, max_length):
    """Manholes (cells) and street links between them.

    Returns `cells`, the (i, j) of each manhole sorted by j then i, and
    `links`, a dict {(a, b): length} with a < b indexes into `cells` and the
    length along the street (m), at least the distance between the two cell
    centres. Two links between one pair of manholes keep the shorter. A
    closed line (a loop back to one point) is cut into 3 pieces at least.
    """
    if not math.isfinite(max_length) or max_length <= 0.0:
        raise PrepError(f"--max-pipe-length must be a finite number above 0 (got {max_length!r})")
    raw = {}
    for ln in lines:
        m = max(1, math.ceil(ln.length / max_length - 1e-9))
        if ln.is_closed:   # a loop that leaves and comes back to one point: 3 manholes at least
            m = max(m, 3)
        at = [ln.length * k / m for k in range(m + 1)]
        prev, run = None, 0.0
        for k, s in enumerate(at):
            p = ln.interpolate(s)
            c = cell_of(grid, p.x, p.y)
            if c is None:   # rounding at the edge of the domain
                c = (min(max(int((p.x - grid.x0) // grid.cell), 0), grid.nx - 1),
                     min(max(int((p.y - grid.y0) // grid.cell), 0), grid.ny - 1))
            if k > 0:
                run += s - at[k - 1]
            if prev is not None and c != prev:
                key = (prev, c) if prev < c else (c, prev)
                raw[key] = min(raw.get(key, math.inf), run)
                run = 0.0
            if prev is None or c != prev:
                prev = c
    cells = sorted({c for key in raw for c in key}, key=lambda c: (c[1], c[0]))
    index = {c: k for k, c in enumerate(cells)}
    links = {}
    for (ca, cb), length in raw.items():
        a, b = sorted((index[ca], index[cb]))
        centre = grid.cell * math.hypot(ca[0] - cb[0], ca[1] - cb[1])
        links[(a, b)] = max(length, centre)
    return cells, links


def components(n, links):
    """The connected street networks: a list of lists of manhole indexes."""
    parent = list(range(n))

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in links:
        ra, rb = root(a), root(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    groups = {}
    for k in range(n):
        groups.setdefault(root(k), []).append(k)
    return [groups[r] for r in sorted(groups)]


def drainage_tree(cells, links, rim, grid):
    """The outfalls and the manhole each manhole drains into.

    Returns (`outfalls`, `down`, `dist`): `down[k]` is the next manhole on
    the shortest street path from k to its outfall (None for an outfall),
    and `dist[k]` the length of that path. In each network the outfall is the manhole of lowest bed
    among those on the edge of the domain, or among all when none is; a
    tie goes to the first in `cells`.
    """
    n = len(cells)
    adj = [[] for _ in range(n)]
    for (a, b), length in links.items():
        adj[a].append((b, length))
        adj[b].append((a, length))
    outfalls = []
    for comp in components(n, links):   # each has two manholes or more: a link joins two
        edge = [k for k in comp if cells[k][0] in (0, grid.nx - 1)
                or cells[k][1] in (0, grid.ny - 1)]
        pool = edge if edge else comp
        outfalls.append(min(pool, key=lambda k: (rim[k], k)))
    down = [None] * n
    dist = [math.inf] * n
    heap = []
    for o in outfalls:
        dist[o] = 0.0
        heap.append((0.0, o, o))
    heapq.heapify(heap)
    done = [False] * n
    # entries pop by distance, then manhole, then the manhole it came from:
    # of two equal paths a manhole drains into the lower index
    while heap:
        d, k, via = heapq.heappop(heap)
        if done[k]:
            continue
        done[k] = True
        if via != k:
            down[k] = via
        for m, length in adj[k]:
            alt = d + length
            if not done[m] and alt <= dist[m]:
                dist[m] = alt
                heapq.heappush(heap, (alt, m, k))
    return outfalls, down, dist


def outlets(cells, links, rim, outfalls, down, dist, length):
    """One pipe in at most at each outfall, as SWMM's dynamic wave needs.

    An outfall that two or more manholes drain into becomes a junction, and
    a new outfall in its cell takes one pipe of `length` (m) from it. The
    lists are extended in place (the new node has the same cell and bed);
    `dist` of the new node is below that of the junction, so that `design`
    reaches it last. Returns the number of outfalls moved.
    """
    moved = 0
    for n, o in enumerate(outfalls):
        if sum(1 for d in down if d == o) < 2:
            continue
        m = len(cells)
        cells.append(cells[o])
        rim.append(rim[o])
        down.append(None)
        dist.append(dist[o] - length)
        links[(o, m)] = length
        down[o] = m
        outfalls[n] = m
        moved += 1
    return moved


def catchment_areas(grid, cells, takes):
    """The area (m2) of the cells nearest to each manhole k with takes[k].

    Every cell of the domain goes to the nearest such manhole centre; a tie
    goes to the one first in `cells` (scipy's cKDTree keeps the lower index
    among equal distances only by chance, so ties are broken here).
    """
    from scipy.spatial import cKDTree
    idx = np.flatnonzero(takes)
    area = np.zeros(len(cells))
    if idx.size == 0:
        return area
    pts = np.array([cells[k] for k in idx], dtype=float)
    jj, ii = np.mgrid[0:grid.ny, 0:grid.nx]
    q = np.column_stack([ii.ravel(), jj.ravel()]).astype(float)
    if idx.size == 1:
        pick = np.zeros(q.shape[0], dtype=int)
    else:
        tree = cKDTree(pts)
        d, nearest = tree.query(q, k=2)
        pick = nearest[:, 0].copy()
        # a cell with two or more manholes at its nearest distance: the first of them
        tied = np.flatnonzero(np.isclose(d[:, 0], d[:, 1], rtol=0.0, atol=1e-9))
        if tied.size:
            for c, near in zip(tied, tree.query_ball_point(q[tied], d[tied, 0] + 1e-9)):
                pick[c] = min(near)
    counts = np.bincount(pick, minlength=idx.size)
    area[idx] = counts * grid.cell * grid.cell
    return area


def design(cells, links, rim, outfalls, down, dist, own_area, *, runoff, intensity,
           cover, min_slope, roughness, diameters):
    """Size and place the pipes from the leaves down.

    Returns (`pipes`, `invert`): one dict per pipe (from, to, length, d,
    barrels, inlet and outlet inverts, slope, upstream area, design and
    full flows) in the order of the manholes, and the invert of each node.
    """
    n = len(cells)
    up_area = np.array(own_area, dtype=float)
    order = sorted((k for k in range(n) if math.isfinite(dist[k])),
                   key=lambda k: (-dist[k], k))
    for k in order:
        if down[k] is not None:
            up_area[down[k]] += up_area[k]
    into = [[] for _ in range(n)]
    pipes = {}
    invert = [None] * n
    for k in order:
        if down[k] is None:
            continue
        d_to = down[k]
        length = links[(k, d_to) if k < d_to else (d_to, k)]
        q = rational_flow(runoff, intensity, up_area[k])
        d_in = max((pipes[p]["d"] for p in into[k]), default=0.0)
        best = None
        for d in diameters:
            if d < d_in - 1e-12:
                continue
            top = rim[k] - cover - d
            for p in into[k]:   # crowns matched: no higher than the crown of a pipe in
                top = min(top, pipes[p]["z_out"] + pipes[p]["d"] - d)
            bottom = min(top - min_slope * length, rim[d_to] - cover - d)
            slope = (top - bottom) / length
            cap = full_flow(d, slope, roughness)
            best = (d, top, bottom, slope, cap)
            if cap >= q:
                break
        d, top, bottom, slope, cap = best
        barrels = 1 if cap >= q else math.ceil(q / cap - 1e-12)
        pipes[k] = dict(frm=k, to=d_to, length=length, d=d, barrels=barrels, z_in=top,
                        z_out=bottom, slope=slope, area=float(up_area[k]), q=q,
                        q_full=barrels * cap)
        into[d_to].append(k)
        invert[k] = top
    for k in order:
        if down[k] is None and into[k]:
            invert[k] = min(pipes[p]["z_out"] for p in into[k])
    out = [pipes[k] for k in sorted(pipes)]
    return out, invert


def check_design_inputs(runoff, intensity, cover, min_slope, roughness, diameters):
    """Stop on a design input out of range; the message names the option."""
    checks = (("--runoff", runoff, lambda v: 0.0 < v <= 1.0, "above 0 and at most 1"),
              ("--intensity", intensity, lambda v: v > 0.0, "above 0 (mm/h)"),
              ("--cover", cover, lambda v: v >= 0.0, "at least 0 (m)"),
              ("--min-slope", min_slope, lambda v: 0.0 < v < 1.0, "above 0 and below 1"),
              ("--roughness", roughness, lambda v: 0.0 < v < 1.0,
               "above 0 and below 1 (Manning's n, s/m^(1/3))"))
    for what, v, ok, need in checks:
        if v is None or not math.isfinite(v) or not ok(v):
            raise PrepError(f"{what} must be a finite number {need} (got {v!r})")
    if not diameters:
        raise PrepError("--diameters needs at least one diameter")
    for d in diameters:
        if not math.isfinite(d) or d <= 0.0:
            raise PrepError(f"--diameters: {d!r} must be a finite number above 0 (m)")
    if list(diameters) != sorted(set(diameters)):
        raise PrepError("--diameters must be given from the smallest up, none twice")


def rim_outfall(z):
    """The invert of a rim outfall: the bed `z`, rounded up to a float32.

    FLUME stops on an outfall of its nodes file more than 1e-6 m below the
    bed of its cell, and a single-precision build holds that bed rounded to
    the nearest float32 (by up to 1.5e-5 m on a bed of 500 m). The float32
    at or just above `z` (at most 1.2e-7 |z| above) is on or above the bed
    of either build.
    """
    f = np.float32(z)
    if float(f) < z:
        f = np.nextafter(f, np.float32(np.inf))
    return float(f)


def _hms(seconds):
    s = int(round(seconds))
    return f"{s // 3600:02d}:{s % 3600 // 60:02d}:{s % 60:02d}"


def write_inp(path, net, *, title, start, end, routing, routing_step, report_step,
              surcharge_depth, manhole=None):
    """Write the network `net` (see prepare_sewer.build) as a SWMM 5 input file.

    Elevations are written with 17 digits, so that the rim of a manhole
    outfall is the bed of its cell to rounding (FLUME stops on an outfall of
    its nodes file below the bed of its cell). `manhole` is None, or
    (diameter m, coefficient) for an ORIFICE from each junction of the nodes
    file to an outfall at its rim.
    """
    names, cells, rim, invert = net["names"], net["cells"], net["rim"], net["invert"]
    xy, junctions, outfalls, pipes = net["xy"], net["junctions"], net["outfalls"], net["pipes"]
    w = []
    w.append("[TITLE]\n")
    w.extend(f";;{t}\n" for t in title)
    w.append("\n[OPTIONS]\n")
    opts = [("FLOW_UNITS", "CMS"), ("INFILTRATION", "HORTON"), ("FLOW_ROUTING", routing),
            ("LINK_OFFSETS", "DEPTH"), ("ALLOW_PONDING", "NO"),
            ("START_DATE", f"{start:%m/%d/%Y}"), ("START_TIME", f"{start:%H:%M:%S}"),
            ("REPORT_START_DATE", f"{start:%m/%d/%Y}"),
            ("REPORT_START_TIME", f"{start:%H:%M:%S}"),
            ("END_DATE", f"{end:%m/%d/%Y}"), ("END_TIME", f"{end:%H:%M:%S}"),
            ("DRY_STEP", _hms(report_step)), ("WET_STEP", _hms(report_step)),
            ("ROUTING_STEP", repr(routing_step)), ("REPORT_STEP", _hms(report_step))]
    if routing == "DYNWAVE":
        opts += [("VARIABLE_STEP", "0"), ("LENGTHENING_STEP", repr(routing_step))]
    w.extend(f"{k:<20} {v}\n" for k, v in opts)
    w.append("\n[JUNCTIONS]\n;;Name  Elevation  MaxDepth  InitDepth  SurDepth  Aponded\n")
    for k in junctions:
        w.append(f"{names[k]} {invert[k]!r} {rim[k] - invert[k]!r} 0 {surcharge_depth!r} 0\n")
    w.append("\n[OUTFALLS]\n;;Name  Elevation  Type  Gated\n")
    for k in outfalls:
        w.append(f"{names[k]} {invert[k]!r} FREE NO\n")
    if manhole is not None:
        for k in net["listed"]:
            w.append(f"{names[k]}T {rim_outfall(rim[k])!r} FREE NO\n")
    w.append("\n[CONDUITS]\n;;Name  From  To  Length  Roughness  InOffset  OutOffset  "
             "InitFlow  MaxFlow\n")
    for n, p in enumerate(pipes, 1):
        out_off = p["z_out"] - invert[p["to"]]
        if out_off < -1e-9:   # the node invert is the lowest pipe end at it
            raise PrepError(f"pipe C{n} ends {-out_off!r} m below the invert of its node")
        w.append(f"C{n} {names[p['frm']]} {names[p['to']]} {p['length']!r} "
                 f"{net['roughness']!r} 0 {max(out_off, 0.0)!r} 0 0\n")
    if manhole is not None:
        w.append("\n[ORIFICES]\n;;Name  From  To  Type  Offset  Qcoeff  Gated\n")
        for k in net["listed"]:
            w.append(f"M{names[k][1:]} {names[k]} {names[k]}T BOTTOM {rim[k] - invert[k]!r} "
                     f"{manhole[1]!r} NO\n")
    w.append("\n[XSECTIONS]\n;;Link  Shape  Geom1  Geom2  Geom3  Geom4  Barrels\n")
    for n, p in enumerate(pipes, 1):
        w.append(f"C{n} CIRCULAR {p['d']!r} 0 0 0 {p['barrels']}\n")
    if manhole is not None:
        for k in net["listed"]:
            w.append(f"M{names[k][1:]} CIRCULAR {manhole[0]!r} 0 0 0\n")
    w.append("\n[REPORT]\nINPUT NO\nCONTINUITY YES\nFLOWSTATS YES\n")
    w.append("\n[COORDINATES]\n;;Node  X  Y\n")
    for k in junctions + outfalls:
        w.append(f"{names[k]} {xy[k][0]!r} {xy[k][1]!r}\n")
    if manhole is not None:
        for k in net["listed"]:
            w.append(f"{names[k]}T {xy[k][0]!r} {xy[k][1]!r}\n")
    with open(path, "w") as f:
        f.write("".join(w))
