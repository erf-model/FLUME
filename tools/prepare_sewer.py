#!/usr/bin/env python3
"""Write a synthetic storm-sewer network of a FLUME run from street lines and the bed.

usage: prepare_sewer.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                        --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM
                        --bed BED.asc [--building-grid BUILDINGS.asc]
                        (--streets FILE | --data DIR [--download]) --out DIR
                        --runoff C --intensity MM_H --cover M --min-slope S
                        --roughness N --inlet-area M2
                        [--inlet-type weir_orifice --inlet-perimeter M
                         | --inlet-type approach_flow]
                        [--exchange head --surcharge-depth M --manhole-diameter M
                         --manhole-coefficient C]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, as for prepare_rasters.py. --bed (and --building-grid) are the grids
prepare_rasters.py writes for that run. The SWMM run lasts from --start to
--end (UTC), which must reach FLUME's flume.stop_time.

The streets are a vector file of lines (--streets), or OpenStreetMap ways
fetched with --download into DIR/osm/ (flume_prep/osm.py). The network is
laid and sized as in flume_prep/sewer.py.

The out directory receives network.inp (EPA SWMM 5), nodes.txt
(flume.sewer.nodes_file), pipes.csv (each pipe and its design), sewer.inputs
(the FLUME keys) and sewer.txt (the sources and the counts).
"""
import argparse
import datetime as dt
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import osm, sewer  # noqa: E402
from flume_prep.grid import Grid, PrepError, read_asc  # noqa: E402
from flume_prep.mrms import parse_time  # noqa: E402

OUT_FILES = ("network.inp", "nodes.txt", "pipes.csv", "sewer.inputs", "sewer.txt")
OSM_FILE = "streets.json"


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_sewer.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--start", required=True)
    p.add_argument("--end", required=True)
    p.add_argument("--bed", type=Path, required=True)
    p.add_argument("--building-grid", type=Path)
    p.add_argument("--streets", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--highways", nargs="+", metavar="VALUE",
                   help="OpenStreetMap highway values kept (default: " +
                   " ".join(sewer.HIGHWAYS) + ")")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--max-pipe-length", type=float, default=100.0, metavar="M")
    p.add_argument("--runoff", type=float, required=True, metavar="C")
    p.add_argument("--intensity", type=float, required=True, metavar="MM_H")
    p.add_argument("--cover", type=float, required=True, metavar="M")
    p.add_argument("--min-slope", type=float, required=True, metavar="S")
    p.add_argument("--roughness", type=float, required=True, metavar="N")
    p.add_argument("--diameters", nargs="+", type=float, metavar="M",
                   help="default: US nominal sizes of 12 to 96 in")
    p.add_argument("--inlet-type", choices=("weir_orifice", "approach_flow"),
                   default="weir_orifice")
    p.add_argument("--inlet-area", type=float, required=True, metavar="M2")
    p.add_argument("--inlet-perimeter", type=float, metavar="M")
    p.add_argument("--exchange", choices=("overflow", "head"), default="overflow")
    p.add_argument("--manhole-diameter", type=float, metavar="M")
    p.add_argument("--manhole-coefficient", type=float, metavar="C")
    p.add_argument("--surcharge-depth", type=float, metavar="M",
                   help="default 0 with --exchange overflow; required with head")
    p.add_argument("--routing", choices=("DYNWAVE", "KINWAVE"), default="DYNWAVE")
    p.add_argument("--routing-step", type=float, default=1.0, metavar="S")
    p.add_argument("--report-step", type=float, default=300.0, metavar="S")
    return p.parse_args(argv)


def _finite(v, what, ok, need):
    if v is None or not math.isfinite(v) or not ok(v):
        raise PrepError(f"{what} must be a finite number {need} (got {v!r})")


def check_options(a, grid):
    """Every check of the options that needs no file; the messages name the option."""
    if (a.streets is None) == (a.data is None):
        raise PrepError("give one of --streets FILE and --data DIR")
    if a.download and a.data is None:
        raise PrepError("--download needs --data DIR")
    if a.highways is not None:
        for h in a.highways:
            if not re.fullmatch(r"[A-Za-z0-9_]+", h):
                raise PrepError(f"--highways: '{h}' must be letters, digits and _")
    _finite(a.max_pipe_length, "--max-pipe-length", lambda v: v >= grid.cell,
            f"at least the cell size, {grid.cell!r} m")
    _finite(a.inlet_area, "--inlet-area", lambda v: 0.0 < v <= grid.cell ** 2,
            f"above 0 and at most the area of a cell, {grid.cell ** 2!r} m2")
    if a.inlet_type == "weir_orifice":
        _finite(a.inlet_perimeter, "--inlet-perimeter", lambda v: v > 0.0,
                "above 0 (m), needed with --inlet-type weir_orifice")
    elif a.inlet_perimeter is not None:
        raise PrepError("--inlet-perimeter is only for --inlet-type weir_orifice")
    if a.exchange == "head":
        if a.routing != "DYNWAVE":
            raise PrepError("--exchange head needs --routing DYNWAVE (flume.sewer.exchange)")
        _finite(a.manhole_diameter, "--manhole-diameter", lambda v: v > 0.0,
                "above 0 (m), needed with --exchange head")
        _finite(a.manhole_coefficient, "--manhole-coefficient", lambda v: 0.0 < v <= 1.0,
                "above 0 and at most 1, needed with --exchange head")
    elif a.manhole_diameter is not None or a.manhole_coefficient is not None:
        raise PrepError("--manhole-diameter and --manhole-coefficient are only for "
                        "--exchange head")
    if a.exchange == "head":
        # the orifice crest is at the rim: with no surcharge depth the junction
        # head never rises above it, and the opening only takes water in
        _finite(a.surcharge_depth, "--surcharge-depth", lambda v: v > 0.0,
                "above 0 (m), needed with --exchange head")
    else:
        if a.surcharge_depth is None:
            a.surcharge_depth = 0.0
        _finite(a.surcharge_depth, "--surcharge-depth", lambda v: v >= 0.0, "at least 0 (m)")
    _finite(a.routing_step, "--routing-step", lambda v: 0.0 < v <= 3600.0,
            "above 0 and at most 3600 (s)")
    _finite(a.report_step, "--report-step", lambda v: 1.0 <= v <= 86400.0 and v == int(v),
            "of whole seconds, at least 1 and at most 86400")
    diameters = tuple(a.diameters) if a.diameters is not None else sewer.DIAMETERS
    sewer.check_design_inputs(a.runoff, a.intensity, a.cover, a.min_slope, a.roughness,
                              diameters)
    return diameters


def read_grid_file(path, grid, what):
    """An ESRI ASCII grid on the grid of the run: the values, north first."""
    try:
        head, a = read_asc(path)
    except (OSError, ValueError, KeyError) as e:
        raise PrepError(f"{what} {path}: not an ESRI ASCII grid ({e})")
    want = {"ncols": grid.nx, "nrows": grid.ny, "xllcorner": grid.x0, "yllcorner": grid.y0,
            "cellsize": grid.cell}
    for k, v in want.items():
        if not math.isclose(head.get(k, math.nan), v, rel_tol=1e-12, abs_tol=1e-9):
            raise PrepError(f"{what} {path}: {k} {head.get(k)!r} is not that of the grid "
                            f"({v!r}); write it with prepare_rasters.py for this grid")
    if not np.isfinite(a).all():   # a NODATA_value line stops read_asc above
        raise PrepError(f"{what} {path}: values that are not numbers")
    return a


def _keep(tags, highways):
    """Whether a way with these tags is a street of `highways`, not a bridge or tunnel."""
    def on(v):
        return v is not None and not (isinstance(v, float) and math.isnan(v)) \
            and str(v).strip().lower() not in ("", "no", "0", "false")
    if "highway" in tags and highways is not None and str(tags["highway"]) not in highways:
        return False
    return not on(tags.get("bridge")) and not on(tags.get("tunnel"))


def read_streets(a, grid, highways, log):
    """The street lines on the grid's coordinate system, and a note of their source."""
    from pyproj import Transformer
    from shapely.geometry import LineString
    if a.streets is not None:
        import geopandas as gpd
        try:
            df = gpd.read_file(a.streets)
        except Exception as e:  # fiona and pyogrio raise their own types
            raise PrepError(f"--streets {a.streets}: not a vector file ({e})")
        if df.crs is None:
            raise PrepError(f"--streets {a.streets}: no coordinate system")
        df = df[df.geometry.notna()]
        df = df[df.geometry.geom_type.isin(["LineString", "MultiLineString"])]
        if len(df) == 0:
            raise PrepError(f"--streets {a.streets}: no lines in the file")
        cols = [c for c in ("highway", "bridge", "tunnel") if c in df.columns]
        keep = [_keep({c: r[c] for c in cols}, highways) for _, r in df.iterrows()]
        n_all = len(df)
        df = df[np.array(keep, dtype=bool)].to_crs(grid.crs)
        if len(df) == 0:
            raise PrepError(f"--streets {a.streets}: none of its {n_all} lines is kept: each "
                            f"has a highway value not in --highways, or is a bridge or tunnel")
        note = (f"--streets {a.streets}: {len(df)} of {n_all} lines kept"
                + (f" (fields {', '.join(cols)})" if cols else " (no highway, bridge or "
                   "tunnel field: all lines)"))
        return list(df.geometry), note
    folder = a.data.resolve() / "osm"
    path = folder / OSM_FILE
    fetched = False
    if a.download:
        try:
            osm.load(path, grid, highways)
        except PrepError:
            folder.mkdir(parents=True, exist_ok=True)
            osm.download(grid, highways, path, log)
            fetched = True
    elif not path.exists():
        raise PrepError(f"--data {folder}: no {OSM_FILE}; give --download")
    ways = osm.load(path, grid, highways)
    to_run = Transformer.from_crs("EPSG:4326", grid.crs, always_xy=True)
    geoms = []
    for pts, tags in ways:
        if not _keep(tags, highways):
            continue
        x, y = to_run.transform([p[0] for p in pts], [p[1] for p in pts])
        geoms.append(LineString(list(zip(x, y))))
    if not geoms:
        raise PrepError(f"--data {path}: none of its {len(ways)} ways is kept: each is a bridge "
                        f"or a tunnel, or none has a highway value of --highways")
    note = (f"OpenStreetMap {path}{' (downloaded from ' + osm.OVERPASS + ')' if fetched else ''}"
            f": {len(geoms)} of {len(ways)} ways kept (no bridges or tunnels); "
            f"(c) OpenStreetMap contributors, ODbL 1.0")
    return geoms, note


def build(geoms, grid, bed, building, a, diameters):
    """The network: a dict of names, cells, rims, inverts, pipes and the sets of nodes."""
    lines = sewer.clip_lines(geoms, grid)
    if not lines:
        raise PrepError("no street line over the grid (is the coordinate system right?)")
    cells, links = sewer.street_graph(lines, grid, a.max_pipe_length)
    if not links:
        raise PrepError("the streets over the grid span no two cells: no pipe to lay")
    rim = [float(bed[grid.ny - 1 - j, i]) for i, j in cells]
    in_building = [building is not None and building[grid.ny - 1 - j, i] > 0.0
                   for i, j in cells]
    outfalls, down, dist = sewer.drainage_tree(cells, links, rim, grid)
    n_streets = len(cells)
    edge = [i in (0, grid.nx - 1) or j in (0, grid.ny - 1) for i, j in cells]
    inland = sum(1 for o in outfalls if not edge[o])
    moved = sewer.outlets(cells, links, rim, outfalls, down, dist, grid.cell)
    in_building += [False] * (len(cells) - n_streets)
    junctions = [k for k in range(len(cells)) if down[k] is not None]
    takes = np.zeros(len(cells), dtype=bool)
    for k in junctions:
        takes[k] = not in_building[k]
    if not takes.any():
        raise PrepError("every junction is in a building cell of --building-grid: no node "
                        "can take an inlet")
    area = sewer.catchment_areas(grid, cells, takes)
    pipes, invert = sewer.design(cells, links, rim, outfalls, down, dist, area,
                                 runoff=a.runoff, intensity=a.intensity, cover=a.cover,
                                 min_slope=a.min_slope, roughness=a.roughness,
                                 diameters=diameters)
    names = [None] * len(cells)
    for n, k in enumerate(junctions, 1):
        names[k] = f"J{n}"
    outfalls = sorted(outfalls)
    for n, k in enumerate(outfalls, 1):
        names[k] = f"O{n}"
    xy = [(grid.x0 + (i + 0.5) * grid.cell, grid.y0 + (j + 0.5) * grid.cell) for i, j in cells]
    return dict(names=names, cells=cells, rim=rim, invert=invert, xy=xy, junctions=junctions,
                outfalls=outfalls, pipes=pipes, listed=[k for k in junctions if takes[k]],
                in_building=[k for k in junctions if in_building[k]], area=area,
                n_lines=len(lines), n_links=len(links) - moved, roughness=a.roughness,
                inland=inland, moved=moved)


def write_nodes(path, net, head_mode):
    names, xy = net["names"], net["xy"]
    with open(path, "w") as f:
        f.write("# The surface cell of each node of network.inp that takes an inlet: name, x, "
                "y (m),\n# at the centre of its cell. Outfalls and junctions in building "
                "cells are not listed.\n")
        for k in net["listed"]:
            f.write(f"{names[k]} {xy[k][0]!r} {xy[k][1]!r}\n")
            if head_mode:
                f.write(f"{names[k]}T {xy[k][0]!r} {xy[k][1]!r}\n")


def write_pipes(path, net):
    names = net["names"]
    with open(path, "w") as f:
        f.write("conduit,from,to,length_m,diameter_m,barrels,slope,inlet_invert_m,"
                "outlet_invert_m,upstream_area_m2,design_flow_m3s,full_flow_m3s\n")
        for n, p in enumerate(net["pipes"], 1):
            f.write(f"C{n},{names[p['frm']]},{names[p['to']]},{p['length']!r},{p['d']!r},"
                    f"{p['barrels']},{p['slope']!r},{p['z_in']!r},{p['z_out']!r},"
                    f"{p['area']!r},{p['q']!r},{p['q_full']!r}\n")


def deck(net, a, out):
    names, xy = net["names"], net["xy"]
    d = [f"# Written by tools/prepare_sewer.py on {dt.date.today().isoformat()}.\n"
         "# Needs a FLUME build with -DFLUME_WITH_SWMM=ON. The file paths are absolute:\n"
         "# write this again if the out directory moves. This sets flume.drains.names:\n"
         "# to keep inlets of your own, add their names to that line. No other inlet\n"
         "# may sit in a node's cell.\n",
         f"flume.sewer.inp_file = \"{out / 'network.inp'}\"\n",
         f"flume.sewer.nodes_file = \"{out / 'nodes.txt'}\"\n",
         f"flume.sewer.exchange = {a.exchange}\n",
         "flume.drains.names = " + " ".join(names[k] for k in net["listed"]) + "\n"]
    for k in net["listed"]:
        n = names[k]
        d.append(f"flume.drains.{n}.type = {a.inlet_type}\n"
                 f"flume.drains.{n}.location = {xy[k][0]!r} {xy[k][1]!r}\n"
                 f"flume.drains.{n}.area = {a.inlet_area!r}\n")
        if a.inlet_type == "weir_orifice":
            d.append(f"flume.drains.{n}.perimeter = {a.inlet_perimeter!r}\n")
        d.append(f"flume.drains.{n}.node = {n}\n")
    return "".join(d)


def summary(net, grid, a, start, end, note):
    names, pipes, rim, inv = net["names"], net["pipes"], net["rim"], net["invert"]
    depth = [rim[k] - inv[k] for k in net["junctions"]]
    sizes = {}
    for p in pipes:
        sizes[p["d"]] = sizes.get(p["d"], 0) + 1
    multi = [p for p in pipes if p["barrels"] > 1]
    lines = [f"date {dt.date.today().isoformat()}", f"crs {grid.crs}", f"x0 {grid.x0!r}",
             f"y0 {grid.y0!r}", f"nx {grid.nx}", f"ny {grid.ny}", f"cell {grid.cell!r}",
             f"start {start:%Y-%m-%dT%H:%M:%S}Z", f"end {end:%Y-%m-%dT%H:%M:%S}Z",
             f"source {note}",
             f"bed {a.bed}" + (f", buildings {a.building_grid}" if a.building_grid else ""),
             f"design runoff {a.runoff!r}, intensity {a.intensity!r} mm/h, cover {a.cover!r} m, "
             f"min slope {a.min_slope!r}, roughness {a.roughness!r}, max pipe length "
             f"{a.max_pipe_length!r} m",
             f"streets {net['n_lines']} lines between crossings, {net['n_links']} links "
             f"between manhole cells, {len(pipes)} carry a pipe",
             f"nodes {len(net['junctions'])} junctions ({len(net['listed'])} in nodes.txt with "
             f"an inlet, {len(net['in_building'])} in building cells), "
             f"{len(net['outfalls'])} outfalls, one for each street network ({net['inland']} "
             f"not on the edge of the domain, {net['moved']} at the end of an outlet pipe of "
             f"one cell)",
             f"pipes total length {sum(p['length'] for p in pipes):.6g} m",
             "diameters " + ", ".join(f"{d:g} m: {c}" for d, c in sorted(sizes.items())),
             f"barrels {len(multi)} pipes need more than one barrel of the largest diameter"
             + (f" (most {max(p['barrels'] for p in multi)})" if multi else ""),
             f"depth of junction inverts below the bed: {min(depth):.4g} to {max(depth):.4g} m"
             if depth else "depth no junction",
             f"area drained {float(net['area'].sum()):.6g} m2 of {grid.nx * grid.ny * grid.cell ** 2:.6g} m2"]
    for k in net["outfalls"]:
        q = sum(p["q"] for p in pipes if p["to"] == k)
        lines.append(f"outfall {names[k]} at ({net['xy'][k][0]!r}, {net['xy'][k][1]!r}), bed "
                     f"{rim[k]:.6g} m, invert {inv[k]:.6g} m, design flow {q:.6g} m3/s")
    return "\n".join(lines) + "\n"


def run(a, log=print):
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    start = parse_time(a.start, "--start")
    end = parse_time(a.end, "--end")
    if end <= start:
        raise PrepError(f"--end {a.end} must be after --start {a.start}")
    if start.second or end.second:
        raise PrepError("--start and --end must be whole minutes (SWMM's dates)")
    diameters = check_options(a, grid)
    out = a.out.resolve()
    if '"' in str(out):
        raise PrepError(f"--out {out}: a path with a double quote cannot go in a FLUME deck")
    bed = read_grid_file(a.bed, grid, "--bed")
    building = None
    if a.building_grid is not None:
        building = read_grid_file(a.building_grid, grid, "--building-grid")
        if (building < 0.0).any():
            raise PrepError(f"--building-grid {a.building_grid}: values below 0")
    highways = tuple(sorted(set(a.highways))) if a.highways is not None else sewer.HIGHWAYS
    geoms, note = read_streets(a, grid, highways, log)
    net = build(geoms, grid, bed, building, a, diameters)

    manhole = (a.manhole_diameter, a.manhole_coefficient) if a.exchange == "head" else None
    title = [f"FLUME synthetic storm sewer, tools/prepare_sewer.py, "
             f"{dt.date.today().isoformat()}.",
             f"{note}.",
             f"Rational method Q = C i A with C = {a.runoff!r}, i = {a.intensity!r} mm/h; "
             f"Manning full flow, n = {a.roughness!r}."]
    text = summary(net, grid, a, start, end, note)

    # write: the files of an earlier run go first, so none is left to mix with these
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--out {out}: {e.strerror or e}")
    for old in OUT_FILES:
        (out / old).unlink(missing_ok=True)
    sewer.write_inp(out / "network.inp", net, title=title, start=start, end=end,
                    routing=a.routing, routing_step=a.routing_step, report_step=a.report_step,
                    surcharge_depth=a.surcharge_depth, manhole=manhole)
    write_nodes(out / "nodes.txt", net, a.exchange == "head")
    write_pipes(out / "pipes.csv", net)
    (out / "sewer.inputs").write_text(deck(net, a, out))
    (out / "sewer.txt").write_text(text)
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_sewer.py: {e}")
    print((out / "sewer.txt").read_text(), end="")


if __name__ == "__main__":
    main()
