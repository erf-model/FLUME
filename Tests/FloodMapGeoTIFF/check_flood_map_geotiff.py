#!/usr/bin/env python3
"""Write the flood maps of the run of Tests/FloodMapGeoTIFF/inputs as GeoTIFF
with tools/export_flood_maps.py and check them against the closed form
(Tests/FloodMapGeoTIFF/README.md).

usage: check_flood_map_geotiff.py <tools directory>

Run in the directory of the FLUME run. The bed is the plane
z_b = 9 + 0.001 x + 0.002 y, x and y from the lower corner to the cell
centre, on cells of 25 m; the lake stays at rest at 10 m.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin

CRS, EPSG = "EPSG:26918", 26918
X0, Y0, NX, NY, CELL = 594400.0, 4523600.0, 40, 30, 25.0
SURFACE, ARRIVAL_DEPTH, NODATA = 10.0, 0.05, -9999.0
# the lake at rest keeps its surface to round-off; the maps are float32
TOL_LEVEL = 1e-5                # m, a few float32 steps at 10 m
TOL_SPEED = 1e-5                # m/s and m2/s; a single-precision run reaches 3.4e-7

failures = []


def need(what, ok):
    print(f"{'ok  ' if ok else 'FAIL'} {what}")
    if not ok:
        failures.append(what)


def closed_form():
    """[j, i] from the south: bed, depth, wet, arrived."""
    j, i = np.mgrid[0:NY, 0:NX].astype(float)
    bed = 9.0 + 0.001 * (i + 0.5) * CELL + 0.002 * (j + 0.5) * CELL
    depth = np.maximum(SURFACE - bed, 0.0)
    return bed, depth, depth > 1e-6, depth > ARRIVAL_DEPTH


def export(tools, plt, out, *crs):
    return subprocess.run([sys.executable, str(tools / "export_flood_maps.py"), str(plt), *crs,
                           "--out", str(out)], stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True)


def read(path):
    with rasterio.open(path) as r:
        return r.read(1), r.crs.to_epsg(), r.transform, r.nodata, (r.width, r.height)


def main():
    tools = Path(sys.argv[1])
    # by step number: plt100000 comes after plt99999
    plots = sorted((p for p in Path(".").glob("plt[0-9]*") if p.name[3:].isdigit()),
                   key=lambda p: int(p.name[3:]))
    if not plots:
        sys.exit("check_flood_map_geotiff.py: no plotfile in the run directory")
    plt = plots[-1]

    # the coordinate system from --crs, and from a rasters.txt as prepare_rasters.py writes it
    Path("rasters.txt").write_text(f"date 2026-12-04\ncrs {CRS}\nx0 {X0!r}\ny0 {Y0!r}\n"
                                   f"nx {NX}\nny {NY}\ncell {CELL!r}\nbed_source flume.bed\n")
    for out, crs in (("maps_crs", ["--crs", CRS]), ("maps_rasters", ["--rasters", "rasters.txt"])):
        r = export(tools, plt, out, *crs)
        print(r.stdout, end="")
        if r.returncode != 0:
            sys.exit(f"check_flood_map_geotiff.py: export_flood_maps.py {' '.join(crs)} failed")

    # a run without a coordinate system stops, and writes nothing
    r = export(tools, plt, "maps_none")
    need("without --crs or --rasters the tool stops with a message",
         r.returncode != 0 and "give exactly one of --crs and --rasters" in r.stdout
         and not Path("maps_none").exists())

    bed, depth, wet, arrived = closed_form()
    want = {"max_depth": depth,
            "max_surface_elevation": np.where(wet, SURFACE, NODATA),
            "arrival_time": np.where(arrived, 0.0, NODATA)}
    transform = from_origin(X0, Y0 + NY * CELL, CELL, CELL)
    for name in ("max_depth", "max_surface_elevation", "max_speed", "max_depth_speed",
                 "arrival_time"):
        got, epsg, tr, nodata, size = read(Path("maps_crs") / f"{name}.tif")
        need(f"{name}: EPSG:{epsg}, {size[0]} x {size[1]} cells, corner ({tr.c!r}, {tr.f!r}), "
             f"cell {tr.a!r} m, no-data {nodata!r}",
             epsg == EPSG and size == (NX, NY) and tr == transform and nodata == NODATA)
        got_r = read(Path("maps_rasters") / f"{name}.tif")[0]
        need(f"{name}: --rasters gives the same values as --crs", np.array_equal(got, got_r))
        south = np.flipud(got).astype(float)          # [j, i] from the south
        if name in want:
            w = want[name]
            nod = w == NODATA
            gap = float(np.abs(south[~nod] - w[~nod]).max())
            need(f"{name}: no-data in the {int(nod.sum())} closed-form cells, largest gap "
                 f"{gap:.2e} elsewhere (within {TOL_LEVEL:g})",
                 (south[nod] == NODATA).all() and (south[~nod] != NODATA).all()
                 and gap <= TOL_LEVEL)
        else:
            top = float(np.abs(south).max())
            need(f"{name}: at rest, largest {top:.2e} (below {TOL_SPEED:g})", top < TOL_SPEED)

    # the highest water level less the bed is the depth: bed + depth, not depth alone
    lvl = np.flipud(read(Path("maps_crs") / "max_surface_elevation.tif")[0]).astype(float)
    gap = float(np.abs(lvl[wet] - bed[wet] - depth[wet]).max())
    need(f"max_surface_elevation - bed = max_depth in the {int(wet.sum())} wet cells, "
         f"largest gap {gap:.2e}", gap <= TOL_LEVEL)

    # a point read in GIS falls in its own cell: (5, 3) and (33, 2), each its own depth
    with rasterio.open(Path("maps_crs") / "max_depth.tif") as r:
        for i, j in ((5, 3), (33, 2)):
            x, y = X0 + (i + 0.5) * CELL, Y0 + (j + 0.5) * CELL
            v = float(next(r.sample([(x, y)]))[0])
            need(f"max_depth at ({x:.1f}, {y:.1f}) is cell ({i}, {j}): {v:.6f} m, expected "
                 f"{depth[j, i]:.6f} m", abs(v - depth[j, i]) <= TOL_LEVEL)

    rec = (Path("maps_crs") / "flood_maps.txt").read_text()
    need(f"flood_maps.txt: {int(wet.sum())} wet cells, {int(arrived.sum())} arrived, at 60 s",
         f"wet_cells {int(wet.sum())}\n" in rec and f"arrived_cells {int(arrived.sum())}\n" in rec
         and "time_s 60.0\n" in rec and "last_arrival_s 0.0\n" in rec)

    # building cells, one wet and one dry, are no-data in every map; the rest is unchanged
    roof = np.zeros((NY, NX), dtype=int)               # north first, as in the file
    for i, j in ((5, 3), (39, 29)):
        roof[NY - 1 - j, i] = 1
    Path("buildings.asc").write_text(
        f"ncols {NX}\nnrows {NY}\nxllcorner {X0!r}\nyllcorner {Y0!r}\ncellsize {CELL!r}\n"
        + "".join(" ".join(map(str, row)) + "\n" for row in roof))
    r = export(tools, plt, "maps_buildings", "--crs", CRS, "--buildings", "buildings.asc")
    print(r.stdout, end="")
    need("--buildings: the export runs", r.returncode == 0)
    if r.returncode == 0:
        for name in ("max_depth", "max_surface_elevation", "max_speed", "max_depth_speed",
                     "arrival_time"):
            a = read(Path("maps_crs") / f"{name}.tif")[0]
            b = read(Path("maps_buildings") / f"{name}.tif")[0]
            need(f"{name}: --buildings makes the 2 building cells no-data and no other",
                 np.array_equal(b, np.where(roof > 0, np.float32(NODATA), a)))
        rec = (Path("maps_buildings") / "flood_maps.txt").read_text()
        need("flood_maps.txt: 2 building cells, one wet cell fewer",
             "building_cells 2\n" in rec and f"wet_cells {int(wet.sum()) - 1}\n" in rec)

    # this run has no channel
    r = export(tools, plt, "maps_channel", "--crs", CRS, "--channel-depth")
    need("--channel-depth without a channel stops with a message",
         r.returncode != 0 and "has no channel_depth" in r.stdout
         and not Path("maps_channel").exists())

    if failures:
        sys.exit(f"check_flood_map_geotiff.py: {len(failures)} check(s) failed")
    print("check_flood_map_geotiff.py: all checks passed")


if __name__ == "__main__":
    main()
