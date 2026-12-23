#!/usr/bin/env python3
"""Write the flood maps of a FLUME plotfile as GeoTIFF files for GIS.

usage: export_flood_maps.py PLOTFILE (--crs EPSG:26915 | --rasters rasters.txt)
                            --out DIR [--wet-depth H]
                            [--buildings buildings.asc] [--channel-depth]

PLOTFILE is a plotfile of a run with flume.flood_maps = 1; the maps hold
what the run reached up to its time, so the last plotfile holds the whole
run. The run's coordinate system comes from --crs (a projected system in
metres) or from the rasters.txt that tools/prepare_rasters.py wrote for the
run, whose grid must then be the plotfile's. A plotfile carries no
coordinate system, so one of the two is required.

DIR gets five single-band GeoTIFF files on the run's grid, float32, north
up, no-data -9999:

  max_depth.tif              largest depth, m (0, or a film of at most
                             flume.dry_depth, where the cell stayed dry)
  max_surface_elevation.tif  highest water level, bed_elevation + max_depth,
                             m on the run's vertical datum; no-data where
                             max_depth is not above --wet-depth
  max_speed.tif              largest speed, m/s
  max_depth_speed.tif        largest depth times speed, m2/s
  arrival_time.tif           first time the depth was above
                             flume.flood_maps.arrival_depth, s on the
                             run's clock (that of the plotfile time); no-data
                             where it never was

and flood_maps.txt, a record of the plotfile, the grid and a summary
(with --rasters, also its bed_vertical_datum, which the GeoTIFF tags carry
too).
--wet-depth (m, default 1e-6, the default of flume.dry_depth; give the
run's flume.dry_depth) sets which cells have a water level.

--buildings, the run's flume.buildings.file on the plotfile's grid, makes
every building cell (a value above 0) no-data in every file and leaves it
out of the summary: there the maps hold the water on the roof.
--channel-depth adds channel_depth.tif, the water depth over the channel bed
in the cells of a sub-grid channel, m, at the time of the plotfile (FLUME
keeps no largest value of it); no-data where it is not above --wet-depth.
It needs the plot field channel_depth (a run with flume.channels.*). Without
--channel-depth a channel_depth.tif already in DIR is removed.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import flood_maps as fm  # noqa: E402
from flume_prep import plotfile  # noqa: E402
from flume_prep.grid import PrepError, check_metric_crs  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="export_flood_maps.py",
                                description=__doc__.split("\n")[0])
    p.add_argument("plotfile", type=Path)
    p.add_argument("--crs")
    p.add_argument("--rasters", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--wet-depth", type=float, default=1e-6)
    p.add_argument("--buildings", type=Path)
    p.add_argument("--channel-depth", action="store_true")
    return p.parse_args(argv)


def run(a, log=print):
    if (a.crs is None) == (a.rasters is None):
        raise PrepError("give exactly one of --crs and --rasters (a plotfile carries no "
                        "coordinate system)")
    if not math.isfinite(a.wet_depth) or a.wet_depth < 0.0:
        raise PrepError(f"--wet-depth must be finite and at least 0 (got {a.wet_depth!r})")
    ref, datum = fm.read_rasters_record(a.rasters) if a.rasters is not None else (None, None)
    crs = ref.crs if ref is not None else a.crs
    check_metric_crs(crs, "--crs" if ref is None else f"--rasters {a.rasters}: crs")
    head, fields = plotfile.read(a.plotfile)
    missing = [v for v in fm.NEEDED if v not in fields]
    if missing:
        raise PrepError(f"{a.plotfile}: no {', '.join(missing)} (run with flume.flood_maps = 1)")
    if a.channel_depth and fm.CHANNEL not in fields:
        raise PrepError(f"--channel-depth: {a.plotfile} has no {fm.CHANNEL} (a run with "
                        f"flume.channels.names writes it)")
    grid = fm.plotfile_grid(a.plotfile, head, crs)
    if ref is not None and not fm.same_grid(grid, fm.MapGrid.of(ref), head["real_size"]):
        raise PrepError(f"{a.plotfile}: {grid.nx} x {grid.ny} cells of {grid.dx!r} by "
                        f"{grid.dy!r} m from ({grid.x0!r}, {grid.y0!r}), not the grid of "
                        f"--rasters {a.rasters}")
    roof = (fm.read_buildings(a.buildings, grid, head["real_size"])
            if a.buildings is not None else None)
    try:
        arrays, wet = fm.maps(fields, a.wet_depth, roof, a.channel_depth)
    except PrepError as e:
        raise PrepError(f"{a.plotfile}: {e}")
    if a.out.exists() and not a.out.is_dir():
        raise PrepError(f"--out {a.out}: not a directory")
    try:
        a.out.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--out {a.out}: {e}")
    tag = {"source": str(a.plotfile.resolve()), "time_s": repr(head["time"]),
           "written_by": "tools/export_flood_maps.py"}
    if datum is not None:
        tag["bed_vertical_datum"] = datum
    rec = [f"date {dt.date.today().isoformat()}", f"plotfile {a.plotfile.resolve()}",
           f"time_s {head['time']!r}", f"crs {grid.crs}", f"x0 {grid.x0!r}", f"y0 {grid.y0!r}",
           f"x1 {grid.x1!r}", f"y1 {grid.y1!r}", f"nx {grid.nx}", f"ny {grid.ny}",
           f"dx {grid.dx!r}", f"dy {grid.dy!r}",
           *([f"bed_vertical_datum {datum}"] if datum is not None else []),
           f"wet_depth_m {a.wet_depth!r}", f"nodata {fm.NODATA!r}",
           *([f"buildings {a.buildings.resolve()}", f"building_cells {int(roof.sum())}"]
             if roof is not None else []),
           *fm.summary(arrays, wet, grid),
           "maps " + " ".join(f"{n}.tif" for n in arrays)]
    fm.write(a.out, grid, arrays, tag, "\n".join(rec) + "\n")
    log(f"export_flood_maps.py: {len(arrays)} maps of {a.plotfile} at {head['time']:g} s, "
        f"{int(wet.sum())} wet cells: {a.out}")
    return arrays


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        run(a)
    except PrepError as e:
        sys.exit(f"export_flood_maps.py: {e}")


if __name__ == "__main__":
    main()
