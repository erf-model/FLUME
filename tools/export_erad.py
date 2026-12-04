#!/usr/bin/env python3
"""Write the water level and speed at FLUME assets as ERAD flood input.

usage: export_erad.py --crs EPSG:26915 --lower X0 Y0 --cells NX NY --cell DX
                      --start 2024-06-22T00:00:00 --out FILE.geojson
                      (--run DIR [--gauges NAME ...] | --plotfiles PLT ... --assets FILE)
                      [--peak] [--wet-depth H] [--label NAME] [--hazard-system FILE]

The grid options are those of prepare_rasters.py: the run's grid in --crs,
a projected system in metres. --start is the date and time of time 0 of the
run (ISO 8601). ERAD's engine stores timestamps without a time zone, so a
start with an offset (Z, +00:00, -05:00) is written in UTC without the
offset; a start without one is written as given. Give every hazard of one
ERAD system in the same convention (UTC is safest).

Values come from one of two sources:

--run: the gauge files gauge_<name>.txt in the run directory (all of them,
or those of --gauges), one record at every line of the water-balance log.

--plotfiles with --assets: the cell that holds each asset of --assets (a
CSV file with a header holding name, lon and lat in degrees, WGS 84), read
from each plotfile, one record per plotfile, in time order.

Each cell with an asset or gauge is one ERAD flood area: the cell as a
polygon in lon/lat, its surface elevation (m on the run's vertical datum)
and its speed sqrt(u^2 + v^2) (m/s). A cell is left out of a time when its
depth is not above --wet-depth (m, default 1e-6, the default of
flume.dry_depth; give the run's flume.dry_depth), so ERAD finds no flood at
its assets then. Without --peak there is one flood model per record; with
--peak a single one at the last record, each cell at the largest surface
elevation and the largest speed of its wet records (each at its own time).

--out is a GeoJSON FeatureCollection, one Feature per area and time, with
the ERAD fields water_elevation_m and water_velocity_mps and, beside them,
the cell's depth_m and bed_m. --hazard-system FILE also writes ERAD's own
HazardSystem JSON (needs the erad package, Python 3.10 or later). ERAD
computes the depth from its own ground elevation, not FLUME's bed: see
tools/README.md.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import erad_export as ex  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="export_erad.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", type=float, nargs=2, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", type=int, nargs=2, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True)
    p.add_argument("--start", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--run", type=Path)
    p.add_argument("--gauges", nargs="+", metavar="NAME")
    p.add_argument("--plotfiles", type=Path, nargs="+", metavar="PLT")
    p.add_argument("--assets", type=Path)
    p.add_argument("--peak", action="store_true")
    p.add_argument("--wet-depth", type=float, default=1e-6)
    p.add_argument("--label", default="flume")
    p.add_argument("--hazard-system", type=Path)
    return p.parse_args(argv)


def run(a, log=print):
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    try:
        # a trailing Z for UTC, which fromisoformat takes only from Python 3.11
        start = dt.datetime.fromisoformat(a.start[:-1] + "+00:00" if a.start.endswith("Z")
                                          else a.start)
    except ValueError:
        raise PrepError(f"--start '{a.start}' is not an ISO 8601 date and time")
    if not math.isfinite(a.wet_depth) or a.wet_depth < 0.0:
        raise PrepError(f"--wet-depth must be finite and at least 0 (got {a.wet_depth!r})")
    if not a.label.strip():
        raise PrepError("--label must not be empty")
    if (a.run is None) == (a.plotfiles is None):
        raise PrepError("give exactly one of --run and --plotfiles")
    if a.run is not None:
        if a.assets is not None:
            raise PrepError("--assets goes with --plotfiles, not --run")
        if a.gauges is not None:
            if len(set(a.gauges)) != len(a.gauges):
                raise PrepError("--gauges names a gauge twice")
            files = [a.run / f"gauge_{n}.txt" for n in a.gauges]
            for f in files:
                if not f.is_file():
                    raise PrepError(f"--gauges: no {f}")
        else:
            files = sorted(a.run.glob("gauge_*.txt"))
            if not files:
                raise PrepError(f"--run {a.run}: no gauge_<name>.txt")
        cells = ex.merge_gauges([ex.read_gauge(f, grid) for f in files])
        source = f"gauges {', '.join(n for c in cells for n in c.names)} of {a.run}"
    else:
        if a.gauges is not None:
            raise PrepError("--gauges goes with --run, not --plotfiles")
        if a.assets is None:
            raise PrepError("--plotfiles needs --assets")
        assets = ex.read_assets(a.assets, grid)
        cells = ex.sample_plotfiles(a.plotfiles, assets, grid, a.wet_depth)
        source = f"{len(a.plotfiles)} plotfile(s) from {a.plotfiles[0]}, assets of {a.assets}"
    models, on_edge = ex.areas(cells, grid, start, a.wet_depth, a.peak)
    meta = {"source": source, "crs": grid.crs, "start": start.isoformat(), "label": a.label,
            "peak": a.peak, "wet_depth_m": a.wet_depth,
            "assets_on_a_cell_edge": on_edge}
    for opt, path in (("--out", a.out), ("--hazard-system", a.hazard_system)):
        if path is not None and (path.is_dir() or not path.parent.is_dir()):
            raise PrepError(f"{opt} {path}: a directory, or its directory does not exist")
    if a.hazard_system is not None and a.hazard_system.resolve() == a.out.resolve():
        raise PrepError("--hazard-system and --out name the same file")
    # the HazardSystem first: a failure there leaves no new GeoJSON
    system = ex.hazard_system(models, a.label) if a.hazard_system is not None else None
    if system is not None:
        try:
            system.to_json(a.hazard_system, overwrite=True)
        except Exception as e:
            raise PrepError(f"--hazard-system {a.hazard_system}: ERAD could not write it ({e})")
    ex.write_json(a.out, ex.geojson(models, meta))
    n_areas = sum(len(m[2]) for m in models)
    log(f"export_erad.py: {len(cells)} cell(s), {len(models)} time(s), {n_areas} wet area(s): "
        f"{a.out}" + (f" and {a.hazard_system}" if system is not None else ""))
    if on_edge:
        log(f"  note: {', '.join(on_edge)} on the edge of its cell in lon/lat; ERAD may not "
            f"find it inside the area")
    return models


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        run(a)
    except PrepError as e:
        sys.exit(f"export_erad.py: {e}")


if __name__ == "__main__":
    main()
