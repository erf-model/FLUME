#!/usr/bin/env python3
"""Write the gridded rain of a FLUME run from NOAA MRMS radar rain.

usage: prepare_rain.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                       --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM
                       --data DIR [--download] --out DIR
                       [--product MultiSensor_QPE_01H_Pass2|RadarOnly_QPE_15M|PrecipRate]
                       [--rain-cell M]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, a projected system in metres, as for prepare_rasters.py. Time 0 of
the run is --start (UTC); the rain ends at --end.

--download fetches the MRMS files of (start, end] from the NOAA Open Data
Dissemination bucket on AWS into DIR/<product>/, keeping any file already
there. Without it the files must be in DIR/<product>/ under their MRMS
names, .grib2.gz or .grib2.

The out directory receives rain/index.txt and one ESRI ASCII grid of the
rate (mm/h) per file, on cells of --rain-cell m (default DX) from the run's
corner, then rain.inputs (the FLUME keys) and rain.txt (the sources, the
times and the depths). See tools/README.md.
"""
import argparse
import datetime as dt
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import mrms  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402

DEFAULT_PRODUCT = "MultiSensor_QPE_01H_Pass2"


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_rain.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--start", required=True)
    p.add_argument("--end", required=True)
    p.add_argument("--product", default=DEFAULT_PRODUCT)
    p.add_argument("--rain-cell", type=float)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def run(a, log=print):
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    rain, k = mrms.rain_grid(grid, a.rain_cell)
    product = a.product
    start = mrms.parse_time(a.start, "--start")
    end = mrms.parse_time(a.end, "--end")
    times = mrms.file_times(product, start, end)
    step = mrms.PRODUCTS[product][0]
    folder = a.data.resolve() / product
    out = a.out.resolve()

    files, fetched = {}, 0
    for t in times:
        p = mrms.local_file(folder, product, t)
        if p is None and a.download:
            folder.mkdir(parents=True, exist_ok=True)
            p = folder / mrms.file_name(product, t)
            log(f"MRMS {product} {t:%Y-%m-%d %H:%M} UTC")
            mrms.download(product, t, p)
            fetched += 1
        files[t] = p
    missing = [t for t, p in files.items() if p is None]
    if missing:
        listed = ", ".join(f"{t:%Y-%m-%dT%H:%M}" for t in missing[:5])
        raise PrepError(f"--data {folder}: no {product} file for {len(missing)} of "
                        f"{len(times)} times ({listed}{', ...' if len(missing) > 5 else ''}); "
                        f"give --download or add them")

    _, tr, shape = mrms.read(files[times[0]], product, times[0])
    weights = mrms.Weights(rain, tr, shape)
    # the old outputs go first, and the grids are written into rain.part, which
    # becomes rain at the end: a run that stops leaves no index of two runs
    out.mkdir(parents=True, exist_ok=True)
    for old in (out / "rain.inputs", out / "rain.txt"):
        old.unlink(missing_ok=True)
    part = out / "rain.part"
    if part.exists():
        shutil.rmtree(part)
    part.mkdir()
    index = [f"# MRMS {product}, t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC\n"
             "# time (s)  grid of the rate (mm/h), held until the next time\n"]
    # the share of each rain cell inside the domain, for the mean depth over it
    fx = np.minimum(k, grid.nx - np.arange(rain.nx) * k) / k
    fy = np.minimum(k, grid.ny - np.arange(rain.ny) * k)[::-1] / k
    inside = fy[:, None] * fx[None, :]
    depth = np.zeros(rain.shape)
    peak = 0.0
    for t in times:
        vals, _, _ = mrms.read(files[t], product, t, weights)
        r = weights.apply(mrms.rate_of(vals, product), files[t].name)
        t0 = t - dt.timedelta(seconds=step)
        name = f"rain_{t0:%Y%m%d-%H%M%S}.asc"
        write_asc(part / name, r, rain, "%.6g")
        index.append(f"{int((t0 - start).total_seconds())} {name}\n")
        depth += r * (step / 3600.0)
        peak = max(peak, float(r.max()))
    write_asc(part / "rain_end.asc", np.zeros(rain.shape), rain, "%g")
    index.append(f"{int((end - start).total_seconds())} rain_end.asc   # no rain after --end\n")
    (part / "index.txt").write_text("".join(index))
    if (out / "rain").exists():
        shutil.rmtree(out / "rain")
    part.rename(out / "rain")

    today = dt.date.today().isoformat()
    (out / "rain.inputs").write_text(
        f"# Written by tools/prepare_rain.py on {today}\n"
        f"# MRMS {product}, t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC\n"
        "flume.rain.type = gridded\n"
        f"flume.rain.file = \"{out / 'rain' / 'index.txt'}\"\n"
        "# keep step: each grid is the mean rate of the interval that follows its time\n"
        "flume.rain.interpolation = step\n")
    source = f"local {folder}"
    if fetched:
        source += f", {fetched} of {len(times)} files downloaded from {mrms.BUCKET}"
    (out / "rain.txt").write_text(
        f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\nnx {grid.nx}\n"
        f"ny {grid.ny}\ncell {grid.cell!r}\nproduct {product}\nsource {source}\n"
        f"start {start:%Y-%m-%dT%H:%M:%S}Z\nend {end:%Y-%m-%dT%H:%M:%S}Z\nstep_s {step}\n"
        f"files {len(times)}\nrain_cell {rain.cell!r}\nrain_cells {rain.nx} {rain.ny}\n"
        f"rain_method exact area weights of the MRMS cells "
        f"({weights.n_edge} of {rain.nx * rain.ny} rain cells cut by an MRMS edge)\n"
        f"mrms_window cols {weights.col0} to {weights.col0 + weights.ncol - 1} "
        f"rows {weights.row0} to {weights.row0 + weights.nrow - 1}\n"
        f"depth_mean_mm {(depth * inside).sum() / inside.sum():.6g}\n"
        f"depth_max_mm {depth.max():.6g}\n"
        f"rate_max_mm_h {peak:.6g}\n")
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_rain.py: {e}")
    print((out / "rain.txt").read_text(), end="")


if __name__ == "__main__":
    main()
