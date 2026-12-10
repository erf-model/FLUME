#!/usr/bin/env python3
"""Write the Green-Ampt starting moisture deficit of a FLUME run from National Water Model soil moisture.

usage: prepare_moisture.py --crs EPSG:26913 --lower X0 Y0 --cells NX NY --cell DX
                           --out DIR
                           (--moisture FILE | --download --data DIR
                                              --source operational|retrospective
                                              --time 2013-09-12T00:00Z)
                           (--porosity P | --porosity-file ASC
                            | --porosity-table CSV --soil DIR)
                           [--depth D] [--wet-as-saturated]

Writes deficit.asc, the starting moisture deficit theta_d = porosity - theta_i
of every cell of the run's grid (NX x NY cells of DX m from (X0, Y0) in
--crs, a projected system in metres) for
flume.infiltration.green_ampt.deficit_file. Also moisture.inputs (the FLUME
key that names it) and moisture.txt (the source, its valid time and the
range of every field). Every file is written as a .part file first and
renamed at the end, moisture.txt last: moisture.txt is there only when
the three files are a complete set, and a run that stops before the
renaming changes no file of --out.

theta_i is SOIL_M of an NWM land file (volumetric soil moisture of the
Noah-MP model, m3 m-3, 1 km cells, 4 layers of 0.1, 0.3, 0.6 and 1.0 m), the
mean over the top --depth metres (default 0.1, the top layer; at most 2.0),
weighted by the part of each layer above it. Each grid cell takes the NWM
cell that holds its centre. A grid cell outside the file or on NWM's
no-data stops.

--moisture FILE  a land file of your own: operational (analysis_assim land)
                 or retrospective (LDASOUT), any time.
--download       fetch the file valid at --time (UTC) into --data, or reuse
                 the one there after checking its valid time:
                 --source operational   hourly, from 2025-01-01 as read on
                                        2026-12-10 (noaa-nwm-pds, called a
                                        rolling four-week archive)
                 --source retrospective every 3 h, 1979-02-01 to 2023-02-01
                 (noaa-nwm-retrospective-3-0-pds). Files are 130 to 180 MB.

The porosity is yours, none is built in: one value (--porosity), an ESRI
ASCII grid on the run's grid (--porosity-file), or a CSV key,porosity
(--porosity-table) over soil.asc and soil_keys.txt that
tools/prepare_rasters.py --soil wrote in --soil DIR. Each above 0 and at
most 1. A cell whose NWM moisture is above its porosity stops; with
--wet-as-saturated it starts saturated (deficit 0) and is counted in
moisture.txt.
See tools/README.md.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import moisture  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_moisture.py",
                                description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--moisture", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--data", type=Path)
    p.add_argument("--source", choices=moisture.SOURCES)
    p.add_argument("--time")
    p.add_argument("--porosity", type=float)
    p.add_argument("--porosity-file", type=Path)
    p.add_argument("--porosity-table", type=Path)
    p.add_argument("--soil", type=Path)
    p.add_argument("--depth", type=float, default=0.1)
    p.add_argument("--wet-as-saturated", action="store_true")
    return p.parse_args(argv)


def check(a):
    if a.download:
        if a.moisture is not None:
            raise PrepError("--moisture and --download do not go together")
        for opt, v in (("--data", a.data), ("--source", a.source), ("--time", a.time)):
            if v is None:
                raise PrepError(f"--download needs {opt}")
        if a.data.exists() and not a.data.is_dir():
            raise PrepError(f"--data {a.data}: an existing file, not a directory")
    else:
        if a.moisture is None:
            raise PrepError("give --moisture FILE, or --download with --data, --source "
                            "and --time")
        for opt, v in (("--data", a.data), ("--source", a.source), ("--time", a.time)):
            if v is not None:
                raise PrepError(f"{opt} is for --download")
        if not a.moisture.is_file():
            raise PrepError(f"--moisture {a.moisture}: "
                            f"{'not a file' if a.moisture.exists() else 'no such file'}")
    if a.porosity is not None and not (math.isfinite(a.porosity) and 0.0 < a.porosity <= 1.0):
        raise PrepError(f"--porosity {a.porosity!r}: must be above 0 and at most 1")
    moisture.weights(a.depth)
    if a.out.exists() and not a.out.is_dir():
        raise PrepError(f"--out {a.out}: an existing file, not a directory")
    if '"' in str(a.out.resolve()):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME "
                        f"deck")


def fetch(a, log=print):
    """The local NWM file: downloaded, or the one in --data for the same time."""
    t = moisture.utc_time(a.time)
    url = moisture.url_of(a.source, t)
    data = a.data.resolve()
    data.mkdir(parents=True, exist_ok=True)
    path = data / moisture.file_name(a.source, t)
    if not path.is_file():
        moisture.download(url, path, log)
    return path, url, t


def summary(a, name):
    return (f"{name}_min {float(a.min()):.6g}\n{name}_mean {float(a.mean()):.6g}\n"
            f"{name}_max {float(a.max()):.6g}\n")


def run(a, log=print):
    check(a)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    url = want = None
    # The porosity and the coverage first: a mistake stops before a download.
    phi, how = moisture.porosity_grid(
        grid, a.porosity, a.porosity_file and a.porosity_file.resolve(),
        a.porosity_table and a.porosity_table.resolve(), a.soil and a.soil.resolve())
    if a.download:
        moisture.check_coverage(grid)
        src, url, want = fetch(a, log)
    else:
        src = a.moisture.resolve()
    try:
        theta, rec = moisture.read(grid, src, a.depth)
    except PrepError as e:
        if want is None:
            raise
        raise PrepError(f"{e}; if this file in --data is damaged, remove it and run again")
    if want is not None and rec["valid_time"] != want:
        raise PrepError(f"--data {src}: valid at {rec['valid_time']:%Y-%m-%dT%H:%MZ}, not "
                        f"{want:%Y-%m-%dT%H:%MZ}; remove it and run again")
    d, wet = moisture.deficit(theta, phi, a.wet_as_saturated)

    today = dt.date.today().isoformat()
    out = a.out.resolve()
    report = [f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\n"
              f"nx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"
              f"moisture_file {src}\n"]
    if url is not None:
        report.append(f"moisture_source NWM {a.source}\nmoisture_url {url}\n")
    report.append(f"moisture_variable {moisture.VARIABLE}\n"
                  f"moisture_method {rec['how']}; the NWM cell holding each cell centre\n"
                  f"moisture_valid_time {rec['valid_time']:%Y-%m-%dT%H:%MZ}\n"
                  f"nwm_version {rec['version']}\n"
                  f"nwm_cells {rec['nwm_cells']}\n"
                  f"depth {a.depth!r}\n"
                  "layer_thickness " + " ".join(f"{z:g}" for z in moisture.LAYERS) + "\n"
                  "layer_weight " + " ".join(f"{w:.6g}" for w in rec["weights"]) + "\n"
                  + "".join(f"layer {k} moisture_min {lo:.6g} moisture_max {hi:.6g}\n"
                            for k, lo, hi in rec["layer_ranges"])
                  + f"porosity {how}\n"
                  + summary(theta, "moisture") + summary(phi, "porosity")
                  + summary(d, "deficit")
                  + f"cells_wetter_than_porosity {wet}"
                  + (" (started saturated, --wet-as-saturated)\n" if wet else "\n"))
    deck = (f"# Written by tools/prepare_moisture.py on {today}\n"
            "flume.infiltration.type = green_ampt\n"
            f"flume.infiltration.green_ampt.deficit_file = \"{out / 'deficit.asc'}\"\n"
            "# set flume.infiltration.green_ampt.conductivity and .suction (or their _file)\n")

    out.mkdir(parents=True, exist_ok=True)
    names = ("deficit.asc", "moisture.inputs", "moisture.txt")
    parts = {n: out / (n + ".part") for n in names}
    try:
        write_asc(parts["deficit.asc"], d, grid, "%.6f")
        parts["moisture.inputs"].write_text(deck)
        parts["moisture.txt"].write_text("".join(report))
        # moisture.txt last: it is the record that the set is complete
        (out / "moisture.txt").unlink(missing_ok=True)
        for n in names:
            parts[n].replace(out / n)
    except BaseException:
        for part in parts.values():
            part.unlink(missing_ok=True)
        raise
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_moisture.py: {e}")
    print((out / "moisture.txt").read_text(), end="")


if __name__ == "__main__":
    main()
