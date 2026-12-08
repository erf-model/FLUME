#!/usr/bin/env python3
"""Write the burn severity grid of a FLUME run from a severity map or a FLARE run.

usage: prepare_burn.py --crs EPSG:26911 --lower X0 Y0 --cells NX NY --cell DX
                       --out DIR --severity FILE --source mtbs|barc|dnbr|flare
                       [--class-map CSV] [--thresholds T1 T2 T3] [--var V]
                       [--initial PLOTFILE --offset OX OY]

Writes burn_severity.asc, the class of every cell of the run's grid (NX x
NY cells of DX m from (X0, Y0) in --crs, a projected system in metres) for
flume.burn.severity_file: 0 unburned, 1 low, 2 moderate, 3 high. Also
burn.inputs (the FLUME key that names it, and a line to set
flume.burn.table) and burn.txt (the source, how it was read and the cells
of each class). Every file is written as a .part file first: a run that
stops before the three are written changes no file of --out. The old
burn.txt is then removed and the parts renamed, burn.txt last, so a
burn.txt is there only beside a complete set.

--severity is any raster GDAL reads (GeoTIFF and others; for --source flare
a fire plotfile directory), in any projected
coordinate system in metres, or a CF NetCDF file (--var names its
variable when it holds more than one). Only local files: nothing is
downloaded.

--source mtbs   the MTBS thematic severity (codes 0 to 6 of the MTBS FAQ):
                0 and 1 unburned, 2 low, 3 moderate, 4 high, 5 (increased
                greenness) unburned; a cell on code 6 (non-processing mask)
                stops.
--source barc   whole-number codes with --class-map, a CSV `code,class`
                (BARC4 or any other thematic map; no codes are built in).
                A code with a row is read even where the file tags it as
                no data.
--source dnbr   a continuous index (dNBR, RdNBR, BARC256) with --thresholds:
                below T1 class 0, below T2 class 1, below T3 class 2, else 3;
                a value on a threshold takes the higher class. In the
                raster's units; none are built in.
--source flare  a FLARE run: --severity is its last fire plotfile
                (erf.fire.plot_file) and --initial an earlier one, its first
                as a rule; each fire cell's fraction of fuel consumed,
                1 - w_end / w_0 of the variable fire_fuel_load (0 where
                w_0 = 0), is classed by --thresholds as for dnbr, with
                0 < T1 < T2 < T3 < 1. --offset OX OY (m) is the position of
                FLARE's model origin in --crs (0 0 when both use one frame).
                A grid cell outside the fire grid, a load that grew, or
                plotfiles on two fire grids stop the run.

On a grid finer than the raster each cell takes the class of the raster
cell that holds its centre (FLUME's rule); on a coarser grid the class
that covers the largest part of it. A grid cell outside the raster, on
its no-data value or on a refused code stops the run.
See tools/README.md.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import burn  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_burn.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--severity", type=Path, required=True)
    p.add_argument("--source", required=True, choices=burn.SOURCES)
    p.add_argument("--class-map", type=Path)
    p.add_argument("--thresholds", nargs=3, type=float, metavar=("T1", "T2", "T3"))
    p.add_argument("--var")
    p.add_argument("--initial", type=Path, metavar="PLOTFILE")
    p.add_argument("--offset", nargs=2, type=float, metavar=("OX", "OY"))
    return p.parse_args(argv)


def check(a):
    """Options that belong to one source only."""
    if a.source == "barc" and a.class_map is None:
        raise PrepError("--source barc needs --class-map (code,class): the BAER pages do not "
                        "state the pixel values of the BARC classes, so none are built in")
    if a.source != "barc" and a.class_map is not None:
        raise PrepError(f"--class-map is for --source barc, not {a.source}")
    if a.source in ("dnbr", "flare") and a.thresholds is None:
        raise PrepError(f"--source {a.source} needs --thresholds T1 T2 T3 (no thresholds are "
                        f"built in)")
    if a.source not in ("dnbr", "flare") and a.thresholds is not None:
        raise PrepError(f"--thresholds is for --source dnbr or flare, not {a.source}")
    flare = a.source == "flare"
    for opt, v in (("--initial", a.initial), ("--offset", a.offset)):
        if flare and v is None:
            raise PrepError(f"--source flare needs {opt}")
        if not flare and v is not None:
            raise PrepError(f"{opt} is for --source flare, not {a.source}")
    if flare and a.var is not None:
        raise PrepError(f"--var is not for --source flare (the variable is {burn.FLARE_VAR})")
    if flare and not all(math.isfinite(v) for v in a.offset):
        raise PrepError(f"--offset {a.offset[0]!r} {a.offset[1]!r}: two finite numbers")
    if a.var is not None and not a.var.strip():
        raise PrepError("--var must not be empty")
    for opt, path, folder in (("--severity", a.severity, flare), ("--initial", a.initial, True),
                              ("--class-map", a.class_map, False)):
        if path is not None and not (path.is_dir() if folder else path.is_file()):
            if folder:
                why = "not a plotfile directory" if path.exists() else "no such directory"
            else:
                why = "not a file" if path.exists() else "no such file"
            raise PrepError(f"{opt} {path}: {why}")
    if flare and a.initial.resolve() == a.severity.resolve():
        raise PrepError(f"--initial and --severity are the same plotfile {a.severity}")
    if a.out.exists() and not a.out.is_dir():
        raise PrepError(f"--out {a.out}: an existing file, not a directory")
    if '"' in str(a.out.resolve()):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME "
                        f"deck")


def run(a):
    check(a)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    src = a.severity.resolve()
    class_map = burn.read_class_map(a.class_map) if a.class_map is not None else None
    check_t = burn.check_fractions if a.source == "flare" else burn.check_thresholds
    thresholds = check_t(a.thresholds) if a.thresholds is not None else None
    if a.source == "flare":
        cls, how, fire = burn.flare_classes(grid, src, a.initial.resolve(), a.offset, thresholds)
    else:
        cls, how = burn.classes(grid, src, a.source, class_map, thresholds, a.var)

    today = dt.date.today().isoformat()
    out = a.out.resolve()
    report = [f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\n"
              f"nx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"
              f"severity_source {a.source}\nseverity_file {src}\n"]
    if a.var is not None:
        report.append(f"severity_var {a.var}\n")
    report.append(f"severity_method {how}\n")
    if a.source == "mtbs":
        report.append("mtbs_codes https://www.mtbs.gov/faqs\n"
                      + "".join(f"mtbs_code {k} ({burn.MTBS_LABELS[k]}) class {c}\n"
                                for k, c in sorted(burn.MTBS_CLASSES.items())))
    elif a.source == "barc":
        report.append(f"class_map {a.class_map.resolve()}\n"
                      + "".join(f"code {k} class {c}\n" for k, c in sorted(class_map.items())))
    elif a.source == "flare":
        (fx, fy), (fdx, fdy), (fnj, fni) = fire["lo"], fire["cell"], fire["shape"]
        report.append(f"flare_initial {a.initial.resolve()}\n"
                      f"flare_time_initial {fire['time_initial']!r}\n"
                      f"flare_time_final {fire['time_final']!r}\n"
                      f"flare_variable {burn.FLARE_VAR}\n"
                      "flare_measure fraction consumed 1 - w_end/w_0 (0 where w_0 = 0)\n"
                      f"flare_cells {fni} {fnj}\nflare_cell {fdx!r} {fdy!r}\n"
                      f"flare_lower {fx!r} {fy!r}\n"
                      f"offset {a.offset[0]!r} {a.offset[1]!r}\n"
                      f"flare_cells_no_fuel {fire['no_fuel']}\n"
                      "thresholds " + " ".join(repr(v) for v in thresholds) + "\n")
    else:
        report.append("thresholds " + " ".join(repr(v) for v in thresholds) + "\n")
    if a.source == "flare":
        inside, cells = fire["inside"], "flare_cells_inside class"
    else:
        inside = burn.raster_inside(grid, src, a.source, thresholds, a.var)
        cells = "raster_cells_inside " + ("class" if a.source == "dnbr" else "code")
    report.append("".join(f"{cells} {k} cells {n}\n" for k, n in sorted(inside.items())))
    count = np.bincount(cls.ravel(), minlength=burn.N_CLASSES)
    report.append("".join(f"class {c} ({burn.CLASS_NAMES[c]}) cells {int(n)}\n"
                          for c, n in enumerate(count)))
    deck = (f"# Written by tools/prepare_burn.py on {today}\n"
            f"flume.burn.severity_file = \"{out / 'burn_severity.asc'}\"\n"
            "# the factors of each class (Docs/sphinx_doc/InputFiles.rst, burn table)\n"
            "flume.burn.table = SET_BURN_TABLE\n")

    out.mkdir(parents=True, exist_ok=True)
    names = ("burn_severity.asc", "burn.inputs", "burn.txt")
    parts = {n: out / (n + ".part") for n in names}
    try:
        write_asc(parts["burn_severity.asc"], cls, grid, "%d")
        parts["burn.inputs"].write_text(deck)
        parts["burn.txt"].write_text("".join(report))
        # burn.txt last: it is the record that the set is complete
        (out / "burn.txt").unlink(missing_ok=True)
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
        sys.exit(f"prepare_burn.py: {e}")
    print((out / "burn.txt").read_text(), end="")


if __name__ == "__main__":
    main()
