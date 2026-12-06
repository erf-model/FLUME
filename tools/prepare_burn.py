#!/usr/bin/env python3
"""Write the burn severity grid of a FLUME run from an observed severity map.

usage: prepare_burn.py --crs EPSG:26911 --lower X0 Y0 --cells NX NY --cell DX
                       --out DIR --severity FILE --source mtbs|barc|dnbr
                       [--class-map CSV] [--thresholds T1 T2 T3] [--var V]

Writes burn_severity.asc, the class of every cell of the run's grid (NX x
NY cells of DX m from (X0, Y0) in --crs, a projected system in metres) for
flume.burn.severity_file: 0 unburned, 1 low, 2 moderate, 3 high. Also
burn.inputs (the FLUME key that names it, and a line to set
flume.burn.table) and burn.txt (the source, how it was read and the cells
of each class). Every file is written as a .part file first: a run that
stops before the three are written changes no file of --out. The old
burn.txt is then removed and the parts renamed, burn.txt last, so a
burn.txt is there only beside a complete set.

--severity is any raster GDAL reads (GeoTIFF and others), in any projected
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

On a grid finer than the raster each cell takes the class of the raster
cell that holds its centre (FLUME's rule); on a coarser grid the class
that covers the largest part of it. A grid cell outside the raster, on
its no-data value or on a refused code stops the run.
See tools/README.md.
"""
import argparse
import datetime as dt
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
    return p.parse_args(argv)


def check(a):
    """Options that belong to one source only."""
    if a.source == "barc" and a.class_map is None:
        raise PrepError("--source barc needs --class-map (code,class): the BAER pages do not "
                        "state the pixel values of the BARC classes, so none are built in")
    if a.source != "barc" and a.class_map is not None:
        raise PrepError(f"--class-map is for --source barc, not {a.source}")
    if a.source == "dnbr" and a.thresholds is None:
        raise PrepError("--source dnbr needs --thresholds T1 T2 T3 (no thresholds are "
                        "built in)")
    if a.source != "dnbr" and a.thresholds is not None:
        raise PrepError(f"--thresholds is for --source dnbr, not {a.source}")
    if a.var is not None and not a.var.strip():
        raise PrepError("--var must not be empty")
    for opt, path in (("--severity", a.severity), ("--class-map", a.class_map)):
        if path is not None and not path.is_file():
            why = "not a file" if path.exists() else "no such file"
            raise PrepError(f"{opt} {path}: {why}")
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
    thresholds = burn.check_thresholds(a.thresholds) if a.thresholds is not None else None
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
    else:
        report.append("thresholds " + " ".join(repr(v) for v in thresholds) + "\n")
    kind = "class" if a.source == "dnbr" else "code"
    inside = burn.raster_inside(grid, src, a.source, thresholds, a.var)
    report.append("".join(f"raster_cells_inside {kind} {k} cells {n}\n"
                          for k, n in sorted(inside.items())))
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
