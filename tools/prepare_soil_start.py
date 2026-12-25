#!/usr/bin/env python3
"""Write the starting water of FLUME's soil stores from the rain of the weeks before a storm.

usage: prepare_soil_start.py --crs EPSG:26913 --lower X0 Y0 --cells NX NY --cell DX
                             --rain DIR/rain/index.txt [--stop-time S] --out DIR
                             --capacity V|ASC --percolation V|ASC
                             --return-time V|ASC --deep-fraction V|ASC
                             [--evaporation E [--depletion-fraction P]]
                             [--returned leaves|soaks] [--max-infiltration V|ASC]
                             [--step S] [--tolerance MM]

Writes soil_initial.asc and soil_lower_initial.asc (mm, on the run's grid:
NX x NY cells of DX m from (X0, Y0) in --crs, a projected system in metres)
for flume.soil_water.initial_file and flume.soil_water.lower_initial_file;
soil_start.inputs (the FLUME keys that name them) and soil_start.txt (the
record). soil_start.txt is written last: it is there only when the set is
complete.

--rain is the index of the rain before the storm, as tools/prepare_rain.py
writes it (AORC, MRMS, NetCDF) with --start some weeks earlier and --end at
the start of the storm run; its cells may be larger than the run's
(--rain-cell). Each grid holds until the next; the rain ends at the last
time of the index, or at --stop-time (s).

--capacity (mm), --percolation (mm/h), --return-time (h) and
--deep-fraction are those of the storm run, each one value or an ESRI ASCII
grid, with the ranges of the flume.soil_water keys of the same names.
--evaporation (mm/h, default 0) and --depletion-fraction (0 to 1) are
flume.evaporation.rate and flume.soil_water.depletion_fraction.
--returned says where the water goes that the lower store returns to the
surface: leaves (default) takes it away to the creek, soaks keeps it on its
cell, where it evaporates or soaks in again, as in FLUME on closed, flat
ground. With soaks and no deep fraction the water of the start leaves by
evaporation only, so weeks of rain do not set the start.
--max-infiltration (mm/h) is the most water the ground takes; without it all
the rain soaks in where the soil has room.

The stores are stepped as flume.soil_water.type = column steps them, in
steps of at most --step seconds (default 900), from an empty and from a full
soil layer. Where the two still differ by more than --tolerance mm (default
1) in a cell, the rain is too short to set the start, and the tool stops.
What it writes is the run from empty. The lower store starts empty in both:
the part of any earlier water still in it, e^(-t / return time), is
lower_store_memory_max in soil_start.txt.
See tools/README.md.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import soilstart  # noqa: E402
from flume_prep.files import temporary  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402

#: The soil options: (name, unit, lowest, is the lowest allowed, highest).
SOIL = (("capacity", "mm", 0.0, True, math.inf), ("percolation", "mm/h", 0.0, True, math.inf),
        ("return-time", "h", 0.0, False, math.inf), ("deep-fraction", "", 0.0, True, 1.0),
        ("max-infiltration", "mm/h", 0.0, True, math.inf))


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_soil_start.py",
                                description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--rain", type=Path, required=True, metavar="INDEX")
    p.add_argument("--stop-time", type=float, metavar="S")
    p.add_argument("--out", type=Path, required=True)
    for name, *_ in SOIL:
        p.add_argument(f"--{name}", required=name != "max-infiltration", metavar="V|ASC")
    p.add_argument("--returned", choices=("leaves", "soaks"), default="leaves")
    p.add_argument("--evaporation", type=float, default=0.0, metavar="E")
    p.add_argument("--depletion-fraction", type=float, metavar="P")
    p.add_argument("--step", type=float, default=900.0, metavar="S")
    p.add_argument("--tolerance", type=float, default=1.0, metavar="MM")
    return p.parse_args(argv)


def check(a):
    def number(opt, v, ok, rule):
        if v is not None and not (math.isfinite(v) and ok(v)):
            raise PrepError(f"{opt} {v!r}: must be {rule}")
    number("--stop-time", a.stop_time, lambda v: v > 0.0, "finite and above 0")
    number("--evaporation", a.evaporation, lambda v: v >= 0.0, "finite and at least 0")
    number("--depletion-fraction", a.depletion_fraction, lambda v: 0.0 <= v <= 1.0,
           "from 0 to 1")
    number("--step", a.step, lambda v: v > 0.0, "finite and above 0")
    number("--tolerance", a.tolerance, lambda v: v >= 0.0, "finite and at least 0")
    if a.depletion_fraction is not None and not a.evaporation > 0.0:
        raise PrepError("--depletion-fraction needs --evaporation above 0")
    if a.evaporation > 0.0 and a.depletion_fraction is None and a.returned == "leaves":
        raise PrepError("--evaporation has nothing to act on: with --returned leaves only the "
                        "soil layer dries, and that needs --depletion-fraction")
    if a.out.exists() and not a.out.is_dir():
        raise PrepError(f"--out {a.out}: an existing file, not a directory")
    if '"' in str(a.out.resolve()):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME "
                        f"deck")


def soil_grid(text, grid, name, unit, low, low_ok, high):
    """An option of SOIL on the cells of the run, from its value or its grid."""
    opt = f"--{name}"
    try:
        v = np.full(grid.shape, float(text))
    except ValueError:
        x, y = grid.centres()
        v = soilstart.raster_on(*soilstart.read_raster(Path(text), opt), x, y,
                                f"{opt} {text}")
    if not (np.isfinite(v).all() and (v >= low if low_ok else v > low).all()
            and (v <= high).all()):
        rule = f"finite, {'at least' if low_ok else 'above'} {low:g}"
        rule += f" and at most {high:g}" if math.isfinite(high) else ""
        raise PrepError(f"{opt} {text}: must be {rule}{f' ({unit})' if unit else ''} in "
                        f"every cell; it is from {v.min():g} to {v.max():g}")
    return v


def summary(a, name):
    return (f"{name}_min {float(a.min()):.6g}\n{name}_mean {float(a.mean()):.6g}\n"
            f"{name}_max {float(a.max()):.6g}\n")


def run(a):
    check(a)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    q = {s[0]: soil_grid(getattr(a, s[0].replace("-", "_")), grid, *s)
         for s in SOIL if getattr(a, s[0].replace("-", "_")) is not None}
    index = soilstart.read_index(a.rain.resolve())
    stop = index[-1][0] if a.stop_time is None else a.stop_time
    if not stop > 0.0:
        raise PrepError(f"--rain {a.rain}: one time only; give --stop-time, how long it rains")
    soil = soilstart.parameters(q["capacity"], q["percolation"], q["return-time"],
                                q["deep-fraction"], a.evaporation, a.depletion_fraction,
                                q.get("max-infiltration"), a.returned == "leaves")
    x, y = grid.centres()

    def rain_of(path):
        v = soilstart.raster_on(*soilstart.read_raster(path, "--rain"), x, y, f"--rain {path}")
        if v.min() < 0.0:
            raise PrepError(f"--rain {path}: a rate below 0")
        return v * soilstart.MM / soilstart.HOUR

    empty, full = soilstart.spin(soil, index, stop, a.step, rain_of)
    # The water returned in the last step is still on the surface: it goes
    # back to the lower store, so none is lost.
    s, g = empty.s / soilstart.MM, (empty.g + empty.film) / soilstart.MM
    gap = np.maximum(full.s - empty.s, full.g + full.film - empty.g - empty.film) / soilstart.MM
    memory = np.exp(-stop / (q["return-time"] * soilstart.HOUR))
    if gap.max() > a.tolerance:
        raise PrepError(
            f"the runs from an empty and from a full soil layer still differ by up to "
            f"{gap.max():.3g} mm after {stop / 86400.0:.3g} days, above --tolerance "
            f"{a.tolerance:g}: the rain before the storm is too short to set the start. Give "
            f"--rain from an earlier start")

    today = dt.date.today().isoformat()
    out = a.out.resolve()
    record = (f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\n"
              f"nx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"
              f"rain {a.rain.resolve()}\nrain_seconds {stop:.10g}\nstep {a.step:.10g}\n"
              + "".join(f"{k.replace('-', '_')} {getattr(a, k.replace('-', '_'))}\n" for k in q)
              + f"returned {a.returned}\nevaporation {a.evaporation!r}\n"
              f"depletion_fraction {a.depletion_fraction}\n"
              + summary(empty.rain / soilstart.MM, "rain_mm")
              + summary(empty.runoff / soilstart.MM, "runoff_mm")
              + summary(empty.evaporated / soilstart.MM, "evaporated_mm")
              + summary(empty.left / soilstart.MM, "left_mm")
              + summary(empty.deep / soilstart.MM, "deep_loss_mm")
              + summary(s, "initial_mm") + summary(g, "lower_initial_mm")
              + f"water_error_mm {empty.residual() / soilstart.MM:.3g}\n"
              f"empty_to_full_max_mm {gap.max():.6g}\n"
              f"lower_store_memory_max {memory.max():.6g}\n")
    deck = (f"# Written by tools/prepare_soil_start.py on {today}\n"
            f"flume.soil_water.initial_file = \"{out / 'soil_initial.asc'}\"\n"
            f"flume.soil_water.lower_initial_file = \"{out / 'soil_lower_initial.asc'}\"\n")
    out.mkdir(parents=True, exist_ok=True)
    names = ("soil_initial.asc", "soil_lower_initial.asc", "soil_start.inputs", "soil_start.txt")
    with temporary(out / names[0]) as p0, temporary(out / names[1]) as p1, \
            temporary(out / names[2]) as p2, temporary(out / names[3]) as p3:
        # Rounded down: FLUME stops on a layer with more water than it holds.
        write_asc(p0, np.floor(s * 1.0e6) / 1.0e6, grid, "%.6f")
        write_asc(p1, g, grid, "%.6f")
        p2.write_text(deck)
        p3.write_text(record)
        # soil_start.txt last: it is the record that the set is complete
        (out / names[3]).unlink(missing_ok=True)
        for part, name in zip((p0, p1, p2, p3), names):
            part.replace(out / name)
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_soil_start.py: {e}")
    print((out / "soil_start.txt").read_text(), end="")


if __name__ == "__main__":
    main()
