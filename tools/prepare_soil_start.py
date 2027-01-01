#!/usr/bin/env python3
"""Write the starting water of FLUME's soil stores from the rain of the weeks before a storm.

usage: prepare_soil_start.py --crs EPSG:26913 --lower X0 Y0 --cells NX NY --cell DX
                             --rain DIR/rain/index.txt [--stop-time S] --out DIR
                             --capacity V|ASC --percolation V|ASC
                             --return-time V|ASC --deep-fraction V|ASC
                             [--evaporation E | --evaporation-file FILE]
                             [--depletion-fraction P] [--longest-hold S]
                             [--returned leaves|soaks] [--max-infiltration V|ASC]
                             [--step S] [--tolerance MM]

Writes soil_initial.asc and soil_lower_initial.asc (mm, on the run's grid:
NX x NY cells of DX m from (X0, Y0) in --crs, a projected system in metres)
for flume.soil_water.initial_file and flume.soil_water.lower_initial_file;
soil_capacity.asc when --capacity is a grid (the capacity used, on the run's
cells); soil_start.inputs (the FLUME keys that name them) and soil_start.txt
(the record), written last: it is there only when the set is complete. Give
soil_start.inputs to FLUME after the deck's own soil keys, so that it wins,
and leave flume.soil_water.initial out of the deck.

--rain is the index of the rain before the storm, as tools/prepare_rain.py
writes it (AORC, MRMS, NetCDF) with --start some weeks earlier and --end at
the start of the storm run; its cells may be larger than the run's
(--rain-cell), and are averaged over each run cell as FLUME does. Each grid
holds until the next; the rain ends at the last
time of the index, or at --stop-time (s).

--capacity (mm), --percolation (mm/h), --return-time (h) and
--deep-fraction are those of the storm run, each one value or an ESRI ASCII
grid, with the ranges of the flume.soil_water keys of the same names.
--evaporation (mm/h, default 0) and --depletion-fraction (0 to 1) are
flume.evaporation.rate and flume.soil_water.depletion_fraction.
--evaporation-file is a table of times (s, on the clock of the rain) and
rates (mm/h) as flume.evaporation.file reads it, each rate held until the
next time: over months the rate of summer is not that of winter. It must
start at or before 0 and reach the end of the rain.
--longest-hold (s) stops the tool where a rain grid or a rate of the table
holds longer than that: a missing day would otherwise take the rain of the
hour before it.
--returned says where the water goes that the lower store returns to the
surface: leaves (default) takes it away to the creek, soaks keeps it on its
cell, where it evaporates or soaks in again, as in FLUME on closed, flat
ground while no layer is full (rain that finds no room is taken away in
both). With soaks and no deep fraction the water of the start leaves by
evaporation only, so weeks of rain do not set the start.
--max-infiltration (mm/h) is the most water the ground takes; without it all
the rain soaks in where the soil has room.

The stores are stepped as flume.soil_water.type = column steps them, in
steps of at most --step seconds (default 900; keep it well below capacity /
percolation), from empty stores and from full ones: the soil layer at its
capacity and the lower store at the largest capacity of the grid. Where the
two still differ by more than --tolerance mm (default 1) in a cell, the rain
is too short to set the start, and the tool stops. What it writes is the run
from empty.
See tools/README.md.
"""
import argparse
import contextlib
import datetime as dt
import math
import os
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
#: The files written; soil_capacity.asc only when --capacity is a grid.
NAMES = ("soil_initial.asc", "soil_lower_initial.asc", "soil_capacity.asc",
         "soil_start.inputs", "soil_start.txt")
STEPS_MAX = 1.0e7
CELLS_MAX = 100_000_000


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
    e = p.add_mutually_exclusive_group()
    e.add_argument("--evaporation", type=float, default=0.0, metavar="E")
    e.add_argument("--evaporation-file", type=Path, metavar="FILE")
    p.add_argument("--longest-hold", type=float, metavar="S")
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
    number("--longest-hold", a.longest_hold, lambda v: v > 0.0, "finite and above 0")
    number("--step", a.step, lambda v: v > 0.0, "finite and above 0")
    number("--tolerance", a.tolerance, lambda v: v >= 0.0, "finite and at least 0")
    some = a.evaporation > 0.0 or a.evaporation_file is not None
    if a.depletion_fraction is not None and not some:
        raise PrepError("--depletion-fraction needs --evaporation above 0, or "
                        "--evaporation-file")
    if some and a.depletion_fraction is None and a.returned == "leaves":
        opt = "--evaporation" if a.evaporation_file is None else "--evaporation-file"
        raise PrepError(f"{opt} has nothing to act on: with --returned leaves only the soil "
                        "layer dries, and that needs --depletion-fraction")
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
        if not text.strip():
            raise PrepError(f"{opt}: neither a value nor a grid")
        v = soilstart.Raster(Path(text), opt).held(grid)
    if not (np.isfinite(v).all() and (v >= low if low_ok else v > low).all()
            and (v <= high).all()):
        rule = f"finite, {'at least' if low_ok else 'above'} {low:g}"
        rule += f" and at most {high:g}" if math.isfinite(high) else ""
        raise PrepError(f"{opt} {text}: must be {rule}{f' ({unit})' if unit else ''} in "
                        f"every cell; it is from {v.min():g} to {v.max():g}")
    return v


def check_out(out, inputs):
    """Stop before the work when `out` cannot be written, or holds a file of
    ours that is an input or was not written by this tool."""
    up = next(p for p in (out, *out.parents) if p.exists())
    if not up.is_dir() or not os.access(up, os.W_OK):
        raise PrepError(f"--out {out}: {up} is not a directory that can be written")
    names = [out / n for n in NAMES]
    for p in inputs:
        if p.resolve() in names:
            raise PrepError(f"--out {out}: would replace the input {p}; give another directory")
    there = [n for n in NAMES[:3] if (out / n).exists()]
    if there and not (out / NAMES[4]).exists():
        raise PrepError(f"--out {out}: holds {there[0]} but no {NAMES[4]}: not a complete set of "
                        "this tool. Give another directory, or remove the file")


def summary(a, name):
    return (f"{name}_min {float(a.min()):.6g}\n{name}_mean {float(a.mean()):.6g}\n"
            f"{name}_max {float(a.max()):.6g}\n")


def run(a):
    check(a)
    if a.cells[0] * a.cells[1] > CELLS_MAX:
        raise PrepError(f"--cells {a.cells[0]} {a.cells[1]}: more than {CELLS_MAX} cells")
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    q = {s[0]: soil_grid(getattr(a, s[0].replace("-", "_")), grid, *s)
         for s in SOIL if getattr(a, s[0].replace("-", "_")) is not None}
    index = soilstart.read_index(a.rain.absolute())
    stop = index[-1][0] if a.stop_time is None else a.stop_time
    if not stop > 0.0:
        raise PrepError(f"--rain {a.rain}: one time only; give --stop-time, how long it rains")
    if stop / STEPS_MAX > a.step:
        raise PrepError(f"--step {a.step!r}: more than {STEPS_MAX:g} steps to {stop:g} s")
    evaporation = soilstart.Evaporation(a.evaporation, a.evaporation_file)
    if a.evaporation_file is not None and not (evaporation.time[0] <= 0.0
                                               and evaporation.time[-1] >= stop):
        raise PrepError(f"--evaporation-file {a.evaporation_file}: its times, "
                        f"{evaporation.time[0]:.10g} to {evaporation.time[-1]:.10g} s, do not "
                        f"cover the rain, 0 to {stop:.10g} s")
    if a.longest_hold is not None:
        soilstart.check_holds(f"--rain {a.rain}", [t for t, _ in index], stop, a.longest_hold)
        if a.evaporation_file is not None:
            soilstart.check_holds(f"--evaporation-file {a.evaporation_file}", evaporation.time,
                                  stop, a.longest_hold)
    out = a.out.resolve()
    check_out(out, [a.rain] + [path for _, path in index]
              + [p for p in (a.evaporation_file,) if p is not None]
              + [Path(getattr(a, k.replace("-", "_"))) for k in q])
    soil = soilstart.parameters(q["capacity"], q["percolation"], q["return-time"],
                                q["deep-fraction"], a.depletion_fraction,
                                q.get("max-infiltration"), a.returned == "leaves")
    weights = {}

    def rain_of(path):
        r = soilstart.Raster(path, "--rain")
        if (r.value[~r.nodata] < 0.0).any():
            raise PrepError(f"--rain {path}: a rate below 0")
        if r.place not in weights:
            weights[r.place] = r.mean_weights(grid)
        return r.mean(weights[r.place]) * soilstart.MM / soilstart.HOUR

    empty, full = soilstart.spin(soil, index, stop, a.step, rain_of, evaporation)
    # The water returned in the last step is still on the surface: it goes
    # back to the lower store, so none is lost.
    s, g = empty.s / soilstart.MM, (empty.g + empty.film) / soilstart.MM
    gap = np.maximum(full.s - empty.s, full.g + full.film - empty.g - empty.film) / soilstart.MM
    if gap.max() > a.tolerance:
        raise PrepError(
            f"the runs from empty and from full stores still differ by up to "
            f"{gap.max():.3g} mm after {stop / 86400.0:.3g} days, above --tolerance "
            f"{a.tolerance:g}: the rain before the storm is too short to set the start. Give "
            f"--rain from an earlier start; no length is enough where the layer neither drains "
            f"nor dries, or where --returned soaks has no deep fraction and little evaporation")

    today = dt.date.today().isoformat()
    record = (f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\n"
              f"nx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"
              f"rain {a.rain.absolute()}\nrain_seconds {stop:.10g}\nstep {a.step:.10g}\n"
              + "".join(f"{k.replace('-', '_')} {getattr(a, k.replace('-', '_'))}\n" for k in q)
              + f"returned {a.returned}\nevaporation "
              + (f"{a.evaporation!r}" if a.evaporation_file is None else
                 f"{evaporation.mean(0.0, stop):.6g} mean_of {a.evaporation_file.absolute()}")
              + f"\nlongest_hold {a.longest_hold}\n"
              f"depletion_fraction {a.depletion_fraction}\n"
              + summary(empty.rain / soilstart.MM, "rain_mm")
              + summary(empty.runoff / soilstart.MM, "runoff_mm")
              + summary(empty.evaporated / soilstart.MM, "evaporated_mm")
              + summary(empty.left / soilstart.MM, "left_mm")
              + summary(empty.deep / soilstart.MM, "deep_loss_mm")
              + summary(s, "initial_mm") + summary(g, "lower_initial_mm")
              + f"water_error_mm {empty.residual() / soilstart.MM:.3g}\n"
              f"empty_to_full_max_mm {gap.max():.6g}\n"
              f"full_start_lower_mm {q['capacity'].max():.6g}\n"
              f"step_times_drain_max {soil['drain'].max() * a.step:.6g}\n")
    # Rounded down: FLUME stops on a layer with more water than it holds.
    layer = np.floor(s * 1.0e6) / 1.0e6
    layer = np.where(layer > q["capacity"], np.maximum(layer - 1.0e-6, 0.0), layer)
    grids = {NAMES[0]: (layer, "%.6f"), NAMES[1]: (g, "%.6f")}
    keys = {NAMES[0]: "initial", NAMES[1]: "lower_initial"}
    if soilstart.Raster.number(a.capacity) != soilstart.Raster.number(a.capacity):
        # The capacity as used here, on the run's cells: FLUME then pairs the
        # same capacity with each starting level, whatever its precision.
        grids[NAMES[2]], keys[NAMES[2]] = (q["capacity"], "%.17g"), "capacity"
    deck = (f"# Written by tools/prepare_soil_start.py on {today}\n"
            + "".join(f"flume.soil_water.{keys[n]}_file = \"{out / n}\"\n" for n in grids))
    out.mkdir(parents=True, exist_ok=True)
    with contextlib.ExitStack() as stack:
        parts = {n: stack.enter_context(temporary(out / n)) for n in (*grids, *NAMES[3:])}
        for n, (v, fmt) in grids.items():
            write_asc(parts[n], v, grid, fmt)
        parts[NAMES[3]].write_text(deck)
        parts[NAMES[4]].write_text(record)
        # No deck and no record while the grids change; soil_start.txt comes
        # last: it is the record that the set is complete.
        for n in (*NAMES[3:], NAMES[2]):
            (out / n).unlink(missing_ok=True)
        for n, part in parts.items():
            part.replace(out / n)
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_soil_start.py: {e}")
    except OSError as e:
        sys.exit(f"prepare_soil_start.py: --out {a.out}: {e}")
    print((out / "soil_start.txt").read_text(), end="")


if __name__ == "__main__":
    main()
