#!/usr/bin/env python3
"""Write the wind and air-pressure grids of a FLUME run from a CF NetCDF file.

usage: prepare_surge.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                        --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM --out DIR
                        --netcdf FILE [--fields wind pressure]
                        [--wind-vars U V] [--wind-frame earth|grid]
                        [--pressure-var NAME] [--surge-cell M]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, a projected system in metres, as for prepare_rasters.py. Time 0 of
the run is --start (UTC).

--netcdf reads the wind at 10 m in x and in y and the air pressure at mean
sea level, each with a CF time and two axes in x and y, by their
standard_name or by --wind-vars and --pressure-var (see
flume_prep/ncsurge.py). --fields picks what is written (default both).

The out directory receives wind/index.txt and two ESRI ASCII grids (m/s)
per time, pressure/index.txt and one grid (Pa) per time, on cells of
--surge-cell m (default: a quarter of the file's spacing near the run, in
whole m, at least DX; never coarser than the file) over the run and one
cell more on each side, then surge.inputs (the FLUME keys) and surge.txt
(the source, the times and the ranges). The times are those of the file,
from the last at or before --start to the first at or after --end. See
tools/README.md.
"""
import argparse
import datetime as dt
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import mrms, ncsurge  # noqa: E402
from flume_prep.grid import Grid, PrepError, write_asc  # noqa: E402

FIELDS = ("wind", "pressure")


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_surge.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--start", required=True)
    p.add_argument("--end", required=True)
    p.add_argument("--netcdf", type=Path, required=True)
    p.add_argument("--fields", nargs="+", choices=FIELDS, default=list(FIELDS))
    p.add_argument("--wind-vars", nargs=2, metavar=("U", "V"))
    p.add_argument("--wind-frame", choices=ncsurge.FRAMES)
    p.add_argument("--pressure-var")
    p.add_argument("--surge-cell", type=float)
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _seconds_text(s):
    """A time of the index (s): whole seconds as an integer, otherwise in full."""
    return str(int(s)) if float(s).is_integer() else repr(float(s))


def _stamp(t):
    return f"{t:%Y%m%d-%H%M%S}{f'-{t.microsecond:06d}' if t.microsecond else ''}"


def _write_part(out, name, header, rows):
    """Write out/name.part with the grids of `rows` and its index."""
    part = out / f"{name}.part"
    part.mkdir()
    index = list(header)
    for t, files in rows(part):
        index.append(f"{_seconds_text(t)} {' '.join(files)}\n")
    (part / "index.txt").write_text("".join(index))


def run(a):
    fields = list(dict.fromkeys(a.fields))
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    start = mrms.parse_time(a.start, "--start")
    end = mrms.parse_time(a.end, "--end")
    if end <= start:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M:%S} must be after --start "
                        f"{start:%Y-%m-%dT%H:%M:%S}")
    path = a.netcdf.resolve()
    out = a.out.resolve()
    if out.exists() and not out.is_dir():
        raise PrepError(f"--out {out}: a file, not a folder")
    src = ncsurge.Surge(path, grid, start, end, wind="wind" in fields,
                        pressure="pressure" in fields, wind_vars=a.wind_vars,
                        pressure_var=a.pressure_var, frame=a.wind_frame, cell=a.surge_cell)
    stats = {}
    with src as s:
        g = s.out
        # the old outputs go first, each field is written as <name>.part, and all
        # are renamed only when every grid is written: a run that stops leaves no
        # index of two runs, and a field not written leaves no folder behind
        try:
            out.mkdir(parents=True, exist_ok=True)
            for old in (out / "surge.inputs", out / "surge.txt"):
                old.unlink(missing_ok=True)
            for f in FIELDS:
                for old in (out / f, out / f"{f}.part"):
                    if old.exists():
                        shutil.rmtree(old)
        except OSError as e:
            raise PrepError(f"--out {out}: cannot clear the old outputs ({e})")
        t0 = f"t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC"
        done = []
        try:
            if s.wind:
                def wind_rows(part):
                    top = 0.0
                    for t, utc, wx, wy in s.wind_grids():
                        names = (f"wind_x_{_stamp(utc)}.asc", f"wind_y_{_stamp(utc)}.asc")
                        write_asc(part / names[0], wx, g, "%.6g")
                        write_asc(part / names[1], wy, g, "%.6g")
                        top = max(top, float(np.hypot(wx, wy).max()))
                        stats["speed_max_m_s"] = f"{top:.6g}"
                        yield t, names
                head = [f"# NetCDF {path.name} variables {s.wind['vars']}, {t0}\n",
                        "# time (s)  wind in x (m/s)  wind in y (m/s), at 10 m\n"]
                done.append("wind")
                _write_part(out, "wind", head, wind_rows)
            if s.pressure:
                def pressure_rows(part):
                    lo, hi = np.inf, -np.inf
                    for t, utc, p in s.pressure_grids():
                        name = f"pressure_{_stamp(utc)}.asc"
                        write_asc(part / name, p, g, "%.10g")
                        lo, hi = min(lo, float(p.min())), max(hi, float(p.max()))
                        stats["pressure_range_pa"] = f"{lo:.10g} to {hi:.10g}"
                        yield t, (name,)
                head = [f"# NetCDF {path.name} variable '{s.pressure['var']}', {t0}\n",
                        "# time (s)  air pressure at mean sea level (Pa)\n"]
                done.append("pressure")
                _write_part(out, "pressure", head, pressure_rows)
        except BaseException:
            for f in done:
                shutil.rmtree(out / f"{f}.part", ignore_errors=True)
            raise
        for f in done:
            (out / f"{f}.part").rename(out / f)
            stats[f"{f}_index"] = out / f
    wind, pressure, cell_how = s.wind, s.pressure, s.cell_how

    today = dt.date.today().isoformat()
    deck = [f"# Written by tools/prepare_surge.py on {today}\n",
            f"# NetCDF {path.name}, t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC\n"]
    if wind:
        deck.append(f"flume.surge.wind_grids = \"{stats['wind_index'] / 'index.txt'}\"\n"
                    "# flume.surge.drag_coefficient is required with wind_grids; "
                    "choose it for the site\n")
    if pressure:
        deck.append(f"flume.surge.pressure_grids = "
                    f"\"{stats['pressure_index'] / 'index.txt'}\"\n"
                    "# not with weirs (flume.weirs.names) or bridges (flume.bridges.names)\n")
    deck.append("# each grid is the value at its time: run linearly between them\n"
                "flume.surge.interpolation = linear\n")
    (out / "surge.inputs").write_text("".join(deck))
    lines = [f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\nnx {grid.nx}\n"
             f"ny {grid.ny}\ncell {grid.cell!r}\n",
             f"source local {path}\n",
             f"start {start:%Y-%m-%dT%H:%M:%S}Z\nend {end:%Y-%m-%dT%H:%M:%S}Z\n",
             f"surge_cell {g.cell!r}\nsurge_cell_from {cell_how}\n"
             f"surge_cells {g.nx} {g.ny}\nsurge_x0 {g.x0!r}\nsurge_y0 {g.y0!r}\n"
             "method bilinear between the centres of the file's cells\n"]
    if wind:
        for k in ("vars", "units", "frame", "turn_deg", "axes_off_right_angle_deg",
                  "height_m", "cell_methods", "entries", "note"):
            lines.append(f"wind_{k} {wind[k]}\n")
        lines.append(f"wind_speed_max_m_s {stats['speed_max_m_s']}\n")
    if pressure:
        for k in ("var", "units", "standard_name", "cell_methods", "entries", "note"):
            lines.append(f"pressure_{k} {pressure[k]}\n")
        lines.append(f"pressure_range_pa {stats['pressure_range_pa']}\n")
    (out / "surge.txt").write_text("".join(lines))
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_surge.py: {e}")
    print((out / "surge.txt").read_text(), end="")


if __name__ == "__main__":
    main()
