#!/usr/bin/env python3
"""Write the gridded rain of a FLUME run from NOAA MRMS radar rain or a CF NetCDF file.

usage: prepare_rain.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                       --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM --out DIR
                       (--data DIR [--download]
                        [--product MultiSensor_QPE_01H_Pass2|RadarOnly_QPE_15M|PrecipRate]
                        | --netcdf FILE [--rain-var NAME] [--time-label end|start])
                       [--rain-cell M]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, a projected system in metres, as for prepare_rasters.py. Time 0 of
the run is --start (UTC); the rain ends at --end.

MRMS: --download fetches the MRMS files of (start, end] from the NOAA Open
Data Dissemination bucket on AWS into DIR/<product>/, keeping any file
already there. Without it the files must be in DIR/<product>/ under their
MRMS names, .grib2.gz or .grib2.

NetCDF: --netcdf reads a rain variable with a CF time and two axes in x and
y, a rate (mm/h, mm/s, kg m-2 s-1, ...) or a depth per interval (mm, kg m-2,
...). The intervals come from the time bounds of the file or, without
them, from --time-label (see flume_prep/ncrain.py).

The out directory receives rain/index.txt and one ESRI ASCII grid of the
rate (mm/h) per interval, on cells of --rain-cell m (default DX) from the
run's corner, then rain.inputs (the FLUME keys) and rain.txt (the sources,
the times and the depths). See tools/README.md.
"""
import argparse
import datetime as dt
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import mrms, ncrain  # noqa: E402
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
    p.add_argument("--product")
    p.add_argument("--rain-cell", type=float)
    p.add_argument("--data", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--netcdf", type=Path)
    p.add_argument("--rain-var")
    p.add_argument("--time-label", choices=("end", "start"))
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _check_source(a):
    """One source: MRMS (--data, --download, --product) or --netcdf (--rain-var,
    --time-label)."""
    if (a.data is None) == (a.netcdf is None):
        raise PrepError("give one source of rain: --data DIR (MRMS) or --netcdf FILE")
    if a.netcdf is not None:
        given = [o for o, v in (("--data", a.data), ("--product", a.product),
                                ("--download", a.download or None)) if v is not None]
        if given:
            raise PrepError(f"{', '.join(given)}: for MRMS rain, not with --netcdf")
    else:
        given = [o for o, v in (("--rain-var", a.rain_var), ("--time-label", a.time_label))
                 if v is not None]
        if given:
            raise PrepError(f"{', '.join(given)}: for --netcdf, not with MRMS rain (--data)")


def _seconds_text(s):
    """A time of the index (s): whole seconds as an integer, otherwise in full."""
    return str(int(s)) if float(s).is_integer() else repr(float(s))


def _grid_name(t):
    """The file name of the grid that begins at `t` (UTC)."""
    return f"rain_{t:%Y%m%d-%H%M%S}{f'-{t.microsecond:06d}' if t.microsecond else ''}.asc"


class _Mrms:
    """MRMS files as a source of rain: (t0 s, t1 s, rate mm/h, label) per file."""

    def __init__(self, a, rain, start, end, log):
        self.product = product = DEFAULT_PRODUCT if a.product is None else a.product
        self.times = times = mrms.file_times(product, start, end)
        self.step = mrms.PRODUCTS[product][0]
        self.folder = folder = a.data.resolve() / product
        files, self.fetched = {}, 0
        for t in times:
            p = mrms.local_file(folder, product, t)
            if p is None and a.download:
                folder.mkdir(parents=True, exist_ok=True)
                p = folder / mrms.file_name(product, t)
                log(f"MRMS {product} {t:%Y-%m-%d %H:%M} UTC")
                mrms.download(product, t, p)
                self.fetched += 1
            files[t] = p
        missing = [t for t, p in files.items() if p is None]
        if missing:
            listed = ", ".join(f"{t:%Y-%m-%dT%H:%M}" for t in missing[:5])
            raise PrepError(f"--data {folder}: no {product} file for {len(missing)} of "
                            f"{len(times)} times ({listed}"
                            f"{', ...' if len(missing) > 5 else ''}); "
                            f"give --download or add them")
        self.files, self.start = files, start
        _, tr, shape = mrms.read(files[times[0]], product, times[0])
        self.weights = mrms.Weights(rain, tr, shape)
        self.header = f"MRMS {product}"

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def grids(self):
        w = self.weights
        for t in self.times:
            vals, _, _ = mrms.read(self.files[t], self.product, t, w)
            r = w.apply(mrms.rate_of(vals, self.product), self.files[t].name)
            t1 = (t - self.start).total_seconds()
            yield t1 - self.step, t1, r

    def facts(self):
        w = self.weights
        source = f"local {self.folder}"
        if self.fetched:
            source += f", {self.fetched} of {len(self.times)} files downloaded from {mrms.BUCKET}"
        return [("product", self.product), ("source", source), ("@times", None),
                ("step_s", self.step), ("files", len(self.times)), ("@rain", None),
                ("rain_method", f"exact area weights of the MRMS cells ({w.n_edge} of "
                                f"{w.rain.nx * w.rain.ny} rain cells cut by an MRMS edge)"),
                ("mrms_window", f"cols {w.col0} to {w.col0 + w.ncol - 1} "
                                f"rows {w.row0} to {w.row0 + w.nrow - 1}")]


class _NetCdf:
    """A CF NetCDF rain variable as a source: (t0 s, t1 s, rate mm/h) per interval."""

    def __init__(self, a, rain, start, end, log):
        self.path = a.netcdf.resolve()
        self.r = ncrain.Rain(self.path, a.rain_var, rain, start, end, a.time_label)
        self.rain = rain

    def __enter__(self):
        r = self.r.__enter__()
        try:
            self.weights = mrms.Weights(self.rain, r.transform, r.shape, src_crs=r.crs,
                                        label="NetCDF",
                                        missing="fill values, not finite or below 0")
        except BaseException:
            r.__exit__(None, None, None)
            raise
        self.header = f"NetCDF {self.path.name} variable '{r.name}'"
        return self

    def __exit__(self, *exc):
        return self.r.__exit__(*exc)

    def grids(self):
        r, w = self.r, self.weights
        for i, t0, t1 in r.entries:
            a = r.rate(i, t0, t1)
            yield t0, t1, w.apply(w.window(a), f"{self.path.name} time index {i}")

    def facts(self):
        r, w = self.r, self.weights
        return [("source", f"local {self.path}"), ("variable", r.name),
                ("kind", r.kind), ("units", r.units), ("intervals_from", r.how),
                ("@times", None), ("intervals", len(r.entries)), ("@rain", None),
                ("rain_method", f"exact area weights of the NetCDF cells ({w.n_edge} of "
                                f"{w.rain.nx * w.rain.ny} rain cells cut by a NetCDF edge)"),
                ("netcdf_window", f"cols {w.col0} to {w.col0 + w.ncol - 1} "
                                  f"rows {w.row0} to {w.row0 + w.nrow - 1} of the slab read"),
                ("packed_below_0_set_to_0", r.zeroed), ("note", r.note)]


def run(a, log=print):
    _check_source(a)
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    rain, k = mrms.rain_grid(grid, a.rain_cell)
    start = mrms.parse_time(a.start, "--start")
    end = mrms.parse_time(a.end, "--end")
    if end <= start:
        raise PrepError(f"--end {end:%Y-%m-%dT%H:%M} must be after --start "
                        f"{start:%Y-%m-%dT%H:%M}")
    T = (end - start).total_seconds()
    out = a.out.resolve()
    source = (_NetCdf if a.netcdf is not None else _Mrms)(a, rain, start, end, log)
    with source as src:
        # the old outputs go first, and the grids are written into rain.part, which
        # becomes rain at the end: a run that stops leaves no index of two runs
        out.mkdir(parents=True, exist_ok=True)
        for old in (out / "rain.inputs", out / "rain.txt"):
            old.unlink(missing_ok=True)
        part = out / "rain.part"
        if part.exists():
            shutil.rmtree(part)
        part.mkdir()
        index = [f"# {src.header}, t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC\n"
                 "# time (s)  grid of the rate (mm/h), held until the next time\n"]
        # the share of each rain cell inside the domain, for the mean depth over it
        fx = np.minimum(k, grid.nx - np.arange(rain.nx) * k) / k
        fy = np.minimum(k, grid.ny - np.arange(rain.ny) * k)[::-1] / k
        inside = fy[:, None] * fx[None, :]
        depth = np.zeros(rain.shape)
        peak = 0.0
        for t0, t1, r in src.grids():
            # an interval that begins before --start holds from --start, and one
            # that ends after --end until --end
            s0, s1 = max(t0, 0.0), min(t1, T)
            name = _grid_name(start + dt.timedelta(seconds=s0))
            write_asc(part / name, r, rain, "%.6g")
            index.append(f"{_seconds_text(s0)} {name}\n")
            depth += r * ((s1 - s0) / 3600.0)
            peak = max(peak, float(r.max()))
        write_asc(part / "rain_end.asc", np.zeros(rain.shape), rain, "%g")
        index.append(f"{_seconds_text(T)} rain_end.asc   # no rain after --end\n")
        (part / "index.txt").write_text("".join(index))
        if (out / "rain").exists():
            shutil.rmtree(out / "rain")
        part.rename(out / "rain")
        facts = src.facts()

    today = dt.date.today().isoformat()
    (out / "rain.inputs").write_text(
        f"# Written by tools/prepare_rain.py on {today}\n"
        f"# {src.header}, t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC\n"
        "flume.rain.type = gridded\n"
        f"flume.rain.file = \"{out / 'rain' / 'index.txt'}\"\n"
        "# keep step: each grid is the mean rate of the interval that follows its time\n"
        "flume.rain.interpolation = step\n")
    lines = [f"date {today}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\nnx {grid.nx}\n"
             f"ny {grid.ny}\ncell {grid.cell!r}\n"]
    for key, val in facts:
        if key == "@times":
            lines.append(f"start {start:%Y-%m-%dT%H:%M:%S}Z\nend {end:%Y-%m-%dT%H:%M:%S}Z\n")
        elif key == "@rain":
            lines.append(f"rain_cell {rain.cell!r}\nrain_cells {rain.nx} {rain.ny}\n")
        else:
            lines.append(f"{key} {val}\n")
    lines.append(f"depth_mean_mm {(depth * inside).sum() / inside.sum():.6g}\n"
                 f"depth_max_mm {depth.max():.6g}\n"
                 f"rate_max_mm_h {peak:.6g}\n")
    (out / "rain.txt").write_text("".join(lines))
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
