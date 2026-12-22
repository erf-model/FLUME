#!/usr/bin/env python3
"""Write the gridded rain of a FLUME run from NOAA MRMS radar rain, HRRR forecast
rain, AORC hourly rain or a CF NetCDF file.

usage: prepare_rain.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                       --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM --out DIR
                       (--data DIR [--download]
                        [--product MultiSensor_QPE_01H_Pass2|RadarOnly_QPE_15M|PrecipRate]
                        [--missing stop|zero|previous]
                        | --hrrr YYYY-MM-DDTHH:MM --data DIR [--download]
                          [--hrrr-step 60|15] [--members N]
                          [--member-weights equal|age [--weight-half-life H]]
                        | --aorc --data DIR [--download]
                        | --netcdf FILE [--rain-var NAME] [--time-label end|start])
                       [--rain-cell M]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, a projected system in metres, as for prepare_rasters.py. Time 0 of
the run is --start (UTC); the rain ends at --end.

MRMS: --download fetches the MRMS files of (start, end] from the NOAA Open
Data Dissemination bucket on AWS into DIR/<product>/, keeping any file
already there. Without it the files must be in DIR/<product>/ under their
MRMS names, .grib2.gz or .grib2. --missing says what a missing MRMS value
under the grid does: stop (default) stops the script, zero takes 0, previous
takes the value of the same MRMS cell in the file before (a missing value
in the first file stops). rain.txt counts the filled cells of each file
and, with previous, the longest run of files one cell was filled over.

HRRR: --hrrr is the forecast cycle (UTC, a whole hour, at or before
--start); the rain of each interval of --hrrr-step minutes (60 default, or
15 from 2020-12-02) of that cycle over (start, end] is read from
DIR/hrrr/, and with --download only the rain message of each file is
fetched from the NOAA bucket on AWS. --members N (default 1) takes the N
cycles --hrrr, --hrrr - 1 h, ...: a time-lagged ensemble. With N > 1 each
member is written to <out>/hrrr_t<YYYYMMDDHH>/ as below, and <out>/members.csv
is a scenario table for tools/run_scenarios.py (see tools/README.md).
--member-weights age adds a column weight to it, 2^(-a / H) for a member
a hours older than --hrrr, H the hours of --weight-half-life (above 0,
required with age): a choice of the user, not a calibrated weighting.
equal (the default) writes no column: every member weighs the same.

AORC: --aorc takes the hourly rain of the NOAA Analysis of Record for
Calibration, version 1.1, from February 1979 on, for the hours from start
to end (both on whole hours), from DIR/aorc/; with --download only the chunks of the AORC
store that hold the grid in those hours are fetched from the NOAA bucket on
AWS (see flume_prep/aorc.py).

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
from flume_prep import aorc, exceedance, hrrr, mrms, ncrain  # noqa: E402
from flume_prep.grid import Grid, PrepError, seconds_text, time_stamp, write_asc  # noqa: E402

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
    p.add_argument("--missing", metavar="stop|zero|previous",
                   help="MRMS rain: what a missing value under the grid does: stop (default), "
                        "zero, or previous (the value of the same cell in the file before)")
    p.add_argument("--rain-cell", type=float)
    p.add_argument("--data", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--hrrr")
    p.add_argument("--hrrr-step", type=int)
    p.add_argument("--members", type=int)
    p.add_argument("--member-weights", choices=("equal", "age"))
    p.add_argument("--weight-half-life", type=float, metavar="H")
    p.add_argument("--aorc", action="store_true")
    p.add_argument("--netcdf", type=Path)
    p.add_argument("--rain-var")
    p.add_argument("--time-label", choices=("end", "start"))
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _check_source(a):
    """One source: MRMS (--data, --download, --product, --missing), HRRR (--hrrr with
    --data, --download, --hrrr-step, --members, --member-weights,
    --weight-half-life), AORC (--aorc with --data,
    --download) or --netcdf (--rain-var, --time-label)."""
    if (a.data is None) == (a.netcdf is None):
        raise PrepError("give one source of rain: --data DIR (MRMS, HRRR with --hrrr or "
                        "AORC with --aorc) or --netcdf FILE")
    if a.missing is not None and a.missing not in mrms.MISSING:
        raise PrepError(f"--missing {a.missing}: must be one of {', '.join(mrms.MISSING)}")
    if a.missing is not None and (a.netcdf is not None or a.aorc or a.hrrr is not None):
        other = "--netcdf" if a.netcdf is not None else "--aorc" if a.aorc else "--hrrr"
        raise PrepError(f"--missing: for MRMS rain, not with {other}")
    nc = [o for o, v in (("--rain-var", a.rain_var), ("--time-label", a.time_label))
          if v is not None]
    hr = [o for o, v in (("--hrrr", a.hrrr), ("--hrrr-step", a.hrrr_step),
                         ("--members", a.members), ("--member-weights", a.member_weights),
                         ("--weight-half-life", a.weight_half_life)) if v is not None]
    if a.netcdf is not None:
        if a.product is not None:
            raise PrepError("--product: for MRMS rain, not with --netcdf")
        given = [o for o, v in (("--data", a.data), ("--download", a.download or None))
                 if v is not None]
        if given + hr + (["--aorc"] if a.aorc else []):
            raise PrepError(f"{', '.join(given + hr + (['--aorc'] if a.aorc else []))}: for "
                            f"MRMS, HRRR or AORC rain, not with --netcdf")
    elif a.aorc:
        if nc:
            raise PrepError(f"{', '.join(nc)}: for --netcdf, not with AORC rain (--aorc)")
        if hr:
            raise PrepError(f"{', '.join(hr)}: for HRRR rain, not with --aorc")
        if a.product is not None:
            raise PrepError("--product: for MRMS rain, not with --aorc")
    elif a.hrrr is not None:
        if nc:
            raise PrepError(f"{', '.join(nc)}: for --netcdf, not with HRRR rain (--hrrr)")
        if a.product is not None:
            raise PrepError("--product: for MRMS rain, not with --hrrr")
        if a.members is not None and not 1 <= a.members <= hrrr.MAX_MEMBERS:
            raise PrepError(f"--members {a.members}: from 1 to {hrrr.MAX_MEMBERS}")
        if a.hrrr_step is not None and a.hrrr_step not in hrrr.STEPS:
            raise PrepError(f"--hrrr-step {a.hrrr_step}: 60 or 15 (minutes)")
        if a.member_weights is not None and (a.members or 1) < 2:
            raise PrepError(f"--member-weights {a.member_weights}: needs --members of 2 or "
                            f"more (one member has no table)")
        if a.member_weights == "age":
            if a.weight_half_life is None:
                raise PrepError("--member-weights age: needs --weight-half-life H (hours)")
            exceedance.age_weights(a.members, a.weight_half_life)
        elif a.weight_half_life is not None:
            raise PrepError(f"--weight-half-life {a.weight_half_life!r}: for "
                            f"--member-weights age")
    else:
        if nc:
            raise PrepError(f"{', '.join(nc)}: for --netcdf, not with MRMS rain (--data)")
        if hr:
            raise PrepError(f"{', '.join(hr)}: need --hrrr CYCLE")


def _grid_name(t):
    """The file name of the grid that begins at `t` (UTC)."""
    return f"rain_{time_stamp(t)}.asc"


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
        # --missing zero or previous: the missing values are filled and counted
        self.fill = (None if a.missing in (None, "stop")
                     else mrms.Fill(self.weights, a.missing))
        self.log = log
        self.header = f"MRMS {product}"

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def grids(self):
        w = self.weights
        if self.fill is not None:
            self.fill.reset()      # a second pass over the files is as the first
        for t in self.times:
            vals, _, _ = mrms.read(self.files[t], self.product, t, w)
            if self.fill is not None:
                n = len(self.fill.files)
                vals = self.fill.fill(vals, self.files[t].name)
                for what, n_src, n_rain in self.fill.files[n:]:
                    self.log(f"--missing {self.fill.how}: {what}: {n_src} missing MRMS cells "
                             f"under {n_rain} rain cells filled")
            r = w.apply(mrms.rate_of(vals, self.product), self.files[t].name)
            t1 = (t - self.start).total_seconds()
            yield t1 - self.step, t1, r
        if self.fill is not None and self.fill.how == "previous" and self.fill.longest:
            n = self.fill.longest
            self.log(f"--missing previous: the longest run of fills of one MRMS cell is "
                     f"{n} files ({n * self.step} s)")

    def facts(self):
        w = self.weights
        source = f"local {self.folder}"
        if self.fetched:
            source += f", {self.fetched} of {len(self.times)} files downloaded from {mrms.BUCKET}"
        facts = [("product", self.product), ("source", source), ("@times", None),
                 ("step_s", self.step), ("files", len(self.times)), ("@rain", None),
                 ("rain_method", f"exact area weights of the MRMS cells ({w.n_edge} of "
                                 f"{w.rain.nx * w.rain.ny} rain cells cut by an MRMS edge)"),
                 ("mrms_window", f"cols {w.col0} to {w.col0 + w.ncol - 1} "
                                 f"rows {w.row0} to {w.row0 + w.nrow - 1}")]
        if self.fill is not None:
            # the rain that was not measured: every file with a fill, then the sums
            # (a cell filled in two files counts twice)
            f = self.fill.files
            how = ("0" if self.fill.how == "zero"
                   else "the value of the same MRMS cell in the file before")
            facts += [("missing", f"{self.fill.how} (a missing MRMS value under the rain grid "
                                  f"takes {how})"),
                      ("missing_filled_files", f"{len(f)} of {len(self.times)}")]
            facts += [("missing_filled_file", f"{what} mrms_cells {n_src} rain_cells {n_rain}")
                      for what, n_src, n_rain in f]
            facts += [("missing_filled_mrms_cells", sum(n for _, n, _ in f)),
                      ("missing_filled_rain_cells", sum(n for _, _, n in f))]
            if self.fill.how == "previous":
                n = self.fill.longest
                facts.append(("missing_previous_longest_run", f"{n} files ({n * self.step} s)"))
        return facts


class _Hrrr:
    """One HRRR cycle as a source of rain: (t0 s, t1 s, rate mm/h) per interval."""

    def __init__(self, a, rain, start, end, log, cycle, todo, weights=None):
        self.cycle, self.step, self.start = cycle, a.hrrr_step or 60, start
        self.todo = todo                       # [(t0, t1, lead, label)] from hrrr.intervals
        self.folder = folder = a.data.resolve() / "hrrr"
        self.files, self.fetched = [], 0
        for t0, t1, lead, label in todo:
            p = folder / hrrr.file_name(cycle, self.step, t1)
            if not p.is_file():
                if not a.download:
                    raise PrepError(f"--data {folder}: no {p.name} (the rain of "
                                    f"{t0:%Y-%m-%dT%H:%M} to {t1:%Y-%m-%dT%H:%M} of the "
                                    f"cycle {cycle:%Y-%m-%dT%H:%M}); give --download")
                folder.mkdir(parents=True, exist_ok=True)
                log(f"HRRR {cycle:%Y-%m-%dT%H}Z f{lead:02d} {label}")
                hrrr.download(cycle, self.step, lead, label, p)
                self.fetched += 1
            self.files.append(p)
        _, tr, shape, crs = hrrr.read(self.files[0], cycle, todo[0][0], todo[0][1])
        # every member is on the same HRRR grid: the weights of the first serve all,
        # and read() checks each file's grid against them
        self.weights = weights or mrms.Weights(rain, tr, shape, src_crs=crs, label="HRRR",
                                               missing="below 0 or not finite")
        self.header = f"HRRR cycle {cycle:%Y-%m-%dT%H:%M}Z, {self.step}-minute rain"

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def grids(self):
        w = self.weights
        for (t0, t1, _, _), p in zip(self.todo, self.files):
            vals, _, _, _ = hrrr.read(p, self.cycle, t0, t1, w)
            r = w.apply(vals, p.name)
            yield ((t0 - self.start).total_seconds(), (t1 - self.start).total_seconds(),
                   r * (60.0 / self.step))

    def facts(self):
        w = self.weights
        source = f"local {self.folder}"
        if self.fetched:
            source += (f", {self.fetched} of {len(self.files)} rain messages downloaded from "
                       f"{hrrr.BUCKET}")
        return [("product", f"HRRR APCP, {self.step}-minute intervals"),
                ("hrrr_cycle", f"{self.cycle:%Y-%m-%dT%H:%M}Z"),
                ("hrrr_leads_h", f"{self.todo[0][2]} to {self.todo[-1][2]}"),
                ("source", source), ("@times", None),
                ("step_s", 60 * self.step), ("files", len(self.files)), ("@rain", None),
                ("rain_method", f"exact area weights of the HRRR cells ({w.n_edge} of "
                                f"{w.rain.nx * w.rain.ny} rain cells cut by an HRRR edge)"),
                ("hrrr_window", f"cols {w.col0} to {w.col0 + w.ncol - 1} "
                                f"rows {w.row0} to {w.row0 + w.nrow - 1}")]


class _Aorc:
    """AORC hourly rain as a source: (t0 s, t1 s, rate mm/h) per hour."""

    def __init__(self, a, rain, start, end, log):
        self.folder = folder = a.data.resolve() / "aorc"
        self.start, self.hours = start, aorc.hours(start, end)
        years = sorted({aorc.year_of(t) for t in self.hours})
        self.fetched = 0
        if a.download:
            for y in years:
                self.fetched += aorc.download_meta(folder, y, log)
        self.stores = {y: aorc.Store(folder, y) for y in years}
        first = self.stores[years[0]]
        for y in years[1:]:
            if not self.stores[y].same_grid(first):
                raise PrepError(f"the AORC stores of {years[0]} and {y} are on different grids")
        self.weights = w = mrms.Weights(rain, first.transform, first.shape, label="AORC",
                                        missing="below 0 or not finite")
        need = 0
        for y in years:
            s = self.stores[y]
            names = s.chunks([s.index(t) for t in self.hours if aorc.year_of(t) == y], w)
            need += len(names)
            if a.download:
                self.fetched += aorc.download_chunks(folder, y, names, log)
            missing = [n for n in names if not (s.root / aorc.VARIABLE / n).is_file()]
            if missing:
                raise PrepError(f"--data {folder}: no {aorc.VARIABLE} chunk {missing[0]} of "
                                f"{s.root.name} ({len(missing)} of the {len(names)} chunks that "
                                f"hold the grid in these hours are not there); give --download")
        self.chunks = need
        self.header = "AORC v1.1 hourly rain"

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def grids(self):
        w = self.weights
        for t1 in self.hours:
            vals = self.stores[aorc.year_of(t1)].read(t1, w)
            r = w.apply(vals, f"AORC hour ending {t1:%Y-%m-%dT%H:%M}")
            t1s = (t1 - self.start).total_seconds()
            yield t1s - 3600.0, t1s, r          # a depth of one hour is its rate in mm/h

    def facts(self):
        w = self.weights
        source = f"local {self.folder}"
        if self.fetched:
            source += f", {self.fetched} files downloaded from {aorc.BUCKET}"
        return [("product", f"AORC v1.1 {aorc.VARIABLE}, hourly"), ("source", source),
                ("@times", None), ("step_s", 3600), ("hours", len(self.hours)),
                ("chunks", self.chunks), ("@rain", None),
                ("rain_method", f"exact area weights of the AORC cells ({w.n_edge} of "
                                f"{w.rain.nx * w.rain.ny} rain cells cut by an AORC edge)"),
                ("aorc_window", f"cols {w.col0} to {w.col0 + w.ncol - 1} "
                                f"rows {w.row0} to {w.row0 + w.nrow - 1} from the north")]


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
    out = a.out.resolve()
    if a.hrrr is None:
        kind = _NetCdf if a.netcdf is not None else _Aorc if a.aorc else _Mrms
        source = kind(a, rain, start, end, log)
        return _write(out, source, grid, rain, k, start, end)[0]
    newest = mrms.parse_time(a.hrrr, "--hrrr")
    hrrr.check_cycle(newest)
    n = a.members or 1
    step = a.hrrr_step or 60
    cycles = [newest - dt.timedelta(hours=i) for i in range(n)]
    for c in cycles[1:]:
        hrrr.check_cycle(c, f"--members {n}: the cycle")
    # every member's intervals first: a period no member covers stops before a download
    todo = [hrrr.intervals(c, start, end, step) for c in cycles]
    folder = a.data.resolve() / "hrrr"
    for c, t in zip(cycles, todo):
        missing = [(lead, label, hrrr.file_name(c, step, t1)) for t0, t1, lead, label in t
                   if not (folder / hrrr.file_name(c, step, t1)).is_file()]
        if missing and not a.download:
            raise PrepError(f"--data {folder}: no {missing[0][2]} ({len(missing)} of the "
                            f"{len(t)} rain messages of the cycle {c:%Y-%m-%dT%H:%M} are not "
                            f"there); give --download")
        if missing:
            # the last file of each member first: a forecast too short, or a file the
            # bucket lacks, stops before anything is fetched or written
            hrrr.check_available(c, step, *missing[-1][:2])
    # the outputs of an earlier run of the other layout go first: the table and the
    # members of a run with members, or the rain of a run with one
    for old in ("members.csv", "members.txt"):
        (out / old).unlink(missing_ok=True)
    old_members = sorted(out.glob("hrrr_t??????????")) if out.is_dir() else []
    for d in old_members:
        if (d / "rain.inputs").is_file() or (d / "rain").is_dir():
            shutil.rmtree(d)
    if n > 1:
        for old in ("rain.inputs", "rain.txt"):
            (out / old).unlink(missing_ok=True)
        for old in ("rain", "rain.part"):
            if (out / old).is_dir():
                shutil.rmtree(out / old)
    if n == 1:
        source = _Hrrr(a, rain, start, end, log, cycles[0], todo[0])
        return _write(out, source, grid, rain, k, start, end)[0]
    out.mkdir(parents=True, exist_ok=True)
    rows, stats, weights = [], [], None
    # the weight of each member by its age (--member-weights age), or no column
    by_age = a.member_weights == "age"
    share = exceedance.age_weights(n, a.weight_half_life) if by_age else [None] * n
    for c, t, w in zip(cycles, todo, share):
        name = f"hrrr_t{c:%Y%m%d%H}"
        source = _Hrrr(a, rain, start, end, log, c, t, weights)
        weights = source.weights
        _, st = _write(out / name, source, grid, rain, k, start, end)
        rows.append(f"{name},hrrr,{name}/rain.inputs,{c:%Y-%m-%dT%H:%M}Z,{t[0][2]}"
                    f"{',' + repr(w) if by_age else ''}\n")
        stats.append((name, c, st, w))
    # members.txt, then members.csv last: the table is there only for a complete set
    lines = [f"# HRRR time-lagged members of {start:%Y-%m-%dT%H:%M}Z to {end:%Y-%m-%dT%H:%M}Z,"
             f" {step}-minute rain, newest cycle first\n"
             f"# member cycle depth_mean_mm depth_max_mm rate_max_mm_h"
             f"{' weight' if by_age else ''}\n"]
    if by_age:
        lines.insert(1, f"# weight 2^(-a / H): a the hours of the cycle before the newest, "
                        f"H = {a.weight_half_life!r} h (--weight-half-life), a choice of the "
                        f"user; effective number of members (sum w)^2 / sum w^2 = "
                        f"{exceedance.effective_number(share):.6g}\n")
    for name, c, st, w in stats:
        lines.append(f"{name} {c:%Y-%m-%dT%H:%M}Z {st[0]:.6g} {st[1]:.6g} {st[2]:.6g}"
                     f"{' ' + repr(w) if by_age else ''}\n")
    means = sorted(st[0] for _, _, st, _ in stats)
    lines.append(f"# depth_mean_mm over the members: min {means[0]:.6g} "
                 f"median {float(np.median(means)):.6g} max {means[-1]:.6g}\n")
    (out / "members.txt").write_text("".join(lines))
    (out / "members.csv").write_text("name,group,files,tag_cycle,tag_first_lead_h"
                                      f"{',weight' if by_age else ''}\n" + "".join(rows))
    return out


def _write(out, source, grid, rain, k, start, end):
    """Write the rain of `source` into `out`: rain/, rain.inputs and rain.txt.
    Returns `out` and (mean depth over the domain, largest depth, largest rate)."""
    T = (end - start).total_seconds()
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
            index.append(f"{seconds_text(s0)} {name}\n")
            depth += r * ((s1 - s0) / 3600.0)
            peak = max(peak, float(r.max()))
        write_asc(part / "rain_end.asc", np.zeros(rain.shape), rain, "%g")
        index.append(f"{seconds_text(T)} rain_end.asc   # no rain after --end\n")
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
    mean = (depth * inside).sum() / inside.sum()
    lines.append(f"depth_mean_mm {mean:.6g}\n"
                 f"depth_max_mm {depth.max():.6g}\n"
                 f"rate_max_mm_h {peak:.6g}\n")
    (out / "rain.txt").write_text("".join(lines))
    return out, (float(mean), float(depth.max()), peak)


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_rain.py: {e}")
    report = out / ("members.txt" if (out / "members.txt").is_file() and a.hrrr is not None
                    and (a.members or 1) > 1 else "rain.txt")
    print(report.read_text(), end="")


if __name__ == "__main__":
    main()
