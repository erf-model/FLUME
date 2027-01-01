#!/usr/bin/env python3
"""Write the input of EF5, the model behind NOAA's FLASH, for storms of this case (README.md).

    prepare_ef5.py --case DIR --parameters DIR --data DIR [--download] --out DIR
                   [--model crest|sac ...] [--step MIN ...] [--warm-up DAYS]
                   [--initial-water PERCENT]

--case is a case of prepare_bear_creek.py: its start, end and gauge are
used. --parameters is the folder of the unpacked parameter archive of EF5
(Flamig 2020, Zenodo, doi 10.5281/zenodo.4009759), the one that holds
crest.txt, basic and crest_params. Neither EF5 nor the archive is part of
this repository.

Writes into --out, which must not exist or be empty:

    rain/rain_YYYYMMDD_HH00.asc   AORC rain (mm/h) of the hour that ends at
                                  that time (UTC), on EF5's 0.01 degree cells
    <model>_<step>min.txt         a control file for each model and time step
    <model>_<step>min/            the folder its output goes to

and prints the commands. The parameter and routing blocks of a control file
are those of the archive's own crest.txt or sac.txt, word for word, but for
the gauge's name and the folder put before each map. The run starts --warm-up days before the
case with the starting soil water of those blocks (or --initial-water, CREST
only) and ends with the case.

The time step is part of the model: EF5 drains a fixed share of its
interflow store in every step. 2 min is the step of the operational
settings, 5 min that of the archive's files and of Flamig et al. (2020).

The evaporation map is the archive's for the calendar month. EF5 takes the
file at the end of each step of FREQ; with FREQ=1m, as in the archive's
files, a run that starts inside a month would read the next month's map, so
FREQ is 1h here. The gauge is given by its longitude and latitude without
its area: with an area EF5 may move it to another cell up to 20 km away.

Rain is moved from the AORC cells (0.008333 degree) to EF5's by the area
they share, over a window round the basin. --data keeps the AORC files;
--download fetches those that are missing. Needs numpy, rasterio, pyproj.
"""
import argparse
import datetime as dt
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from flume_prep import aorc  # noqa: E402
from flume_prep import basin_scores as cmp  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

PROG = "prepare_ef5.py"
MODELS = {"crest": "crestparamset", "sac": "sacparamset"}
CELL = 0.01                         # degree, the cells of the parameter maps
WEST, NORTH = -130.0, 55.0          # their north-west corner
MARGIN = 5                          # cells of rain round the basin's box


class Overlap:
    """Weights from a north-up lattice of `transform` and `shape` to EF5's cells
    row0..row0+nrow, col0..col0+ncol, by shared area. Its row0, nrow, col0 and ncol
    are the window of the source, as aorc.Store takes it."""

    def __init__(self, transform, shape, rows, cols):
        self.row0, self.nrow, self.wy = self.axis(-transform.f, -transform.e, shape[0],
                                                  -NORTH + CELL * np.arange(rows[0], rows[1] + 1))
        self.col0, self.ncol, self.wx = self.axis(transform.c, transform.a, shape[1],
                                                  WEST + CELL * np.arange(cols[0], cols[1] + 1))

    @staticmethod
    def axis(first, step, n, edges):
        """(first source cell, count, weights [target, source]) along one axis."""
        lo, hi = int(np.floor((edges[0] - first) / step)), int(np.ceil((edges[-1] - first) / step))
        if lo < 0 or hi > n:
            raise PrepError("the basin is not inside the AORC grid")
        src = first + step * np.arange(lo, hi + 1)
        shared = (np.minimum(edges[1:, None], src[None, 1:])
                  - np.maximum(edges[:-1, None], src[None, :-1]))
        return lo, hi - lo, np.clip(shared, 0.0, None) / np.diff(edges)[:, None]

    def apply(self, values):
        return self.wy @ np.reshape(values, (self.nrow, self.ncol)) @ self.wx.T


def sections(path):
    """{section name in lower case: its lines} of an EF5 control file."""
    out, name = {}, None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith("["):
            name = line[1:line.index("]")].strip().lower()
            out[name] = []
        elif name and line and not line.startswith("#"):
            out[name].append(line)
    return out


def blocks(folder, model):
    """(parameter lines, routing lines) of the archive's control file, the maps with their folder."""
    found = sections(folder / f"{model}.txt")
    out = []
    for name in (f"{MODELS[model]} abrfc", "kwparamset abrfc"):
        if name not in found:
            cmp.fail(f"{folder / (model + '.txt')}: no [{name}]")
        lines = []
        for line in found[name]:
            key, _, value = (w.strip() for w in line.partition("="))
            if key.lower() == "gauge":                          # the archive's own gauge
                continue
            if key.lower().endswith("_grid"):
                if not (folder / value).is_file():
                    cmp.fail(f"--parameters {folder}: no {value}")
                value = (folder / value).as_posix()
            lines.append(f"{key}={value}")
        out.append(lines)
    return out


def control(folder, model, step, rain, gauge, times, out, water=None):
    """The text of a control file. gauge is (name, longitude, latitude), times (begin, end)."""
    params, routing = blocks(folder, model)
    if water is not None:
        params = [f"iwu={water:g}" if p.lower().startswith("iwu=") else p for p in params]
    name, lon, lat = gauge
    begin, end = (t.strftime("%Y%m%d%H%M") for t in times)
    kind = "CrestParamSet" if model == "crest" else "SacParamSet"
    basic = (folder / "basic").as_posix()
    return "\n".join([
        "[Basic]", f"DEM={basic}/dem_usa.tif", f"DDM={basic}/fdir_usa.tif",
        f"FAM={basic}/facc_usa.tif", "PROJ=geographic", "ESRIDDM=true", "SelfFAM=false", "",
        "[PrecipForcing RAIN]", "TYPE=ASC", "UNIT=mm/h", "FREQ=1h", f"LOC={Path(rain).as_posix()}",
        "NAME=rain_YYYYMMDD_HH00.asc", "",
        "[PETForcing CLIMO]", "TYPE=TIF", "UNIT=mm/d", "FREQ=1h", f"LOC={(folder / 'PET').as_posix()}",
        "NAME=PET_MM_usa.tif", "",
        f"[Gauge {name}]", f"lon={lon:.6f}", f"lat={lat:.6f}", "outputts=true", "",
        "[Basin 0]", f"gauge={name}", "",
        f"[{kind} ABRFC]", f"gauge={name}", *params, "",
        "[kwparamset abrfc]", f"gauge={name}", *routing, "",
        "[Task Simu]", "STYLE=simu", f"MODEL={model}", "ROUTING=KW", "BASIN=0", "PRECIP=RAIN",
        "PET=CLIMO", f"OUTPUT={Path(out).as_posix()}", "PARAM_SET=abrfc", "ROUTING_PARAM_Set=abrfc",
        f"TIMESTEP={step}u", f"TIME_BEGIN={begin}", f"TIME_WARMEND={begin}", f"TIME_END={end}", "",
        "[Execute]", "task=Simu", ""])


def write_rain(path, values, rows, cols):
    """An ESRI ASCII grid of EF5's cells, mm/h, with its corner half a cell to the north-west.

    EF5 looks a cell's rain up at the north-west corner of the cell, in single precision. On a grid
    with the same edges the rounding takes the cell next to it as often as not."""
    with open(path, "w") as f:
        f.write(f"ncols {cols[1] - cols[0]}\nnrows {rows[1] - rows[0]}\n"
                f"xllcorner {WEST + CELL * (cols[0] - 0.5):.3f}\n"
                f"yllcorner {NORTH - CELL * (rows[1] - 0.5):.3f}\n"
                f"cellsize {CELL}\nNODATA_value -9999\n")
        np.savetxt(f, values, fmt="%.4f")


def window(kv):
    """((rows), (cols), (longitude, latitude of the gauge)): EF5's cells over the run's box."""
    from pyproj import Transformer
    to = Transformer.from_crs(kv["crs"], "EPSG:4269", always_xy=True)
    x0, y0, x1, y1 = (float(w) for w in kv["run_box"].split()[:4])
    lon, lat = to.transform([x0, x1, x0, x1], [y0, y0, y1, y1])
    cols = (int((min(lon) - WEST) / CELL) - MARGIN, int((max(lon) - WEST) / CELL) + 1 + MARGIN)
    rows = (int((NORTH - max(lat)) / CELL) - MARGIN, int((NORTH - min(lat)) / CELL) + 1 + MARGIN)
    return rows, cols, to.transform(*(float(w) for w in kv["gauge"].split()[1:3]))


def rain_files(out, data, download, start, end, rows, cols):
    """Write a file an hour; returns their number and the mean depth over the window (mm)."""
    hours = aorc.hours(start, end)
    total, stores = 0.0, {}
    for year in sorted({aorc.year_of(t) for t in hours}):
        if download:
            aorc.download_meta(data, year)
        store = aorc.Store(data, year)
        weights = Overlap(store.transform, store.shape, rows, cols)
        if download:
            own = [store.index(t) for t in hours if aorc.year_of(t) == year]
            aorc.download_chunks(data, year, store.chunks(own, weights))
        stores[year] = (store, weights)
    for t in hours:
        store, weights = stores[aorc.year_of(t)]
        depth = weights.apply(store.read(t, weights))
        total += depth.mean()
        write_rain(out / f"rain_{t:%Y%m%d_%H%M}.asc", depth, rows, cols)
    return len(hours), total


def main(argv=None):
    cmp.PROG = PROG
    p = argparse.ArgumentParser(prog=PROG, description="Write the input of EF5 for a storm of this case.")
    p.add_argument("--case", required=True, type=Path, help="a case of prepare_bear_creek.py")
    p.add_argument("--parameters", required=True, type=Path, help="the unpacked EF5 parameter archive")
    p.add_argument("--data", required=True, type=Path, help="folder of the AORC files")
    p.add_argument("--download", action="store_true", help="fetch the AORC files that are missing")
    p.add_argument("--out", required=True, type=Path, help="a new or empty folder")
    p.add_argument("--model", nargs="+", choices=sorted(MODELS), default=["crest"])
    p.add_argument("--step", nargs="+", type=int, default=[2], help="time steps, min (2)")
    p.add_argument("--warm-up", type=int, default=365, help="days before the case (365)")
    p.add_argument("--initial-water", type=float,
                   help="starting soil water, %% of the capacity (CREST; the archive's 75 without it)")
    a = p.parse_args(argv)
    for s in a.step:
        if s < 1 or s > 60 or 60 % s:
            cmp.fail(f"--step {s}: whole minutes that divide the hour (1 to 60)")
    if not 0 <= a.warm_up <= 3660:
        cmp.fail(f"--warm-up {a.warm_up}: 0 to 3660 days")
    if a.initial_water is not None:
        if not 0.0 <= a.initial_water <= 100.0:
            cmp.fail(f"--initial-water {a.initial_water:g}: 0 to 100 percent")
        if a.model != ["crest"]:
            cmp.fail("--initial-water: for CREST only")
    if len(set(a.step)) != len(a.step) or len(set(a.model)) != len(a.model):
        cmp.fail("--step, --model: a value is given twice")
    folder, out = a.parameters.resolve(), a.out.resolve()
    for path in (folder, out):
        if any(c.isspace() for c in str(path)):
            cmp.fail(f"{path}: EF5 reads no folder name with a space")
    for name in ("basic/dem_usa.tif", "basic/fdir_usa.tif", "basic/facc_usa.tif",
                 *(f"PET/PET_{m:02d}_usa.tif" for m in range(1, 13)), *(f"{m}.txt" for m in a.model)):
        if not (folder / name).is_file():
            cmp.fail(f"--parameters {folder}: no {name}")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        cmp.fail(f"--out {out}: not an empty folder")
    try:
        kv = cmp.read_kv(a.case / "case.txt")
        prepare(a, kv, folder, out)
    except FileNotFoundError as e:
        cmp.fail(f"{e.filename or e}: no such file")
    except PrepError as e:
        cmp.fail(str(e))


def prepare(a, kv, folder, out):
    start, end = (dt.datetime.fromisoformat(kv[k].replace("Z", "+00:00")) for k in ("start", "end"))
    begin = start - dt.timedelta(days=a.warm_up)
    if begin + dt.timedelta(hours=1) < aorc.FIRST_HOUR:
        cmp.fail(f"--warm-up {a.warm_up}: AORC starts on 1 February 1979, the run would on {begin:%Y-%m-%d}")
    rows, cols, (lon, lat) = window(kv)
    texts = {}
    for model in a.model:
        for step in a.step:
            name = f"{model}_{step}min"
            texts[name] = control(folder, model, step, out / "rain",
                                  (kv["gauge"].split()[0].removeprefix("USGS-"), lon, lat),
                                  (begin, end), out / name, a.initial_water)
    (out / "rain").mkdir(parents=True)
    try:
        n, depth = rain_files(out / "rain", a.data, a.download, begin, end, rows, cols)
    except BaseException:                                       # so that the same command can run again
        shutil.rmtree(out / "rain", ignore_errors=True)
        raise
    for name, text in texts.items():
        (out / name).mkdir()
        (out / f"{name}.txt").write_text(text)
    print(f"{PROG}: {begin:%Y-%m-%dT%H:%MZ} to {end:%Y-%m-%dT%H:%MZ}, {n} hours of rain, "
          f"{depth:.1f} mm over rows {rows[0]} to {rows[1]}, columns {cols[0]} to {cols[1]}")
    for name in texts:
        print(f"ef5 {out / name}.txt")


if __name__ == "__main__":
    main()
