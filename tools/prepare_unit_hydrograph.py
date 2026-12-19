#!/usr/bin/env python3
"""Write the inflow of basins outside the domain of a FLUME run from their
rain, by the NRCS dimensionless unit hydrograph.

usage: prepare_unit_hydrograph.py --basins FILE --out DIR
                                  (--rain DIR [--basin-crs CRS] | --hyetograph FILE)

For a short storm on a basin upstream of the domain, with no gauge on its
stream: the rain on the basin, less the losses, becomes the discharge at
the place where the stream enters the domain. The method is that of the
USDA NRCS National Engineering Handbook, Part 630, Chapter 16 (2007); see
flume_prep/unit_hydrograph.py and tools/README.md.

--basins lists the basins, one per line: a name (letters, digits and _),
the place of the inflow in the run (`point X Y` or `line X0 Y0 X1 Y1`, m,
written to flume.inflows as it is), then values as key=value:

    # name   where              values
    north    point 120 990      basin=north.geojson tc_h=1.5 cn=75
    west     line 0 400 0 460   basin=west.geojson tc_h=2.3 conductivity=3.3 suction=88.9
                                deficit=0.3      (one line in the file)

    basin=FILE        GeoJSON polygon(s) of the basin (with --rain); a path
                      relative to the folder of the basins file. The areas
                      of all its polygons are summed: they must not overlap
    area_km2=A        area of the basin (with --hyetograph), above 0
    tc_h=T            time of concentration, hours, above 0, at most 1000
    cn=N              runoff curve number, above 0, at most 100 (100: no loss)
    ia_ratio=R        initial abstraction over S, at least 0, below 1
                      (default 0.2; only with cn)
    conductivity=K    Green-Ampt conductivity, mm/h, at least 0
    suction=P         Green-Ampt suction head, mm, at least 0
    deficit=D         Green-Ampt moisture deficit, 0 to 1
    prf=F             peak rate factor, 100 to 600: the gamma curve of the
                      handbook's Eq. 16-1 in place of its standard curve
                      (Table 16-2, peak rate factor 484)
    step_s=S          block of time, s, above 0, at most 0.25 Tp
                      (default 2/15 of the time of concentration)

Each basin needs tc_h, and either cn or the three Green-Ampt values.

--rain DIR is the out directory of a prepare_rain.py run on a grid that
holds every basin: the rain of a basin is the mean of the grids over its
polygon, each rain cell weighted by its area inside. The polygons are on
the coordinate system of that rain unless --basin-crs names theirs (for
example EPSG:4326 for a polygon in longitude and latitude; needs pyproj).
Time 0 is the --start of that rain: give the same --start to the rain of
the run itself.

--hyetograph FILE is one rain for every basin: lines of a time (s) and a
rate (mm/h) held to the next time, as flume.rain.file (the hyetograph.txt
of prepare_design_storm.py), ending with a rate of 0.

The out directory is a folder of this script's own (empty, or written by
it before; not that of prepare_gauges.py). It receives inflow_<name>.txt (time s, discharge m3/s,
linear between the times), basin_<name>.txt (the rain and the rain excess
of each block), unit_hydrograph.inputs (the FLUME keys) and
unit_hydrograph.txt (the numbers of each basin).
"""
import argparse
import datetime as dt
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import unit_hydrograph as uh  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

NAME = re.compile(r"[A-Za-z0-9_]+")
KEYS = ("basin", "area_km2", "tc_h", "cn", "ia_ratio", "conductivity", "suction", "deficit",
        "prf", "step_s")
GREEN_AMPT = ("conductivity", "suction", "deficit")
MAX_TC_H = 1000.0


def parse(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--basins", type=Path, required=True)
    p.add_argument("--rain", type=Path)
    p.add_argument("--hyetograph", type=Path)
    p.add_argument("--basin-crs")
    p.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _number(text, what, key):
    try:
        v = float(text)
    except ValueError:
        raise PrepError(f"{what}: {key}{'' if key.endswith(' ') else '='}{text} is not a number")
    if not math.isfinite(v):
        raise PrepError(f"{what}: {key}{'' if key.endswith(' ') else '='}{text} is not finite")
    return v


def read_basins(path, gridded):
    """The basins file: a list of dicts name, where, line and the values."""
    try:
        lines = path.read_text().splitlines()
    except (OSError, UnicodeError) as e:
        raise PrepError(f"--basins {path}: {e}")
    basins, seen = [], {}
    for n, line in enumerate(lines, 1):
        words = line.split("#", 1)[0].split()
        if not words:
            continue
        what = f"--basins {path} line {n}"
        name = words[0]
        if not NAME.fullmatch(name):
            raise PrepError(f"{what}: name '{name}' must be letters, digits and _")
        if name.lower() in seen:
            raise PrepError(f"{what}: name '{name}' also on line {seen[name.lower()]} (names "
                            f"may not differ only in case)")
        seen[name.lower()] = n
        count = {"point": 2, "line": 4}.get(words[1] if len(words) > 1 else "")
        if count is None or len(words) < 2 + count or any("=" in w for w in words[2:2 + count]):
            raise PrepError(f"{what}: after the name give 'point X Y' or 'line X0 Y0 X1 Y1'")
        xy = [_number(w, what, words[1] + " ") for w in words[2:2 + count]]
        if count == 4 and xy[:2] == xy[2:]:
            raise PrepError(f"{what}: the two ends of the line are the same point")
        b = {"name": name, "where": (words[1], xy), "line": n}
        for w in words[2 + count:]:
            key, eq, text = w.partition("=")
            if not eq or key not in KEYS:
                raise PrepError(f"{what}: '{w}' is not one of {', '.join(k + '=' for k in KEYS)}")
            if not text:
                raise PrepError(f"{what}: {key}= has no value")
            if key in b:
                raise PrepError(f"{what}: {key}= given twice")
            b[key] = text if key == "basin" else _number(text, what, key)
        _check(b, what, gridded, path.parent)
        basins.append(b)
    if not basins:
        raise PrepError(f"--basins {path}: no basin listed")
    return basins


def _check(b, what, gridded, folder):
    """The values of one basin, each in its range; stops otherwise."""
    if gridded:
        if "basin" not in b or "area_km2" in b:
            raise PrepError(f"{what}: with --rain give basin=FILE and no area_km2= (the area is "
                            f"that of the polygon)")
        b["basin"] = (folder / b["basin"]).resolve()
    else:
        if "area_km2" not in b or "basin" in b:
            raise PrepError(f"{what}: with --hyetograph give area_km2=A and no basin=")
        if not b["area_km2"] > 0.0:
            raise PrepError(f"{what}: area_km2={b['area_km2']:g} must be above 0")
    if "tc_h" not in b:
        raise PrepError(f"{what}: tc_h= (the time of concentration, hours) is required")
    if not 0.0 < b["tc_h"] <= MAX_TC_H:
        raise PrepError(f"{what}: tc_h={b['tc_h']:g} must be above 0 and at most {MAX_TC_H:g}")
    ga = [k for k in GREEN_AMPT if k in b]
    if ("cn" in b) == bool(ga):
        raise PrepError(f"{what}: give either cn= or the three of "
                        f"{', '.join(k + '=' for k in GREEN_AMPT)}")
    if "cn" in b:
        if not 0.0 < b["cn"] <= 100.0:
            raise PrepError(f"{what}: cn={b['cn']:g} must be above 0 and at most 100")
        if not 0.0 <= b.get("ia_ratio", 0.2) < 1.0:
            raise PrepError(f"{what}: ia_ratio={b['ia_ratio']:g} must be at least 0 and below 1")
    else:
        if len(ga) != len(GREEN_AMPT):
            missing = [k for k in GREEN_AMPT if k not in b]
            raise PrepError(f"{what}: Green-Ampt also needs {', '.join(k + '=' for k in missing)}")
        if "ia_ratio" in b:
            raise PrepError(f"{what}: ia_ratio= is read only with cn=")
        for k in ("conductivity", "suction"):
            if b[k] < 0.0:
                raise PrepError(f"{what}: {k}={b[k]:g} must be at least 0")
        if not 0.0 <= b["deficit"] <= 1.0:
            raise PrepError(f"{what}: deficit={b['deficit']:g} must be from 0 to 1")
    if "prf" in b and not uh.PRF_RANGE[0] <= b["prf"] <= uh.PRF_RANGE[1]:
        raise PrepError(f"{what}: prf={b['prf']:g} must be from {uh.PRF_RANGE[0]:g} to "
                        f"{uh.PRF_RANGE[1]:g}")
    tc = b["tc_h"] * 3600.0
    step = b.get("step_s", uh.STEP_OF_TC * tc)
    limit = tc * 0.3 / 1.75         # step = 0.25 (step/2 + 0.6 Tc)
    if not 0.0 < step <= limit * (1.0 + 1e-12):
        raise PrepError(f"{what}: step_s={step:g} must be above 0 and at most 0.25 Tp, which "
                        f"for tc_h={b['tc_h']:g} is {limit:g} s")
    b["step"] = step


def _to_rain_crs(rings, basin_crs, rain_crs):
    try:
        from pyproj import CRS, Transformer
        from pyproj.exceptions import CRSError
    except ImportError:
        raise PrepError("--basin-crs needs the Python package pyproj")
    try:
        src, dst = CRS.from_user_input(basin_crs), CRS.from_user_input(rain_crs)
    except CRSError as e:
        raise PrepError(f"--basin-crs {basin_crs} (rain on {rain_crs}): {e}")
    if src == dst:
        return rings
    tr = Transformer.from_crs(src, dst, always_xy=True)
    out = []
    for a, sign in rings:
        x, y = tr.transform(a[:, 0], a[:, 1])
        b = np.column_stack([x, y])
        if not np.isfinite(b).all():
            raise PrepError(f"--basin-crs {basin_crs}: a point of the basin has no place on "
                            f"{rain_crs}")
        out.append((b, sign))
    return out


def one_basin(b, times, rates, area):
    """The inflow of a basin from the rain rates (mm/h) held from `times`
    (s): a dict of the table and the numbers."""
    step = b["step"]
    rain = uh.block_depths(times, rates, step)
    if "cn" in b:
        excess = uh.cn_excess(rain, b["cn"], b.get("ia_ratio", 0.2))
    else:
        excess = uh.green_ampt_excess(rain, step / 3600.0, b["conductivity"], b["suction"],
                                      b["deficit"])
    u, tp, factor = uh.unit_hydrograph(area, b["tc_h"] * 3600.0, step, b.get("prf"))
    q = uh.convolve(excess / 1000.0, u)
    t = np.arange(len(q)) * step
    k = int(np.argmax(q))
    return {"t": t, "q": q, "rain": rain, "excess": excess, "tp": tp, "factor": factor,
            "unit_peak": float(u.max()), "peak": float(q[k]), "t_peak": float(t[k]),
            "volume": math.fsum(q) * step, "area": area}


def _one(b, times, rates, area, what, rain):
    """one_basin, its stops named after the line of the basin and the rain."""
    try:
        return one_basin(b, times, rates, area)
    except PrepError as e:
        step = (f"step_s={b['step_s']:g}" if "step_s" in b
                else f"2/15 of tc_h={b['tc_h']:g}, {b['step']:g} s")
        raise PrepError(f"{what}, {rain}: {e} (the block is {step})")


def _losses(b):
    if "cn" in b:
        return f"curve number {b['cn']:g}, initial abstraction {b.get('ia_ratio', 0.2):g} S"
    return (f"Green-Ampt conductivity {b['conductivity']:g} mm/h, suction {b['suction']:g} mm, "
            f"deficit {b['deficit']:g}")


def run(a, log=print):
    if (a.rain is None) == (a.hyetograph is None):
        raise PrepError("give one of --rain DIR and --hyetograph FILE")
    if a.basin_crs is not None and a.rain is None:
        raise PrepError("--basin-crs is read only with --rain")
    out = a.out.resolve()
    if '"' in str(out):
        raise PrepError(f"--out {out}: a path with a double quote cannot go in a FLUME deck")
    if out.exists() and (not out.is_dir() or (any(out.iterdir())
                                              and not (out / "unit_hydrograph.txt").is_file())):
        raise PrepError(f"--out {out}: not an empty folder and not one this script wrote (no "
                        f"unit_hydrograph.txt); give the inflows a folder of their own, apart "
                        f"from that of prepare_gauges.py, whose inflow_*.txt it would replace")
    basins = read_basins(a.basins, a.rain is not None)

    # every basin is read and computed before anything is written
    results = []
    if a.rain is not None:
        folder = a.rain.resolve()
        times, files, crs, start = uh.read_rain_index(folder)
        source = f"rain {folder} (crs {crs})"
        stamp = f"t = 0 at {start} (the start of the rain)"
        for b in basins:
            what = f"--basins {a.basins} line {b['line']}"
            rings, left_out = uh.read_rings(b["basin"])
            if a.basin_crs is not None:
                rings = _to_rain_crs(rings, a.basin_crs, crs)
            rates, area, cells = uh.basin_rain(rings, times, files, what)
            r = _one(b, times, rates, area, what, f"--rain {folder}")
            r["cells"], r["left_out"] = cells, left_out
            r["polygons"] = sum(1 for _, sign in rings if sign > 0)
            results.append(r)
    else:
        times, rates = uh.read_hyetograph(a.hyetograph)
        source = f"hyetograph {a.hyetograph.resolve()}"
        stamp = "t = 0 at the time 0 of the hyetograph"
        for b in basins:
            what = f"--basins {a.basins} line {b['line']}"
            results.append(_one(b, times, rates, b["area_km2"] * 1e6, what,
                                f"--hyetograph {a.hyetograph}"))

    today = dt.date.today().isoformat()
    deck = [f"# Written by tools/prepare_unit_hydrograph.py on {today}, {stamp}\n"
            "# The file paths are absolute: write this again if the out directory moves.\n"
            "# A run takes one flume.inflows.names: with other inflows (gauges.inputs),\n"
            "# write one line with all the names in your own deck and take the line\n"
            "# out of this file and of the other.\n"
            "flume.inflows.names = " + " ".join(b["name"] for b in basins) + "\n"]
    report = [f"date {today}\nsource {source}\ntime {stamp}\n"
              "method NRCS dimensionless unit hydrograph, NEH Part 630 Chapter 16 (2007); "
              "no base flow\n"]
    tables = []
    for b, r in zip(basins, results):
        name = f"inflow_{b['name']}.txt"
        kind, xy = b["where"]
        deck.append(f"flume.inflows.{b['name']}.{'location' if kind == 'point' else 'line'} = "
                    f"{' '.join(repr(v) for v in xy)}\n"
                    f"flume.inflows.{b['name']}.file = \"{out / name}\"\n"
                    f"flume.inflows.{b['name']}.interpolation = linear\n")
        curve = (f"gamma curve of peak rate factor {b['prf']:g}" if "prf" in b
                 else "standard curve (peak rate factor 484)")
        head = (f"# Unit-hydrograph inflow of basin {b['name']}: {r['area'] / 1e6:.6g} km2, "
                f"Tc {b['tc_h']:g} h, {curve}, {_losses(b)}\n"
                f"# NEH Part 630 Chapter 16; values at instants, linear between them "
                f"(interpolation = linear), {stamp}\n"
                "# time (s)  discharge (m3/s)\n")
        tables.append((name, head, r["t"], r["q"]))
        blocks = np.arange(len(r["rain"])) * b["step"]
        tables.append((f"basin_{b['name']}.txt",
                       f"# Basin {b['name']}: mean rain and rain excess of each block of "
                       f"{b['step']:.17g} s, {stamp}\n"
                       "# start of the block (s)  rain (mm)  rain excess (mm)\n",
                       blocks, np.column_stack([r["rain"], r["excess"]])
                       if len(blocks) else np.zeros((0, 2))))
        rain_mm, excess_mm = math.fsum(r["rain"]), math.fsum(r["excess"])
        line = (f"inflow {b['name']}: area {r['area'] / 1e6:.6g} km2, Tc {b['tc_h']:g} h, block "
                f"{b['step']:.6g} s, Tp {r['tp']:.6g} s, {curve}, unit peak "
                f"{r['unit_peak'] / 1000.0:.6g} m3/s per mm, volume factor {r['factor']:.6f}; "
                f"{_losses(b)}; rain {rain_mm:.6g} mm, rain excess {excess_mm:.6g} mm; peak "
                f"{r['peak']:.6g} m3/s at {r['t_peak']:.6g} s, volume {r['volume']:.6g} m3, "
                f"ends at {r['t'][-1]:.6g} s")
        if "cells" in r:
            line += f"; {r['polygons']} polygon(s), {r['cells']} rain cells under the basin"
            if r["left_out"]:
                line += f", {r['left_out']} feature(s) that are not polygons left out"
        if r["area"] / 1e6 > uh.NEH_MAX_AREA_KM2:
            line += ("; note: above the 20 square miles (51.8 km2) the handbook suggests for "
                     "one subarea")
        if excess_mm == 0.0:
            line += "; note: no rain excess, the inflow is 0"
        report.append(line + "\n")

    # write: the files of an earlier run go first, so none is left to mix with these
    try:
        out.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        raise PrepError(f"--out {out}: {e}")
    for old in ["unit_hydrograph.inputs", "unit_hydrograph.txt"] + sorted(
            q.name for pat in ("inflow_*.txt", "basin_*.txt") for q in out.glob(pat)):
        (out / old).unlink(missing_ok=True)
    for name, head, t, v in tables:
        with open(out / name, "w") as f:
            f.write(head)
            for ti, vi in zip(t, np.atleast_1d(v)):
                f.write(f"{ti:.17g} " + " ".join(f"{x:.17g}" for x in np.atleast_1d(vi)) + "\n")
    (out / "unit_hydrograph.inputs").write_text("".join(deck))
    (out / "unit_hydrograph.txt").write_text("".join(report))
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_unit_hydrograph.py: {e}")
    print((out / "unit_hydrograph.txt").read_text(), end="")


if __name__ == "__main__":
    main()
