#!/usr/bin/env python3
"""Write the inflows, gauges and high-water marks of a FLUME run from USGS records.

usage: prepare_gauges.py --crs EPSG:26918 --lower X0 Y0 --cells NX NY --cell DX
                         --start YYYY-MM-DDTHH:MM --end YYYY-MM-DDTHH:MM
                         --sites FILE --data DIR [--download] --out DIR
                         [--marks CSV --mark-columns X Y Z [ID]
                          [--mark-crs EPSG:4326] [--mark-z-scale S]]
                         [--geoglows retrospective|forecast
                          [--forecast-date YYYYMMDD] [--member M]]

The run is NX x NY cells of DX m from the lower left corner (X0, Y0) in
--crs, as for prepare_rasters.py and prepare_rain.py. Time 0 of the run is
--start (UTC).

--sites lists the gauges (see flume_prep/gauges.py and tools/README.md).
--download fetches each record of [start, end] from the USGS Water Data
APIs into DIR/usgs/, keeping any file already there. An inflow with
lag=S (s) in --sites is the gauge's record written S later: its record is
that of [start - S, end - S], moved outward to whole seconds and widened
by 1 h at each end, so that values on both sides of the run are there.
The table keeps the values from the last at or before time 0 to the first
at or after the end of the run; its first time can be below 0. If the
values stop short of either end of the run by more than the median
interval between them, or the record holds one value, the script stops.
This holds for any lag=, 0 included.

A stage line with datum=NAME@STATION takes its gauge datum from the tidal
datum NAME (MHHW, MHW, DTL, MTL, MSL, MLW or MLLW) of the NOAA CO-OPS tide
station STATION: NAME - NAVD88 of the station's published datums, read
from DIR/coops/ (--download fetches them; see flume_prep/coops.py). A
tidal site, whose discharge turns negative, serves as a stage, not as an
inflow.

A site GEOGLOWS-<river id> is a reach of the GEOGLOWS Hydrological Model
Version 2, for a river with no gauge: an inflow only, from the hourly
retrospective simulation (--geoglows retrospective, the default) or from
the ensemble forecast issued at 00 UTC of --forecast-date (--geoglows
forecast; --member 1 to 52, or mean, median, min or max of members 1 to
51, default mean). --download fetches them into DIR/geoglows/. Their
values are means over an interval, written at its start with
interpolation = step (see flume_prep/geoglows.py).

The out directory receives inflow_<name>.txt (time s, discharge m3/s) for
each inflow, stage_<name>.txt (time s, water-surface elevation m) for each
stage gauge, marks.txt with --marks, gauges.inputs (the FLUME keys) and
gauges.txt (the sources and the counts). compare_gauges.py scores a run
against them.
"""
import argparse
import datetime as dt
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import coops, geoglows, usgs  # noqa: E402
from flume_prep.gauges import cell_of, inside, read_marks, read_sites  # noqa: E402
from flume_prep.grid import Grid, PrepError  # noqa: E402
from flume_prep.mrms import parse_time  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="prepare_gauges.py", description=__doc__.split("\n")[0])
    p.add_argument("--crs", required=True)
    p.add_argument("--lower", nargs=2, type=float, required=True, metavar=("X0", "Y0"))
    p.add_argument("--cells", nargs=2, type=int, required=True, metavar=("NX", "NY"))
    p.add_argument("--cell", type=float, required=True, metavar="DX")
    p.add_argument("--start", required=True)
    p.add_argument("--end", required=True)
    p.add_argument("--sites", type=Path, required=True)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--marks", type=Path)
    p.add_argument("--mark-columns", nargs="+", metavar="COLUMN")
    p.add_argument("--mark-crs", help="default EPSG:4326")
    p.add_argument("--mark-z-scale", type=float, help="default 1")
    p.add_argument("--geoglows", choices=("retrospective", "forecast"),
                   help="default retrospective")
    p.add_argument("--forecast-date", metavar="YYYYMMDD")
    p.add_argument("--member", help="1 to 52, mean, median, min or max (default mean)")
    return p.parse_args(argv)


def trapezoid(t, v):
    """The integral of v over t, linear between the values (as FLUME reads them)."""
    t, v = np.asarray(t, float), np.asarray(v, float)
    return float((0.5 * (v[1:] + v[:-1]) * np.diff(t)).sum())


def write_table(path, head, times, values):
    with open(path, "w") as f:
        f.write(head)
        for t, v in zip(times, values):
            f.write(f"{t:.17g} {v:.17g}\n")


LAG_MARGIN = 3600            # s, read on each side of the moved period of a lagged inflow


def lag_window(start, end, lag):
    """The period of the gauge's record for a run of [start, end] with
    lag= `lag` s: [start - lag, end - lag], moved outward to whole seconds
    and widened by LAG_MARGIN at each end."""
    return (start - dt.timedelta(seconds=math.ceil(lag) + LAG_MARGIN),
            end - dt.timedelta(seconds=math.floor(lag) - LAG_MARGIN))


def lagged(times, vals, lag, span, path, site, window):
    """(times, values) of a record moved `lag` s later, from the last value
    at or before time 0 to the first at or after `span` s, the end of the
    run. The values must reach both ends of the run to within the median
    interval between them; else stop."""
    need = (f"{path}: lag={lag!r} of {site} needs its record from {usgs._stamp(window[0])} to "
            f"{usgs._stamp(window[1])} (the run moved by the lag, and {LAG_MARGIN} s more at "
            f"each end)")
    if len(times) < 2:
        raise PrepError(f"{need}, but the record holds one value: its sampling interval is "
                        f"not known and no table can be made of it. Give a run period that "
                        f"the record covers")
    out = [t + lag for t in times]
    step = float(np.median(np.diff(times)))
    if out[0] > step or span - out[-1] > step:
        raise PrepError(f"{need}, but with the lag its values go from {out[0]:g} to "
                        f"{out[-1]:g} s of a run of 0 to {span:g} s, short by more than the "
                        f"median interval between them, {step:g} s; the table would hold an "
                        f"end value in place of the record. Give a run period that the record "
                        f"covers")
    lo = max((k for k, t in enumerate(out) if t <= 0.0), default=0)
    hi = min((k for k, t in enumerate(out) if t >= span), default=len(out) - 1)
    return out[lo:hi + 1], vals[lo:hi + 1]


def run(a, log=print):
    grid = Grid(a.crs, a.lower[0], a.lower[1], a.cells[0], a.cells[1], a.cell)
    start = parse_time(a.start, "--start")
    end = parse_time(a.end, "--end")
    if end <= start:
        raise PrepError(f"--end {a.end} must be after --start {a.start}")
    if a.marks is None and (a.mark_columns is not None or a.mark_crs is not None
                            or a.mark_z_scale is not None):
        raise PrepError("--mark-columns, --mark-crs and --mark-z-scale need --marks")
    out = a.out.resolve()
    if '"' in str(out):
        raise PrepError(f"--out {out}: a path with a double quote cannot go in a FLUME deck")
    sites = read_sites(a.sites, grid)
    reaches = [s for s in sites if geoglows.is_geoglows(s["site"])]
    if not reaches and (a.geoglows is not None or a.forecast_date is not None
                        or a.member is not None):
        raise PrepError("--geoglows, --forecast-date and --member need a GEOGLOWS- site in "
                        "--sites")
    product = a.geoglows or "retrospective"
    if product == "forecast":
        if a.forecast_date is None:
            raise PrepError("--geoglows forecast needs --forecast-date YYYYMMDD")
        issue = geoglows.parse_date(a.forecast_date)
        member = geoglows.parse_member(a.member if a.member is not None else "mean")
    elif a.forecast_date is not None or a.member is not None:
        raise PrepError("--forecast-date and --member need --geoglows forecast")
    marks, left_out = [], 0
    if a.marks is not None:
        cols = a.mark_columns or []
        if len(cols) not in (3, 4) or len(set(cols)) != len(cols):
            raise PrepError("--marks needs --mark-columns X Y Z [ID] (3 or 4 different "
                            "column names)")
        crs = a.mark_crs if a.mark_crs is not None else "EPSG:4326"
        z_scale = a.mark_z_scale if a.mark_z_scale is not None else 1.0
        marks, left_out = read_marks(a.marks, cols, crs, z_scale, grid)
        if not marks:
            raise PrepError(f"--marks {a.marks}: none of its {left_out} marks is in the domain")
    folder = a.data.resolve() / "usgs"
    gg_folder = a.data.resolve() / "geoglows"
    co_folder = a.data.resolve() / "coops"

    # every record is read and checked, and every table made, before anything is written
    recs, fetched, fetched_gg = {}, 0, 0
    tide, fetched_co = {}, 0          # the datums of each CO-OPS station used
    for s in sites:
        if s["tidal_datum"] is not None and s["tidal_datum"][1] not in tide:
            station = s["tidal_datum"][1]
            p = co_folder / coops.record_name(station)
            if not p.exists():
                if not a.download:
                    raise PrepError(f"--data {co_folder}: no record {p.name}; give --download")
                co_folder.mkdir(parents=True, exist_ok=True)
                coops.download(station, p, log)
                fetched_co += 1
            tide[station] = (p, coops.load(p, station))
        if geoglows.is_geoglows(s["site"]):
            rid = geoglows.river_id(s["site"], "--sites")
            req = (geoglows.retro_request(rid, start, end) if product == "retrospective"
                   else geoglows.request_of(rid, geoglows.ENSEMBLE, date=issue))
            key = (s["site"], "geoglows")
            if key in recs:
                continue
            p = gg_folder / geoglows.record_name(req)
            if not p.exists():
                if not a.download:
                    raise PrepError(f"--data {gg_folder}: no record {p.name}; give --download")
                gg_folder.mkdir(parents=True, exist_ok=True)
                geoglows.download(req, p, log)
                fetched_gg += 1
            rec = geoglows.load(p, req)
            ivs = geoglows.intervals(rec, p, None if product == "retrospective" else member)
            try:
                recs[key] = (p, rec) + geoglows.table(ivs, start, end)
            except PrepError as e:
                raise PrepError(f"{p}: {e}")
            continue
        param = usgs.DISCHARGE if s["use"] == "inflow" else usgs.GAGE_HEIGHT
        lag = s["lag"]
        w0, w1 = (start, end) if lag is None else lag_window(start, end, lag)
        key = (s["site"], param, w0, w1)
        if key in recs:
            continue
        p = folder / usgs.record_name(s["site"], param, w0, w1)
        if not p.exists():
            if not a.download:
                raise PrepError(f"--data {folder}: no record {p.name}"
                                + ("" if lag is None else
                                   f" (--sites line {s['line']}: lag={lag!r}, so the record of "
                                   f"{usgs._stamp(w0)} to {usgs._stamp(w1)})")
                                + "; give --download")
            folder.mkdir(parents=True, exist_ok=True)
            usgs.download(s["site"], param, w0, w1, p, log)
            fetched += 1
        rec = usgs.load(p, s["site"], param, w0, w1)
        recs[key] = (p, rec) + usgs.series(rec, p, start)

    from pyproj import Transformer
    to_run = Transformer.from_crs("EPSG:4326", grid.crs, always_xy=True)  # the API gives CRS84
    stamp = f"t = 0 at {start:%Y-%m-%dT%H:%M:%S} UTC"
    tables, inflows, stages, report = [], [], [], []
    if product == "retrospective":
        what = "retrospective hourly mean"
    else:
        what = f"forecast of {a.forecast_date} 00 UTC, " + (
            f"member {member}" if isinstance(member, int)
            else f"{member} of members 1 to {geoglows.MEMBERS}")
    for s in sites:
        if geoglows.is_geoglows(s["site"]):
            p, rec, times, v, t_end, vol, peak = recs[(s["site"], "geoglows")]
            rid = rec["request"]["river_id"]
            name = f"inflow_{s['name']}.txt"
            head = (f"# GEOGLOWS v2 river {rid}, {what} discharge in m3/s, "
                    f"each held to the next time (interpolation = step), {stamp}\n"
                    f"# {geoglows.CREDIT} (see gauges.txt)\n")
            scaled = ""
            if s["scale"] is not None:
                v, vol, peak = [x * s["scale"] for x in v], vol * s["scale"], peak * s["scale"]
                head += f"# times {s['scale']!r} (scale= of the sites file)\n"
                scaled = f", times {s['scale']!r} (scale=)"
            tables.append((name, head + "# time (s)  discharge (m3/s)\n", times, v))
            inflows.append((s, name))
            line = (f"inflow {s['name']} {s['site']} (GEOGLOWS {what}{scaled}): {len(times)} "
                    f"values from {times[0]:g} to {t_end:g} s; peak {peak:.6g} m3/s, volume "
                    f"{vol:.6g} m3 inside the period")
            report.append(line)
            continue
        param = usgs.DISCHARGE if s["use"] == "inflow" else usgs.GAGE_HEIGHT
        lag = s["lag"]
        w0, w1 = (start, end) if lag is None else lag_window(start, end, lag)
        p, rec, times, vals, provisional, qualified = recs[(s["site"], param, w0, w1)]
        if lag is not None:
            times, vals = lagged(times, vals, lag, (end - start).total_seconds(), p, s["site"],
                                 (w0, w1))
        loc = rec["location"]
        line = (f"{s['use']} {s['name']} {s['site']} ({loc.get('name')}): {len(times)} values "
                f"from {times[0]:g} to {times[-1]:g} s")
        gaps = np.diff(times)
        line += f", largest gap {gaps.max() if gaps.size else 0:g} s"
        line += f", {provisional} not approved" if provisional else ", all approved"
        if qualified:
            line += ", qualifiers " + " ".join(f"{k}:{v}" for k, v in sorted(qualified.items()))
        if s["use"] == "inflow":
            v = np.asarray(vals)
            if (v < 0.0).any():
                k = int(np.argmax(v < 0.0))
                raise PrepError(f"{p}: discharge {v[k]:g} m3/s below 0 at {times[k]:g} s "
                                f"({int((v < 0.0).sum())} of {v.size} values below 0, the "
                                f"lowest {v.min():g} m3/s; a tidal site?); FLUME's inflows "
                                f"take discharges of at least 0. Use a tidal site as a "
                                f"stage: its table of water-surface elevation can be the "
                                f"file of a stage boundary (flume.bc.<name>.file)")
            name = f"inflow_{s['name']}.txt"
            head = f"# USGS {s['site']} discharge (00060) in m3/s, {stamp}\n"
            if s["scale"] is not None:
                v = v * s["scale"]
                head += (f"# times {s['scale']!r} (scale= of the sites file: the ratio of the "
                         f"drainage areas)\n")
                line += f"; times {s['scale']!r} (scale=)"
            if lag is not None:
                head += (f"# lag {lag!r} s ({lag / 3600.0:.6g} h) (lag= of the sites file: the "
                         f"gauge's value of time T is written at T + lag,\n"
                         f"# the travel time between the gauge and the inflow; from the "
                         f"record of {usgs._stamp(w0)} to {usgs._stamp(w1)})\n")
                line += (f"; lag {lag!r} s ({lag / 3600.0:.6g} h) (lag=), the record of "
                         f"{usgs._stamp(w0)} to {usgs._stamp(w1)}")
            tables.append((name, head + "# time (s)  discharge (m3/s)\n", times, v))
            inflows.append((s, name))
            line += (f"; peak {v.max():.6g} m3/s, volume {trapezoid(times, v):.6g} m3 from the "
                     f"first to the last value")
        else:
            if s["tidal_datum"] is not None:
                tidal, station = s["tidal_datum"]
                datum, d, ref, epoch = coops.offset(tide[station][1], tidal, tide[station][0])
                how = (f"datum={tidal}@{station} of the sites file: {tidal} {d!r} m - "
                       f"{coops.REFERENCE} {ref!r} m above the station datum of NOAA CO-OPS "
                       f"station {station}, epoch {epoch}")
            elif s["datum"] is not None:
                datum, how = s["datum"], "datum= of the sites file"
            else:
                datum, how = usgs.datum_m(rec, p), f"USGS altitude {loc['altitude_ft']} ft NAVD88"
            z = datum + np.asarray(vals)
            at = s["at"]
            if at is None:
                at = to_run.transform(loc["lon"], loc["lat"])
                if not inside(grid, *at):
                    raise PrepError(f"--sites line {s['line']}: {s['site']} at ({at[0]!r}, "
                                    f"{at[1]!r}) is outside the domain; give 'at X Y'")
            name = f"stage_{s['name']}.txt"
            tables.append((name, f"# USGS {s['site']} gage height (00065) + gauge datum "
                           f"{datum:.6g} m ({how}), {stamp}\n"
                           "# time (s)  water-surface elevation (m)\n", times, z))
            stages.append((s, at, name))
            line += (f"; gauge datum {datum:.6g} m ({how}), at ({at[0]!r}, {at[1]!r}), cell "
                     f"{cell_of(grid, *at)}, peak {z.max():.6g} m")
        if times[0] > 0.0 or times[-1] < (end - start).total_seconds():
            line += "; does not span the whole period (FLUME holds the end values)"
        report.append(line)

    deck = [f"# Written by tools/prepare_gauges.py on {dt.date.today().isoformat()}, {stamp}\n"
            "# The file paths are absolute: write this again if the out directory moves.\n"]
    if inflows:
        deck.append("flume.inflows.names = " + " ".join(s["name"] for s, _ in inflows) + "\n")
        for s, name in inflows:
            kind, xy = s["where"]
            deck.append(f"flume.inflows.{s['name']}.{'location' if kind == 'point' else 'line'}"
                        f" = {' '.join(repr(v) for v in xy)}\n"
                        f"flume.inflows.{s['name']}.file = \"{out / name}\"\n"
                        f"flume.inflows.{s['name']}.interpolation = "
                        f"{'step' if geoglows.is_geoglows(s['site']) else 'linear'}\n")
    if stages:
        deck.append("# gauges write at the lines of the water-balance log: flume.log_int > 0\n")
        deck.append("flume.gauges.names = " + " ".join(s["name"] for s, _, _ in stages) + "\n")
        for s, at, _ in stages:
            deck.append(f"flume.gauges.{s['name']}.location = {at[0]!r} {at[1]!r}\n")
    if marks:
        deck.append("# the marks are scored on the largest depth: flume.flood_maps = 1\n")
    n_usgs = sum(1 for k in recs if k[1] != "geoglows")
    source = f"local {folder}" if n_usgs else ""
    if reaches:
        source += ("; " if source else "") + f"local {gg_folder}"
    got = [(n, api) for n, api in ((fetched, usgs.API), (fetched_gg, geoglows.API)) if n]
    if len(got) == 1:
        source += f", {got[0][0]} of {len(recs)} records downloaded from {got[0][1]}"
    elif got:
        source += (f", {fetched + fetched_gg} of {len(recs)} records downloaded: "
                   + " and ".join(f"{n} from {api}" for n, api in got))
    if reaches:
        days = sorted({recs[k][1]["downloaded"] for k in recs if k[1] == "geoglows"})
        source += (f"\ncredit GEOGLOWS Hydrological Model Version 2 was accessed on "
                   f"{', '.join(days)} from {geoglows.REGISTRY}, through {geoglows.API}; "
                   f"{geoglows.TERMS}")
    if tide:
        days = sorted({rec["downloaded"] for _, rec in tide.values()
                       if isinstance(rec.get("downloaded"), str)})
        source += (f"\ndatums of NOAA CO-OPS station{'s' if len(tide) > 1 else ''} "
                   f"{', '.join(sorted(tide))}: local {co_folder}"
                   + (f", {fetched_co} of {len(tide)} records downloaded" if fetched_co else "")
                   + f", from {coops.API}"
                   + (f", accessed on {', '.join(days)}" if days else "")
                   + f"; credit {coops.SOURCE}, a U.S. Government work in the public domain")

    # write: the files of an earlier run go first, so none is left to mix with these
    out.mkdir(parents=True, exist_ok=True)
    for old in ["gauges.inputs", "gauges.txt", "marks.txt"] + sorted(
            q.name for pat in ("inflow_*.txt", "stage_*.txt") for q in out.glob(pat)):
        (out / old).unlink(missing_ok=True)
    for name, head, times, values in tables:
        write_table(out / name, head, times, values)
    if marks:
        with open(out / "marks.txt", "w") as f:
            f.write(f"# {len(marks)} high-water marks of {a.marks} in the domain, {left_out} "
                    f"left out; elevation in m (x {z_scale!r})\n"
                    "# id  x (m)  y (m)  elevation (m)  i  j\n")
            for mid, x, y, z, i, j in marks:
                f.write(f"{mid} {x!r} {y!r} {z!r} {i} {j}\n")
    (out / "gauges.inputs").write_text("".join(deck))
    (out / "gauges.txt").write_text(
        f"date {dt.date.today().isoformat()}\ncrs {grid.crs}\nx0 {grid.x0!r}\ny0 {grid.y0!r}\n"
        f"nx {grid.nx}\nny {grid.ny}\ncell {grid.cell!r}\n"
        f"start {start:%Y-%m-%dT%H:%M:%S}Z\nend {end:%Y-%m-%dT%H:%M:%S}Z\nsource {source}\n"
        + "".join(f"{r}\n" for r in report)
        + (f"marks {len(marks)} in the domain, {left_out} left out, from {a.marks}\n"
           if a.marks is not None else ""))
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        out = run(a)
    except PrepError as e:
        sys.exit(f"prepare_gauges.py: {e}")
    print((out / "gauges.txt").read_text(), end="")


if __name__ == "__main__":
    main()
