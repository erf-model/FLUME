#!/usr/bin/env python3
"""Check tools/export_erad.py on a run of Tests/ERADExport/inputs.

    check_erad_export.py TOOLS_DIR RAIN_FILE

Run in the run directory. The basin is still and level, so the surface in
every cell is the closed form

    S(t) = 300.10 + R(t) - E t,

R the rain depth to t (RAIN_FILE, mm/h held between entries) and E = 14.4
mm/h. The script runs export_erad.py three times and checks:

1. --run (the gauge files): one flood model per gauge line, at --start plus
   the line's time; three areas each (the three gauges are in three cells);
   each area's water elevation is the surface_elevation of the gauge file at
   that line to the last digit, and within TOL_LEVEL of S(t); its depth that
   of the gauge file, and its bed the closed-form bed of the cell within
   TOL_LEVEL; its speed is below TOL_SPEED (the water is still); its polygon
   is the gauge's cell,
   corners within 1 mm when taken back to UTM, and holds the gauge point.
2. --run --peak: one model at the last time; each area at the largest
   surface of its gauge file, at the end of a step within one log
   interval of 3600 s, the time of the highest S (300.1216 m), and within
   TOL_LEVEL of the largest S over the gauge times.
3. --plotfiles with an asset file of the three gauge points in lon/lat: one
   model per plotfile; each area's water elevation equals the gauge file's
   at the same time (the plotfiles and the gauge lines share their steps)
   and the plotfile's surface_elevation of that cell, and its depth the
   plotfile's depth of that cell (each cell has its own bed, so a cell read
   as (j, i) gives another depth), and its speed that of the gauge file
   within 4 epsilons of the speed (the same round-off, taken from hu, hv
   and h instead of u and v).

The bounds are in machine epsilons eps of the plotfile's reals (2^-23 in
single precision, 2^-52 in double), as in Tests/check_balance.py:

  TOL_LEVEL = 4 eps Z, Z = 300.13 m (above the highest S): 1.4e-4 m and
  2.7e-13 m. FLUME forms the bed 300 + 0.0002 x + 0.0004 y in the precision
  of the build (fill_plane_bed): the two sums near 300 m round by at most
  eps Z / 2 each, the slope terms (below 0.05 m) by less. The depth starts
  as 300.10 - z_b and the surface is h + z_b, one rounding each. Rain and
  evaporation are added to the depth (about 0.1 m) as compensated sums, so
  it drifts by about one rounding of h over the 4944 steps (8e-9 m measured
  in single); uncompensated, the worst case would be 3.7e-5 m. The runs are
  within 0.85 eps Z (3.0e-5 m and 5.7e-14 m) for the surface and the bed;
  in double that gap is the rounding of S(t) near 300 m in this script.
  TOL_SPEED = 4 eps c, c = sqrt(g h) = 1.08 m/s the gravity-wave speed at the
  largest depth (300.1216 - 300.003 = 0.119 m): 5.1e-7 m/s and 9.6e-16 m/s.
  The scheme is well balanced, so the rounding at 300 m (eps Z) drives no
  flow; a surface disturbance eta of about one rounding of h gives a
  gravity-wave speed u = c eta / h of about eps c. The runs are at 0.64
  eps c (8.3e-8 m/s) and 0.69 eps c (1.7e-16 m/s), with no growth over
  the run.
"""
import csv
import datetime as dt
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely.geometry import Point, Polygon

CRS, X0, Y0, DX, N = "EPSG:26914", 720000.0, 4787000.0, 10.0, 8
START = "2024-06-22T06:00:00+00:00"
H0, EVAP = 300.10, 14.4 / 3.6e6
BED = (300.0, 0.0002, 0.0004)   # the bed at the lower corner and its slopes in x and y
Z, G = 300.13, 9.81             # m, above the highest S; m/s2
C = (G * (300.1216 - (BED[0] + BED[1] * DX * 0.5 + BED[2] * DX * 0.5))) ** 0.5  # m/s
TOL_EPS = 4                     # the bounds in epsilons (module docstring)
GAUGES = {"pad_a": (720035.0, 4787035.0, (3, 3)), "pad_b": (720045.0, 4787015.0, (4, 1)),
          "pole": (720075.0, 4787075.0, (7, 7))}
TO_LL = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True)
TO_RUN = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def surface(rain_file, t):
    rain = []
    for ln in Path(rain_file).read_text().splitlines():
        ln = ln.split("#", 1)[0].split()
        if ln:
            rain.append((float(ln[0]), float(ln[1]) / 3.6e6))
    r = 0.0
    for k, (t0, rate) in enumerate(rain):
        t1 = rain[k + 1][0] if k + 1 < len(rain) else np.inf
        r += rate * max(0.0, min(t, t1) - t0)
    return H0 + r - EVAP * t


def gauge(name):
    rows = [ln.split() for ln in Path(f"gauge_{name}.txt").read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]
    return (np.array([float(r[1]) for r in rows]), np.array([float(r[3]) for r in rows]),
            np.array([float(r[2]) for r in rows]),
            np.array([np.hypot(float(r[4]), float(r[5])) for r in rows]))


def export(tools, out, *extra):
    cmd = [sys.executable, str(Path(tools) / "export_erad.py"), "--crs", CRS,
           "--lower", str(X0), str(Y0), "--cells", str(N), str(N), "--cell", str(DX),
           "--start", START, "--out", out, *extra]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        fail(f"export_erad.py {' '.join(extra)}: {p.stderr.strip()}")
    print(p.stdout, end="")
    return json.loads(Path(out).read_text())


def by_time(g):
    m = {}
    for f in g["features"]:
        m.setdefault(f["properties"]["time_s"], []).append(f)
    return m


def check_polygon(f, name):
    x, y, cell = GAUGES[name]
    ring = f["geometry"]["coordinates"][0]
    if f["properties"]["cell"] != list(cell) or len(ring) != 5 or ring[0] != ring[-1]:
        fail(f"{name}: cell {f['properties']['cell']} or ring {ring} is not that of {cell}")
    bx, by = TO_RUN.transform([p[0] for p in ring], [p[1] for p in ring])
    i, j = cell
    wx = [X0 + i * DX, X0 + (i + 1) * DX, X0 + (i + 1) * DX, X0 + i * DX, X0 + i * DX]
    wy = [Y0 + j * DX, Y0 + j * DX, Y0 + (j + 1) * DX, Y0 + (j + 1) * DX, Y0 + j * DX]
    if not (np.allclose(bx, wx, atol=1e-3, rtol=0) and np.allclose(by, wy, atol=1e-3, rtol=0)):
        fail(f"{name}: polygon back in UTM {list(zip(bx, by))} is not the cell {cell}")
    if not Polygon(ring).contains(Point(*TO_LL.transform(x, y))):
        fail(f"{name}: the polygon does not hold the gauge point")


def main():
    tools, rain_file = sys.argv[1], sys.argv[2]
    start = dt.datetime(2024, 6, 22, 6)      # START in UTC, written without the offset
    sys.path.insert(0, str(Path(tools)))
    from flume_prep import plotfile
    plts = sorted(p for p in Path(".").glob("plt?????") if p.is_dir())
    if len(plts) < 5:
        fail(f"only {len(plts)} plotfiles")
    # the reals of the build: a gauge file holds them to max_digits10, which
    # gives the same number back in that precision, and a plotfile exactly
    size = plotfile.read(plts[0])[0]["real_size"]
    real = np.float64 if size == 8 else np.float32
    eps = float(np.finfo(real).eps)
    tol_level, tol_speed = TOL_EPS * eps * Z, TOL_EPS * eps * C
    print(f"bounds: {TOL_EPS} eps = {TOL_EPS * eps:.3g}; surface and bed {tol_level:.3g} m, "
          f"speed {tol_speed:.3g} m/s")
    gs = {n: gauge(n) for n in GAUGES}
    t = gs["pad_a"][0]
    # 1. every gauge line
    g = export(tools, "series.geojson", "--run", ".")
    if g["flume_erad"]["timestamps"] != [(start + dt.timedelta(seconds=s)).isoformat() for s in t]:
        fail("the timestamps are not --start plus the gauge times")
    m = by_time(g)
    if sorted(m) != list(t) or any(len(v) != 3 for v in m.values()):
        fail("not three areas at every gauge time")
    worst = 0.0
    for k, s in enumerate(t):
        for f in m[s]:
            p = f["properties"]
            (name,) = p["assets"]
            if p["water_elevation_m"] != gs[name][1][k]:
                fail(f"{name} at {s} s: {p['water_elevation_m']!r} m, gauge file "
                     f"{gs[name][1][k]:.17g} m")
            worst = max(worst, abs(p["water_elevation_m"] - surface(rain_file, s)))
            i, j = GAUGES[name][2]
            bed = BED[0] + BED[1] * DX * (i + 0.5) + BED[2] * DX * (j + 0.5)
            if p["depth_m"] != gs[name][2][k] or not abs(p["bed_m"] - bed) <= tol_level:
                fail(f"{name} at {s} s: depth {p['depth_m']!r} m, bed {p['bed_m']!r} m; gauge "
                     f"depth {gs[name][2][k]:.17g} m, closed-form bed {bed!r} m")
            if not abs(p["water_velocity_mps"]) <= tol_speed:
                fail(f"{name} at {s} s: speed {p['water_velocity_mps']!r} m/s in still water")
            if k == 0:
                check_polygon(f, name)
    if not worst <= tol_level:
        fail(f"largest gap to the closed form {worst:.3g} m (bound {tol_level:.3g} m)")
    print(f"series: {len(t)} times x 3 areas; largest gap to S(t) {worst:.3g} m")
    # 2. the peak
    g = export(tools, "peak.geojson", "--run", ".", "--peak")
    if g["flume_erad"]["timestamps"] != [(start + dt.timedelta(seconds=t[-1])).isoformat()]:
        fail(f"peak timestamp {g['flume_erad']['timestamps']}")
    gap = float(np.max(np.diff(t)))
    for f in g["features"]:
        p = f["properties"]
        (name,) = p["assets"]
        tg, zg, _, _ = gs[name]
        if p["water_elevation_m"] != zg.max() or p["time_of_max_surface_s"] != tg[zg.argmax()]:
            fail(f"{name}: peak {p['water_elevation_m']!r} m at {p['time_of_max_surface_s']} s, "
                 f"gauge file {zg.max():.17g} m at {tg[zg.argmax()]} s")
        top = max(surface(rain_file, s) for s in tg)
        if not (abs(p["time_of_max_surface_s"] - 3600.0) <= gap
                and abs(p["water_elevation_m"] - top) <= tol_level):
            fail(f"{name}: peak {p['water_elevation_m']!r} m at {p['time_of_max_surface_s']} s, "
                 f"largest S over the gauge times {top!r} m")
    if len(g["features"]) != 3:
        fail("peak: not three areas")
    print(f"peak: S {surface(rain_file, 3600.0):.10f} m at 3600 s; log interval up to {gap:g} s")
    # 3. the plotfiles
    with open("assets.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "lon", "lat"])
        for n, (x, y, _) in GAUGES.items():
            w.writerow([n, *TO_LL.transform(x, y)])
    g = export(tools, "plotfiles.geojson", "--plotfiles", *map(str, plts),
               "--assets", "assets.csv")
    m = by_time(g)
    for p in plts:
        head, fields = plotfile.read(p)
        if head["real_size"] != size:
            fail(f"{p}: reals of {head['real_size']} bytes, {plts[0]} of {size}")
        s = head["time"]
        if s not in m or len(m[s]) != 3:
            fail(f"{p}: not three areas at {s} s")
        # a gauge file holds the time in double, a plotfile in the build's reals
        same = t.astype(real) == real(s)
        k = int(np.flatnonzero(same)[0]) if same.any() else None
        if k is None:
            fail(f"{p}: time {s} s is not a gauge time")
        for f in m[s]:
            q = f["properties"]
            (name,) = q["assets"]
            i, j = GAUGES[name][2]
            if not (real(q["water_elevation_m"]) == real(gs[name][1][k])
                    == real(fields["surface_elevation"][j, i])
                    and real(q["depth_m"]) == real(fields["depth"][j, i])):
                fail(f"{p} {name}: {q['water_elevation_m']!r} m deep {q['depth_m']!r} m, gauge "
                     f"{gs[name][1][k]:.17g} m, plotfile {fields['surface_elevation'][j, i]:.17g} m "
                     f"deep {fields['depth'][j, i]:.17g} m")
            v, vg = q["water_velocity_mps"], gs[name][3][k]
            if not abs(v - vg) <= TOL_EPS * eps * max(v, vg):
                fail(f"{p} {name}: speed {v:.17g} m/s, gauge {vg:.17g} m/s")
            check_polygon(f, name)
    print(f"plotfiles: {len(plts)} times, values those of the gauge files")
    print("PASS")


if __name__ == "__main__":
    main()
