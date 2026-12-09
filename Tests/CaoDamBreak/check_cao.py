#!/usr/bin/env python3
"""Check a run of the dam break over an erodible bed (Tests/CaoDamBreak).

    check_cao.py <prefix> --grain D [--pin NAME=VALUE ...] [--rtol R]

In the directory of the run (as the check of Tests/run_case.py):

1. The settling velocity the run printed (run.out) is that of Simpson and
   Castelltort (2006, after Eq. 10) for the grain D, m, with s = 1.65 in
   place of the rho_s of the printed formula:
       omega = (sqrt((36 nu / D)^2 + 7.5 s g D) - 36 nu / D) / 2.8,
   nu = 1.2e-6 m2/s (Benkhaldoun et al. 2012, Table 1), to 1e-9.
2. The sediment in the water and in the bed changes (c h + (1 - p)
   bed_change, p = 0.4) summed over the cells of the last plotfile is that
   of the start, c0 = 0.001 times the water of the start, to 64 eps n of
   the sediment moved, n the steps and eps that of the precision of the run
   (sediment_balance.txt); the domain is closed.
3. From the last plotfile, along the row j = 0 (the run is the same in both
   rows), the features of the solution:
       front     x of the bore: the cell furthest east whose surface is 5 cm
                 or more above the 2 m of the start, m
       bed_min   the lowest bed, m;  x_bed_min its x, m
       c_max     the highest concentration;  x_c_max its x, m
       surface_dam  the surface at the cell holding the dam, x = 25 km, m
   are printed, written to cao_summary.txt and, with --pin, each must be
   within R (default 2e-4) of the value given, relative; a position within
   one cell (50 m).

The pinned values are FLUME's own, not published numbers: the published
answers of the case (Cao et al. 2004; Benkhaldoun et al. 2012, Figs. 2 and
3) are figures only. README.md compares them in words.
"""
import argparse
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import check_plotfile as cp  # noqa: E402

NU, S, G, P, C0 = 1.2e-6, 1.65, 9.81, 0.4, 0.001
DAM_X = 25000.0


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def settling(d):
    a = 36.0 * NU / d
    return (math.sqrt(a * a + 7.5 * S * G * d) - a) / 2.8


def read(plotfile):
    h = cp.read_header(plotfile / "Header")
    _, fab = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plotfile / "Level_0", fab)
    return h, {c: dict(zip(h["vars"], v)) for c, v in cells.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--grain", type=float, required=True)
    p.add_argument("--pin", nargs="+", default=[], metavar="NAME=VALUE")
    p.add_argument("--rtol", type=float, default=2e-4)
    a = p.parse_args()

    text = Path("run.out").read_text()
    m = re.search(r"FLUME: sediment: .* grain ([0-9.eE+-]+) m, .* settling ([0-9.eE+-]+) m/s", text)
    if not m:
        fail("run.out holds no line 'FLUME: sediment: ...'")
    grain, omega = float(m.group(1)), float(m.group(2))
    want = settling(a.grain)
    if grain != a.grain or abs(omega - want) > 1e-9 * want:
        fail(f"the run has grain {grain} m and settling {omega} m/s; for {a.grain} m the formula"
             f" gives {want!r}")
    print(f"PASS: settling velocity {omega} m/s for d = {grain} m")

    files = cp.plotfile_dirs(a.prefix)
    h0, first = read(files[0])
    h, cells = read(files[-1])
    nx = h["domain_hi"][0] + 1
    dx = (h["prob_hi"][0] - h["prob_lo"][0]) / nx
    dy = (h["prob_hi"][1] - h["prob_lo"][1]) / (h["domain_hi"][1] + 1)
    area = dx * dy

    def held(cs):
        return area * math.fsum(v["concentration"] * v["depth"] + (1.0 - P) * v["bed_change"]
                          for v in cs.values())

    eps = None
    for line in Path("sediment_balance.txt").read_text().splitlines():
        if line.startswith("# epsilon"):
            eps = float(line.split()[2])
    if eps is None:
        fail("sediment_balance.txt has no epsilon line")
    tol = 64.0 * eps * max(h["step"], 1)
    start = held(first)
    want0 = C0 * area * math.fsum(v["depth"] for v in first.values())
    moved = area * math.fsum(v["concentration"] * v["depth"] + (1.0 - P) * abs(v["bed_change"])
                       for v in cells.values())
    if abs(start - want0) > 64.0 * eps * want0:
        fail(f"the sediment of the start is {start!r} m3, not c0 times the water, {want0!r}")
    if abs(held(cells) - start) > tol * moved:
        fail(f"{files[-1].name}: the sediment of the water and the bed is {held(cells)!r} m3, at"
             f" the start {start!r} (sediment moved {moved:.6g} m3)")
    print(f"PASS: sediment of the water and the bed held: {start:.10g} m3, {moved:.6g} m3 moved")

    row = [cells[(i, 0)] for i in range(nx)]
    x = [(i + 0.5) * dx for i in range(nx)]
    front = max(x[i] for i in range(nx) if row[i]["surface_elevation"] >= 2.05)
    i_bed = min(range(nx), key=lambda i: row[i]["bed_elevation"])
    i_c = max(range(nx), key=lambda i: row[i]["concentration"])
    i_dam = int(DAM_X // dx)
    got = {"front": front, "bed_min": row[i_bed]["bed_elevation"], "x_bed_min": x[i_bed],
           "c_max": row[i_c]["concentration"], "x_c_max": x[i_c],
           "surface_dam": row[i_dam]["surface_elevation"]}
    lines = [f"d = {a.grain} m, t = {h['time']} s ({files[-1].name})"]
    lines += [f"{k} {v!r}" for k, v in got.items()]
    Path("cao_summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    for item in a.pin:
        name, value = item.split("=", 1)
        if name not in got:
            fail(f"--pin {name}: not one of {sorted(got)}")
        v = float(value)
        tol = dx if name in ("front", "x_bed_min", "x_c_max") else a.rtol * abs(v)
        if not abs(got[name] - v) <= tol:
            fail(f"{name} = {got[name]!r}, pinned {v!r} (allowed {tol:.3g})")
        print(f"PASS: {name} = {got[name]!r}, pinned {v!r}")


if __name__ == "__main__":
    main()
