#!/usr/bin/env python3
"""Check a run of the tide-and-rain town (inputs_town, README.md).

    check_tide_rain.py tide_only
    check_tide_rain.py rain_only --max-area A
    check_tide_rain.py compound --min-area A --min-gauge D
    check_tide_rain.py no_gates --min-area A
    check_tide_rain.py compare TIDE_ONLY RAIN_ONLY COMPOUND NO_GATES

Run in the directory of the run. Reads the last plotfile (plt?????, with
the flood maps of flume.flood_maps = 1), water_balance.txt and the gauge
files. The flooded area is the area of the open lowland cells (no building,
no inlet pit) whose largest depth over the run, max_depth, is at least
0.15 m, a kerb height.

tide_only: the king tide alone, with the gates. The creek reaches high
water (the creek_low gauge at least 1.55 m), and the gates keep it out:
no lowland cell is ever wet (max_depth 0) and every outfall column reads 0
on every line of the log.

rain_only: the rain at mean sea level, with the gates. The outfalls drain
the town: the flooded area is at most A m2, and the outfalls have taken
water from the town (the sum of their end1 columns below 0).

compound: the rain at the king tide, with the gates. The gate law, for
each outfall, from its two gauges (pit_<name> on the inlet pit, creek_<name>
on the creek cell) and its end1 column, between each two log lines:
  * shut: if the creek stands at least 0.01 m above the pit at both lines,
    the column of the second line is that of the first, to round-off;
  * open: if the pit stands at least 0.01 m above the creek at both lines,
    with at least 0.01 m of water in it, the column falls (water leaves
    the town).
Each outfall must have intervals of both kinds, and no end1 column may
rise in any interval (no water comes into the town). The flooded area is at
least A m2 and the lowland gauge reached a depth of at least D m.

no_gates: the same with the gates left open (gates_open.inputs). Each
outfall brings water into the town (its end1 column rises) in some interval
in which the creek stands above the pit at both lines (with the gate open
the pit follows the creek to within 0.01 m), and the flooded area is at
least A m2.

compare: given the four run directories, the compound flood is larger than
the sum of the floods of the tide alone and of the rain alone (the flooded
areas), and the flood with the gates open is larger than that with them.

Needs only Python 3 and Tests/check_plotfile.py.
"""
import argparse
import math
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in the source tree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import check_plotfile as cp  # noqa: E402
import prepare_tide_rain as town  # noqa: E402

KERB = 0.15            # m, the depth that counts as flooded
GATE_MARGIN = 0.01     # m, the head across an outfall that counts
CREEK_HIGH = 1.55      # m, the creek_low gauge at high water, at least


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def last_plotfile():
    plts = sorted(p for p in Path(".").glob("plt[0-9][0-9][0-9][0-9][0-9]*") if p.is_dir())
    if not plts:
        fail(f"no plotfile pltNNNNN in {Path('.').resolve()}")
    return plts[-1]


def read_maps():
    """{(i, j): (bed, max_depth)} at the last plotfile, and the cell size."""
    plt = last_plotfile()
    head = cp.read_header(plt / "Header")
    for v in ("bed_elevation", "max_depth"):
        if v not in head["vars"]:
            fail(f"{plt}: no {v} (flume.flood_maps = 1 is needed)")
    if abs(head["time"] - 22356.0) > 1e-6:
        fail(f"{plt}: at {head['time']} s, not at the end of the run, 22356 s")
    ib, im = head["vars"].index("bed_elevation"), head["vars"].index("max_depth")
    _, fabs = cp.read_cell_h(plt / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plt / "Level_0", fabs)
    nx, ny = round(town.LX / head["dx"][0]), round(town.LY / head["dx"][1])
    if len(cells) != nx * ny:
        fail(f"{plt}: {len(cells)} cells, not {nx} x {ny}")
    out = {}
    for ij, c in cells.items():
        if not (math.isfinite(c[ib]) and math.isfinite(c[im]) and c[im] >= 0.0):
            fail(f"{plt}: cell {ij}: bed {c[ib]!r}, max_depth {c[im]!r}")
        out[ij] = (c[ib], c[im])
    return out, head["dx"][0]


def lowland_cells(maps, dx):
    """The open lowland cells: (i, j) -> (bed, max_depth, is_pit)."""
    out = {}
    for (i, j), (b, m) in maps.items():
        x, y = (i + 0.5) * dx, (j + 0.5) * dx
        if town.lowland(x, y) and not town.building(x, y):
            out[(i, j)] = (b, m, town.pit(x, y))
    if not out:
        fail("no lowland cell in the plotfile")
    return out


def flooded_area(low, dx):
    return sum(dx * dx for b, m, p in low.values() if not p and m >= KERB)


def read_table(path):
    """Column names and rows of a log or gauge file (comment lines skipped)."""
    lines = Path(path).read_text().splitlines()
    names = None
    rows = []
    for s in lines:
        if s.startswith("#"):
            names = s[1:].split()
        elif s.strip():
            rows.append([float(v) for v in s.split()])
    if names is None or not rows or any(len(r) != len(names) for r in rows):
        fail(f"{path}: no column line, no values or a short line")
    if any(not math.isfinite(v) for r in rows for v in r):
        fail(f"{path}: a value that is not a number")
    return names, rows


OUTFALLS = [f"o{k + 1}{side}" for k in range(len(town.OUTFALL_X)) for side in "sn"]


def outfall_columns():
    """[(time, [end1 column of each outfall, in the order of OUTFALLS])]."""
    names, rows = read_table("water_balance.txt")
    cols = []
    for n in OUTFALLS:
        if f"culvert_{n}_end1" not in names:
            fail(f"water_balance.txt: no column culvert_{n}_end1")
        cols.append(names.index(f"culvert_{n}_end1"))
    t = names.index("time")
    return [(r[t], [r[k] for k in cols]) for r in rows]


def outfall_intervals(k, cols):
    """For outfall k, each two log lines: (t1, head0, head1, pit depth0, pit
    depth1, column0, column1), head = creek - pit surface at the line."""
    n = OUTFALLS[k]
    pit = {round(t, 6): (h, s) for t, h, s in gauge(f"pit_{n}")}
    crk = {round(t, 6): s for t, _, s in gauge(f"creek_{n}")}
    out = []
    for (t0, v0), (t1, v1) in zip(cols, cols[1:]):
        r0, r1 = round(t0, 6), round(t1, 6)
        if r0 not in pit or r1 not in pit or r0 not in crk or r1 not in crk:
            fail(f"gauges of {n}: no line at {t0} or {t1} s, log times")
        out.append((t1, crk[r0] - pit[r0][1], crk[r1] - pit[r1][1],
                    pit[r0][0], pit[r1][0], v0[k], v1[k]))
    return out


def gauge(name):
    names, rows = read_table(f"gauge_{name}.txt")
    t, h, s = names.index("time"), names.index("depth"), names.index("surface_elevation")
    return [(r[t], r[h], r[s]) for r in rows]


def check_tide_only(a):
    maps, dx = read_maps()
    low = lowland_cells(maps, dx)
    wet = [ij for ij, (b, m, p) in low.items() if m != 0.0]
    if wet:
        fail(f"{len(wet)} lowland cell(s) wet, e.g. {wet[0]}, max_depth {low[wet[0]][1]!r}")
    peak = max(s for _, _, s in gauge("creek_low"))
    if peak < CREEK_HIGH:
        fail(f"creek_low reached {peak:.4f} m, below {CREEK_HIGH} m: the tide did not come")
    for t, v in outfall_columns():
        if any(x != 0.0 for x in v):
            fail(f"an outfall column reads {v} at {t} s: water passed a gate")
    print(f"PASS: creek_low at {peak:.4f} m; {len(low)} lowland cells dry; the outfall columns 0")


def check_rain_only(a):
    maps, dx = read_maps()
    area = flooded_area(lowland_cells(maps, dx), dx)
    drained = sum(outfall_columns()[-1][1])
    print(f"flooded area {area:.0f} m2 (at most {a.max_area:g}); outfalls took {-drained:.0f} m3")
    if not area <= a.max_area:
        fail(f"flooded area {area:.0f} m2 above {a.max_area:g} m2")
    if not drained < 0.0:
        fail(f"the outfalls took no water from the town ({drained!r} m3)")
    print("PASS")


def check_compound(a):
    maps, dx = read_maps()
    low = lowland_cells(maps, dx)
    cols = outfall_columns()
    m = GATE_MARGIN
    for k, n in enumerate(OUTFALLS):
        shut, drain = [], 0
        for t1, d0, d1, h0, h1, c0, c1 in outfall_intervals(k, cols):
            if c1 > c0 + 1e-12 * max(1.0, abs(c0)):
                fail(f"{n}: at {t1} s water came into the town, {c0!r} -> {c1!r}: "
                     "the gate let it in")
            if min(d0, d1) >= m:
                shut.append(t1)
                if abs(c1 - c0) > 1e-12 * max(1.0, abs(c0)):
                    fail(f"{n}: at {t1} s the creek stands {min(d0, d1):.4f} m above the pit "
                         f"and the column moved, {c0!r} -> {c1!r}: the gate did not shut")
            elif max(d0, d1) <= -m and min(h0, h1) >= m:
                drain += 1
                if not c1 < c0:
                    fail(f"{n}: at {t1} s the pit stands {-max(d0, d1):.4f} m above the creek "
                         f"and the column did not fall, {c0!r} -> {c1!r}: the outfall did not run")
        if not shut or not drain:
            fail(f"{n}: {len(shut)} shut and {drain} draining intervals: the gate law is not tested")
        print(f"{n}: shut on {len(shut)} intervals ({shut[0] / 3600:.2f} to {shut[-1] / 3600:.2f} h), "
              f"draining on {drain}")
    area = flooded_area(low, dx)
    peak = max(h for _, h, _ in gauge("lowland"))
    print(f"flooded area {area:.0f} m2 (at least {a.min_area:g}); lowland gauge peak {peak:.4f} m "
          f"(at least {a.min_gauge:g})")
    if not area >= a.min_area:
        fail(f"flooded area {area:.0f} m2 below {a.min_area:g} m2")
    if not peak >= a.min_gauge:
        fail(f"lowland gauge peak {peak:.4f} m below {a.min_gauge:g} m")
    print("PASS")


def check_no_gates(a):
    maps, dx = read_maps()
    area = flooded_area(lowland_cells(maps, dx), dx)
    cols = outfall_columns()
    for k, n in enumerate(OUTFALLS):
        inflow = [t1 for t1, d0, d1, h0, h1, c0, c1 in outfall_intervals(k, cols)
                  if min(d0, d1) > 0.0 and c1 > c0]
        if not inflow:
            fail(f"{n}: no water came into the town while the creek stood above the pit: "
                 "the gate is not open")
        print(f"{n}: water in on {len(inflow)} intervals")
    print(f"flooded area {area:.0f} m2 (at least {a.min_area:g})")
    if not area >= a.min_area:
        fail(f"flooded area {area:.0f} m2 below {a.min_area:g} m2")
    print("PASS")


def check_compare(a):
    areas = {}
    for name, d in zip(("tide_only", "rain_only", "compound", "no_gates"), a.dirs):
        here = Path.cwd()
        try:
            os.chdir(d)
            maps, dx = read_maps()
            areas[name] = flooded_area(lowland_cells(maps, dx), dx)
        finally:
            os.chdir(here)
        print(f"{name:10s} {d}: flooded area {areas[name]:.0f} m2")
    if not areas["compound"] > areas["tide_only"] + areas["rain_only"]:
        fail("the compound flood is not larger than the tide alone plus the rain alone")
    if not areas["no_gates"] > areas["compound"]:
        fail("the flood with the gates open is not larger than with the gates")
    print("PASS")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="mode", required=True)
    sub.add_parser("tide_only")
    r = sub.add_parser("rain_only")
    r.add_argument("--max-area", type=float, required=True)
    c = sub.add_parser("compound")
    c.add_argument("--min-area", type=float, required=True)
    c.add_argument("--min-gauge", type=float, required=True)
    n = sub.add_parser("no_gates")
    n.add_argument("--min-area", type=float, required=True)
    m = sub.add_parser("compare")
    m.add_argument("dirs", nargs=4, type=Path,
                   metavar=("TIDE_ONLY", "RAIN_ONLY", "COMPOUND", "NO_GATES"))
    a = p.parse_args()
    {"tide_only": check_tide_only, "rain_only": check_rain_only,
     "compound": check_compound, "no_gates": check_no_gates,
     "compare": check_compare}[a.mode](a)


if __name__ == "__main__":
    main()
