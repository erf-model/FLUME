#!/usr/bin/env python3
"""Write the bed, buildings, tides, rain and creek inflow of the tide-and-rain case.

    prepare_tide_rain.py [--cell DX] [--out DIR]

An idealised coastal town of 1000 m (x, from the sea inland) by 800 m (y).
Elevations are on a datum at mean sea level (0 m). From the sea:

  * beach, 0 <= x < 60 m: rises from -1.0 m to 2.5 m;
  * dune ridge, 60 <= x < 100 m: 2.5 m, the crest the tide does not reach;
  * lowland, 100 <= x < 400 m: the old marsh of the town, a floor at 1.0 m
    beside the creek banks that rises at 0.2 % away from the creek, to
    1.76 m at the sides of the domain, so the streets drain to the creek;
  * upland, 400 <= x <= 1000 m: from 2.0 m, rising at 3 % to 20.0 m; a
    bluff of 1 m at x = 400 m over the lowland, so the rain on the upland
    runs down into the town.

A creek 20 m wide (|y - 400| < 10 m) crosses the town to the sea. Its bed
rises from -1.0 m at the shore at 1 in 1000 to -0.6 m at x = 400 m, then
lies 2.6 m below the upland. In the lowland, banks 10 m wide at 2.0 m
(10 <= |y - 400| < 20 m) part the creek from the floor, 0.4 m above the
highest tide; through the beach and the ridge the creek is cut 20 m wide.
The lowland is a closed bowl below 2.0 m.

Eight outfalls drain the lowland into the creek through the banks: culverts
from a lowland cell beside the bank (|y - 400| = 25 m) to a creek cell
(|y - 400| = 5 m) at x = 145, 225, 305 and 385 m on both sides, each 5 m
wide and 1 m high, with a discharge coefficient of 0.8. Each takes the
water from an inlet pit, the lowland cell of its first end, whose bed is
at 0.5 m; the floor of the barrel is on the bed of the pit, so the lowland
drains to the pit and the outfall runs while the creek is below it. Each
outfall has a flap gate on its creek end
(flume.culverts.<name>.flap_gate = 1): water leaves the town and the tide
does not come in. outfalls.inputs holds them; gates_open.inputs is the
same with the gates left open (flap_gate = 0).

Buildings of 40 x 40 m, 8 m high (flume.buildings.height in the decks), on
blocks of 80 m: streets 20 m wide at 100 + 80 k <= x < 120 + 80 k and
80 k <= y < 80 k + 20, each building 10 m in from the streets around it.
None within 30 m of the creek's centre line.

The run covers half a tide, T / 2 = 22356 s (6.21 h), of one semidiurnal
constituent of period T = 44712 s (12.42 h), mean 0.35 m and amplitude
1.25 m: an idealised king tide with some surge on top, from -0.9 m at low
water to 1.6 m at high water. tide_high.txt starts at mean level, rising,
reaches high water at T / 4 = 11178 s and is back at mean level at T / 2;
tide_low.txt is its mirror, with low water at T / 4. Each has 37 lines,
every T / 72, so the extreme is on a line; the level is linear between
lines (at most 1.2 mm off the sine).

The rain falls on the whole town as a triangle: 0 at T / 4 - 3 h, 25 mm/h
at T / 4 and 0 at T / 4 + 3 h, 75 mm in all (flume.rain.interpolation =
linear). The creek brings the runoff of the hills above the town through
the side x = 1000 m, a triangle of the same times with 15 m3/s at its peak,
162000 m3 in all.

Writes into DIR (default: the working directory): bed.asc and
buildings.asc on cells of DX m (default 10; DX must divide 10 m, on which
every edge of the geometry lies), tide_high.txt, tide_low.txt,
tide_mean.txt, rain.txt, inflow.txt, outfalls.inputs and
gates_open.inputs. The rasters hold the bed at each
cell centre, so a run on cells of DX m takes them without interpolation.
Prints the areas and volumes that the checks of check_tide_rain.py use.
Needs only Python 3.
"""
import argparse
import math
import sys
from pathlib import Path

LX, LY = 1000.0, 800.0        # m
PERIOD = 44712.0              # s, 12.42 h
TIDE_MEAN = 0.35              # m
TIDE_AMP = 1.25               # m
TIDE_LINES = 72               # intervals over one period; the run takes half
RAIN_PEAK = 25.0              # mm/h
RAIN_HALF = 10800.0           # s, half the length of the triangle
INFLOW_PEAK = 15.0            # m3/s
CREEK_Y = 400.0               # m, centre line
CREEK_HALF = 10.0             # m
BANK_HALF = 20.0              # m, outer edge of the banks
BANK_TOP = 2.0                # m
UPLAND_TOE = 2.0              # m, the upland at x = 400 m
FLOOR = 1.0                   # m, the lowland beside the banks
CROSS_FALL = 0.002            # rise of the lowland away from the creek
RIDGE = 2.5                   # m
BEACH_TOE = -1.0              # m
UPLAND_SLOPE = 0.03
CREEK_SLOPE = 0.001
CREEK_DEPTH_UP = 2.6          # m below the upland
OUTFALL_X = (145.0, 225.0, 305.0, 385.0)   # m
OUTFALL_WIDTH = 5.0           # m
OUTFALL_HEIGHT = 1.0          # m
OUTFALL_COEFF = 0.8
PIT = 0.5                     # m, the bed of the inlet pits and the barrel floor
BUILDING_CLEAR = 30.0         # m from the creek centre line
STREET = 20.0                 # m
PITCH = 80.0                  # m
YARD = 10.0                   # m


def ground(x):
    """The bed away from the creek and its banks."""
    if x < 60.0:
        return BEACH_TOE + (RIDGE - BEACH_TOE) * x / 60.0
    if x < 100.0:
        return RIDGE
    if x < 400.0:
        return FLOOR
    return UPLAND_TOE + UPLAND_SLOPE * (x - 400.0)


def creek_bed(x):
    if x < 400.0:
        return BEACH_TOE + CREEK_SLOPE * x
    return ground(x) - CREEK_DEPTH_UP


def pit(x, y):
    """True in the 10 x 10 m inlet pit of an outfall."""
    return any(abs(x - xo) < 5.0 for xo in OUTFALL_X) and abs(abs(y - CREEK_Y) - 25.0) < 5.0


def bed(x, y):
    if pit(x, y):
        return PIT
    d = abs(y - CREEK_Y)
    if d < CREEK_HALF:
        return creek_bed(x)
    if 100.0 <= x < 400.0:
        if d < BANK_HALF:
            return BANK_TOP
        return FLOOR + CROSS_FALL * (d - BANK_HALF)
    return ground(x)


def building(x, y):
    """True where (x, y) is in a building footprint."""
    if x < 100.0 or abs(y - CREEK_Y) < BUILDING_CLEAR:
        return False
    u = (x - 100.0) % PITCH
    v = y % PITCH
    lo, hi = STREET + YARD, PITCH - YARD
    return lo <= u < hi and lo <= v < hi


def lowland(x, y):
    """The floor of the bowl: the cells that hold water below the banks."""
    return 100.0 <= x < 400.0 and abs(y - CREEK_Y) >= BANK_HALF


def write_asc(path, nx, ny, dx, value):
    lines = [f"ncols {nx}", f"nrows {ny}", "xllcorner 0", "yllcorner 0",
             f"cellsize {dx!r}", "NODATA_value -9999"]
    for j in range(ny - 1, -1, -1):          # top row first
        y = (j + 0.5) * dx
        lines.append(" ".join(value((i + 0.5) * dx, y) for i in range(nx)))
    path.write_text("\n".join(lines) + "\n")


def tide(t, high):
    """The level at time t: high water at T / 4 if high, else low water."""
    sgn = 1.0 if high else -1.0
    return TIDE_MEAN + sgn * TIDE_AMP * math.sin(2.0 * math.pi * t / PERIOD)


def write_tables(out):
    (out / "tide_mean.txt").write_text(
        f"# mean sea level throughout; time (s) and level (m)\n0.0 {TIDE_MEAN:g}\n"
        f"{PERIOD / 2:.1f} {TIDE_MEAN:g}\n")
    for name, high in (("tide_high.txt", True), ("tide_low.txt", False)):
        rows = [f"# {'high' if high else 'low'} water at T / 4 = {PERIOD / 4:g} s; "
                "time (s) and level (m above mean sea level)"]
        for k in range(TIDE_LINES // 2 + 1):
            t = PERIOD * k / TIDE_LINES
            rows.append(f"{t:.1f} {tide(t, high):.6f}")
        (out / name).write_text("\n".join(rows) + "\n")
    t0, t1, t2 = PERIOD / 4 - RAIN_HALF, PERIOD / 4, PERIOD / 4 + RAIN_HALF
    (out / "rain.txt").write_text(
        "# time (s) and rate (mm/h), linear between lines: 75 mm in 6 h\n"
        f"0.0 0.0\n{t0:.1f} 0.0\n{t1:.1f} {RAIN_PEAK:g}\n{t2:.1f} 0.0\n")
    (out / "inflow.txt").write_text(
        "# time (s) and discharge (m3/s) of the creek at x = 1000 m: 162000 m3\n"
        f"0.0 0.0\n{t0:.1f} 0.0\n{t1:.1f} {INFLOW_PEAK:g}\n{t2:.1f} 0.0\n")


def write_outfalls(out):
    """The eight gated outfalls, and the same with the gates open."""
    names = []
    lines = []
    for k, x in enumerate(OUTFALL_X):
        for side, sgn in (("s", -1.0), ("n", 1.0)):
            n = f"o{k + 1}{side}"
            names.append(n)
            lines += [f'flume.culverts.{n}.end1 = {x:g} {CREEK_Y + sgn * 25.0:g}',
                      f'flume.culverts.{n}.end2 = {x:g} {CREEK_Y + sgn * 5.0:g}',
                      f"flume.culverts.{n}.width = {OUTFALL_WIDTH:g}",
                      f"flume.culverts.{n}.height = {OUTFALL_HEIGHT:g}",
                      f"flume.culverts.{n}.invert = {PIT:g}",
                      f"flume.culverts.{n}.discharge_coefficient = {OUTFALL_COEFF:g}",
                      f"flume.culverts.{n}.flap_gate = GATE"]
    text = "# written by prepare_tide_rain.py\n" \
        + "flume.culverts.names = " + " ".join(names) + "\n" + "\n".join(lines) + "\n"
    (out / "outfalls.inputs").write_text(text.replace("GATE", "1"))
    (out / "gates_open.inputs").write_text(text.replace("GATE", "0"))


def summary(dx):
    """Areas and volumes from the cells of DX m (what the run sees)."""
    nx, ny = round(LX / dx), round(LY / dx)
    a = dx * dx
    s = {"lowland_area": 0.0, "lowland_open": 0.0, "catchment": 0.0, "v_bank": 0.0}
    for j in range(ny):
        y = (j + 0.5) * dx
        for i in range(nx):
            x = (i + 0.5) * dx
            if lowland(x, y):
                s["lowland_area"] += a
                if not building(x, y):
                    s["lowland_open"] += a
                    s["v_bank"] += a * max(BANK_TOP - bed(x, y), 0.0)
            # The lowland's catchment: the lowland and the upland that falls
            # to it (all but the creek and its banks). Rain on roofs counts.
            if x >= 100.0 and abs(y - CREEK_Y) >= (BANK_HALF if x < 400.0 else CREEK_HALF):
                s["catchment"] += a
    s["rain_depth"] = RAIN_PEAK * RAIN_HALF / 3600.0 / 1000.0   # m: 0.075
    return s


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cell", type=float, default=10.0, help="cell size, m (default 10)")
    p.add_argument("--out", type=Path, default=Path("."), help="output directory")
    a = p.parse_args()
    dx = a.cell
    # Every edge of the geometry is on a multiple of 10 m, so the cell size
    # must divide 10 m: then no cell straddles an edge.
    if not (dx > 0 and abs(10.0 / dx - round(10.0 / dx)) < 1e-9):
        sys.exit(f"--cell {dx}: must divide 10 m (10, 5, 2.5, 2, 1, ...)")
    nx, ny = round(LX / dx), round(LY / dx)
    a.out.mkdir(parents=True, exist_ok=True)
    write_asc(a.out / "bed.asc", nx, ny, dx, lambda x, y: f"{bed(x, y):.4f}".rstrip("0").rstrip("."))
    write_asc(a.out / "buildings.asc", nx, ny, dx, lambda x, y: "1" if building(x, y) else "0")
    write_tables(a.out)
    write_outfalls(a.out)
    s = summary(dx)
    print(f"prepare_tide_rain: {nx} x {ny} cells of {dx:g} m in {a.out}")
    print(f"  lowland {s['lowland_area']:.0f} m2, open (no building) {s['lowland_open']:.0f} m2")
    print(f"  water the lowland holds below the banks ({BANK_TOP} m): {s['v_bank']:.0f} m3")
    print(f"  rain on the lowland's catchment ({s['catchment']:.0f} m2 x {s['rain_depth']} m): "
          f"{s['catchment'] * s['rain_depth']:.0f} m3")


if __name__ == "__main__":
    main()
