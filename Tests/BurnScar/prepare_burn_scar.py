#!/usr/bin/env python3
"""Write the bed, burn grids, table, rain and culvert of the burned-catchment case.

    prepare_burn_scar.py [--cell DX] [--out DIR]

A steep synthetic catchment, 300 m (x, across the valley) by 600 m (y, up
the valley), draining south to a road that crosses the valley on an
embankment with a culvert under it. A transformer pad stands on the valley
floor just above the road, a power pole in the stream on the flat below it.
The same storm falls on it unburned, burned at low severity, burned at high
severity, and with its east half burned at high severity (README.md).

Elevations are on a datum at the outlet (y = 0) of the valley axis.

  * Valley axis x = 150 m, falling at SLOPE = 6 % towards the road
    (y >= 100 m) and at SLOPE_FLAT = 2 % below it.
  * Valley floor: half-width 10 m from the road up (y >= 100 m), 40 m on
    the flat below it (y < 90 m), linear between; across the floor it
    rises from the axis at 1 % above the road and 3 % below it.
  * Valley sides beyond the floor: slope 30 % at the floor edge, rising
    linearly with distance to 60 % at 140 m from it,
    z_side = 0.3 e + 0.15 e^2 / 140 with e the distance from the floor edge.
    On the upper valley the ridges at x = 0 and 300 m are 63 m above the
    floor edge.
  * Road: an embankment on 100 <= y < 110 m, crest ROAD_CREST = 4.3 m,
    flat (2 m above the valley axis at y = 105 m); the bed there is the
    higher of the crest and the ground, so the road ends where the valley
    side rises above it.
  * Pad: a transformer pad of 5 x 10 m on the floor above the road,
    155 <= x < 160 m, 115 <= y < 125 m, its top PAD_HEIGHT = 0.3 m above
    the ground at its centre.

The run's inputs, each written here:

  * bed.asc: the bed at each cell centre, so a run on cells of DX m takes
    it without interpolation.
  * severity_low.asc, severity_high.asc, severity_half.asc: the burn class
    of every cell (cells of 5 m; flume.burn.severity_file takes the class
    of the raster cell that holds each cell centre, so they serve any DX
    that divides 5 m). Above the road (y >= 110 m): class 1 everywhere,
    class 3 everywhere, and class 3 east of the axis (x >= 150 m) with
    class 0 to the west. The road and the flat below it are class 0 in
    all three. The unburned run has no burn keys.
  * burn_table: synthetic factors on the Green-Ampt conductivity, the
    Manning coefficient and the canopy capacity for classes 1 to 3. They
    are an illustration, chosen to fall with the class; they are not taken
    from a publication and are not values for use.
  * rain.txt: a hyetograph held between lines (flume.rain.interpolation =
    step): 6 mm/h for 30 min, a burst of 60 mm/h for 15 min, 6 mm/h for
    30 min, then none: 21 mm in 75 min.
  * culvert.inputs: a box culvert of 0.45 x 0.45 m under the road, from
    the floor just above it (end1) to the floor just below it (end2),
    invert 2.8 m (0.025 m above the bed of end1's cell on cells of 5 m),
    discharge coefficient 0.8.

The critical levels: ROAD_OVER = 0.02 m over the road crest, POLE_DEPTH =
0.04 m of water over the bed of the pole's cell, the transformer base
PAD_BASE = 0.05 m over the pad top.

Prints the critical level of each gauge of inputs_burn_scar on cells of
DX m. DX must divide 5 m, on which every edge of the geometry lies, and
put no gauge or culvert end on a cell face (5, 2.5, 1.25 and 0.625 m do;
1 and 0.5 m do not, and the script stops). The
gauges of inputs_burn_scar are inside cells, away from their faces, on
cells of 5 and 2.5 m; inputs_burn_scar is set for 5 m (60 x 120 cells), so
a run on 2.5 m adds flume.n_cell = 120 240. Needs only Python 3.
"""
import argparse
import math
import sys
from pathlib import Path

LX, LY = 300.0, 600.0              # m
AXIS = 150.0                       # m, x of the valley axis
SLOPE, SLOPE_FLAT = 0.06, 0.02     # fall of the axis above and below y = ROAD[0]
FLOOR_CROSS_UP, FLOOR_CROSS_FLAT = 0.01, 0.03   # rise across the floor from the axis
FLOOR_UP, FLOOR_FLAT = 10.0, 40.0  # m, floor half-width above the road, on the flat
FLAT_END, ROAD = 90.0, (100.0, 110.0)   # m: the flat ends, the road band in y
SIDE_SLOPE0, SIDE_SLOPE1, SIDE_RUN = 0.3, 0.6, 140.0
ROAD_CREST = 4.3                   # m, 2 m above the axis at y = 105 m
PAD = (155.0, 160.0, 115.0, 125.0)  # x0, x1, y0, y1, m: on the floor above the road
PAD_HEIGHT = 0.3                   # m above the ground at its centre
POLE_DEPTH = 0.04                  # m of water at the pole that counts as flooded
PAD_BASE = 0.05                    # m, the transformer base above the pad top
ROAD_OVER = 0.02                   # m over the crest that counts as overtopped
SEVERITY_CELL = 5.0                # m, cells of the burn grids
# Synthetic factors: class, conductivity, Manning, canopy. Not values for use.
TABLE = ((1, 0.8, 0.9, 0.7),
         (2, 0.55, 0.75, 0.4),
         (3, 0.3, 0.5, 0.1))
# Hyetograph, held between lines: time (s), rate (mm/h).
RAIN = ((0.0, 6.0), (1800.0, 60.0), (2700.0, 6.0), (4500.0, 0.0))
CULVERT = dict(end1=(151.0, 111.0), end2=(151.0, 99.0), width=0.45, height=0.45,
               invert=2.8, coeff=0.8)
# Gauges of inputs_burn_scar: name, point (m). Inside a cell on 5 and 2.5 m.
GAUGES = (("road", (151.0, 106.0)), ("pole", (151.0, 61.0)),
          ("pad", (157.0, 121.0)), ("upstream", (151.0, 121.0)))


def inside(box, x, y):
    x0, x1, y0, y1 = box
    return x0 <= x < x1 and y0 <= y < y1


def half_width(y):
    if y < FLAT_END:
        return FLOOR_FLAT
    if y >= ROAD[0]:
        return FLOOR_UP
    return FLOOR_FLAT + (FLOOR_UP - FLOOR_FLAT) * (y - FLAT_END) / (ROAD[0] - FLAT_END)


def axis(y):
    """Elevation of the valley axis."""
    if y < ROAD[0]:
        return SLOPE_FLAT * y
    return SLOPE_FLAT * ROAD[0] + SLOPE * (y - ROAD[0])


def ground(x, y):
    """The valley without road or pad."""
    d = abs(x - AXIS)
    w = half_width(y)
    cross = FLOOR_CROSS_FLAT if y < ROAD[0] else FLOOR_CROSS_UP
    z = axis(y) + cross * min(d, w)
    if d > w:
        e = d - w
        z += SIDE_SLOPE0 * e + 0.5 * (SIDE_SLOPE1 - SIDE_SLOPE0) * e * e / SIDE_RUN
    return z


def pad_top():
    x0, x1, y0, y1 = PAD
    return ground(0.5 * (x0 + x1), 0.5 * (y0 + y1)) + PAD_HEIGHT


def bed(x, y):
    if ROAD[0] <= y < ROAD[1]:
        return max(ground(x, y), ROAD_CREST)
    if inside(PAD, x, y):
        return pad_top()
    return ground(x, y)


def cell_centre(p, dx):
    return tuple((math.floor(v / dx) + 0.5) * dx for v in p)


def critical_levels(dx):
    """Name, gauge point and critical surface elevation of each asset on
    cells of DX m: ROAD_OVER over the road crest, POLE_DEPTH over the bed
    of the pole's cell, the transformer base PAD_BASE over the pad top.
    The margins on the road and the pad stand above the film of rain that
    their flat tops hold. The upstream gauge watches no level."""
    out = []
    for name, p in GAUGES:
        if name == "road":
            out.append((name, p, ROAD_CREST + ROAD_OVER))
        elif name == "pole":
            out.append((name, p, bed(*cell_centre(p, dx)) + POLE_DEPTH))
        elif name == "pad":
            out.append((name, p, pad_top() + PAD_BASE))
    return out


def write_asc(path, nx, ny, dx, value):
    lines = [f"ncols {nx}", f"nrows {ny}", "xllcorner 0", "yllcorner 0",
             f"cellsize {dx!r}", "NODATA_value -9999"]
    for j in range(ny - 1, -1, -1):          # top row first
        y = (j + 0.5) * dx
        lines.append(" ".join(value((i + 0.5) * dx, y) for i in range(nx)))
    path.write_text("\n".join(lines) + "\n")


def severity(kind, x, y):
    if y < ROAD[1]:
        return 0                              # the road and the flat below it
    if kind == "low":
        return 1
    if kind == "high":
        return 3
    return 3 if x >= AXIS else 0              # half


def write_inputs(out, dx):
    nx, ny = round(LX / dx), round(LY / dx)
    write_asc(out / "bed.asc", nx, ny, dx, lambda x, y: repr(round(bed(x, y), 6)))
    sx, sy = round(LX / SEVERITY_CELL), round(LY / SEVERITY_CELL)
    for kind in ("low", "high", "half"):
        write_asc(out / f"severity_{kind}.asc", sx, sy, SEVERITY_CELL,
                  lambda x, y, k=kind: str(severity(k, x, y)))
    (out / "burn_table").write_text(
        "# Synthetic burn factors of the burned-catchment case "
        "(Tests/BurnScar/README.md):\n"
        "# an illustration, falling with the class. Not values for use.\n"
        "# class  conductivity  manning  canopy\n"
        + "".join(f"{c}        {k:<13g} {n:<8g} {f:g}\n" for c, k, n, f in TABLE))
    (out / "rain.txt").write_text(
        "# time (s) and rate (mm/h), held between lines: "
        f"{1000.0 * rain_depth(RAIN[-1][0]):g} mm in {RAIN[-1][0] / 60.0:g} min\n"
        + "".join(f"{t:.1f} {r:g}\n" for t, r in RAIN))
    c = CULVERT
    (out / "culvert.inputs").write_text(
        "# written by prepare_burn_scar.py: the culvert under the road\n"
        "flume.culverts.names = road\n"
        f"flume.culverts.road.end1 = {c['end1'][0]:g} {c['end1'][1]:g}\n"
        f"flume.culverts.road.end2 = {c['end2'][0]:g} {c['end2'][1]:g}\n"
        f"flume.culverts.road.width = {c['width']:g}\n"
        f"flume.culverts.road.height = {c['height']:g}\n"
        f"flume.culverts.road.invert = {c['invert']:g}\n"
        f"flume.culverts.road.discharge_coefficient = {c['coeff']:g}\n")
    return nx, ny


def rain_depth(t):
    """Rain fallen by time t, m, of the held hyetograph."""
    total = 0.0
    for (t0, r), (t1, _) in zip(RAIN, RAIN[1:]):
        if t <= t0:
            break
        total += r / 3.6e6 * (min(t, t1) - t0)
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cell", type=float, default=5.0, help="cell size, m (default 5)")
    p.add_argument("--out", type=Path, default=Path("."), help="output directory")
    a = p.parse_args()
    dx = a.cell
    if not (math.isfinite(dx) and dx > 0 and abs(5.0 / dx - round(5.0 / dx)) < 1e-9):
        sys.exit(f"prepare_burn_scar: --cell {dx!r}: must divide 5 m (5, 2.5, 1.25, ...)")
    for name, (x, y) in GAUGES + (("culvert end1", CULVERT["end1"]),
                                  ("culvert end2", CULVERT["end2"])):
        for v in (x, y):
            if abs(v / dx - round(v / dx)) < 1e-9:
                sys.exit(f"prepare_burn_scar: --cell {dx!r}: {name} at ({x:g}, {y:g}) m "
                         "lies on a cell face")
    for end in ("end1", "end2"):
        z = bed(*cell_centre(CULVERT[end], dx))
        if z > CULVERT["invert"]:
            sys.exit(f"prepare_burn_scar: --cell {dx!r}: culvert {end} cell bed {z:g} m is above "
                     f"the invert {CULVERT['invert']:g} m")
    a.out.mkdir(parents=True, exist_ok=True)
    nx, ny = write_inputs(a.out, dx)
    print(f"prepare_burn_scar: {nx} x {ny} cells of {dx:g} m in {a.out}")
    depth = rain_depth(RAIN[-1][0])
    print(f"  rain {1000.0 * depth:g} mm, {LX * LY * depth:.1f} m3 on the domain")
    for name, (x, y), level in critical_levels(dx):
        print(f"  {name:8s} gauge ({x:g}, {y:g}) m, critical level {level:.4f} m")


if __name__ == "__main__":
    main()
