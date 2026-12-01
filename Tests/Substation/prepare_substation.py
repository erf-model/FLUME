#!/usr/bin/env python3
"""Write the bed, buildings, river levels, rain and works of the substation case.

    prepare_substation.py [--cell DX] [--out DIR]

An idealised electrical substation on the floodplain of a river, 300 m
(x, along the river) by 200 m (y, away from it). Elevations are on a datum
at the river bed (0 m). The river is outside the domain: its level is
given on the side y = 0 (a stage boundary), as a nested site model would
take it from a regional one.

  * Floodplain: rises at 1 % from the side y = 0, z = 0.01 y, to 2.0 m at
    y = 200 m.
  * Yard: 120 x 80 m, 88 <= x < 208 m, 60 <= y < 140 m, graded to fall at
    0.2 % towards y = 60 m and 0.1 % towards x = 88 m from a corner at
    1.0 m, z = 1.0 + 0.002 (y - 60) + 0.001 (x - 88). Its low corner is
    0.4 m above the floodplain beside it.
  * Sump: 4 x 4 m in the low corner of the yard, 88 <= x < 92 m,
    60 <= y < 64 m, bed at 0.5 m.
  * Equipment pads, flat tops at the yard grade of their centre plus the
    pad height: three transformer pads of 12 x 12 m (+0.3 m) and two
    breaker pads of 12 x 4 m (+0.2 m). A gauge at the centre of each pad.
  * Control house: 20 x 16 m, 136 <= x < 156 m, 112 <= y < 128 m, a
    building (flume.buildings.height in the deck). A gauge on the cell in
    front of its door, 144 <= x < 148 m, 108 <= y < 112 m, with the sill
    0.4 m above the yard there.
  * Ditch: 4 x 4 m at 88 <= x < 92 m, 52 <= y < 56 m, bed at 0.4 m,
    0.14 m below the floodplain around it. The outfall culvert ends there.

The works, each in its own deck file:

  * walls.inputs: a flood wall on the four edges of the yard, four weirs
    (flume.weirs.*) on the grid lines x = 88 m, x = 208 m, y = 60 m and
    y = 140 m, crest 2.3 m (design flood level 1.7 m plus 0.6 m of
    freeboard), discharge coefficient 1.0. The weirs meet at the corners.
  * pump.inputs: a pump (flume.pumps.*) with its intake in the sump and its
    outlet on the floodplain outside the wall, at (82, 62) m. Its curve,
    pump_curve.txt, gives 0.05 m3/s up to a lift of 1.5 m and falls linearly
    to 0 at 3 m. It starts when the sump surface reaches 0.8 m and stops
    at 0.6 m.
  * outfall.inputs: a box culvert (flume.culverts.*) of 0.6 x 0.6 m under
    the wall, from the sump (end1) to the ditch (end2), floor at 0.5 m,
    discharge coefficient 0.8, with a flap gate on the ditch end
    (flap_gate = 1): water leaves the yard, and the river does not come in.
    outfall_open.inputs is the same with the gate left open
    (flap_gate = 0).

The river (stage files, linear between lines):

  * stage_design.txt: the design flood. 0 m at the start, rising linearly
    to 1.7 m at 1 h, held to 1.5 h, back to 0 m at 2.5 h.
  * stage_extreme.txt: the same times, peak 2.6 m: 0.3 m over the wall.

The rain falls on the whole domain as a triangle, 0 at the start, 30 mm/h
at 1 h, 0 at 2.5 h: 37.5 mm in all (rain.txt, flume.rain.interpolation =
linear).

Writes into DIR (default: the working directory): bed.asc and buildings.asc
on cells of DX m (default 4; DX must divide 4 m, on which every edge of the
geometry lies), stage_design.txt, stage_extreme.txt, rain.txt,
pump_curve.txt, walls.inputs, pump.inputs, outfall.inputs and
outfall_open.inputs. The rasters hold the bed at each cell centre, so a run
on cells of DX m takes them without interpolation. Prints the areas and
levels that the checks of check_substation.py use. Needs only Python 3.

The gauge points of inputs_substation and the door level are cell centres
on cells of 4 m only, and inputs_substation is set for 4 m (75 x 50 cells):
a smaller DX needs a new n_cell and gauges moved to the new cell centres.
"""
import argparse
import sys
from pathlib import Path

LX, LY = 300.0, 200.0              # m
FLOODPLAIN_SLOPE = 0.01
YARD = (88.0, 208.0, 60.0, 140.0)  # x0, x1, y0, y1, m
YARD_CORNER = 1.0                  # m, grade at (88, 60)
YARD_FALL_Y = 0.002
YARD_FALL_X = 0.001
SUMP = (88.0, 92.0, 60.0, 64.0)
SUMP_BED = 0.5
DITCH = (88.0, 92.0, 52.0, 56.0)
DITCH_BED = 0.4
# Equipment pads: name, (x0, x1, y0, y1), height above the yard grade at the
# pad centre. The gauge is at the pad centre, a cell centre.
PADS = (("transformer_1", (112.0, 124.0, 88.0, 100.0), 0.3),
        ("transformer_2", (140.0, 152.0, 88.0, 100.0), 0.3),
        ("transformer_3", (168.0, 180.0, 88.0, 100.0), 0.3),
        ("breaker_1", (112.0, 124.0, 108.0, 112.0), 0.2),
        ("breaker_2", (168.0, 180.0, 108.0, 112.0), 0.2))
HOUSE = (136.0, 156.0, 112.0, 128.0)
DOOR = (146.0, 110.0)              # m, gauge in front of the door
SILL = 0.4                         # m above the yard grade at the door
WALL_CREST = 2.3                   # m
WALL_COEFF = 1.0
DESIGN_LEVEL = 1.7                 # m
EXTREME_LEVEL = 2.6                # m
STAGE_TIMES = (0.0, 3600.0, 5400.0, 9000.0)   # s: start, peak, end of hold, back to 0
RAIN_PEAK = 30.0                   # mm/h
RAIN_TIMES = (0.0, 3600.0, 9000.0)            # s
PUMP_INTAKE = (90.0, 62.0)                    # m, the sump cell
PUMP_OUTLET = (82.0, 62.0)                    # m, floodplain outside the wall
PUMP_CURVE = ((1.5, 0.05), (3.0, 0.0))        # lift (m), discharge (m3/s)
PUMP_ON, PUMP_OFF = 0.8, 0.6                  # m, sump surface
CULVERT_END1 = (90.0, 62.0)                   # m, the sump cell
CULVERT_END2 = (90.0, 54.0)                   # m, the ditch cell
CULVERT_WIDTH = 0.6
CULVERT_HEIGHT = 0.6
CULVERT_INVERT = 0.5
CULVERT_COEFF = 0.8
# Gauges outside the wall, one beside each side, 5 m out.
OUTSIDE = (("out_south", (146.0, 54.0)), ("out_north", (146.0, 146.0)),
           ("out_west", (82.0, 102.0)), ("out_east", (214.0, 102.0)))


def inside(box, x, y):
    x0, x1, y0, y1 = box
    return x0 <= x < x1 and y0 <= y < y1


def grade(x, y):
    """The graded yard surface, without pads or sump."""
    return YARD_CORNER + YARD_FALL_Y * (y - YARD[2]) + YARD_FALL_X * (x - YARD[0])


def pad_top(box, height):
    x0, x1, y0, y1 = box
    return grade(0.5 * (x0 + x1), 0.5 * (y0 + y1)) + height


def bed(x, y):
    if inside(SUMP, x, y):
        return SUMP_BED
    if inside(DITCH, x, y):
        return DITCH_BED
    if inside(YARD, x, y):
        for _, box, height in PADS:
            if inside(box, x, y):
                return pad_top(box, height)
        return grade(x, y)
    return FLOODPLAIN_SLOPE * y


def building(x, y):
    return inside(HOUSE, x, y)


def critical_levels():
    """Name, gauge point and critical surface elevation of each asset."""
    out = []
    for name, (x0, x1, y0, y1), height in PADS:
        out.append((name, (0.5 * (x0 + x1), 0.5 * (y0 + y1)),
                    pad_top((x0, x1, y0, y1), height)))
    out.append(("door", DOOR, grade(*DOOR) + SILL))
    return out


def write_asc(path, nx, ny, dx, value):
    lines = [f"ncols {nx}", f"nrows {ny}", "xllcorner 0", "yllcorner 0",
             f"cellsize {dx!r}", "NODATA_value -9999"]
    for j in range(ny - 1, -1, -1):          # top row first
        y = (j + 0.5) * dx
        lines.append(" ".join(value((i + 0.5) * dx, y) for i in range(nx)))
    path.write_text("\n".join(lines) + "\n")


def stage(t, peak):
    """The river level at time t (linear between the lines of the file)."""
    t0, t1, t2, t3 = STAGE_TIMES
    if t <= t0 or t >= t3:
        return 0.0
    if t < t1:
        return peak * (t - t0) / (t1 - t0)
    if t <= t2:
        return peak
    return peak * (t3 - t) / (t3 - t2)


def rain_depth(t):
    """Rain fallen by time t, m: the integral of the triangle of rain.txt."""
    t0, t1, t2 = RAIN_TIMES
    peak = RAIN_PEAK / 3.6e6                 # m/s
    if t <= t0:
        return 0.0
    if t <= t1:
        return 0.5 * peak * (t - t0) ** 2 / (t1 - t0)
    total = 0.5 * peak * (t2 - t0)
    if t >= t2:
        return total
    return total - 0.5 * peak * (t2 - t) ** 2 / (t2 - t1)


def write_tables(out):
    t0, t1, t2, t3 = STAGE_TIMES
    for name, peak in (("stage_design.txt", DESIGN_LEVEL), ("stage_extreme.txt", EXTREME_LEVEL)):
        (out / name).write_text(
            f"# river level at y = 0: time (s) and surface elevation (m), peak {peak:g} m\n"
            f"{t0:.1f} 0.0\n{t1:.1f} {peak:g}\n{t2:.1f} {peak:g}\n{t3:.1f} 0.0\n")
    r0, r1, r2 = RAIN_TIMES
    (out / "rain.txt").write_text(
        f"# time (s) and rate (mm/h), linear between lines: "
        f"{1000.0 * rain_depth(r2):g} mm in {(r2 - r0) / 3600.0:g} h\n"
        f"{r0:.1f} 0.0\n{r1:.1f} {RAIN_PEAK:g}\n{r2:.1f} 0.0\n")
    (out / "pump_curve.txt").write_text(
        "# lift, outlet minus intake surface (m), and discharge (m3/s)\n"
        + "".join(f"{h:g} {q:g}\n" for h, q in PUMP_CURVE))


def write_works(out):
    x0, x1, y0, y1 = YARD
    walls = (("west", (x0, y0), (x0, y1)), ("east", (x1, y0), (x1, y1)),
             ("south", (x0, y0), (x1, y0)), ("north", (x0, y1), (x1, y1)))
    lines = ["# written by prepare_substation.py: the flood wall round the yard",
             "flume.weirs.names = " + " ".join(f"wall_{n}" for n, _, _ in walls)]
    for n, a, b in walls:
        lines += [f"flume.weirs.wall_{n}.start = {a[0]:g} {a[1]:g}",
                  f"flume.weirs.wall_{n}.end = {b[0]:g} {b[1]:g}",
                  f"flume.weirs.wall_{n}.crest = {WALL_CREST:g}",
                  f"flume.weirs.wall_{n}.discharge_coefficient = {WALL_COEFF:g}"]
    (out / "walls.inputs").write_text("\n".join(lines) + "\n")
    (out / "pump.inputs").write_text(
        "# written by prepare_substation.py: the sump pump\n"
        "flume.pumps.names = sump\n"
        f"flume.pumps.sump.intake = {PUMP_INTAKE[0]:g} {PUMP_INTAKE[1]:g}\n"
        f"flume.pumps.sump.outlet = {PUMP_OUTLET[0]:g} {PUMP_OUTLET[1]:g}\n"
        f"flume.pumps.sump.file = {(out / 'pump_curve.txt').resolve()}\n"
        f"flume.pumps.sump.on_level = {PUMP_ON:g}\n"
        f"flume.pumps.sump.off_level = {PUMP_OFF:g}\n")
    text = ("# written by prepare_substation.py: the outfall under the wall\n"
            "flume.culverts.names = outfall\n"
            f"flume.culverts.outfall.end1 = {CULVERT_END1[0]:g} {CULVERT_END1[1]:g}\n"
            f"flume.culverts.outfall.end2 = {CULVERT_END2[0]:g} {CULVERT_END2[1]:g}\n"
            f"flume.culverts.outfall.width = {CULVERT_WIDTH:g}\n"
            f"flume.culverts.outfall.height = {CULVERT_HEIGHT:g}\n"
            f"flume.culverts.outfall.invert = {CULVERT_INVERT:g}\n"
            f"flume.culverts.outfall.discharge_coefficient = {CULVERT_COEFF:g}\n"
            "flume.culverts.outfall.flap_gate = GATE\n")
    (out / "outfall.inputs").write_text(text.replace("GATE", "1"))
    (out / "outfall_open.inputs").write_text(text.replace("GATE", "0"))


def yard_area(dx):
    """Area inside the wall on cells of DX m, m2."""
    x0, x1, y0, y1 = YARD
    return round((x1 - x0) / dx) * round((y1 - y0) / dx) * dx * dx


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--cell", type=float, default=4.0, help="cell size, m (default 4)")
    p.add_argument("--out", type=Path, default=Path("."), help="output directory")
    a = p.parse_args()
    dx = a.cell
    # Every edge of the geometry is on a multiple of 4 m: the cell size must
    # divide 4 m, so that no cell straddles an edge.
    if not (dx > 0 and abs(4.0 / dx - round(4.0 / dx)) < 1e-9):
        sys.exit(f"--cell {dx}: must divide 4 m (4, 2, 1, ...)")
    nx, ny = round(LX / dx), round(LY / dx)
    a.out.mkdir(parents=True, exist_ok=True)
    write_asc(a.out / "bed.asc", nx, ny, dx, lambda x, y: f"{bed(x, y):.4f}".rstrip("0").rstrip("."))
    write_asc(a.out / "buildings.asc", nx, ny, dx, lambda x, y: "1" if building(x, y) else "0")
    write_tables(a.out)
    write_works(a.out)
    print(f"prepare_substation: {nx} x {ny} cells of {dx:g} m in {a.out}")
    print(f"  yard inside the wall {yard_area(dx):.0f} m2; rain {1000.0 * rain_depth(RAIN_TIMES[-1]):g} mm, "
          f"{yard_area(dx) * rain_depth(RAIN_TIMES[-1]):.1f} m3 on the yard")
    for name, (x, y), level in critical_levels():
        print(f"  {name:14s} gauge ({x:g}, {y:g}) m, critical level {level:.3f} m")


if __name__ == "__main__":
    main()
