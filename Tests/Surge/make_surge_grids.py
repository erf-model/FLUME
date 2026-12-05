#!/usr/bin/env python3
"""Write the grids and index files of the tests of wind and pressure grids.

    make_surge_grids.py [--dir DIR]

The files are committed; this script is how they were made, and running it
again writes them byte for byte. Every grid is synthetic: no data is
downloaded. See README.md for what each file tests.

The wind of the shear and frame tests is linear in x and y,

    W_x = a0 + a1 x + a2 y ,   W_y = b0 + b1 x + b2 y   (m/s, x and y in m),

and its grids are coarser than the solver's cells and offset from them, so
every cell centre is inside the grid and bilinear interpolation gives the
linear field to round-off. Each such case that check_surge.py compares
with the formula also gets a field table,
<name>_fields.txt, of lines "time a0 a1 a2 b0 b1 b2", which check_surge.py
reads to compute the closed form from the formula, not from the grids.
"""
import argparse
import math
from pathlib import Path

RHO_G = 1000.0 * 9.81


def write_grid(path, nx, ny, x0, y0, cell, f, nodata=None, fmt=repr):
    """f(x, y) at the centres of nx x ny cells of size `cell` from the lower
    left corner (x0, y0); f may return None for NODATA. Northern row first."""
    lines = [f"ncols {nx}", f"nrows {ny}", f"xllcorner {x0!r}", f"yllcorner {y0!r}",
             f"cellsize {cell!r}"]
    if nodata is not None:
        lines.append(f"NODATA_value {nodata!r}")
    for j in reversed(range(ny)):
        row = []
        for i in range(nx):
            v = f(x0 + (i + 0.5) * cell, y0 + (j + 0.5) * cell)
            row.append(fmt(nodata if v is None else v))
        lines.append(" ".join(row))
    path.write_text("\n".join(lines) + "\n")


def write_index(path, header, rows):
    lines = [f"# {header}"] + [" ".join(str(x) for x in r) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def linear(c0, c1, c2):
    return lambda x, y: c0 + c1 * x + c2 * y


def wind_case(out, name, frames, box, comment, fields=True):
    """frames: [(time, (a0, a1, a2), (b0, b1, b2))]; box: (nx, ny, x0, y0, cell).
    With `fields`, also <name>_fields.txt for check_surge.py --fields."""
    nx, ny, x0, y0, cell = box
    rows = []
    table = [f"# {comment}", "# time (s)  a0 a1 a2  b0 b1 b2: W_x = a0 + a1 x + a2 y,"
             " W_y = b0 + b1 x + b2 y"]
    for k, (t, a, b) in enumerate(frames):
        gx = f"{name}_{k}_x.asc"
        gy = f"{name}_{k}_y.asc"
        write_grid(out / gx, nx, ny, x0, y0, cell, linear(*a))
        write_grid(out / gy, nx, ny, x0, y0, cell, linear(*b))
        rows.append((t, gx, gy))
        table.append(" ".join(repr(v) for v in (t, *a, *b)))
    write_index(out / f"{name}.txt", comment + "; time (s), grid of W_x, grid of W_y (m/s)", rows)
    if fields:
        (out / f"{name}_fields.txt").write_text("\n".join(table) + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", default=str(Path(__file__).resolve().parent / "grids"))
    out = Path(p.parse_args().dir)
    bad = out / "bad"
    out.mkdir(exist_ok=True)
    bad.mkdir(exist_ok=True)

    # --- Pressure on the domain of inputs_rest: [0, 100] x [0, 60] m -------
    # A low over the centre (50, 30): p = 100000 + rho_w g k r^2, k = 2e-4
    # 1/m, on the solver's own 2 m cells and two more on each side, so each
    # cell centre is a grid centre. At rest the surface is L - k r^2.
    k = 2.0e-4
    write_grid(out / "pressure_bowl.asc", 54, 34, -4.0, -4.0, 2.0,
               lambda x, y: 100000.0 + RHO_G * k * ((x - 50.0) ** 2 + (y - 30.0) ** 2))
    write_index(out / "pressure_bowl.txt", "A low over the centre of inputs_rest; time (s),"
                " grid of the air pressure (Pa)", [(0, "pressure_bowl.asc")])
    # A plane: 49.05 Pa/m in x and -19.62 Pa/m in y, as
    # flume.surge.pressure_gradient = 49.05 -19.62 in inputs_rest, on cells
    # of 10 m offset from the solver's.

    def plane(offset):
        return lambda x, y: 101325.0 + offset + 49.05 * (x - 50.0) - 19.62 * (y - 30.0)
    write_grid(out / "pressure_plane.asc", 13, 9, -13.0, -17.0, 10.0, plane(0.0))
    write_index(out / "pressure_plane.txt", "The gradient of inputs_rest as a grid; time (s),"
                " grid of the air pressure (Pa)", [(0, "pressure_plane.asc")])
    # The same plane under a pressure that is the same everywhere and
    # changes in time: -2000 Pa at 0 s, 0 at 40 s, +1500 Pa at 120 s.
    write_grid(out / "pressure_plane_low.asc", 13, 9, -13.0, -17.0, 10.0, plane(-2000.0))
    write_grid(out / "pressure_plane_high.asc", 13, 9, -13.0, -17.0, 10.0, plane(1500.0))
    write_index(out / "pressure_drift.txt", "The plane of pressure_plane.asc, lowered and"
                " raised in time; time (s), grid of the air pressure (Pa)",
                [(0, "pressure_plane_low.asc"), (40, "pressure_plane.asc"),
                 (120, "pressure_plane_high.asc")])

    # A plane whose gradient swings in time, and the same gradients as a
    # table of flume.surge.file, with no wind: both runs take the mean of the
    # step of a head that varies in space and in time.
    swing = [(0.0, 49.05, -19.62), (15.0, -30.0, 25.0), (30.0, 10.0, 40.0)]
    rows = []
    table = ["# The gradients of pressure_swing.txt; time (s), wind x, y (m/s),"
             " pressure gradient x, y (Pa/m)"]
    for n, (t, gx, gy) in enumerate(swing):
        g = f"pressure_swing_{n}.asc"
        write_grid(out / g, 13, 9, -13.0, -17.0, 10.0,
                   lambda x, y, gx=gx, gy=gy: 101325.0 + gx * (x - 50.0) + gy * (y - 30.0))
        rows.append((t, g))
        table.append(f"{t!r} 0.0 0.0 {gx!r} {gy!r}")
    write_index(out / "pressure_swing.txt", "A plane of pressure whose gradient swings in time;"
                " time (s), grid of the air pressure (Pa)", rows)
    (out / "pressure_swing_table.txt").write_text("\n".join(table) + "\n")

    # --- Wind on the channel of inputs_channel: [0, 160] x [0, 80] m -------
    # Grids of 20 m cells from (-25, -35): 11 x 8 cells, to (195, 125).
    box = (11, 8, -25.0, -35.0, 20.0)
    wind_case(out, "wind_shear_x", [(0.0, (-20.0, 0.0, 0.5), (0.0, 0.0, 0.0))], box,
              "W_x = -20 + 0.5 y, no W_y")
    wind_case(out, "wind_shear_y", [(0.0, (0.0, 0.0, 0.0), (4.0, 0.1, 0.0))], box,
              "W_y = 4 + 0.1 x, no W_x")
    wind_case(out, "wind_frames",
              [(50.0, (4.0, 0.0, 0.1), (0.0, 0.0, 0.0)),
               (200.0, (-6.0, 0.0, 0.2), (0.0, 0.0, 0.0)),
               (400.0, (12.0, 0.0, -0.15), (0.0, 0.0, 0.0))],
              box, "Three frames of W_x linear in y, no W_y")
    # The wind of wind_turn.txt, the same in every cell, as grids.
    wind_case(out, "wind_turn_grids",
              [(50.0, (5.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
               (150.0, (10.0, 0.0, 0.0), (-5.0, 0.0, 0.0)),
               (250.0, (-8.0, 0.0, 0.0), (12.0, 0.0, 0.0)),
               (400.0, (0.0, 0.0, 0.0), (3.0, 0.0, 0.0))],
              box, "The wind of wind_turn.txt in every cell", fields=False)
    # Both grids on the channel made a wall in y: a wind of 12 m/s along x
    # and a plane of pressure rising 98.1 Pa/m in y, which tilts the surface
    # by -0.01 in y, from 2.4 m to 1.6 m of water across the rows.
    wind_case(out, "wind_along_x", [(0.0, (12.0, 0.0, 0.0), (0.0, 0.0, 0.0))], box,
              "W_x = 12, no W_y")
    write_grid(out / "pressure_rise_y.asc", 11, 8, -25.0, -35.0, 20.0,
               lambda x, y: 101325.0 + 98.1 * (y - 40.0))
    write_index(out / "pressure_rise_y.txt", "A pressure rising 98.1 Pa/m in y; time (s),"
                " grid of the air pressure (Pa)", [(0, "pressure_rise_y.asc")])
    # A pressure the same everywhere, 100000 Pa, on the channel: no force.
    write_grid(out / "pressure_flat_channel.asc", 11, 8, -25.0, -35.0, 20.0,
               lambda x, y: 100000.0)
    write_index(out / "pressure_flat_channel.txt", "One pressure in every cell; time (s),"
                " grid of the air pressure (Pa)", [(0, "pressure_flat_channel.asc")])

    # --- Restart: Tests/Restart/inputs_first_order, [0, 96] x [0, 64] m ----
    # Wind and pressure that vary in x, y and time, on 8 m cells from
    # (-16, -16): 16 x 12 cells, to (112, 80).
    rbox = (16, 12, -16.0, -16.0, 8.0)
    wind_case(out, "restart_wind",
              [(0.0, (6.0, 0.05, -0.03), (-3.0, 0.02, 0.04)),
               (25.0, (-4.0, 0.08, 0.02), (5.0, -0.03, 0.01)),
               (50.0, (2.0, -0.02, 0.06), (-1.0, 0.04, -0.05))],
              rbox, "Wind that varies in x, y and time over the restart deck", fields=False)
    rows = []
    for n, (t, cx, cy) in enumerate([(0.0, 20.0, 20.0), (30.0, 50.0, 35.0), (60.0, 80.0, 50.0)]):
        g = f"restart_pressure_{n}.asc"
        write_grid(out / g, *rbox,
                   lambda x, y, cx=cx, cy=cy: round(
                       101000.0 - 1500.0 * math.exp(-((x - cx) ** 2 + (y - cy) ** 2) / 1800.0), 6))
        rows.append((t, g))
    write_index(out / "restart_pressure.txt", "A low that crosses the restart deck; time (s),"
                " grid of the air pressure (Pa)", rows)

    # --- The 8 x 8 m domain of the abort tests ----------------------------
    write_grid(out / "ok_wind.asc", 4, 4, -4.0, -4.0, 4.0, lambda x, y: 5.0)
    write_grid(out / "ok_pressure.asc", 4, 4, -4.0, -4.0, 4.0, lambda x, y: 101325.0)
    write_index(out / "ok_wind.txt", "Wind of 5 m/s in x and y", [(0, "ok_wind.asc", "ok_wind.asc")])
    write_index(out / "ok_pressure.txt", "101325 Pa", [(0, "ok_pressure.asc")])

    # --- Files that abort --------------------------------------------------
    write_index(bad / "wind_one_grid.txt", "A wind entry with one grid", [(0, "../ok_wind.asc")])
    write_index(bad / "pressure_two_grids.txt", "A pressure entry with two grids",
                [(0, "../ok_pressure.asc", "../ok_pressure.asc")])
    write_index(bad / "not_increasing.txt", "Times that do not increase",
                [(0, "../ok_pressure.asc"), (60, "../ok_pressure.asc"), (60, "../ok_pressure.asc")])
    (bad / "empty.txt").write_text("# no entry\n")
    write_index(bad / "missing_grid.txt", "A grid that is not there", [(0, "no_such_grid.asc")])
    write_grid(bad / "wind_large.asc", 4, 4, -4.0, -4.0, 4.0,
               lambda x, y: -250.0 if (x > 2 and y > 2) else 5.0)
    write_index(bad / "wind_large.txt", "Wind of -250 m/s in one cell",
                [(0, "../ok_wind.asc", "../ok_wind.asc"), (30, "../ok_wind.asc", "wind_large.asc")])
    write_grid(bad / "wind_large_x.asc", 4, 4, -4.0, -4.0, 4.0,
               lambda x, y: 200.5 if (x < 0 and y < 0) else 5.0)
    write_index(bad / "wind_large_x.txt", "Wind of 200.5 m/s in x in one cell",
                [(0, "wind_large_x.asc", "../ok_wind.asc")])
    write_grid(bad / "wind_nodata.asc", 4, 4, -4.0, -4.0, 4.0,
               lambda x, y: None if (x == 6.0 and y == 2.0) else 5.0, nodata=-9999.0)
    write_index(bad / "wind_nodata.txt", "A NODATA value in the wind in y",
                [(0, "../ok_wind.asc", "wind_nodata.asc")])
    write_grid(bad / "pressure_high.asc", 4, 4, -4.0, -4.0, 4.0,
               lambda x, y: 110000.5 if (x > 2 and y < 0) else 101325.0)
    write_index(bad / "pressure_high.txt", "A pressure of 110000.5 Pa in one cell",
                [(0, "pressure_high.asc")])
    write_grid(bad / "pressure_hpa.asc", 4, 4, -4.0, -4.0, 4.0, lambda x, y: 1013.25)
    write_index(bad / "pressure_hpa.txt", "Pressure in hPa", [(0, "pressure_hpa.asc")])
    write_grid(bad / "pressure_nodata.asc", 4, 4, -4.0, -4.0, 4.0,
               lambda x, y: None if (x == 2.0 and y == 2.0) else 101325.0, nodata=-9999.0)
    write_index(bad / "pressure_nodata.txt", "A NODATA value in the domain",
                [(0, "pressure_nodata.asc")])
    write_grid(bad / "pressure_small.asc", 2, 2, 0.0, 0.0, 2.0, lambda x, y: 101325.0)
    write_index(bad / "pressure_small.txt", "A grid that covers part of the domain",
                [(0, "pressure_small.asc")])
    # 1 m cells on the 8 x 8 domain; every other row 1e-7 Pa higher: the head
    # rises by 1.02e-11 m per cell in y, below the rounding of a bed at 1000 m.
    write_grid(bad / "pressure_unresolved.asc", 10, 10, -1.0, -1.0, 1.0,
               lambda x, y: 101325.0000001 if int(math.floor(y)) % 2 else 101325.0,
               fmt=lambda v: f"{v:.7f}")
    write_index(bad / "pressure_unresolved.txt", "A rise below the rounding of the bed",
                [(0, "pressure_unresolved.asc")])


if __name__ == "__main__":
    main()
