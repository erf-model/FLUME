#!/usr/bin/env python3
"""Write the ESRI ASCII grids of the burn severity tests (Tests/Burn/*.asc).

    make_burn_grids.py [--dir DIR]

The files are committed; this script is how they were made, and running it
again writes them byte for byte. Every grid is synthetic: no data is
downloaded. See README.md for what each file tests.
"""
import argparse
from pathlib import Path


def write(path, nx, ny, origin, cell, values, nodata=None):
    """values[j][i]: column i from the west, row j from the south. The file
    lists the northern row first."""
    lines = [f"ncols {nx}", f"nrows {ny}", f"xllcorner {origin[0]!r}",
             f"yllcorner {origin[1]!r}", f"cellsize {cell!r}"]
    if nodata is not None:
        lines.append(f"NODATA_value {nodata}")
    for j in reversed(range(ny)):
        lines.append(" ".join(str(v) for v in values[j]))
    path.write_text("\n".join(lines) + "\n")


def mixed_class(x, y):
    """The class of the point (x, y), m, on the 80 x 80 m domain of
    inputs_canopy: bands of 20 m in x and in y, the class (bx + by) mod 4, so
    each class sits in several places and neighbours differ in x and y."""
    return (int(x // 20.0) + int(y // 20.0)) % 4


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dir", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    d = a.dir

    # The mixed map: raster cells of 4 m from -2 m, so no cell centre of the
    # 10 m grid (5, 15, ...) falls on a raster edge (-2, 2, 6, ...).
    n = 21
    vals = [[mixed_class(-2.0 + 4.0 * (i + 0.5), -2.0 + 4.0 * (j + 0.5)) for i in range(n)]
            for j in range(n)]
    write(d / "severity_mixed.asc", n, n, (-2.0, -2.0), 4.0, vals)

    # One class everywhere on the 80 x 80 m domain, for each class.
    for c in range(4):
        write(d / f"severity_class{c}.asc", 8, 8, (0.0, 0.0), 10.0, [[c] * 8 for _ in range(8)])

    # One class per row of the 8 x 4 m friction channel, row 0 (south) class 0.
    write(d / "severity_rows.asc", 8, 4, (0.0, 0.0), 1.0, [[j] * 8 for j in range(4)])

    # Class 2 everywhere on the 200 x 2 m channel of
    # Tests/RatingCurve/inputs_channel.
    write(d / "severity_channel.asc", 200, 2, (0.0, 0.0), 1.0, [[2] * 200 for _ in range(2)])

    # Grids that must stop the run, on the 80 x 80 m domain.
    bad = d / "bad"
    bad.mkdir(exist_ok=True)
    for name, v in (("class4", 4), ("class_half", 0.5), ("class_negative", -1)):
        rows = [[0] * 8 for _ in range(8)]
        rows[3][5] = v
        write(bad / f"severity_{name}.asc", 8, 8, (0.0, 0.0), 10.0, rows)
    rows = [[1] * 8 for _ in range(8)]
    rows[6][2] = -9999
    write(bad / "severity_nodata.asc", 8, 8, (0.0, 0.0), 10.0, rows, nodata=-9999)


if __name__ == "__main__":
    main()
