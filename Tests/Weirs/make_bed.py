#!/usr/bin/env python3
"""Write the rasters of the weir tests (Tests/Weirs/README.md).

    make_bed.py

All on the 16 x 8 cells of 1 m of inputs_basins, [0, 16] x [0, 8] m.

bed_step.asc: the bed at 0 m for x < 8 m (columns 0 to 7) and at 0.5 m
beyond (columns 8 to 15).

bed_rough.asc: an uneven bed between 0 and 0.4 m, different in every cell,
from a fixed formula (no random numbers).

buildings_block.asc, building heights for the abort test: one building 3 m
high on cell (8, 3), beside the grid line x = 8 m; 0 elsewhere.
"""
import math
from pathlib import Path

NX, NY = 16, 8


def step(i, j):
    return 0.0 if i < 8 else 0.5


def rough(i, j):
    return round(0.2 + 0.2 * math.sin(1.7 * i + 0.3) * math.cos(2.3 * j + 1.1), 6)


def building(i, j):
    return 3.0 if (i, j) == (8, 3) else 0.0


def main():
    head = [f"ncols {NX}", f"nrows {NY}", "xllcorner 0.0", "yllcorner 0.0", "cellsize 1.0",
            "NODATA_value -9999.0"]
    here = Path(__file__).resolve().parent
    for name, f in (("bed_step", step), ("bed_rough", rough), ("buildings_block", building)):
        # The first row of an ESRI grid is the northern one.
        rows = [" ".join(f"{f(i, j):.6g}" for i in range(NX)) for j in reversed(range(NY))]
        (here / f"{name}.asc").write_text("\n".join(head + rows) + "\n")


if __name__ == "__main__":
    main()
