#!/usr/bin/env python3
"""Write the rasters of the culvert tests (Tests/Culverts/README.md).

    make_bed.py

bed_basins.asc, the bed:

16 x 8 cells of 1 m on [0, 16] x [0, 8] m: a low basin of 9 x 8 cells with
its bed at 0 m (columns 0 to 8, 72 m2), an embankment 2 cells wide at 8 m
(columns 9 and 10) and a high basin of 5 x 8 cells with its bed at 1 m
(columns 11 to 15, 40 m2). No water crosses the embankment at the levels of
the tests, so the two basins exchange water through a culvert only.

buildings_block.asc, building heights on the same grid for the abort tests:
one building 3 m high on cells (4, 4), (5, 4), (4, 5) and (5, 5) of the low
basin and one on cell (13, 2) of the high basin; 0 elsewhere.
"""
from pathlib import Path

NX, NY = 16, 8
LOW, BANK, HIGH = 0.0, 8.0, 1.0


def bed(i):
    if i <= 8:
        return LOW
    if i <= 10:
        return BANK
    return HIGH


def building(i, j):
    return 3.0 if (i in (4, 5) and j in (4, 5)) or (i, j) == (13, 2) else 0.0


def main():
    head = [f"ncols {NX}", f"nrows {NY}", "xllcorner 0.0", "yllcorner 0.0", "cellsize 1.0",
            "NODATA_value -9999.0"]
    here = Path(__file__).resolve().parent
    row = " ".join(f"{bed(i):.1f}" for i in range(NX))
    (here / "bed_basins.asc").write_text("\n".join(head + [row] * NY) + "\n")
    # The first row of an ESRI grid is the northern one.
    rows = [" ".join(f"{building(i, j):.1f}" for i in range(NX)) for j in reversed(range(NY))]
    (here / "buildings_block.asc").write_text("\n".join(head + rows) + "\n")


if __name__ == "__main__":
    main()
