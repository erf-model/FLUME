#!/usr/bin/env python3
"""Write the ESRI ASCII grids of the interception tests (Tests/Interception/*.asc).

    make_interception_grids.py [--dir DIR]

The files are committed; this script is how they were made, and running it
again writes them byte for byte. Every grid is synthetic: no data is
downloaded. See README.md for what each file tests.
"""
import argparse
from pathlib import Path

# Columns of 5 m across [0, 40] m, the same in every row. Storage capacity
# of the canopy, mm: no canopy, five that the 18 mm storm fills (one of them
# in the first step that rains), one it fills 25 s before the rain ends,
# and one it does not fill.
CAPACITY = [0.0, 0.5, 1.0, 2.0, 5.0, 12.0, 17.5, 50.0]


def write(path, nx, ny, origin, cell, values):
    """values[j][i]: column i from the west, row j from the south. The file
    lists the northern row first."""
    lines = [f"ncols {nx}", f"nrows {ny}", f"xllcorner {origin[0]!r}",
             f"yllcorner {origin[1]!r}", f"cellsize {cell!r}"]
    for j in reversed(range(ny)):
        lines.append(" ".join(repr(v) for v in values[j]))
    path.write_text("\n".join(lines) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dir", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    d = a.dir
    (d / "bad").mkdir(parents=True, exist_ok=True)
    write(d / "capacity_columns.asc", 8, 8, (0.0, 0.0), 5.0, [CAPACITY] * 8)
    # For the 8 x 8 cells on [0, 40]^2 m of the abort test: one quadrant of
    # 4 x 4 cells takes a capacity below 0.
    write(d / "bad" / "capacity_negative.asc", 2, 2, (0.0, 0.0), 20.0, [[2.0, 2.0], [-1.0, 2.0]])


if __name__ == "__main__":
    main()
