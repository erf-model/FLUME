#!/usr/bin/env python3
"""Write the bed of the lake at rest over a bump (Tests/Sediment/bump.asc).

    make_bump.py [--dir DIR]

The file is committed; this script is how it was made, and running it again
writes it byte for byte. The bed is that of Benkhaldoun, Sari and Seaid
(2012, section 5.2): a channel 1000 m long with B(x) = sin^2(pi (x - 300) /
200) on 300 <= x <= 500 m and 0 elsewhere, here taken at the centres of
cells of 10 m, 4 rows across. Synthetic: nothing is downloaded.
"""
import argparse
import math
from pathlib import Path

NX, NY, CELL = 100, 4, 10.0


def bump(x):
    return math.sin(math.pi * (x - 300.0) / 200.0) ** 2 if 300.0 <= x <= 500.0 else 0.0


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--dir", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    row = " ".join(repr(bump((i + 0.5) * CELL)) for i in range(NX))
    lines = [f"ncols {NX}", f"nrows {NY}", "xllcorner 0.0", "yllcorner 0.0",
             f"cellsize {CELL!r}"] + [row] * NY
    (a.dir / "bump.asc").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
