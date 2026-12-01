#!/usr/bin/env python3
"""Write the building masks of the two layouts of Zhang et al. (2020).

    prepare_urban_rain.py [--out DIR] [--check]

The board is 2.96 m along x (down the slope, the outlet at x = 2.96 m) by
1.48 m along y, divided into 10 x 5 squares of 0.296 m. Each square holds
one cube of 0.148 m (Sect. "Experimental setup" of the paper), so the cubes
cover 25 % of the board. The positions are those of the meshes of Fig. 1:

  * in-line: each cube in the middle of its square;
  * staggered: rows 1, 3, 5, 7 and 9 (counted from x = 0) as in-line; in
    rows 2, 4, 6, 8 and 10 the cubes are moved by half a square (0.148 m)
    along y, which leaves four whole cubes centred at y = 0.296, 0.592,
    0.888 and 1.184 m and half a cube against each side wall.

Each mask is an ESRI ASCII grid of 240 x 120 cells of 2.96/240 m
(0.01233 m), 1 in a cube and 0 elsewhere; the decks give the height of the
cubes, 0.10 m, with flume.buildings.height. A cube is 12 x 12 cells with 6
cells on each side of it in its square, so the cubes and the half cubes lie
on cell edges. (The paper's grid, 2.96/300 m, puts 15 cells in a cube and
7.5 on each side.) The same mask serves runs of 80 x 40 cells (4 x 4 per
cube), whose cell centres are centres of mask cells, and of 480 x 240.

Writes buildings_inline.asc and buildings_staggered.asc in DIR (default:
this directory). With --check, writes nothing and fails unless the files of
this directory are the ones the script would write. Needs only Python 3.
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
NX, NY = 240, 120          # cells along x and y
CELLS_PER_SQUARE = 24      # 0.296 m
CELLS_PER_CUBE = 12        # 0.148 m
LX, LY = 2.96, 1.48        # m


def mask(layout):
    m = [[0] * NX for _ in range(NY)]  # m[j][i], j along y
    off = (CELLS_PER_SQUARE - CELLS_PER_CUBE) // 2
    for row in range(NX // CELLS_PER_SQUARE):          # 10 rows along x
        shift = CELLS_PER_SQUARE // 2 if layout == "staggered" and row % 2 == 1 else 0
        for col in range(NY // CELLS_PER_SQUARE):      # 5 squares along y
            i0 = row * CELLS_PER_SQUARE + off
            j0 = col * CELLS_PER_SQUARE + off + shift
            for i in range(i0, i0 + CELLS_PER_CUBE):
                for j in range(j0, j0 + CELLS_PER_CUBE):
                    # The last cube of a shifted row would pass y = 1.48 m:
                    # its outer half is the half cube against y = 0.
                    m[j % NY][i] = 1
    return m


def text(m):
    lines = [f"ncols {NX}", f"nrows {NY}", "xllcorner 0", "yllcorner 0",
             f"cellsize {LX / NX!r}", "NODATA_value -9999"]
    lines += [" ".join(str(v) for v in m[j]) for j in range(NY - 1, -1, -1)]  # top row first
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=HERE)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    bad = False
    for layout in ("inline", "staggered"):
        m = mask(layout)
        share = sum(map(sum, m)) / (NX * NY)
        if abs(share - 0.25) > 1e-12:
            sys.exit(f"FAIL: the {layout} cubes cover {share:.4f} of the board, expected 0.25")
        f = f"buildings_{layout}.asc"
        if a.check:
            same = (HERE / f).read_text() == text(m)
            print(f"{f}: {'as written by this script' if same else 'DIFFERS from what this script writes'}")
            bad |= not same
        else:
            (a.out / f).write_text(text(m))
            print(f"Wrote {a.out / f}: {layout}, cubes on {share:.0%} of the board")
    if bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
