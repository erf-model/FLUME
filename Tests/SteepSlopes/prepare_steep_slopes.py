#!/usr/bin/env python3
"""Write the bed files of the slope-break runs (README.md).

    prepare_steep_slopes.py [--out DIR] [--cell DX]

Writes bed_break_30_60.asc and bed_break_60_30.asc in DIR (default: the
directory of this script, where the CTests read them): 100 m along x and two
cells across, on cells of DX m (default 2.5), the raster cells on the
solver's cells, so the bed at each cell centre is the raster value. The bed
falls at the first slope from x = 0 to the break at x = 50 m and at the
second from there to x = 100 m, where it is 0. The break lies on a cell face
for every DX that divides 50 m.
"""
import argparse
from pathlib import Path

LENGTH = 100.0
BREAK = 50.0
CASES = {"bed_break_30_60.asc": (0.30, 0.60), "bed_break_60_30.asc": (0.60, 0.30)}


def bed(x, s_up, s_down):
    if x < BREAK:
        return s_up * (BREAK - x) + s_down * (LENGTH - BREAK)
    return s_down * (LENGTH - x)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default=str(Path(__file__).resolve().parent))
    p.add_argument("--cell", type=float, default=2.5)
    a = p.parse_args()
    if not 0.0 < a.cell <= BREAK:
        raise SystemExit(f"--cell must be above 0 and divide {BREAK} m; it is {a.cell}")
    nx = round(LENGTH / a.cell)
    on_face = abs(round(BREAK / a.cell) * a.cell - BREAK) <= 1e-9
    if abs(nx * a.cell - LENGTH) > 1e-9 or not on_face:
        raise SystemExit(f"--cell must divide {BREAK} m; it is {a.cell}")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for name, (s_up, s_down) in CASES.items():
        row = " ".join(f"{bed((k + 0.5) * a.cell, s_up, s_down):.10g}" for k in range(nx))
        (out / name).write_text(f"ncols {nx}\nnrows 2\nxllcorner 0\nyllcorner 0\ncellsize {a.cell:g}\n"
                                f"NODATA_value -9999\n{row}\n{row}\n")
        print(f"wrote {out / name}: {nx} x 2 cells of {a.cell:g} m, slopes {s_up} and {s_down}")


if __name__ == "__main__":
    main()
