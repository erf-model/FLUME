#!/usr/bin/env python3
"""Write the two terrain tables of the case in ERF's text format.

Usage (in Tests/ERFTerrain):
    make_tables.py [--check]

plane.txt: z = 1 - 0.01 x, the plane of Tests/ERF/flume_plane.
twist.txt: z = 1 - 0.01 x + 0.005 y + 0.0005 x y, a bilinear surface that is
not a plane.

Both have points every 2 m from x = -2 to 66 m and y = -2 to 10 m, one
spacing beyond the domain of 64 x 8 m on each side: ERF reads the height of
a node 1e-3 m past it (read_custom_terrain, ERF_ProbCommon.H), and holds the
last value of the table beyond its last point, so a table that ends on the
domain would not give a node on its high side the surface's height there.

ERF's format: nx, ny, the nx values of x, the ny values of y, then the
heights with y varying fastest, one value per line.
With --check, the files must be those this script writes (the test uses the
files in the repository).
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
XS = [-2.0 + 2.0 * n for n in range(35)]
YS = [-2.0 + 2.0 * n for n in range(7)]


def plane(x, y):
    return 1.0 - 0.01 * x


def twist(x, y):
    return 1.0 - 0.01 * x + 0.005 * y + 0.0005 * x * y


def table(f):
    lines = [str(len(XS)), str(len(YS))]
    lines += [repr(x) for x in XS]
    lines += [repr(y) for y in YS]
    lines += [repr(f(x, y)) for x in XS for y in YS]
    return "\n".join(lines) + "\n"


def main():
    check = sys.argv[1:] == ["--check"]
    if sys.argv[1:] and not check:
        sys.exit("usage: make_tables.py [--check]")
    for name, f in (("plane.txt", plane), ("twist.txt", twist)):
        text = table(f)
        path = HERE / name
        if check:
            if not path.is_file() or path.read_text() != text:
                sys.exit(f"FAIL: {path} is not what make_tables.py writes")
        else:
            path.write_text(text)
    print("PASS" if check else "wrote plane.txt and twist.txt")


if __name__ == "__main__":
    main()
