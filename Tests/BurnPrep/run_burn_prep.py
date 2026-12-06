#!/usr/bin/env python3
"""Write a synthetic severity raster, run tools/prepare_burn.py on it, check the grid.

    run_burn_prep.py TOOLS OUT mtbs|dnbr

The raster is written to OUT/source.tif and the tool writes OUT/out/. The
class of every cell of the 8 x 8 grid of 10 m from (X0, Y0) in EPSG:26911 is
written out here by hand, from the codes or values the raster is built
from, without tools/flume_prep: the grid the tool writes must hold it, and
burn.txt the cells of each class. The FLUME run that follows
(BurnPrepTests.cmake) reads that grid.

mtbs: MTBS thematic codes on cells of 20 m from (X0 - 20, Y0 - 20), so that
each raster cell inside the grid holds 2 x 2 grid centres (the centre
rule); a ring of codes 0 and 6 around the grid, outside it.

dnbr: float dNBR on cells of 5 m, 2 x 2 under each grid cell (the most
class of the largest area): three of the cell's class and one of the next
class, with values on the thresholds 100, 270 and 660 and the next float
below 100.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

X0, Y0, NX, CELL = 384000.0, 3780000.0, 8, 10.0
CRS = "EPSG:26911"
THRESHOLDS = (100.0, 270.0, 660.0)

# MTBS codes of the 4 x 4 raster cells over the grid, north row first, and
# their classes by the MTBS FAQ (https://www.mtbs.gov/faqs): 0, 1 and 5
# unburned, 2 low, 3 moderate, 4 high.
MTBS_CODES = [[1, 2, 3, 4], [5, 0, 2, 3], [4, 3, 2, 1], [2, 4, 5, 0]]
MTBS_CLASS = {0: 0, 1: 0, 2: 1, 3: 2, 4: 3, 5: 0}


def geotiff(path, a, x0, y1, cell):
    import rasterio
    from rasterio.transform import from_origin
    with rasterio.open(path, "w", driver="GTiff", width=a.shape[1], height=a.shape[0],
                       count=1, dtype=a.dtype, crs=CRS, transform=from_origin(x0, y1, cell, cell),
                       nodata=None) as w:
        w.write(a, 1)


def mtbs(out):
    a = np.zeros((6, 6), np.uint8)               # the ring: code 0 ...
    a[0, 5] = a[5, 0] = 6                       # ... and code 6, outside the grid
    a[1:5, 1:5] = MTBS_CODES
    geotiff(out / "source.tif", a, X0 - 20.0, Y0 + 100.0, 20.0)
    want = np.kron([[MTBS_CLASS[c] for c in row] for row in MTBS_CODES], np.ones((2, 2), int))
    return want, ["--source", "mtbs"]


def dnbr(out):
    # class of grid cell (i from the west, j from the south): (i + 2 j) mod 4
    j, i = np.mgrid[NX - 1:-1:-1, 0:NX]          # north row first
    want = (i + 2 * j) % 4
    value = [np.nextafter(THRESHOLDS[0], -np.inf), *THRESHOLDS]   # one of each class
    a = np.empty((2 * NX, 2 * NX))
    for r in range(NX):
        for c in range(NX):
            k = want[r, c]
            a[2 * r:2 * r + 2, 2 * c:2 * c + 2] = value[k]
            a[2 * r + 1, 2 * c + 1] = value[(k + 1) % 4]   # the minority cell
    geotiff(out / "source.tif", a, X0, Y0 + NX * CELL, 5.0)
    return want, ["--source", "dnbr", "--thresholds", *map(repr, THRESHOLDS)]


def read_asc(path):
    lines = Path(path).read_text().split("\n")
    head = {ln.split()[0].lower(): ln.split()[1] for ln in lines[:5]}
    assert (head["ncols"], head["nrows"]) == (str(NX), str(NX)), head
    assert float(head["xllcorner"]) == X0 and float(head["yllcorner"]) == Y0, head
    assert float(head["cellsize"]) == CELL, head
    return np.array([[int(v) for v in ln.split()] for ln in lines[5:] if ln.strip()])


def main():
    tools, out, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    out.mkdir(parents=True, exist_ok=True)
    want, opts = {"mtbs": mtbs, "dnbr": dnbr}[mode](out)
    cmd = [sys.executable, str(tools / "prepare_burn.py"), "--crs", CRS,
           "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NX), "--cell", repr(CELL),
           "--out", str(out / "out"), "--severity", str(out / "source.tif"), *opts]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    got = read_asc(out / "out" / "burn_severity.asc")
    bad = int((got != want).sum())
    report = (out / "out" / "burn.txt").read_text()
    names = ("unburned", "low", "moderate", "high")
    lines = [f"class {c} ({names[c]}) cells {int((want == c).sum())}" for c in range(4)]
    missing = [ln for ln in lines if ln + "\n" not in report]
    print(f"{bad} cells differ from the classes written by hand; counts "
          f"{[int((want == c).sum()) for c in range(4)]}")
    if bad or missing:
        print("FAIL" + (f": burn.txt lacks {missing}" if missing else ""))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
