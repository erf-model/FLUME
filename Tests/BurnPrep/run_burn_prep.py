#!/usr/bin/env python3
"""Write a synthetic severity raster, run tools/prepare_burn.py on it, check the grid.

    run_burn_prep.py TOOLS OUT mtbs|dnbr|flare

The raster is written to OUT/source.tif (for flare, two FLARE fire
plotfiles OUT/plt_fire_00000 and OUT/plt_fire_00480) and the tool writes
OUT/out/. The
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

flare: two fire plotfiles of a FLARE run, with the parts of FLARE's
WriteFirePlotfile that the reader uses (written here, without
tools/flume_prep), 4-byte reals in
four boxes, on fire cells of 2.5 m from (-10, -10) in FLARE's frame, placed
by --offset X0 Y0. Fuel load 2 kg/m2 at 0 s and 2 (1 - f) at 480 s, so the
fraction consumed f is exact. Under each grid cell 16 fire cells: 5 on the
lower threshold of the cell's class (or holding no fuel, for class 0), 5
inside the class and 6 of the next class (the class of the largest area);
a ring of fire cells around the grid, outside it.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

X0, Y0, NX, CELL = 384000.0, 3780000.0, 8, 10.0
CRS = "EPSG:26911"
THRESHOLDS = (100.0, 270.0, 660.0)
FRACTIONS = (0.25, 0.5, 0.75)                # --thresholds of the flare mode
FIRE_CELL, FIRE_LO, FIRE_N = 2.5, -10.0, 40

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


def fire_plotfile(path, fields, time):
    """A FLARE fire plotfile: {variable: array [j, i] from the south}, in four boxes."""
    names = list(fields)
    shutil.rmtree(path, ignore_errors=True)      # a plotfile of an earlier run
    (path / "Level_0").mkdir(parents=True)
    hi = FIRE_LO + FIRE_N * FIRE_CELL
    (path / "Header").write_text(
        f"HyperCLaw-V1.1\n{len(names)}\n" + "".join(n + "\n" for n in names)
        + f"3\n{time!r}\n0\n{FIRE_LO!r} {FIRE_LO!r} 0 \n{hi!r} {hi!r} 1 \n\n"
        + f"((0,0,0) ({FIRE_N - 1},{FIRE_N - 1},0) (0,0,0)) \n0 \n"
        + f"{FIRE_CELL!r} {FIRE_CELL!r} 1 \n0\n0\n")
    h = FIRE_N // 2
    boxes = [((0, 0), (h - 1, h - 1)), ((h, 0), (FIRE_N - 1, h - 1)),
             ((0, h), (h - 1, FIRE_N - 1)), ((h, h), (FIRE_N - 1, FIRE_N - 1))]
    raw, offsets = b"", []
    for (i0, j0), (i1, j1) in boxes:
        offsets.append(len(raw))
        raw += (f"FAB ((4, (32 8 23 0 1 9 0 127)),(4, (4 3 2 1)))"
                f"(({i0},{j0},0) ({i1},{j1},0) (0,0,0)) {len(names)}\n").encode()
        raw += np.stack([fields[n][j0:j1 + 1, i0:i1 + 1] for n in names]).astype("<f4").tobytes()
    (path / "Level_0" / "Cell_D_00000").write_bytes(raw)
    (path / "Level_0" / "Cell_H").write_text(
        f"1\n1\n{len(names)}\n0\n({len(boxes)} 0\n"
        + "".join(f"(({a[0]},{a[1]},0) ({b[0]},{b[1]},0) (0,0,0))\n" for a, b in boxes)
        + ")\n" + "".join(f"FabOnDisk: Cell_D_00000 {o}\n" for o in offsets))


def flare(out):
    # class of grid cell (i from the west, j from the south): (3 i + j) mod 4
    j, i = np.mgrid[NX - 1:-1:-1, 0:NX]          # north row first
    want = (3 * i + j) % 4
    on = (0.0, *FRACTIONS)                       # the lower edge of each class
    inside = (0.125, 0.375, 0.625, 0.875)
    f = np.full((FIRE_N, FIRE_N), inside[3])     # fire rows from the south
    w0 = np.full(f.shape, 2.0)
    k0 = int((0.0 - FIRE_LO) / FIRE_CELL)        # first fire cell over the grid
    for r in range(NX):
        for c in range(NX):
            k = want[NX - 1 - r, c]              # r counts from the south here
            sub = np.full(16, inside[(k + 1) % 4])
            sub[:5], sub[5:10] = on[k], inside[k]
            jj, ii = k0 + 4 * r, k0 + 4 * c
            f[jj:jj + 4, ii:ii + 4] = sub.reshape(4, 4)
            if k == 0:                           # class 0 on its edge: no fuel at all
                w = w0[jj:jj + 4, ii:ii + 4].reshape(16)
                w[:5] = 0.0
                w0[jj:jj + 4, ii:ii + 4] = w.reshape(4, 4)
    phi = np.where(f > 0.0, -1.0, 1.0)
    fire_plotfile(out / "plt_fire_00000", {"fire_phi": phi, "fire_fuel_load": w0}, 0.0)
    fire_plotfile(out / "plt_fire_00480", {"fire_phi": phi, "fire_fuel_load": w0 * (1.0 - f)},
                  480.0)
    return want, ["--source", "flare", "--initial", str(out / "plt_fire_00000"),
                  "--offset", repr(X0), repr(Y0), "--thresholds", *map(repr, FRACTIONS)]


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
    want, opts = {"mtbs": mtbs, "dnbr": dnbr, "flare": flare}[mode](out)
    src = out / ("plt_fire_00480" if mode == "flare" else "source.tif")
    cmd = [sys.executable, str(tools / "prepare_burn.py"), "--crs", CRS,
           "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NX), "--cell", repr(CELL),
           "--out", str(out / "out"), "--severity", str(src), *opts]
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
