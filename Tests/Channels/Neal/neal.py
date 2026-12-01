#!/usr/bin/env python3
"""A rebuild of the second synthetic test of Neal, Schumann and Bates (2012,
supporting information, Figs. S1, S3 and S4; Tests/Channels/Neal/README.md):
a 100 m wide channel down a 10 km by 500 m valley, run on a fine grid that
resolves the channel and on a grid five times coarser with a sub-grid
channel. Writes the beds, the channel file and the hydrograph of the test.
Python standard library only.

    neal.py                      write the files of the test
    neal.py --s03 <file.eps>     also write inflow_s03.txt, the inflow of
                                 Fig. S3a read from the vector paths of the
                                 supplement file wrcr13623-sup-0004-s03.eps
                                 (not in the repository; needs Ghostscript)

From Fig. S1: the valley is 10 km long (x) and 500 m wide (y); the channel
is 100 m wide and runs along y = 200 to 300 m; the water enters at the top
of the channel. From Fig. S4: the bankfull depth is about 4.35 m. The paper
and its supplement give neither the slope, the Manning coefficients, the
cell sizes nor the downstream boundary. This rebuild takes

  - the floodplain bed z = Z0 - S x with S = 8e-4, and the channel bed
    D = 4.35 m below it (Fig. S1's colour bar spans about 35 to 100 m: the
    slope there is not reproduced);
  - n = 0.035 in the channel and on the floodplain, so that the bankfull
    discharge, about 900 m3/s, lies inside the inflows of Fig. S3a and the
    flood goes over the bank;
  - 100 m cells on the fine grid (100 x 5, the channel one row of cells cut
    D into the bed) and 500 m cells with a sub-grid channel (20 x 1);
  - uniform flow at the downstream edge (flume.bc type normal_depth with
    the slope S; the sub-grid channel ends free). A zero-gradient edge
    held the water back on the fine grid.

The test hydrograph (inflow_test.txt) is a shorter flood than Fig. S3a so
that the test runs in seconds: 100 m3/s for 20 000 s from a dry start, a
rise to 1600 m3/s (the largest inflow of Fig. S3a) at 40 000 s, back to
100 m3/s at 80 000 s, and 100 m3/s to the end, 120 000 s.

The control points are the centres of sub-grid cells 0, 9 and 19 on the
channel axis, x = 250, 4750 and 9750 m (Fig. S1: about 400, 4700 and
9650 m), which are also centres of fine cells, so the two grids compare
levels at the same points.
"""
import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LX, LY = 10000.0, 500.0
Y_LO, Y_HI = 200.0, 300.0     # the channel, m
W = Y_HI - Y_LO               # channel width, m
D = 4.35                      # bankfull depth, m (Fig. S4)
S = 8.0e-4                    # bed slope (a choice)
Z0 = 100.0                    # floodplain bed at x = 0, m
N_MANNING = 0.035             # a choice
DX_FINE, DX_SUB = 100.0, 500.0
CONTROL = (250.0, 4750.0, 9750.0)
HYDROGRAPH = ((0.0, 100.0), (20000.0, 100.0), (40000.0, 1600.0), (80000.0, 100.0),
              (120000.0, 100.0))


def floodplain_bed(x):
    return Z0 - S * x


def write_asc(path, dx, rows):
    """rows: the bed of each row, top row (largest y) first."""
    with open(path, "w") as f:
        f.write(f"ncols {len(rows[0])}\nnrows {len(rows)}\nxllcorner 0\nyllcorner 0\n"
                f"cellsize {dx!r}\n")
        for r in rows:
            f.write(" ".join(repr(v) for v in r) + "\n")


def write(folder):
    folder = Path(folder)
    nx, ny = int(LX / DX_FINE), int(LY / DX_FINE)
    xs = [(i + 0.5) * DX_FINE for i in range(nx)]
    rows = []
    for j in reversed(range(ny)):
        y = (j + 0.5) * DX_FINE
        cut = D if Y_LO < y < Y_HI else 0.0
        rows.append([floodplain_bed(x) - cut for x in xs])
    write_asc(folder / "bed_fine.asc", DX_FINE, rows)
    nx = int(LX / DX_SUB)
    xs = [(i + 0.5) * DX_SUB for i in range(nx)]
    write_asc(folder / "bed_subgrid.asc", DX_SUB, [[floodplain_bed(x) for x in xs]])
    with open(folder / "channel_subgrid.txt", "w") as f:
        f.write("# Neal et al. (2012) test 2 rebuild: written by neal.py\n"
                "# x (m), y (m), width (m), bed elevation (m)\n")
        for x in xs:
            f.write(f"{x!r} {0.5 * LY!r} {W!r} {floodplain_bed(x) - D!r}\n")
    with open(folder / "inflow_test.txt", "w") as f:
        f.write("# The inflow of the test, m3/s, linear between the points: written by neal.py\n")
        for t, q in HYDROGRAPH:
            f.write(f"{t!r} {q!r}\n")


def read_s03(eps, folder):
    """The solid line of width 10 (the inflow) of panel (a) of Fig. S3, in
    page units, converted with the axes of the panel: x from 453.805 (t = 0)
    to 1112.97 (t = 1e6 s), y from 2244.16 (Q = 0) to 3634.16 (2000 m3/s)."""
    pdf = Path(folder) / "s03.pdf"
    subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-dCompressPages=false",
                    "-sDEVICE=pdfwrite", f"-sOutputFile={pdf}", str(eps)], check=True)
    text = pdf.read_bytes().decode("latin-1")
    paths, cur, style = [], [], {}
    for line in text.splitlines():
        p = line.split()
        if len(p) == 2 and p[1] == "w":
            style["w"] = p[0]
        elif p[-1:] == ["d"]:
            style["d"] = " ".join(p[:-1])
        elif len(p) == 5 and p[-1] == "K":
            style["K"] = " ".join(p[:-1])
        elif len(p) == 3 and p[2] in ("m", "l"):
            if p[2] == "m" and cur:
                paths.append((dict(style), cur))
                cur = []
            cur.append((float(p[0]), float(p[1])))
        elif p == ["S"] and cur:
            paths.append((dict(style), cur))
            cur = []
    inflow = [pts for st, pts in paths
              if st.get("w") == "10" and st.get("K") == "0 0 0 1"
              and st.get("d", "[ ] 0") == "[ ] 0" and len(pts) > 50
              and min(y for _, y in pts) > 2244.0]
    if len(inflow) != 1:
        sys.exit(f"neal: found {len(inflow)} inflow paths in {eps}, one is expected")
    t0, t1, q0, q1 = 453.805, 1112.97, 2244.16, 3634.16
    with open(Path(folder) / "inflow_s03.txt", "w") as f:
        f.write("# The inflow of Neal et al. (2012) Fig. S3a, m3/s, read from the vector\n"
                "# paths of wrcr13623-sup-0004-s03.eps by neal.py --s03\n")
        for x, y in inflow[0]:
            f.write(f"{(x - t0) / (t1 - t0) * 1e6:.1f} {(y - q0) / (q1 - q0) * 2000.0:.2f}\n")
    pdf.unlink()
    print(f"neal: {len(inflow[0])} points of the inflow written to inflow_s03.txt")


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("--dir", default=str(HERE))
    a.add_argument("--s03", metavar="EPS")
    args = a.parse_args()
    write(args.dir)
    if args.s03:
        read_s03(args.s03, args.dir)


if __name__ == "__main__":
    main()
