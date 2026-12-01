#!/usr/bin/env python3
"""Steady flow through a one-cell contraction (Tests/Channels/Contraction/README.md).

    contraction.py                       write channel_contraction.txt and bed_contraction.asc
    contraction.py --check --discharge <bound> --level <bound> --steady <bound>
                                         check the last two plotfiles of the run directory

The grid is 40 x 3 cells of 10 m. The channel runs along the middle row,
upstream first. It is 9 m wide except cell 20, which is 0.5 m wide, and
its bed falls by S = 1e-4 along x, z_c = -S x at the cell centres (m). The
floodplain bed is 20 m above the channel bed, so the water stays in bank.
The channel takes 1 m3/s at its upstream end and has a level outlet at
2.0 m, and the run starts from the level surface 2.0 m.

In the narrow cell Q / (w H) is about 1 m/s, eighteen times that of the
wide cells, and the step of the channel must be bounded by it (the width
ratio of the time-step bound, Docs/sphinx_doc/theory/Channels.rst). Without
that bound the narrow cell empties. In the steady state:
  - every cell carries the inflow, |Q / 1 - 1| below --discharge. The
    discharge of a cell is its state, not the flux of its faces, and that
    of the narrow cell is off by about 6 %;
  - the surface z_c + H stays within --level (m) of the outlet level.
    Friction over the 400 m of wide channel takes less than 1e-3 m. Both
    faces of the narrow cell have the mean width 4.75 m, so the scheme
    sees the contraction through faces 9.5 times wider than the cell: the
    surface falls by about 6 mm across it, not by the u^2 / (2 g) = 0.05 m
    of a contraction resolved by the grid;
  - every depth H is above half the outlet depth: the narrow cell keeps
    its water;
  - the largest change of H between the last two plotfiles is below
    --steady (m).
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DX = 10.0
NX, NY = 40, 3
SLOPE = 1.0e-4
NARROW = 20
WIDE_W, NARROW_W = 9.0, 0.5
BANK = 20.0
INFLOW = 1.0
LEVEL = 2.0


def channel():
    """(i, j, width, bed) of each channel cell, upstream first."""
    return [(i, 1, NARROW_W if i == NARROW else WIDE_W, -SLOPE * (i + 0.5) * DX)
            for i in range(NX)]


def write():
    rows = channel()
    with open(HERE / "channel_contraction.txt", "w") as f:
        f.write("# One-cell contraction: written by contraction.py\n"
                "# x (m), y (m), width (m), bed elevation (m)\n")
        for i, j, w, zc in rows:
            f.write(f"{(i + 0.5) * DX!r} {(j + 0.5) * DX!r} {w!r} {zc!r}\n")
    with open(HERE / "bed_contraction.asc", "w") as f:
        f.write(f"ncols {NX}\nnrows {NY}\nxllcorner 0\nyllcorner 0\ncellsize {DX!r}\n")
        for _ in range(NY):
            f.write(" ".join(repr(zc + BANK) for _, _, _, zc in rows) + "\n")


def read(pf):
    import check_plotfile as cp
    head = cp.read_header(pf / "Header")
    _, fod = cp.read_cell_h(pf / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(pf / "Level_0", fod)
    return head, {v: {ij: c[k] for ij, c in cells.items()} for k, v in enumerate(head["vars"])}


def check(args):
    sys.path.insert(0, str(HERE.parents[1]))
    files = sorted(Path(".").glob("contraction?????"), key=lambda p: int(p.name[11:]))
    if len(files) < 2:
        sys.exit("contraction: needs two plotfiles contraction?????")
    _, prev = read(files[-2])
    head, f = read(files[-1])
    rows = channel()
    H = [f["channel_depth"][(i, j)] for i, j, _, _ in rows]
    Q = [f["channel_discharge"][(i, j)] for i, j, _, _ in rows]
    for v in H + Q:
        if not math.isfinite(v):
            sys.exit(f"contraction: the channel holds {v}")
    eta = [zc + h for (_, _, _, zc), h in zip(rows, H)]
    e_Q = max(abs(q / INFLOW - 1.0) for q in Q)
    e_eta = max(abs(e - LEVEL) for e in eta)
    h_min = min(H)
    d_H = max(abs(f["channel_depth"][(i, j)] - prev["channel_depth"][(i, j)]) for i, j, _, _ in rows)
    k = NARROW
    print(f"contraction: time {head['time']}; surface around the narrow cell "
          + " ".join(f"{e:.4f}" for e in eta[k - 2:k + 3])
          + "; discharge " + " ".join(f"{q:.4f}" for q in Q[k - 2:k + 3]))
    print(f"contraction: discharge error {e_Q:.3e} (bound {args.discharge:g}),"
          f" surface off the outlet level by {e_eta:.3e} m (bound {args.level:g}),"
          f" smallest depth {h_min:.4f} m, largest depth change {d_H:.3e} m"
          f" (bound {args.steady:g})")
    bad = []
    if not e_Q <= args.discharge:
        bad.append(f"discharge error {e_Q:.3e} above {args.discharge:g}")
    if not e_eta <= args.level:
        bad.append(f"surface off the outlet level by {e_eta:.3e} m, above {args.level:g}")
    if not h_min > 0.5 * LEVEL:
        bad.append(f"smallest depth {h_min:.4f} m, below {0.5 * LEVEL:g}")
    if not d_H <= args.steady:
        bad.append(f"depth change {d_H:.3e} m above {args.steady:g}: not steady")
    if bad:
        sys.exit("contraction: " + "; ".join(bad))
    print("contraction: OK")


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("--check", action="store_true")
    a.add_argument("--discharge", type=float)
    a.add_argument("--level", type=float)
    a.add_argument("--steady", type=float)
    args = a.parse_args()
    if not args.check:
        write()
        return
    if None in (args.discharge, args.level, args.steady):
        sys.exit("contraction: --check needs --discharge, --level and --steady")
    check(args)


if __name__ == "__main__":
    main()
