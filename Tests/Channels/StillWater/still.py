#!/usr/bin/env python3
"""Still water over a sub-grid channel (Tests/Channels/StillWater/README.md).

    still.py                     write channel_still.txt and bed_still.asc
    still.py --check <level>     check the last plotfile of the run directory

The grid is 8 x 8 cells of 10 m. The floodplain bed rises with x and y,
z = 3 + 0.02 x + 0.01 y at the cell centres (m). The channel turns twice:
along y = 35 m from x = 5 m to 45 m, up x = 45 m to y = 55 m, then along
y = 55 m to x = 75 m, so that it has faces across x and across y and two
corners. Its width goes from 2 m to 6 m and its bank from 1 m to 3 m below
the floodplain, cell by cell.

Started from the level surface e and walls everywhere, the water must stay
still: in every channel cell the depth H = max(e - z_c, 0) and the
discharge 0, and on the floodplain h = max(e - z, 0) with no discharge,
where z_c is the channel bed (the floodplain water of a channel cell is what
lies above its bank). The three levels of
Tests/Channels/ChannelsTests.cmake are
  3.0 m   in the channel only, some channel cells dry;
  4.0 m   over the bank of some channel cells, the floodplain partly wet;
  6.0 m   over every bank, the floodplain wet everywhere.
The check takes 1e-12 m for the depths and 1e-12 m2/s (m3/s in the
channel) for the discharges: the water may move by round-off only.
--depth-tol and --discharge-tol change them (ChannelsTests.cmake gives a
single-precision build its own).
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DX = 10.0
NX = NY = 8

PATH = [(i, 3) for i in range(0, 5)] + [(4, 4), (4, 5)] + [(i, 5) for i in range(5, 8)]


def floodplain_bed(i, j):
    return 3.0 + 0.02 * (i + 0.5) * DX + 0.01 * (j + 0.5) * DX


def channel():
    """(i, j, width, bed) of each channel cell, upstream first."""
    rows = []
    for k, (i, j) in enumerate(PATH):
        width = 2.0 + 4.0 * k / (len(PATH) - 1)
        bank = 1.0 + 2.0 * ((3 * k) % len(PATH)) / (len(PATH) - 1)
        rows.append((i, j, width, floodplain_bed(i, j) - bank))
    return rows


def write():
    with open(HERE / "channel_still.txt", "w") as f:
        f.write("# Still-water channel: written by still.py\n"
                "# x (m), y (m), width (m), bed elevation (m)\n")
        for i, j, w, zc in channel():
            f.write(f"{(i + 0.5) * DX!r} {(j + 0.5) * DX!r} {w!r} {zc!r}\n")
    with open(HERE / "bed_still.asc", "w") as f:
        f.write(f"ncols {NX}\nnrows {NY}\nxllcorner 0\nyllcorner 0\ncellsize {DX!r}\n")
        for j in reversed(range(NY)):
            f.write(" ".join(repr(floodplain_bed(i, j)) for i in range(NX)) + "\n")


def check(level, depth_tol, discharge_tol):
    sys.path.insert(0, str(HERE.parents[1]))
    import check_plotfile as cp
    files = sorted(Path(".").glob("still?????"))
    if not files:
        sys.exit("still: no plotfile still?????")
    head = cp.read_header(files[-1] / "Header")
    _, fod = cp.read_cell_h(files[-1] / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(files[-1] / "Level_0", fod)
    f = {v: {ij: c[k] for ij, c in cells.items()} for k, v in enumerate(head["vars"])}
    chan = {(i, j): zc for i, j, _, zc in channel()}
    worst = {"channel depth": 0.0, "channel discharge": 0.0, "floodplain depth": 0.0,
             "floodplain discharge": 0.0}
    wet_banks = dry_channel = 0
    for j in range(NY):
        for i in range(NX):
            z = floodplain_bed(i, j)
            h = f["depth"][(i, j)]
            for v in (h, f["discharge_x"][(i, j)], f["discharge_y"][(i, j)]):
                if not math.isfinite(v):
                    sys.exit(f"still: cell ({i}, {j}) holds {v}")
            worst["floodplain depth"] = max(worst["floodplain depth"], abs(h - max(level - z, 0.0)))
            worst["floodplain discharge"] = max(worst["floodplain discharge"],
                                                abs(f["discharge_x"][(i, j)]),
                                                abs(f["discharge_y"][(i, j)]))
            if (i, j) in chan:
                H = f["channel_depth"][(i, j)]
                worst["channel depth"] = max(worst["channel depth"],
                                             abs(H - max(level - chan[(i, j)], 0.0)))
                worst["channel discharge"] = max(worst["channel discharge"],
                                                 abs(f["channel_discharge"][(i, j)]))
                wet_banks += level > z
                dry_channel += level <= chan[(i, j)]
    wet_plain = sum(level > floodplain_bed(i, j) for i in range(NX) for j in range(NY))
    print(f"still: level {level} m at time {head['time']}: {wet_banks} of {len(chan)} channel"
          f" cells over the bank, {dry_channel} dry, {wet_plain} of {NX * NY} cells over the"
          f" floodplain bed; largest errors "
          + ", ".join(f"{k} {v:.3e}" for k, v in worst.items()))
    tol = {k: depth_tol if k.endswith("depth") else discharge_tol for k in worst}
    bad = [f"{k} {v:.3e} above {tol[k]:g}" for k, v in worst.items() if not v <= tol[k]]
    if bad:
        sys.exit("still: " + "; ".join(bad))
    print("still: OK")


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("--check", type=float, metavar="LEVEL")
    a.add_argument("--depth-tol", type=float, default=1.0e-12, metavar="M")
    a.add_argument("--discharge-tol", type=float, default=1.0e-12, metavar="M2/S")
    args = a.parse_args()
    if args.check is None:
        write()
    else:
        check(args.check, args.depth_tol, args.discharge_tol)


if __name__ == "__main__":
    main()
