#!/usr/bin/env python3
"""Uniform flow in a sub-grid channel on a constant slope (Tests/Channels/
NormalDepth/README.md): the Manning normal depth of the channel, in bank and
over bank. Used by check_normal.py and, run as a script, to write the bed,
channel and hydrograph files of the cases. Python standard library only.

Every case has N cells of size DX along the channel and 3 across it; the
channel runs along the middle row (or column), width W, its bed D below the
floodplain, and both fall with the slope S. In steady uniform flow the
surface falls with S too, and the discharge of the channel is Manning's law
with the hydraulic radius of FLUME's channel, R = W H / (W + 2 H), H the depth
over the channel bed:

    Q_c(H) = (1 / n_c) W H R^(2/3) S^(1/2).

Over the bank, the floodplain holds h = H - D, and its unit discharge is
Manning's law of a wide flow, q(h) = (1 / n_f) h^(5/3) S^(1/2). The
floodplain of the channel cells is DX - W wide across the flow, that of the
other two rows DX, so the whole discharge is

    Q(H) = Q_c(H) + (3 DX - W) q(H - D).

  inbank_x   60 cells of 10 m along x, S = 2e-4, W = 5 m, D = 4 m,
             n_c = 0.03, Q = 10 m3/s: the normal depth solves Q_c(H) = Q
             (bisection).
  inbank_y   the same along y.
  coarse     20 cells of 500 m along x, S = 8e-4, W = 50 m, D = 10 m,
             n_c = 0.035, Q = 50 m3/s: the bed falls by S DX / H = 0.35 of
             the depth from one cell to the next, the coarse cells of a
             river model.
  overbank   as inbank_x with D = 1 m, n_f = 0.03 and H = 1.5 m chosen: the
             channel takes Q_c(H) at its inflow; at the inlet edge the
             floodplain of the channel row takes (DX - W) q(H - D) and each
             of the other two rows DX q(H - D), each through a discharge
             segment of its own; at the outlet edge each row has a
             normal_depth segment, that of the channel row with the slope
             (1 - W / DX)^2 S (middle_slope).
"""
import math
import sys
from pathlib import Path

G = 9.81
Z_TOP = 2.0      # the floodplain bed at the inlet edge, m

CASES = {
    "inbank_x": {"axis": "x", "dx": 10.0, "n": 60, "s": 2.0e-4,
                 "w": 5.0, "d": 4.0, "nc": 0.03, "nf": None, "q": 10.0},
    "inbank_y": {"axis": "y", "dx": 10.0, "n": 60, "s": 2.0e-4,
                 "w": 5.0, "d": 4.0, "nc": 0.03, "nf": None, "q": 10.0},
    "coarse": {"axis": "x", "dx": 500.0, "n": 20, "s": 8.0e-4,
               "w": 50.0, "d": 10.0, "nc": 0.035, "nf": None, "q": 50.0},
    "overbank": {"axis": "x", "dx": 10.0, "n": 60, "s": 2.0e-4,
                 "w": 5.0, "d": 1.0, "nc": 0.03, "nf": 0.03, "H": 1.5},
}


def q_channel(c, H):
    w = c["w"]
    return w * H * (w * H / (w + 2.0 * H)) ** (2.0 / 3.0) * math.sqrt(c["s"]) / c["nc"]


def q_floodplain(c, h):
    """The unit discharge of the floodplain, m2/s."""
    return h ** (5.0 / 3.0) * math.sqrt(c["s"]) / c["nf"] if h > 0.0 else 0.0


def normal_depth(case):
    """The depth H over the channel bed of uniform flow, m."""
    c = CASES[case]
    if "H" in c:
        return c["H"]
    lo, hi = 0.0, 10.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if q_channel(c, mid) < c["q"]:
            lo = mid
        else:
            hi = mid
    H = 0.5 * (lo + hi)
    assert H < c["d"], "the in-bank normal depth must stay below the bank"
    return H


def flows(case):
    """(channel inflow, inflow of each side row, total) in m3/s."""
    c = CASES[case]
    H = normal_depth(case)
    if c["nf"] is None:
        return c["q"], 0.0, c["q"]
    q = q_floodplain(c, H - c["d"])
    return q_channel(c, H), c["dx"] * q, q_channel(c, H) + (3.0 * c["dx"] - c["w"]) * q


def middle_slope(case):
    """The slope of the normal_depth segment of the channel row at the
    outlet: (1 - W / DX)^2 S, so that its face lets out (DX - W) q(h), the
    discharge of the floodplain of that row in uniform flow."""
    c = CASES[case]
    return (1.0 - c["w"] / c["dx"]) ** 2 * c["s"]


def floodplain_bed(c, s):
    """The floodplain bed at the distance s along the channel, m."""
    return Z_TOP - c["s"] * s


def centres(c):
    return [(i + 0.5) * c["dx"] for i in range(c["n"])]


def outlet_level(case):
    """The surface elevation of uniform flow at the outlet edge, m."""
    c = CASES[case]
    return floodplain_bed(c, c["n"] * c["dx"]) - c["d"] + normal_depth(case)


def write_case(case, folder):
    c = CASES[case]
    folder = Path(folder)
    ss = centres(c)
    dx, n = c["dx"], c["n"]
    along_x = c["axis"] == "x"
    with open(folder / f"channel_{case}.txt", "w") as f:
        f.write(f"# Normal-depth case {case}: written by normal.py\n"
                "# x (m), y (m), width (m), bed elevation (m)\n")
        for s in ss:
            x, y = (s, 1.5 * dx) if along_x else (1.5 * dx, s)
            f.write(f"{x!r} {y!r} {c['w']!r} {floodplain_bed(c, s) - c['d']!r}\n")
    z = [floodplain_bed(c, s) for s in ss]
    # ESRI ASCII grid: the first row is the top one (largest y).
    with open(folder / f"bed_{case}.asc", "w") as f:
        ncols, nrows = (n, 3) if along_x else (3, n)
        f.write(f"ncols {ncols}\nnrows {nrows}\nxllcorner 0\nyllcorner 0\ncellsize {dx!r}\n")
        if along_x:
            for _ in range(3):
                f.write(" ".join(repr(v) for v in z) + "\n")
        else:
            for v in reversed(z):
                f.write(" ".join([repr(v)] * 3) + "\n")
    if c["nf"] is not None:
        side = flows(case)[1]
        q = q_floodplain(c, normal_depth(case) - c["d"])
        for name, value, what in (("side", side, "one side row"),
                                  ("middle", (dx - c["w"]) * q, "the floodplain of the channel row")):
            with open(folder / f"{name}_{case}.txt", "w") as f:
                f.write(f"# The inflow of {what} of case {case}, m3/s: written by normal.py\n"
                        f"0 {value!r}\n1e9 {value!r}\n")


def main():
    import argparse
    p = argparse.ArgumentParser(description="Write the files of the normal-depth cases")
    p.add_argument("--dir", default=str(Path(__file__).resolve().parent))
    a = p.parse_args()
    for case in CASES:
        write_case(case, a.dir)
        qc, side, total = flows(case)
        print(f"{case}: normal depth {normal_depth(case)!r} m, channel inflow {qc!r},"
              f" side rows {side!r}, total {total!r} m3/s, outlet level {outlet_level(case)!r} m")
        if CASES[case]["nf"] is not None:
            print(f"{case}: slope of the outlet segment of the channel row {middle_slope(case)!r}")


if __name__ == "__main__":
    sys.exit(main())
