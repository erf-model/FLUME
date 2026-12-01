#!/usr/bin/env python3
"""Compare the last plotfile of a run of inputs_pseudo2d with the exact
solution of its SWASHES pseudo-2D case (pseudo2d.py).

    check_pseudo2d.py <case> <beta> --l1 <bound> --max-q <bound>
                      [--steady <bound>] [--skip <metres>]

In the channel cells of the middle row it checks, against the bounds given
by Tests/Channels/ChannelsTests.cmake (the measured errors with a margin):

  - the relative L1 error of the depth, sum |H - h| / sum h, below --l1;
  - the largest error of the discharge, |Q - 20| / 20, below --max-q;
  - with --steady, the largest change of the depth between the last two
    plotfiles, below that bound (m), so that the run has reached its steady
    state;
  - the cells of the other two rows dry, and no discharge on the floodplain.

With --skip, the cells within that distance (m, unstretched) of the jump of
3.5.4 are left out of the L1 error: the numerical jump spreads over a few
cells. The L1 error and the largest discharge error are printed, so that
the measured numbers can be read from the test log.
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import check_plotfile as cp  # noqa: E402
import pseudo2d as p  # noqa: E402


def read(plotfile):
    h = cp.read_header(plotfile / "Header")
    _, fod = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plotfile / "Level_0", fod)
    return h, {v: {ij: c[k] for ij, c in cells.items()} for k, v in enumerate(h["vars"])}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("case", choices=list(p.CASES))
    a.add_argument("beta", type=int)
    a.add_argument("--l1", type=float, required=True)
    a.add_argument("--max-q", type=float, required=True)
    a.add_argument("--steady", type=float)
    a.add_argument("--skip", type=float, default=0.0)
    args = a.parse_args()

    files = sorted(Path(".").glob("p2d?????"))
    if len(files) < (2 if args.steady is not None else 1):
        sys.exit(f"check_pseudo2d: found {len(files)} plotfile(s) p2d?????")
    head, f = read(files[-1])
    xs = p.centres(args.beta)
    n = len(xs)
    if head["domain_hi"][0] + 1 != n or head["domain_hi"][1] != 2:
        sys.exit(f"check_pseudo2d: the grid is not {n} x 3 cells")
    bad = []
    num = den = 0.0
    q_err = 0.0
    for i, x in enumerate(xs):
        h_ex = p.depth(args.case, x)
        if args.case == "jump" and x > p.X_STAR:
            h_ex = p.CASES["jump"]["h"](x)
        H = f["channel_depth"][(i, 1)]
        Q = f["channel_discharge"][(i, 1)]
        if not (math.isfinite(H) and math.isfinite(Q)):
            sys.exit(f"check_pseudo2d: cell {i}: depth {H} or discharge {Q} is not finite")
        q_err = max(q_err, abs(Q - p.Q) / p.Q)
        if args.case == "jump" and abs(x - p.X_STAR) < args.skip:
            continue
        num += abs(H - h_ex)
        den += h_ex
    l1 = num / den
    print(f"check_pseudo2d: {args.case} beta {args.beta}: depth L1 {l1:.3e} (bound {args.l1:g}),"
          f" discharge max {q_err:.3e} (bound {args.max_q:g})")
    if not l1 <= args.l1:
        bad.append(f"depth L1 error {l1:.3e} above {args.l1:g}")
    if not q_err <= args.max_q:
        bad.append(f"discharge error {q_err:.3e} above {args.max_q:g}")
    for (i, j), v in f["depth"].items():
        if j != 1 and v != 0.0:
            bad.append(f"floodplain cell ({i}, {j}) holds {v} m")
    for k in ("discharge_x", "discharge_y"):
        worst = max(abs(v) for v in f[k].values())
        if worst != 0.0:
            bad.append(f"the floodplain holds a {k} of {worst}")
    if args.steady is not None:
        _, g = read(files[-2])
        change = max(abs(f["channel_depth"][(i, 1)] - g["channel_depth"][(i, 1)]) for i in range(n))
        print(f"check_pseudo2d: largest depth change between the last two plotfiles {change:.3e} m")
        if not change <= args.steady:
            bad.append(f"depth still changes by {change:.3e} m (bound {args.steady:g})")
    if bad:
        sys.exit("check_pseudo2d: " + "; ".join(bad))
    print("check_pseudo2d: OK")


if __name__ == "__main__":
    main()
