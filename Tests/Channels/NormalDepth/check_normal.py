#!/usr/bin/env python3
"""Compare the last plotfile of a run of inputs_normal with the uniform flow
of its case (normal.py).

    check_normal.py <case> --first <i> --last <i> --depth <bound>
                    --discharge <bound> [--floodplain <bound>] --steady <bound>

Over the cells first to last along the channel (counted from the inlet,
0-based) it checks, against the bounds of Tests/Channels/ChannelsTests.cmake
(the measured errors with a margin):

  - the depth H over the channel bed, |H / H_n - 1| below --depth;
  - the discharge of the channel, |Q / Q_c(H_n) - 1| below --discharge;
  - in bank, a dry floodplain in every cell;
  - over the bank (--floodplain), the depth of the floodplain of the three
    rows, |h / (H_n - D) - 1|, and its unit discharge along the channel,
    |hu / q(H_n - D) - 1|, below that bound: the floodplain of the channel
    row carries the unit discharge of the other two rows (its mass crosses
    DX - W of a face, its momentum is that of a unit width);
  - the largest change of H between the last two plotfiles, below --steady
    (m), so that the run has reached its steady state.

The errors are printed, so that the measured numbers can be read from the
test log.
"""
import argparse
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import check_plotfile as cp  # noqa: E402
import normal as nm  # noqa: E402


def read(plotfile):
    h = cp.read_header(plotfile / "Header")
    _, fod = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plotfile / "Level_0", fod)
    return h, {v: {ij: c[k] for ij, c in cells.items()} for k, v in enumerate(h["vars"])}


def main():
    a = argparse.ArgumentParser()
    a.add_argument("case", choices=list(nm.CASES))
    a.add_argument("--first", type=int, required=True)
    a.add_argument("--last", type=int, required=True)
    a.add_argument("--depth", type=float, required=True)
    a.add_argument("--discharge", type=float, required=True)
    a.add_argument("--floodplain", type=float)
    a.add_argument("--steady", type=float, required=True)
    args = a.parse_args()
    c = nm.CASES[args.case]
    over = c["nf"] is not None
    if over != (args.floodplain is not None):
        sys.exit("check_normal: --floodplain is given with the over-bank case, and only then")
    N = c["n"]
    if not 0 <= args.first <= args.last < N:
        sys.exit(f"check_normal: --first and --last must be cells 0 to {N - 1}")

    files = sorted(Path(".").glob("normal?????"))
    if len(files) < 2:
        sys.exit(f"check_normal: found {len(files)} plotfile(s) normal?????, two are needed")
    head, f = read(files[-1])
    _, g = read(files[-2])
    along_x = c["axis"] == "x"
    if (head["domain_hi"][0] + 1, head["domain_hi"][1] + 1) != ((N, 3) if along_x else (3, N)):
        sys.exit("check_normal: the grid is not that of the case")

    def cell(i, j=1):
        return (i, j) if along_x else (j, i)

    along = "discharge_x" if along_x else "discharge_y"
    across = "discharge_y" if along_x else "discharge_x"
    Hn = nm.normal_depth(args.case)
    Qn = nm.q_channel(c, Hn)
    cells = range(args.first, args.last + 1)
    bad = []
    for i in range(N):
        for k in ("channel_depth", "channel_discharge"):
            if not math.isfinite(f[k][cell(i)]):
                sys.exit(f"check_normal: cell {i}: {k} {f[k][cell(i)]} is not finite")
    e_H = max(abs(f["channel_depth"][cell(i)] / Hn - 1.0) for i in cells)
    e_Q = max(abs(f["channel_discharge"][cell(i)] / Qn - 1.0) for i in cells)
    print(f"check_normal: {args.case}: normal depth {Hn:.10g} m, channel discharge {Qn:.10g} m3/s;"
          f" cells {args.first} to {args.last}: depth error {e_H:.3e} (bound {args.depth:g}),"
          f" discharge error {e_Q:.3e} (bound {args.discharge:g})")
    if not e_H <= args.depth:
        bad.append(f"depth error {e_H:.3e} above {args.depth:g}")
    if not e_Q <= args.discharge:
        bad.append(f"discharge error {e_Q:.3e} above {args.discharge:g}")
    if over:
        hn = Hn - c["d"]
        qn = nm.q_floodplain(c, hn)
        e_h = max(abs(f["depth"][cell(i, j)] / hn - 1.0) for i in cells for j in range(3))
        e_q = max(abs(f[along][cell(i, j)] / qn - 1.0) for i in cells for j in range(3))
        print(f"check_normal: floodplain depth {hn:.10g} m, unit discharge {qn:.10g} m2/s:"
              f" depth error {e_h:.3e}, unit discharge error {e_q:.3e}"
              f" (bound {args.floodplain:g})")
        if not e_h <= args.floodplain:
            bad.append(f"floodplain depth error {e_h:.3e} above {args.floodplain:g}")
        if not e_q <= args.floodplain:
            bad.append(f"floodplain unit discharge error {e_q:.3e} above {args.floodplain:g}")
    else:
        wet = [ij for ij, v in f["depth"].items() if v != 0.0]
        if wet:
            bad.append(f"{len(wet)} floodplain cell(s) hold water, such as {wet[0]}")
        for k in (along, across):
            worst = max(abs(v) for v in f[k].values())
            if worst != 0.0:
                bad.append(f"the floodplain holds a {k} of {worst}")
    change = max(abs(f["channel_depth"][cell(i)] - g["channel_depth"][cell(i)]) for i in range(N))
    print(f"check_normal: largest depth change between the last two plotfiles {change:.3e} m")
    if not change <= args.steady:
        bad.append(f"depth still changes by {change:.3e} m (bound {args.steady:g})")
    if bad:
        sys.exit("check_normal: " + "; ".join(bad))
    print("check_normal: OK")


if __name__ == "__main__":
    main()
