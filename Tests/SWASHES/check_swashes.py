#!/usr/bin/env python3
"""Check a FLUME run of a SWASHES steady state against its exact solution.

    check_swashes.py <prefix> --case CASE --time T
        --h-l1 R1 --h-max RM --q-max RQ [--shock-cells K] [--steady S]
        [--h-l1-min R0] [--bed-tol-eps E]

The run is a channel along x from 0 to L, two cells across with periodic
sides; Tests/SWASHES/swashes.py gives the exact depth h_ex(x), discharge
q_ex(x) and bed z(x) of each case. The last plotfile of <prefix> (the
largest step) is read and every cell compared at its centre x:

  * the time of the plotfile is T (within 1e-12 T);
  * the bed is z(x) within E epsilons (of the precision of the data;
    default 64) of max(1, |z|): bed_<case>.asc reproduces the exact bed;
  * the two rows hold the same state (within E epsilons of the depth and of
    the discharge scale), and the discharge across is zero to the same bound;
  * the relative L1 error of the depth, sum |h - h_ex| / sum h_ex, is at most
    R1 (and at least R0 with --h-l1-min, to show the bound is not loose);
  * |h - h_ex| / h_ex is at most RM in every cell, except the K cells
    (--shock-cells, default 0) each side of a jump of the exact solution;
  * |q - q_ex| / max q_ex is at most RQ in every cell outside the same band;
  * with --steady S, the depth of every cell has changed by at most S times
    its value since the plotfile before the last: the run is steady.

The numbers measured are printed, so that the bounds in
Tests/SWASHES/SWASHESTests.cmake can be checked against them.
"""
import argparse
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import check_dam_break as cd  # noqa: E402
import swashes as sw  # noqa: E402

# x of the jump of each case that has one.
JUMPS = {
    "bump_shock": lambda: sw.bump_shock_position(sw.BUMPS["bump_shock"]["q"],
                                                 sw.BUMPS["bump_shock"]["h_out"]),
    "short_shock": lambda: 200.0 / 3.0,
}


def plotfiles(prefix):
    pat = re.compile(re.escape(prefix) + r"(\d+)")
    found = sorted((int(m.group(1)), p) for p in Path(".").iterdir()
                   if (m := pat.fullmatch(p.name)) and p.is_dir())
    if not found:
        sys.exit(f"FAIL: no plotfile {prefix}<step> in {Path('.').resolve()}")
    return [p for _, p in found]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    p.add_argument("--case", choices=sw.CASES, required=True)
    p.add_argument("--time", type=float, required=True)
    p.add_argument("--h-l1", type=float, required=True)
    p.add_argument("--h-l1-min", type=float)
    p.add_argument("--h-max", type=float, required=True)
    p.add_argument("--q-max", type=float, required=True)
    p.add_argument("--shock-cells", type=int, default=0)
    p.add_argument("--steady", type=float)
    p.add_argument("--bed-tol-eps", type=float, default=64.0)
    a = p.parse_args()

    files = plotfiles(a.prefix)
    head, cells, real_size = cd.read(files[-1])
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    fails = []
    if abs(head["time"] - a.time) > 1e-12 * a.time:
        fails.append(f"the last plotfile {files[-1]} is at {head['time']} s, not {a.time} s")

    nx = head["domain_hi"][0] + 1
    ny = head["domain_hi"][1] + 1
    L = sw.length(a.case)
    dx = head["dx"][0]
    if ny != 2 or abs(head["prob_hi"][0] - head["prob_lo"][0] - L) > 1e-12 * L:
        sys.exit(f"FAIL: the domain is {nx} x {ny} cells over"
                 f" {head['prob_hi'][0] - head['prob_lo'][0]} m; the case needs 2 cells"
                 f" across and {L} m along x")
    xs = [head["prob_lo"][0] + (i + 0.5) * dx for i in range(nx)]
    z_ex = sw.beds(a.case, xs)
    q_scale = max(abs(sw.discharge(a.case, x)) for x in xs)
    tol = a.bed_tol_eps * eps
    jump = JUMPS[a.case]() if a.case in JUMPS else None

    num = den = 0.0
    h_worst = (0.0, 0.0)
    q_worst = (0.0, 0.0)
    for i, x in enumerate(xs):
        c0, c1 = cells[(i, 0)], cells[(i, 1)]
        h, qx, qy, z = c0[0], c0[1], c0[2], c0[3]
        if abs(z - z_ex[i]) > tol * max(1.0, abs(z_ex[i])):
            fails.append(f"cell {i}: bed {z!r}, the exact bed is {z_ex[i]!r}")
        if (abs(c1[0] - h) > tol * max(1.0, h) or abs(c1[1] - qx) > tol * max(1.0, q_scale)
                or abs(qy) > tol * max(1.0, q_scale) or abs(c1[2]) > tol * max(1.0, q_scale)):
            fails.append(f"cell {i}: the rows differ or the flow crosses: {c0[:3]} {c1[:3]}")
        h_ex = sw.depth(a.case, x)
        num += abs(h - h_ex)
        den += h_ex
        if jump is not None and abs(x - jump) < a.shock_cells * dx:
            continue
        eh = abs(h - h_ex) / h_ex
        eq = abs(qx - sw.discharge(a.case, x)) / q_scale
        if eh > h_worst[0]:
            h_worst = (eh, x)
        if eq > q_worst[0]:
            q_worst = (eq, x)
    l1 = num / den
    print(f"{a.case}: {nx} cells, t = {head['time']} s: depth L1 {l1:.3e}, largest"
          f" {h_worst[0]:.3e} at x = {h_worst[1]:g} m; discharge largest {q_worst[0]:.3e}"
          f" at x = {q_worst[1]:g} m" + (f" (jump at {jump:.4f} m, {a.shock_cells} cells"
                                          " each side left out)" if jump is not None else ""))
    if l1 > a.h_l1:
        fails.append(f"depth L1 error {l1:.3e} above {a.h_l1:g}")
    if a.h_l1_min is not None and l1 < a.h_l1_min:
        fails.append(f"depth L1 error {l1:.3e} below {a.h_l1_min:g}: the bound is loose")
    if h_worst[0] > a.h_max:
        fails.append(f"depth error {h_worst[0]:.3e} at x = {h_worst[1]:g} m above {a.h_max:g}")
    if q_worst[0] > a.q_max:
        fails.append(f"discharge error {q_worst[0]:.3e} at x = {q_worst[1]:g} m above {a.q_max:g}")

    if a.steady is not None:
        if len(files) < 2:
            fails.append("--steady needs two plotfiles")
        else:
            _, prev, _ = cd.read(files[-2])
            ch = max(abs(cells[k][0] - prev[k][0]) / max(cells[k][0], 1e-300) for k in cells)
            print(f"largest relative change of the depth since {files[-2]}: {ch:.3e}")
            if ch > a.steady:
                fails.append(f"the depth still changes by {ch:.3e} (bound {a.steady:g})")

    if fails:
        for f in fails[:20]:
            print("FAIL:", f)
        if len(fails) > 20:
            print(f"FAIL: ... and {len(fails) - 20} more")
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
