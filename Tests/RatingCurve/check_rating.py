#!/usr/bin/env python3
"""Check a FLUME run with a normal_depth or rating_curve boundary segment
against a closed form.

    check_rating.py <prefix> --segment NAME --mode MODE
        [--side xlo|xhi|ylo|yhi] [--rtol R] [--rtol-out R] [--tol-eps K]
        [--depth H...] [--unit-discharge Q...]
        [--range A B] [--manning N --bed-slope SB --outlet-slope SO] [--gravity G]
        [--curve FILE]

<prefix> is the plotfile prefix; the last plotfile of the run (the largest
step) is read, and water_balance.txt for the stored volume and the column
out_NAME, the volume that has left through the segment. In every mode
out_NAME must not fall from one line of the log to the next: no water enters
through such a segment. x is the distance of
a cell centre from the side --side, and the normal discharge is the
discharge per unit width along the normal that points out of the domain.

  uniform   The flow is steady and the same along the channel. --depth and
            --unit-discharge give one value, or one for each cell along the
            side (in the order of the cells): the depth of every cell is
            within R (default 1e-3) of its value, the normal discharge
            within R of its value, and the discharge along the side within R
            of the largest normal discharge. Over the last interval of the
            log, the volume that left through the segment per second is the
            sum of the unit discharges times the cell width, within
            --rtol-out (default R). With --tol-eps K the tolerances are K
            machine epsilons (of the precision of the data) in place of R.
            With --range A B only the cells with x in [A, B] are compared.
  profile   Steady flow of q = --unit-discharge on the slope SB with the
            Manning coefficient N, towards a normal_depth segment of slope
            SO. The depth at the face is that of uniform flow on SO,
            h_o = (q N / sqrt(SO))^(3/5), and up the channel it follows the
            equation of gradually varied flow,

              dh/dx = -(SB - N^2 q^2 / h^(10/3)) / (1 - q^2 / (g h^3)),

            x the distance from the side, integrated here by the classical
            Runge-Kutta scheme in steps of 1/64 of a cell. The depth of
            every cell is within R of it and the normal discharge within R
            of q.
  pool      A basin at rest that drains slowly through a rating_curve
            segment (--curve FILE: lines of a surface elevation in m and a
            discharge in m3/s, linear between lines). The surface stays
            level, so with V(e) the sum over the cells of
            max(e - z, 0) * area (z the bed of the plotfile) the stored
            volume follows dV/dt = -Q(e(V)), integrated here by the
            classical Runge-Kutta scheme from the first line of the log in
            steps of at most 0.05 s. On every line of the log the stored
            volume is within R of the volume that has left by the end, and
            out_NAME is the volume at the start less the stored volume
            within --rtol-out (default 1e-9) of the same.
  closed    No water leaves through the segment (the water is at or below
            the first elevation of its curve, so the side is a wall): on
            every line of the log, out_NAME is 0 to within K machine
            epsilons (--tol-eps, default 64) of the stored volume, and the
            largest speed of the plotfile is above --min-speed (default 0),
            so that the water is not simply at rest. With --rtol-out the
            bound is that fraction of the stored volume instead, for a
            curve that passes little.

With --extra-vars the plotfile holds those fields after the five of the
state (for example burn_severity); they are not checked here.
"""
import argparse
import bisect
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "Stage"))
import check_dam_break as cd  # noqa: E402
import check_plotfile as cp  # noqa: E402
import check_stage as cs  # noqa: E402


def read_curve(path):
    """The elevations and discharges of a rating-curve file."""
    e, q = [], []
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].split()
        if line:
            e.append(float(line[0]))
            q.append(float(line[1]))
    return e, q


def curve_value(e, q, level):
    """Q at `level`: 0 at and below the first elevation, linear between lines,
    and on with the last slope above the last."""
    if level <= e[0]:
        return 0.0
    k = min(bisect.bisect_right(e, level), len(e) - 1) - 1
    return q[k] + (level - e[k]) / (e[k + 1] - e[k]) * (q[k + 1] - q[k])


def rk4(f, y, h):
    k1 = f(y)
    k2 = f(y + 0.5 * h * k1)
    k3 = f(y + 0.5 * h * k2)
    k4 = f(y + h * k3)
    return y + h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--segment", required=True)
    p.add_argument("--mode", choices=["uniform", "profile", "pool", "closed"], required=True)
    p.add_argument("--side", choices=["xlo", "xhi", "ylo", "yhi"], default="xhi")
    p.add_argument("--rtol", type=float, default=1e-3)
    p.add_argument("--rtol-out", type=float)
    p.add_argument("--tol-eps", type=float)
    p.add_argument("--depth", type=float, nargs="+")
    p.add_argument("--unit-discharge", type=float, nargs="+")
    p.add_argument("--manning", type=float)
    p.add_argument("--bed-slope", type=float)
    p.add_argument("--outlet-slope", type=float)
    p.add_argument("--gravity", type=float, default=9.81)
    p.add_argument("--curve")
    p.add_argument("--min-speed", type=float, default=0.0)
    p.add_argument("--range", type=float, nargs=2, default=[-math.inf, math.inf])
    p.add_argument("--extra-vars", nargs="+", default=[])
    a = p.parse_args()
    g = a.gravity

    plotfile = cp.last_plotfile(a.prefix)
    h, cells, real_size = cd.read(plotfile, cp.VARS + a.extra_vars)
    print(f"rating: {plotfile}, time {h['time']!r} s")
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    d = 0 if a.side[0] == "x" else 1
    high = a.side.endswith("hi")
    out = 1.0 if high else -1.0
    lo, hi = h["prob_lo"][d], h["prob_hi"][d]
    dx = h["dx"]
    area = dx[0] * dx[1]
    n_side = max(ij[1 - d] for ij in cells) + 1
    log = cs.out_column(a.segment)
    errors = []
    falls = [(t0, t1, o1 - o0) for (t0, _, o0), (t1, _, o1) in zip(log, log[1:]) if o1 < o0]
    if falls:
        t0, t1, low = min(falls, key=lambda f: f[2])
        errors.append(f"out_{a.segment} falls on {len(falls)} of {len(log) - 1} intervals of the "
                      f"log (water entered), by up to {-low!r} m3 from {t0} s to {t1} s")
    print(f"rating: out_{a.segment} falls on {len(falls)} of {len(log) - 1} intervals of the log")
    rtol = a.rtol if a.tol_eps is None else a.tol_eps * eps
    rtol_out = rtol if a.rtol_out is None else a.rtol_out

    def dist(ij):
        centre = lo + (ij[d] + 0.5) * dx[d]
        return (hi - centre) if high else (centre - lo)

    def per_cell(values, name):
        if values is None or len(values) not in (1, n_side):
            sys.exit(f"FAIL: --{name} takes 1 or {n_side} values")
        return values * n_side if len(values) == 1 else values

    if a.mode == "uniform":
        depth = per_cell(a.depth, "depth")
        unit = per_cell(a.unit_discharge, "unit-discharge")
        q_max = max(unit)
        worst_h = worst_q = worst_t = 0.0
        for ij, c in sorted(cells.items()):
            if not a.range[0] <= dist(ij) <= a.range[1]:
                continue
            k = ij[1 - d]
            off_h = abs(c[0] - depth[k]) / depth[k]
            off_q = abs(out * c[1 + d] - unit[k]) / unit[k]
            off_t = abs(c[2 - d]) / q_max
            worst_h, worst_q, worst_t = max(worst_h, off_h), max(worst_q, off_q), max(worst_t, off_t)
            if not off_h <= rtol:
                errors.append(f"cell {ij}: depth {c[0]!r}, expected {depth[k]!r}")
            if not off_q <= rtol:
                errors.append(f"cell {ij}: normal discharge {out * c[1 + d]!r}, expected {unit[k]!r}")
            if not off_t <= rtol:
                errors.append(f"cell {ij}: discharge along the side {c[2 - d]!r}, expected 0")
        if len(log) < 2:
            sys.exit("FAIL: water_balance.txt holds fewer than two lines")
        (t0, _, o0), (t1, _, o1) = log[-2], log[-1]
        rate = (o1 - o0) / (t1 - t0)
        want = sum(unit) * dx[1 - d]
        off_r = abs(rate - want) / want
        if not off_r <= rtol_out:
            errors.append(f"out_{a.segment} grows by {rate!r} m3/s from {t0} s to {t1} s, "
                          f"expected {want!r}")
        print(f"rating: uniform: largest relative departure of the depth {worst_h:.3e}, of the "
              f"normal discharge {worst_q:.3e}, along the side {worst_t:.3e} (tolerance "
              f"{rtol:.3e}); outflow rate {rate!r} m3/s, expected {want!r} "
              f"(off {off_r:.3e}, tolerance {rtol_out:.3e})")

    elif a.mode == "profile":
        if None in (a.manning, a.bed_slope, a.outlet_slope) or a.unit_discharge is None:
            sys.exit("FAIL: --mode profile needs --unit-discharge, --manning, --bed-slope and "
                     "--outlet-slope")
        q, n, sb = a.unit_discharge[0], a.manning, a.bed_slope
        h_o = (q * n / math.sqrt(a.outlet_slope)) ** 0.6
        h_c = (q * q / g) ** (1.0 / 3.0)
        if not h_o > h_c:
            sys.exit(f"FAIL: the depth at the face, {h_o}, is not above the critical depth {h_c}")

        def slope(y):
            return -(sb - n * n * q * q / y ** (10.0 / 3.0)) / (1.0 - q * q / (g * y ** 3))

        sub = 64
        step = dx[d] / sub
        n_normal = max(ij[d] for ij in cells) + 1
        exact = []
        y = h_o
        for k in range(n_normal):
            for _ in range(sub // 2):
                y = rk4(slope, y, step)
            exact.append(y)
            for _ in range(sub // 2):
                y = rk4(slope, y, step)
        worst_h = worst_q = 0.0
        for ij, c in sorted(cells.items()):
            k = round(dist(ij) / dx[d] - 0.5)
            off_h = abs(c[0] - exact[k]) / exact[k]
            off_q = abs(out * c[1 + d] - q) / q
            worst_h, worst_q = max(worst_h, off_h), max(worst_q, off_q)
            if not off_h <= rtol:
                errors.append(f"cell {ij}: depth {c[0]!r}, expected {exact[k]!r}")
            if not off_q <= rtol:
                errors.append(f"cell {ij}: normal discharge {out * c[1 + d]!r}, expected {q!r}")
        print(f"rating: profile: depth at the face {h_o!r} m, at the first cell centre "
              f"{exact[0]!r} m, at the far end {exact[-1]!r} m; largest relative departure of "
              f"the depth {worst_h:.3e}, of the discharge {worst_q:.3e} (tolerance {rtol:.3e})")

    elif a.mode == "closed":
        k_eps = 64.0 if a.tol_eps is None else a.tol_eps
        bound = k_eps * eps if a.rtol_out is None else a.rtol_out
        worst = 0.0
        for t1, stored, left in log:
            off = abs(left) / stored
            worst = max(worst, off)
            if not off <= bound:
                errors.append(f"time {t1}: out_{a.segment} {left!r} m3, expected 0")
        speed = max(math.hypot(c[1], c[2]) / c[0] for c in cells.values() if c[0] > 0.0)
        if not speed > a.min_speed:
            errors.append(f"the largest speed is {speed!r} m/s, not above {a.min_speed}")
        print(f"rating: closed: largest |out_{a.segment}| over the stored volume {worst:.3e} "
              f"(tolerance {bound:.3e}) on {len(log)} lines; largest speed {speed!r} m/s")

    else:
        if a.curve is None:
            sys.exit("FAIL: --mode pool needs --curve")
        ce, cq = read_curve(a.curve)
        beds = sorted(c[3] for c in cells.values())

        # With the beds in rising order and k of them below the level e,
        # V(e) = area * (k e - the sum of those k beds): linear between beds.
        sums = [0.0]
        for z in beds:
            sums.append(sums[-1] + z)
        node = [area * (k * z - sums[k]) for k, z in enumerate(beds)]

        def level_of(v):
            k = bisect.bisect_right(node, v)
            return (v / area + sums[k]) / k

        def rhs(v):
            return -curve_value(ce, cq, level_of(v))

        rtol_out = 1e-9 if a.rtol_out is None else a.rtol_out
        t, v = log[0][0], log[0][1]
        v_start = v
        exact = [v]
        for t1, _, _ in log[1:]:
            steps = max(1, math.ceil((t1 - t) / 0.05))
            for _ in range(steps):
                v = rk4(rhs, v, (t1 - t) / steps)
            t = t1
            exact.append(v)
        drop = v_start - exact[-1]
        if not drop > 0.0:
            sys.exit("FAIL: the closed form loses no water")
        worst = worst_out = 0.0
        for (t1, stored, left), want in zip(log, exact):
            off = abs(stored - want) / drop
            off_out = abs(left - (v_start - stored)) / drop
            worst, worst_out = max(worst, off), max(worst_out, off_out)
            if not off <= rtol:
                errors.append(f"time {t1}: stored volume {stored!r}, expected {want!r}")
            if not off_out <= rtol_out:
                errors.append(f"time {t1}: out_{a.segment} {left!r}, expected "
                              f"{v_start - stored!r}")
        print(f"rating: pool: level {level_of(v_start)!r} m at the start, {level_of(exact[-1])!r} "
              f"m at the end; {drop!r} of {v_start!r} m3 leave; largest departure of the stored "
              f"volume {worst:.3e} of that (tolerance {rtol:.3e}), of out_{a.segment} "
              f"{worst_out:.3e} (tolerance {rtol_out:.3e})")

    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        print(f"FAIL: {len(errors)} departure(s)")
        return 1
    print("rating: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
