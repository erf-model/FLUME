#!/usr/bin/env python3
"""Check a run of the two basins of Tests/Culverts (inputs_basins, README.md).

    check_culverts.py <prefix> volumes --low V1 --high V2 [--end1 NAME=V...] [--rtol R]
                      [--rtol-eps E]
    check_culverts.py <prefix> orifice --width B --height D --coefficient C
                      --low-level E1 --high-level E2 [--count N] [--rtol R]
    check_culverts.py <prefix> weir --width B --coefficient C --invert Z
                      --high-level E2 [--rtol R]
    check_culverts.py <prefix> step --name NAME --width B --height D --coefficient C
                      --invert Z --low-level E1 --high-level E2 --end1 I J --end2 I J
                      [--expect-q Q] [--flap-gate]
    check_culverts.py <prefix> stream --width B --height D --coefficient C --invert Z
                      --velocity U V --up I J --down I J
    check_culverts.py <prefix> column --name NAME --value V --rtol R

The low basin is the cells with x < 9 m (72 m2, bed at 0 m), the high basin
those with x > 11 m (40 m2, bed at 1 m); the embankment between them must be
dry in every plotfile. E1 and E2 are the levels of the two basins at the
start, m. In every mode the columns culvert_NAME_end1 and culvert_NAME_end2
of water_balance.txt must sum to 0 on every line, to round-off.

volumes: no depth below 0 in any plotfile; the water of each basin in the
last plotfile, and the last value of
the columns culvert_NAME_end1, against the values given, within R (1e-12 in
double precision, 1e-5 in single) plus E machine epsilons (--rtol-eps,
default 0) of the largest volume. E is for the rounding of the depths,
which every step leaves in the state and, once the levels meet, in the
columns of a culvert that keeps levelling its two cells by a few last
digits: set per case.

orifice: N equal culverts (default 1) with both ends under water for the
whole run (both levels above the top of the barrel). Each passes
Q = C B D sqrt(2 g dE), with dE the level difference, so with A1 and A2 the
areas of the basins

    d(dE)/dt = -N K sqrt(dE),   K = C B D sqrt(2 g) (1/A1 + 1/A2),
    sqrt(dE(t)) = max(sqrt(dE(0)) - N K t / 2, 0):

the levels meet at t = 2 sqrt(dE(0)) / (N K) and stay level. Every plotfile
after the first is checked: dE from the mean levels of the two basins,
within R (default 0.005) of dE(0). The culvert reads the levels of its two
cells, which differ from the mean levels by the drawdown and the mound its
own water makes (README.md), so the agreement is not to round-off.

weir: the high basin drains over the floor of the barrel, at the elevation
Z, into the low basin, whose level stays under the floor: critical flow,
Q = C B (2/3)^(3/2) sqrt(g) H^(3/2), with H the level of the high basin
above the floor, so

    dH/dt = -k H^(3/2),   k = C B (2/3)^(3/2) sqrt(g) / A2,
    H(t) = (H(0)^(-1/2) + k t / 2)^(-2).

Every plotfile after the first is checked, within R (default 0.01) of H(0).

step: the plotfile at step 1 against the discharge law, evaluated here from
the levels E1 and E2 of the start, within 1e-12 (1e-5 in single precision):

    H = max(E1, E2) - Z,  T = min(E1, E2) - Z,
    y = min(max(T, 2 H / 3), D),
    Q = C B y sqrt(2 g (H - max(T, y)))   (0 when H <= 0),
    dh = min(Q dt / A, H, (max(E1, E2) - min(E1, E2)) / 2).

The cell of the higher end has lost dh, the cell of the lower end has gained
it, every other cell is as it was, no cell holds a discharge, and the
columns of the culvert hold -+ dh A. dt is the time of the plotfile. With
--expect-q (also in stream) Q must be the value given, within 1e-6 of it: a
number worked out by hand from the formula of the one case. With
--flap-gate the culvert has a flap gate at end 2: when the level of end 2
is the higher, dh is 0 and nothing moves.

stream: the plotfile at step 1 of inputs_stream (water 2 m deep for
x > 16 m and 1 m deep before, moving at U V everywhere) with a culvert from
the cell --up, in columns 21 to 27, to the cell --down, in columns 5 to 11.
The higher cell has lost dh = Q dt / A and kept its velocity (discharges
U (2 - dh) and V (2 - dh)); the lower cell has gained dh and kept its
discharges (U and V); the other cells of those columns are as they were.

column: the last value of the column culvert_NAME_end1 against V, within R
of V itself (not of the volume of the basins).

In orifice and weir the water of the two basins together is also checked at
every plotfile: as at the start within 1e-12, or within 1e-4 in single
precision, where thousands of steps of the scheme round the stored water by
about 2e-5 of it.

Exit status 0 when every check holds.
"""

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402
from check_balance import read_columns  # noqa: E402

A_LOW, A_HIGH = 72.0, 40.0
Z_LOW, Z_HIGH = 0.0, 1.0
G = 9.81


def read(plotfile, n_cells=128, deck="the 16 x 8 cells of 1 m of inputs_basins"):
    """Time, {(i, j): values}, names of the fields, size of a real."""
    head = cp.read_header(plotfile / "Header")
    _, fabs = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, real_size = cp.read_cell_data(plotfile / "Level_0", fabs)
    if head["dx"][:2] != [1.0, 1.0] or len(cells) != n_cells:
        sys.exit(f"FAIL: {plotfile}: not {deck}")
    return head["time"], cells, head["vars"], real_size


def basins(plotfile):
    """Time, volumes of the low and the high basin (m3), size of a real."""
    t, cells, names, real_size = read(plotfile)
    depth = names.index("depth")
    low = high = 0.0
    for (i, j), v in sorted(cells.items()):
        h = v[depth]
        if not h >= 0.0:
            sys.exit(f"FAIL: {plotfile}: depth {h!r} in cell ({i}, {j})")
        if i <= 8:
            low += h
        elif i >= 11:
            high += h
        elif h != 0.0:
            sys.exit(f"FAIL: {plotfile}: the embankment cell ({i}, {j}) holds {h!r} m of water")
    return t, low, high, real_size


def close(what, got, want, tol):
    ok = abs(got - want) <= tol
    print(f"{'ok  ' if ok else 'FAIL'} {what}: {got!r}, expected {want!r} within {tol:.3g}")
    return ok


def columns_cancel(log, real_size):
    """The two columns of every culvert sum to 0 on every line."""
    ends = sorted(c for c in log if c.startswith("culvert_") and c.endswith("_end1"))
    if not ends:
        print("FAIL water_balance.txt has no column culvert_NAME_end1")
        return False
    ok = True
    for c in ends:
        other = c[:-1] + "2"
        if other not in log:
            print(f"FAIL water_balance.txt has no column {other}")
            return False
        tol = (1e-13 if real_size == 8 else 1e-4) * (A_LOW + A_HIGH)
        worst = max(abs(a + b) for a, b in zip(log[c], log[other]))
        ok &= close(f"largest |{c} + {other}|, m3", worst, 0.0, tol)
    return ok


def check_volumes(a):
    for run in cp.plotfile_dirs(a.prefix):
        # basins() stops on a depth below 0 and on water on the embankment.
        _, low, high, real_size = basins(run)
    rtol = a.rtol if a.rtol is not None else (1e-12 if real_size == 8 else 1e-5)
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    scale = max(A_LOW + A_HIGH, a.low + a.high)
    tol = (rtol + a.rtol_eps * eps) * scale
    worst = max(abs(low - a.low), abs(high - a.high))
    ok = close("low basin, m3", low, a.low, tol)
    ok &= close("high basin, m3", high, a.high, tol)
    log = read_columns()
    ok &= columns_cancel(log, real_size)
    for item in a.end1:
        name, value = item.split("=")
        col = f"culvert_{name}_end1"
        if col not in log:
            print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
            return False
        ok &= close(col + ", m3", log[col][-1], float(value), tol)
        worst = max(worst, abs(log[col][-1] - float(value)))
    print(f"largest difference {worst / (eps * scale):.3g} eps of {scale!r} m3")
    have = [c for c in log if c.startswith("culvert_") and c.endswith("_end1")]
    if len(have) != len(a.end1):
        print(f"FAIL the culvert columns of water_balance.txt are {have}; {len(a.end1)} given")
        ok = False
    return ok


def check_orifice(a):
    rtol = a.rtol if a.rtol is not None else 0.005
    de0 = abs(a.high_level - a.low_level)
    sign = 1.0 if a.high_level > a.low_level else -1.0
    k = a.count * a.coefficient * a.width * a.height * math.sqrt(2.0 * G) \
        * (1.0 / A_LOW + 1.0 / A_HIGH)
    v0 = A_LOW * (a.low_level - Z_LOW) + A_HIGH * (a.high_level - Z_HIGH)
    runs = cp.plotfile_dirs(a.prefix)
    if len(runs) < 4:
        sys.exit(f"FAIL: {len(runs)} plotfiles; the check wants at least 4")
    ok = True
    worst = 0.0
    real_size = 8
    for run in runs[1:]:
        t, low, high, real_size = basins(run)
        de = sign * ((Z_HIGH + high / A_HIGH) - (Z_LOW + low / A_LOW))
        want = max(math.sqrt(de0) - 0.5 * k * t, 0.0) ** 2
        worst = max(worst, abs(de - want) / de0)
        ok &= close(f"level difference at {t:.6g} s, m", de, want, rtol * de0)
        ok &= close(f"water of the two basins at {t:.6g} s, m3", low + high, v0,
                    (1e-12 if real_size == 8 else 1e-4) * v0)
    print(f"largest error of the level difference: {worst:.3e} of its first value;"
          f" the levels meet at {2.0 * math.sqrt(de0) / k:.6g} s")
    ok &= columns_cancel(read_columns(), real_size)
    return ok


def check_weir(a):
    rtol = a.rtol if a.rtol is not None else 0.01
    h0 = a.high_level - a.invert
    k = a.coefficient * a.width * (2.0 / 3.0) ** 1.5 * math.sqrt(G) / A_HIGH
    runs = cp.plotfile_dirs(a.prefix)
    if len(runs) < 4:
        sys.exit(f"FAIL: {len(runs)} plotfiles; the check wants at least 4")
    ok = True
    worst = 0.0
    real_size = 8
    v0 = None
    for run in runs:
        t, low, high, real_size = basins(run)
        if v0 is None:
            v0 = low + high
            continue
        head = Z_HIGH + high / A_HIGH - a.invert
        want = (h0 ** -0.5 + 0.5 * k * t) ** -2
        worst = max(worst, abs(head - want) / h0)
        ok &= close(f"head over the floor at {t:.6g} s, m", head, want, rtol * h0)
        if not Z_LOW + low / A_LOW < a.invert + 2.0 * head / 3.0:
            print(f"FAIL at {t:.6g} s the low basin drowns the outlet: not the case of the check")
            ok = False
        ok &= close(f"water of the two basins at {t:.6g} s, m3", low + high, v0,
                    (1e-12 if real_size == 8 else 1e-4) * v0)
    print(f"largest error of the head: {worst:.3e} of its first value")
    ok &= columns_cancel(read_columns(), real_size)
    return ok


def law(head, tail, width, height, coefficient):
    if not head > 0.0:
        return 0.0
    y = min(max(tail, 2.0 * head / 3.0), height)
    return coefficient * width * y * math.sqrt(2.0 * G * (head - max(tail, y)))


def check_step(a):
    runs = cp.plotfile_dirs(a.prefix)
    dt, cells, names, real_size = read(runs[-1])
    if not dt > 0.0 or len(runs) != 2:
        sys.exit(f"FAIL: {runs}: the check wants the plotfiles of steps 0 and 1")
    rtol = 1e-12 if real_size == 8 else 1e-5
    k_h, k_x, k_y = (names.index(n) for n in ("depth", "discharge_x", "discharge_y"))
    up, down = max(a.low_level, a.high_level), min(a.low_level, a.high_level)
    head, tail = up - a.invert, down - a.invert
    q = law(head, tail, a.width, a.height, a.coefficient)
    ok = True
    if a.expect_q is not None:
        # A number worked out by hand from the formula of the case (the
        # table of the docs), not from law() above.
        ok &= close("discharge of the law, m3/s", q, a.expect_q, 1e-6 * abs(a.expect_q))
    dh = max(min(q * dt, head, 0.5 * (up - down)), 0.0)
    end1, end2 = tuple(a.end1), tuple(a.end2)

    def level0(i):
        return a.low_level if i <= 8 else a.high_level

    def bed(i):
        return Z_LOW if i <= 8 else Z_HIGH

    from1 = level0(end1[0]) >= level0(end2[0])
    if a.flap_gate and not from1:
        # The gate at end 2 shuts against the higher water on its side.
        dh = 0.0
    print(f"step {dt!r} s, discharge {q!r} m3/s, depth moved {dh!r} m"
          f" (Q dt / A = {q * dt!r}, head {head!r}, half the difference {0.5 * (up - down)!r}"
          f"{', flap gate shut' if a.flap_gate and not from1 else ''})")
    change = {end1: -dh if from1 else dh, end2: dh if from1 else -dh}
    worst = [0.0, 0.0]
    for (i, j), v in sorted(cells.items()):
        if 9 <= i <= 10:
            if v[k_h] != 0.0:
                print(f"FAIL the embankment cell ({i}, {j}) holds {v[k_h]!r} m of water")
                ok = False
            continue
        h0 = level0(i) - bed(i)
        if (i, j) in change:
            ok &= close(f"depth of cell ({i}, {j}), m", v[k_h], h0 + change[(i, j)], rtol * 3.0)
        else:
            worst[0] = max(worst[0], abs(v[k_h] - h0))
        worst[1] = max(worst[1], abs(v[k_x]), abs(v[k_y]))
    ok &= close("largest change of depth in the other cells, m", worst[0], 0.0, rtol * 3.0)
    ok &= close("largest discharge, m2/s", worst[1], 0.0, rtol * 3.0)
    log = read_columns()
    ok &= columns_cancel(log, real_size)
    col = f"culvert_{a.name}_end1"
    if col not in log:
        print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
        return False
    ok &= close(col + ", m3", log[col][-1], change[end1], rtol * 3.0)
    return ok


def check_column(a):
    log = read_columns()
    _, _, _, real_size = basins(cp.plotfile_dirs(a.prefix)[-1])
    col = f"culvert_{a.name}_end1"
    if col not in log:
        print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
        return False
    ok = close(col + ", m3", log[col][-1], a.value, a.rtol * abs(a.value))
    return ok & columns_cancel(log, real_size)


def check_stream(a):
    runs = cp.plotfile_dirs(a.prefix)
    dt, cells, names, real_size = read(runs[-1], 256, "the 32 x 8 cells of 1 m of inputs_stream")
    if not dt > 0.0 or len(runs) != 2:
        sys.exit(f"FAIL: {runs}: the check wants the plotfiles of steps 0 and 1")
    rtol = 1e-12 if real_size == 8 else 1e-5
    k_h, k_x, k_y = (names.index(n) for n in ("depth", "discharge_x", "discharge_y"))
    u, v = a.velocity
    head, tail = 2.0 - a.invert, 1.0 - a.invert
    q = law(head, tail, a.width, a.height, a.coefficient)
    pinned = True
    if a.expect_q is not None:
        pinned = close("discharge of the law, m3/s", q, a.expect_q, 1e-6 * abs(a.expect_q))
    dh = q * dt
    if not 0.0 < dh < min(head, 0.5):
        sys.exit(f"FAIL: the check wants a step the limits leave alone; Q dt / A is {dh!r} m")
    print(f"step {dt!r} s, discharge {q!r} m3/s, depth moved {dh!r} m")
    up, down = tuple(a.up), tuple(a.down)
    if not (21 <= up[0] <= 27 and 5 <= down[0] <= 11):
        sys.exit("FAIL: the check wants --up in columns 21 to 27 and --down in columns 5 to 11")
    ok = pinned
    worst = 0.0
    for (i, j), w in sorted(cells.items()):
        if not (5 <= i <= 11 or 21 <= i <= 27):
            continue  # the cells the two steps of level reach
        h0 = 1.0 if i < 16 else 2.0
        if (i, j) == up:
            # The cell keeps its velocity: both discharges fall with the depth.
            ok &= close(f"depth of the higher cell ({i}, {j}), m", w[k_h], h0 - dh, rtol * 3.0)
            ok &= close("its discharge in x, m2/s", w[k_x], u * (h0 - dh), rtol * 3.0)
            ok &= close("its discharge in y, m2/s", w[k_y], v * (h0 - dh), rtol * 3.0)
        elif (i, j) == down:
            # The water arrives with no momentum: the discharges stay.
            ok &= close(f"depth of the lower cell ({i}, {j}), m", w[k_h], h0 + dh, rtol * 3.0)
            ok &= close("its discharge in x, m2/s", w[k_x], u * h0, rtol * 3.0)
            ok &= close("its discharge in y, m2/s", w[k_y], v * h0, rtol * 3.0)
        else:
            worst = max(worst, abs(w[k_h] - h0), abs(w[k_x] - u * h0), abs(w[k_y] - v * h0))
    ok &= close("largest change in the cells away from the steps of level", worst, 0.0, rtol * 3.0)
    return ok & columns_cancel(read_columns(), real_size)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("prefix")
    sub = p.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("volumes")
    s.add_argument("--low", type=float, required=True)
    s.add_argument("--high", type=float, required=True)
    s.add_argument("--end1", nargs="*", default=[])
    s.add_argument("--rtol", type=float)
    s.add_argument("--rtol-eps", type=float, default=0.0)
    s = sub.add_parser("orifice")
    s.add_argument("--width", type=float, required=True)
    s.add_argument("--height", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--low-level", type=float, required=True)
    s.add_argument("--high-level", type=float, required=True)
    s.add_argument("--count", type=int, default=1)
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("weir")
    s.add_argument("--width", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--invert", type=float, required=True)
    s.add_argument("--high-level", type=float, required=True)
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("step")
    s.add_argument("--name", required=True)
    s.add_argument("--width", type=float, required=True)
    s.add_argument("--height", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--invert", type=float, required=True)
    s.add_argument("--low-level", type=float, required=True)
    s.add_argument("--high-level", type=float, required=True)
    s.add_argument("--end1", type=int, nargs=2, required=True)
    s.add_argument("--end2", type=int, nargs=2, required=True)
    s.add_argument("--expect-q", type=float)
    s.add_argument("--flap-gate", action="store_true",
                   help="the culvert has a flap gate at end 2: nothing moves from end 2")
    s = sub.add_parser("stream")
    s.add_argument("--width", type=float, required=True)
    s.add_argument("--height", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--invert", type=float, required=True)
    s.add_argument("--velocity", type=float, nargs=2, required=True)
    s.add_argument("--up", type=int, nargs=2, required=True)
    s.add_argument("--down", type=int, nargs=2, required=True)
    s.add_argument("--expect-q", type=float)
    s = sub.add_parser("column")
    s.add_argument("--name", required=True)
    s.add_argument("--value", type=float, required=True)
    s.add_argument("--rtol", type=float, required=True)
    a = p.parse_args()
    if not getattr(a, "rtol_eps", 0.0) >= 0.0:
        sys.exit(f"FAIL: --rtol-eps must be >= 0, not {a.rtol_eps}")
    ok = {"volumes": check_volumes, "orifice": check_orifice, "weir": check_weir,
          "step": check_step, "stream": check_stream,
          "column": check_column}[a.mode](a)
    if not ok:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
