#!/usr/bin/env python3
"""Check a run of the weir tests (Tests/Weirs/README.md).

    check_weirs.py <prefix> step --name NAME --crest Z --coefficient C
                   [--direction x|y] [--line L] [--rows T0 T1] [--expect-q Q]
                   [--expect-limit none|quarter] [--dry-depth D]
    check_weirs.py <prefix> stream --crest Z --coefficient C [--expect-q Q]
    check_weirs.py <prefix> rest [--moved NAME...]
    check_weirs.py <prefix> drain --name NAME --crest Z --coefficient C --rows T0 T1
                   [--rtol R]
    check_weirs.py <prefix> volumes --lo V1 --hi V2 [--column NAME=V...] [--rtol R]
                   [--overshoot F]
    check_weirs.py <prefix> crest --name NAME --coefficient C --rows T0 T1
                   --table FILE --interpolation linear|step [--rtol R]
                   [--stops T [--shuts]] [--opens T]
    check_weirs.py <prefix> trigger --name NAME --crest Z --trigger-head H
                   --initial L --rain R [--at-start] [--same-start DIR]
    check_weirs.py <prefix> as-time --name NAME --command COMMAND...

A weir lies on the grid line L (default 8) across the direction given
(default x): between the cells L - 1 (the low side) and L. T0 to T1 are the
cells along the line that hold a face of the weir (default all). The cells of
one side of the line are one basin. In every mode the columns weir_NAME_lo
and weir_NAME_hi of water_balance.txt must sum to 0 on every line, to
round-off, and no depth is below 0.

The law, per metre of crest, with H the higher and T the lower of the two
surfaces over the crest (g = 9.81 m/s2):

    y = max(T, 2 H / 3),   q = C y sqrt(2 g (H - y))   (0 when H <= 0 and
    when the cell of the higher surface is no deeper than --dry-depth,
    default 1e-6 m),
    q <= (H - T) dx / (2 dt).

step: the plotfile at step 1 of a run at first order that starts with still
water, against the law evaluated here from the plotfile at step 0, within
1e-12 (1e-5 in single precision). The cell on the higher side of each face
has lost q dt / dx, the other has gained it, every other cell is as it was,
no cell holds a discharge, and the columns of the weir hold -+ the volume.
dt is the time of the plotfile. With --expect-q the discharge of the law at
the first face, before the limits, must be the value given within 1e-6 of
it: a number worked out by hand from the formula of the one case. With
--expect-limit the limit that acts at the first face must be the one given.

stream: the plotfile at step 1 of inputs_stream with a weir on the line
x = 16 m: water 1 m deep with the velocity (1, 0.5) m/s on the low side and
2 m deep with (-0.5, 0.25) m/s on the high side. The weir passes q from the
high side to the low side. With u2, v2 the velocity of the high side:

    column 16:  h = 2 - dt (2 u2 + q),   velocity (u2, v2) as before,
    column 15:  h = 1 + dt (u1 + q),     discharges u1 + dt (u1 u1 + q u2)
                                         and v1 + dt (u1 v1 + q v2):

the water over the weir carries the velocity of the side it leaves, and the
pressure of one side does not act on the other.

rest: every plotfile holds the depths of the first one and no discharge,
within 1e-12 of the largest depth (1e-5 in single precision), and the weir
columns stay within that of 0 times the area, except those of --moved, which
only have to cancel.

drain: the basin on the low side drains over the weir NAME into the basin on
the high side, whose level stays under the crest plus 2/3 of the head:
q = C (2/3)^(3/2) sqrt(g) H^(3/2), so with b the length of the weir and A
the area of the low-side basin

    dH/dt = -k H^(3/2),   k = C b (2/3)^(3/2) sqrt(g) / A,
    H(t) = (H(0)^(-1/2) + k t / 2)^(-2).

Every plotfile after the first is checked, with H from the mean level of
the basin, within R (default 0.01) of H(0). The weir reads the level of the
cells beside it, which is under the mean level by the drawdown of its own
water (README.md), so the agreement is not to round-off.

volumes: the water of the two basins in the last plotfile and the last
value of the columns weir_NAME_hi against the values given, within R (1e-12
in double precision, 1e-5 in single) of the water of the run (in single
precision the columns may also differ by the water the rounding of the
depths drops, float_drift); and the
surface of the basin that starts higher is not under the other in any
plotfile by more than --overshoot of the first level difference (default
1e-3; mean levels: the water that arrives keeps moving, so the mean levels
pass each other a little before they settle).

crest: the drain case of a weir whose crest is the table FILE in time
(flume.weirs.NAME.crest_file), read here on its own as the docs state it:
the value of the line before (step) or linear between two lines (linear),
the first value before the first line and the last after the last. With L
the level of the low-side basin, from its mean level in the first
plotfile, and V the volume that has crossed,

    dV/dt = C b (2/3)^(3/2) sqrt(g) max(L - Z(t), 0)^(3/2),
    L = L(0) - V / A,

integrated here (classical Runge-Kutta, steps of 1e-3 s, the table entries
on step ends). The column weir_NAME_hi at every line of water_balance.txt
must be within R (default 0.01) of the largest V of the run. With --stops T
the column must not change on any line after the first line at or after
time T (exactly) and must change before T; with --shuts T it must also
change on that first line (a gate that shuts at T: the first stage of the
step that holds T is at its start, before T, and still flows). With
--opens T it must be exactly 0 on every line before time T, above 0 on the
first line at or after it, and that first gain below 0.75 of the gain of
the next line (the step that holds T flows in its second stage only, at
its end, so with about half the water of a whole step). The time at which
the law stops moving water is printed.

trigger: the start of a breach on a head over the crest
(flume.weirs.NAME.breach.trigger_head = H) in still water that rain at R
mm/h raises from the level L, with a weir that moves next to nothing (the
decks give it a discharge coefficient of 1e-6). The surface beside the
weir reaches Z + H at t* = (Z + H - L) / R. From run.out: exactly one line
"FLUME: weir NAME: breach starts at T s (step N)", at the time of the end
of step N, and N is the first step that ends at or after t*. The water the
weir moves can only make the start late; the check holds while that
drawdown beside the weir is small against the rise the step makes past t*.
How far into the step t* falls is printed: in the decks the drawdown is
2.2e-7 m and the rise past t* 5.6e-5 m (0.89 of a step of 6.3e-5 m). A
slow rain or a long t* (a larger drawdown, a smaller rise per step) can
put the start one step late without a fault of the code. With --at-start the head is already reached at
the start: the breach starts at the end of step 1 (the check is made at the
end of each step). With --same-start DIR the start line must also be that of
DIR/run.out, character for character (the same run on other ranks).

as-time: the run is a breach on a head (flume.weirs.NAME.breach.trigger_head)
with a weir that moves water. COMMAND, the same run with
flume.weirs.NAME.breach.time in place of the trigger head, is run in the
folder as_time with breach.time set to the start time of run.out (every
digit), and must give the plotfiles <prefix>NNNNN and water_balance.txt of
the run byte for byte (Tests/DryCells/check_same.py): the crest falls from
the start the trigger found as it does from a given time.

Exit status 0 when every check holds.
"""

import argparse
import math
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

G = 9.81


def plotfiles(prefix):
    runs = sorted(p for p in Path(".").glob(prefix + "[0-9]*") if p.is_dir())
    if not runs:
        sys.exit(f"FAIL: no plotfile {prefix}NNNNN in {Path('.').resolve()}")
    return runs


class Plot:
    """One plotfile: time, cells {(i, j): values}, field indices."""

    def __init__(self, plotfile):
        head = cp.read_header(plotfile / "Header")
        _, fabs = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
        self.cells, self.real_size = cp.read_cell_data(plotfile / "Level_0", fabs)
        if head["dx"][:2] != [1.0, 1.0]:
            sys.exit(f"FAIL: {plotfile}: the checks want cells of 1 m")
        self.name = plotfile
        self.time = head["time"]
        names = head["vars"]
        self.h, self.qx, self.qy, self.z = (names.index(n) for n in (
            "depth", "discharge_x", "discharge_y", "bed_elevation"))
        for (i, j), v in sorted(self.cells.items()):
            if not v[self.h] >= 0.0:
                sys.exit(f"FAIL: {plotfile}: depth {v[self.h]!r} in cell ({i}, {j})")

    def sides(self, direction, line):
        """Water (m3), area (m2) and mean bed (m) of the low and the high side."""
        out = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        for (i, j), v in sorted(self.cells.items()):
            n = i if direction == "x" else j
            s = out[0 if n < line else 1]
            s[0] += v[self.h]
            s[1] += 1.0
            s[2] += v[self.z]
        for s in out:
            s[2] /= s[1]
        return out


def balance():
    """The columns of water_balance.txt: {name: [values]}."""
    names = None
    rows = []
    for line in Path("water_balance.txt").read_text().splitlines():
        if line.startswith("# step"):
            names = line[2:].split()
        elif line and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    if names is None or not rows:
        sys.exit("FAIL: water_balance.txt has no column line or no values")
    return {n: [r[k] for r in rows] for k, n in enumerate(names)}


def close(what, got, want, tol):
    ok = abs(got - want) <= tol
    print(f"{'ok  ' if ok else 'FAIL'} {what}: {got!r}, expected {want!r} within {tol:.3g}")
    return ok


def columns_cancel(log, real_size, scale):
    """The two columns of every weir sum to 0 on every line."""
    los = sorted(c for c in log if c.startswith("weir_") and c.endswith("_lo"))
    if not los:
        print("FAIL water_balance.txt has no column weir_NAME_lo")
        return False
    ok = True
    for c in los:
        other = c[:-2] + "hi"
        if other not in log:
            print(f"FAIL water_balance.txt has no column {other}")
            return False
        tol = (1e-13 if real_size == 8 else 1e-4) * scale
        worst = max(abs(a + b) for a, b in zip(log[c], log[other]))
        ok &= close(f"largest |{c} + {other}|, m3", worst, 0.0, tol)
    return ok


def law(head, tail, coefficient):
    if not head > 0.0 or not tail < head:
        return 0.0
    y = max(tail, 2.0 * head / 3.0)
    return coefficient * y * math.sqrt(2.0 * G * (head - y))


def limited(q, head, tail, dt, faces=1):
    """The discharge after the limits of a step, and the name of the one that acts.

    Cells of 1 m; `faces` is the larger number of weir faces of the two cells."""
    if not q > 0.0:
        return 0.0, "none"
    quarter = 0.25 * (head - tail) / dt / faces
    return (q, "none") if q <= quarter else (quarter, "quarter")


def check_step(a):
    runs = plotfiles(a.prefix)
    if len(runs) != 2:
        sys.exit(f"FAIL: {runs}: the check wants the plotfiles of steps 0 and 1")
    p0, p1 = Plot(runs[0]), Plot(runs[1])
    dt = p1.time
    if not dt > 0.0:
        sys.exit(f"FAIL: {runs[1]}: time {dt!r}")
    rtol = 1e-12 if p1.real_size == 8 else 1e-5
    nt = max(c[1 if a.direction == "x" else 0] for c in p0.cells) + 1
    t0, t1 = a.rows if a.rows else (0, nt - 1)

    def cell(n, t):
        return (n, t) if a.direction == "x" else (t, n)

    change = {}
    volume = 0.0
    ok = True
    for t in range(t0, t1 + 1):
        lo, hi = cell(a.line - 1, t), cell(a.line, t)
        vl, vh = p0.cells[lo], p0.cells[hi]
        head_lo = vl[p0.h] - (a.crest - vl[p0.z])
        head_hi = vh[p0.h] - (a.crest - vh[p0.z])
        head, tail = max(head_lo, head_hi), min(head_lo, head_hi)
        up = vl if head_lo > head_hi else vh
        q_law = law(head, tail, a.coefficient) if up[p0.h] > a.dry_depth else 0.0
        q, limit = limited(q_law, head, tail, dt, 2 if t in a.two_faces else 1)
        if t in a.two_faces:
            print(f"row {t}: two weir faces, {q!r} m2/s")
        if t == t0:
            print(f"step {dt!r} s, head {head!r} m, tail water {tail!r} m, law {q_law!r} m2/s,"
                  f" after the limits {q!r} m2/s (limit: {limit})")
            if a.expect_q is not None:
                ok &= close("discharge of the law, m2/s", q_law, a.expect_q,
                            1e-6 * abs(a.expect_q))
            if a.expect_limit is not None and limit != a.expect_limit:
                print(f"FAIL the limit that acts is {limit}; the test is for {a.expect_limit}")
                ok = False
        sign = 1.0 if head_lo > head_hi else -1.0  # towards higher coordinates
        change[lo] = -sign * q * dt
        change[hi] = sign * q * dt
        volume += sign * q * dt
    worst = [0.0, 0.0]
    for c, v in sorted(p1.cells.items()):
        h0 = p0.cells[c][p0.h]
        if c in change:
            ok &= close(f"depth of cell {c}, m", v[p1.h], h0 + change[c], rtol * 3.0)
        else:
            worst[0] = max(worst[0], abs(v[p1.h] - h0))
        worst[1] = max(worst[1], abs(v[p1.qx]), abs(v[p1.qy]))
    ok &= close("largest change of depth in the other cells, m", worst[0], 0.0, rtol * 3.0)
    ok &= close("largest discharge, m2/s", worst[1], 0.0, rtol * 30.0)
    log = balance()
    ok &= columns_cancel(log, p1.real_size, len(p1.cells))
    col = f"weir_{a.name}_hi"
    if col not in log:
        print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
        return False
    ok &= close(col + ", m3", log[col][-1], volume, rtol * 3.0 * max(1.0, abs(volume)))
    return ok


def check_stream(a):
    runs = plotfiles(a.prefix)
    if len(runs) != 2:
        sys.exit(f"FAIL: {runs}: the check wants the plotfiles of steps 0 and 1")
    p = Plot(runs[1])
    dt = p.time
    rtol = 1e-12 if p.real_size == 8 else 1e-5
    u1, v1, u2, v2 = 1.0, 0.5, -0.5, 0.25
    q = law(2.0 - a.crest, 1.0 - a.crest, a.coefficient)
    ok = True
    if a.expect_q is not None:
        ok &= close("discharge of the law, m2/s", q, a.expect_q, 1e-6 * abs(a.expect_q))
    if limited(q, 2.0 - a.crest, 1.0 - a.crest, dt)[1] != "none" or not q > 0.0:
        sys.exit(f"FAIL: the check wants a discharge the limits leave alone; q is {q!r}")
    print(f"step {dt!r} s, discharge {q!r} m2/s")
    h_hi = 2.0 - dt * (2.0 * u2 + q)
    h_lo = 1.0 + dt * (u1 + q)
    tol = rtol * 6.0
    for j in range(8):
        w = p.cells[(16, j)]
        ok &= close(f"depth of cell (16, {j}), m", w[p.h], h_hi, tol)
        ok &= close("its discharge in x, m2/s", w[p.qx], u2 * h_hi, tol)
        ok &= close("its discharge in y, m2/s", w[p.qy], v2 * h_hi, tol)
        w = p.cells[(15, j)]
        ok &= close(f"depth of cell (15, {j}), m", w[p.h], h_lo, tol)
        ok &= close("its discharge in x, m2/s", w[p.qx], u1 + dt * (u1 * u1 + q * u2), tol)
        ok &= close("its discharge in y, m2/s", w[p.qy], v1 + dt * (u1 * v1 + q * v2), tol)
    log = balance()
    ok &= columns_cancel(log, p.real_size, len(p.cells))
    ok &= close("weir_w_hi, m3", log["weir_w_hi"][-1], -q * 8.0 * dt, tol)
    return ok


def check_rest(a):
    runs = plotfiles(a.prefix)
    if len(runs) < 2:
        sys.exit(f"FAIL: {len(runs)} plotfile(s); the check wants at least 2")
    p0 = Plot(runs[0])
    scale = max(v[p0.h] for v in p0.cells.values())
    tol = (1e-12 if p0.real_size == 8 else 1e-5) * scale
    ok = True
    for run in runs[1:]:
        p = Plot(run)
        dh = max(abs(v[p.h] - p0.cells[c][p0.h]) for c, v in p.cells.items())
        dq = max(max(abs(v[p.qx]), abs(v[p.qy])) for v in p.cells.values())
        ok &= close(f"largest change of depth at {p.time:.6g} s, m", dh, 0.0, tol)
        ok &= close(f"largest discharge at {p.time:.6g} s, m2/s", dq, 0.0, tol)
    log = balance()
    ok &= columns_cancel(log, p0.real_size, len(p0.cells))
    for c in sorted(log):
        if c.startswith("weir_") and c.endswith("_hi") and c[5:-3] not in a.moved:
            worst = max(abs(x) for x in log[c])
            ok &= close(f"largest |{c}|, m3", worst, 0.0, tol * len(p0.cells))
    return ok


def check_drain(a):
    rtol = a.rtol if a.rtol is not None else 0.01
    runs = plotfiles(a.prefix)
    if len(runs) < 4:
        sys.exit(f"FAIL: {len(runs)} plotfiles; the check wants at least 4")
    width = a.rows[1] - a.rows[0] + 1
    ok = True
    worst = 0.0
    h0 = k = v0 = None
    real_size = 8
    for run in runs:
        p = Plot(run)
        real_size = p.real_size
        (w_lo, a_lo, z_lo), (w_hi, a_hi, z_hi) = p.sides(a.direction, a.line)
        head = z_lo + w_lo / a_lo - a.crest
        tail = z_hi + w_hi / a_hi - a.crest
        if h0 is None:
            h0, v0 = head, w_lo + w_hi
            k = a.coefficient * width * (2.0 / 3.0) ** 1.5 * math.sqrt(G) / a_lo
            continue
        want = (h0 ** -0.5 + 0.5 * k * p.time) ** -2
        worst = max(worst, abs(head - want) / h0)
        ok &= close(f"head over the crest at {p.time:.6g} s, m", head, want, rtol * h0)
        if not tail < 2.0 * head / 3.0:
            print(f"FAIL at {p.time:.6g} s the tail water drowns the weir: not the case"
                  " of the check")
            ok = False
        ok &= close(f"water of the two basins at {p.time:.6g} s, m3", w_lo + w_hi, v0,
                    (1e-12 if real_size == 8 else 1e-4) * v0)
    print(f"largest error of the head: {worst:.3e} of its first value")
    log = balance()
    ok &= columns_cancel(log, real_size, v0)
    # What the weir counts is what the low-side basin has lost.
    col = f"weir_{a.name}_hi"
    lost = Plot(runs[0]).sides(a.direction, a.line)[0][0] \
        - Plot(runs[-1]).sides(a.direction, a.line)[0][0]
    ok &= close(col + ", m3", log[col][-1], lost, (1e-12 if real_size == 8 else 1e-4) * v0)
    return ok


def float_drift(log, real_size, cells, h_max):
    """In single precision, the allowance for the water a structure column
    may differ by from the water the cells have exchanged, m3 (0 in double
    precision). Each step rounds the depth of a cell to a float: a change
    below the rounding of the depth is lost from the state, but the column,
    summed from the fluxes in double precision, counts it. At second order
    the two stages and their average round three times, up to one ulp of the
    depth, h_max 2^-23, per step. Near rest a current or a level difference
    of an ulp can carry water across a line in every step that the cells
    never take, so the allowance is the number of steps times the cells on
    one side of the structure times h_max 2^-23 times the cell area (1 m2).
    It is not a strict bound: every cell of a basin rounds, not only those
    beside the line; the level runs drift by a fifth to a third of it, and
    it stays below 2e-3 of the water that crosses."""
    if real_size == 8:
        return 0.0
    return log["step"][-1] * cells * h_max * 2.0 ** -23


def check_volumes(a):
    runs = plotfiles(a.prefix)
    first = None
    ok = True
    for run in runs:
        p = Plot(run)
        (w_lo, a_lo, z_lo), (w_hi, a_hi, z_hi) = p.sides(a.direction, a.line)
        diff = (z_lo + w_lo / a_lo) - (z_hi + w_hi / a_hi)
        if first is None:
            first = diff
        elif diff * first < -a.overshoot * first * first:
            print(f"FAIL at {p.time:.6g} s the level difference is {diff!r} m; it started"
                  f" at {first!r} m: the surfaces have passed each other by more than"
                  f" {a.overshoot} of it")
            ok = False
    rtol = a.rtol if a.rtol is not None else (1e-12 if p.real_size == 8 else 1e-5)
    tol = rtol * (w_lo + w_hi)
    ok &= close("water of the low side, m3", w_lo, a.lo, tol)
    ok &= close("water of the high side, m3", w_hi, a.hi, tol)
    log = balance()
    ok &= columns_cancel(log, p.real_size, w_lo + w_hi)
    # The faces of the weir, one per cell along it; a culvert has one cell
    # at each end.
    rows = max(c[1 if a.direction == "x" else 0] for c in p.cells) + 1
    h_max = max(v[p.h] for v in Plot(runs[0]).cells.values())
    col_tol = tol + float_drift(log, p.real_size, rows, h_max)
    for item in a.column:
        name, value = item.split("=")
        col = f"weir_{name}_hi"
        if col not in log:
            print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
            return False
        ok &= close(col + ", m3", log[col][-1], float(value), col_tol)
    for name, value, share_rtol in a.share:
        if name not in log:
            print(f"FAIL water_balance.txt has no column {name}: {sorted(log)}")
            return False
        cells = 1 if name.startswith("culvert_") else rows
        ok &= close(name + ", m3", log[name][-1], float(value),
                    float(share_rtol) * abs(float(value))
                    + float_drift(log, p.real_size, cells, h_max))
    if a.sum:
        *names, value = a.sum
        missing = [c for c in names if c not in log]
        if missing:
            print(f"FAIL water_balance.txt has no column {missing}: {sorted(log)}")
            return False
        ok &= close(" + ".join(names) + ", m3", sum(log[c][-1] for c in names), float(value),
                    col_tol)
    return ok


def read_crest_table(path):
    times, values = [], []
    for line in Path(path).read_text().splitlines():
        line = line.split("#")[0].split()
        if line:
            times.append(float(line[0]))
            values.append(float(line[1]))
    return times, values


def crest_at(t, times, values, mode):
    if t <= times[0]:
        return values[0]
    if t >= times[-1]:
        return values[-1]
    k = max(i for i in range(len(times)) if times[i] <= t)
    if mode == "step":
        return values[k]
    f = (t - times[k]) / (times[k + 1] - times[k])
    return values[k] + f * (values[k + 1] - values[k])


def check_crest(a):
    rtol = a.rtol if a.rtol is not None else 0.01
    times, values = read_crest_table(a.table)
    runs = plotfiles(a.prefix)
    p0 = Plot(runs[0])
    (w_lo, a_lo, z_lo), _ = p0.sides(a.direction, a.line)
    level0 = z_lo + w_lo / a_lo
    width = a.rows[1] - a.rows[0] + 1
    k = a.coefficient * width * (2.0 / 3.0) ** 1.5 * math.sqrt(G)
    log = balance()
    col = f"weir_{a.name}_hi"
    if col not in log:
        sys.exit(f"FAIL: water_balance.txt has no column {col}")
    t_log, v_log = log["time"], log[col]

    def rate(t, v):
        head = level0 - v / a_lo - crest_at(t, times, values, a.interpolation)
        return k * max(head, 0.0) ** 1.5

    # The volume of the law at the times of the log, from t = 0. Steps of
    # at most 1e-3 s that end on every table entry and every log time.
    marks = sorted(set([t for t in times if 0.0 < t < t_log[-1]] + list(t_log)))
    want = {}
    t, v = 0.0, 0.0
    for m in marks:
        n = max(1, math.ceil((m - t) / 1e-3))
        h = (m - t) / n
        for _ in range(n):
            # A crest that jumps at a table entry t_k: the sub-steps end on
            # t_k, and their last stage, at t_k, already reads the new value
            # (an error of about 1e-5 m3 in these decks).
            k1 = rate(t, v)
            k2 = rate(t + 0.5 * h, v + 0.5 * h * k1)
            k3 = rate(t + 0.5 * h, v + 0.5 * h * k2)
            k4 = rate(t + h, v + h * k3)
            v += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
            t += h
        want[m] = v
    scale = max(abs(x) for x in want.values())
    moving = [m for m in marks if rate(m, want[m]) > 0.0]
    if moving:
        print(f"the law moves water until {moving[-1]:.6g} s (last log time with flow)")
    ok = True
    if not scale > 0.0:
        print("FAIL the law moves no water: the check says nothing")
        ok = False
    worst = max(abs(vl - want[tl]) for tl, vl in zip(t_log, v_log))
    ok &= close(f"largest |{col} - law| over {len(t_log)} lines, m3", worst, 0.0, rtol * scale)
    print(f"{col} at the end: {v_log[-1]!r} m3; the law: {want[t_log[-1]]!r} m3")
    if a.stops is not None:
        after = [vl for tl, vl in zip(t_log, v_log) if tl >= a.stops]
        before = [vl for tl, vl in zip(t_log, v_log) if tl < a.stops]
        if not after or len(before) < 2:
            print(f"FAIL the log has no line on one side of {a.stops} s")
            ok = False
        else:
            moved = max(abs(x - after[0]) for x in after)
            ok &= close(f"largest change of {col} from {a.stops} s on, m3", moved, 0.0, 0.0)
            if not before[-1] > before[0]:
                print(f"FAIL {col} does not change before {a.stops} s")
                ok = False
            if a.shuts and not after[0] > before[-1]:
                print(f"FAIL {col} does not change on the step that holds {a.stops} s:"
                      " its first stage, at the start of the step, should still flow")
                ok = False
            elif a.shuts:
                print(f"ok   {col} gains {after[0] - before[-1]!r} m3 on the step that holds"
                      f" {a.stops} s")
    if a.opens is not None:
        before = [vl for tl, vl in zip(t_log, v_log) if tl < a.opens]
        after = [vl for tl, vl in zip(t_log, v_log) if tl >= a.opens]
        if not before or not after:
            print(f"FAIL the log has no line on one side of {a.opens} s")
            ok = False
        else:
            ok &= close(f"largest |{col}| before {a.opens} s, m3",
                        max(abs(x) for x in before), 0.0, 0.0)
            if not after[0] > 0.0:
                print(f"FAIL {col} is {after[0]!r} on the first line at or after {a.opens} s:"
                      " the second stage of that step should read the open crest")
                ok = False
            else:
                print(f"ok   {col} on the first line at or after {a.opens} s: {after[0]!r} m3")
            if len(after) < 2 or not after[0] < 0.75 * (after[1] - after[0]):
                print(f"FAIL the gain on the step that holds {a.opens} s is not below 0.75 of"
                      " the next: only its second stage should read the open crest")
                ok = False
            else:
                print(f"ok   that gain is {after[0] / (after[1] - after[0]):.3f} of the next")
    ok &= columns_cancel(log, p0.real_size, w_lo)
    return ok


def check_trigger(a):
    out = Path("run.out").read_text()
    steps = {int(n): float(t) for n, t in
             re.findall(r"^Step (\d+): time (\S+) s, dt", out, flags=re.M)}
    starts = re.findall(rf"^FLUME: weir {re.escape(a.name)}: breach starts at (\S+) s"
                        r" \(step (\d+)\)", out, flags=re.M)
    if len(starts) != 1:
        print(f"FAIL run.out has {len(starts)} breach start line(s) for weir {a.name}, not 1")
        return False
    t_b, n_b = float(starts[0][0]), int(starts[0][1])
    ok = True
    if a.same_start:
        line = rf"^FLUME: weir {re.escape(a.name)}: breach starts at .*$"
        mine = re.findall(line, out, flags=re.M)
        theirs = re.findall(line, (Path(a.same_start) / "run.out").read_text(), flags=re.M)
        if mine != theirs:
            print(f"FAIL the start line {mine!r} is not that of {a.same_start}: {theirs!r}")
            ok = False
        else:
            print(f"ok   the start line is that of {a.same_start}")
    if a.at_start:
        ok &= close("start step", n_b, 1, 0)
        if 1 in steps:
            ok &= close("start time against the end of step 1, s", t_b, steps[1],
                        1e-8 * max(1.0, t_b))
        return ok
    t_star = (a.crest + a.trigger_head - a.initial) / (a.rain / 3.6e6)
    after = [n for n in sorted(steps) if steps[n] >= t_star]
    if not after:
        print(f"FAIL no step ends at or after t* = {t_star!r} s")
        return False
    first = after[0]
    t_prev = steps.get(first - 1, 0.0)
    print(f"t* = {t_star!r} s; step {first} is the first to end at or after it,"
          f" at {steps[first]!r} s; t* falls at {(t_star - t_prev) / (steps[first] - t_prev):.3f}"
          " of that step")
    if n_b != first:
        print(f"FAIL the breach starts on step {n_b}, not on step {first}")
        ok = False
    else:
        print(f"ok   the breach starts on step {n_b}")
    # The time printed with every digit is that of the end of the step
    # (printed with fewer digits on its Step line).
    if n_b in steps:
        ok &= close("start time against the end of its step, s", t_b, steps[n_b],
                    1e-8 * max(1.0, t_b))
    return ok


def check_as_time(a):
    out = Path("run.out").read_text()
    starts = re.findall(rf"^FLUME: weir {re.escape(a.name)}: breach starts at (\S+) s",
                        out, flags=re.M)
    if len(starts) != 1:
        print(f"FAIL run.out has {len(starts)} breach start line(s) for weir {a.name}, not 1")
        return False
    t_b = starts[0]
    folder = Path("as_time")
    folder.mkdir(exist_ok=True)
    cmd = list(a.command) + [f"flume.weirs.{a.name}.breach.time={t_b}"]
    print("as_time:", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True)
    (folder / "run.out").write_text(r.stdout)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        print(f"FAIL the run with breach.time = {t_b} s ended with {r.returncode}")
        return False
    if "breach to" not in r.stdout:
        print("FAIL the run with breach.time printed no breach")
        return False
    same = Path(__file__).resolve().parent.parent / "DryCells" / "check_same.py"
    r = subprocess.run([sys.executable, str(same), a.prefix, str(folder.resolve()),
                        "--min-dry", "0", "--min-wet", "1"])
    return r.returncode == 0


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("prefix")
    sub = p.add_subparsers(dest="mode", required=True)

    def line(s):
        s.add_argument("--direction", choices=("x", "y"), default="x")
        s.add_argument("--line", type=int, default=8)

    s = sub.add_parser("step")
    line(s)
    s.add_argument("--name", required=True)
    s.add_argument("--crest", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--rows", type=int, nargs=2)
    s.add_argument("--expect-q", type=float)
    s.add_argument("--expect-limit", choices=("none", "quarter"))
    s.add_argument("--two-faces", type=int, nargs="*", default=[],
                   help="rows where a cell of the face has a second weir face")
    s.add_argument("--dry-depth", type=float, default=1e-6)
    s = sub.add_parser("stream")
    s.add_argument("--crest", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--expect-q", type=float)
    s = sub.add_parser("rest")
    s.add_argument("--moved", nargs="*", default=[])
    s = sub.add_parser("drain")
    line(s)
    s.add_argument("--name", required=True)
    s.add_argument("--crest", type=float, required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--rows", type=int, nargs=2, required=True)
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("volumes")
    line(s)
    s.add_argument("--lo", type=float, required=True)
    s.add_argument("--hi", type=float, required=True)
    s.add_argument("--column", nargs="*", default=[])
    s.add_argument("--share", nargs=3, action="append", default=[],
                   metavar=("COLUMN", "VALUE", "RTOL"),
                   help="a column of the water balance, its last value and the relative tolerance")
    s.add_argument("--sum", nargs="+", metavar="COLUMN ... VALUE",
                   help="columns of the water balance and the volume their last values add up to")
    s.add_argument("--rtol", type=float)
    s.add_argument("--overshoot", type=float, default=1e-3)
    s = sub.add_parser("crest")
    line(s)
    s.add_argument("--name", required=True)
    s.add_argument("--coefficient", type=float, required=True)
    s.add_argument("--rows", type=int, nargs=2, required=True)
    s.add_argument("--table", required=True)
    s.add_argument("--interpolation", choices=("linear", "step"), required=True)
    s.add_argument("--rtol", type=float)
    s.add_argument("--stops", type=float)
    s.add_argument("--shuts", action="store_true",
                   help="with --stops: the step that holds the time still flows")
    s.add_argument("--opens", type=float)
    s = sub.add_parser("trigger")
    s.add_argument("--name", required=True)
    s.add_argument("--crest", type=float, required=True)
    s.add_argument("--trigger-head", type=float, required=True)
    s.add_argument("--initial", type=float, required=True)
    s.add_argument("--rain", type=float, required=True, help="mm/h")
    s.add_argument("--at-start", action="store_true")
    s.add_argument("--same-start")
    s = sub.add_parser("as-time")
    s.add_argument("--name", required=True)
    s.add_argument("--command", nargs=argparse.REMAINDER, required=True)
    a = p.parse_args()
    ok = {"step": check_step, "stream": check_stream, "rest": check_rest,
          "drain": check_drain, "volumes": check_volumes, "crest": check_crest,
          "trigger": check_trigger, "as-time": check_as_time}[a.mode](a)
    if not ok:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
