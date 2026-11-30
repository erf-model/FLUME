#!/usr/bin/env python3
"""Check a run of the bridge tests (Tests/Bridges/README.md).

    check_bridges.py <prefix> step REFERENCE --name NAME --low-chord ZL --high-chord ZH
                     --opening C_O --deck C_W [--line L] [--across x|y] [--expect-q Q]
                     [--expect-w W] [--expect-limit none|quarter] [--two-faces T...]
                     [--moving UN_LO UT_LO UN_HI UT_HI]
    check_bridges.py <prefix> same REFERENCE
    check_bridges.py <prefix> rest
    check_bridges.py <prefix> volumes --lo V1 --hi V2 [--column NAME=V...] [--rtol R]
                     [--sum VALUE COLUMN...]

A bridge lies on the grid line L (default 8) across x, between the cells
L - 1 (the low side) and L, on the whole line. With --across y (step only)
it lies across y: the plotfiles are read with x and y swapped, cells and
discharges, so the same checks apply. The cells of one side of the
line are one basin. In every mode but `same` the columns bridge_NAME_lo and
bridge_NAME_hi of water_balance.txt must sum to 0 on every line, to
round-off, and no depth is below 0.

On a face, with z_f the higher bed of its two cells, D = ZL - z_f the height
of the opening and H and T the higher and the lower surface over z_f
(g = 9.81 m/s2):

    w = min(max((H - D) / (D / 2), 0), 1),
    q_open = C_O y sqrt(2 g (H - max(T, y))),   y = min(max(T, 2 H / 3), D),
    q_deck = C_W y' sqrt(2 g (H' - y')),        y' = max(T', 2 H' / 3),
             with H' = H - (ZH - z_f) and T' = T - (ZH - z_f), 0 when H' <= 0,
    q = min(q_open + q_deck, (H - T) dx / (4 n dt))

(0 when the cell of the higher surface is no deeper than 1e-6 m); n is 2 in
the rows of --two-faces and 1 in the others.

step: the plotfiles at steps 0 and 1 of a run at first order that starts
with still water, against REFERENCE, the directory of the same run without
the bridge. The flux of each face is (1 - w) times that of the scheme plus w
times that of the law, so from rest the cell on the higher side of a face
has changed by (1 - w) times its change in REFERENCE minus w q dt / dx, the
other by (1 - w) times its change plus w q dt / dx, and the discharges of
the two cells are (1 - w) times those of REFERENCE (the pressure of each
side acts on it alone in the law). Every other cell is as in REFERENCE.
Within 1e-12 (1e-5 in single precision). The column bridge_NAME_hi holds
the volume the cells on the high side have gained. With --expect-q the law
at the first face, before the limit, and with --expect-w its weight must be
the values given: numbers worked out by hand from the formulas of the case,
the law to 1e-6 of its value and the weight to 1e-9.

With --moving the basins start with the velocities given, across and along
the line, low basin first, and the check pins them in the plotfile at step
0. On a flat bed with each basin uniform the flux of the scheme on the line
is the same in every row: a cell of the low basin away from the walls gives
it from its change in REFERENCE, F_s = f(U) - dU dx / dt. Each cell of the
line then changes as in REFERENCE plus w dt (F_b - F_s) with the sign of its
side, where the law F_b carries the velocity of the cell the water leaves
and each cell feels the pressure of its own depth; the column holds dt
((1 - w) F_s + w q) per face.

same: every plotfile of the run and of REFERENCE, the same steps, byte for
byte (header and data).

rest: every plotfile holds the depths of the first one and no discharge,
within 1e-12 of the largest depth (1e-5 in single precision), and the bridge
columns stay within that of 0 times the area.

volumes: the water of the two basins in the last plotfile and the last
values of the columns bridge_NAME_hi against the values given, within R
(1e-12 in double precision, 1e-5 in single) of the water of the run. In
single precision the columns may also differ by the water the rounding of
the depths drops (float_drift).

Exit status 0 when every check holds.
"""

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

G = 9.81


def plotfiles(prefix, where=Path(".")):
    runs = sorted(p for p in where.glob(prefix + "[0-9]*") if p.is_dir())
    if not runs:
        sys.exit(f"FAIL: no plotfile {prefix}NNNNN in {where.resolve()}")
    return runs


class Plot:
    """One plotfile: time, cells {(i, j): values}, field indices."""

    def __init__(self, plotfile, transpose=False):
        head = cp.read_header(plotfile / "Header")
        _, fabs = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
        self.cells, self.real_size = cp.read_cell_data(plotfile / "Level_0", fabs)
        if transpose:
            self.cells = {(j, i): v for (i, j), v in self.cells.items()}
        if head["dx"][:2] != [1.0, 1.0]:
            sys.exit(f"FAIL: {plotfile}: the checks want cells of 1 m")
        self.time = head["time"]
        names = head["vars"]
        self.h, self.qx, self.qy, self.z = (names.index(n) for n in (
            "depth", "discharge_x", "discharge_y", "bed_elevation"))
        if transpose:
            self.qx, self.qy = self.qy, self.qx
        for (i, j), v in sorted(self.cells.items()):
            if not v[self.h] >= 0.0:
                sys.exit(f"FAIL: {plotfile}: depth {v[self.h]!r} in cell ({i}, {j})")

    def sides(self, line):
        """Water (m3) of the low and the high side of the grid line x = line."""
        out = [0.0, 0.0]
        for (i, _), v in sorted(self.cells.items()):
            out[0 if i < line else 1] += v[self.h]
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
    """The two columns of every bridge sum to 0 on every line."""
    los = sorted(c for c in log if c.startswith("bridge_") and c.endswith("_lo"))
    if not los:
        print("FAIL water_balance.txt has no column bridge_NAME_lo")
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


def weight(head, opening):
    w = (head - opening) / (0.5 * opening)
    return min(max(w, 0.0), 1.0)


def opening_law(head, tail, opening, c):
    if not head > 0.0:
        return 0.0
    y = min(max(tail, 2.0 * head / 3.0), opening)
    drop = head - max(tail, y)
    return c * y * math.sqrt(2.0 * G * drop) if drop > 0.0 else 0.0


def deck_law(head, tail, c):
    if not head > 0.0 or not tail < head:
        return 0.0
    y = max(tail, 2.0 * head / 3.0)
    return c * y * math.sqrt(2.0 * G * (head - y))


def check_step(a):
    runs = plotfiles(a.prefix)
    refs = plotfiles(a.prefix, Path(a.reference))
    if len(runs) != 2 or len(refs) != 2:
        sys.exit(f"FAIL: {runs} {refs}: the check wants the plotfiles of steps 0 and 1")
    swap = a.across == "y"
    p0, p1 = Plot(runs[0], swap), Plot(runs[1], swap)
    r1 = Plot(refs[1], swap)
    dt = p1.time
    if not dt > 0.0 or r1.time != dt:
        sys.exit(f"FAIL: step {dt!r} s; the reference took {r1.time!r} s")
    rtol = 1e-12 if p1.real_size == 8 else 1e-5
    nt = max(c[1] for c in p0.cells) + 1
    want = {c: (r1.cells[c][r1.h], r1.cells[c][r1.qx], r1.cells[c][r1.qy]) for c in r1.cells}
    volume = 0.0
    ok = True
    for t in range(nt):
        lo, hi = (a.line - 1, t), (a.line, t)
        vl, vh = p0.cells[lo], p0.cells[hi]
        zf = max(vl[p0.z], vh[p0.z])
        head_lo = vl[p0.h] + vl[p0.z] - zf
        head_hi = vh[p0.h] + vh[p0.z] - zf
        head, tail = max(head_lo, head_hi), min(head_lo, head_hi)
        opening = a.low_chord - zf
        w = weight(head, opening)
        up = vl if head_lo > head_hi else vh
        deck = a.high_chord - zf
        q_law = 0.0
        if up[p0.h] > 1e-6:
            q_law = (opening_law(head, tail, opening, a.opening)
                     + deck_law(head - deck, tail - deck, a.deck))
        faces = 2 if t in a.two_faces else 1
        quarter = 0.25 * (head - tail) / dt / faces
        q, limit = (q_law, "none") if q_law <= quarter else (quarter, "quarter")
        if not q_law > 0.0:
            limit = "none"
        if t in a.two_faces:
            print(f"row {t}: two bridge faces, {q!r} m2/s")
        if t == 0:
            print(f"step {dt!r} s, head {head!r} m, tail water {tail!r} m, weight {w!r},"
                  f" law {q_law!r} m2/s, after the limit {q!r} m2/s (limit: {limit})")
            if a.expect_q is not None:
                ok &= close("discharge of the law, m2/s", q_law, a.expect_q,
                            1e-6 * abs(a.expect_q))
            if a.expect_w is not None:
                ok &= close("weight of the law", w, a.expect_w, 1e-9)
            if a.expect_limit is not None and limit != a.expect_limit:
                print(f"FAIL the limit that acts is {limit}; the test is for {a.expect_limit}")
                ok = False
        sign = 1.0 if head_lo > head_hi else -1.0  # towards higher coordinates
        if a.moving:
            # First order, a flat bed, and each basin uniform. The flux of
            # the scheme on the line, F_s, is then the same in every row;
            # in a row away from the walls the face beyond the low cell lies
            # between two equal states, so its flux is f(U) of the cell, and
            # the step without the bridge gives F_s = f(U_lo) - (U_lo,1 -
            # U_lo,0) dx / dt (dx = 1 m). Each cell of the line then changes
            # as without the bridge plus w dt (F_b - F_s), with the sign of
            # its side. The law carries the velocity of the cell the water
            # leaves, and each cell feels the pressure of its own depth.
            def flux(v):
                hc, qn, qt = v[p0.h], v[p0.qx], v[p0.qy]
                return (qn, qn * qn / hc + 0.5 * G * hc * hc, qn * qt / hc)

            def state(v):
                return (v[p0.h], v[p0.qx], v[p0.qy])

            mid = (a.line - 1, nt // 2)
            if t == 0:
                # The basins hold the velocities the test gives, so the law
                # has a velocity to carry.
                for name, v, vn, vt in (("low", p0.cells[mid], *a.moving[:2]),
                                        ("high", p0.cells[(a.line, nt // 2)], *a.moving[2:])):
                    ok &= close(f"velocity across in the {name} basin, m/s",
                                v[p0.qx] / v[p0.h], vn, rtol)
                    ok &= close(f"velocity along in the {name} basin, m/s",
                                v[p0.qy] / v[p0.h], vt, rtol)
            f_s = [f - (r - u) / dt for f, r, u in
                   zip(flux(p0.cells[mid]), state(r1.cells[mid]), state(p0.cells[mid]))]
            mass = sign * q
            un = up[p0.qx] / up[p0.h] if up[p0.h] > 1e-6 else 0.0
            ut = up[p0.qy] / up[p0.h] if up[p0.h] > 1e-6 else 0.0
            for c, v, s in ((lo, vl, -1.0), (hi, vh, 1.0)):
                f_b = (mass, mass * un + 0.5 * G * v[p0.h] ** 2, mass * ut)
                want[c] = tuple(r + s * dt * w * (fb - fs) for r, fb, fs in
                                zip(want[c], f_b, f_s))
            # The column counts the mass flux of the face of the bridge.
            volume += dt * ((1.0 - w) * f_s[0] + w * mass)
        else:
            for c, s in ((lo, -sign), (hi, sign)):
                h0 = p0.cells[c][p0.h]
                h_ref, qx_ref, qy_ref = want[c]
                want[c] = (h0 + (1.0 - w) * (h_ref - h0) + w * s * q * dt,
                           (1.0 - w) * qx_ref, (1.0 - w) * qy_ref)
            volume += want[hi][0] - p0.cells[hi][p0.h]
    worst = [0.0, 0.0]
    scale = max(v[p0.h] for v in p0.cells.values())
    for c, v in sorted(p1.cells.items()):
        h, qx, qy = want[c]
        if c[0] in (a.line - 1, a.line):
            ok &= close(f"depth of cell {c}, m", v[p1.h], h, rtol * 3.0 * scale)
            ok &= close(f"discharge across of cell {c}, m2/s", v[p1.qx], qx, rtol * 30.0 * scale)
            ok &= close(f"discharge along of cell {c}, m2/s", v[p1.qy], qy, rtol * 30.0 * scale)
        else:
            worst[0] = max(worst[0], abs(v[p1.h] - h))
            worst[1] = max(worst[1], abs(v[p1.qx] - qx), abs(v[p1.qy] - qy))
    ok &= close("largest difference of depth from REFERENCE in the other cells, m",
                worst[0], 0.0, rtol * scale)
    ok &= close("largest difference of discharge from REFERENCE in the other cells, m2/s",
                worst[1], 0.0, rtol * 10.0 * scale)
    log = balance()
    ok &= columns_cancel(log, p1.real_size, len(p1.cells))
    col = f"bridge_{a.name}_hi"
    if col not in log:
        print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
        return False
    ok &= close(col + ", m3", log[col][-1], volume, rtol * 3.0 * nt * scale)
    return ok


def check_same(a):
    runs = plotfiles(a.prefix)
    refs = plotfiles(a.prefix, Path(a.reference))
    if [r.name for r in runs] != [r.name for r in refs]:
        print(f"FAIL plotfiles {[r.name for r in runs]}; REFERENCE has {[r.name for r in refs]}")
        return False
    ok = True
    files = 0
    for run, ref in zip(runs, refs):
        mine = sorted(p.relative_to(run) for p in run.rglob("*") if p.is_file())
        theirs = sorted(p.relative_to(ref) for p in ref.rglob("*") if p.is_file())
        if mine != theirs:
            print(f"FAIL {run.name}: files {mine}; REFERENCE has {theirs}")
            ok = False
            continue
        for f in mine:
            files += 1
            if (run / f).read_bytes() != (ref / f).read_bytes():
                print(f"FAIL {run.name}/{f} differs from REFERENCE")
                ok = False
    print(f"{'ok  ' if ok else 'FAIL'} {len(runs)} plotfile(s), {files} file(s) compared byte for byte")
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
        if c.startswith("bridge_") and c.endswith("_hi"):
            ok &= close(f"largest |{c}|, m3", max(abs(x) for x in log[c]), 0.0,
                        tol * len(p0.cells))
    return ok


def check_volumes(a):
    runs = plotfiles(a.prefix)
    p = Plot(runs[-1])
    w_lo, w_hi = p.sides(a.line)
    rtol = a.rtol if a.rtol is not None else (1e-12 if p.real_size == 8 else 1e-5)
    tol = rtol * (w_lo + w_hi)
    ok = close("water of the low side, m3", w_lo, a.lo, tol)
    ok &= close("water of the high side, m3", w_hi, a.hi, tol)
    log = balance()
    ok &= columns_cancel(log, p.real_size, w_lo + w_hi)
    # The faces of the bridges and weirs on the line, one per row.
    rows = max(c[1] for c in p.cells) + 1
    h_max = max(v[p.h] for v in Plot(runs[0]).cells.values())
    col_tol = tol + float_drift(log, p.real_size, rows, h_max)
    for item in a.column:
        name, value = item.split("=")
        col = f"bridge_{name}_hi"
        if col not in log:
            print(f"FAIL water_balance.txt has no column {col}: {sorted(log)}")
            return False
        ok &= close(col + ", m3", log[col][-1], float(value), col_tol)
    if a.sum:
        # The columns of the structures that make up one grid line: each
        # carries water, and together they carry all that crossed the line.
        names = a.sum[1:]
        missing = [n for n in names if n not in log]
        if missing:
            print(f"FAIL water_balance.txt has no column {missing}: {sorted(log)}")
            return False
        for n in names:
            above = log[n][-1] > 0.0
            print(f"{'ok  ' if above else 'FAIL'} {n}, m3: {log[n][-1]!r}, expected above 0")
            ok &= above
        ok &= close("sum of " + ", ".join(names) + ", m3", sum(log[n][-1] for n in names),
                    float(a.sum[0]), col_tol)
    return ok


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("prefix")
    sub = p.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("step")
    s.add_argument("reference")
    s.add_argument("--line", type=int, default=8)
    s.add_argument("--across", choices=("x", "y"), default="x")
    s.add_argument("--name", required=True)
    s.add_argument("--low-chord", type=float, required=True)
    s.add_argument("--high-chord", type=float, required=True)
    s.add_argument("--opening", type=float, required=True)
    s.add_argument("--deck", type=float, required=True)
    s.add_argument("--expect-q", type=float)
    s.add_argument("--expect-w", type=float)
    s.add_argument("--expect-limit", choices=("none", "quarter"))
    s.add_argument("--moving", type=float, nargs=4,
                   metavar=("UN_LO", "UT_LO", "UN_HI", "UT_HI"),
                   help="the basins start with these velocities across and along the"
                        " line: check them, and predict the cells of the line from the"
                        " fluxes (first order, flat bed, each basin uniform)")
    s.add_argument("--two-faces", type=int, nargs="*", default=[],
                   help="rows where a cell of the face has a second bridge face")
    s = sub.add_parser("same")
    s.add_argument("reference")
    sub.add_parser("rest")
    s = sub.add_parser("volumes")
    s.add_argument("--line", type=int, default=8)
    s.add_argument("--lo", type=float, required=True)
    s.add_argument("--hi", type=float, required=True)
    s.add_argument("--column", nargs="*", default=[])
    s.add_argument("--sum", nargs="+", default=[],
                   metavar="VALUE_THEN_COLUMNS")
    s.add_argument("--rtol", type=float)
    a = p.parse_args()
    ok = {"step": check_step, "same": check_same, "rest": check_rest,
          "volumes": check_volumes}[a.mode](a)
    if not ok:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
