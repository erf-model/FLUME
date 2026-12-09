#!/usr/bin/env python3
"""Check FLUME runs of debris-flow friction (flume.friction.model =
quadratic or voellmy) against closed forms. Each answer is computed from the
keys alone, never from the run (Tests/DebrisFlow/README.md).

    check_debris.py uniform <prefix> --time T --depth H --slope SX SY LAW
        --q-rtol R [--q-rtol-eps E] [--speed0 U0] [--gravity G] [--rest]
        [--extra-vars NAME...] [--first-order-dx DX]
    check_debris.py deposit <prefix> --time T --reservoir L0 H0 LAW
        --front-cells N --slope-rtol R [--extra-vars NAME...]
    check_debris.py still <prefix> --time T (--rest | --moves) [--extra-vars NAME...]

still: no law is needed. With --rest every cell of the last plotfile at T
holds the depth of <prefix>00000 to the last bit and hu = hv = 0 exactly;
with --moves at least one cell holds a discharge or a changed depth. Used on
a still step of depth across one face (inputs_step), set at 0.99 and 1.01
of the yield the face lock compares with (DebrisFlowTests.cmake).

LAW is either
    --quadratic ALPHA_Y BETA_Y ALPHA_V BETA_V K C S N
        (tau_y = ALPHA_Y exp(BETA_Y C) Pa, eta = ALPHA_V exp(BETA_V C) Pa s,
        rho_m = 1000 (1 + S C) kg/m3, Manning N; O'Brien, Julien and
        Fullerton 1993, Eq. 9; O'Brien and Julien 1988, Eqs. 3 and 4)
or  --voellmy MU XI
        (Christen, Kowalski and Bartelt 2010, Eq. 5 as corrected in 2011).

uniform: a plane bed of slope S = (SX, SY), periodic sides with the slope
continued, water of uniform depth H starting at speed U0 down the slope. The
depth stays H and the discharge q per unit width obeys

    dq/dt = g H |S| - (Y + a q + b q^2) ,

with Y, a, b of the law at depth H (quadratic: Y = tau_y / rho_m,
a = K eta / (8 rho_m H^2), b = g N^2 / H^(7/3); Voellmy: Y = MU g H, a = 0,
b = g / (XI H^2)). With G = g H |S| > Y the discharge tends to the positive
root q1 of b q^2 + a q + Y - G = 0, along

    (q - q1) / (q - q2) = (q0 - q1) / (q0 - q2) exp(-b (q1 - q2) t)

(q2 the other root; for b = 0, q = q1 + (q0 - q1) exp(-a t)). With G <= Y
the water does not start from rest; for the Voellmy law (a = 0) and
G < Y, water starting at q0 > 0 slows as

    q = sqrt(c / b) tan(atan(q0 sqrt(b / c)) - sqrt(b c) t),  c = Y - G,

and stops at t_s = atan(q0 sqrt(b / c)) / sqrt(b c), then stays at rest. The
yield depth of the quadratic law is H_y = tau_y / (rho_m g |S|) (Huang and
Garcia 1998, Eq. 3.3). Checked in every cell of the two plotfiles
<prefix>00000 and the last: the depth is H; q(0) = H U0; at T, |q - q_exact|
<= (R + E eps) q_exact, or with --rest (and whenever q_exact = 0) hu = hv = 0
exactly. With --first-order-dx DX (a run at flume.order = 1 on cells DX
long down the slope) the drive is g |S| (H - |S| DX / 2), the drive of the
first-order scheme, in place of g H |S|. --extra-vars names the fields the plotfiles hold after the five of
the state (concentration and bed_change with the sediment); they are not
checked.

deposit: a flat bed at 0 with walls, still mixture H0 deep over 0 <= x < L0
against the wall at x = 0 and none beyond. A deposit at rest that the yield
holds everywhere has h dh/dx = -Y / g (Huang and Garcia 1998, Eq. 4.47 with
theta = 0; Liu and Mei 1989), so

    h(x) = sqrt(2 Y (x_f - x) / g),  x_f = (3 V / (2 sqrt(2 Y / g)))^(2/3),

V = L0 H0 the volume per unit width (quadratic law only: Y does not depend on
the depth). Checked in the last plotfile at T: hu = hv = 0 exactly in every
cell; the volume is V within (1e-9 + 256 eps) V (the water balance of the
run checks conservation to round-off); the front (the far side of the last cell above
flume.dry_depth = 1e-6 m in each row) is within N cells of x_f; and
between each two neighbouring cells with centres from x_f / 4 to x_f - 2 dx
the slope -d(h^2)/dx = (h_i^2 - h_{i+1}^2) / dx is 2 Y / g within the
relative tolerance R: there the deposit stands at the yield. Nearer the wall
it can stand below it (the slope is smaller): the flow carries water forward
before it stops.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402


def law_coefficients(a, h, g):
    """Y, a, b of the law at depth h."""
    if a.quadratic:
        ay, by, av, bv, k, c, s, n = a.quadratic
        rho = 1000.0 * (1.0 + s * c)
        Y = ay * math.exp(by * c) / rho
        lin = k * av * math.exp(bv * c) / (8.0 * rho * h * h)
        quad = g * n * n / h ** (7.0 / 3.0)
        return Y, lin, quad
    mu, xi = a.voellmy
    return mu * g * h, 0.0, g / (xi * h * h)


def uniform_exact(t, q0, G, Y, lin, quad):
    """q(t) of dq/dt = G - Y - lin q - quad q^2 from q0 >= 0."""
    c = Y - G
    if c < 0.0:
        if quad > 0.0:
            disc = math.sqrt(lin * lin - 4.0 * quad * c)
            q1 = (-lin + disc) / (2.0 * quad)
            q2 = (-lin - disc) / (2.0 * quad)
            k = (q0 - q1) / (q0 - q2) * math.exp(-quad * (q1 - q2) * t)
            return (q1 - k * q2) / (1.0 - k)
        q1 = -c / lin
        return q1 + (q0 - q1) * math.exp(-lin * t)
    if q0 == 0.0:
        return 0.0
    if lin != 0.0 or c == 0.0:
        sys.exit("FAIL: the closed form of slowing flow needs a = 0 and G < Y (Voellmy law)")
    r = math.sqrt(c / quad)
    phase = math.atan(q0 / r) - math.sqrt(quad * c) * t
    return r * math.tan(phase) if phase > 0.0 else 0.0


def plotfiles(prefix):
    found = sorted(d.name for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(prefix) + r"\d{5,}", d.name))
    if len(found) < 2 or found[0] != f"{prefix}00000":
        sys.exit(f"FAIL: expected {prefix}00000 and a later plotfile, found {found}")
    return Path(found[0]), Path(found[-1])


def report(errors):
    if errors:
        for e in errors[:20]:
            print("FAIL: " + e)
        if len(errors) > 20:
            print(f"FAIL: ... and {len(errors) - 20} more")
        sys.exit(1)
    print("PASS")


def check_uniform(a):
    g = a.gravity
    h = a.depth
    s = math.hypot(*a.slope)
    first_pf, last_pf = plotfiles(a.prefix)
    variables = cp.VARS + a.extra_vars
    _, first, real_size = cp.read_plotfile(first_pf, variables)
    head, last, _ = cp.read_plotfile(last_pf, variables)
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    errors = []
    if not abs(head["time"] - a.time) <= 1e-12 * a.time:
        errors.append(f"time {head['time']!r}, expected {a.time!r}")
    Y, lin, quad = law_coefficients(a, h, g)
    # At order 1 the bed drives the layer with g S (h - S dx / 2) (Delestre
    # et al. 2012; Docs, Manning friction, Limitations).
    G = g * s * (h - s * a.first_order_dx / 2.0) if a.first_order_dx else g * h * s
    q0 = h * a.speed0
    q_t = uniform_exact(a.time, q0, G, Y, lin, quad)
    print(f"driving g H S = {G:.9g}, yield Y = {Y:.9g} m2/s2, a = {lin:.9g} 1/s,"
          f" b = {quad:.9g} 1/m; q(0) = {q0:.9g}, q(T) = {q_t:.9g} m2/s")
    if a.quadratic:
        print(f"yield depth tau_y / (rho_m g S) = {Y / (g * s):.9g} m (H = {h} m)")
    rest = a.rest or q_t == 0.0
    if a.rest and q_t != 0.0:
        sys.exit(f"FAIL: --rest, but the closed form moves: q(T) = {q_t!r}")
    down = (-a.slope[0] / s, -a.slope[1] / s)
    q_rtol = a.q_rtol + a.q_rtol_eps * eps
    worst = 0.0
    for name, cells, want_q in (("first", first, q0), ("last", last, q_t)):
        for (i, j), v in sorted(cells.items()):
            if not abs(v[0] - h) <= 64 * eps * (h + abs(v[3])):
                errors.append(f"{name} plotfile, cell ({i}, {j}): depth {v[0]!r}, expected {h!r}")
                continue
            want = (want_q * down[0], want_q * down[1])
            err = math.hypot(v[1] - want[0], v[2] - want[1])
            if name == "first":
                if not err <= 64 * eps * (q0 + h):
                    errors.append(f"first plotfile, cell ({i}, {j}): discharge ({v[1]!r},"
                                  f" {v[2]!r}), expected ({want[0]!r}, {want[1]!r})")
            elif rest:
                if v[1] != 0.0 or v[2] != 0.0:
                    errors.append(f"last plotfile, cell ({i}, {j}): discharge ({v[1]!r},"
                                  f" {v[2]!r}), expected exactly 0 (at rest)")
            else:
                rel = err / want_q
                worst = max(worst, rel) if not math.isnan(rel) else math.inf
                if not rel <= q_rtol:
                    errors.append(f"last plotfile, cell ({i}, {j}): discharge ({v[1]!r},"
                                  f" {v[2]!r}), expected ({want[0]!r}, {want[1]!r}):"
                                  f" relative error {rel:.3e} above {q_rtol:.3e}")
    if not rest:
        print(f"largest relative error of the discharge: {worst:.6e}")
    report(errors)


def check_deposit(a):
    if not a.quadratic:
        sys.exit("FAIL: deposit needs --quadratic (a yield that does not depend on the depth)")
    g = a.gravity
    _, last_pf = plotfiles(a.prefix)
    head, cells, real_size = cp.read_plotfile(last_pf, cp.VARS + a.extra_vars)
    errors = []
    if not abs(head["time"] - a.time) <= 1e-12 * a.time:
        errors.append(f"time {head['time']!r}, expected {a.time!r}")
    nx = head["domain_hi"][0] + 1
    ny = head["domain_hi"][1] + 1
    dx = (head["prob_hi"][0] - head["prob_lo"][0]) / nx
    dy = (head["prob_hi"][1] - head["prob_lo"][1]) / ny
    Y, _, _ = law_coefficients(a, 1.0, g)
    l0, h0 = a.reservoir
    volume = l0 * h0
    xf = (3.0 * volume / (2.0 * math.sqrt(2.0 * Y / g))) ** (2.0 / 3.0)
    print(f"yield Y = {Y:.9g} m2/s2; volume {volume:.9g} m2; closed-form front x_f = {xf:.9g} m,"
          f" depth at the wall {math.sqrt(2.0 * Y * xf / g):.9g} m")
    moving = [(i, j) for (i, j), v in cells.items() if v[1] != 0.0 or v[2] != 0.0]
    if moving:
        errors.append(f"{len(moving)} cell(s) still move, first {sorted(moving)[0]}: the deposit"
                      " is not at rest")
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    total = sum(v[0] for v in cells.values()) * dx * dy / (ny * dy)
    if not abs(total - volume) <= (1e-9 + 256 * eps) * volume:
        errors.append(f"volume per width {total!r}, expected {volume!r}")
    worst = 0.0
    for j in range(ny):
        wet = [i for i in range(nx) if cells[(i, j)][0] > 1e-6]
        front = (max(wet) + 1) * dx if wet else 0.0
        if not abs(front - xf) <= a.front_cells * dx:
            errors.append(f"row {j}: front at {front!r} m, closed form {xf:.6g} m, more than"
                          f" {a.front_cells} cell(s) apart")
        for i in range(nx - 1):
            if not (0.25 * xf <= (i + 0.5) * dx and (i + 1.5) * dx <= xf - 2.0 * dx):
                continue
            hi, hn = cells[(i, j)][0], cells[(i + 1, j)][0]
            ratio = (hi * hi - hn * hn) / dx / (2.0 * Y / g)
            worst = max(worst, abs(ratio - 1.0))
            if not abs(ratio - 1.0) <= a.slope_rtol:
                errors.append(f"row {j}, cells {i} and {i + 1}: -d(h^2)/dx is {ratio:.6f} times"
                              f" 2 Y / g, more than {a.slope_rtol} from 1")
    print(f"front within {a.front_cells} cell(s) checked; largest relative departure of"
          f" -d(h^2)/dx from 2 Y / g: {worst:.6e}")
    report(errors)


def check_still(a):
    first_pf, last_pf = plotfiles(a.prefix)
    variables = cp.VARS + a.extra_vars
    _, first, _ = cp.read_plotfile(first_pf, variables)
    head, last, _ = cp.read_plotfile(last_pf, variables)
    errors = []
    if not abs(head["time"] - a.time) <= 1e-12 * a.time:
        errors.append(f"time {head['time']!r}, expected {a.time!r}")
    changed = [(i, j) for (i, j), v in sorted(last.items())
               if v[0] != first[(i, j)][0] or v[1] != 0.0 or v[2] != 0.0]
    print(f"{len(changed)} of {len(last)} cell(s) moved or changed depth")
    if a.rest and changed:
        i, j = changed[0]
        errors.append(f"cell ({i}, {j}): depth {last[(i, j)][0]!r} (was {first[(i, j)][0]!r}),"
                      f" discharge ({last[(i, j)][1]!r}, {last[(i, j)][2]!r}): expected at rest")
    if a.moves and not changed:
        errors.append("every cell is at rest: expected the step to move")
    report(errors)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["uniform", "deposit", "still"])
    p.add_argument("prefix")
    p.add_argument("--time", type=float, required=True)
    law = p.add_mutually_exclusive_group()
    law.add_argument("--quadratic", type=float, nargs=8)
    law.add_argument("--voellmy", type=float, nargs=2)
    p.add_argument("--gravity", type=float, default=9.81)
    p.add_argument("--depth", type=float)
    p.add_argument("--slope", type=float, nargs=2)
    p.add_argument("--speed0", type=float, default=0.0)
    p.add_argument("--q-rtol", type=float, default=0.0)
    p.add_argument("--q-rtol-eps", type=float, default=0.0)
    p.add_argument("--rest", action="store_true")
    p.add_argument("--moves", action="store_true")
    p.add_argument("--extra-vars", nargs="+", default=[])
    p.add_argument("--first-order-dx", type=float, default=0.0)
    p.add_argument("--reservoir", type=float, nargs=2)
    p.add_argument("--front-cells", type=float, default=1.0)
    p.add_argument("--slope-rtol", type=float, default=0.0)
    a = p.parse_args()
    if a.mode == "still":
        if a.rest == a.moves:
            sys.exit("FAIL: still needs one of --rest and --moves")
        check_still(a)
    elif not (a.quadratic or a.voellmy):
        sys.exit("FAIL: give the law, --quadratic or --voellmy")
    elif a.mode == "uniform":
        if a.depth is None or a.slope is None:
            sys.exit("FAIL: uniform needs --depth and --slope")
        check_uniform(a)
    else:
        if a.reservoir is None:
            sys.exit("FAIL: deposit needs --reservoir L0 H0")
        check_deposit(a)


if __name__ == "__main__":
    main()
