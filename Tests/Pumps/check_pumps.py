#!/usr/bin/env python3
"""Check a run of the two basins of Tests/Pumps (inputs_basins, README.md).

    check_pumps.py <prefix> volumes --low V1 --high V2 [--pumped NAME=V...]
                   [--returned NAME=V...] [--rtol R]
    check_pumps.py <prefix> curve --q0 Q0 --shutoff HS [--rtol R]
    check_pumps.py <prefix> switch --pump NAME --rate Q --feed QF --on-level L1
                   --off-level L0 [--rtol R]
    check_pumps.py <prefix> dry --pump NAME --rate Q [--least V]
    check_pumps.py <prefix> outage --pump NAME --rate Q --outage T0 T1 [T2 T3 ...]
                   [--on T] [--until T] [--low V1 --high V2]

The low basin is the cells with x < 9 m (72 m2, bed at 0 m), the high basin
those with x > 11 m (40 m2, bed at 1 m); the ridge between them must be dry to round-off
in every plotfile.

volumes: the water of each basin in the last plotfile, and the last value of
the columns pumped_NAME and returned_NAME of water_balance.txt, against the
values given, within R (1e-12 in double precision, 1e-5 in single) of the
largest volume. A pump of a fixed rate Q that is never short of water moves
Q t whatever the flow does, so the values are closed forms.

curve: a pump whose discharge falls in a straight line from Q0 at no lift to
0 at the level difference HS, between the two basins, which start level.
With A1 and A2 the areas, the level difference follows

    dH/dt = Q (1/A1 + 1/A2),   Q = Q0 (1 - H / HS),
    H(t) = HS (1 - exp(-k t)),   k = Q0 (1/A1 + 1/A2) / HS.

Every plotfile after the first is checked: H from the mean levels of the two
basins, within R (default 0.003) of HS. The pump reads the levels of its two
cells, which differ from the mean levels by the drawdown and the mound its
own water makes (README.md), so the agreement is not to round-off and does
not improve with a smaller step.

switch: a pump of the fixed rate Q, switched by the level at its intake,
empties the low basin (area A1), which an inflow of QF < Q feeds. The pump
is off at the start, at the level L0. The level rises at QF / A1 and falls at
(Q - QF) / A1, so the pump goes on at

    t = T_r + n (T_r + T_f),   T_r = (L1 - L0) A1 / QF,
    T_f = (L1 - L0) A1 / (Q - QF),

and off T_f later, n = 0, 1, ... The times are read from the column
pumped_NAME of water_balance.txt (the pump is on between two lines when the
column grows). The time from each switch to the next (T_f while on, T_r
while off; the first from the start) must agree within R (default 0.005) of
it plus the time between three lines. Between its on and off times the column must grow at
Q, to round-off.

dry: a pump of the fixed rate Q that empties the low basin. The pump cannot
take more than its cell holds: the column pumped_NAME must be Q t while the
basin is deep (the lines before 150 s), stay below Q t at the end, never
exceed the 144 m3 of the basin, never fall, and reach at least --least; the high basin must hold 40 m3 plus the column; no depth may
be negative.

outage: a pump of the fixed rate Q that is never short of water and is out
of service over the spans T0 to T1, T2 to T3, ... (flume.pumps.NAME.outage).
At every line of water_balance.txt with a time t from --on (default 0) to
--until (default the end), the column pumped_NAME must be Q times the time
from --on to t outside every span, and the column returned_NAME, if there
is one, the same, within 1e-12 (1e-5 in single precision) of the 184 m3 of
the two basins; 0 before --on. A pump switched on by its level at a time
inside a span moves nothing before the span ends, so --on need only be
inside it. Every span must hold a line. With --low and --high, the basins of
the last plotfile against those volumes, within the same tolerance.

stream: one step of a pump of the fixed rate Q in the uniform stream of
inputs_stream (depth H, velocity U in x, 8 x 8 cells of 1 m, periodic). The
plotfile at step 1 against closed forms, within 1e-12 (1e-5 in single
precision):

* The step. With an outlet the pump raises a depth at Q / A, so the step is
  the root y = sqrt(dt) of S sqrt(Q / A) y^3 + R y^2 - cfl = 0, with
  S = sqrt(g) (1/dx + 1/dy) and R = (U + c) / dx + c / dy, c = sqrt(g H)
  (found here by bisection). Without an outlet it is cfl / R.
* The intake cell: depth H - min(Q dt / A, H), and the velocity U of the
  stream (discharge U times its depth); with nothing left, no discharge.
* The outlet cell: depth H + Q dt / A and the discharge U H it had, so the
  water came with no momentum.
* Every other cell as it was.
* The column pumped_NAME: the volume the intake cell lost.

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

A_LOW, A_HIGH = 72.0, 40.0
Z_LOW, Z_HIGH = 0.0, 1.0
V_LOW0, V_HIGH0 = 144.0, 40.0


def plotfiles(prefix):
    runs = sorted(p for p in Path(".").glob(prefix + "[0-9]*") if p.is_dir())
    if not runs:
        sys.exit(f"FAIL: no plotfile {prefix}NNNNN in {Path('.').resolve()}")
    return runs


def basins(plotfile):
    """Time, volumes of the low and the high basin (m3), size of a real."""
    head = cp.read_header(plotfile / "Header")
    _, fabs = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, real_size = cp.read_cell_data(plotfile / "Level_0", fabs)
    depth = head["vars"].index("depth")
    if head["dx"][:2] != [1.0, 1.0] or len(cells) != 128:
        sys.exit(f"FAIL: {plotfile}: not the 16 x 8 cells of 1 m of inputs_basins")
    low = high = 0.0
    for (i, j), v in sorted(cells.items()):
        h = v[depth]
        if not h >= 0.0:
            sys.exit(f"FAIL: {plotfile}: depth {h!r} in cell ({i}, {j})")
        if i <= 8:
            low += h
        elif i >= 11:
            high += h
        elif h > (1e-12 if real_size == 8 else 1e-6):
            # A pump that empties a ridge cell leaves the rounding of its sums.
            sys.exit(f"FAIL: {plotfile}: the ridge cell ({i}, {j}) holds {h!r} m of water")
    return head["time"], low, high, real_size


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


def column(log, name):
    if name not in log:
        sys.exit(f"FAIL: water_balance.txt has no column {name}: {sorted(log)}")
    return log[name]


def close(what, got, want, tol):
    ok = abs(got - want) <= tol
    print(f"{'ok  ' if ok else 'FAIL'} {what}: {got!r}, expected {want!r} within {tol:.3g}")
    return ok


def check_volumes(a):
    _, low, high, real_size = basins(plotfiles(a.prefix)[-1])
    rtol = a.rtol if a.rtol is not None else (1e-12 if real_size == 8 else 1e-5)
    tol = rtol * max(V_LOW0 + V_HIGH0, a.low, a.high)
    ok = close("low basin, m3", low, a.low, tol)
    ok &= close("high basin, m3", high, a.high, tol)
    log = balance()
    # A column that holds nothing reads 0 on any rank count, not -0.
    for line in Path("water_balance.txt").read_text().splitlines():
        if not line.startswith("#") and "-0" in line.split():
            print(f"FAIL water_balance.txt holds -0: {line}")
            ok = False
            break
    want = [("pumped_", a.pumped), ("returned_", a.returned)]
    n = 0
    for kind, items in want:
        for item in items:
            name, value = item.split("=")
            ok &= close(kind + name + ", m3", column(log, kind + name)[-1], float(value), tol)
            n += 1
    have = [c for c in log if c.startswith(("pumped_", "returned_"))]
    if len(have) != n:
        print(f"FAIL the pump columns of water_balance.txt are {have}; {n} were given")
        ok = False
    return ok


def check_restart(a):
    """Run the restart in this directory, then check the volumes."""
    run = subprocess.run(a.restart, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         encoding="utf-8", errors="backslashreplace")
    print(run.stdout[:4000])
    if run.returncode != 0:
        print(f"FAIL the restart exited with {run.returncode}")
        return False
    if not re.search(a.expect, run.stdout):
        print(f"FAIL the output of the restart does not match /{a.expect}/")
        return False
    return check_volumes(a)


def check_curve(a):
    rtol = a.rtol if a.rtol is not None else 0.003
    k = a.q0 * (1.0 / A_LOW + 1.0 / A_HIGH) / a.shutoff
    runs = plotfiles(a.prefix)
    if len(runs) < 4:
        sys.exit(f"FAIL: {len(runs)} plotfiles; the check wants at least 4")
    ok = True
    worst = 0.0
    for run in runs[1:]:
        t, low, high, real_size = basins(run)
        head = (Z_HIGH + high / A_HIGH) - (Z_LOW + low / A_LOW)
        want = a.shutoff * (1.0 - math.exp(-k * t))
        worst = max(worst, abs(head - want) / a.shutoff)
        ok &= close(f"level difference at {t:.6g} s, m", head, want, rtol * a.shutoff)
        ok &= close(f"water of the two basins at {t:.6g} s, m3", low + high, V_LOW0 + V_HIGH0,
                    (1e-12 if real_size == 8 else 1e-5) * (V_LOW0 + V_HIGH0))
    if t * k < 1.0:
        print(f"FAIL the run ends at {t} s, before the time 1 / k = {1.0 / k} s")
        ok = False
    print(f"largest difference: {worst:.3g} of the shut-off head")
    return ok


def check_switch(a):
    rtol = a.rtol if a.rtol is not None else 0.005
    log = balance()
    time = column(log, "time")
    pumped = column(log, "pumped_" + a.pump)
    band = a.on_level - a.off_level
    t_rise = band * A_LOW / a.feed
    t_fall = band * A_LOW / (a.rate - a.feed)
    gap = max(t1 - t0 for t0, t1 in zip(time, time[1:]))
    # The pump is on between two lines when its column grows.
    on = [p1 > p0 for p0, p1 in zip(pumped, pumped[1:])]
    events = []  # (time, went on)
    state = False
    for n, now in enumerate(on):
        if now != state:
            events.append((time[n], now))
            state = now
    ok = True
    if len(events) < 4:
        print(f"FAIL the pump switched {len(events)} times; the check wants at least 4")
        ok = False
    # Each time from one switch to the next (the first from the start): an
    # offset of one switch is not carried into the next ones.
    last = 0.0
    for n, (t, went_on) in enumerate(events):
        want = t_rise if n % 2 == 0 else t_fall
        if went_on != (n % 2 == 0):
            print(f"FAIL switch {n} at {t} s is {'on' if went_on else 'off'}")
            ok = False
        ok &= close(f"time to switch {n} ({'on' if went_on else 'off'}, at {t:.6g} s), s",
                    t - last, want, rtol * want + 2.0 * gap)
        last = t
    # While on, the pump moves Q: between the second line after an on and
    # the line before the next off.
    for n in range(0, len(events) - 1, 2):
        lines = [m for m, t in enumerate(time) if events[n][0] + gap < t < events[n + 1][0]]
        if len(lines) < 2:
            print(f"FAIL fewer than 2 lines while the pump is on from {events[n][0]} s")
            ok = False
            continue
        m0, m1 = lines[0], lines[-1]
        want = a.rate * (time[m1] - time[m0])
        ok &= close(f"pumped from {time[m0]:.6g} to {time[m1]:.6g} s, m3",
                    pumped[m1] - pumped[m0], want, 1e-5 * want)
    return ok


def check_dry(a):
    log = balance()
    time = column(log, "time")
    pumped = column(log, "pumped_" + a.pump)
    t, low, high, real_size = basins(plotfiles(a.prefix)[-1])
    ok = True
    asked = a.rate * time[-1]
    eps = 1e-12 if real_size == 8 else 1e-5
    checks = [
        ("the column never falls", all(p1 >= p0 for p0, p1 in zip(pumped, pumped[1:]))),
        (f"pumped {pumped[-1]!r} m3 is below the {asked!r} m3 asked for", pumped[-1] < asked),
        (f"pumped {pumped[-1]!r} m3 is at most the {V_LOW0} m3 of the basin",
         pumped[-1] <= V_LOW0 * (1.0 + eps)),
        (f"pumped {pumped[-1]!r} m3 is at least {a.least} m3", pumped[-1] >= a.least),
    ]
    for what, good in checks:
        print(f"{'ok  ' if good else 'FAIL'} {what}")
        ok &= good
    tol = eps * (V_LOW0 + V_HIGH0)
    early = [(t0, p0) for t0, p0 in zip(time, pumped) if 0.0 < t0 < 150.0]
    if not early:
        print("FAIL no line of water_balance.txt before 150 s")
        ok = False
    for t0, p0 in early:
        ok &= close(f"pumped at {t0:.6g} s, m3", p0, a.rate * t0, tol)
    # In single precision the depths of the 12000 steps of the flow carry
    # their own rounding (1.3e-5 of the water in the run); the columns do not.
    tol_v = tol if real_size == 8 else 1e-4 * (V_LOW0 + V_HIGH0)
    ok &= close("low basin, m3", low, V_LOW0 - pumped[-1], tol_v)
    ok &= close("high basin, m3", high, V_HIGH0 + pumped[-1], tol_v)
    ok &= close("returned, m3", column(log, "returned_" + a.pump)[-1], pumped[-1], tol)
    return ok


def in_service(outage, t0, t1):
    """The time from t0 to t1 outside every span of outage (start, end, ...)."""
    t = t1 - t0
    for s0, s1 in zip(outage[0::2], outage[1::2]):
        t -= max(0.0, min(t1, s1) - max(t0, s0))
    return max(t, 0.0)


def check_outage(a):
    if len(a.outage) < 2 or len(a.outage) % 2:
        sys.exit("FAIL: --outage needs pairs of a start and an end time")
    log = balance()
    time = column(log, "time")
    pumped = column(log, "pumped_" + a.pump)
    returned = log.get("returned_" + a.pump)
    _, low, high, real_size = basins(plotfiles(a.prefix)[-1])
    tol = (1e-12 if real_size == 8 else 1e-5) * (V_LOW0 + V_HIGH0)
    until = a.until if a.until is not None else time[-1]
    ok = True
    n = 0
    for k, t in enumerate(time):
        if t > until:
            break
        want = a.rate * in_service(a.outage, a.on, t) if t >= a.on else 0.0
        good = abs(pumped[k] - want) <= tol
        if returned is not None:
            good &= abs(returned[k] - want) <= tol
        if not good:
            print(f"FAIL at {t!r} s: pumped {pumped[k]!r}"
                  + ("" if returned is None else f", returned {returned[k]!r}")
                  + f" m3, expected {want!r} within {tol:.3g}")
            ok = False
        n += 1
    print(f"{'ok  ' if ok else 'FAIL'} {n} lines to {until:.6g} s against Q t in service")
    for s0, s1 in zip(a.outage[0::2], a.outage[1::2]):
        inside = [t for t in time if s0 < t < s1]
        good = bool(inside)
        print(f"{'ok  ' if good else 'FAIL'} {len(inside)} lines out of service, {s0:g} to {s1:g} s")
        ok &= good
    if a.low is not None:
        ok &= close("low basin, m3", low, a.low, tol)
    if a.high is not None:
        ok &= close("high basin, m3", high, a.high, tol)
    return ok


def check_stream(a):
    plotfile = plotfiles(a.prefix)[-1]
    head = cp.read_header(plotfile / "Header")
    _, fabs = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, real_size = cp.read_cell_data(plotfile / "Level_0", fabs)
    if head["step"] != 1 or head["dx"][:2] != [1.0, 1.0] or len(cells) != 64:
        sys.exit(f"FAIL: {plotfile}: not step 1 of the 8 x 8 cells of 1 m of inputs_stream")
    rtol = 1e-12 if real_size == 8 else 1e-5
    g, cfl, h0, u0, q = a.gravity, a.cfl, a.depth, a.velocity, a.rate
    c = math.sqrt(g * h0)
    r0 = (u0 + c) + c
    if a.outlet is None:
        dt = cfl / r0
    else:
        s3 = 2.0 * math.sqrt(g * q)
        lo, hi = 0.0, 1.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if (s3 * mid + r0) * mid * mid < cfl:
                lo = mid
            else:
                hi = mid
        dt = (0.5 * (lo + hi)) ** 2
    ok = close("step, s", head["time"], dt, rtol * dt)
    dt = head["time"]
    taken = min(q * dt, h0)
    want = {tuple(a.intake): (h0 - taken, u0 * (h0 - taken))}
    if a.outlet is not None:
        want[tuple(a.outlet)] = (h0 + taken, u0 * h0)
    k_h, k_x, k_y = (head["vars"].index(n) for n in ("depth", "discharge_x", "discharge_y"))
    worst = [0.0, 0.0, 0.0]
    for ij, v in sorted(cells.items()):
        h, hu = want.get(ij, (h0, u0 * h0))
        if ij in want:
            ok &= close(f"depth of cell {ij}, m", v[k_h], h, rtol * h0)
            ok &= close(f"discharge_x of cell {ij}, m2/s", v[k_x], hu, rtol * u0 * h0)
            if h == 0.0 and (v[k_h] != 0.0 or v[k_x] != 0.0):
                print(f"FAIL the emptied cell {ij} holds {v[k_h]!r} m, {v[k_x]!r} m2/s")
                ok = False
        else:
            worst[0] = max(worst[0], abs(v[k_h] - h))
            worst[1] = max(worst[1], abs(v[k_x] - hu))
        worst[2] = max(worst[2], abs(v[k_y]))
    ok &= close("largest change of depth in the other cells, m", worst[0], 0.0, rtol * h0)
    ok &= close("largest change of discharge_x in the other cells, m2/s", worst[1], 0.0,
                rtol * u0 * h0)
    ok &= close("largest discharge_y, m2/s", worst[2], 0.0, rtol * u0 * h0)
    log = balance()
    ok &= close("pumped, m3", column(log, "pumped_" + a.pump)[-1], taken, rtol * h0)
    return ok


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("prefix")
    sub = p.add_subparsers(dest="mode", required=True)
    s = sub.add_parser("volumes")
    s.add_argument("--low", type=float, required=True)
    s.add_argument("--high", type=float, required=True)
    s.add_argument("--pumped", nargs="*", default=[])
    s.add_argument("--returned", nargs="*", default=[])
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("restart")
    s.add_argument("--low", type=float, required=True)
    s.add_argument("--high", type=float, required=True)
    s.add_argument("--pumped", nargs="*", default=[])
    s.add_argument("--returned", nargs="*", default=[])
    s.add_argument("--rtol", type=float)
    s.add_argument("--expect", required=True)
    s.add_argument("--restart", nargs=argparse.REMAINDER, required=True)
    s = sub.add_parser("curve")
    s.add_argument("--q0", type=float, required=True)
    s.add_argument("--shutoff", type=float, required=True)
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("switch")
    s.add_argument("--pump", required=True)
    s.add_argument("--rate", type=float, required=True)
    s.add_argument("--feed", type=float, required=True)
    s.add_argument("--on-level", type=float, required=True)
    s.add_argument("--off-level", type=float, required=True)
    s.add_argument("--rtol", type=float)
    s = sub.add_parser("dry")
    s.add_argument("--pump", required=True)
    s.add_argument("--rate", type=float, required=True)
    s.add_argument("--least", type=float, default=0.0)
    s = sub.add_parser("outage")
    s.add_argument("--pump", required=True)
    s.add_argument("--rate", type=float, required=True)
    s.add_argument("--outage", type=float, nargs="+", required=True)
    s.add_argument("--on", type=float, default=0.0)
    s.add_argument("--until", type=float)
    s.add_argument("--low", type=float)
    s.add_argument("--high", type=float)
    s = sub.add_parser("stream")
    s.add_argument("--pump", required=True)
    s.add_argument("--rate", type=float, required=True)
    s.add_argument("--intake", type=int, nargs=2, required=True)
    s.add_argument("--outlet", type=int, nargs=2)
    s.add_argument("--depth", type=float, default=1.0)
    s.add_argument("--velocity", type=float, default=1.0)
    s.add_argument("--gravity", type=float, default=9.81)
    s.add_argument("--cfl", type=float, default=0.5)
    a = p.parse_args()
    ok = {"volumes": check_volumes, "restart": check_restart, "curve": check_curve, "switch": check_switch,
          "dry": check_dry, "outage": check_outage, "stream": check_stream}[a.mode](a)
    if not ok:
        sys.exit("FAIL")
    print("PASS")


if __name__ == "__main__":
    main()
