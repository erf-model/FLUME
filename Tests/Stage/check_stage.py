#!/usr/bin/env python3
"""Check a FLUME run with a prescribed water level on a boundary segment (a
stage segment) against a closed form.

    check_stage.py <prefix> --segment NAME... --level L --mode MODE
        [--side xlo|xhi|ylo|yhi] [--rtol R] [--rtol-out R] [--tol-eps K]
        [--rtol-eps E] [--late-eps E_late] [--rtol-out-eps E_out]
        [--gravity G] [--h0 H0] [--time T] [--start T0] [--v0 V0] [--u0 U0]
        [--late S [--late-gauges NAME...]] [--dt S]
        [--range A B] [--width W]
        [--amplitude A --period P --depth H --gauges NAME...]

<prefix> is the plotfile prefix; the last plotfile of the run (the largest
step) is read, and water_balance.txt for the column out_NAME, the volume that
has left through the segment (below 0 for water that entered). x is the
distance of a cell centre from the side --side and the normal discharge is
the discharge along the normal that points out of the domain. z is the bed
of a cell, from the plotfile, and g the gravity.

  rest      Water at rest under the level: the depth of every cell is
            max(L - z, 0) and both discharges are zero, within K machine
            epsilons (of the precision of the data; default 64) of
            max(1, |L|). out_NAME of every segment named stays within K
            epsilons of the stored volume on every line of the log.
  fill      The run has come to rest at the level: the depth of every cell
            is max(L - z, 0) within R (default 1e-3) of the largest such
            depth, the stored volume is the sum of max(L - z, 0) times the
            cell area within R, and out_NAME is the volume at the start less
            that sum within R + E_out eps of the sum (eps the machine
            epsilon of the data; --rtol-out-eps, default 0). The column adds
            up every step, and with it the rounding each step leaves in the
            depths; the stored volume is the state of one step.
  riemann   A level L held from t = T0 (default 0) beside still water of
            depth H0 over a flat bed at z = 0 without friction, compared at
            the time T (default: the time of the plotfile) on the cells with
            x in [A, B]; T below stands for T - T0. With c0 = sqrt(g H0), h_g = max(L, 0), c_g = sqrt(g h_g)
            and the discharge q out of the domain:

              h_g > H0   a bore runs in. Behind it the depth is h_g and the
                         velocity into the domain
                         u = (h_g - H0) sqrt(g (h_g + H0) / (2 h_g H0)),
                         up to x = s T, s = h_g u / (h_g - H0). q = -h_g u.
                         u must be below c_g.
              4/9 H0 < h_g <= H0
                         a rarefaction runs in. u = 2 (c0 - c_g) out of the
                         domain and depth h_g up to x = (c_g - u) T; then
                         c = (2 c0 + x / T) / 3, h = c^2 / g, u = 2 (c0 - c)
                         up to x = c0 T. q = h_g u.
              h_g <= 4/9 H0
                         the level is below the critical depth: the face is
                         at 4/9 H0 and the fan above holds from x = 0.
                         q = 8/27 H0 c0. A level below the bed is this case.
              H0 = 0     a dry bed: the water enters at the critical speed.
                         c = c_g - x / (3 T), h = c^2 / g, velocity into the
                         domain c_g + 2 x / (3 T), up to x = 3 c_g T.
                         q = -h_g c_g.

            The depth is within R of the largest depth and the discharge
            within R of the largest |discharge| of the solution. out_NAME at
            the end is q W T within --rtol-out (default R), W the width of
            the segment (--width, default: the length of the side).

            With --u0 the water inside (H0 > 0) leaves at the speed U0 at
            the start, faster than the waves: U0 > c0. The side is fed from
            the far end (a zero_gradient segment there keeps the flow). A
            level above H0 sends a jump up the channel when its speed
            s = (h_g u + H0 U0) / (h_g - H0), with
            u = (h_g - H0) sqrt(g (h_g + H0) / (2 h_g H0)) - U0 the velocity
            into the domain behind it, is above 0: depth h_g and velocity u
            up to x = s T, q = -h_g u. Otherwise the level does not act:
            depth H0 and discharge H0 U0 out of the domain everywhere,
            q = H0 U0.

            With --v0 the water inside moves at V0 along the side at the
            start (a bore only). The water that enters has no velocity
            along the side: the discharge along the side is zero up to
            x = u T, where the water that was inside begins, and h_g V0
            from there to the bore. Cells with x <= 0.5 u T and with
            1.5 u T <= x <= B are compared, within R of h_g |V0|.
  step      The first step of the run, from the first two lines of the log,
            is S (--dt S) within R: the state outside a stage segment takes
            part in the bound of the step, cfl over the largest of
            (|u_g| + c_g) / dn + c_g / ds, dn the cell size along the normal
            and ds along the side.
  tide      A level L(t) = H + A sin(2 pi t / P) from a file on a channel of
            depth H without friction, closed by a wall at the far end, at
            distance D. For small A the surface is, with c = sqrt(g H),

              eta(x, t) = H + F(t - x / c) + F(t + (x - 2 D) / c) ,
              F(t) = sum over n >= 0 of (-1)^n f(t - 2 n D / c) ,
              f(t) = A sin(2 pi t / P) for t > 0, else 0 :

            the wave runs in, the wall sends it back and the level sends it
            in again with the sign changed. Every line of each gauge file
            gauge_<name>.txt is compared: the root mean square of the
            difference must be within R of A. With --late S the time by
            which the surface at each gauge (or at those of --late-gauges)
            is late, the tau that makes eta(x, t - tau) fit the lines best
            (least squares, to first order in tau), must be within S
            seconds: a level taken at the wrong time of a step shows here.
            out_NAME at the end is

              -W c (G(T) - G(T - 2 D / c)) ,
              G(t) = sum over n >= 0 of (-1)^n g(t - 2 n D / c) ,
              g(t) = A P / (2 pi) (1 - cos(2 pi t / P)) for t > 0, else 0 ,

            within --rtol-out of W c A P / (2 pi).

            With rho = eps H / A, the rounding of the depth over the
            amplitude, --rtol-eps E adds E rho to R, --late-eps E_late adds
            E_late rho P / (2 pi) (the time of a phase error E_late rho) to
            S, and --rtol-out-eps E_out adds E_out rho to --rtol-out (all
            default 0). A wave of 1e-4 of
            the depth moves the surface of a cell by a few tens of roundings
            of the depth in single precision: these are for that rounding,
            set per case.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_balance as cb  # noqa: E402
import check_dam_break as cd  # noqa: E402
import check_plotfile as cp  # noqa: E402


def out_column(segment):
    """(time, stored, out_<segment>) of every line of water_balance.txt."""
    _, names, rows = cb.read_log("water_balance.txt")
    col = "out_" + segment
    if col not in names:
        sys.exit(f"FAIL: water_balance.txt has no column {col}: {names}")
    k = names.index(col)
    return [(r[names.index("time")], r[names.index("stored")], r[k]) for r in rows]


def riemann(level, h0, g, time, u0=0.0):
    """(q, x_end, state(x) -> (depth, discharge out of the domain), name)."""
    hg = max(level, 0.0)
    cg = math.sqrt(g * hg)
    if u0 != 0.0:
        if not (h0 > 0.0 and u0 > math.sqrt(g * h0)):
            sys.exit("FAIL: --u0 must be above sqrt(g H0): water that leaves faster than the"
                     " waves")
        if hg > h0:
            u = (hg - h0) * math.sqrt(g * (hg + h0) / (2.0 * hg * h0)) - u0
            s = (hg * u + h0 * u0) / (hg - h0)
            if s > 0.0:
                return -hg * u, s * time, (lambda x: (hg, -hg * u)), "jump"
        return h0 * u0, math.inf, (lambda x: (h0, h0 * u0)), "fast outflow"
    if h0 == 0.0:
        if not hg > 0.0:
            sys.exit("FAIL: --mode riemann: a dry bed needs a level above it")

        def fan(x):
            c = max(cg - x / (3.0 * time), 0.0)
            return c * c / g, -(c * c / g) * (cg + 2.0 * x / (3.0 * time))
        return -hg * cg, 3.0 * cg * time, fan, "dry bed"
    c0 = math.sqrt(g * h0)
    if hg > h0:
        u = (hg - h0) * math.sqrt(g * (hg + h0) / (2.0 * hg * h0))
        if not u < cg:
            sys.exit(f"FAIL: --mode riemann: the bore would enter at {u} m/s, not below the"
                     f" wave speed {cg} m/s: the level alone does not set this flow")
        return -hg * u, hg * u / (hg - h0) * time, (lambda x: (hg, -hg * u)), "bore"

    def fan(x):
        c = (2.0 * c0 + x / time) / 3.0
        return c * c / g, c * c / g * 2.0 * (c0 - c)
    if hg <= 4.0 / 9.0 * h0:
        return 8.0 / 27.0 * h0 * c0, c0 * time, fan, "critical"
    u = 2.0 * (c0 - cg)
    tail = (cg - u) * time
    return hg * u, c0 * time, (lambda x: (hg, hg * u) if x <= tail else fan(x)), "rarefaction"


def tide_series(a, period, c, dist):
    """F and G of the docstring."""
    w = 2.0 * math.pi / period
    lag = 2.0 * dist / c

    def series(t, f):
        s = 0.0
        n = 0
        while t - n * lag > 0.0:
            s += (-1) ** n * f(t - n * lag)
            n += 1
        return s
    return (lambda t: series(t, lambda s: a * math.sin(w * s)),
            lambda t: series(t, lambda s: a / w * (1.0 - math.cos(w * s))))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--segment", required=True, nargs="+")
    p.add_argument("--level", type=float, required=True)
    p.add_argument("--mode", choices=["rest", "fill", "riemann", "tide", "step"], required=True)
    p.add_argument("--side", choices=["xlo", "xhi", "ylo", "yhi"], default="xlo")
    p.add_argument("--rtol", type=float, default=1e-3)
    p.add_argument("--rtol-out", type=float)
    p.add_argument("--tol-eps", type=float, default=64.0)
    p.add_argument("--rtol-eps", type=float, default=0.0)
    p.add_argument("--late-eps", type=float, default=0.0)
    p.add_argument("--rtol-out-eps", type=float, default=0.0)
    p.add_argument("--gravity", type=float, default=9.81)
    p.add_argument("--h0", type=float)
    p.add_argument("--time", type=float)
    p.add_argument("--start", type=float, default=0.0)
    p.add_argument("--v0", type=float, default=0.0)
    p.add_argument("--u0", type=float, default=0.0)
    p.add_argument("--range", type=float, nargs=2, default=[-math.inf, math.inf])
    p.add_argument("--width", type=float)
    p.add_argument("--amplitude", type=float)
    p.add_argument("--period", type=float)
    p.add_argument("--depth", type=float)
    p.add_argument("--gauges", nargs="+", default=[])
    p.add_argument("--late", type=float)
    p.add_argument("--dt", type=float)
    p.add_argument("--late-gauges", nargs="+")
    p.add_argument("--differs", action="store_true")
    a = p.parse_args()
    for key, value, modes in (("--rtol-eps", a.rtol_eps, ("tide",)),
                              ("--late-eps", a.late_eps, ("tide",)),
                              ("--rtol-out-eps", a.rtol_out_eps, ("fill", "tide"))):
        if not value >= 0.0:
            sys.exit(f"FAIL: {key} must be >= 0, not {value}")
        if value != 0.0 and a.mode not in modes:
            sys.exit(f"FAIL: {key} is for --mode {' or '.join(modes)}, not {a.mode}")
    if a.late_eps != 0.0 and a.late is None:
        sys.exit("FAIL: --late-eps needs --late")
    g = a.gravity
    rtol_out = a.rtol if a.rtol_out is None else a.rtol_out

    plotfile = cp.last_plotfile(a.prefix)
    h, cells, real_size = cd.read(plotfile)
    time = h["time"] if a.time is None else a.time
    print(f"stage: {plotfile}, time {h['time']!r} s")
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    d = 0 if a.side[0] == "x" else 1
    high = a.side.endswith("hi")
    out = 1.0 if high else -1.0
    lo, hi = h["prob_lo"][d], h["prob_hi"][d]
    dx = h["dx"]
    area = dx[0] * dx[1]
    width = (h["prob_hi"][1 - d] - h["prob_lo"][1 - d]) if a.width is None else a.width
    segments = a.segment
    if len(segments) > 1 and a.mode != "rest":
        sys.exit(f"FAIL: --mode {a.mode} takes one segment")
    a.segment = segments[0]
    log = out_column(a.segment)
    errors = []

    def dist(i, j):
        centre = lo + ((i, j)[d] + 0.5) * dx[d]
        return (hi - centre) if high else (centre - lo)

    if a.mode in ("rest", "fill"):
        want = {ij: max(a.level - c[3], 0.0) for ij, c in cells.items()}
        scale = max(1.0, abs(a.level)) if a.mode == "rest" else max(want.values())
        if not scale > 0.0:
            sys.exit("FAIL: the level is below the bed of every cell")
        tol = a.tol_eps * eps * scale if a.mode == "rest" else a.rtol * scale
        worst_h = worst_q = 0.0
        for ij, c in cells.items():
            off_h = abs(c[0] - want[ij])
            off_q = max(abs(c[1]), abs(c[2]))
            worst_h = max(worst_h, off_h)
            worst_q = max(worst_q, off_q)
            if not off_h <= tol:
                errors.append(f"cell {ij}: depth {c[0]!r}, expected {want[ij]!r}")
            if a.mode == "rest" and not off_q <= tol:
                errors.append(f"cell {ij}: discharge {c[1]!r}, {c[2]!r}, expected 0")
        n_dry = sum(1 for v in want.values() if v == 0.0)
        print(f"stage: {len(cells)} cells, {n_dry} of them above the level; largest error"
              f" {worst_h:.3e} m in the depth (allowed {tol:.3e}), largest discharge"
              f" {worst_q:.3e} m2/s")
        if a.mode == "rest":
            for name in segments:
                rows = out_column(name)
                moved = max(abs(r[2]) for r in rows)
                allowed = a.tol_eps * eps * max(r[1] for r in rows)
                print(f"stage: out_{name} within {moved:.3e} m3 of zero on every line"
                      f" (allowed {allowed:.3e})")
                if not moved <= allowed:
                    errors.append(f"out_{name} reaches {moved!r} m3, above {allowed:.3e}")
        else:
            volume = sum(want.values()) * area
            stored, left = log[-1][1], log[-1][2]
            off = abs(left - (log[0][1] - volume))
            print(f"stage: stored {stored!r} m3, closed form {volume!r} m3;"
                  f" out_{a.segment} {left!r} m3, closed form {log[0][1] - volume!r} m3"
                  f" ({off / volume / eps:.3g} eps of the sum)")
            if not abs(stored - volume) <= a.rtol * volume:
                errors.append(f"stored volume {stored!r} m3, expected {volume!r}")
            if not off <= (a.rtol + a.rtol_out_eps * eps) * volume:
                errors.append(f"out_{a.segment} {left!r} m3, expected {log[0][1] - volume!r}")
    elif a.mode == "step":
        if a.dt is None or len(log) < 2:
            sys.exit("FAIL: --mode step needs --dt and a log of two lines")
        first = log[1][0] - log[0][0]
        print(f"stage: first step {first!r} s, expected {a.dt!r} s"
              f" ({abs(first - a.dt) / a.dt:.3g})")
        if not abs(first - a.dt) <= a.rtol * a.dt:
            errors.append(f"first step {first!r} s, expected {a.dt!r}")
    elif a.mode == "riemann":
        if a.h0 is None or a.h0 < 0.0:
            sys.exit("FAIL: --mode riemann needs --h0 >= 0")
        time -= a.start
        q, x_end, state, name = riemann(a.level, a.h0, g, time, a.u0)
        if a.v0 != 0.0 and name != "bore":
            sys.exit("FAIL: --v0 is for a bore")
        x_c = -q / max(a.level, 1e-300) * time  # where the water that was inside begins
        if not a.range[1] < x_end:
            sys.exit(f"FAIL: --mode riemann: the range must end before {x_end!r} m, where the"
                     f" {name} solution ends")
        scale_h = max(a.h0, max(a.level, 0.0))
        scale_q = max(abs(state(x)[1]) for x in (0.0, a.range[1]))
        print(f"stage: {name}: discharge out of the domain {q!r} m2/s, solution to"
              f" x = {x_end!r} m")
        worst_h = worst_q = worst_t = 0.0
        n = 0
        for (i, j), c in cells.items():
            x = dist(i, j)
            if a.v0 == 0.0:
                off_t = abs(c[2 - d])
                ok_t = off_t <= a.rtol * scale_q
            elif x <= 0.5 * x_c:
                off_t = abs(c[2 - d])
                ok_t = off_t <= a.rtol * a.level * abs(a.v0)
            elif 1.5 * x_c <= x <= a.range[1]:
                off_t = abs(c[2 - d] - a.level * a.v0)
                ok_t = off_t <= a.rtol * a.level * abs(a.v0)
            else:
                off_t, ok_t = 0.0, True
            worst_t = max(worst_t, off_t)
            if not ok_t:
                errors.append(f"cell {(i, j)} at x = {x} m: discharge along the side"
                              f" {c[2 - d]!r}")
            if not (a.range[0] <= x <= a.range[1]):
                continue
            n += 1
            he, qe = state(x)
            off_h = abs(c[0] - he) / scale_h
            off_q = abs(out * c[1 + d] - qe) / scale_q
            worst_h = max(worst_h, off_h)
            worst_q = max(worst_q, off_q)
            if not (off_h <= a.rtol and off_q <= a.rtol):
                errors.append(f"cell {(i, j)} at x = {x} m: depth {c[0]!r}, discharge"
                              f" {out * c[1 + d]!r}; expected {he!r}, {qe!r}")
        if n == 0:
            sys.exit(f"FAIL: no cell has x in {a.range}")
        left = log[-1][2]
        want = q * width * (log[-1][0] - a.start)
        print(f"stage: {n} cells compared, largest relative error {worst_h:.3g} in the depth"
              f" and {worst_q:.3g} in the discharge; along the side off by {worst_t:.3e} m2/s;"
              f" out_{a.segment} {left!r} m3, closed form {want!r} m3"
              f" ({abs(left - want) / abs(want):.3g})")
        if not abs(left - want) <= rtol_out * abs(want):
            errors.append(f"out_{a.segment} {left!r} m3, expected {want!r}")
    else:
        if None in (a.amplitude, a.period, a.depth) or not a.gauges:
            sys.exit("FAIL: --mode tide needs --amplitude, --period, --depth and --gauges")
        c = math.sqrt(g * a.depth)
        rho = eps * a.depth / a.amplitude
        rtol_g = a.rtol + a.rtol_eps * rho
        late_g = None if a.late is None else a.late + a.late_eps * rho * a.period / (2.0 * math.pi)
        rtol_out += a.rtol_out_eps * rho
        length = hi - lo
        wave, volume = tide_series(a.amplitude, a.period, c, length)
        for name in a.gauges:
            path = Path(f"gauge_{name}.txt")
            if not path.is_file():
                sys.exit(f"FAIL: {path} does not exist")
            m = re.search(r"at x = (\S+) m, y = (\S+) m", path.read_text().splitlines()[0])
            if not m:
                sys.exit(f"FAIL: {path}: no location in the first line")
            x = float(m.group(1 + d))
            x = (hi - x) if high else (x - lo)
            rows = [[float(v) for v in line.split()] for line in path.read_text().splitlines()
                    if line.strip() and not line.startswith("#")]

            def exact(t):
                return a.depth + wave(t - x / c) + wave(t + (x - 2.0 * length) / c)

            sq = 0.0
            worst = 0.0
            num = 0.0
            den = 0.0
            dtau = 1.0e-3 * a.period
            for r in rows:
                t = r[1]
                eta = exact(t)
                rate = (exact(t + dtau) - exact(t - dtau)) / (2.0 * dtau)
                sq += (r[3] - eta) ** 2
                worst = max(worst, abs(r[3] - eta))
                num -= (r[3] - eta) * rate
                den += rate * rate
            rms = math.sqrt(sq / len(rows))
            late = num / den
            print(f"stage: gauge {name} at {x} m from the side, {len(rows)} lines: root mean"
                  f" square error {rms / a.amplitude:.3g} A, largest {worst / a.amplitude:.3g} A,"
                  f" {late:.3e} s late")
            checked = a.late_gauges is None or name in a.late_gauges
            if late_g is not None and checked and not abs(late) <= late_g:
                errors.append(f"gauge {name}: {late:.3e} s late, above {late_g:.3g} s")
            if not rms <= rtol_g * a.amplitude:
                errors.append(f"gauge {name}: root mean square error {rms / a.amplitude:.3g} A,"
                              f" above {rtol_g:.3g} A")
        t_end = log[-1][0]
        want = -width * c * (volume(t_end) - volume(t_end - 2.0 * length / c))
        scale = width * c * a.amplitude * a.period / (2.0 * math.pi)
        left = log[-1][2]
        print(f"stage: out_{a.segment} {left!r} m3, closed form {want!r} m3"
              f" ({abs(left - want) / scale:.3g} of W c A P / (2 pi); allowed {rtol_out:.3g});"
              f" rho = eps H / A = {rho:.3g}")
        if not abs(left - want) <= rtol_out * scale:
            errors.append(f"out_{a.segment} {left!r} m3, expected {want!r}")

    if a.differs:
        # The run and every step of the check up to here went through; the
        # values must be off the solution.
        if not errors:
            sys.exit(f"FAIL: --differs: every value is on the {a.mode} solution")
        print(f"PASS: {len(errors)} value(s) off the {a.mode} solution, as --differs expects")
        return
    if errors:
        for e in errors[:10]:
            print(e)
        sys.exit(f"FAIL: {len(errors)} value(s) off the {a.mode} solution")
    print("PASS")


if __name__ == "__main__":
    main()
