#!/usr/bin/env python3
"""Compare the last plotfile of a run with wind or air pressure with a closed form.

  check_surge.py PREFIX --mode rest|uniform|field|setup|match [options]

With W the wind (m/s), G the gradient of the air pressure (Pa/m), C_d the
drag coefficient, rho_a and rho_w the densities of the air and of the water
and g gravity, the discharge q of a cell of depth h gains

  dq/dt = T - h S g ,   T = (rho_a / rho_w) C_d |W| W ,   S = G / (rho_w g) .

W and G come from --wind and --gradient (constants) or from --table, a file
of flume.surge.file read with --interpolation. As the solver does, the
stress T is computed at the entries of the table and runs between them as
the interpolation says.

  rest      Still water under a pressure gradient: the surface is
            eta = L - S . (x - x_c) + k |x - x_c|^2, with L (--level) the
            elevation at the centre x_c of the domain and k (--curvature,
            default 0) that of a pressure p = p_0 - rho_w g k |x - x_c|^2. Every cell must hold the depth
            max(eta - bed, 0) and no discharge, within --tol-eps machine
            epsilons of the largest depth; with --segment NAME the column
            out_NAME of every line of water_balance.txt must be 0 within
            --tol-eps epsilons of the stored volume.
  uniform   Every cell holds the same state: the depth --depth within
            --tol-eps epsilons, and the discharge
              with --manning n: the steady one, of size
                sqrt(|F| h^(7/3) / (g n^2)) along F = T - h S g at the time of
                the plotfile;
              without: the integral of F from 0 to the time of the plotfile
            within --rtol of its size. --still: the forcing is zero, and
            the discharge must be exactly zero.
  field     A wind that varies in space, read from --fields: lines of
            "time a0 a1 a2 b0 b1 b2", with W_x = a0 + a1 x + a2 y and
            W_y = b0 + b1 x + b2 y at each time, run in time by
            --interpolation as a table. The stress T of each cell is
            computed at the times of the file from the formula at the cell
            centre. The wind must not drive water across the rows (or
            columns) it varies along: each cell then holds the depth
            --depth less S . (x - x_c), S from a constant --gradient (0 by
            default), within --tol-eps epsilons and
              with --manning n: the steady discharge of size
                sqrt(|T| h^(7/3) / (g n^2)) along T at the time of the
                plotfile;
              without: the integral of T from 0 to the time of the plotfile,
            within --rtol of the largest discharge.
  setup     Wind setup in a closed basin along x with a flat bed: at rest
            g h dh/dx = T, so h^2 = C + 2 T x / g, with C set by the volume,
            the mean depth --depth. The mean depth of each column of cells
            must be within --rtol of the rise from one end to the other, and
            the largest speed below --speed (m/s).
  match     The last plotfile is that of the run in --reference, of the
            same step and time (within --rtol of it, or 1e-12 if larger): the
            depth and the discharge of every cell
            within --rtol of the largest of each, and the water must move
            (a discharge above 1e-3 m2/s somewhere). For two decks that
            give the same forcing in two ways.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_balance as cb  # noqa: E402
import check_dam_break as cd  # noqa: E402


def last_plotfile(prefix):
    """The plotfile <prefix><step> with the largest step, in the current directory."""
    pat = re.compile(re.escape(prefix) + r"(\d{5,})$")
    found = [(int(m.group(1)), f) for f in Path(".").iterdir()
             if f.is_dir() and (m := pat.match(f.name))]
    if not found:
        sys.exit(f"FAIL: no plotfile {prefix}<step> in {Path('.').resolve()}")
    return max(found)[1]


def read_table(path):
    """Lines of time, wind x, wind y, gradient x, gradient y."""
    rows = []
    for line in Path(path).read_text().splitlines():
        tok = line.split("#")[0].split()
        if tok:
            rows.append([float(t) for t in tok])
    return rows


class Series:
    """A value given at times, step or linear between them, held outside."""

    def __init__(self, time, value, linear):
        self.t, self.v, self.linear = time, value, linear

    def value(self, t):
        if t < self.t[0]:
            return self.v[0]
        if t >= self.t[-1]:
            return self.v[-1]
        k = max(i for i in range(len(self.t)) if self.t[i] <= t)
        if not self.linear:
            return self.v[k]
        w = (t - self.t[k]) / (self.t[k + 1] - self.t[k])
        return self.v[k] + w * (self.v[k + 1] - self.v[k])

    def integral(self, t0, t1):
        """Exact, piece by piece between the entries inside (t0, t1)."""
        cuts = [t0] + [t for t in self.t if t0 < t < t1] + [t1]
        total = 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            if self.linear:
                # Linear from a to b: the value at the middle.
                total += (b - a) * self.value(0.5 * (a + b))
            else:
                total += (b - a) * self.value(a)
        return total


def forcing(a):
    """(T_x, T_y, S_x, S_y) as Series."""
    if a.table:
        rows = read_table(a.table)
        linear = a.interpolation == "linear"
    else:
        rows = [[0.0, a.wind[0], a.wind[1], a.gradient[0], a.gradient[1]]]
        linear = False
    time = [r[0] for r in rows]
    c = a.air / a.water * a.drag
    out = []
    for d in (0, 1):
        out.append(Series(time, [c * math.hypot(r[1], r[2]) * r[1 + d] for r in rows], linear))
    for d in (0, 1):
        out.append(Series(time, [r[3 + d] / (a.water * a.gravity) for r in rows], linear))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--mode", choices=["rest", "uniform", "field", "setup", "match"], required=True)
    p.add_argument("--wind", type=float, nargs=2, default=[0.0, 0.0])
    p.add_argument("--gradient", type=float, nargs=2, default=[0.0, 0.0])
    p.add_argument("--table")
    p.add_argument("--interpolation", choices=["step", "linear"], default="linear")
    p.add_argument("--drag", type=float, default=0.0)
    p.add_argument("--air", type=float, default=1.225)
    p.add_argument("--water", type=float, default=1000.0)
    p.add_argument("--gravity", type=float, default=9.81)
    p.add_argument("--level", type=float)
    p.add_argument("--curvature", type=float, default=0.0)
    p.add_argument("--fields")
    p.add_argument("--depth", type=float)
    p.add_argument("--manning", type=float)
    p.add_argument("--segment")
    p.add_argument("--reference")
    p.add_argument("--rtol", type=float, default=1e-3)
    p.add_argument("--tol-eps", type=float, default=64.0)
    p.add_argument("--speed", type=float)
    p.add_argument("--still", action="store_true")
    a = p.parse_args()
    g = a.gravity

    plotfile = last_plotfile(a.prefix)
    h, cells, real_size = cd.read(plotfile)
    time = h["time"]
    eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
    print(f"surge: {plotfile}, time {time!r} s")
    tx, ty, sx, sy = forcing(a)
    lo, hi, dx = h["prob_lo"], h["prob_hi"], h["dx"]
    errors = []

    if a.mode == "rest":
        if a.level is None:
            sys.exit("FAIL: --mode rest needs --level")
        s = (sx.value(time), sy.value(time))
        xc = (0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]))
        want = {}
        for (i, j), c in cells.items():
            x = lo[0] + (i + 0.5) * dx[0]
            y = lo[1] + (j + 0.5) * dx[1]
            r2 = (x - xc[0]) ** 2 + (y - xc[1]) ** 2
            eta = a.level - s[0] * (x - xc[0]) - s[1] * (y - xc[1]) + a.curvature * r2
            want[(i, j)] = max(eta - c[3], 0.0)
        scale = max(1.0, max(want.values()))
        tol = a.tol_eps * eps * scale
        worst_h = worst_q = 0.0
        wet = 0
        for ij, c in cells.items():
            off_h = abs(c[0] - want[ij])
            off_q = max(abs(c[1]), abs(c[2]))
            worst_h, worst_q = max(worst_h, off_h), max(worst_q, off_q)
            wet += c[0] > 0.0
            if not off_h <= tol:
                errors.append(f"cell {ij}: depth {c[0]!r}, expected {want[ij]!r}")
            if not off_q <= tol:
                errors.append(f"cell {ij}: discharge {c[1]!r}, {c[2]!r}, expected 0")
        rise = max(abs(s[0]) * (hi[0] - lo[0]), abs(s[1]) * (hi[1] - lo[1]),
                   abs(a.curvature) * 0.25 * ((hi[0] - lo[0]) ** 2 + (hi[1] - lo[1]) ** 2))
        print(f"surge: {wet} of {len(cells)} cells wet, surface rise {rise!r} m across the"
              f" domain, depth off by {worst_h!r} m, discharge by {worst_q!r} m2/s"
              f" (tolerance {tol!r})")
        if not rise > 1000.0 * tol:
            errors.append("the pressure does not tilt the surface: nothing is tested")
        if wet in (0, len(cells)) and a.segment is None:
            print("surge: note: no shore in this run")
        if a.segment is not None:
            _, names, rows = cb.read_log("water_balance.txt")
            col = "out_" + a.segment
            if col not in names:
                sys.exit(f"FAIL: water_balance.txt has no column {col}: {names}")
            k, ks = names.index(col), names.index("stored")
            worst = max(abs(r[k]) for r in rows)
            stored = max(abs(r[ks]) for r in rows)
            print(f"surge: {col} at most {worst!r} m3 of {stored!r} m3 stored")
            if not worst <= a.tol_eps * eps * 16.0 * stored:
                errors.append(f"{col} reaches {worst!r} m3, expected 0")

    elif a.mode == "uniform":
        if a.depth is None:
            sys.exit("FAIL: --mode uniform needs --depth")
        hd = a.depth
        if a.manning is not None:
            f = (tx.value(time) - hd * g * sx.value(time), ty.value(time) - hd * g * sy.value(time))
            size = math.sqrt(math.hypot(*f) * hd ** (7.0 / 3.0) / g) / a.manning
            want = tuple(size * c / math.hypot(*f) for c in f)
        else:
            want = (tx.integral(0.0, time) - hd * g * sx.integral(0.0, time),
                    ty.integral(0.0, time) - hd * g * sy.integral(0.0, time))
        size = math.hypot(*want)
        if a.still != (size == 0.0):
            sys.exit("FAIL: the expected discharge is zero with --still, and only then")
        first = next(iter(cells.values()))
        spread = max(max(abs(c[n] - first[n]) for n in range(3)) for c in cells.values())
        off_h = max(abs(c[0] - hd) for c in cells.values())
        off_q = max(math.hypot(c[1] - want[0], c[2] - want[1]) for c in cells.values())
        print(f"surge: discharge {first[1]!r}, {first[2]!r} m2/s, expected {want[0]!r},"
              f" {want[1]!r}: off by {off_q!r} m2/s (tolerance {a.rtol * size!r});"
              f" depth off by {off_h!r} m, cells differ by {spread!r}")
        tol = a.tol_eps * eps * max(1.0, hd, size)
        if not spread <= tol:
            errors.append(f"the cells differ by {spread!r}; the state must be uniform")
        if not off_h <= tol:
            errors.append(f"the depth is off by {off_h!r} m")
        if not off_q <= a.rtol * size:
            errors.append(f"the discharge is off by {off_q!r} m2/s")

    elif a.mode == "match":
        if a.reference is None:
            sys.exit("FAIL: --mode match needs --reference")
        ref_dir = Path(a.reference)
        ref_pf = ref_dir / plotfile.name
        if not ref_pf.is_dir():
            sys.exit(f"FAIL: the reference has no plotfile {plotfile.name} in {ref_dir}")
        rh, rcells, _ = cd.read(ref_pf)
        if not abs(rh["time"] - time) <= max(a.rtol, 1e-12) * abs(time):
            errors.append(f"the time is {time!r} s, the reference's {rh['time']!r} s")
        if set(rcells) != set(cells):
            sys.exit("FAIL: the cells are not those of the reference")
        worst = []
        for n in range(3):
            scale = max(abs(c[n]) for c in rcells.values())
            off = max(abs(cells[ij][n] - rcells[ij][n]) for ij in cells)
            worst.append((off, scale))
        print(f"surge: {plotfile} against {ref_pf}: depth off by {worst[0][0]!r} of up to"
              f" {worst[0][1]!r} m, discharge by {max(worst[1][0], worst[2][0])!r} of up to"
              f" {max(worst[1][1], worst[2][1])!r} m2/s (rtol {a.rtol!r})")
        if not max(worst[1][1], worst[2][1]) > 1e-3:
            errors.append("the water hardly moves: nothing is tested")
        for n, (off, scale) in enumerate(worst):
            if not off <= a.rtol * scale:
                errors.append(f"component {n} is off by {off!r}, more than {a.rtol!r} of {scale!r}")

    elif a.mode == "field":
        if a.depth is None or a.fields is None:
            sys.exit("FAIL: --mode field needs --depth and --fields")
        s = (sx.value(time), sy.value(time))
        xc = (0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]))
        rows = read_table(a.fields)
        ftime = [r[0] for r in rows]
        linear = a.interpolation == "linear"
        c_t = a.air / a.water * a.drag
        want = {}
        depth = {}
        for (i, j) in cells:
            x = lo[0] + (i + 0.5) * dx[0]
            y = lo[1] + (j + 0.5) * dx[1]
            hd = a.depth - s[0] * (x - xc[0]) - s[1] * (y - xc[1])
            depth[(i, j)] = hd
            wind = [(r[1] + r[2] * x + r[3] * y, r[4] + r[5] * x + r[6] * y) for r in rows]
            tser = [Series(ftime, [c_t * math.hypot(*w) * w[d] for w in wind], linear)
                    for d in (0, 1)]
            if a.manning is not None:
                f = (tser[0].value(time), tser[1].value(time))
                size = math.sqrt(math.hypot(*f) * hd ** (7.0 / 3.0) / g) / a.manning
                want[(i, j)] = tuple(size * c / math.hypot(*f) if size > 0 else 0.0 for c in f)
            else:
                want[(i, j)] = (tser[0].integral(0.0, time), tser[1].integral(0.0, time))
        size = max(math.hypot(*w) for w in want.values())
        if not size > 0.0:
            sys.exit("FAIL: the expected discharge is zero in every cell: nothing is tested")
        spread = max(math.hypot(*w) for w in want.values()) - min(math.hypot(*w) for w in want.values())
        off_h = max(abs(c[0] - depth[ij]) for ij, c in cells.items())
        off_q = max(math.hypot(c[1] - want[ij][0], c[2] - want[ij][1]) for ij, c in cells.items())
        hd = max(depth.values())
        print(f"surge: discharge up to {size!r} m2/s, varying by {spread!r} over the cells;"
              f" off by {off_q!r} m2/s (tolerance {a.rtol * size!r}); depth off by {off_h!r} m")
        if not spread > 0.1 * size:
            errors.append("the expected discharge hardly varies over the cells: the field is"
                          " not tested")
        if not off_h <= a.tol_eps * eps * max(1.0, hd):
            errors.append(f"the depth is off by {off_h!r} m")
        if not off_q <= a.rtol * size:
            errors.append(f"the discharge is off by {off_q!r} m2/s")

    else:
        if a.depth is None or a.speed is None:
            sys.exit("FAIL: --mode setup needs --depth and --speed")
        t = tx.value(time)
        length = hi[0] - lo[0]
        if not t > 0.0:
            sys.exit("FAIL: --mode setup needs a wind along +x at the time of the plotfile")
        slope2 = 2.0 * t / g

        def mean_depth(c):
            return (2.0 / (3.0 * slope2)) * ((c + slope2 * length) ** 1.5 - c ** 1.5) / length
        c_lo, c_hi = 0.0, a.depth ** 2
        if not mean_depth(c_lo) < a.depth:
            sys.exit("FAIL: the wind dries the upwind end; the closed form does not hold")
        for _ in range(200):
            mid = 0.5 * (c_lo + c_hi)
            if mean_depth(mid) < a.depth:
                c_lo = mid
            else:
                c_hi = mid
        const = 0.5 * (c_lo + c_hi)
        rise = math.sqrt(const + slope2 * length) - math.sqrt(const)
        nx = h["domain_hi"][0] + 1
        ny = h["domain_hi"][1] + 1
        worst = 0.0
        speed = 0.0
        for i in range(nx):
            col = [cells[(i, j)] for j in range(ny)]
            mean = sum(c[0] for c in col) / ny
            x = (i + 0.5) * dx[0]
            want = math.sqrt(const + slope2 * x)
            worst = max(worst, abs(mean - want))
            speed = max(speed, max(math.hypot(c[1], c[2]) / c[0] for c in col))
        print(f"surge: rise {rise!r} m from end to end, depth off by {worst!r} m,"
              f" {worst / rise!r} of the rise (tolerance {a.rtol!r}); largest speed"
              f" {speed!r} m/s (limit {a.speed!r})")
        if not worst <= a.rtol * rise:
            errors.append(f"the depth is off by {worst / rise!r} of the rise")
        if not speed <= a.speed:
            errors.append(f"the water moves at {speed!r} m/s; it must be at rest")

    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        sys.exit(f"FAIL: {len(errors)} check(s) failed")
    print("surge: PASS")


if __name__ == "__main__":
    main()
