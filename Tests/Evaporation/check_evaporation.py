#!/usr/bin/env python3
"""Check FLUME runs with evaporation against closed-form numbers.

    check_evaporation.py <prefix> [options]

Every plotfile <prefix><step> in the directory is read (at least N with
--n-plotfiles). The plotfiles must hold the fields of the state, the bed and
the surface, then evaporated_depth. Rates are in mm/h, as in the inputs. The
domain is closed and flat, and every cell is the same.

With H0 the depth at t = 0 (--initial-depth, m) and I(t) the integral of the
evaporation rate E (one value, --rate E, or a table, --table FILE, held
between the entries or linear between them with --linear), every cell of a
run with no rain must hold

    evaporated_depth = min(I(t), H0) ,   depth = H0 - evaporated_depth .

With rain (--hyetograph FILE, the rate r held from each entry to the next;
E is then one value) the depth follows, between two entries of the table,

    dh/dt = r - E   while h > 0 or r > E ,   h = 0 otherwise,

and the cell loses E while it holds water and r while it is dry: a dry cell
loses no more than the rain it gets, and what it could not lose is not owed
later. With P(t) the rain fallen, evaporated_depth is H0 + P(t) less that
depth. The solver's steps give the same numbers when a step ends at every
entry of the hyetograph. The numbers are computed here from the time of the
plotfile, independently of the solver's steps. The tolerance is --tol-eps
epsilons (of the precision the data are written in) of H0 + P(t). Each
cell's depth plus evaporated_depth must be H0 + P(t) within --ledger-eps
epsilons.

Where the expected depth is 0 the cell must be dry: depth exactly 0 and no
discharge. --expect-dry requires that of the last plotfile, with
evaporated_depth equal to H0 to the last bit when there is no rain.

The discharges must be exactly 0, or with --velocity U V (a periodic domain
whose water moves at a uniform velocity) depth times (U, V) while the depth
is above --dry-depth (default 1e-6 m), and exactly 0 at or below it: water
that evaporates takes its share of the discharge.

--expect-final-mm V pins evaporated_depth of the last plotfile to V mm,
within --final-rtol of V plus the tolerance above.
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

MM = 1.0e-3
MM_PER_H = 1.0 / 3.6e6
VARS = cp.VARS + ["evaporated_depth"]
I_H, I_QX, I_QY, I_E = 0, 1, 2, len(VARS) - 1


def read(plotfile):
    for f in (plotfile / "Header", plotfile / "Level_0" / "Cell_H"):
        if not f.is_file():
            sys.exit(f"FAIL: {f} does not exist")
    h = cp.read_header(plotfile / "Header")
    if h["vars"] != VARS:
        sys.exit(f"FAIL: {plotfile}: variables {h['vars']}, expected {VARS}")
    _, fab_on_disk = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, real_size = cp.read_cell_data(plotfile / "Level_0", fab_on_disk)
    nx = h["domain_hi"][0] + 1
    ny = h["domain_hi"][1] + 1
    if len(cells) != nx * ny:
        sys.exit(f"FAIL: {plotfile}: {len(cells)} cells, expected {nx * ny}")
    return cells, real_size, h["time"]


def read_table(path):
    time, rate = [], []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if line:
            time.append(float(line[0]))
            rate.append(float(line[1]) * MM_PER_H)
    return time, rate


def integral(time, rate, t, linear):
    """The integral from the first time to t of the table: the rate held from
    each entry to the next, or linear between them; the first rate before the
    first time and the last after the last."""
    if t <= time[0]:
        return rate[0] * (t - time[0])
    total = 0.0
    for k in range(len(time) - 1):
        a, b = time[k], time[k + 1]
        ra, rb = rate[k], rate[k + 1]
        if t <= b:
            if linear:
                r_t = ra + (rb - ra) * (t - a) / (b - a)
                return total + 0.5 * (ra + r_t) * (t - a)
            return total + ra * (t - a)
        total += (0.5 * (ra + rb) if linear else ra) * (b - a)
    return total + rate[-1] * (t - time[-1])


def held(time, rate, t):
    """The rate held from each entry to the next, at t."""
    r = rate[0]
    for tk, rk in zip(time, rate):
        if tk <= t:
            r = rk
    return r


def depth_under_rain(h0, r_time, r_rate, e_rate, t):
    """The depth at t of a cell that starts with h0 and gets the rain of the
    table while it evaporates at e_rate: exact between the entries."""
    h, prev = h0, 0.0
    for b in sorted(tk for tk in r_time if 0.0 < tk < t) + [t]:
        r = held(r_time, r_rate, prev)
        h = max(h + (r - e_rate) * (b - prev), 0.0)
        prev = b
    return h


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--rate", type=float)
    p.add_argument("--table", type=Path)
    p.add_argument("--linear", action="store_true")
    p.add_argument("--hyetograph", type=Path)
    p.add_argument("--initial-depth", type=float, default=0.0)
    p.add_argument("--velocity", type=float, nargs=2)
    p.add_argument("--dry-depth", type=float, default=1.0e-6)
    p.add_argument("--tol-eps", type=float, default=8.0)
    p.add_argument("--ledger-eps", type=float, default=4.0)
    p.add_argument("--expect-dry", action="store_true")
    p.add_argument("--expect-final-mm", type=float)
    p.add_argument("--final-rtol", type=float, default=1.0e-12)
    p.add_argument("--n-plotfiles", type=int, default=2)
    a = p.parse_args()
    if (a.rate is None) == (a.table is None):
        sys.exit("give --rate or --table")
    if a.hyetograph and a.rate is None:
        sys.exit("--hyetograph needs --rate")

    if a.rate is not None:
        e_time, e_rate = [0.0], [a.rate * MM_PER_H]
    else:
        e_time, e_rate = read_table(a.table)

    def evaporation(t):
        return integral(e_time, e_rate, t, a.linear) - integral(e_time, e_rate, 0.0, a.linear)

    if a.hyetograph:
        r_time, r_rate = read_table(a.hyetograph)

        def rain(t):
            return integral(r_time, r_rate, t, False) - integral(r_time, r_rate, 0.0, False)
    else:
        def rain(t):
            return 0.0

    # In the order of the steps: plt100000 sorts before plt80000 by name.
    plotfiles = sorted((d for d in Path(".").iterdir()
                        if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name)),
                       key=lambda d: int(d.name[len(a.prefix):]))
    if len(plotfiles) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(plotfiles)} plotfile(s) {a.prefix}*, expected at least "
                 f"{a.n_plotfiles}")

    errors = []
    worst = worst_l = 0.0
    final = None
    n_dry = 0
    for plotfile in plotfiles:
        cells, real_size, t = read(plotfile)
        eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
        water = a.initial_depth + rain(t)
        if a.hyetograph:
            want_h = depth_under_rain(a.initial_depth, r_time, r_rate, e_rate[0], t)
            want_e = water - want_h
        else:
            want_e = min(evaporation(t), water)
            want_h = water - want_e
        dry = want_h == 0.0
        tol = a.tol_eps * eps * water
        tol_l = a.ledger_eps * eps * water
        last = plotfile == plotfiles[-1]
        for (i, j), v in sorted(cells.items()):
            where = f"{plotfile.name} cell ({i}, {j})"
            h, e = v[I_H], v[I_E]
            err = max(abs(e - want_e), abs(h - want_h))
            if tol > 0.0:
                worst = max(worst, err / tol)
            if not err <= tol:
                errors.append(f"{where}: depth {h!r} and evaporated_depth {e!r}, expected "
                              f"{want_h!r} and {want_e!r}")
            err = abs(h + e - water)
            if tol_l > 0.0:
                worst_l = max(worst_l, err / tol_l)
            if not err <= tol_l:
                errors.append(f"{where}: depth {h!r} plus evaporated_depth {e!r} is not "
                              f"{water!r}")
            if dry and h != 0.0:
                errors.append(f"{where}: depth {h!r}, expected a dry cell")
            if a.velocity and h > a.dry_depth:
                for q, u, name in ((v[I_QX], a.velocity[0], "x"), (v[I_QY], a.velocity[1], "y")):
                    if not abs(q - h * u) <= a.tol_eps * eps * max(water, h) * max(1.0, abs(u)):
                        errors.append(f"{where}: discharge_{name} {q!r}, expected {h * u!r}")
            elif v[I_QX] != 0.0 or v[I_QY] != 0.0:
                errors.append(f"{where}: discharge ({v[I_QX]!r}, {v[I_QY]!r}), expected 0")
            if last:
                final = e if final is None else final
                if h == 0.0 and v[I_QX] == 0.0 and v[I_QY] == 0.0:
                    n_dry += 1
                if a.expect_dry and not a.hyetograph and e != a.initial_depth:
                    errors.append(f"{where}: evaporated_depth {e!r}, expected the initial "
                                  f"depth {a.initial_depth!r} to the last bit")
    if a.expect_dry and n_dry != len(cells):
        errors.append(f"{plotfiles[-1].name}: {n_dry} dry cell(s), expected {len(cells)}")
    if a.expect_final_mm is not None:
        want = a.expect_final_mm * MM
        if not abs(final - want) <= a.final_rtol * want + tol:
            errors.append(f"{plotfiles[-1].name}: evaporated_depth {final!r} m, expected "
                          f"{want!r} m")
    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        sys.exit(f"FAIL: {len(errors)} difference(s) in {len(plotfiles)} plotfile(s)")
    print(f"PASS: {len(plotfiles)} plotfile(s) {a.prefix}*: depth and evaporated_depth within "
          f"{worst:.3g} of their tolerance, each cell's water within {worst_l:.3g}; "
          f"{final / MM:.6g} mm evaporated at the end")


if __name__ == "__main__":
    main()
