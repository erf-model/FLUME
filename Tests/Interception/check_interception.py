#!/usr/bin/env python3
"""Check FLUME runs with canopy interception against closed-form numbers.

    check_interception.py <prefix> [options]

Every plotfile <prefix><step> in the directory is read (at least N with
--n-plotfiles). The plotfiles must hold the fields of the state, the bed and
the surface, then intercepted_depth, then infiltrated_depth with
--curve-number. Rain rates are in mm/h and capacities in mm, as in the
inputs. Tolerances are K epsilons (of the precision the data are written in,
--tol-eps) times the size of the number compared; they do not grow with the
steps, since the store is a compensated sum.

The rain fallen on every cell at time t is P(t) = R t (--rain R) or the
integral of a hyetograph whose rate is held from each entry to the next
(--hyetograph FILE). With C the capacity of the cell (--capacity C, or
--capacity-map FILE, each cell taking the raster cell that holds its centre)
every cell must hold

    intercepted_depth = min(P, C) ,

whatever the water on the ground does (within --tol-eps epsilons of P, and
of C once the store is full). This is computed here from the time
of the plotfile, independently of the solver's steps. In the last plotfile
the number of cells whose store holds C > 0 (within --tol-eps epsilons of
C, read from the run) must be --expect-full,
and the number with C = 0 that hold exactly 0 must be --expect-bare.

--flat
    The domain is closed and flat and stays still: with H0 the depth at
    t = 0 (--initial-depth, m, default 0) the depth must be
    H0 + P - intercepted_depth - infiltrated_depth and the discharges
    exactly 0, and each cell's depth plus what it lost must be H0 + P within
    --ledger-eps epsilons of that.

--curve-number CN
    Curve-number infiltration acts on the throughfall T = P - min(P, C):
    with S = 25.4 (1000 / CN - 10) mm and Ia = lambda S (--ia-ratio, default
    0.2), infiltrated_depth must be T for T <= Ia and
    T - (T - Ia)^2 / (T - Ia + S) above.

--balance
    A closed domain: in every plotfile the sum over the cells of the depth
    and the depths lost is the number of cells times P, within --balance-rtol
    of that.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402

MM = 1.0e-3
MM_PER_H = 1.0 / 3.6e6


def read(plotfile, want_vars):
    for f in (plotfile / "Header", plotfile / "Level_0" / "Cell_H"):
        if not f.is_file():
            sys.exit(f"FAIL: {f} does not exist")
    h = cp.read_header(plotfile / "Header")
    if h["vars"] != want_vars:
        sys.exit(f"FAIL: {plotfile}: variables {h['vars']}, expected {want_vars}")
    _, fab_on_disk = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, real_size = cp.read_cell_data(plotfile / "Level_0", fab_on_disk)
    nx = h["domain_hi"][0] + 1
    ny = h["domain_hi"][1] + 1
    if len(cells) != nx * ny:
        sys.exit(f"FAIL: {plotfile}: {len(cells)} cells, expected {nx * ny}")
    return h, cells, real_size


def read_raster(path):
    """A raster as a function of a point: the value of the cell holding it."""
    head, values = {}, []
    for line in Path(path).read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0][0].isalpha():
            head[parts[0].lower()] = float(parts[1])
        else:
            values.append([float(v) for v in parts])
    nx, ny = int(head["ncols"]), int(head["nrows"])
    x0, y0, cs = head["xllcorner"], head["yllcorner"], head["cellsize"]

    def at(x, y):
        i = min(int(math.floor((x - x0) / cs)), nx - 1)
        j = min(int(math.floor((y - y0) / cs)), ny - 1)
        return values[ny - 1 - j][i]
    return at


def read_table(path):
    time, rate = [], []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if line:
            time.append(float(line[0]))
            rate.append(float(line[1]) * MM_PER_H)
    return time, rate


def held_integral(time, rate, t):
    """The integral from 0 to t of the rate held from each entry to the next
    (the first rate before the first time, the last after the last)."""
    def from_first(tt):
        if tt <= time[0]:
            return rate[0] * (tt - time[0])
        total = 0.0
        for k in range(len(time) - 1):
            if tt <= time[k + 1]:
                return total + rate[k] * (tt - time[k])
            total += rate[k] * (time[k + 1] - time[k])
        return total + rate[-1] * (tt - time[-1])
    return from_first(t) - from_first(0.0)


def cn_loss(p, cn, ratio):
    s = 25.4 * (1000.0 / cn - 10.0) * MM
    ia = ratio * s
    if p <= ia:
        return p
    return p - (p - ia) ** 2 / (p - ia + s)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--capacity", type=float)
    p.add_argument("--capacity-map", type=Path)
    p.add_argument("--rain", type=float)
    p.add_argument("--hyetograph", type=Path)
    p.add_argument("--flat", action="store_true")
    p.add_argument("--initial-depth", type=float, default=0.0)
    p.add_argument("--curve-number", type=float)
    p.add_argument("--ia-ratio", type=float, default=0.2)
    p.add_argument("--balance", action="store_true")
    p.add_argument("--balance-rtol", type=float, default=1.0e-12)
    p.add_argument("--tol-eps", type=float, default=8.0)
    p.add_argument("--ledger-eps", type=float, default=4.0)
    p.add_argument("--expect-full", type=int)
    p.add_argument("--expect-bare", type=int)
    p.add_argument("--n-plotfiles", type=int, default=2)
    a = p.parse_args()
    if (a.capacity is None) == (a.capacity_map is None):
        sys.exit("give --capacity or --capacity-map")
    if (a.rain is None) == (a.hyetograph is None):
        sys.exit("give --rain or --hyetograph")

    names = cp.VARS + ["intercepted_depth"]
    if a.curve_number is not None:
        names.append("infiltrated_depth")
    i_h, i_qx, i_qy = 0, 1, 2
    i_s = len(cp.VARS)
    i_f = i_s + 1

    if a.rain is not None:
        def rain_total(t):
            return a.rain * MM_PER_H * t
    else:
        time, rate = read_table(a.hyetograph)

        def rain_total(t):
            return held_integral(time, rate, t)
    cap_at = read_raster(a.capacity_map) if a.capacity_map else None

    # In the order of the steps: plt100000 sorts before plt80000 by name.
    plotfiles = sorted((d for d in Path(".").iterdir()
                        if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name)),
                       key=lambda d: int(d.name[len(a.prefix):]))
    if len(plotfiles) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(plotfiles)} plotfile(s) {a.prefix}*, expected at least "
                 f"{a.n_plotfiles}")

    errors = []
    worst_s = worst_f = worst_l = worst_b = 0.0
    full = bare = 0
    for plotfile in plotfiles:
        head, cells, real_size = read(plotfile, names)
        eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
        t = head["time"]
        rain = rain_total(t)
        last = plotfile == plotfiles[-1]
        total = 0.0
        for (i, j), v in sorted(cells.items()):
            if cap_at:
                x = head["prob_lo"][0] + (i + 0.5) * head["dx"][0]
                y = head["prob_lo"][1] + (j + 0.5) * head["dx"][1]
                cap = cap_at(x, y) * MM
            else:
                cap = a.capacity * MM
            want_s = min(rain, cap)
            got_s = v[i_s]
            tol_s = a.tol_eps * eps * (cap if rain >= cap else rain)
            err = abs(got_s - want_s)
            if tol_s > 0.0:
                worst_s = max(worst_s, err / tol_s)
            if not err <= tol_s:
                errors.append(f"{plotfile.name} cell ({i}, {j}): intercepted_depth {got_s!r}, "
                              f"expected min(P, C) = {want_s!r} (P = {rain!r}, C = {cap!r})")
            if cap == 0.0 and got_s != 0.0:
                errors.append(f"{plotfile.name} cell ({i}, {j}): intercepted_depth {got_s!r} "
                              f"on a cell with no canopy")
            if last:
                if cap == 0.0 and got_s == 0.0:
                    bare += 1
                # Counted from the run's store, not from the rain and the map.
                if cap > 0.0 and abs(got_s - cap) <= a.tol_eps * eps * cap:
                    full += 1
            lost = got_s
            if a.curve_number is not None:
                through = rain - want_s
                want_f = cn_loss(through, a.curve_number, a.ia_ratio)
                tol_f = a.tol_eps * eps * max(rain, cap)
                err = abs(v[i_f] - want_f)
                if tol_f > 0.0:
                    worst_f = max(worst_f, err / tol_f)
                if not err <= tol_f:
                    errors.append(f"{plotfile.name} cell ({i}, {j}): infiltrated_depth "
                                  f"{v[i_f]!r}, expected {want_f!r} for a throughfall of "
                                  f"{through!r}")
                lost += v[i_f]
            if a.flat:
                if v[i_qx] != 0.0 or v[i_qy] != 0.0:
                    errors.append(f"{plotfile.name} cell ({i}, {j}): discharge "
                                  f"({v[i_qx]!r}, {v[i_qy]!r}), expected 0")
                water = a.initial_depth + rain
                tol_l = a.ledger_eps * eps * water
                err = abs(v[i_h] + lost - water)
                if tol_l > 0.0:
                    worst_l = max(worst_l, err / tol_l)
                if not err <= tol_l:
                    errors.append(f"{plotfile.name} cell ({i}, {j}): depth {v[i_h]!r} plus the "
                                  f"depth lost {lost!r} is not the water it got {water!r}")
            if not v[i_h] >= 0.0:
                errors.append(f"{plotfile.name} cell ({i}, {j}): depth {v[i_h]!r}")
            total += v[i_h] + lost
        if a.balance:
            want = len(cells) * rain
            tol_b = a.balance_rtol * want
            err = abs(total - want)
            if tol_b > 0.0:
                worst_b = max(worst_b, err / tol_b)
            if not err <= tol_b:
                errors.append(f"{plotfile.name}: the water on the surface and lost sums to "
                              f"{total!r} m, expected {want!r} m of rain")
    if a.expect_full is not None and full != a.expect_full:
        errors.append(f"{plotfiles[-1].name}: {full} cell(s) with a full store, expected "
                      f"{a.expect_full}")
    if a.expect_bare is not None and bare != a.expect_bare:
        errors.append(f"{plotfiles[-1].name}: {bare} cell(s) with no canopy and no store, "
                      f"expected {a.expect_bare}")
    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        sys.exit(f"FAIL: {len(errors)} difference(s) in {len(plotfiles)} plotfile(s)")
    print(f"PASS: {len(plotfiles)} plotfile(s) {a.prefix}*: intercepted_depth within "
          f"{worst_s:.3g} of its tolerance"
          + (f", infiltrated_depth within {worst_f:.3g}" if a.curve_number is not None else "")
          + (f", each cell's water within {worst_l:.3g}" if a.flat else "")
          + (f", the sum within {worst_b:.3g}" if a.balance else "")
          + f"; {full} full store(s) at the end")


if __name__ == "__main__":
    main()
