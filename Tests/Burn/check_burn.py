#!/usr/bin/env python3
"""Check FLUME runs with burn severity (flume.burn.*) against closed forms.

    check_burn.py <prefix> --map MAP --table TABLE [checks] [--n-plotfiles N]

With --recovery LAW T TIMES, each factor f0 of TABLE relaxes toward 1 with
the time T since the fire (days) and the recovery time of its class and
column in TIMES (days): f = f0 + (1 - f0) r, r = 1 - exp(-T / Tr)
(exponential) or min(T / Tr, 1) (linear), the laws of FLUME_Burn.H.

Every plotfile <prefix><step> in the directory is read (at least N). MAP is
the severity grid of the run and TABLE its factors, read here on their own:
each cell takes the class of the raster cell that holds its centre, and the
factors of that class (1 for class 0). The plotfiles may hold any set of
fields; those a check needs are found by name. Tolerances are K epsilons
(--tol-eps, of the precision the data are written in) times the size of the
number compared, times the step number where the error can grow with the
steps.

Checks, any of them:

--classes
    Every cell of every plotfile holds burn_severity equal to its class.

--green-ampt K PSI THETA --rain R
    A closed, flat domain, dry at t = 0, under constant rain R (mm/h), in
    which every cell has the same class (the run's map holds one class), so
    no water moves. With K' = K times the conductivity factor of the class
    (mm/h) and M = PSI THETA (mm), the cumulative infiltration F(t) is that
    of Green-Ampt under rain (Rossman and Huber, 2016, section 4.4), solved
    by Tests/Infiltration/check_infiltration.py on its own: infiltrated_depth
    must be F(t) and depth R t - F(t), and no discharge.

--canopy C --rain R
    Constant rain R (mm/h) from t = 0 on a canopy of capacity C (mm): the
    store of each cell holds min(R t, C f) with f the canopy factor of its
    class, whatever water runs between the cells (intercepted_depth).
"""
import argparse
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "Infiltration"))
import check_plotfile as cp  # noqa: E402
from check_infiltration import green_ampt  # noqa: E402

MM = 1.0e-3
MM_PER_H = 1.0 / 3.6e6
COLUMNS = {"conductivity": 0, "manning": 1, "canopy": 2}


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
    """{class: (conductivity, manning, canopy)}, class 0 all 1."""
    table = {0: (1.0, 1.0, 1.0)}
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if not line:
            continue
        c, *f = line
        table[int(float(c))] = tuple(float(v) for v in f)
    if sorted(table) != [0, 1, 2, 3]:
        sys.exit(f"FAIL: {path}: classes {sorted(table)}, expected 1, 2 and 3")
    return table


def recovered(table, law, t, times_path):
    """The factors of `table` after recovery (FLUME_Burn.H), from a table of
    recovery times read here on its own."""
    times = {}
    for line in Path(times_path).read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if line:
            times[int(float(line[0]))] = tuple(float(v) for v in line[1:])
    if sorted(times) != [1, 2, 3]:
        sys.exit(f"FAIL: {times_path}: classes {sorted(times)}, expected 1, 2 and 3")
    out = {0: table[0]}
    for c in (1, 2, 3):
        f = []
        for f0, tr in zip(table[c], times[c]):
            x = t / tr
            r = -math.expm1(-x) if law == "exponential" else min(x, 1.0)
            f.append(min(f0 + (1.0 - f0) * r, 1.0))
        out[c] = tuple(f)
        print(f"class {c}: factors {table[c]} at the fire, {tuple(f)} after {t} day(s)")
    return out


def read_cells(plotfile):
    """Header and {(i, j): {variable: value}} of a plotfile."""
    h = cp.read_header(plotfile / "Header")
    _, fab_on_disk = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, size = cp.read_cell_data(plotfile / "Level_0", fab_on_disk)
    nx, ny = h["domain_hi"][0] + 1, h["domain_hi"][1] + 1
    if len(cells) != nx * ny:
        sys.exit(f"FAIL: {plotfile}: {len(cells)} cells, expected {nx * ny}")
    return h, {c: dict(zip(h["vars"], v)) for c, v in cells.items()}, size


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("prefix")
    p.add_argument("--map", required=True)
    p.add_argument("--table", required=True)
    p.add_argument("--classes", action="store_true")
    p.add_argument("--green-ampt", nargs=3, type=float, metavar=("K", "PSI", "THETA"))
    p.add_argument("--canopy", type=float)
    p.add_argument("--recovery", nargs=3, metavar=("LAW", "T", "TIMES"))
    p.add_argument("--rain", type=float, default=0.0)
    p.add_argument("--tol-eps", type=float, default=16.0)
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--expect-counts", type=int, nargs=4, metavar=("N0", "N1", "N2", "N3"))
    a = p.parse_args()
    if not (a.classes or a.green_ampt or a.canopy is not None):
        sys.exit("FAIL: no check given (--classes, --green-ampt, --canopy)")

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least {a.n_plotfiles}")
    cls_at = read_raster(a.map)
    table = read_table(a.table)
    if a.recovery:
        law, t_fire, times = a.recovery
        if law not in ("exponential", "linear"):
            sys.exit(f"FAIL: --recovery law {law!r}, expected exponential or linear")
        table = recovered(table, law, float(t_fire), times)
    rain = a.rain * MM_PER_H
    errors = []

    def fail(msg):
        errors.append(msg)

    classes = None
    worst = 0.0
    for f in found:
        head, cells, size = read_cells(f)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        t, step = head["time"], head["step"]
        growth = max(step, 1)
        if classes is None:
            lo, dx = head["prob_lo"], head["dx"]
            classes = {(i, j): int(cls_at(lo[0] + (i + 0.5) * dx[0], lo[1] + (j + 0.5) * dx[1]))
                       for (i, j) in cells}
            counts = [sum(1 for c in classes.values() if c == k) for k in range(4)]
            print(f"classes of the map: {counts[0]} unburned, {counts[1]} low, {counts[2]} moderate,"
                  f" {counts[3]} high")
            if a.expect_counts and counts != a.expect_counts:
                fail(f"classes of the map {counts}, expected {a.expect_counts}")
        for c, v in cells.items():
            k = classes[c]
            if a.classes:
                if "burn_severity" not in v:
                    sys.exit(f"FAIL: {f.name} holds no burn_severity: {head['vars']}")
                if v["burn_severity"] != float(k):
                    fail(f"{f.name} cell {c}: burn_severity {v['burn_severity']!r}, class {k}")
            if a.green_ampt:
                kk = a.green_ampt[0] * table[k][COLUMNS["conductivity"]] * MM_PER_H
                m = a.green_ampt[1] * MM * a.green_ampt[2]
                want_f = green_ampt(t, kk, m, rain, 0.0)
                want_h = rain * t - want_f
                tol = a.tol_eps * eps * rain * t * growth
                err = max(abs(v["infiltrated_depth"] - want_f), abs(v["depth"] - want_h))
                worst = max(worst, err)
                if err > tol:
                    fail(f"{f.name} cell {c} (class {k}): infiltrated {v['infiltrated_depth']!r},"
                         f" depth {v['depth']!r}; expected {want_f!r}, {want_h!r} (tol {tol:.3g})")
                if v["discharge_x"] != 0.0 or v["discharge_y"] != 0.0:
                    fail(f"{f.name} cell {c}: discharge ({v['discharge_x']!r}, {v['discharge_y']!r})")
            if a.canopy is not None:
                cap = a.canopy * MM * table[k][COLUMNS["canopy"]]
                want = min(rain * t, cap)
                tol = a.tol_eps * eps * max(want, eps) * growth
                got = v["intercepted_depth"]
                worst = max(worst, abs(got - want))
                if abs(got - want) > tol:
                    fail(f"{f.name} cell {c} (class {k}): intercepted {got!r}, expected {want!r}"
                         f" (tol {tol:.3g})")
        print(f"{f.name}: t = {t} s, {len(cells)} cells checked")
    if a.green_ampt or a.canopy is not None:
        print(f"largest difference {worst:.3g} m")
    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        sys.exit(f"FAIL: {len(errors)} error(s)")
    print("PASS")


if __name__ == "__main__":
    main()
