#!/usr/bin/env python3
"""Check flume.soil_water.valley_width: in a cell lower than both its x or
both its y neighbours the soil layer covers a strip of that width.

    check_valley.py PREFIX --capacity C --initial S0 --width W ...

--vee P T S {x,y}
    A V-shaped valley (inputs_valley): two planes of slope S that meet in
    the middle column (x) or row (y) of cells, level along the valley, no
    rain, a surface that takes no water, S0 mm in every layer. Each slope
    hands T (s / C) S per metre of valley to the strip, and every layer
    percolates at a = P / C, so with s = S0 e^(-a t) and
    q0 = 2 T (S0 / C) S (m2/s, both sides) the water of the strip per unit
    of its area is

        e^(-a t) (S0 + q0 t / W)   up to C, reached at t_f,

    and from then on the strip returns to the surface, per metre of valley,

        X(t) = (q0 / a) (e^(-a t_f) - e^(-a t)) - a C W (t - t_f)   (m2)

    (q0 (t - t_f) - ... with a = 0). Neither t_f nor X holds the cell size.
    The check, in every plotfile: the returned water of each cell of the
    valley times the cell size across it is X(t) within --tol of X at the
    last time, no other cell returns any, and the strip starts with
    S0 W / d of the cell, every other cell with S0, and the lower store of
    every cell, the strip's too, with --lower G0 (mm; default 0). --tol covers the first-order step.

    With --fall F the valley falls at the slope F towards y- (towards x-
    with y), and so do its sides. The row of cells at the upper end takes
    nothing from above and hands T (s / C) F to the next, so all of it holds
    the same with a + b in place of a, b = T F / (C d2), d2 the size of the
    cell along the valley; only that row is checked for the returned water.
    A strip that kept the flux of a whole cell would lose more.

--cells [--buildings FILE]
    Any bed (flume.bed.noise): the plotfile of step 0 holds in every cell
    S0 times the part that this script works out from the `bed_elevation` field and
    the size of the cells: min(1, W / dx) where both x neighbours are
    higher, min(1, W / dy) where both y neighbours are, the smaller where
    both hold, 1 elsewhere, 0 in a building. A neighbour outside the domain
    or in a building is not higher, nor is one above by no more than the
    rounding of the bed (16 eps). In every plotfile no layer holds more
    than its capacity times that part, and over all cells the water of the
    soil adds up to what it started with. At least one cell of each kind
    (x only, y only, both, none) must be there. With --buildings at least
    one cell must be a valley only if its building neighbours counted.

Every mode fails on a value that is not finite.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import check_plotfile as cp  # noqa: E402
from flume_test_io import read_asc  # noqa: E402

MM = 1.0e-3
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_soil_lateral import raster_value  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    p.add_argument("--capacity", type=float, required=True)
    p.add_argument("--initial", type=float, required=True)
    p.add_argument("--width", type=float, required=True)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--vee", nargs=4, metavar=("P", "T", "S", "AXIS"))
    g.add_argument("--cells", action="store_true")
    p.add_argument("--fall", type=float, default=0.0)
    p.add_argument("--lower", type=float, default=0.0, metavar="G0")
    p.add_argument("--buildings")
    p.add_argument("--tol", type=float, default=0.0)
    p.add_argument("--n-plotfiles", type=int, default=2)
    a = p.parse_args()
    if a.lower and not a.vee:
        p.error("--lower goes with --vee")
    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s), expected at least {a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    ix = {n: names.index(n) for n in names}
    cap, s0, w = a.capacity * MM, a.initial * MM, a.width
    errors = []
    files = []
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        if any(not math.isfinite(x) for v in cells.values() for x in v):
            sys.exit(f"FAIL: {f}: a value is not finite")
        files.append((f, head, cells))
    eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
    head, cells0 = files[0][1], files[0][2]
    dx, dy = head["dx"][0], head["dx"][1]
    nx, ny = max(i for i, _ in cells0) + 1, max(j for _, j in cells0) + 1
    soil, exf = ix["soil_storage"], ix["soil_exfiltrated_depth"]

    if a.vee:
        rate, trans, slope = (float(v) for v in a.vee[:3])
        across_x = a.vee[3] == "x"
        n, d = (nx, dx) if across_x else (ny, dy)
        if n % 2 == 0 or w >= d:
            sys.exit("FAIL: --vee needs an odd number of cells across and a strip below the cell")
        mid = n // 2
        along = dy if across_x else dx
        last = (ny if across_x else nx) - 1
        perc = rate * MM / 3600.0 / cap + trans / 3600.0 * a.fall / (cap * along)
        q0 = 2.0 * trans / 3600.0 * (s0 / cap) * slope

        def level(t):
            return math.exp(-perc * t) * (s0 + q0 * t / w)
        t_end = files[-1][1]["time"]
        if level(t_end) <= cap:
            sys.exit("FAIL: the strip does not fill in this run")
        lo, hi = 0.0, t_end
        for _ in range(200):
            m = 0.5 * (lo + hi)
            lo, hi = (m, hi) if level(m) < cap else (lo, m)
        t_f = hi

        def returned(t):
            if t <= t_f:
                return 0.0
            gain = (q0 * (t - t_f) if perc == 0.0 else
                    q0 / perc * (math.exp(-perc * t_f) - math.exp(-perc * t)))
            return gain - perc * cap * w * (t - t_f)
        x_end = returned(t_end)
        before = after = 0
        for f, hd, cells in files:
            t, x = hd["time"], returned(hd["time"])
            before += 0 < t < t_f
            after += t > t_f
            for (i, j), v in cells.items():
                across = i if across_x else j
                g0 = a.lower * MM
                if t == 0.0 and not abs(v[ix["lower_storage"]] - g0) <= 4.0 * eps * g0:
                    errors.append(f"{f.name} ({i}, {j}): the lower store starts with"
                                  f" {v[ix['lower_storage']]!r}, expected {g0!r}")
                if across != mid:
                    if t == 0.0 and not abs(v[soil] - s0) <= 4.0 * eps * s0:
                        errors.append(f"{f.name} ({i}, {j}): starts with {v[soil]!r}, expected {s0!r}")
                    if v[exf] != 0.0:
                        errors.append(f"{f.name} ({i}, {j}): returned {v[exf]!r}, expected 0")
                    continue
                if a.fall and (j if across_x else i) != last:
                    continue
                if not abs(v[exf] * d - x) <= a.tol * x_end:
                    errors.append(f"{f.name} t={t:.6g} ({i}, {j}): returned {v[exf] * d!r} m2 per"
                                  f" metre of valley, expected {x!r} (tol {a.tol * x_end:.3g})")
                if t == 0.0 and not abs(v[soil] - s0 * w / d) <= 4.0 * eps * s0:
                    errors.append(f"{f.name} ({i}, {j}): starts with {v[soil]!r}, expected"
                                  f" {s0 * w / d!r}")
        if not (before and after):
            errors.append(f"no plotfile between 0 and t_f = {t_f:.6g} s, or none after it")
        print(f"t_f {t_f:.6g} s, returned at the end {x_end:.6g} m2, cells of {d:g} m: "
              f"{[round(files[-1][2][(mid, last) if across_x else (last, mid)][exf] * d, 6)]}")
    else:
        build = {c: False for c in cells0}
        if a.buildings:
            r = read_asc(a.buildings)
            for (i, j) in cells0:
                build[(i, j)] = raster_value(r, (i + 0.5) * dx + head["prob_lo"][0],
                                             (j + 0.5) * dy + head["prob_lo"][1]) > 0.0
        bed = {c: v[ix["bed_elevation"]] for c, v in cells0.items()}
        kinds = {}
        hidden = 0
        part = {}
        for (i, j), z in bed.items():
            def higher(c):
                return c in bed and bed[c] - z > 16.0 * eps * max(abs(bed[c]), abs(z))

            def soil_there(c):
                return not build.get(c, True)
            px, py = ((i - 1, j), (i + 1, j)), ((i, j - 1), (i, j + 1))
            in_x = all(higher(c) and soil_there(c) for c in px)
            in_y = all(higher(c) and soil_there(c) for c in py)
            if build[(i, j)]:
                part[(i, j)] = 0.0
                continue
            hidden += (all(map(higher, px)) and not in_x) or (all(map(higher, py)) and not in_y)
            part[(i, j)] = min([1.0] + [w / dx] * in_x + [w / dy] * in_y)
            kinds[(in_x, in_y)] = kinds.get((in_x, in_y), 0) + 1
        for (i, j), v in cells0.items():
            if not abs(v[soil] - s0 * part[(i, j)]) <= 4.0 * eps * s0:
                errors.append(f"step 0 ({i}, {j}): {v[soil]!r}, expected {s0 * part[(i, j)]!r}")
        if len(kinds) != 4:
            errors.append(f"the cells are not of all four kinds: {kinds}")
        if a.buildings and not hidden:
            errors.append("no cell is a valley only with its building neighbours")
        total0 = math.fsum(s0 * q for q in part.values())
        for f, hd, cells in files:
            for c, v in cells.items():
                if not v[soil] <= cap * part[c] * (1.0 + 8.0 * eps):
                    errors.append(f"{f.name} {c}: {v[soil]!r} above {cap * part[c]!r}")
            kept = math.fsum(v[soil] + v[ix["lower_storage"]] + v[ix["soil_returned_depth"]]
                             + v[ix["deep_loss_depth"]] + v[exf] - v[ix["infiltrated_depth"]]
                             for v in cells.values())
            if not abs(kept - total0) <= 8.0 * eps * total0 * max(hd["step"], 1):
                errors.append(f"{f.name}: the water of the soil is {kept!r}, expected {total0!r}")
        if not any(v[exf] > 0.0 for v in files[-1][2].values()):
            errors.append("no cell returned water")
        print(f"cells by kind (across x, across y): {kinds}, hidden by buildings: {hidden}")
    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        sys.exit(1)
    print("OK")


if __name__ == "__main__":
    main()
