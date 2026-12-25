#!/usr/bin/env python3
"""Check FLUME runs whose soil layer dries by evaporation
(flume.soil_water.depletion_fraction) against closed forms computed from the
keys.

    check_soil_evaporation.py PREFIX --initial S0 --depletion p
        (--capacity C | --capacity-file FILE) (--rate E | --table FILE) [options]

Every plotfile PREFIX<step> in the directory is read (at least N with
--n-plotfiles). No rain and no infiltration, a closed, flat surface. Depths
are in mm, rates in mm/h, as in the inputs; --initial-file and
--capacity-file give S0 and C of each cell (ESRI ASCII grids).

With D(t) the integral of the evaporation rate (--rate E, or --table FILE
held between its entries, linear with --linear), the water on the surface
(--pond H0, mm) loses min(D, H0) and the soil layer meets the rest,
D' = D - min(D, H0). With L = (1 - p) C:

    S = S0 - D'                      while that is above L,
    S = min(S0, L) e^(-(D' - max(S0 - L, 0)) / L)   after,

and soil_evaporated_depth = S0 - S. With p = 1 (L = 0) the layer loses D'
until it is empty. --strip COLUMN W: the cells of that column (from 0) have
a soil layer over the part W of the cell only, which takes W times each of
S0, C and D'.

--percolation P (mm/h; one rate E, no pond): the layer also drains at a S,
a = P / C, so dS/dt = -a S - E min(S / L, 1). While S is above L,
S = (S0 + E/a) e^(-a t) - E/a, and below it falls as e^(-(a + E/L) t). The
solver drains and evaporates one after the other in each step: S is exact
where S0 <= L; elsewhere S, and always the split between
soil_evaporated_depth and the drained water, are of first order in the step
and are compared within --rtol of S0.

In every cell S0 = soil_storage + lower_storage + soil_returned_depth +
deep_loss_depth + soil_evaporated_depth to round-off. The tolerance is
--tol-eps epsilons (of the precision of the plotfile) of the largest depth of
the check, times the number of the step, plus 2 epsilons for S0 as stored.

--published V1,V2,...  the water left, mm, at the end of day 1, 2, ... of a
worked example, compared within --published-tol mm with the plotfiles at
those times (all must be there).

Fails on a value that is not finite.
"""
import argparse
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "Evaporation"))
import check_plotfile as cp  # noqa: E402
from check_evaporation import integral  # noqa: E402
from flume_test_io import read_asc, read_rate_table  # noqa: E402

MM = 1.0e-3
PER_S = MM / 3600.0


def layer(s0, limit, demand):
    """What the layer holds after `demand` from s0."""
    free = max(s0 - limit, 0.0)
    if demand <= free:
        return s0 - demand
    return min(s0, limit) * math.exp(-(demand - free) / limit) if limit > 0.0 else 0.0


def draining(s0, limit, e, a, t):
    """(S, evaporated) of a layer that drains at a S and evaporates, at t."""
    above = 0.0
    if s0 > limit:
        t_l = math.log((s0 + e / a) / (limit + e / a)) / a
        above = min(t, t_l)
        if t <= t_l:
            return (s0 + e / a) * math.exp(-a * t) - e / a, e * t
        s0 = limit
    r = a + e / limit
    s = s0 * math.exp(-r * (t - above))
    return s, e * above + (e / limit) * (s0 - s) / r


def at_cell(grid, head, i, j):
    hd, v = grid
    x = (i + 0.5) * head["dx"][0] + head["prob_lo"][0]
    y = (j + 0.5) * head["dx"][1] + head["prob_lo"][1]
    row = hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])
    return v[row * hd["nx"] + int((x - hd["x0"]) // hd["dx"])]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    c = p.add_mutually_exclusive_group(required=True)
    c.add_argument("--capacity", type=float)
    c.add_argument("--capacity-file")
    s = p.add_mutually_exclusive_group(required=True)
    s.add_argument("--initial", type=float)
    s.add_argument("--initial-file")
    e = p.add_mutually_exclusive_group(required=True)
    e.add_argument("--rate", type=float)
    e.add_argument("--table")
    p.add_argument("--linear", action="store_true")
    p.add_argument("--depletion", type=float, required=True)
    p.add_argument("--pond", type=float, default=0.0)
    p.add_argument("--strip", nargs=2, type=float, metavar=("COLUMN", "W"))
    p.add_argument("--percolation", type=float, default=0.0)
    p.add_argument("--rtol", type=float, default=0.0)
    p.add_argument("--published")
    p.add_argument("--published-tol", type=float, default=0.0)
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=8.0)
    a = p.parse_args()
    if a.percolation and (a.pond or a.table or a.depletion == 1.0):
        p.error("--percolation goes with --rate, no --pond and --depletion below 1")

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    fields = ("depth", "discharge_x", "discharge_y", "soil_storage", "lower_storage",
              "soil_returned_depth", "deep_loss_depth", "evaporated_depth",
              "soil_evaporated_depth")
    for f in fields:
        if f not in names:
            sys.exit(f"FAIL: {found[0]}: no field {f} in {names}")
    ix = {n: names.index(n) for n in fields}
    # m/s.
    table = read_rate_table(a.table) if a.table else ([0.0], [a.rate * PER_S])
    caps = read_asc(a.capacity_file) if a.capacity_file else None
    inis = read_asc(a.initial_file) if a.initial_file else None
    days = [float(v) for v in a.published.split(",")] if a.published else []
    seen = set()

    errors, worst, worst_r = [], 0.0, 0.0
    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        t, step = head["time"], max(head["step"], 1)
        total = integral(table[0], table[1], t, a.linear)
        day = round(t / 86400.0)
        if days and 1 <= day <= len(days) and abs(t - day * 86400.0) < 1.0:
            seen.add(day)
            for (i, j), v in cells.items():
                if abs(v[ix["soil_storage"]] / MM - days[day - 1]) > a.published_tol:
                    errors.append(f"{f.name} ({i}, {j}): day {day} holds "
                                  f"{v[ix['soil_storage']] / MM:.3f} mm, published "
                                  f"{days[day - 1]}")
        for (i, j), v in cells.items():
            bad = [n for n in fields if not math.isfinite(v[ix[n]])]
            if bad:
                errors.append(f"{f.name} ({i}, {j}): {', '.join(bad)} not finite")
                continue
            part = a.strip[1] if a.strip and i == int(a.strip[0]) else 1.0
            cap = (at_cell(caps, head, i, j) if caps else a.capacity) * MM * part
            s0 = (at_cell(inis, head, i, j) if inis else a.initial) * MM * part
            pond = a.pond * MM
            surf = min(total, pond)
            limit = (1.0 - a.depletion) * cap
            loose = 0.0
            if a.percolation:
                ka = a.percolation * PER_S / cap
                want, lost = draining(s0, limit, a.rate * PER_S, ka, t)
                loose = a.rtol * s0
                exact = {} if s0 > limit * (1.0 + 4.0 * eps) else {"soil_storage": want}
                near = {"soil_evaporated_depth": lost, "soil_storage": want}
                drained = v[ix["lower_storage"]] + v[ix["deep_loss_depth"]]
                if t > 0.0 and not drained > 0.0:
                    errors.append(f"{f.name} ({i}, {j}): nothing drained")
            else:
                want = layer(s0, limit, (total - surf) * part)
                exact = {"soil_storage": want, "soil_evaporated_depth": s0 - want,
                         "lower_storage": 0.0, "deep_loss_depth": 0.0}
                near = {}
            exact.update({"depth": pond - surf, "evaporated_depth": surf, "discharge_x": 0.0,
                          "discharge_y": 0.0, "soil_returned_depth": 0.0})
            scale = max(s0, pond, 1.0e-6)
            tol = eps * scale * (2.0 + a.tol_eps * step)
            for n, x in exact.items():
                err = abs(v[ix[n]] - x)
                worst = max(worst, err / tol)
                if not err <= tol:
                    errors.append(f"{f.name} t={t:.6g} ({i}, {j}): {n} {v[ix[n]]!r}, expected "
                                  f"{x!r} (tol {tol:.3g})")
            for n, x in near.items():
                err = abs(v[ix[n]] - x)
                worst_r = max(worst_r, err / s0)
                if not err <= loose + tol:
                    errors.append(f"{f.name} t={t:.6g} ({i}, {j}): {n} {v[ix[n]]!r}, expected "
                                  f"{x!r} within {loose:.3g}")
            held = sum(v[ix[n]] for n in ("soil_storage", "lower_storage", "soil_returned_depth",
                                          "deep_loss_depth", "soil_evaporated_depth"))
            worst = max(worst, abs(held - s0) / tol)
            if not abs(held - s0) <= tol:
                errors.append(f"{f.name} ({i}, {j}): the water adds up to {held!r}, started "
                              f"with {s0!r}")
    if len(seen) != len(days):
        errors.append(f"no plotfile at the end of day {sorted(set(range(1, len(days) + 1)) - seen)}")
    if errors:
        for m in errors[:20]:
            print("FAIL:", m)
        sys.exit(1)
    print(f"PASS: {len(found)} plotfiles, worst error {worst:.3g} of the tolerance"
          + (f", {worst_r:.3g} of S0 where the splitting counts" if a.percolation else ""))


if __name__ == "__main__":
    main()
