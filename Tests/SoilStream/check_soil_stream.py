#!/usr/bin/env python3
"""Check FLUME runs whose lower soil stores drain to the streams
(flume.soil_water.stream_file).

    check_soil_stream.py <prefix> --slopes FILE MODE [options]

FILE is the ESRI ASCII grid of the run: L in the cells of a slope, -L in its
stream cells, 0 in the cells of none. Every plotfile <prefix><step> in the
directory is read (at least N with --n-plotfiles). Depths are in mm, rates in
mm/h and times in h, as in the inputs.

Modes:

--drain CAPACITY INITIAL PERCOLATION RETURN_TIME DEEP_FRACTION LOWER
    No rain and no infiltration (K = 0): the stores of each cell drain by the
    closed form of its own values, from the six grids (drained of
    Tests/SoilWater/check_soil_water.py). The outflow of a slope, less the
    deep part, is spread over its stream cells: soil_returned_depth is there
    the sum over the slope divided by the number of its stream cells, 0 in
    the other cells of the slope, and the cell's own in the cells of none.
    The depths of the closed domain add up to the sum of all of it.

--first-step CAPACITY INITIAL PERCOLATION RETURN_TIME DEEP_FRACTION LOWER
    The same start, dry: the plotfile of step 1 is at the time of the root of
    dt (R + S sqrt(r dt)) = cfl (FLUME_TimeStep.H), with cfl --cfl, dry depth
    --dry-depth and gravity 9.81. r is the largest return of a cell,
    (1 - d)(a S + b G), plus the largest inflow of a stream cell, the sum of
    (1 - d)(min(a, b) S + b G) over its slope by the number of stream cells,
    plus that of the water that could infiltrate in a step of up to --span s:
    the smaller of the sums of (1 - d) min(a, b) C and of
    (1 - d) a b C span / 2, C the capacity. With --governs N the slope that
    sets r must have N stream cells.

--ledger S0
    Any run in which every cell starts with S0 in the soil layer and an empty
    lower store (0 in building cells, --buildings; S0 below 0: with the
    soil_storage of the plotfile of step 0): over the cells of each
    slope, and in each cell of none, infiltrated_depth adds up to the water
    the stores gained, soil_returned_depth and deep_loss_depth;
    soil_returned_depth is 0 in the cells of a slope that are not stream
    cells, equal in its stream cells, and above 0 in at least one. With
    --lateral the soil layers also hand water to other cells: the sum is
    then over the whole domain, with soil_exfiltrated_depth.

The tolerance is K eps (sum of the depths added) max(step, 1), eps the machine
epsilon of the plotfile's reals and K --tol-eps.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "SoilWater"))
import check_plotfile as cp  # noqa: E402
from check_soil_water import drained  # noqa: E402
from flume_test_io import read_asc  # noqa: E402

MM = 1.0e-3


def at(grid, head, i, j):
    """The value of a grid at the centre of cell (i, j) of the run."""
    hd, v = grid
    x = (i + 0.5) * head["dx"][0] + head["prob_lo"][0]
    y = (j + 0.5) * head["dx"][1] + head["prob_lo"][1]
    return v[(hd["ny"] - 1 - int((y - hd["y0"]) // hd["dy"])) * hd["nx"]
             + int((x - hd["x0"]) // hd["dx"])]


def cell_values(grids, head, i, j):
    """S0, G0 (m), a, b (1/s) and d of a cell from the six grids."""
    cap, s0, perc, ret, d, g0 = (at(g, head, i, j) for g in grids)
    return s0 * MM, g0 * MM, perc / 3600.0 / cap, 1.0 / (ret * 3600.0), d


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("prefix")
    p.add_argument("--slopes", required=True)
    g = p.add_mutually_exclusive_group(required=True)
    six = ("CAPACITY", "INITIAL", "PERCOLATION", "RETURN_TIME", "DEEP_FRACTION", "LOWER")
    g.add_argument("--drain", nargs=6, metavar=six)
    g.add_argument("--first-step", nargs=6, metavar=six)
    g.add_argument("--ledger", type=float, metavar="S0")
    p.add_argument("--buildings")
    p.add_argument("--lateral", action="store_true")
    p.add_argument("--cfl", type=float, default=0.45)
    p.add_argument("--dry-depth", type=float, default=1.0e-6)
    p.add_argument("--span", type=float, default=0.0)
    p.add_argument("--governs", type=int)
    p.add_argument("--n-plotfiles", type=int, default=2)
    p.add_argument("--tol-eps", type=float, default=8.0)
    a = p.parse_args()

    found = sorted(d for d in Path(".").iterdir()
                   if d.is_dir() and re.fullmatch(re.escape(a.prefix) + r"\d{5,}", d.name))
    if len(found) < a.n_plotfiles:
        sys.exit(f"FAIL: {len(found)} plotfile(s) {a.prefix}NNNNN, expected at least "
                 f"{a.n_plotfiles}")
    names = cp.read_header(found[0] / "Header")["vars"]
    slopes = read_asc(a.slopes)
    grids = [read_asc(f) for f in (a.drain or a.first_step or ())]
    buildings = read_asc(a.buildings) if a.buildings else None
    errors, worst, fed = [], 0.0, 0.0

    def compare(what, got, want, scale, eps, step):
        nonlocal worst
        tol = a.tol_eps * eps * scale * max(step, 1)
        err = abs(got - want)
        worst = max(worst, err / tol)
        if not err <= tol and len(errors) < 20:
            errors.append(f"{what}: {got!r}, expected {want!r} (tol {tol:.3g})")

    for f in found:
        head, cells, size = cp.read_plotfile(f, names)
        eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
        step, t = head["step"], head["time"]
        if any(not math.isfinite(x) for v in cells.values() for x in v):
            sys.exit(f"FAIL: {f.name}: a value is not finite")
        v = {c: dict(zip(names, x)) for c, x in cells.items()}
        number = {c: at(slopes, head, *c) for c in cells}
        members, streams = {}, {}
        for c, n in number.items():
            if n:
                members.setdefault(abs(n), []).append(c)
            if n < 0:
                streams.setdefault(-n, []).append(c)

        if a.first_step:
            if step != 1:
                continue
            own, into = 0.0, dict.fromkeys(members, 0.0)
            most, grown = dict.fromkeys(members, 0.0), dict.fromkeys(members, 0.0)
            for c, n in number.items():
                s0, g0, ka, kb, d = cell_values(grids, head, *c)
                own = max(own, (1.0 - d) * (ka * s0 + kb * g0))
                if n:
                    into[abs(n)] += (1.0 - d) * (min(ka, kb) * s0 + kb * g0)
                    cap = at(grids[0], head, *c) * MM
                    most[abs(n)] += (1.0 - d) * min(ka, kb) * cap
                    grown[abs(n)] += (1.0 - d) * 0.5 * ka * kb * cap * a.span
            r = (own + max(q / len(streams[n]) for n, q in into.items())
                 + max(min(most[n], grown[n]) / len(streams[n]) for n in members))
            sets = len(streams[max(members, key=lambda n: into[n] / len(streams[n]))])
            if a.governs is not None and sets != a.governs:
                errors.append(f"the slope that sets the step has {sets} stream cell(s)")
            k = math.sqrt(9.81) * (1.0 / head["dx"][0] + 1.0 / head["dx"][1])
            lo, hi = 0.0, 1.0e9
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                if mid * (k * math.sqrt(a.dry_depth) + k * math.sqrt(r * mid)) > a.cfl:
                    hi = mid
                else:
                    lo = mid
            fed = 1.0
            compare(f"{f.name}: the first step, s", t, lo, 1.0e3 * lo, eps, 1)
            continue

        if a.drain:
            want = {c: drained(*cell_values(grids, head, *c)[:4],
                               cell_values(grids, head, *c)[4], t) for c in cells}
            start = {c: sum(cell_values(grids, head, *c)[:2]) for c in cells}
            for c in cells:
                for n in ("soil_storage", "lower_storage", "deep_loss_depth",
                          "infiltrated_depth"):
                    compare(f"{f.name} {c} {n}", v[c][n], want[c][n], start[c], eps, step)
            total = 0.0
            for c, n in number.items():
                if n == 0:
                    x, scale = want[c]["soil_returned_depth"], start[c]
                elif n > 0:
                    x, scale = 0.0, start[c]
                else:
                    m = members[-n]
                    x = math.fsum(want[q]["soil_returned_depth"] for q in m) / len(streams[-n])
                    scale = sum(start[q] for q in m) / len(streams[-n])
                    fed = max(fed, x)
                total += x
                compare(f"{f.name} {c} soil_returned_depth", v[c]["soil_returned_depth"], x,
                        scale, eps, step)
            compare(f"{f.name}: the water on the surface, sum of the depths",
                    math.fsum(x["depth"] for x in v.values()), total, sum(start.values()), eps,
                    step)
            continue

        gained, scale = {}, {}
        if a.ledger < 0.0 and f == found[0]:
            if step != 0:
                sys.exit(f"FAIL: {f.name} is not the plotfile of step 0")
            start = {c: x["soil_storage"] for c, x in v.items()}
        for c, x in v.items():
            built = buildings is not None and at(buildings, head, *c) > 0
            s0 = start[c] if a.ledger < 0.0 else 0.0 if built else a.ledger * MM
            parts = [x["soil_storage"], -s0, x["lower_storage"], x["soil_returned_depth"],
                     x["deep_loss_depth"], -x["infiltrated_depth"]]
            if a.lateral:
                parts.append(x["soil_exfiltrated_depth"])
            gained[c] = math.fsum(parts)
            scale[c] = sum(abs(q) for q in parts) + MM
        groups = ([list(cells)] if a.lateral
                  else list(members.values()) + [[c] for c, n in number.items() if n == 0])
        for m in groups:
            compare(f"{f.name}: the water of {len(m)} cell(s) from {m[0]}, sum of the depths",
                    math.fsum(gained[c] for c in m), 0.0, sum(scale[c] for c in m), eps, step)
        for n, m in members.items():
            given = {v[c]["soil_returned_depth"] for c in streams[n]}
            if len(given) != 1:
                errors.append(f"{f.name}: the stream cells of slope {n:g} received {given}")
            fed = max(fed, *given)
            for c in m:
                if number[c] > 0 and v[c]["soil_returned_depth"] != 0.0:
                    errors.append(f"{f.name} {c}: water returned to a cell that is no stream cell")

    if not fed > 0.0:
        errors.append("no stream cell received water")
    if errors:
        for e in errors[:20]:
            print("FAIL:", e)
        sys.exit(1)
    print(f"PASS: {len(found)} plotfiles, worst error {worst:.3g} of the tolerance")


if __name__ == "__main__":
    main()
