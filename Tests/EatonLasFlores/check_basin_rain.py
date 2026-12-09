#!/usr/bin/env python3
"""Rain on a basin only, by a canopy store (CTest las_flores_basin_rain).

The Las Flores case keeps the rain off every cell outside the basin by a
canopy capacity of 1e5 mm there and 0 inside (README.md). This checks
that device on a small synthetic grid, with no download:

    check_basin_rain.py --write DIR    writes bed.asc, capacity.asc, rain.txt
    check_basin_rain.py                in the run directory: the checks

The grid is 20 x 20 cells of 10 m in four boxes of 10 x 10, walls all
round, no infiltration. The basin is an L of 64 cells that crosses the four
boxes: a flat pit, bed 0, in ground 1 m higher (the cells outside it), so
no water leaves the basin and none runs onto it. The rain is 36 mm/h for
600 s, then none, to 900 s. At every line of water_balance.txt, with P the
rain depth so far:

    rain        = P x 400 cells x 100 m2
    intercepted = P x 336 cells x 100 m2   (the cells outside the basin)
    stored      = P x  64 cells x 100 m2

to 1000 machine epsilons (of the run's precision, from the log) of the
rain, and the residual to that too. Uniform rain on a flat pit does not
move, so at every line of the gauges the depth is P in the foot of the L
(gauge foot), to 1000 epsilons of the 6 mm of the storm, and 0 in the
cell that the north-south mirror of the L would hold (gauge mirror).
Exit 1 on the first failure.
"""
import argparse
import sys
from pathlib import Path

N, CELL = 20, 10.0
RATE, T_RAIN = 36.0, 600.0       # mm/h, s
HOLD = 1e5                       # mm, as HOLD_MM in prepare_las_flores.py
EPSILONS = 1000
GAUGES = (("foot", 13, 5, True), ("mirror", 13, 14, False))   # name, i, j, in the basin


def basin_mask():
    """Row 0 = south: an L of 64 cells across the four boxes of 10 x 10."""
    m = [[False] * N for _ in range(N)]
    for j in range(4, 16):
        for i in range(8, 12):
            m[j][i] = True       # 48 cells up the middle
    for j in range(4, 8):
        for i in range(12, 16):
            m[j][i] = True       # 16 cells to the east at the foot
    return m


def write(out):
    out.mkdir(parents=True, exist_ok=True)
    head = f"ncols {N}\nnrows {N}\nxllcorner 0\nyllcorner 0\ncellsize {CELL}\n"
    m = basin_mask()
    with open(out / "bed.asc", "w") as f:
        f.write(head)
        for j in reversed(range(N)):
            f.write(" ".join("0" if m[j][i] else "1" for i in range(N)) + "\n")
    with open(out / "capacity.asc", "w") as f:
        f.write(head)
        for j in reversed(range(N)):
            f.write(" ".join("0" if m[j][i] else f"{HOLD:g}" for i in range(N)) + "\n")
    with open(out / "rain.txt", "w") as f:
        f.write(f"0 {RATE}\n{T_RAIN:g} 0\n")
    inside = sum(map(sum, m))
    print(f"check_basin_rain.py: wrote {out}: {inside} basin cells of {N * N}")


def fail(msg):
    print(f"check_basin_rain.py: FAIL: {msg}")
    sys.exit(1)


def check():
    path = Path("water_balance.txt")
    if not path.is_file():
        fail("no water_balance.txt in the run directory")
    cols, rows, eps = None, [], None
    for line in path.read_text().splitlines():
        if line.startswith("# epsilon"):
            eps = float(line.split()[2])
        elif line.startswith("# step"):
            cols = line[1:].split()
        elif line.strip() and not line.startswith("#"):
            rows.append(dict(zip(cols, map(float, line.split()))))
    if cols is None or not rows or eps is None:
        fail("water_balance.txt has no epsilon line, header or lines")
    tol = EPSILONS * eps
    if abs(rows[-1]["time"] - 900.0) > 1e-9:
        fail(f"run stopped at {rows[-1]['time']} s, not 900 s")
    inside = sum(map(sum, basin_mask()))
    area = CELL * CELL
    worst = 0.0
    for r in rows:
        p = RATE / 3.6e6 * min(r["time"], T_RAIN)      # m
        total = p * N * N * area
        scale = max(total, 1.0)
        for key, want in (("rain", total), ("intercepted", p * (N * N - inside) * area),
                          ("stored", p * inside * area), ("residual", 0.0)):
            err = abs(r[key] - want) / scale
            worst = max(worst, err)
            if err > tol:
                fail(f"{key} {r[key]!r} m3 at {r['time']} s, closed form {want!r} m3 "
                     f"(error {err:.2e} of the rain, limit {tol:.1e})")
    m = basin_mask()
    for name, i, j, wet in GAUGES:
        if m[j][i] != wet:
            fail(f"gauge {name} at cell ({i}, {j}) is {'not ' if wet else ''}in the basin")
        g = Path(f"gauge_{name}.txt")
        if not g.is_file():
            fail(f"no {g} in the run directory")
        gcols, n = None, 0
        for line in g.read_text().splitlines():
            if line.startswith("# step"):
                gcols = line[1:].split()
            elif line.strip() and not line.startswith("#"):
                r = dict(zip(gcols, map(float, line.split())))
                want = RATE / 3.6e6 * min(r["time"], T_RAIN) if wet else 0.0
                if abs(r["depth"] - want) > tol * RATE / 3.6e6 * T_RAIN:
                    fail(f"depth at gauge {name} {r['depth']!r} m at {r['time']} s, "
                         f"closed form {want!r} m")
                n += 1
        if n == 0:
            fail(f"{g} has no lines")
    print(f"check_basin_rain.py: {len(rows)} lines, rain, intercepted, stored and residual "
          f"within {worst:.1e} of the rain; {inside} of {N * N} cells take the rain; "
          f"depth P in the foot and 0 at its mirror")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", type=Path, help="write the inputs into this directory and stop")
    a = ap.parse_args()
    if a.write:
        write(a.write)
    else:
        check()


if __name__ == "__main__":
    main()
