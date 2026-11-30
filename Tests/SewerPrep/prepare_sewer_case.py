#!/usr/bin/env python3
"""Write the grids of the case, run tools/prepare_sewer.py, and check the network.

usage: prepare_sewer_case.py PREP_DIR TOOLS_DIR

Writes PREP_DIR/bed.asc (the plane z = 10 + 0.01 (x - X0) + 0.004 (y - Y0))
and PREP_DIR/buildings.asc (one building cell, (20, 8), 8 m high), runs
tools/prepare_sewer.py on streets.geojson into PREP_DIR/overflow and
PREP_DIR/head, and checks both networks against values worked out here
again, without the code of tools/flume_prep/sewer.py: the manholes and
links by hand (README.md), the areas by brute force over the cells, and the
pipes by the rules of the README. Exits with 1 on the first difference.
"""
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
X0, Y0, NX, NY, CELL = 500000.0, 4500000.0, 40, 9, 5.0
BUILDING = (20, 8)
C, I_MM_H, COVER, SMIN, N = 1.0, 180.0, 1.0, 0.001, 0.013
DIAMETERS = [d * 0.0254 for d in (12, 15, 18, 21, 24, 27, 30, 36, 42, 48, 54, 60, 66, 72, 78,
                                  84, 90, 96)]

# By hand (README.md). The main street, cut at the crossing x = 102.5 m:
# 102.5 m in 3 pieces of 34.1667 m (manholes at x = 0, 34.17, 68.33, 102.5:
# cells 0, 6, 13, 20) and 97.5 m in 2 of 48.75 m (cells 20, 30, 39). The
# cross street: 22.5 m from y = 0 to the crossing and 22.5 m on to y = 45
# (cells 0, 4, 8). A link is the longer of the street length and the
# distance between the cell centres.
OUTFALL = (0, 4)
LINKS = {   # (upstream cell, downstream cell): length (m)
    ((6, 4), (0, 4)): max(102.5 / 3, 30.0),
    ((13, 4), (6, 4)): max(102.5 / 3, 35.0),
    ((20, 4), (13, 4)): max(102.5 / 3, 35.0),
    ((30, 4), (20, 4)): max(48.75, 50.0),
    ((39, 4), (30, 4)): max(48.75, 45.0),
    ((20, 0), (20, 4)): max(22.5, 20.0),
    ((20, 8), (20, 4)): max(22.5, 20.0),
}


# The table of README.md, to its 4 decimals: (diameter, upper and lower invert)
TABLE = {(39, 4): (0.3048, 10.7602, 10.3102), (30, 4): (0.381, 10.2340, 9.7340),
         (20, 0): (0.381, 9.6540, 9.6315), (20, 8): (0.3048, 9.8902, 9.8102),
         (20, 4): (0.5334, 9.4791, 9.2316), (13, 4): (0.5334, 9.2316, 8.8816),
         (6, 4): (0.6096, 8.8054, 8.5054)}


def bed(i, j):
    return 10.0 + 0.01 * CELL * (i + 0.5) + 0.004 * CELL * (j + 0.5)


def write_grids(prep):
    rows_b, rows_h = [], []
    for j in reversed(range(NY)):
        rows_b.append(" ".join(f"{bed(i, j):.4f}" for i in range(NX)))
        rows_h.append(" ".join("8" if (i, j) == BUILDING else "0" for i in range(NX)))
    head = f"ncols {NX}\nnrows {NY}\nxllcorner {X0!r}\nyllcorner {Y0!r}\ncellsize {CELL!r}\n"
    (prep / "bed.asc").write_text(head + "\n".join(rows_b) + "\n")
    (prep / "buildings.asc").write_text(head + "\n".join(rows_h) + "\n")


def expected():
    """The pipes by the rules of the README, from the hand layout above."""
    rim = {c: round(bed(*c), 4) for pair in LINKS for c in pair}
    down = {u: d for u, d in LINKS}
    takers = sorted((c for c in rim if c != OUTFALL and c != BUILDING),
                    key=lambda c: (c[1], c[0]))
    own = {c: 0.0 for c in rim}
    for j in range(NY):
        for i in range(NX):
            dd = [((i - t[0]) ** 2 + (j - t[1]) ** 2, k) for k, t in enumerate(takers)]
            own[takers[min(dd)[1]]] += CELL * CELL
    up = dict(own)

    def depth(c):
        return 0 if c == OUTFALL else 1 + depth(down[c])
    order = sorted(down, key=lambda c: -depth(c))   # leaves first
    for c in order:
        up[down[c]] += up[c]
    # Crowns, not inverts: H is the highest crown the pipe may start at (cover
    # under its rim, and no higher than any crown into it); its lower crown
    # falls the least slope, or more to keep the cover under the next rim.
    pipes = {}
    for c in order:
        q = C * I_MM_H * up[c] / 3.6e6
        ins = [p for p in pipes.values() if p["to"] == c]
        length = LINKS[(c, down[c])]
        h = min([rim[c] - COVER] + [p["z_out"] + p["d"] for p in ins])
        crown_out = min(h - SMIN * length, rim[down[c]] - COVER)
        s = (h - crown_out) / length      # the same for every diameter
        fits = [d for d in DIAMETERS if d >= max([p["d"] for p in ins], default=0.0)]
        cap = {d: math.pi * d * d / 4 * (d / 4) ** (2 / 3) * math.sqrt(s) / N for d in fits}
        d = next((d for d in fits if cap[d] >= q), fits[-1])
        pipes[c] = dict(to=down[c], d=d, z_in=h - d, z_out=crown_out - d, area=up[c], q=q,
                        length=length, barrels=1 if cap[d] >= q else math.ceil(q / cap[d]))
    return pipes


def check(cond, what):
    if not cond:
        sys.exit(f"prepare_sewer_case.py: FAILED: {what}")


def read_network(out):
    coords, sec = {}, None
    for ln in (out / "network.inp").read_text().splitlines():
        if ln.startswith("["):
            sec = ln
        elif sec == "[COORDINATES]" and ln and not ln.startswith(";;"):
            n, x, y = ln.split()
            coords[n] = (int((float(x) - X0) // CELL), int((float(y) - Y0) // CELL))
    rows = [r.split(",") for r in (out / "pipes.csv").read_text().splitlines()[1:]]
    return coords, rows


def check_network(out, mode, want):
    coords, rows = read_network(out)
    got = {coords[r[1]]: r for r in rows}
    check(sorted(got) == sorted(want), f"{mode}: pipes from {sorted(got)}, not {sorted(want)}")
    for c, p in want.items():
        r = got[c]
        check(coords[r[2]] == p["to"], f"{mode}: pipe from {c} goes to {coords[r[2]]}")
        for k, col, tol in (("length", 3, 1e-9), ("d", 4, 1e-9), ("z_in", 7, 1e-9),
                            ("z_out", 8, 1e-9), ("area", 9, 1e-9), ("q", 10, 1e-12)):
            check(abs(float(r[col]) - p[k]) <= tol,
                  f"{mode}: pipe from {c}: {k} {r[col]}, by hand {p[k]!r}")
        check(int(r[5]) == p["barrels"], f"{mode}: pipe from {c}: barrels {r[5]}")
        d, z_in, z_out = TABLE[c]
        check(abs(float(r[4]) - d) <= 1e-9 and abs(float(r[7]) - z_in) <= 5e-5
              and abs(float(r[8]) - z_out) <= 5e-5,
              f"{mode}: pipe from {c}: d {r[4]}, inverts {r[7]} to {r[8]}, not those of "
              f"the README table, {TABLE[c]}")
        print(f"{mode}: pipe {r[0]} {c} -> {p['to']}: d {p['d']:.4f} m, inverts "
              f"{p['z_in']:.4f} to {p['z_out']:.4f} m, area {p['area']:g} m2, Q {p['q']:.5f} "
              f"m3/s: as by hand")
    nodes = [ln.split() for ln in (out / "nodes.txt").read_text().splitlines()
             if ln.strip() and not ln.startswith("#")]
    listed = sorted({coords[n[0]] for n in nodes})
    deck = (out / "sewer.inputs").read_text()
    for name, x, y in nodes:
        i, j = coords[name]
        centre = (X0 + (i + 0.5) * CELL, Y0 + (j + 0.5) * CELL)
        check((float(x), float(y)) == centre,
              f"{mode}: nodes.txt puts {name} at ({x}, {y}), not the centre of its cell {centre}")
        inlet = (f"flume.drains.{name}.location = {centre[0]!r} {centre[1]!r}\n" in deck
                 and f"flume.drains.{name}.node = {name}\n" in deck)
        check(name.endswith("T") or inlet,      # a rim outfall has no inlet
              f"{mode}: sewer.inputs has no inlet of {name} at the centre of its cell")
    want_listed = sorted(c for c in want if c != BUILDING)
    check(listed == want_listed, f"{mode}: nodes.txt cells {listed}, not {want_listed}")
    check(BUILDING not in listed, f"{mode}: the building cell is in nodes.txt")


def main():
    prep, tools = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    prep.mkdir(parents=True, exist_ok=True)
    write_grids(prep)
    common = ["--crs", "EPSG:26918", "--lower", repr(X0), repr(Y0), "--cells", str(NX), str(NY),
              "--cell", repr(CELL), "--start", "2021-09-01T18:00", "--end", "2021-09-01T18:30",
              "--bed", str(prep / "bed.asc"), "--building-grid", str(prep / "buildings.asc"),
              "--streets", str(HERE / "streets.geojson"), "--max-pipe-length", "50",
              "--runoff", repr(C), "--intensity", repr(I_MM_H), "--cover", repr(COVER),
              "--min-slope", repr(SMIN), "--roughness", repr(N),
              "--inlet-area", "0.5", "--inlet-perimeter", "3"]
    modes = {"overflow": [],
             "head": ["--exchange", "head", "--manhole-diameter", "0.6",
                      "--manhole-coefficient", "0.167", "--surcharge-depth", "10"]}
    want = expected()
    for mode, extra in modes.items():
        r = subprocess.run([sys.executable, str(tools / "prepare_sewer.py")] + common + extra
                           + ["--out", str(prep / mode)], capture_output=True, text=True)
        print(r.stdout, end="")
        check(r.returncode == 0, f"{mode}: prepare_sewer.py stopped: {r.stderr.strip()}")
        check_network(prep / mode, mode, want)
    print("prepare_sewer_case.py: both networks are as worked out by hand")


if __name__ == "__main__":
    main()
