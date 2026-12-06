#!/usr/bin/env python3
"""Score the run of Tests/GaugeScores/inputs with tools/compare_gauges.py and
check the scores against closed-form values (Tests/GaugeScores/README.md).

usage: check_gauge_scores.py <prep directory> <tools directory>

Run in the directory of the FLUME run. The bed is the plane
z_b = 9 + 0.001 x + 0.002 y, x and y from the lower corner to the cell
centre, on cells of 25 m; the lake stays at rest at 10 m.
"""
import math
import re
import subprocess
import sys
from pathlib import Path

FT = 0.3048
CELL = 25.0
SURFACE = 10.0
# The lake at rest keeps its surface at 10 m to round-off. FLUME forms the bed
# 9 + 0.001 x + 0.002 y in the precision of the build (fill_plane_bed): the two
# sums near z_b < S round by at most eps S / 2 each, the slope terms (below 2 m)
# by less. The depth S - z_b and the surface h + z_b round once more each, so
# both stay within 2 eps S of the closed form. The bound is TOL_EPS eps S, eps
# that of the plotfile's reals (2^-23 in single precision, 2^-52 in double):
# 4.8e-6 m and 8.9e-15 m. The runs are within 5.7e-7 m and 0 m (the depth of
# cell (6, 3); the surface is 10 m exactly in both).
TOL_EPS = 4

# the synthetic record: gage height (ft) at 0, 10, ..., 50 s, on a datum of 30 ft
GAGE_FT = [2.5, 2.8, 3.1, 3.4, 3.0, 0.5]
DATUM = 30.0 * FT

# the marks of marks.csv in the domain: id, elevation, cell
# w3 is under the lake, and the cell (8, 20) of (j, i) is dry: a surface read
# from [i, j] is 11.2375 m there, not 10 m
MARKS = [("w1", 10.05, (10, 2)), ("w2", 9.97, (2, 9)), ("w3", 10.02, (20, 8)),
         ("d1", 11.0, (30, 20)), ("b1", 11.0, (35, 25))]
GAUGE_CELL = (6, 3)

failures = []


def bed(i, j):
    return 9.0 + 0.001 * (i + 0.5) * CELL + 0.002 * (j + 0.5) * CELL


def check(what, got, want, tol):
    ok = abs(got - want) <= tol
    print(f"{'ok  ' if ok else 'FAIL'} {what}: {got!r}, expected {want!r} (within {tol:g})")
    if not ok:
        failures.append(what)


def need(what, ok):
    print(f"{'ok  ' if ok else 'FAIL'} {what}")
    if not ok:
        failures.append(what)


def number(pattern, text, what):
    m = re.search(pattern, text)
    if not m:
        failures.append(what)
        print(f"FAIL {what}: no match for {pattern!r}")
        return math.nan
    return float(m.group(1))


def main():
    prep, tools = Path(sys.argv[1]), Path(sys.argv[2])
    plots = sorted(p for p in Path(".").glob("plt?????") if p.is_dir())
    if not plots:
        sys.exit("check_gauge_scores.py: no plotfile in the run directory")
    sys.path.insert(0, str(tools))
    from flume_prep import plotfile
    eps = 2.0 ** -52 if plotfile.read(plots[-1])[0]["real_size"] == 8 else 2.0 ** -23
    tol = TOL_EPS * eps * SURFACE
    r = subprocess.run([sys.executable, str(tools / "compare_gauges.py"), "--prep", str(prep),
                        "--run", ".", "--plotfile", str(plots[-1])],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(r.stdout, end="")
    if r.returncode != 0:
        sys.exit("check_gauge_scores.py: compare_gauges.py failed")
    text = Path("compare.txt").read_text()

    # where prepare_gauges.py put the gauge and the marks: the floor of the distance
    # from the lower corner over the cell, (i, j) and not (j, i)
    prep_txt = (prep / "gauges.txt").read_text()
    need(f"gauges.txt places g in cell {GAUGE_CELL}", f"cell {GAUGE_CELL}" in prep_txt)
    rows = [s.split() for s in (prep / "marks.txt").read_text().splitlines()
            if s.strip() and not s.startswith("#")]
    need("marks.txt holds w1 w2 w3 d1 b1 in their cells",
         [(w[0], (int(w[4]), int(w[5]))) for w in rows] == [(m, c) for m, _, c in MARKS])
    need("1 mark left out", "5 in the domain, 1 left out" in prep_txt)

    # the stage gauge: the model is 10 m at every time; the observations are
    # o_k = datum + 0.3048 h_k, all six inside the run (0 to 60 s)
    obs = [DATUM + FT * h for h in GAGE_FT]
    n = len(obs)
    mean = sum(obs) / n
    err = [SURFACE - o for o in obs]
    nse = 1.0 - sum(e * e for e in err) / sum((o - mean) ** 2 for o in obs)
    rmse = math.sqrt(sum(e * e for e in err) / n)
    bias = sum(err) / n
    g = re.search(r"^stage g: .*$", text, re.M)
    g = g.group(0) if g else ""
    check("stage g: n", number(r"n (\d+),", g, "n"), n, 0)
    check("stage g: NSE", number(r"NSE (-?[\d.]+)", g, "NSE"), round(nse, 4), 5e-5)
    check("stage g: RMSE", number(r"RMSE ([\d.e+-]+) m", g, "RMSE"), rmse, 5e-4 * rmse)
    check("stage g: bias", number(r"bias ([+-][\d.e+-]+) m", g, "bias"), bias, 5e-4 * abs(bias))
    check("stage g: observed peak", number(r"peak observed ([\d.]+) m", g, "peak"),
          max(obs), 5e-5)
    check("stage g: time of the observed peak", number(r"m at ([\d.]+) s, modelled", g, "t peak"),
          30.0, 0)
    check("stage g: modelled peak", number(r"modelled ([\d.]+) m", g, "modelled peak"),
          SURFACE, 5e-5)
    check("stage g: bed of cell (6, 3)", number(r"cell bed ([\d.]+) m", g, "gauge bed"),
          bed(*GAUGE_CELL), 5e-5)
    check("stage g: observations below the bed",
          number(r"(\d+) observed value\(s\) below it", g, "below"),
          sum(o < bed(*GAUGE_CELL) for o in obs), 0)

    # the marks: w1, w2 and w3 are under the lake (model 10 m), d1 and b1 dry;
    # b1 is below the bed of its cell, d1 0.2125 m above its own
    wet = [(z, SURFACE) for m, z, c in MARKS if bed(*c) < SURFACE]
    dry = [(z, bed(*c)) for m, z, c in MARKS if bed(*c) >= SURFACE]
    errs = [mz - z for z, mz in wet]
    line = re.search(r"^marks: .*$", text, re.M)
    line = line.group(0) if line else ""
    check("marks: n", number(r"n (\d+),", line, "marks n"), len(MARKS), 0)
    check("marks: dry", number(r"dry (\d+)", line, "dry"), len(dry), 0)
    mae = sum(abs(e) for e in errs) / len(errs)
    mean_error = sum(errs) / len(errs)
    largest = max(abs(e) for e in errs)
    short = max(z - b for z, b in dry if z > b)
    # compare_gauges.py prints 4 significant digits
    check("marks: MAE", number(r"MAE ([\d.e+-]+) m", line, "MAE"), mae, 5e-4 * mae)
    check("marks: mean error", number(r"mean error ([+-][\d.e+-]+) m", line, "mean error"),
          mean_error, 5e-4 * abs(mean_error))
    check("marks: largest |error|", number(r"largest \|error\| ([\d.e+-]+) m", line, "max"),
          largest, 5e-4 * largest)
    check("marks: a dry mark above its bed by",
          number(r"dry mark is up to ([\d.e+-]+) m", line, "dry_short"), short, 5e-4 * short)
    check("marks: below the bed of their cell",
          number(r"; (\d+) below the bed", line, "below bed"), sum(z < b for z, b in dry), 0)
    for m, z, c in MARKS:
        s = re.search(rf"^  mark {m} ([\d.]+) m, cell bed ([\d.]+) m: (.*)$", text, re.M)
        if not s:
            need(f"mark {m} printed", False)
            continue
        check(f"mark {m}: bed of cell {c}", float(s.group(2)), bed(*c), 5e-5)
        if bed(*c) < SURFACE:
            check(f"mark {m}: modelled surface", number(r"^([\d.]+) m", s.group(3), m),
                  SURFACE, 5e-5)
        else:
            need(f"mark {m}: dry", s.group(3) == "dry")

    # the lake at rest itself, from the gauge file: depth + bed = 10 m at every line
    lines = [s.split() for s in Path("gauge_g.txt").read_text().splitlines()
             if s.strip() and not s.startswith("#")]
    need("gauge_g.txt: the surface stays at 10 m",
         len(lines) > 2 and all(abs(float(w[3]) - SURFACE) <= tol for w in lines))
    check("gauge_g.txt: the depth of cell (6, 3)", float(lines[0][2]),
          SURFACE - bed(*GAUGE_CELL), tol)

    if failures:
        sys.exit(f"check_gauge_scores.py: {len(failures)} check(s) failed: {', '.join(failures)}")
    print("check_gauge_scores.py: all checks pass")


if __name__ == "__main__":
    main()
