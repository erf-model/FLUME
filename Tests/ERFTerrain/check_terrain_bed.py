#!/usr/bin/env python3
"""Check the bed FLUME takes from ERF's terrain (flume.bed.erf_terrain = 1).

Usage (in the directory of the run):
    check_terrain_bed.py <prefix> --surface a b c d [--tol t]
                         [--reference <directory> --shift s --state-tol u]
                         [--copy-to <directory> <file>...]
                         [-- <command and arguments>]

<prefix>NNNNN are the flood plotfiles of the run (at least one). In each,
every cell's bed_elevation must be, to within t (default 1e-12 m), the height of the bilinear surface
z = a + b x + c y + d x y at its centre moved by 1e-3 m in x and in y. ERF
gives each node of its mesh the height of its terrain table 1e-3 m past the
node (read_custom_terrain, ERF_ProbCommon.H), and the bilinear surface
through four nodes of a bilinear surface is that surface, so a cell of the
flood grid at (x, y) must have the bed z(x + 1e-3, y + 1e-3), whatever the
ratio of the flood grid and wherever the columns start.

With --reference, the directory of the stand-alone run with the plane bed
moved by s (the bed here minus the bed there), which must hold the same
plotfiles: in each, every cell's bed must differ from its bed by s to within
t, and its depth and discharges must be within u of those of the reference.

With --copy-to, once the checks pass, the plotfiles and the files named are
copied to the directory (emptied first): the run's own output, for
check_coupled.py --reference to compare a restart of this run with.

After --, a command run in the same directory once the checks pass (for
check_coupled.py on the same run); its exit status is the script's.
"""
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import compare_plotfiles as cmp  # noqa: E402

EPS = 1.0e-3


def take(args, name, n):
    if name not in args:
        return None
    i = args.index(name)
    vals = args[i + 1:i + 1 + n]
    if len(vals) != n:
        sys.exit(f"usage: {name} takes {n} value(s)")
    del args[i:i + 1 + n]
    return vals


def check_one(name, surface, tol, ref, shift, state_tol):
    a, b, c, d = surface
    h, cells = cmp.read_cells(Path(name))
    ib = h["vars"].index("bed_elevation")
    lo, dx = h["prob_lo"], h["dx"]
    worst = 0.0
    for (i, j), v in cells.items():
        x = lo[0] + (i + 0.5) * dx[0] + EPS
        y = lo[1] + (j + 0.5) * dx[1] + EPS
        worst = max(worst, abs(v[ib] - (a + b * x + c * y + d * x * y)))
    print(f"{name}: {len(cells)} cells, largest |bed - surface| {worst:.3g} m (tolerance {tol:g})")
    if not worst <= tol:
        sys.exit("FAIL: the bed is not ERF's terrain at the cell centres")
    if ref is None:
        return
    s, u = float(shift[0]), float(state_tol[0])
    rname = str(Path(ref[0]) / name)
    hr, rcells = cmp.read_cells(Path(rname))
    if sorted(rcells) != sorted(cells) or hr["time"] != h["time"]:
        sys.exit(f"FAIL: {rname} has other cells or another time")
    fields = ("depth", "discharge_x", "discharge_y")
    idx = [h["vars"].index(n) for n in fields]
    ridx = [hr["vars"].index(n) for n in fields]
    rb = hr["vars"].index("bed_elevation")
    bed_worst = max(abs(v[ib] - rcells[k][rb] - s) for k, v in cells.items())
    state_worst = [max(abs(v[p] - rcells[k][q]) for k, v in cells.items())
                   for p, q in zip(idx, ridx)]
    print(f"  against {rname}: largest |bed - bed_ref - shift| {bed_worst:.3g} m; largest"
          + "".join(f" |{n} - ref| {w:.3g}" for n, w in zip(fields, state_worst))
          + f" (tolerance {u:g})")
    if not bed_worst <= tol:
        sys.exit("FAIL: the bed is not the reference's moved by the shift")
    if not all(w <= u for w in state_worst):
        sys.exit("FAIL: the flood is not the reference's")


def main():
    args = sys.argv[1:]
    then = []
    if "--" in args:
        i = args.index("--")
        args, then = args[:i], args[i + 1:]
    surface = take(args, "--surface", 4)
    tol = take(args, "--tol", 1)
    ref = take(args, "--reference", 1)
    shift = take(args, "--shift", 1)
    state_tol = take(args, "--state-tol", 1)
    copy = []
    if "--copy-to" in args:
        i = args.index("--copy-to")
        copy, args = args[i + 1:], args[:i]
        if len(copy) < 2:
            sys.exit("usage: --copy-to takes a directory and at least one file, and goes last before --")
    if len(args) != 1 or surface is None or (ref is None) != (shift is None) \
            or (ref is None) != (state_tol is None):
        sys.exit(__doc__)
    a, b, c, d = (float(v) for v in surface)
    tol = float(tol[0]) if tol else 1.0e-12

    names = cmp.plotfiles(".", args[0])
    if not names:
        sys.exit(f"FAIL: no plotfile {args[0]}NNNNN here")
    if ref is not None:
        there = cmp.plotfiles(ref[0], args[0])
        if there != names:
            sys.exit(f"FAIL: plotfiles here {names}, in {ref[0]} {there}")
    for name in names:
        check_one(name, (a, b, c, d), tol, ref, shift, state_tol)
    print("PASS", flush=True)
    if copy:
        dest = Path(copy[0])
        if dest.resolve() == Path(".").resolve():
            sys.exit("FAIL: --copy-to names this directory")
        if dest.exists():
            shutil.rmtree(dest)
        dest.mkdir(parents=True)
        for name in names:
            shutil.copytree(name, dest / name)
        for f in copy[1:]:
            shutil.copy2(f, dest / f)
        print(f"copied {len(names)} plotfiles and {' '.join(copy[1:])} to {dest}", flush=True)
    if then:
        sys.exit(subprocess.run(then).returncode)


if __name__ == "__main__":
    main()
