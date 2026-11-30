#!/usr/bin/env python3
"""Score a FLUME run against the gauges and high-water marks of prepare_gauges.py.

usage: compare_gauges.py --prep DIR --run DIR [--plotfile PLT] [--wet-depth H]
                         [--out FILE]

--prep is the out directory of prepare_gauges.py; --run the working
directory of the FLUME run, which holds gauge_<name>.txt for each stage
gauge. With marks (marks.txt in --prep), --plotfile names the plotfile whose
flood maps are scored (the last one holds the largest depth of the whole
run). A mark counts as dry when the largest depth of its cell is not above
--wet-depth (m, default 1e-6, the default of flume.dry_depth; give the
run's flume.dry_depth). FLUME must be built in double precision, for the
gauge cell rule and the grid check.

For each stage gauge: n, NSE, RMSE, bias, peaks and the lag of the modelled
peak, and the number of observations below the bed of the gauge cell; for
the marks: n, the number dry, the number below the bed of their cell, MAE,
mean error and the largest error. Printed and written to --out (default <run>/compare.txt).
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import plotfile  # noqa: E402
from flume_prep.gauges import mark_scores, stage_scores  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

CELL = re.compile(r"cell \((\d+), (\d+)\)")


def parse(argv):
    p = argparse.ArgumentParser(prog="compare_gauges.py", description=__doc__.split("\n")[0])
    p.add_argument("--prep", type=Path, required=True)
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--plotfile", type=Path)
    p.add_argument("--wet-depth", type=float, default=1e-6)
    p.add_argument("--out", type=Path)
    return p.parse_args(argv)


def read_columns(path, ncol, what):
    rows = []
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise PrepError(f"{what} {path}: {e}")
    for n, s in enumerate(lines, 1):
        w = s.split("#", 1)[0].split()
        if not w:
            continue
        try:
            v = [float(x) for x in w[:ncol]]
        except ValueError:
            raise PrepError(f"{what} {path} line {n}: not numbers")
        if len(v) < ncol or not all(math.isfinite(x) for x in v):
            raise PrepError(f"{what} {path} line {n}: {ncol} finite numbers needed")
        rows.append(v)
    if not rows:
        raise PrepError(f"{what} {path}: no values")
    return np.asarray(rows), lines


def read_marks_file(path, ni, nj):
    """marks.txt of prepare_gauges.py: (id, x, y, z, i, j), each cell inside ni x nj."""
    marks = []
    for n, s in enumerate(path.read_text().splitlines(), 1):
        w = s.split("#", 1)[0].split()
        if not w:
            continue
        try:
            m = (w[0], float(w[1]), float(w[2]), float(w[3]), int(w[4]), int(w[5]))
        except (ValueError, IndexError):
            raise PrepError(f"{path} line {n}: not 'id x y elevation i j'")
        if len(w) != 6 or not math.isfinite(m[3]) or not (0 <= m[4] < ni and 0 <= m[5] < nj):
            raise PrepError(f"{path} line {n}: not 'id x y elevation i j' inside the grid")
        marks.append(m)
    if not marks:
        raise PrepError(f"{path}: no marks")
    return marks


def read_prep(prep):
    """The grid and the stage gauges ({name: cell}) of gauges.txt."""
    try:
        lines = (prep / "gauges.txt").read_text().splitlines()
    except OSError as e:
        raise PrepError(f"--prep {prep}: no gauges.txt of prepare_gauges.py ({e})")
    grid, stages = {}, {}
    for s in lines:
        w = s.split()
        if w and w[0] == "start" and len(w) == 2:
            grid["start"] = w[1]
        elif w and w[0] in ("x0", "y0", "cell"):
            grid[w[0]] = float(w[1])
        elif w and w[0] in ("nx", "ny"):
            grid[w[0]] = int(w[1])
        elif w and w[0] == "stage":
            m = CELL.search(s)
            stages[w[1]] = (int(m.group(1)), int(m.group(2))) if m else None
    if set(grid) != {"x0", "y0", "nx", "ny", "cell", "start"}:
        raise PrepError(f"--prep {prep}: gauges.txt lacks the grid")
    return grid, stages


def run(a, log=print):
    if not (math.isfinite(a.wet_depth) and a.wet_depth >= 0.0):
        raise PrepError(f"--wet-depth must be a finite number of at least 0 (got {a.wet_depth!r})")
    grid, stages = read_prep(a.prep)
    has_marks = (a.prep / "marks.txt").exists()
    if has_marks and a.plotfile is None:
        raise PrepError(f"--prep {a.prep} has marks.txt: give --plotfile")
    if not has_marks and a.plotfile is not None:
        raise PrepError(f"--plotfile: --prep {a.prep} has no marks.txt")
    if not stages and not has_marks:
        raise PrepError(f"--prep {a.prep}: no stage gauge and no marks to score")
    out = [f"t = 0 at {grid['start']} (--start of prepare_gauges.py)"]
    t_end = None
    for name, cell in stages.items():
        obs, _ = read_columns(a.prep / f"stage_{name}.txt", 2, "observed")
        mod, lines = read_columns(a.run / f"gauge_{name}.txt", 4, "--run")
        m = CELL.search(lines[0]) if lines else None
        if not m or (int(m.group(1)), int(m.group(2))) != cell:
            raise PrepError(f"--run {a.run}: gauge_{name}.txt reads cell "
                            f"{m.group(0) if m else '?'}, prepare_gauges.py placed it in "
                            f"cell {cell}")
        t_end = mod[-1, 1] if t_end is None else max(t_end, mod[-1, 1])
        sc = stage_scores(obs[:, 0], obs[:, 1], mod[:, 1], mod[:, 3])
        bed = mod[0, 3] - mod[0, 2]                 # surface - depth: the bed of the cell
        below = int(((obs[:, 0] >= mod[0, 1]) & (obs[:, 0] <= mod[-1, 1])
                     & (obs[:, 1] < bed)).sum())
        if sc["n"] < 2:
            out.append(f"stage {name}: {sc['n']} observed values inside the run "
                       f"({mod[0, 1]:g} to {mod[-1, 1]:g} s); no score")
            continue
        nse = "n/a (observed stage constant)" if sc["nse"] is None else f"{sc['nse']:.4f}"
        if sc["nse"] is None:
            lag = "lag n/a"
        elif sc["peak_at_end"]:
            lag = f"lag at least {sc['peak_lag']:+g} s: the modelled peak is at the end"
        else:
            lag = f"lag {sc['peak_lag']:+g} s"
        out.append(f"stage {name}: n {sc['n']}, NSE {nse}, RMSE {sc['rmse']:.4g} m, "
                   f"bias {sc['bias']:+.4g} m, peak observed {sc['peak_obs']:.4f} m at "
                   f"{sc['t_peak_obs']:g} s, modelled {sc['peak_model']:.4f} m at "
                   f"{sc['t_peak_model']:g} s ({lag}); cell bed {bed:.4f} m, "
                   f"{below} observed value(s) below it")
    if has_marks:
        head, f = plotfile.read(a.plotfile)
        nj, ni = head["shape"]
        lo, hi = head["prob_lo"], head["prob_hi"]
        want_hi = (grid["x0"] + grid["nx"] * grid["cell"], grid["y0"] + grid["ny"] * grid["cell"])
        ext = max(abs(want_hi[0] - grid["x0"]), abs(want_hi[1] - grid["y0"]))
        if ((ni, nj) != (grid["nx"], grid["ny"])
                or max(abs(lo[0] - grid["x0"]), abs(lo[1] - grid["y0"]),
                       abs(hi[0] - want_hi[0]), abs(hi[1] - want_hi[1])) > 1e-9 * ext):
            raise PrepError(f"--plotfile {a.plotfile}: {ni} x {nj} cells from {lo[:2]} to "
                            f"{hi[:2]}, not the grid of gauges.txt")
        for v in ("max_depth", "bed_elevation"):
            if v not in f:
                raise PrepError(f"--plotfile {a.plotfile}: no {v} (run with flume.flood_maps = 1)")
        marks = read_marks_file(a.prep / "marks.txt", ni, nj)
        surface = f["bed_elevation"] + f["max_depth"]
        rows, sc = mark_scores(marks, surface, f["max_depth"] > a.wet_depth, f["bed_elevation"])
        out.append(f"plotfile {a.plotfile} at {head['time']:g} s")
        if t_end is not None and head["time"] < t_end:
            out.append(f"  note: the gauge files go on to {t_end:g} s; the largest depth of "
                       f"the run may be later than this plotfile")
        line = f"marks: n {sc['n']}, dry {sc['n_dry']}"
        if "mae" in sc:
            line += (f", MAE {sc['mae']:.4g} m, mean error {sc['mean_error']:+.4g} m, "
                     f"largest |error| {sc['max_abs']:.4g} m")
        if "dry_short" in sc:
            line += f"; a dry mark is up to {sc['dry_short']:.4g} m above its cell's bed"
        if sc["n_below_bed"]:
            line += (f"; {sc['n_below_bed']} below the bed of their cell (datum, DEM or "
                     f"building cell?)")
        out.append(line)
        out += [f"  mark {mid} {z:.4f} m, cell bed {b:.4f} m: "
                + ("dry" if m is None else f"{m:.4f} m ({m - z:+.4f})")
                for mid, z, m, b in rows]
    text = "".join(f"{s}\n" for s in out)
    dest = a.out or a.run / "compare.txt"
    dest.write_text(text)
    log(text, end="")
    return dest


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        run(a)
    except PrepError as e:
        sys.exit(f"compare_gauges.py: {e}")


if __name__ == "__main__":
    main()
