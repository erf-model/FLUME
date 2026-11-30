#!/usr/bin/env python3
"""Check that a velocity along y added to a run only shifts that velocity.

Usage (in the directory of the run):
    check_shift.py <prefix> <reference directory> --shift V [--dry D]
        [--tol-eps K | --rtol R]

The run here and the reference run differ only in the velocity along y of
their initial state, which here is that of the reference plus V. With a
domain periodic in y, a state that does not vary along y, a bed without
friction and a step fixed by flume.max_dt, the depth and the discharge along
x do not depend on that velocity, and the velocity along y is carried by the
flow: every plotfile here must hold the depth and the discharge along x of
its copy in the reference to the last bit, at the same time and step, and
in each cell deeper than D (default 0) a discharge along y within K machine
epsilons (default 4096), or R, of that of the reference plus V times the
depth, relative to the larger of 1 and its magnitude. In the cells at or
below D the discharge is zero in both runs. A cell that falls to D or below
loses its discharge in both runs, V times its depth more in this one; that
loss is carried on with the flow, so a front that crosses N cells needs R
of about N V D (25 V D in rating_curve_front_order*, 1.8e-5 measured;
the tests use 1e-4).

Boundary states that do not carry the velocity along the side (a ghost cell
with none, a flux of momentum along the side kept where no water passes)
break the shift where the velocity changes across the boundary cells.
"""
import argparse
import re
import struct
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_dam_break as cd  # noqa: E402


def plotfiles(where, prefix):
    pattern = re.escape(prefix) + r"\d{5,}"
    return sorted(d.name for d in Path(where).iterdir() if d.is_dir() and re.fullmatch(pattern, d.name))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("reference")
    p.add_argument("--shift", type=float, required=True)
    p.add_argument("--dry", type=float, default=0.0)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--tol-eps", type=float, default=4096.0)
    g.add_argument("--rtol", type=float)
    a = p.parse_args()
    if not a.shift != 0.0:
        sys.exit("FAIL: --shift must not be zero")
    ref = Path(a.reference)
    if not ref.is_dir():
        sys.exit(f"FAIL: no reference directory {ref}")
    if ref.resolve() == Path(".").resolve():
        sys.exit(f"FAIL: the reference directory {ref} is this directory")
    here = plotfiles(".", a.prefix)
    there = plotfiles(ref, a.prefix)
    if here != there:
        sys.exit(f"FAIL: plotfiles here {here}, in {ref} {there}")
    if len(here) < 2:
        sys.exit(f"FAIL: {len(here)} plotfile(s); the check needs the first and a later one")
    worst = 0.0
    where = None
    wet = 0
    for name in here:
        h_mine, mine, real_size = cd.read(Path(name))
        h_theirs, theirs, _ = cd.read(ref / name)
        eps = 2.0 ** -52 if real_size == 8 else 2.0 ** -23
        tol = a.tol_eps * eps if a.rtol is None else a.rtol
        if (h_mine["time"], h_mine["step"]) != (h_theirs["time"], h_theirs["step"]):
            sys.exit(f"FAIL: {name} is of step {h_mine['step']} at {h_mine['time']!r} here and of step"
                     f" {h_theirs['step']} at {h_theirs['time']!r} in {ref}")
        if mine.keys() != theirs.keys():
            sys.exit(f"FAIL: {name} holds other cells here than in {ref}")
        for c, v in mine.items():
            w = theirs[c]
            if struct.pack("<2d", v[0], v[1]) != struct.pack("<2d", w[0], w[1]):
                sys.exit(f"FAIL: {name} cell {c}: depth and discharge_x {v[0]!r}, {v[1]!r} here,"
                         f" {w[0]!r}, {w[1]!r} in {ref}")
            if not v[0] > a.dry:
                if v[2] != 0.0 or w[2] != 0.0:
                    sys.exit(f"FAIL: {name} cell {c}: depth {v[0]!r} at or below {a.dry}, discharge_y"
                             f" {v[2]!r} here and {w[2]!r} in {ref}")
                continue
            wet += 1
            want = w[2] + a.shift * v[0]
            off = abs(v[2] - want) / max(1.0, abs(want))
            if off != off:
                sys.exit(f"FAIL: {name} cell {c}: discharge_y {v[2]!r} here, {w[2]!r} in {ref}")
            if off > worst:
                worst = off
                where = (f"{name} cell {c}: discharge_y {v[2]!r}, expected {want!r} (that of {ref}"
                         f" plus {a.shift} times the depth {v[0]!r})")
    if wet == 0:
        sys.exit("FAIL: no cell deeper than the dry depth")
    if not worst <= tol:
        sys.exit(f"FAIL: {where}; off {worst:.3e}, tolerance {tol:.3e}")
    print(f"PASS: {len(here)} plotfiles, {wet} wet cells: depth and discharge_x identical to those in {ref},"
          f" discharge_y shifted by {a.shift} times the depth (largest off {worst:.3e}, tolerance {tol:.3e})")


if __name__ == "__main__":
    main()
