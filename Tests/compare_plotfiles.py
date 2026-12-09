#!/usr/bin/env python3
"""Check that the plotfiles of a run are byte for byte those of another run.

Usage (in the directory of the run):
    compare_plotfiles.py <prefix> <reference directory> [--cells [--skip-var NAME]]

Every plotfile <prefix>NNNNN in this directory must also be in the reference
directory, and the other way round, with at least two of them, and every file
in each plotfile (header, box layout, data) must be identical to its copy.
Used where two decks must give the same answer to the last bit, for example
one boundary segment and the same cells split into two segments of one type.

With --cells the two runs may split the domain into different boxes, so the
files differ; then the variables, every value of every cell (read with
Tests/check_plotfile.py) and the time and step must be the same. Any set of
variables is read, so plotfiles with loss fields (infiltrated_depth and the
others) compare as those with the five fields of the state. With
--skip-var NAME the plotfiles here hold the variable NAME and those of the
reference do not; every other variable must be the same, in the same order.
--skip-var may be given more than once. A run with flume.burn.* writes
burn_severity, and one with flume.sediment.* concentration and bed_change,
which a run without them does not.
"""
import filecmp
import re
import struct
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def plotfiles(where, prefix):
    pattern = re.escape(prefix) + r"\d{5,}"
    return sorted(d.name for d in Path(where).iterdir() if d.is_dir() and re.fullmatch(pattern, d.name))


def files_of(root):
    return sorted(str(p.relative_to(root)) for p in Path(root).rglob("*") if p.is_file())


def read_cells(plotfile):
    """Header and {(i, j): [values]} of a plotfile, whatever its variables."""
    import check_plotfile as cp  # noqa: E402
    for f in (plotfile / "Header", plotfile / "Level_0" / "Cell_H"):
        if not f.is_file():
            sys.exit(f"FAIL: {f} does not exist")
    h = cp.read_header(plotfile / "Header")
    _, fab_on_disk = cp.read_cell_h(plotfile / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(plotfile / "Level_0", fab_on_disk)
    nx = h["domain_hi"][0] + 1
    ny = h["domain_hi"][1] + 1
    if len(cells) != nx * ny:
        sys.exit(f"FAIL: {plotfile}: {len(cells)} cells in the data files, expected {nx * ny}")
    return h, cells


def main():
    args = sys.argv[1:]
    cells = "--cells" in args
    args = [x for x in args if x != "--cells"]
    skip = []
    while "--skip-var" in args:
        k = args.index("--skip-var")
        if not cells or k + 1 >= len(args):
            sys.exit("usage: compare_plotfiles.py <prefix> <reference directory> --cells --skip-var NAME")
        skip.append(args[k + 1])
        del args[k:k + 2]
    if len(args) != 2:
        sys.exit("usage: compare_plotfiles.py <prefix> <reference directory> [--cells [--skip-var NAME]]")
    prefix, ref = args[0], Path(args[1])
    if not ref.is_dir():
        sys.exit(f"FAIL: no reference directory {ref}")
    if ref.resolve() == Path(".").resolve():
        sys.exit(f"FAIL: the reference directory {ref} is this directory")
    here = plotfiles(".", prefix)
    there = plotfiles(ref, prefix)
    if here != there:
        sys.exit(f"FAIL: plotfiles here {here}, in {ref} {there}")
    if len(here) < 2:
        sys.exit(f"FAIL: {len(here)} plotfile(s); the comparison needs the first and a later one")
    if cells:
        n = 0
        for name in here:
            h_mine, mine = read_cells(Path(name))
            h_theirs, theirs = read_cells(ref / name)
            keep = list(range(len(h_mine["vars"])))
            for sk in skip:
                if sk not in h_mine["vars"] or sk in h_theirs["vars"]:
                    sys.exit(f"FAIL: {name}: --skip-var {sk} must be a variable here only; here"
                             f" {h_mine['vars']}, in {ref} {h_theirs['vars']}")
            if skip:
                keep = [n for n, v in enumerate(h_mine["vars"]) if v not in skip]
            if [h_mine["vars"][n] for n in keep] != h_theirs["vars"]:
                sys.exit(f"FAIL: {name} holds the variables {h_mine['vars']} here and {h_theirs['vars']} in {ref}")
            if (h_mine["time"], h_mine["step"]) != (h_theirs["time"], h_theirs["step"]):
                sys.exit(f"FAIL: {name} is of step {h_mine['step']} at {h_mine['time']!r} here and of step"
                         f" {h_theirs['step']} at {h_theirs['time']!r} in {ref}")
            if mine.keys() != theirs.keys():
                sys.exit(f"FAIL: {name} holds other cells here than in {ref}")
            for c, v in mine.items():
                v = [v[n] for n in keep]
                # Bytes, so that -0.0 and 0.0 differ and a NaN matches only itself.
                if len(v) != len(theirs[c]) or struct.pack(f"<{len(v)}d", *v) != struct.pack(f"<{len(v)}d", *theirs[c]):
                    sys.exit(f"FAIL: {name} cell {c}: {list(v)} here, {list(theirs[c])} in {ref}")
                n += 1
        print(f"PASS: {len(here)} plotfiles, {n} cells, every value identical to those in {ref}")
        return
    n = 0
    for name in here:
        mine = files_of(Path(name))
        theirs = files_of(ref / name)
        if mine != theirs:
            sys.exit(f"FAIL: {name} holds {mine} here and {theirs} in {ref}")
        for f in mine:
            n += 1
            if not filecmp.cmp(Path(name) / f, ref / name / f, shallow=False):
                sys.exit(f"FAIL: {name}/{f} differs from its copy in {ref}")
    print(f"PASS: {len(here)} plotfiles, {n} files, identical to those in {ref}")


if __name__ == "__main__":
    main()
