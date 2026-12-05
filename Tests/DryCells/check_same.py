#!/usr/bin/env python3
"""Check that a run gives, byte for byte, the files of a reference run.

Usage (in the directory of the run):
    check_same.py <prefix> <reference directory> [--dry-depth D]
                  [--min-dry N] [--min-wet N] [--min-film N]

The plotfiles <prefix>NNNNN of the two directories must be the same set, with
at least two of them, and every file of each plotfile must be identical to
its copy (Tests/compare_plotfiles.py). The water balance logs
(water_balance.txt) must exist in both and be identical too.

The comparison only says something when the run holds both kinds of cell.
In the last plotfile at least --min-dry cells must have a depth at or below
--dry-depth (default 1e-6 m) and at least --min-wet cells a depth above it;
with --min-film at least that many cells must hold water at or below
--dry-depth (0 < depth <= D).
"""
import argparse
import filecmp
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TESTS))
import check_plotfile as cp  # noqa: E402
from compare_plotfiles import plotfiles  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("prefix")
    p.add_argument("reference", type=Path)
    p.add_argument("--dry-depth", type=float, default=1.0e-6)
    p.add_argument("--min-dry", type=int, default=1)
    p.add_argument("--min-wet", type=int, default=1)
    p.add_argument("--min-film", type=int, default=0)
    a = p.parse_args()

    r = subprocess.run([sys.executable, str(TESTS / "compare_plotfiles.py"), a.prefix, str(a.reference)],
                       check=False)
    if r.returncode != 0:
        sys.exit(r.returncode)

    log = Path("water_balance.txt")
    ref_log = a.reference / log.name
    for f in (log, ref_log):
        if not f.is_file():
            sys.exit(f"FAIL: no {f}: both runs must write the water balance log")
    if not filecmp.cmp(log, ref_log, shallow=False):
        sys.exit(f"FAIL: {log} differs from its copy in {a.reference}")
    print(f"PASS: {log} is identical to its copy ({len(log.read_text().splitlines())} lines)")

    last = plotfiles(".", a.prefix)[-1]
    # The variables of the plotfile, which may add those of sub-grid channels
    # (channel_depth, channel_discharge) to cp.VARS.
    h = cp.read_header(Path(last) / "Header")
    if h["vars"][:len(cp.VARS)] != cp.VARS:
        sys.exit(f"FAIL: {last}: variables {h['vars']}")
    _, fab_on_disk = cp.read_cell_h(Path(last) / "Level_0" / "Cell_H")
    cells, _ = cp.read_cell_data(Path(last) / "Level_0", fab_on_disk)
    i_h = h["vars"].index("depth")
    depths = [v[i_h] for v in cells.values()]
    dry = sum(1 for h in depths if h <= a.dry_depth)
    film = sum(1 for h in depths if 0.0 < h <= a.dry_depth)
    wet = len(depths) - dry
    print(f"{last}: {dry} cells at or below {a.dry_depth:g} m ({film} of them hold water), {wet} above")
    if dry < a.min_dry or wet < a.min_wet or film < a.min_film:
        sys.exit(f"FAIL: the run needs at least {a.min_dry} dry, {a.min_wet} wet and {a.min_film} film"
                 f" cells in {last}")
    print("PASS")


if __name__ == "__main__":
    main()
