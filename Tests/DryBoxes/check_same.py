#!/usr/bin/env python3
"""Check that a run gives, byte for byte, the files of a reference run.

Usage (in the directory of the run):
    check_same.py <prefix> <reference directory>

The plotfiles <prefix>NNNNN of the two directories must be the same set, with
at least two of them, and every file of each plotfile must be identical to
its copy (Tests/compare_plotfiles.py). Both runs must write a water balance
log (water_balance.txt), and the two logs must be identical.

Unlike Tests/DryCells/check_same.py this reads no values of the plotfiles,
so plotfiles with fields of the losses (evaporated_depth) can be compared.
That the run leaves boxes out is pinned by the test on its output
(Tests/DryBoxes/DryBoxesTests.cmake).
"""
import filecmp
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent.parent


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    prefix, reference = sys.argv[1], Path(sys.argv[2])
    r = subprocess.run([sys.executable, str(TESTS / "compare_plotfiles.py"), prefix, str(reference)],
                       check=False)
    if r.returncode != 0:
        sys.exit(r.returncode)
    log = Path("water_balance.txt")
    ref_log = reference / log.name
    if not log.is_file() or not ref_log.is_file():
        sys.exit(f"FAIL: {log} is missing here or in {reference}")
    if not filecmp.cmp(log, ref_log, shallow=False):
        sys.exit(f"FAIL: {log} differs from its copy in {reference}")
    print(f"PASS: {log} is identical to its copy ({len(log.read_text().splitlines())} lines)")


if __name__ == "__main__":
    main()
