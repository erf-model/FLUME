#!/usr/bin/env python3
"""Check that the networks of Tests/Manhole/ctest are those of prepare_manhole.py.

usage: check_manhole_inputs.py <Tests/Manhole> <scratch directory>

Writes every test of ctest/ again from manhole_ng.csv with the default
coefficients into the scratch directory and compares rig.inp and q1.txt
byte for byte.
"""
import filecmp
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_manhole  # noqa: E402


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    here, scratch = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    if not (here / "manhole_ng.csv").is_file():
        sys.exit(f"FAIL: no manhole_ng.csv in {here}")
    # The scratch directory is removed first: never the case or a directory above it.
    if scratch == here or scratch in here.parents or (scratch / "manhole_ng.csv").exists():
        sys.exit(f"FAIL: {scratch} holds the case; give a scratch directory of its own")
    if scratch.exists():
        shutil.rmtree(scratch)
    tests = {t["test"]: t for t in prepare_manhole.load(here / "manhole_ng.csv")}
    names = sorted(d.name for d in (here / "ctest").iterdir() if d.is_dir())
    if not names:
        sys.exit("FAIL: no test in ctest/")
    missing = [n for n in names if n not in tests]
    if missing:
        sys.exit("FAIL: not in manhole_ng.csv: " + ", ".join(missing))
    bad = []
    for n in names:
        prepare_manhole.write_test(tests[n], scratch, prepare_manhole.COEFFICIENT,
                                   prepare_manhole.LOSS)
        for f in ("rig.inp", "q1.txt"):
            a, b = here / "ctest" / n / f, scratch / n / f
            if a.exists() != b.exists() or (a.exists() and not filecmp.cmp(a, b, shallow=False)):
                bad.append(f"{n}/{f}")
    if bad:
        sys.exit("FAIL: not as prepare_manhole.py writes them: " + ", ".join(bad))
    print(f"PASS: {len(names)} networks of ctest/ as prepare_manhole.py writes them")


if __name__ == "__main__":
    main()
