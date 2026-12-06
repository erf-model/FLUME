#!/usr/bin/env python3
"""Check that the networks of Tests/Manhole/ctest are those of prepare_manhole.py,
and that the keys ManholeTests.cmake gives are those of its case.inputs.

usage: check_manhole_inputs.py <Tests/Manhole> <scratch directory>
           [--keys KEY=VALUE ... --bc-keys KEY=VALUE ...]

Writes every test of ctest/ again from manhole_ng.csv with the default
coefficients into the scratch directory and compares rig.inp and q1.txt
byte for byte. With --keys and --bc-keys (the lists mh_keys and mh_bc_keys
of ManholeTests.cmake, @DIR@ for the test's directory), the keys of each
case.inputs written must be those of --keys, with those of --bc-keys when
the test has surface inflow, and flume.stop_time of inputs_manhole: the same
keys, and the same values (whitespace aside; the file paths with @DIR@ the
test's directory of the scratch directory; stop_time as a number).
"""
import argparse
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prepare_manhole  # noqa: E402


def read_keys(path):
    """The key = value lines of an inputs file, comments and blank lines aside."""
    keys = {}
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        if "=" not in line:
            sys.exit(f"FAIL: {path}: a line without '=': {line}")
        k, v = (x.strip() for x in line.split("=", 1))
        if k in keys:
            sys.exit(f"FAIL: {path}: {k} is given twice")
        keys[k] = " ".join(v.split())
    return keys


def parse_pairs(items, what):
    out = {}
    for item in items:
        if "=" not in item:
            sys.exit(f"FAIL: {what}: {item} is not KEY=VALUE")
        k, v = item.split("=", 1)
        if k in out:
            sys.exit(f"FAIL: {what}: {k} is given twice")
        out[k] = " ".join(v.split())
    return out


def check_keys(name, written, want):
    """The keys of one case.inputs against those the test gives."""
    bad = []
    for k in sorted(set(written) | set(want)):
        if k not in written:
            bad.append(f"{name}: {k} is given by ManholeTests.cmake, not in case.inputs")
        elif k not in want:
            bad.append(f"{name}: {k} is in case.inputs, not given by ManholeTests.cmake")
        elif k == "flume.stop_time":
            try:
                differ = float(written[k]) != float(want[k])
            except ValueError:
                differ = True
            if differ:
                bad.append(f"{name}: flume.stop_time is {written[k]} in case.inputs"
                           f" and {want[k]} in inputs_manhole")
        elif written[k] != want[k]:
            bad.append(f"{name}: {k} is '{written[k]}' in case.inputs and '{want[k]}'"
                       " in ManholeTests.cmake")
    return bad


def main():
    ap = argparse.ArgumentParser(usage=__doc__)
    ap.add_argument("here")
    ap.add_argument("scratch")
    ap.add_argument("--keys", nargs="+", default=None)
    ap.add_argument("--bc-keys", nargs="+", default=None)
    args = ap.parse_args()
    if (args.keys is None) != (args.bc_keys is None):
        sys.exit("FAIL: give --keys and --bc-keys together")
    here, scratch = Path(args.here).resolve(), Path(args.scratch).resolve()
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
    stop = read_keys(here / "inputs_manhole").get("flume.stop_time")
    if args.keys is not None and stop is None:
        sys.exit("FAIL: inputs_manhole gives no flume.stop_time")
    bad, keyed = [], 0
    for n in names:
        prepare_manhole.write_test(tests[n], scratch, prepare_manhole.COEFFICIENT,
                                   prepare_manhole.LOSS)
        for f in ("rig.inp", "q1.txt"):
            a, b = here / "ctest" / n / f, scratch / n / f
            # read_text: the same lines whatever the line endings of the checkout
            if a.exists() != b.exists() or (a.exists() and a.read_text() != b.read_text()):
                bad.append(f"{n}/{f}")
        if args.keys is None:
            continue
        items = list(args.keys)
        if (here / "ctest" / n / "q1.txt").exists():
            items += args.bc_keys
        d = (scratch / n).resolve().as_posix()
        want = parse_pairs([i.replace("@DIR@", d) for i in items], "ManholeTests.cmake")
        want["flume.stop_time"] = stop
        bad += check_keys(n, read_keys(scratch / n / "case.inputs"), want)
        keyed += 1
    if bad:
        sys.exit("FAIL: not as prepare_manhole.py writes them: " + "; ".join(bad))
    print(f"PASS: {len(names)} networks of ctest/ as prepare_manhole.py writes them")
    if args.keys is not None:
        print(f"PASS: the keys of {keyed} case.inputs as ManholeTests.cmake gives them,"
              f" flume.stop_time {stop} s as inputs_manhole")


if __name__ == "__main__":
    main()
