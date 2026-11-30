#!/usr/bin/env python3
"""Check one run of the CO-UDlabs manhole rig against the measured exchange.

usage: check_manhole.py <manhole_ng.csv> <test> <band l/s> <expected l/s>

Run in the directory of the run. Reads sewer_exchange.txt, takes the mean
net flow out of the manhole orifice over the last 30 s (run_manhole.py), and
checks that:

  - it is within <band> of the measured Qe = Q3 - Q4 of <test>;
  - it is within 1 % of <expected>, the value of README.md, so that a change
    of the model within the band is still seen.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_manhole  # noqa: E402
import run_manhole  # noqa: E402


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    tests = {t["test"]: t for t in prepare_manhole.load(sys.argv[1])}
    name, band, expected = sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
    if name not in tests:
        sys.exit(f"check_manhole.py: no test {name} in {sys.argv[1]}")
    measured = run_manhole.measured_qe(tests[name]) * 1000.0
    model = run_manhole.read_exchange(Path("sewer_exchange.txt"))["qe"] * 1000.0
    ok = True
    if not abs(model - measured) <= band:
        print(f"FAIL: {name}: Qe {model:.3f} l/s, measured {measured:.3f} l/s, "
              f"off by more than {band} l/s")
        ok = False
    if not abs(model - expected) <= 0.01 * abs(expected):
        print(f"FAIL: {name}: Qe {model:.3f} l/s is not within 1 % of {expected} l/s (README.md)")
        ok = False
    if not ok:
        sys.exit(1)
    print(f"PASS: {name}: Qe {model:.3f} l/s, measured {measured:.3f} l/s "
          f"(within {band} l/s), README {expected} l/s")


if __name__ == "__main__":
    main()
