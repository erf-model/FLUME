#!/usr/bin/env python3
"""Check that FLUME_TEST_TIMEOUT_SCALE multiplied the tests' time limits.

    check_timeout_scale.py <ctest> <build dir> <scale> [<configuration>]

Reads the registered tests with ctest --show-only=json-v1 and compares the
TIMEOUT of a few tests with the limit set in Tests/ (pinned here) times the
scale. Each pinned test comes from another place: the flume_add_regtest
helper, the flume_add_abort_test helper, a set_tests_properties call in
Tests/Surge/SurgeTests.cmake after the helper (registered with MPI only),
and this check itself. Every limit must also be at least the smallest one
set in Tests/ (60 s) times the scale: a test registered after the scaling
block, and so left unscaled, fails this when the scale is above 1.
"""
import json
import subprocess
import sys

PINNED = {
    "skeleton_defaults": (120, True),
    "abort_n_cell_missing": (120, True),
    "surge_setup_order1": (300, False),   # 2 ranks: not registered without MPI
    "test_timeout_scale": (60, True),
}
SMALLEST_LIMIT = 60


def main():
    ctest, build, scale = sys.argv[1], sys.argv[2], int(sys.argv[3])
    command = [ctest, "--test-dir", build, "--show-only=json-v1"]
    # A multi-config generator (Visual Studio, Xcode, Ninja Multi-Config)
    # lists no tests without -C.
    if len(sys.argv) > 4 and sys.argv[4]:
        command += ["-C", sys.argv[4]]
    out = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    limits = {}
    for test in json.loads(out)["tests"]:
        for prop in test.get("properties", []):
            if prop["name"] == "TIMEOUT":
                limits[test["name"]] = float(prop["value"])
    bad = 0
    for name, (limit, required) in PINNED.items():
        if name not in limits:
            if required:
                print(f"{name}: not registered, or has no TIMEOUT")
                bad += 1
            continue
        want = limit * scale
        status = "ok" if limits[name] == want else "WRONG"
        bad += status != "ok"
        print(f"{name}: TIMEOUT {limits[name]:g} s, expected {limit} x {scale} = {want} s: {status}")
    low = sorted(n for n, t in limits.items() if t < SMALLEST_LIMIT * scale)
    if low:
        print(f"{len(low)} test(s) below {SMALLEST_LIMIT} x {scale} s, not scaled: "
              + ", ".join(low[:10]))
        bad += 1
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
