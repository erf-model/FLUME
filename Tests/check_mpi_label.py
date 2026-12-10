#!/usr/bin/env python3
"""Check that the label mpi marks exactly the tests that run on 2 or more ranks.

    check_mpi_label.py <ctest> <build dir> <mpiexec> <numproc flag> [<configuration>]

Reads the registered tests with ctest --show-only=json-v1. A test runs on
2 or more ranks if its command holds the MPI launcher followed by the
number-of-processes flag and a number of 2 or more (in the run or in the
check). Such a test must have PROCESSORS of at least that number and the
label mpi; a test with the label must be such a test. The CI's
single-precision MPI job runs ctest -L mpi, so a multi-rank test left
without the label (for example, one registered after the labelling block
at the end of Tests/CMakeLists.txt) would not run there. At least one test
must carry the label.
"""
import json
import os
import subprocess
import sys


def ranks(command, mpiexec, flag):
    """The largest rank count the command starts the launcher with, else 1."""
    most = 1
    for i in range(len(command) - 2):
        if (os.path.basename(command[i]) == os.path.basename(mpiexec)
                and command[i + 1] == flag and command[i + 2].isdigit()):
            most = max(most, int(command[i + 2]))
    return most


def main():
    ctest, build, mpiexec, flag = sys.argv[1:5]
    command = [ctest, "--test-dir", build, "--show-only=json-v1"]
    # A multi-config generator (Visual Studio, Xcode, Ninja Multi-Config)
    # lists no tests without -C.
    if len(sys.argv) > 5 and sys.argv[5]:
        command += ["-C", sys.argv[5]]
    out = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    bad = []
    labelled = 0
    for test in json.loads(out)["tests"]:
        props = {p["name"]: p["value"] for p in test.get("properties", [])}
        labels = props.get("LABELS", [])
        procs = int(props.get("PROCESSORS", 1))
        n = ranks(test.get("command") or [], mpiexec, flag)
        has = "mpi" in labels
        labelled += has
        if n >= 2 and procs < n:
            bad.append(f"{test['name']}: starts {n} ranks, PROCESSORS {procs}")
        if (n >= 2) != has:
            bad.append(f"{test['name']}: starts {n} rank(s), labels {labels}")
    print(f"{labelled} test(s) labelled mpi")
    if labelled == 0:
        print("no test is labelled mpi")
        return 1
    for line in bad[:20]:
        print(line)
    if bad:
        print(f"{len(bad)} problem(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
