#!/usr/bin/env python3
"""Check that the label mpi marks exactly the tests that need 2 or more ranks.

    check_mpi_label.py <ctest> <build dir> <mpiexec> <numproc flag> [<configuration>]

Reads the registered tests with ctest --show-only=json-v1. A test starts
2 or more ranks if its command holds the MPI launcher with a rank count of
2 or more (in the run or in the check; see ranks()). Such a test must have
PROCESSORS of at least that number. The tests that need 2 or more ranks
are those, and every test that requires a fixture set up by one of them,
at any depth, and test_mpi_label itself. These, and only these, must
carry the label mpi. The CI's
single-precision MPI job runs ctest -L '^mpi$', so a test left without the
label (for example, one registered after the labelling block at the end
of Tests/CMakeLists.txt) would not run there in single precision. At
least one test must carry the label.
"""
import json
import os
import shlex
import subprocess
import sys


def ranks(command, mpiexec, flag):
    """The largest rank count the command starts the launcher with, else 1.

    Two forms: the launcher as separate words, "<mpiexec> <flag> <n>"
    (flume_launcher); and tools/run_scenarios.py's "--np <n> --launcher
    '<mpiexec> <flag> {np}'" (Tests/ScenarioRuns), the launcher one string.
    """
    exe = os.path.basename(mpiexec)
    most = 1
    for i in range(len(command) - 2):
        if (os.path.basename(command[i]) == exe
                and command[i + 1] == flag and command[i + 2].isdigit()):
            most = max(most, int(command[i + 2]))
    if "--launcher" in command and "--np" in command:
        words = shlex.split(command[command.index("--launcher") + 1])
        n = command[command.index("--np") + 1]
        if (len(words) >= 3 and os.path.basename(words[0]) == exe
                and words[1] == flag and words[2] == "{np}" and n.isdigit()):
            most = max(most, int(n))
    return most


def main():
    ctest, build, mpiexec, flag = sys.argv[1:5]
    command = [ctest, "--test-dir", build, "--show-only=json-v1"]
    # A multi-config generator (Visual Studio, Xcode, Ninja Multi-Config)
    # lists no tests without -C.
    if len(sys.argv) > 5 and sys.argv[5]:
        command += ["-C", sys.argv[5]]
    out = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    tests = []
    for test in json.loads(out)["tests"]:
        props = {p["name"]: p["value"] for p in test.get("properties", [])}
        tests.append((test["name"], props, ranks(test.get("command") or [], mpiexec, flag)))
    bad = []
    need = {name for name, _, n in tests if n >= 2} | {"test_mpi_label"}
    grew = True
    while grew:   # fixtures set up by a test in the set, until none is added
        fixtures = {f for name, props, _ in tests if name in need
                    for f in props.get("FIXTURES_SETUP", [])}
        added = {name for name, props, _ in tests if name not in need
                 and fixtures.intersection(props.get("FIXTURES_REQUIRED", []))}
        need |= added
        grew = bool(added)
    labelled = 0
    for name, props, n in tests:
        labels = props.get("LABELS", [])
        procs = int(props.get("PROCESSORS", 1))
        has = "mpi" in labels
        labelled += has
        if n >= 2 and procs < n:
            bad.append(f"{name}: starts {n} ranks, PROCESSORS {procs}")
        if (name in need) != has:
            why = f"starts {n} rank(s)" if n >= 2 or name not in need else "needs a test on 2+ ranks"
            bad.append(f"{name}: {why}, labels {labels}")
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
