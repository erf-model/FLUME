#!/usr/bin/env python3
"""Run one test case in its own directory, then check it.

    run_case.py --dir <dir> [--expect-output <regex>] [--reject-output <regex>]
                [--balance-factor <f>] --run <command...> --check <command...>
    run_case.py --dir <dir> --expect-abort <regex> --run <command...>

The directory is removed and made again, so a test never reads the output of an
earlier run. With --check, the run must exit with 0 and the check command, run
in the same directory, must exit with 0. With --expect-abort, the run must exit
with a non-zero code and its stdout or its stderr, each read on its own, must
match the regular expression. With
--expect-output, the output of a run that is checked must also match that
regular expression; with --reject-output it must not match that one. A run
that is checked and leaves water_balance.txt must also close its water balance to round-off (Tests/check_balance.py, with the
factor 64, or <f> with --balance-factor), over at least two lines; a run
that leaves none is reported as not checked.
"""
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_balance  # noqa: E402
import flume_test_io  # noqa: E402


def split_args(argv):
    """Split argv at the --dir, --expect-abort, --expect-output, --reject-output,
    --balance-factor, --run and --check markers."""
    out = {"--dir": [], "--expect-abort": [], "--expect-output": [], "--reject-output": [],
           "--balance-factor": [], "--run": [], "--check": []}
    key = None
    for a in argv:
        if a in out and key != "--check":
            # Once --check starts, everything after it belongs to the check
            # command, which has options of its own.
            key = a
            continue
        if key is None:
            sys.exit(f"run_case.py: unexpected argument {a!r}")
        out[key].append(a)
    return out


def main():
    # The run's output is printed again below; a byte the console cannot show
    # must not fail the test.
    sys.stdout.reconfigure(errors="backslashreplace")
    args = split_args(sys.argv[1:])
    if len(args["--dir"]) != 1 or not args["--run"]:
        sys.exit("run_case.py: --dir <dir> and --run <command...> are required")
    expect = args["--expect-abort"]
    if len(expect) > 1 or (bool(expect) == bool(args["--check"])):
        sys.exit("run_case.py: give exactly one of --check <command...> and --expect-abort <regex>")
    if expect and not expect[0].strip():
        sys.exit("run_case.py: the --expect-abort expression is empty and would match any output")
    output = args["--expect-output"]
    if len(output) > 1 or (output and (expect or not output[0].strip())):
        sys.exit("run_case.py: --expect-output takes one expression that is not empty, and goes with --check")
    reject = args["--reject-output"]
    if len(reject) > 1 or (reject and (expect or not reject[0].strip())):
        sys.exit("run_case.py: --reject-output takes one expression that is not empty, and goes with --check")
    factor = args["--balance-factor"]
    if factor:
        try:
            ok = (len(factor) == 1 and math.isfinite(float(factor[0]))
                  and float(factor[0]) >= 64 and not expect)
        except ValueError:
            ok = False
        if not ok:
            sys.exit("run_case.py: --balance-factor takes one finite number of at least 64, "
                     "and goes with --check")
    factor = float(factor[0]) if factor else None

    run_dir = Path(args["--dir"][0])
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)

    print("run:", " ".join(args["--run"]), flush=True)
    # An abort run's stderr is read through its own pipe. AMReX writes the
    # abort message and its " !!!" suffix to stderr in separate writes, and an
    # MPI launcher forwards a rank's stdout and stderr on their own: in one
    # pipe a stdout line can land inside the message (CI run 47698809445).
    run = subprocess.run(args["--run"], cwd=run_dir, stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE if expect else subprocess.STDOUT,
                         encoding="utf-8", errors="backslashreplace")
    printed = run.stdout
    if expect and run.stderr:
        if printed and not printed.endswith("\n"):
            printed += "\n"
        printed += "run_case.py: what the run wrote to stderr follows\n" + run.stderr
    # run.out is also read by the checks that read what the run prints
    # (Tests/Sewer). For an abort run it holds stdout, then stderr.
    flume_test_io.echo_run_output(printed, run_dir / "run.out")

    if expect:
        if run.returncode == 0:
            sys.exit("FAIL: the run was expected to abort but exited with 0")
        # Each stream on its own, so the message is matched as it was written.
        if not (re.search(expect[0], run.stderr) or re.search(expect[0], run.stdout)):
            sys.exit(f"FAIL: the run aborted without the expected message /{expect[0]}/")
        print(f"PASS: aborted (exit code {run.returncode}) with the expected message")
        return

    if run.returncode != 0:
        sys.exit(f"FAIL: the run exited with {run.returncode}")
    if output and not re.search(output[0], run.stdout):
        sys.exit(f"FAIL: the output of the run does not match /{output[0]}/")
    if reject and re.search(reject[0], run.stdout):
        sys.exit(f"FAIL: the output of the run matches /{reject[0]}/")
    print("check:", " ".join(args["--check"]), flush=True)
    check = subprocess.run(args["--check"], cwd=run_dir)
    if check.returncode != 0:
        sys.exit(f"FAIL: the check exited with {check.returncode}")

    # Every run that keeps a water balance (flume.log_int > 0, the default)
    # must close it to round-off at every line (Tests/check_balance.py).
    log = run_dir / "water_balance.txt"
    if log.exists():
        # A run stopped at step 0 (max_step = 0) logs step 0 alone.
        step0_only = re.search(r"^FLUME: 0 step\(s\)", run.stdout, re.M) is not None
        ok, msg, _ = check_balance.check(log, check_balance.DEFAULT_FACTOR if factor is None
                                         else factor, step0_only)
        print(f"balance: {msg}", flush=True)
        if not ok:
            sys.exit(f"FAIL: water balance: {msg}")
    else:
        print("balance: no water_balance.txt in the run directory, not checked", flush=True)


if __name__ == "__main__":
    main()
