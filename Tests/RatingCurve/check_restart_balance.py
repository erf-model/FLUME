#!/usr/bin/env python3
"""Join the water balance of a restart with another segment type to that of
the run that wrote the checkpoint.

    check_restart_balance.py --reference <log> --first-step N --expect-columns NAME...

The log of a restart in a new folder starts at the first log step after the
checkpoint (step N), with the totals the checkpoint carries.
Tests/check_balance.py, which Tests/run_case.py runs on every log, needs
one that starts at step 0. This check

  * fails unless the columns of the log are `step time NAME... residual`,
    and those of the reference log are the same;
  * fails unless the first line is at a step above N;
  * fails if an `out_<segment>` column falls from one line to the next,
    across the checkpoint included;
  * writes the lines of the reference up to step N in front of those of
    the restart, so that the check of Tests/run_case.py covers the whole
    run: the totals of the checkpoint and the fluxes of the new segment
    must close together.
"""
import argparse
import sys


def read(path):
    head, names, rows = [], None, []
    for line in open(path):
        if line.startswith("#"):
            head.append(line)
            if line.startswith("# step "):
                names = line[2:].split()
        elif line.strip():
            rows.append(line)
    if names is None or not rows:
        sys.exit(f"FAIL: {path}: no '# step' header or no lines")
    return head, names, rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("log", nargs="?", default="water_balance.txt")
    p.add_argument("--reference", required=True)
    p.add_argument("--first-step", type=int, required=True)
    p.add_argument("--expect-columns", nargs="+", required=True)
    a = p.parse_args()
    head, names, rows = read(a.log)
    _, ref_names, ref_rows = read(a.reference)
    want = ["step", "time"] + a.expect_columns + ["residual"]
    if names != want:
        sys.exit(f"FAIL: columns {names}, expected {want}")
    if ref_names != want:
        sys.exit(f"FAIL: columns of the reference {ref_names}, expected {want}")
    first = int(rows[0].split()[0])
    if not first > a.first_step:
        sys.exit(f"FAIL: the first line is step {first}, not above {a.first_step}")
    kept = [r for r in ref_rows if int(r.split()[0]) <= a.first_step]
    if len(kept) < 2 or int(kept[0].split()[0]) != 0:
        sys.exit(f"FAIL: the reference has no 2 lines from step 0 to step {a.first_step}")
    joined = kept + rows
    for i, n in enumerate(names):
        if not n.startswith("out_"):
            continue
        v = [(int(r.split()[0]), float(r.split()[i])) for r in joined]
        for (s0, v0), (s1, v1) in zip(v, v[1:]):
            if v1 < v0:
                sys.exit(f"FAIL: {n} falls from step {s0} to step {s1}")
    with open(a.log, "w") as f:
        f.writelines(head + joined)
    print(f"restart balance: {len(kept)} lines of the reference to step {kept[-1].split()[0]}, "
          f"{len(rows)} of the restart from step {first}")
    print("PASS")


if __name__ == "__main__":
    main()
