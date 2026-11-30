#!/usr/bin/env python3
"""Copy an ERF checkpoint with a blank line after the second line of its Header.

    blank_line_checkpoint.py <checkpoint> <copy>

ERF writes its Header as a title line, the finest level, four lines of
component counts and the step of each level, and reads the counts with
`>>`, which skips blank lines: ERF restarts from the copy at the same step.
FLUME reads the step from the seventh line, which in the copy is the last
count line: its step is then not ERF's, and FLUME must stop on it
(abort_erf_flume_checkpoint_step).
"""
import shutil
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: blank_line_checkpoint.py <checkpoint> <copy>")
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    lines = (src / "Header").read_text().splitlines(keepends=True)
    if len(lines) < 7 or lines[0] != "Checkpoint file for ERF\n":
        sys.exit(f"FAIL: {src}/Header is not laid out as ERF writes it")
    # With more levels FLUME would stop on the missing steps of the finer
    # levels, not on the step of level 0.
    if lines[1].split() != ["0"]:
        sys.exit(f"FAIL: {src}/Header: finest level {lines[1]!r}; the copy needs a checkpoint of one level")
    step = lines[6].split()
    count = lines[5].split()
    # The copy is only a test of the stop if the count FLUME reads in place
    # of the step differs from the step.
    if len(count) != 1 or not step or count[0] == step[0]:
        sys.exit(f"FAIL: {src}/Header: the last count line {lines[5]!r} is not one number other"
                 f" than the step {lines[6]!r}")
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst)
    (dst / "Header").write_text("".join(lines[:2]) + "\n" + "".join(lines[2:]))
    print(f"{dst}: {src} with a blank line after line 2; FLUME reads step {count[0]}, ERF {step[0]}")


if __name__ == "__main__":
    main()
