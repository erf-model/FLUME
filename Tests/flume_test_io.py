"""Readers of the text files the test checks share: ESRI ASCII grids, rate
tables (hyetographs, evaporation tables) and FLUME's column logs.

Import it as the other shared Tests modules are: the check puts Tests/ on
sys.path, then `import flume_test_io`. Each reader exits with "FAIL: ..." on
a file it cannot use.
"""
import math
import sys
from pathlib import Path

#: m/s per mm/h.
MM_PER_H = 1.0 / 3.6e6


def fail(msg):
    sys.exit(f"FAIL: {msg}")


#: Lines of a run's output echoed from each end (echo_run_output).
ECHO_LINES = 500


def echo_run_output(text, saved):
    """Print what a run printed, for ctest's log, and keep all of it in the
    file `saved`. Past 2 * ECHO_LINES lines only the first and last
    ECHO_LINES are printed: a run of 279217 steps prints a line per step, and
    ctest on Windows took more than 800 s to read that output, against the
    6 s the run takes."""
    Path(saved).write_text(text, encoding="utf-8")
    lines = text.splitlines()
    if len(lines) <= 2 * ECHO_LINES:
        print(text, flush=True)
        return
    print("\n".join(lines[:ECHO_LINES]))
    print(f"... {len(lines) - 2 * ECHO_LINES} lines not shown; all {len(lines)} are in {saved}")
    print("\n".join(lines[-ECHO_LINES:]), flush=True)


def read_asc(path):
    """An ESRI ASCII grid as ({nx, ny, x0, y0, dx, dy, nodata}, values in file
    order: the northern row first, x fastest). x0 and y0 are the lower-left
    corner, from xllcorner or xllcenter; dx and dy from cellsize, else from dx
    and dy; nodata is the NODATA_value, or None."""
    tok = Path(path).read_text().split()
    head = {}
    k = 0
    while tok[k][0].isalpha():
        head[tok[k].lower()] = float(tok[k + 1])
        k += 2
    nx, ny = int(head["ncols"]), int(head["nrows"])
    dx = head.get("cellsize", head.get("dx"))
    dy = head.get("cellsize", head.get("dy"))
    x0 = head["xllcorner"] if "xllcorner" in head else head["xllcenter"] - 0.5 * dx
    y0 = head["yllcorner"] if "yllcorner" in head else head["yllcenter"] - 0.5 * dy
    vals = [float(t) for t in tok[k:]]
    if len(vals) != nx * ny:
        fail(f"{path}: {len(vals)} values, expected {nx * ny}")
    return dict(nx=nx, ny=ny, x0=x0, y0=y0, dx=dx, dy=dy, nodata=head.get("nodata_value")), vals


def read_grid(path):
    """Header {key: value} and rows (top first) of an ESRI ASCII grid, read line
    by line: a line that starts with a letter is a header line."""
    head = {}
    rows = []
    for line in Path(path).read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0][0].isalpha():
            head[parts[0].lower()] = float(parts[1])
        else:
            rows.append([float(v) for v in parts])
    return head, rows


def read_rate_table(path):
    """Times (s) and rates (m/s, from the mm/h of the file) of a two-column
    table such as a hyetograph; '#' starts a comment."""
    time, rate = [], []
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].split()
        if line:
            time.append(float(line[0]))
            rate.append(float(line[1]) * MM_PER_H)
    return time, rate


def read_table(path):
    """Column names (the last '#' line) and rows of a log or gauge file. Fails
    on a missing file, no column line, no values, a short line or a value that
    is not finite."""
    if not Path(path).is_file():
        fail(f"no {path} in {Path('.').resolve()}")
    names = None
    rows = []
    for s in Path(path).read_text().splitlines():
        if s.startswith("#"):
            names = s[1:].split()
        elif s.strip():
            rows.append([float(v) for v in s.split()])
    if names is None or not rows or any(len(r) != len(names) for r in rows):
        fail(f"{path}: no column line, no values or a short line")
    if any(not math.isfinite(v) for r in rows for v in r):
        fail(f"{path}: a value that is not a number")
    return names, rows
