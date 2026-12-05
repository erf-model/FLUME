#!/usr/bin/env python3
"""Check the flood plotfiles and logs of a run against those of another run.

Usage (in the directory of the run, as the check of Tests/run_case.py):

    check_coupled.py <prefix> --dt <s> [--substeps]
                     [--column-mean <ERF plotfile> <flood plotfile> <ratio>]
    check_coupled.py <prefix> --dt <s> [--substeps] --reference <dir> [--reference-every <k>]
                     [--reference-is-copy] --log <file>...
                     [--column-mean <ERF plotfile> <flood plotfile> <ratio>]
                     [--restart-balance-rtol <r>] [--restart-ranks <n>]
                     [--restart <checkpoint> <command...>]

ERF names a flood plotfile with its own step, and FLUME writes its own step
and time in the header. Each plotfile <prefix>NNNNN here must carry FLUME
step N and time N * dt exactly, with N the step in its name, and there must
be at least two. FLUME takes no step longer than flume.max_dt = dt, so a time
of N * dt after N steps means that every step was dt: in a stand-alone run
that no step was cut short by the CFL or rain limit, and in a run inside ERF
that each ERF step was one FLUME step. This is all that is checked without
--reference (the stand-alone run).

With --substeps, dt is ERF's step and FLUME takes its own, shorter steps
inside it: each plotfile must carry time N * dt exactly (FLUME landed on the
end of every ERF step) and a FLUME step above N (after step 0). It goes with
--reference and --restart too, for a run with substeps checked against
another such run.

With --reference, every plotfile here must also be in <dir>, and the other
way round, with the same value in every cell, the same time and the same step
(Tests/compare_plotfiles.py --cells); and each log file (water_balance.txt,
gauge_<name>.txt) must be byte for byte that of <dir>. With
--reference-is-copy, <dir> is a copy of this run's own files (written by
Tests/ERFTerrain/check_terrain_bed.py --copy-to): that comparison could not
fail, so it is made only after --restart, which the option needs.

With --reference-every k, the plotfile <prefix>N here is compared with
<prefix>M of <dir>, M = k N: the reference is a stand-alone run that names
its plotfiles with FLUME's step, and each ERF step here holds k FLUME steps
(the step in the header must then be M too). It goes with --substeps and
without --restart.

With --column-mean, each field flood_<name> of the ERF plotfile must hold,
in the lowest layer of each column, the mean of <name> (depth, discharge_x,
discharge_y, bed_elevation, surface_elevation) over the ratio x ratio flood
cells of the column in the flood plotfile, within 4 machine epsilons of the
largest magnitude of that field, and 0 in the layers above. At least two
fields must be there.

With --restart, the run here has written the ERF checkpoint <checkpoint>
(ending in its step n). The flood plotfiles after step n are removed, the
logs are kept (they run past step n: the restart must cut them back), and
the command, which continues from that checkpoint, is run here. It must exit
with 0 and print FLUME's "restarted from <checkpoint>/Level_0/FLUME at step
k", where k is the step in <checkpoint>/Level_0/FLUME/Header: n, or with
--substeps the number of FLUME's steps so far, more than n. Then the
plotfiles and logs are checked against <dir> again.

With --restart-balance-rtol r > 0, for a restart on another number of ranks,
water_balance.txt after the restart need not be byte for byte that of <dir>:
it must have the same steps and times, and each value within r times the
largest magnitude of its column (the residual, the last column, within r
times the largest volume), as the sums over the ranks are taken in another
order. The plotfiles and gauge files must still be those of <dir> exactly.
With --restart-ranks n, the restart's output must report AMReX's "MPI
initialized with n MPI processes", so that it ran on the ranks it claims.
"""
import filecmp
import struct
import re
import shutil
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TESTS))
from check_plotfile import FAB_HEAD, read_cell_data, read_cell_h, read_header  # noqa: E402
from compare_plotfiles import plotfiles  # noqa: E402


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def check_steps(prefix, dt, substeps=False):
    names = plotfiles(".", prefix)
    if len(names) < 2:
        fail(f"{len(names)} plotfiles {prefix}NNNNN here, at least 2 needed")
    for name in names:
        n = int(name[len(prefix):])
        h = read_header(Path(name) / "Header")
        if substeps:
            if h["time"] != n * dt or (h["step"] <= n if n > 0 else h["step"] != 0):
                fail(f"{name}: FLUME step {h['step']} at {h['time']!r} s, expected more than {n} "
                     f"steps at {n * dt!r} s (ERF's step {dt} s in FLUME steps)")
            continue
        if h["step"] != n or h["time"] != n * dt:
            fail(f"{name}: FLUME step {h['step']} at {h['time']!r} s, expected step {n} at "
                 f"{n * dt!r} s (every step {dt} s)")
    if substeps:
        print(f"PASS: {len(names)} plotfiles, each at ERF time N * {dt} s after more than N FLUME steps")
    else:
        print(f"PASS: {len(names)} plotfiles, each at FLUME step N and time N * {dt} s")
    return names


def data_rows(path):
    return [line.split() for line in Path(path).read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def check_balance_close(log, ref, rtol):
    a, b = data_rows(log), data_rows(ref / log)
    if not b or [r[:2] for r in a] != [r[:2] for r in b] or any(len(x) != len(y) for x, y in zip(a, b)):
        fail(f"{log}: other steps, times or columns than in {ref / log}")
    ncol = len(b[0])
    if ncol < 4:
        fail(f"{ref / log}: {ncol} columns, at least step, time, a volume and the residual expected")
    volume = max(abs(float(r[c])) for r in b for c in range(2, ncol - 1))
    worst = 0.0
    for c in range(2, ncol):
        scale = volume if c == ncol - 1 else max(abs(float(r[c])) for r in b)
        for x, y in zip(a, b):
            d = abs(float(x[c]) - float(y[c]))
            if d > rtol * scale:
                fail(f"{log} step {x[0]} column {c}: {x[c]} here, {y[c]} in {ref / log}, "
                     f"allowed {rtol:g} of {scale!r}")
            if scale > 0.0:
                worst = max(worst, d / scale)
    print(f"PASS: {log}: {len(a)} lines as in {ref / log}, largest difference {worst:.2e} of its "
          f"column's scale (allowed {rtol:g})")


def check_reference(prefix, ref, logs, rtol=0.0, every=1):
    if every == 1:
        r = subprocess.run([sys.executable, str(TESTS / "compare_plotfiles.py"), prefix, str(ref),
                            "--cells"])
    else:
        # The plotfiles here under the names of the reference's, in a
        # directory of links, compared from there.
        named = Path("reference_names")
        if named.exists():
            shutil.rmtree(named)
        named.mkdir()
        for name in plotfiles(".", prefix):
            n = int(name[len(prefix):])
            (named / f"{prefix}{every * n:05d}").symlink_to(Path(name).resolve())
        r = subprocess.run([sys.executable, str(TESTS / "compare_plotfiles.py"), prefix,
                            str(ref.resolve()), "--cells"], cwd=named)
    if r.returncode != 0:
        fail(f"the flood plotfiles differ from those of {ref}")
    for log in logs:
        if not Path(log).is_file() or not (ref / log).is_file():
            fail(f"{log}: missing here or in {ref}")
        if rtol > 0.0 and log == "water_balance.txt":
            check_balance_close(log, ref, rtol)
            continue
        if not filecmp.cmp(log, ref / log, shallow=False):
            fail(f"{log} differs from {ref / log}")
    exact = [log for log in logs if not (rtol > 0.0 and log == "water_balance.txt")]
    renamed = f" (plotfile N here as {every} N there)" if every != 1 else ""
    print(f"PASS: the flood plotfiles{renamed} and {', '.join(exact)} are those of {ref}")


def read_layers(level_dir):
    """Every cell {(i, j, k): [one value per component]} of a level, all layers."""
    _, fab_on_disk = read_cell_h(level_dir / "Cell_H")
    cells = {}
    for name, offset in fab_on_disk:
        with open(level_dir / name, "rb") as f:
            f.seek(offset)
            m = FAB_HEAD.fullmatch(f.readline())
            if not m:
                fail(f"{level_dir / name}: cannot read the FAB header")
            size = int(m.group(3))
            endian = "<" if int(m.group(4).split()[0]) == size else ">"
            lo = [int(m.group(k)) for k in (5, 6, 7)]
            hi = [int(m.group(k)) for k in (8, 9, 10)]
            ncomp = int(m.group(14))
            ni, nj, nk = (hi[d] - lo[d] + 1 for d in range(3))
            n = ni * nj * nk
            v = struct.unpack(f"{endian}{n * ncomp}{'d' if size == 8 else 'f'}",
                              f.read(n * ncomp * size))
            for k in range(nk):
                for j in range(nj):
                    for i in range(ni):
                        idx = (k * nj + j) * ni + i
                        cells[(lo[0] + i, lo[1] + j, lo[2] + k)] = [v[c * n + idx] for c in range(ncomp)]
    return cells, size


def check_column_mean(erf_plot, flood_plot, ratio):
    he, hf = read_header(Path(erf_plot) / "Header"), read_header(Path(flood_plot) / "Header")
    erf_cells, size = read_layers(Path(erf_plot) / "Level_0")
    _, fab = read_cell_h(Path(flood_plot) / "Level_0" / "Cell_H")
    flood_cells, _ = read_cell_data(Path(flood_plot) / "Level_0", fab)
    eps = 2.0 ** -52 if size == 8 else 2.0 ** -23
    k0 = he["domain_lo"][2]
    fields = [v for v in he["vars"] if v.startswith("flood_")]
    if len(fields) < 2:
        fail(f"{erf_plot} holds the flood fields {fields}: at least 2 needed")
    for field in fields:
        c_e, c_f = he["vars"].index(field), hf["vars"].index(field[len("flood_"):])
        scale = max(abs(v[c_f]) for v in flood_cells.values())
        worst = 0.0
        for (i, j, k), v in erf_cells.items():
            if k != k0:
                if v[c_e] != 0.0:
                    fail(f"{erf_plot} {field} at {(i, j, k)}: {v[c_e]!r} above the lowest layer, not 0")
                continue
            mean = sum(flood_cells[(ratio * i + a, ratio * j + b)][c_f]
                       for a in range(ratio) for b in range(ratio)) / ratio ** 2
            worst = max(worst, abs(v[c_e] - mean))
        if worst > 4.0 * eps * scale:
            fail(f"{erf_plot} {field}: differs from the mean of {flood_plot} by {worst!r}, "
                 f"bound {4.0 * eps * scale!r}")
        print(f"PASS: {erf_plot} {field} is the mean over {ratio} x {ratio} cells of {flood_plot} "
              f"(largest difference {worst:.3g})")


def main():
    args = sys.argv[1:]
    restart = []
    if "--restart" in args:
        i = args.index("--restart")
        restart = args[i + 1:]
        args = args[:i]
    rtol = 0.0
    if "--restart-balance-rtol" in restart:
        fail("--restart-balance-rtol goes before --restart, not in the restart's command")
    if "--restart-balance-rtol" in args:
        i = args.index("--restart-balance-rtol")
        try:
            rtol = float(args[i + 1])
        except (IndexError, ValueError):
            fail("--restart-balance-rtol takes a number")
        if not 0.0 < rtol < 1.0 or not restart:
            fail("--restart-balance-rtol takes a number above 0 and below 1 and goes with --restart")
        del args[i:i + 2]
    ranks = None
    if "--restart-ranks" in restart:
        fail("--restart-ranks goes before --restart, not in the restart's command")
    if "--restart-ranks" in args:
        i = args.index("--restart-ranks")
        try:
            ranks = int(args[i + 1])
        except (IndexError, ValueError):
            fail("--restart-ranks takes a number")
        if ranks < 1 or not restart:
            fail("--restart-ranks takes a number above 0 and goes with --restart")
        del args[i:i + 2]
    column = None
    if "--column-mean" in args:
        i = args.index("--column-mean")
        if i + 3 >= len(args):
            fail("--column-mean takes an ERF plotfile, a flood plotfile and the ratio")
        column = (args[i + 1], args[i + 2], int(args[i + 3]))
        del args[i:i + 4]
    logs = []
    if "--log" in args:
        i = args.index("--log")
        logs = args[i + 1:]
        args = args[:i]
    substeps = "--substeps" in args
    is_copy = "--reference-is-copy" in args
    args = [a for a in args if a != "--reference-is-copy"]
    if is_copy and not restart:
        fail("--reference-is-copy needs --restart: the copy is compared after the restart only")
    args = [a for a in args if a != "--substeps"]
    every = 1
    if "--reference-every" in args:
        i = args.index("--reference-every")
        try:
            every = int(args[i + 1])
        except (IndexError, ValueError):
            fail("--reference-every takes a whole number")
        if every < 2 or restart:
            fail("--reference-every takes a number of 2 or more and goes without --restart")
        del args[i:i + 2]
    ref = None
    if "--reference" in args:
        i = args.index("--reference")
        if i + 1 >= len(args):
            fail("--reference takes a directory")
        ref = Path(args[i + 1])
        del args[i:i + 2]
    if len(args) != 3 or args[1] != "--dt" or bool(ref) != bool(logs) or (restart and not ref) \
            or (every != 1 and not (ref and substeps)):
        fail("usage: check_coupled.py <prefix> --dt <s> [--substeps] [--reference <dir> "
             "[--reference-every <k>] --log <file>... "
             "[--restart-balance-rtol <r>] [--restart-ranks <n>] [--restart <checkpoint> <command...>]]")
    prefix, dt = args[0], float(args[2])

    check_steps(prefix, dt, substeps)
    if column:
        check_column_mean(*column)
    if ref is None:
        return
    if not ref.is_dir() or ref.resolve() == Path(".").resolve():
        fail(f"no reference directory {ref}, or it is this directory")
    # --reference-is-copy: the reference is a copy of this run's files
    # (check_terrain_bed.py --copy-to); comparing before the restart cannot
    # fail, so only the comparison after the restart is made.
    if is_copy:
        print(f"{ref} is a copy of this run: compared after the restart only")
    else:
        check_reference(prefix, ref, logs, every=every)
    if not restart:
        return

    chk, command = restart[0], restart[1:]
    m = re.search(r"(\d+)$", chk)
    if not m or not (Path(chk) / "Header").is_file() or not command:
        fail(f"--restart needs a checkpoint written here (no {chk}/Header) and a command")
    n = int(m.group(1))
    removed = [p for p in plotfiles(".", prefix) if int(p[len(prefix):]) > n]
    if not removed:
        fail(f"no flood plotfile after the checkpoint's step {n}: the restart would show nothing")
    for p in removed:
        shutil.rmtree(p)
    print(f"removed {' '.join(removed)}; restart: {' '.join(command)}", flush=True)
    run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         encoding="utf-8", errors="backslashreplace")
    print(run.stdout, flush=True)
    if run.returncode != 0:
        fail(f"the restart exited with {run.returncode}")
    # FLUME's step in its checkpoint: n, or with substeps the number of
    # FLUME's steps in ERF's first n, which is more than n.
    header = Path(chk) / "Level_0" / "FLUME" / "Header"
    words = dict(line.split(None, 1) for line in header.read_text().splitlines() if " " in line) \
        if header.is_file() else {}
    if "step" not in words:
        fail(f"no 'step' line in {header}")
    k = int(words["step"])
    if (k <= n) if substeps else (k != n):
        fail(f"{header}: FLUME's step {k}, {'more than ' if substeps else ''}{n} expected")
    m = re.search(rf"restarted from {re.escape(chk)}/Level_0/FLUME at step (\d+)\b", run.stdout)
    if not m or int(m.group(1)) != k:
        fail(f"FLUME did not report continuing from {chk}/Level_0/FLUME at step {k}")
    if ranks is not None:
        if not re.search(rf"^MPI initialized with {ranks} MPI processes$", run.stdout, re.M):
            fail(f"the restart did not report {ranks} MPI processes")
        print(f"PASS: the restart ran on {ranks} MPI processes")
    check_steps(prefix, dt, substeps)
    check_reference(prefix, ref, logs, rtol)


if __name__ == "__main__":
    main()
