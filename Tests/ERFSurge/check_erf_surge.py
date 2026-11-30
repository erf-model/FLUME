#!/usr/bin/env python3
"""Check the storm surge driven by ERF's wind (flume.surge.erf_wind = 1).

Usage (in the directory of the coupled run, as the check of Tests/run_case.py):

    check_erf_surge.py closed --z1 <m> --z0 <m> --wind <U> <V>
                       <options of Tests/Surge/check_surge.py --mode uniform>
    check_erf_surge.py replay <index> <dt> <step> --replay <command...>
                       --restart <checkpoint> <command...>

closed: ERF's wind is (U, V) m/s at the centre of its lowest cell, <z1> m
above the ground, in every column. FLUME brings it to 10 m by the neutral log
law with roughness length <z0>:

    W10 = (U, V) ln(10 / z0) / ln(z1 / z0).

The factor is computed here, on its own (the CTest matches the factor FLUME
prints with the expected output of the run). The last plotfile is then checked against the steady discharge of the
uniform channel under the wind W10 by Tests/Surge/check_surge.py (prefix
channel, --mode uniform, --wind W10 and the options that follow).

replay: the coupled run took ERF's wind for <step> ERF steps of <dt> s and
wrote it to the index <index> (flume.surge.wind_replay_file). The checks:

index: every line is a time and two grids (x, y) in the index's directory;
line n (from 1) is at (n - 1) <dt> and names <stem>_<n>_x.asc and _y.asc,
six digits; the last line is "<step> <dt> <stem>_zero.asc <stem>_zero.asc";
the grid of zero is all 0; every grid has the cells of the first, its values
are finite and below 200 m/s in size, and the wind varies over the cells of
a grid and between the first and the last line (the case is not uniform).

replay: the command (the stand-alone run of the same flood, with
flume.surge.wind_grids = the index and flume.surge.interpolation = step) is
run in replay/; it must exit with 0. Every cell of flood<n> for n = <step> /
2 and <step> must hold the depth and the discharges of the coupled run to
the bit, and at the same time: the grids hold the wind with 17 digits, which
read back to the same double, and each run takes the same steps (one FLUME
step per ERF step), so the impulses are the same sums.

restart: the coupled run continues from <checkpoint> with the command. The
grids of the lines from the checkpoint's time on are removed first, and the
index is left whole: the restart must cut it back and write those grids
again. The index and every grid must then be those of the first run, to the
byte. The restart in abort_index/ without the index, in abort_stale/ with
the index cut back to half the checkpoint's time, and in abort_entries/ from
a copy of the checkpoint without wind_replay_index and wind_replay_close,
must stop with the messages of flume.surge.wind_replay_file (twice) and
flume.restart.
"""
import filecmp
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parent
sys.path.insert(0, str(TESTS))
from check_plotfile import read_cell_data, read_cell_h, read_header  # noqa: E402

WIND_MAX = 200.0


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def read_grid(path):
    """Header {key: value} and rows (top first) of an ESRI ASCII grid."""
    head = {}
    rows = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0][0].isalpha():
            head[parts[0].lower()] = float(parts[1])
        else:
            rows.append([float(v) for v in parts])
    return head, rows


def read_index(index):
    lines = []
    for n, line in enumerate(index.read_text().splitlines(), 1):
        parts = line.split()
        if len(parts) != 3:
            fail(f"{index}: line {n} is not a time and two grids: {line!r}")
        lines.append((float(parts[0]), parts[1], parts[2]))
    return lines


def flood(where, step):
    p = Path(where) / f"flood{step:05d}"
    if not p.is_dir():
        fail(f"no plotfile {p}")
    _, fab = read_cell_h(p / "Level_0" / "Cell_H")
    cells, _ = read_cell_data(p / "Level_0", fab)
    return read_header(p / "Header"), cells


def run(command, where, expect_abort=None):
    where.mkdir(exist_ok=True)
    print(f"in {where.name}/: {' '.join(command)}", flush=True)
    r = subprocess.run(command, cwd=where, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True)
    (where / "run.log").write_text(r.stdout)
    if expect_abort is None:
        if r.returncode != 0:
            print(r.stdout[-3000:])
            fail(f"the run in {where.name}/ exited with {r.returncode}")
    else:
        if r.returncode == 0:
            fail(f"the run in {where.name}/ did not stop")
        if not re.search(expect_abort, r.stdout):
            print(r.stdout[-3000:])
            fail(f"the run in {where.name}/ did not print {expect_abort!r}")
        print(f"PASS: {where.name}/ stopped with {expect_abort!r}")
    return r.stdout


# --- closed ---------------------------------------------------------------

def closed(args):
    def take(key, n):
        if key not in args:
            fail(f"closed: {key} is required")
        i = args.index(key)
        vals = args[i + 1:i + 1 + n]
        del args[i:i + 1 + n]
        return vals
    z1 = float(take("--z1", 1)[0])
    z0 = float(take("--z0", 1)[0])
    u, v = (float(x) for x in take("--wind", 2))
    if not (0.0 < z0 < z1):
        fail("closed: 0 < z0 < z1 is required")
    factor = math.log(10.0 / z0) / math.log(z1 / z0)

    print(f"the log law brings the wind {z1} m above the ground to 10 m times {factor!r}")

    w10 = (u * factor, v * factor)
    cmd = [sys.executable, str(TESTS / "Surge" / "check_surge.py"), "channel", "--mode",
           "uniform", "--wind", repr(w10[0]), repr(w10[1])] + args
    print(" ".join(cmd), flush=True)
    r = subprocess.run(cmd)
    if r.returncode != 0:
        fail("the steady discharge under the wind at 10 m is not the closed form")


# --- replay ---------------------------------------------------------------

def check_index(index, dt, nstep):
    lines = read_index(index)
    stem = index.stem
    zero = f"{stem}_zero.asc"
    if len(lines) != nstep + 1:
        fail(f"{index}: {len(lines)} lines; {nstep} steps and the closing line expected")
    for n, (t, gx, gy) in enumerate(lines[:-1], 1):
        want = (float((n - 1) * dt), f"{stem}_{n:06d}_x.asc", f"{stem}_{n:06d}_y.asc")
        if (t, gx, gy) != want:
            fail(f"{index}: line {n} is {(t, gx, gy)}; {want} expected")
    if lines[-1] != (nstep * dt, zero, zero):
        fail(f"{index}: the last line is {lines[-1]}; ({nstep * dt}, {zero}, {zero}) expected")
    head0, rows0 = read_grid(index.parent / zero)
    if any(v != 0.0 for r in rows0 for v in r):
        fail(f"{zero} is not all 0")
    shape = (len(rows0), len(rows0[0]))
    spread = 0.0
    firstlast = []
    for t, gx, gy in lines[:-1]:
        pair = []
        for g in (gx, gy):
            head, rows = read_grid(index.parent / g)
            if head != head0 or (len(rows), len(rows[0])) != shape:
                fail(f"{g} is not on the cells of {zero}")
            vals = [v for r in rows for v in r]
            if not all(math.isfinite(v) and abs(v) < WIND_MAX for v in vals):
                fail(f"{g} holds a wind that is not finite or not below {WIND_MAX} m/s in size")
            spread = max(spread, max(vals) - min(vals))
            pair.append(vals)
        if t in (lines[0][0], lines[-2][0]):
            firstlast.append(pair)
    change = max(abs(a - b) for c in range(2) for a, b in zip(firstlast[0][c], firstlast[1][c]))
    if spread < 1e-3 or change < 1e-3:
        fail(f"the wind barely varies: {spread!r} m/s over the cells of a grid, {change!r} m/s "
             f"from the first line to the last")
    print(f"PASS: {index}: {nstep} pairs of grids, closed at {nstep * dt:g} s; the wind varies "
          f"by up to {spread:.3g} m/s over the cells and {change:.3g} m/s in time")


def check_replay(index, nstep, command):
    here = Path(".").resolve()
    run(command + [f"flume.surge.wind_grids={index.resolve()}"], here / "replay")
    for step in (nstep // 2, nstep):
        ha, a = flood(".", step)
        hb, b = flood("replay", step)
        if ha["time"] != hb["time"]:
            fail(f"flood{step:05d}: time {hb['time']} in replay/, {ha['time']} here")
        if a.keys() != b.keys():
            fail(f"flood{step:05d}: the cells of replay/ are not those here")
        for comp in range(3):
            d = max(abs(a[k][comp] - b[k][comp]) for k in a)
            if d != 0.0:
                fail(f"flood{step:05d}: {ha['vars'][comp]} of the replay differs from the "
                     f"coupled run by {d!r}")
        qmax = max(max(abs(v[1]), abs(v[2])) for v in a.values())
        print(f"PASS: flood{step:05d} of the replay is the coupled flood to the bit "
              f"(largest discharge {qmax!r} m2/s)")


def check_restart(index, nstep, chk, command):
    here = Path(".").resolve()
    wind_dir = index.parent
    ref = here / "wind_first_run"
    if ref.exists():
        shutil.rmtree(ref)
    shutil.copytree(wind_dir, ref)
    t_chk = None
    for line in (Path(chk) / "Level_0" / "FLUME" / "Header").read_text().splitlines():
        if line.startswith("time "):
            t_chk = float(line.split()[1])
    if t_chk is None:
        fail(f"{chk}/Level_0/FLUME/Header holds no time")
    zero = f"{index.stem}_zero.asc"
    removed = [g for t, gx, gy in read_index(index) if t >= t_chk and gx != zero
               for g in (gx, gy)]
    if not removed:
        fail(f"{index} has no grid at or after {t_chk} s: the restart would rewrite nothing")
    for g in removed:
        (wind_dir / g).unlink()
    print(f"removed {len(removed)} grids from {t_chk} s on; the index is left whole")

    key = r"flume\.surge\.wind_replay_file: \S+: "
    a = here / "abort_index"
    a.mkdir(exist_ok=True)
    if not (a / chk).exists():
        shutil.copytree(chk, a / chk)
    run(command, a, expect_abort=key + "cannot be opened")
    c = here / "abort_stale"
    c.mkdir(exist_ok=True)
    if not (c / chk).exists():
        shutil.copytree(chk, c / chk)
    if (c / wind_dir.name).exists():
        shutil.rmtree(c / wind_dir.name)
    shutil.copytree(ref, c / wind_dir.name)
    t_cut = t_chk / 2
    kept = [f"{t!r} {gx} {gy}\n" for t, gx, gy in read_index(index) if t < t_cut]
    (c / wind_dir.name / index.name).write_text("".join(kept) + f"{t_cut!r} {zero} {zero}\n")
    run(command, c, expect_abort=key + "does not hold what the run wrote up to the checkpoint")
    b = here / "abort_entries"
    b.mkdir(exist_ok=True)
    if (b / chk).exists():
        shutil.rmtree(b / chk)
    shutil.copytree(chk, b / chk)
    if (b / wind_dir.name).exists():
        shutil.rmtree(b / wind_dir.name)
    shutil.copytree(ref, b / wind_dir.name)
    h = b / chk / "Level_0" / "FLUME" / "Header"
    h.write_text("".join(s for s in h.read_text().splitlines(True)
                         if not s.startswith("wind_replay_")))
    run(command, b, expect_abort=r"flume\.restart: \S+: it was written without "
                                 r"flume\.surge\.wind_replay_file")

    print(f"restart: {' '.join(command)}", flush=True)
    r = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    Path("restart.log").write_text(r.stdout)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        fail(f"the restart exited with {r.returncode}")
    if not re.search(rf"restarted from {re.escape(chk)}/Level_0/FLUME at step", r.stdout):
        fail(f"the restart did not print 'restarted from {chk}/Level_0/FLUME'")
    names = sorted(p.name for p in ref.iterdir())
    if sorted(p.name for p in wind_dir.iterdir()) != names:
        fail(f"after the restart {wind_dir} holds other files than after the first run")
    match, mismatch, errors = filecmp.cmpfiles(ref, wind_dir, names, shallow=False)
    if mismatch or errors:
        fail(f"after the restart these files differ from those of the first run: "
             f"{' '.join(mismatch + errors)}")
    print(f"PASS: after the restart from {chk} the index and the {len(match) - 1} grids are "
          f"those of the first run, to the byte")
    # The flood of the restart: that of the replay (the first run's), to the bit.
    ha, a = flood(".", nstep)
    hb, b = flood("replay", nstep)
    if ha["time"] != hb["time"] or a.keys() != b.keys():
        fail(f"flood{nstep:05d} of the restart is not on the time and cells of the replay")
    for comp in range(3):
        d = max(abs(a[k][comp] - b[k][comp]) for k in a)
        if d != 0.0:
            fail(f"flood{nstep:05d}: {ha['vars'][comp]} of the restart differs from the first "
                 f"run by {d!r}")
    print(f"PASS: flood{nstep:05d} of the restart is the flood of the first run to the bit")


def replay(args):
    usage = ("usage: check_erf_surge.py replay <index> <dt> <step> --replay <command...> "
             "--restart <checkpoint> <command...>")
    if "--replay" not in args or "--restart" not in args:
        fail(usage)
    i = args.index("--replay")
    j = args.index("--restart")
    if not (i == 3 and j > i + 1 and len(args) > j + 2):
        fail(usage)
    index = Path(args[0])
    dt = float(args[1])
    nstep = int(args[2])
    if not index.is_file():
        fail(f"the coupled run wrote no {index}")
    if not math.isfinite(dt) or dt <= 0 or nstep < 2 or nstep % 2:
        fail("<dt> must be > 0 and <step> even")
    check_index(index, dt, nstep)
    check_replay(index, nstep, args[i + 1:j])
    check_restart(index, nstep, args[j + 1], args[j + 2:])


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("closed", "replay"):
        fail("usage: check_erf_surge.py closed|replay ...")
    (closed if sys.argv[1] == "closed" else replay)(sys.argv[2:])


if __name__ == "__main__":
    main()
