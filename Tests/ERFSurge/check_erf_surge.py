#!/usr/bin/env python3
"""Check the storm surge driven by ERF's wind (flume.surge.erf_wind = 1) and
air pressure (flume.surge.erf_pressure = 1).

Usage (in the directory of the coupled run, as the check of Tests/run_case.py):

    check_erf_surge.py closed --z1 <m> --z0 <m> --wind <U> <V>
                       <options of Tests/Surge/check_surge.py --mode uniform>
    check_erf_surge.py replay <index> <dt> <step> --replay <command...>
                       --restart <checkpoint> <command...>
    check_erf_surge.py pressure <index> <dt> <step> --plt2d <steps...>
                       --air-density <kg/m3> --gravity <m/s2> [--level <l>]
                       [--substeps <s>] [--edges wrap|hold] [--rtol <r>]
                       [--replay <command...> --restart <checkpoint> <command...>]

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

pressure: the coupled run took ERF's air pressure and wrote it at FLUME's
datum to the index <index> (flume.surge.pressure_replay_file): one grid on a
line, closed by the grid of 101325 Pa, every value from 80000 to 110000 Pa.
Line <s> n (default s = 1) must be level <l> (default 0) of ERF's 2D plotfile
plt2d<n> for each n of --plt2d: surf_pres + rho_a g z_surf of each column,
interpolated bilinearly between the column centres onto the flood cells, to
<r> of itself (default 1e-12). Beyond the edges of the columns the values wrap (a periodic
region that spans the domain) or the edge column holds (--edges hold). The
pressure and the ground must each vary by at least 10 (Pa, m) over the cells
and the pressure by at least 1 Pa from the first to the last step of
--plt2d. With --replay and --restart, the replay and the restart are checked
as for the wind, with flume.surge.pressure_grids and
flume.surge.pressure_replay_file.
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
import check_balance  # noqa: E402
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


def read_index(index, ngrid):
    """[(time, [grid names])] of an index with `ngrid` grids on a line."""
    lines = []
    for n, line in enumerate(index.read_text().splitlines(), 1):
        parts = line.split()
        if len(parts) != 1 + ngrid:
            fail(f"{index}: line {n} is not a time and {ngrid} grid(s): {line!r}")
        lines.append((float(parts[0]), parts[1:]))
    return lines


# What the wind and the pressure replays write: the key of the stand-alone
# run that reads the index back, the key of the index in the coupled run,
# the prefix of its entries in the checkpoint, the suffixes of the grids of
# a line, the closing grid and its value, and the range of the values.
WIND = dict(what="wind", grids_key="flume.surge.wind_grids",
            file_key=r"flume\.surge\.wind_replay_file", chk="wind_replay_",
            suffixes=("_x", "_y"), close="zero", close_value=0.0, lo=-WIND_MAX, hi=WIND_MAX,
            unit="m/s")
PRESSURE = dict(what="air pressure", grids_key="flume.surge.pressure_grids",
                file_key=r"flume\.surge\.pressure_replay_file", chk="pressure_replay_",
                suffixes=("",), close="reference", close_value=101325.0, lo=80000.0,
                hi=110000.0, unit="Pa")


def flood(where, step):
    p = Path(where) / f"flood{step:05d}"
    if not p.is_dir():
        fail(f"no plotfile {p}")
    _, fab = read_cell_h(p / "Level_0" / "Cell_H")
    cells, _ = read_cell_data(p / "Level_0", fab)
    return read_header(p / "Header"), cells


def run(command, where, expect_abort=None, balance_factor=check_balance.DEFAULT_FACTOR):
    """Run `command` in `where`. A run that is not to abort must exit with 0
    and, as run_case.py asks of every run, close the water balance of its
    water_balance.txt with `balance_factor`."""
    where.mkdir(exist_ok=True)
    print(f"in {where.name}/: {' '.join(command)}", flush=True)
    r = subprocess.run(command, cwd=where, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True)
    (where / "run.log").write_text(r.stdout)
    if expect_abort is None:
        if r.returncode != 0:
            print(r.stdout[-3000:])
            fail(f"the run in {where.name}/ exited with {r.returncode}")
        log = where / "water_balance.txt"
        if log.exists():
            ok, msg, _ = check_balance.check(log, balance_factor)
            if not ok:
                fail(f"{where.name}/water_balance.txt: {msg}")
            print(f"PASS: {where.name}/ balance: {msg}", flush=True)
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

def check_index(index, dt, nstep, kind):
    sfx = kind["suffixes"]
    lines = read_index(index, len(sfx))
    stem = index.stem
    close = f"{stem}_{kind['close']}.asc"
    if len(lines) != nstep + 1:
        fail(f"{index}: {len(lines)} lines; {nstep} steps and the closing line expected")
    for n, (t, grids) in enumerate(lines[:-1], 1):
        want = (float((n - 1) * dt), [f"{stem}_{n:06d}{x}.asc" for x in sfx])
        if (t, grids) != want:
            fail(f"{index}: line {n} is {(t, grids)}; {want} expected")
    if lines[-1] != (nstep * dt, [close] * len(sfx)):
        fail(f"{index}: the last line is {lines[-1]}; ({nstep * dt}, {[close] * len(sfx)}) "
             f"expected")
    head0, rows0 = read_grid(index.parent / close)
    if any(v != kind["close_value"] for r in rows0 for v in r):
        fail(f"{close} is not all {kind['close_value']}")
    shape = (len(rows0), len(rows0[0]))
    spread = 0.0
    firstlast = []
    for t, grids in lines[:-1]:
        vals_of_line = []
        for g in grids:
            head, rows = read_grid(index.parent / g)
            if head != head0 or (len(rows), len(rows[0])) != shape:
                fail(f"{g} is not on the cells of {close}")
            vals = [v for r in rows for v in r]
            if not all(math.isfinite(v) and kind["lo"] < v < kind["hi"] for v in vals):
                fail(f"{g} holds a {kind['what']} that is not finite or not between "
                     f"{kind['lo']} and {kind['hi']} {kind['unit']}")
            spread = max(spread, max(vals) - min(vals))
            vals_of_line.append(vals)
        if t in (lines[0][0], lines[-2][0]):
            firstlast.append(vals_of_line)
    change = max(abs(a - b) for c in range(len(sfx))
                 for a, b in zip(firstlast[0][c], firstlast[1][c]))
    if spread < 1e-3 or change < 1e-3:
        fail(f"the {kind['what']} barely varies: {spread!r} {kind['unit']} over the cells of a "
             f"grid, {change!r} {kind['unit']} from the first line to the last")
    print(f"PASS: {index}: {nstep} lines of {len(sfx)} grid(s), closed at {nstep * dt:g} s; the "
          f"{kind['what']} varies by up to {spread:.3g} {kind['unit']} over the cells and "
          f"{change:.3g} {kind['unit']} in time")


def check_replay(index, nstep, command, kind):
    here = Path(".").resolve()
    run(command + [f"{kind['grids_key']}={index.resolve()}"], here / "replay")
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


def check_restart(index, nstep, chk, command, kind):
    here = Path(".").resolve()
    grid_dir = index.parent
    ref = here / f"{grid_dir.name}_first_run"
    if ref.exists():
        shutil.rmtree(ref)
    shutil.copytree(grid_dir, ref)
    t_chk = None
    for line in (Path(chk) / "Level_0" / "FLUME" / "Header").read_text().splitlines():
        if line.startswith("time "):
            t_chk = float(line.split()[1])
    if t_chk is None:
        fail(f"{chk}/Level_0/FLUME/Header holds no time")
    close = f"{index.stem}_{kind['close']}.asc"
    nsfx = len(kind["suffixes"])
    removed = [g for t, grids in read_index(index, nsfx) if t >= t_chk and grids[0] != close
               for g in grids]
    if not removed:
        fail(f"{index} has no grid at or after {t_chk} s: the restart would rewrite nothing")
    for g in removed:
        (grid_dir / g).unlink()
    print(f"removed {len(removed)} grids from {t_chk} s on; the index is left whole")

    key = kind["file_key"] + r": \S+: "
    a = here / "abort_index"
    a.mkdir(exist_ok=True)
    if not (a / chk).exists():
        shutil.copytree(chk, a / chk)
    run(command, a, expect_abort=key + "cannot be opened")
    c = here / "abort_stale"
    c.mkdir(exist_ok=True)
    if not (c / chk).exists():
        shutil.copytree(chk, c / chk)
    if (c / grid_dir.name).exists():
        shutil.rmtree(c / grid_dir.name)
    shutil.copytree(ref, c / grid_dir.name)
    t_cut = t_chk / 2
    kept = [f"{t!r} {' '.join(grids)}\n" for t, grids in read_index(index, nsfx) if t < t_cut]
    (c / grid_dir.name / index.name).write_text(
        "".join(kept) + f"{t_cut!r} {' '.join([close] * nsfx)}\n")
    run(command, c, expect_abort=key + "does not hold what the run wrote up to the checkpoint")
    b = here / "abort_entries"
    b.mkdir(exist_ok=True)
    if (b / chk).exists():
        shutil.rmtree(b / chk)
    shutil.copytree(chk, b / chk)
    if (b / grid_dir.name).exists():
        shutil.rmtree(b / grid_dir.name)
    shutil.copytree(ref, b / grid_dir.name)
    h = b / chk / "Level_0" / "FLUME" / "Header"
    h.write_text("".join(s for s in h.read_text().splitlines(True)
                         if not s.startswith(kind["chk"])))
    run(command, b, expect_abort=r"flume\.restart: \S+: it was written without "
                                 + kind["file_key"])

    print(f"restart: {' '.join(command)}", flush=True)
    r = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    Path("restart.log").write_text(r.stdout)
    if r.returncode != 0:
        print(r.stdout[-3000:])
        fail(f"the restart exited with {r.returncode}")
    if not re.search(rf"restarted from {re.escape(chk)}/Level_0/FLUME at step", r.stdout):
        fail(f"the restart did not print 'restarted from {chk}/Level_0/FLUME'")
    names = sorted(p.name for p in ref.iterdir())
    if sorted(p.name for p in grid_dir.iterdir()) != names:
        fail(f"after the restart {grid_dir} holds other files than after the first run")
    match, mismatch, errors = filecmp.cmpfiles(ref, grid_dir, names, shallow=False)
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


def plt2d(step, level):
    """Header and {(i, j): (z_surf, surf_pres)} of level `level` of ERF's 2D
    plotfile plt2d<step>."""
    p = Path(f"plt2d{step:05d}")
    if not p.is_dir():
        fail(f"no 2D plotfile {p}")
    head = read_header(p / "Header")
    names = head["vars"]
    if "z_surf" not in names or "surf_pres" not in names:
        fail(f"{p} does not hold z_surf and surf_pres (it holds {names})")
    lev = p / f"Level_{level}"
    if not lev.is_dir():
        fail(f"{p} has no level {level}")
    _, fab = read_cell_h(lev / "Cell_H")
    cells, _ = read_cell_data(lev, fab)
    iz, ip = names.index("z_surf"), names.index("surf_pres")
    return head, {k: (v[iz], v[ip]) for k, v in cells.items()}


def check_pressure(index, steps, rho_a, g, level, substeps, wrap, rtol):
    """Line substeps n of the index from level `level` of ERF's 2D plotfile of
    step n, for each n in steps. The columns repeat across the edges of the
    region with wrap (a periodic region that spans the domain); otherwise
    the column at an edge holds beyond it."""
    lines = read_index(index, 1)
    first = None
    for n in steps:
        line = substeps * n
        if not 1 <= line < len(lines):
            fail(f"{index} has no line {line} for plt2d{n:05d}")
        _, cols = plt2d(n, level)
        ilo = min(i for i, _ in cols)
        jlo = min(j for _, j in cols)
        ni = 1 + max(i for i, _ in cols) - ilo
        nj = 1 + max(j for _, j in cols) - jlo
        if len(cols) != ni * nj:
            fail(f"plt2d{n:05d}: the columns of level {level} are not one rectangle")
        # The pressure at the datum, from the region's corner: at the ground
        # plus rho_a g times the height of the ground.
        p0 = {(i - ilo, j - jlo): ps + rho_a * g * zg for (i, j), (zg, ps) in cols.items()}
        zs = [zg for zg, _ in cols.values()]
        grid = lines[line - 1][1][0]
        _, rows = read_grid(index.parent / grid)
        nrows, ncols = len(rows), len(rows[0])
        if ncols % ni or nrows % nj or ncols // ni != nrows // nj:
            fail(f"{grid}: {ncols} x {nrows} cells do not refine {ni} x {nj} columns by one "
                 f"ratio")
        r = ncols // ni
        worst = 0.0
        want = {}

        def c(i, j):
            if wrap:
                return p0[(i % ni, j % nj)]
            return p0[(min(max(i, 0), ni - 1), min(max(j, 0), nj - 1))]
        for jr, row in enumerate(rows):
            jf = nrows - 1 - jr  # the top row first
            for i_f, got in enumerate(row):
                # The centre of flood cell i is (2 i + 1 - r) / (2 r) columns
                # from the centre of the region's first column.
                ax, ay = (2 * i_f + 1 - r) / (2 * r), (2 * jf + 1 - r) / (2 * r)
                i0, j0 = math.floor(ax), math.floor(ay)
                wx, wy = ax - i0, ay - j0
                v = ((1 - wx) * (1 - wy) * c(i0, j0) + wx * (1 - wy) * c(i0 + 1, j0)
                     + (1 - wx) * wy * c(i0, j0 + 1) + wx * wy * c(i0 + 1, j0 + 1))
                want[(i_f, jf)] = v
                worst = max(worst, abs(got - v) / v)
        if worst > rtol:
            fail(f"line {line} of {index}: the air pressure at the datum differs from ERF's "
                 f"surface pressure of plt2d{n:05d} brought to the datum by up to {worst!r} of "
                 f"itself (at most {rtol} expected)")
        spread = max(want.values()) - min(want.values())
        if spread < 10.0 or max(zs) - min(zs) < 10.0:
            fail(f"plt2d{n:05d}: the pressure at the datum varies by {spread!r} Pa and the ground "
                 f"by {max(zs) - min(zs)!r} m over the cells; at least 10 of each expected, so a "
                 f"wrong column or a wrong height cannot pass")
        if first is None:
            first = want
        print(f"PASS: line {line} of {index} is the surface pressure of level {level} of "
              f"plt2d{n:05d} brought to the datum and interpolated (ratio {r}, "
              f"{'wrapped' if wrap else 'held'} at the edges) to {worst:.2g} of itself; it varies "
              f"by {spread:.4g} Pa over the cells, the ground by {max(zs) - min(zs):.4g} m")
    change = max(abs(first[k] - want[k]) for k in want)
    if change < 1.0:
        fail(f"the pressure at the datum changes by only {change!r} Pa from step {steps[0]} to "
             f"step {steps[-1]}: the steps would not be told apart")
    print(f"PASS: the pressure at the datum changes by up to {change:.4g} Pa from step "
          f"{steps[0]} to step {steps[-1]}")


def pressure_options(opts, usage):
    """The options of the pressure mode: {--plt2d: [steps], --air-density,
    --gravity, --level, --substeps, --edges}."""
    got = {"--level": "0", "--substeps": "1", "--edges": "wrap", "--rtol": "1e-12"}
    k = 0
    while k < len(opts):
        key = opts[k]
        if key == "--plt2d":
            vals = []
            k += 1
            while k < len(opts) and not opts[k].startswith("--"):
                vals.append(int(opts[k]))
                k += 1
            got[key] = vals
        elif key in ("--air-density", "--gravity", "--level", "--substeps", "--edges",
                     "--rtol"):
            if k + 1 >= len(opts):
                fail(usage)
            got[key] = opts[k + 1]
            k += 2
        else:
            fail(usage)
    if "--plt2d" not in got or "--air-density" not in got or "--gravity" not in got:
        fail(usage)
    if got["--edges"] not in ("wrap", "hold") or len(got["--plt2d"]) < 2:
        fail(usage)
    return got


def replay(args, kind):
    if kind is WIND:
        usage = ("usage: check_erf_surge.py replay <index> <dt> <step> --replay <command...> "
                 "--restart <checkpoint> <command...>")
    else:
        usage = ("usage: check_erf_surge.py pressure <index> <dt> <step> --plt2d <steps...> "
                 "--air-density <kg/m3> --gravity <m/s2> [--level <l>] [--substeps <s>] "
                 "[--edges wrap|hold] [--rtol <r>] [--replay <command...> --restart <checkpoint> "
                 "<command...>]")
    has_replay = "--replay" in args
    if has_replay != ("--restart" in args) or (kind is WIND and not has_replay):
        fail(usage)
    i = args.index("--replay") if has_replay else len(args)
    j = args.index("--restart") if has_replay else len(args)
    if len(args) < 3 or (has_replay and not (i >= 3 and j > i + 1 and len(args) > j + 2)):
        fail(usage)
    index = Path(args[0])
    dt = float(args[1])
    nstep = int(args[2])
    opts = args[3:i]
    if not index.is_file():
        fail(f"the coupled run wrote no {index}")
    if not math.isfinite(dt) or dt <= 0 or nstep < 2 or nstep % 2:
        fail("<dt> must be > 0 and <step> even")
    check_index(index, dt, nstep, kind)
    if kind is PRESSURE:
        o = pressure_options(opts, usage)
        check_pressure(index, o["--plt2d"], float(o["--air-density"]), float(o["--gravity"]),
                       int(o["--level"]), int(o["--substeps"]), o["--edges"] == "wrap",
                       float(o["--rtol"]))
    elif opts:
        fail(usage)
    if has_replay:
        check_replay(index, nstep, args[i + 1:j], kind)
        check_restart(index, nstep, args[j + 1], args[j + 2:], kind)


def main():
    modes = {"closed": closed, "replay": lambda a: replay(a, WIND),
             "pressure": lambda a: replay(a, PRESSURE)}
    if len(sys.argv) < 2 or sys.argv[1] not in modes:
        fail("usage: check_erf_surge.py closed|replay|pressure ...")
    modes[sys.argv[1]](sys.argv[2:])


if __name__ == "__main__":
    main()
