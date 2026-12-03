#!/usr/bin/env python3
"""Run FLUME over a table of scenarios and gather the results into one table.

usage: run_scenarios.py write --scenarios FILE --deck FILE --out DIR
                              [--set KEY=VALUE ...] [--include FILE ...]
                              [--pfds FILE] [--temporal FILE]
       run_scenarios.py run --out DIR --flume EXE [--np N] [--launcher CMD] [--again]
       run_scenarios.py gather --out DIR

write: one folder DIR/<name> per row of --scenarios (a CSV file; the
columns are in flume_prep/scenarios.py and tools/README.md), each with
scenario.inputs (the --include files and --set keys of every run, then the
row's storm, files and keys) and, for a row with a storm, the hyetograph
of tools/prepare_design_storm.py from --pfds. Also DIR/run_all.sh, the
same runs as a shell script, and DIR/scenarios.json, which run and gather
read.

run: runs the scenarios one after another in their folders, each as
`LAUNCHER EXE DECK FILE=scenario.inputs > run.out 2>&1`, where LAUNCHER is
--launcher (default `mpiexec -n {np}`) with {np} replaced by --np; --np 0
runs EXE without a launcher. A finished run records a hash of what it read
(the deck, scenario.inputs, the files it includes and the storm) in
run.hash. A scenario whose run.out holds FLUME's last line ('FLUME: N
step(s), time T s') and whose run.hash matches its inputs as they are now
is skipped, unless --again.

gather: reads asset_levels.txt, water_balance.txt and run.out of every
scenario and writes DIR/assets.csv (one row per scenario and asset),
DIR/balance.csv (one row per scenario, the last line of the log),
DIR/spread_assets.csv and DIR/spread_balance.csv (per group: n, min,
median, mean and max). A scenario that did not finish, or whose inputs
changed since it ran, stops it. See tools/README.md.
"""
import argparse
import contextlib
import copy
import io
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import scenarios as sc  # noqa: E402
from flume_prep.grid import PrepError  # noqa: E402

import prepare_design_storm  # noqa: E402


def parse(argv):
    p = argparse.ArgumentParser(prog="run_scenarios.py", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="mode", required=True)
    w = sub.add_parser("write")
    w.add_argument("--scenarios", type=Path, required=True)
    w.add_argument("--deck", type=Path, required=True)
    w.add_argument("--out", type=Path, required=True)
    w.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    w.add_argument("--include", action="append", default=[], type=Path, metavar="FILE")
    w.add_argument("--pfds", type=Path)
    w.add_argument("--temporal", type=Path)
    r = sub.add_parser("run")
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--flume", type=Path, required=True)
    r.add_argument("--np", type=int, default=1)
    r.add_argument("--launcher", default="mpiexec -n {np}")
    r.add_argument("--again", action="store_true")
    g = sub.add_parser("gather")
    g.add_argument("--out", type=Path, required=True)
    return p.parse_args(argv)


def _file(path, what):
    p = path.resolve()
    if not p.is_file():
        raise PrepError(f"{what} {path}: no such file")
    if '"' in str(p):
        raise PrepError(f"{what} {path}: a path with a double quote cannot go in a FLUME deck")
    return p


def _storm_args(row, a, folder):
    s = row["storm"]
    if a.pfds is None:
        raise PrepError(f"scenario {row['name']}: a storm needs --pfds")
    argv = ["--pfds", str(a.pfds.resolve()), "--ari", s["ari"], "--out", str(folder)]
    for k in ("duration", "pattern", "quartile", "percent", "step", "start"):
        if k in s:
            argv += [f"--{k}", s[k]]
    # the row's own temporal file always goes on (prepare_design_storm.py
    # refuses it with nrcs); --temporal only to the atlas14 rows
    if "temporal" in s:
        argv += ["--temporal", s["temporal"]]
    elif s.get("pattern") == "atlas14" and a.temporal is not None:
        argv += ["--temporal", str(a.temporal.resolve())]
    return argv


def write(a, log=print):
    deck = _file(a.deck, "--deck")
    table = _file(a.scenarios, "--scenarios")
    includes = [str(_file(p, "--include")) for p in a.include]
    common = sc.parse_set(a.set)
    rows = sc.read_table(table, table.parent)
    for row in rows:
        sc.check_overlap(common, row)
    out = a.out.resolve()
    if '"' in str(out):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME deck")
    # every storm is written once into a scratch directory before anything
    # is written under --out, so that a bad storm in any row stops first
    storms = {}
    with tempfile.TemporaryDirectory() as scratch:
        for row in rows:
            if not row["storm"]:
                continue
            argv = _storm_args(row, a, out / row["name"] / "storm")
            try:
                with contextlib.redirect_stderr(io.StringIO()) as err:
                    storms[row["name"]] = prepare_design_storm.parse(argv)
            except SystemExit:
                msg = err.getvalue().strip().splitlines()
                raise PrepError(f"scenario {row['name']}: storm: "
                                f"{msg[-1] if msg else 'options refused'}")
            trial = copy.copy(storms[row["name"]])
            trial.out = Path(scratch) / row["name"]
            try:
                prepare_design_storm.run(trial, log=lambda m: None)
            except PrepError as e:
                raise PrepError(f"scenario {row['name']}: storm: {e}")
    try:
        out.mkdir(parents=True, exist_ok=True)
        (out / sc.MANIFEST).unlink(missing_ok=True)
    except OSError as e:
        raise PrepError(f"--out {a.out}: cannot make the directory ({e})")
    manifest = {"deck": str(deck), "table": str(table), "scenarios": []}
    script = ["#!/bin/sh\n", "# Written by tools/run_scenarios.py write; run from anywhere.\n",
              "# FLUME: the executable. NP: ranks (0: without a launcher).\n",
              "# LAUNCHER: the MPI launcher with its options (default mpiexec -n $NP);\n",
              "# split at spaces, so none of its words can hold one.\n",
              ': "${NP:=1}" "${FLUME:=flume}"\n',
              "case $NP in ''|*[!0-9]*) echo \"NP=$NP: a whole number\"; exit 2;; esac\n",
              ': "${LAUNCHER:=mpiexec -n $NP}"\n',
              "# each run goes in its folder: make a relative FLUME absolute first\n",
              'case $FLUME in /*) ;; */*) FLUME="$(cd "$(dirname "$FLUME")" && pwd)/'
              '$(basename "$FLUME")" || exit 2;; esac\n',
              "status=0\n"]
    for row in rows:
        folder = out / row["name"]
        folder.mkdir(exist_ok=True)
        storm_inputs = None
        if row["storm"]:
            try:
                prepare_design_storm.run(storms[row["name"]], log=lambda m: None)
            except PrepError as e:
                raise PrepError(f"scenario {row['name']}: storm: {e}")
            storm_inputs = folder / "storm" / "rain.inputs"
        text = sc.inputs_text(includes, common, row, storm_inputs)
        (folder / "scenario.inputs").write_text(
            f"# Scenario {row['name']} (group {row['group']}) of {table.name}, written by "
            f"tools/run_scenarios.py\n" + text)
        (folder / sc.INPUTS_HASH).write_text(sc.inputs_hash(deck, folder) + "\n")
        manifest["scenarios"].append({"name": row["name"], "group": row["group"],
                                      "tags": row["tags"], "storm": row["storm"],
                                      "keys": row["keys"], "files": row["files"]})
        q = shlex.quote
        script.append(
            f"cd {q(str(folder))} && if [ \"$NP\" -gt 0 ]; then $LAUNCHER "
            f"\"$FLUME\" {q(str(deck))} FILE=scenario.inputs > run.out 2>&1; else \"$FLUME\" "
            f"{q(str(deck))} FILE=scenario.inputs > run.out 2>&1; fi && "
            f"cp {sc.INPUTS_HASH} {sc.RUN_HASH} || "
            f"{{ echo \"scenario {row['name']} failed\"; status=1; }}\n")
    script.append("exit $status\n")
    (out / "run_all.sh").write_text("".join(script))
    (out / "run_all.sh").chmod(0o755)
    sc.write_manifest(out, manifest)
    log(f"run_scenarios.py: {len(rows)} scenarios in {out}")
    return out


def run(a, log=print, runner=subprocess.run):
    out = a.out.resolve()
    m = sc.read_manifest(out)
    if a.np < 0:
        raise PrepError(f"--np {a.np}: 0 (without a launcher) or more")
    try:
        launcher = shlex.split(a.launcher)
    except ValueError as e:
        raise PrepError(f"--launcher {a.launcher!r}: cannot split it ({e})")
    if a.np > 0 and not any("{np}" in w for w in launcher):
        raise PrepError(f"--launcher {a.launcher!r}: give {{np}} where the number of ranks "
                        f"goes, as in 'mpiexec -n {{np}}'")
    exe = a.flume.resolve()
    if not exe.is_file():
        raise PrepError(f"--flume {a.flume}: no such file")
    failed = []
    for s in m["scenarios"]:
        folder = out / s["name"]
        if not a.again and sc.current(m["deck"], folder):
            log(f"run_scenarios.py: {s['name']}: finished before with these inputs, skipped")
            continue
        cmd = ([w.replace("{np}", str(a.np)) for w in launcher] if a.np > 0 else []) + \
            [str(exe), m["deck"], "FILE=scenario.inputs"]
        log(f"run_scenarios.py: {s['name']}: {' '.join(cmd)}")
        digest = sc.inputs_hash(m["deck"], folder)      # what this run reads
        (folder / sc.RUN_HASH).unlink(missing_ok=True)
        try:
            with open(folder / "run.out", "w") as f:
                r = runner(cmd, cwd=folder, stdout=f, stderr=subprocess.STDOUT)
        except OSError as e:
            raise PrepError(f"scenario {s['name']}: cannot start {cmd[0]} ({e}); see "
                            f"--launcher and --flume")
        if r.returncode != 0 or sc.finished(folder / "run.out") is None:
            failed.append(s["name"])
        else:
            (folder / sc.RUN_HASH).write_text(digest + "\n")
    if failed:
        raise PrepError(f"{len(failed)} scenario(s) failed: {', '.join(failed)} "
                        f"(see their run.out)")
    return out


# the columns of assets.csv after scenario, group, tags and asset
A_COLS = ("critical_elevation", "flooded", "above_now", "first_above", "last_above",
          "time_above", "times_above", "max_surface_elevation", "max_time",
          "max_over_level", "max_depth")


def gather(a, log=print):
    out = a.out.resolve()
    m = sc.read_manifest(out)
    tag_names = sorted({k for s in m["scenarios"] for k in s["tags"]})
    assets, balance, bal_cols, missing, stale = [], [], [], [], []
    for s in m["scenarios"]:
        folder = out / s["name"]
        if sc.finished(folder / "run.out") is None:
            missing.append(s["name"])
            continue
        if not sc.current(m["deck"], folder):
            stale.append(s["name"])
            continue
        base = {"scenario": s["name"], "group": s["group"], **s["tags"]}
        for row in sc.read_asset_levels(folder / "asset_levels.txt"):
            flooded = 1 if row["first_above"] >= 0 else 0
            assets.append({**base, "asset": row["name"], "flooded": flooded,
                           **{k: row[k] for k in A_COLS if k != "flooded"}})
        names, last = sc.read_balance(folder / "water_balance.txt")
        for c in names:
            if c not in bal_cols:
                bal_cols.append(c)
        balance.append({**base, **last})
    if missing:
        raise PrepError(f"--out {a.out}: {len(missing)} scenario(s) did not finish: "
                        f"{', '.join(missing)} (no line 'FLUME: N step(s), time T s' in "
                        f"run.out); run them first")
    if stale:
        raise PrepError(f"--out {a.out}: {len(stale)} scenario(s) changed since they ran, "
                        f"or ran without a record of their inputs (run.hash): "
                        f"{', '.join(stale)}; run them again")
    sc.write_csv(out / "assets.csv", ["scenario", "group", *tag_names, "asset", *A_COLS],
                 assets)
    sc.write_csv(out / "balance.csv", ["scenario", "group", *tag_names, *bal_cols], balance)
    groups = list(dict.fromkeys(s["group"] for s in m["scenarios"]))
    asset_names = list(dict.fromkeys(r["asset"] for r in assets))
    spread_a = []
    for g in groups:
        for name in asset_names:
            rs = [r for r in assets if r["group"] == g and r["asset"] == name]
            if not rs:
                continue
            row = {"group": g, "asset": name, "runs": len(rs),
                   "flooded_runs": sum(r["flooded"] for r in rs),
                   "above_at_end_runs": sum(r["above_now"] > 0 for r in rs)}
            for col in ("time_above", "max_over_level", "max_surface_elevation"):
                for k, v in sc.spread([r[col] for r in rs]).items():
                    if k != "n":
                        row[f"{col}_{k}"] = v
            first = sc.spread([r["first_above"] for r in rs if r["flooded"]])
            row["first_above_min"], row["first_above_median"] = first["min"], first["median"]
            spread_a.append(row)
    stats = ("min", "median", "mean", "max")
    head = ["group", "asset", "runs", "flooded_runs", "above_at_end_runs"]
    for col in ("time_above", "max_over_level", "max_surface_elevation"):
        head += [f"{col}_{k}" for k in stats]
    head += ["first_above_min", "first_above_median"]
    sc.write_csv(out / "spread_assets.csv", head, spread_a)
    spread_b = []
    for g in groups:
        rs = [r for r in balance if r["group"] == g]
        for col in bal_cols:
            if col in ("step",):
                continue
            vals = [r[col] for r in rs if isinstance(r.get(col), float)]
            spread_b.append({"group": g, "column": col, **sc.spread(vals)})
    sc.write_csv(out / "spread_balance.csv", ["group", "column", "n", *stats], spread_b)
    log(f"run_scenarios.py: {len(balance)} scenarios, {len(asset_names)} assets: "
        f"{out / 'assets.csv'}")
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        {"write": write, "run": run, "gather": gather}[a.mode](a)
    except PrepError as e:
        sys.exit(f"run_scenarios.py: {e}")


if __name__ == "__main__":
    main()
