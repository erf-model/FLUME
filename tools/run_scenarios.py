#!/usr/bin/env python3
"""Run FLUME over a table of scenarios and gather the results into one table.

usage: run_scenarios.py write --scenarios FILE (--deck FILE | --sites FILE) --out DIR
                              [--set KEY=VALUE ...] [--include FILE ...]
                              [--pfds FILE] [--temporal FILE]
       run_scenarios.py run --out DIR --flume EXE [--np N] [--launcher CMD] [--again]
       run_scenarios.py gather --out DIR

write: one folder DIR/<name> per row of --scenarios (a CSV file; the
columns are in flume_prep/scenarios.py and tools/README.md), each with
scenario.inputs (the --include files and --set keys of every run, then the
row's storm, files and keys) and, for a row with a storm, the hyetograph
of tools/prepare_design_storm.py from --pfds. Also DIR/run_all.sh, the
same runs as a shell script, DIR/run_array.sh, the same runs as a Slurm
job array (one run per task), and DIR/scenarios.json, which run and gather
read.

--sites FILE takes the place of --deck, --pfds and --temporal: a CSV file
with one row per site (name, deck, and optionally pfds, temporal, files
and tag_<word>). Every scenario runs at every site, in DIR/<site>/<name>,
with the site's deck and storms and the site's files included after the
--include files; a scenario with a site column runs at that site only.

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
median, mean and max). With sites, every table has a column site first
and the spreads are per site and group. A scenario that did not finish,
or whose inputs changed since it ran, stops it. See tools/README.md.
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
    w.add_argument("--deck", type=Path)
    w.add_argument("--sites", type=Path)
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


def label(s):
    """site/name of a scenario of the manifest, or its name without sites."""
    return f"{s['site']}/{s['name']}" if s.get("site") else s["name"]


def folder_of(out, s):
    return out / s["site"] / s["name"] if s.get("site") else out / s["name"]


def deck_of(m, s):
    return s.get("deck") or m["deck"]


# a relative FLUME with a / made absolute before each run goes in its folder; a
# folder that is not there stops the script (CDPATH could send cd elsewhere)
FLUME_ABS = ('case $FLUME in /*) ;; */*) d=$(CDPATH= cd -- "$(dirname -- "$FLUME")" '
             '&& pwd) || { echo "FLUME=$FLUME: no such folder"; exit 2; }; '
             'FLUME=$d/$(basename -- "$FLUME");; esac\n')


def _storm_args(row, job, folder):
    s = row["storm"]
    if job["pfds"] is None:
        raise PrepError(f"scenario {job['label']}: a storm needs "
                        f"{'a pfds file in the column pfds of --sites' if job['site'] else '--pfds'}")
    argv = ["--pfds", job["pfds"], "--ari", s["ari"], "--out", str(folder)]
    for k in ("duration", "pattern", "quartile", "percent", "step", "start"):
        if k in s:
            argv += [f"--{k}", s[k]]
    # the row's own temporal file always goes on (prepare_design_storm.py
    # refuses it with nrcs); the site's or --temporal only to the atlas14 rows
    if "temporal" in s:
        argv += ["--temporal", s["temporal"]]
    elif s.get("pattern") == "atlas14" and job["temporal"] is not None:
        argv += ["--temporal", job["temporal"]]
    elif s.get("pattern") == "atlas14" and job["site"]:
        raise PrepError(f"scenario {job['label']}: an atlas14 storm needs storm_temporal "
                        f"or a temporal file in the column temporal of --sites")
    return argv


def _jobs(a, rows):
    """(job, row) for every run: its site, deck, storm files, folder and tags."""
    if a.sites is None:
        if a.deck is None:
            raise PrepError("--deck FILE or --sites FILE is required")
        deck = str(_file(a.deck, "--deck"))
        pfds = None if a.pfds is None else str(a.pfds.resolve())
        temporal = None if a.temporal is None else str(a.temporal.resolve())
        out = []
        for row in rows:
            if row["site"]:
                raise PrepError(f"scenario {row['name']}: a site ({row['site']}) needs "
                                f"--sites")
            out.append(({"site": "", "label": row["name"], "deck": deck, "pfds": pfds,
                         "temporal": temporal, "files": [], "tags": dict(row["tags"])}, row))
        return out, None
    given = [o for o, v in (("--deck", a.deck), ("--pfds", a.pfds), ("--temporal", a.temporal))
             if v is not None]
    if given:
        raise PrepError(f"{', '.join(given)}: not with --sites (each site has its own in the "
                        f"sites table)")
    sites = sc.read_sites(_file(a.sites, "--sites"))
    known = {s["name"].lower() for s in sites}
    for row in rows:
        if row["site"] and row["site"].lower() not in known:
            raise PrepError(f"scenario {row['name']}: site {row['site']} is not in --sites "
                            f"{a.sites}")
    out = []
    for s in sites:
        for row in rows:
            if row["site"] and row["site"].lower() != s["name"].lower():
                continue
            both = sorted(set(s["tags"]) & set(row["tags"]))
            if both:
                raise PrepError(f"scenario {row['name']} at site {s['name']}: "
                                f"{', '.join(both)} given by the site and by the scenario")
            out.append(({"site": s["name"], "label": f"{s['name']}/{row['name']}",
                         "deck": s["deck"], "pfds": s["pfds"], "temporal": s["temporal"],
                         "files": s["files"], "tags": {**s["tags"], **row["tags"]}}, row))
    return out, sites


def write(a, log=print):
    table = _file(a.scenarios, "--scenarios")
    includes = [str(_file(p, "--include")) for p in a.include]
    common = sc.parse_set(a.set)
    rows = sc.read_table(table, table.parent)
    for row in rows:
        sc.check_overlap(common, row)
    jobs, sites = _jobs(a, rows)
    out = a.out.resolve()
    if '"' in str(out):
        raise PrepError(f"--out {a.out}: a path with a double quote cannot go in a FLUME deck")
    for job, row in jobs:
        job["folder"] = out / job["site"] / row["name"] if job["site"] else out / row["name"]
    # every storm is written once into a scratch directory before anything
    # is written under --out, so that a bad storm in any row stops first
    storms = {}
    with tempfile.TemporaryDirectory() as scratch:
        for i, (job, row) in enumerate(jobs):
            if not row["storm"]:
                continue
            argv = _storm_args(row, job, job["folder"] / "storm")
            try:
                with contextlib.redirect_stderr(io.StringIO()) as err:
                    storms[i] = prepare_design_storm.parse(argv)
            except SystemExit:
                msg = err.getvalue().strip().splitlines()
                raise PrepError(f"scenario {job['label']}: storm: "
                                f"{msg[-1] if msg else 'options refused'}")
            trial = copy.copy(storms[i])
            trial.out = Path(scratch) / str(i)
            try:
                prepare_design_storm.run(trial, log=lambda m: None)
            except PrepError as e:
                raise PrepError(f"scenario {job['label']}: storm: {e}")
    try:
        out.mkdir(parents=True, exist_ok=True)
        (out / sc.MANIFEST).unlink(missing_ok=True)
    except OSError as e:
        raise PrepError(f"--out {a.out}: cannot make the directory ({e})")
    if sites is None:
        manifest = {"deck": jobs[0][0]["deck"], "table": str(table), "scenarios": []}
    else:
        manifest = {"deck": None, "table": str(table), "sites_table": str(a.sites.resolve()),
                    "sites": sites, "scenarios": []}
    script = ["#!/bin/sh\n", "# Written by tools/run_scenarios.py write; run from anywhere.\n",
              "# FLUME: the executable. NP: ranks (0: without a launcher).\n",
              "# LAUNCHER: the MPI launcher with its options (default mpiexec -n $NP);\n",
              "# split at spaces, so none of its words can hold one.\n",
              ': "${NP:=1}" "${FLUME:=flume}"\n',
              "case $NP in ''|*[!0-9]*) echo \"NP=$NP: a whole number\"; exit 2;; esac\n",
              ': "${LAUNCHER:=mpiexec -n $NP}"\n',
              "# each run goes in its folder: make a relative FLUME absolute first\n",
              FLUME_ABS,
              "status=0\n"]
    q = shlex.quote
    tasks = []
    for i, (job, row) in enumerate(jobs):
        folder = job["folder"]
        folder.mkdir(parents=True, exist_ok=True)
        storm_inputs = None
        if row["storm"]:
            try:
                prepare_design_storm.run(storms[i], log=lambda m: None)
            except PrepError as e:
                raise PrepError(f"scenario {job['label']}: storm: {e}")
            storm_inputs = folder / "storm" / "rain.inputs"
        text = sc.inputs_text(includes, common, row, storm_inputs, job["files"])
        where = f" at site {job['site']}" if job["site"] else ""
        (folder / "scenario.inputs").write_text(
            f"# Scenario {row['name']}{where} (group {row['group']}) of {table.name}, written "
            f"by tools/run_scenarios.py\n" + text)
        (folder / sc.INPUTS_HASH).write_text(sc.inputs_hash(job["deck"], folder) + "\n")
        entry = {"name": row["name"], "group": row["group"], "tags": job["tags"],
                 "storm": row["storm"], "keys": row["keys"], "files": row["files"]}
        if job["site"]:
            entry = {"site": job["site"], **entry, "deck": job["deck"]}
        manifest["scenarios"].append(entry)
        deck = job["deck"]
        script.append(
            f"cd {q(str(folder))} && if [ \"$NP\" -gt 0 ]; then $LAUNCHER "
            f"\"$FLUME\" {q(deck)} FILE=scenario.inputs > run.out 2>&1; else \"$FLUME\" "
            f"{q(deck)} FILE=scenario.inputs > run.out 2>&1; fi && "
            f"cp {sc.INPUTS_HASH} {sc.RUN_HASH} || "
            f"{{ echo \"scenario {job['label']} failed\"; status=1; }}\n")
        tasks.append(f"{len(tasks) + 1}) dir={q(str(folder))}; deck={q(deck)}; "
                     f"name={q(job['label'])};;\n")
    script.append("exit $status\n")
    (out / "run_all.sh").write_text("".join(script))
    (out / "run_all.sh").chmod(0o755)
    n = len(tasks)
    array = ["#!/bin/sh\n",
             "# Written by tools/run_scenarios.py write: the runs of run_all.sh as a Slurm\n",
             f"# job array, one run per task, tasks 1 to {n}. Submit it with the options of\n",
             "# the cluster, for example\n",
             f"#   sbatch --array=1-{n} --nodes=1 --ntasks=NP --time=HH:MM:SS \\\n",
             "#          --account=ACCOUNT run_array.sh\n",
             "# FLUME: the executable (default flume; a path with a / is taken from the\n",
             "# folder sbatch ran in, a bare name from PATH). LAUNCHER: default srun,\n",
             "# which takes the ranks of the task; set it empty to run FLUME without one.\n",
             "# Split at spaces. Slurm refuses an array over its MaxArraySize (1001 by\n",
             "# default): submit it in parts, as --array=1-1000 then --array=1001-N.\n",
             ': "${FLUME:=flume}" "${LAUNCHER=srun}"\n',
             FLUME_ABS,
             'task=${SLURM_ARRAY_TASK_ID:?"submit it as a Slurm job array: sbatch '
             f'--array=1-{n}"}}\n',
             "case $task in\n", *tasks,
             f"*) echo \"SLURM_ARRAY_TASK_ID=$task: from 1 to {n}\"; exit 2;;\n",
             "esac\n",
             f"cd \"$dir\" && $LAUNCHER \"$FLUME\" \"$deck\" FILE=scenario.inputs > run.out 2>&1 "
             f"&& cp {sc.INPUTS_HASH} {sc.RUN_HASH} || "
             f"{{ echo \"scenario $name failed\"; exit 1; }}\n"]
    (out / "run_array.sh").write_text("".join(array))
    (out / "run_array.sh").chmod(0o755)
    sc.write_manifest(out, manifest)
    if sites is None:
        log(f"run_scenarios.py: {len(rows)} scenarios in {out}")
    else:
        log(f"run_scenarios.py: {len(jobs)} runs of {len(rows)} scenarios at {len(sites)} "
            f"sites in {out}")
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
        folder = folder_of(out, s)
        deck = deck_of(m, s)
        if not a.again and sc.current(deck, folder):
            log(f"run_scenarios.py: {label(s)}: finished before with these inputs, skipped")
            continue
        cmd = ([w.replace("{np}", str(a.np)) for w in launcher] if a.np > 0 else []) + \
            [str(exe), deck, "FILE=scenario.inputs"]
        log(f"run_scenarios.py: {label(s)}: {' '.join(cmd)}")
        digest = sc.inputs_hash(deck, folder)           # what this run reads
        (folder / sc.RUN_HASH).unlink(missing_ok=True)
        try:
            with open(folder / "run.out", "w") as f:
                r = runner(cmd, cwd=folder, stdout=f, stderr=subprocess.STDOUT)
        except OSError as e:
            raise PrepError(f"scenario {label(s)}: cannot start {cmd[0]} ({e}); see "
                            f"--launcher and --flume")
        if r.returncode != 0 or sc.finished(folder / "run.out") is None:
            failed.append(label(s))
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
    by_site = "sites" in m
    tag_names = sorted({k for s in m["scenarios"] for k in s["tags"]})
    assets, balance, bal_cols, missing, stale = [], [], [], [], []
    for s in m["scenarios"]:
        folder = folder_of(out, s)
        if sc.finished(folder / "run.out") is None:
            missing.append(label(s))
            continue
        if not sc.current(deck_of(m, s), folder):
            stale.append(label(s))
            continue
        base = {"scenario": s["name"], "group": s["group"], **s["tags"]}
        if by_site:
            base = {"site": s["site"], **base}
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
    lead = ["site"] if by_site else []
    sc.write_csv(out / "assets.csv",
                 [*lead, "scenario", "group", *tag_names, "asset", *A_COLS], assets)
    sc.write_csv(out / "balance.csv", [*lead, "scenario", "group", *tag_names, *bal_cols],
                 balance)
    # the spreads go per site (with sites) and group, in the order of the manifest
    keys = list(dict.fromkeys((s.get("site", ""), s["group"]) for s in m["scenarios"]))
    asset_names = list(dict.fromkeys(r["asset"] for r in assets))
    spread_a = []
    for site, g in keys:
        for name in asset_names:
            rs = [r for r in assets
                  if r["group"] == g and r["asset"] == name and r.get("site", "") == site]
            if not rs:
                continue
            row = {"site": site, "group": g, "asset": name, "runs": len(rs),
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
    head = [*lead, "group", "asset", "runs", "flooded_runs", "above_at_end_runs"]
    for col in ("time_above", "max_over_level", "max_surface_elevation"):
        head += [f"{col}_{k}" for k in stats]
    head += ["first_above_min", "first_above_median"]
    sc.write_csv(out / "spread_assets.csv", head, spread_a)
    spread_b = []
    for site, g in keys:
        rs = [r for r in balance if r["group"] == g and r.get("site", "") == site]
        for col in bal_cols:
            if col in ("step",):
                continue
            vals = [r[col] for r in rs if isinstance(r.get(col), float)]
            spread_b.append({"site": site, "group": g, "column": col, **sc.spread(vals)})
    sc.write_csv(out / "spread_balance.csv", [*lead, "group", "column", "n", *stats], spread_b)
    where = f" runs at {len(m['sites'])} sites" if by_site else " scenarios"
    log(f"run_scenarios.py: {len(balance)}{where}, {len(asset_names)} assets: "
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
