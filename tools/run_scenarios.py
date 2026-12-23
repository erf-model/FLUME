#!/usr/bin/env python3
"""Run FLUME over a table of scenarios and gather the results into one table.

usage: run_scenarios.py write --scenarios FILE (--deck FILE | --sites FILE) --out DIR
                              [--set KEY=VALUE ...] [--include FILE ...]
                              [--pfds FILE] [--temporal FILE]
       run_scenarios.py run --out DIR --flume EXE [--np N] [--launcher CMD] [--again]
       run_scenarios.py gather --out DIR [--time-above S]
       run_scenarios.py exceedance --out DIR --depth H [H ...]
                                   (--crs EPSG:26915 | --rasters rasters.txt)
                                   [--plot-file PREFIX]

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
A column weight of --scenarios (a finite number above 0 in every row;
without it every run weighs 1) is kept in scenarios.json for the
exceedance fractions below. It is not an input of FLUME: a new write with
other weights does not make a finished run run again.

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
or whose inputs changed since it ran, stops it. It also writes
DIR/exceedance_assets.csv: per group and asset, the runs, the sum of
their weights, the runs in which the asset was above its critical level
and their weighted share sum(w e) / sum(w) (k / N with equal weights);
with --time-above S (s, 0 or more) also the runs whose time_above (the
total over all spells, not the longest spell) is longer than S and their
weighted share. The weights of a group must sum to a finite number.

exceedance: for each group, reads max_depth of the last plotfile of every
run (PREFIX + the last step, PREFIX the run's flume.plot_file, default
plt; a run with flume.flood_maps = 1) and writes, for each --depth H (m,
above 0), DIR/exceedance/<group>/depth_above_<H>m.tif: per cell, the
weighted share of the runs whose largest depth was above H, a GeoTIFF on
the run's grid, float32, north up, and exceedance.txt beside it. With
sites the folder is DIR/exceedance/<site>/<group>/ and --rasters is
refused (one grid per site). Every run of a group must be on one grid
and end at one time; two groups whose names differ only in case stop it;
PREFIX may not be an absolute path or hold '..'. The maps of groups no
longer in the table are removed. A scenario that did not finish, or
whose inputs changed, stops it, as in gather. The shares are shares of the runs, not calibrated probabilities.
See tools/README.md.
"""
import argparse
import contextlib
import copy
import datetime as dt
import io
import math
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from flume_prep import exceedance as ex  # noqa: E402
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
    g.add_argument("--time-above", type=float, metavar="S")
    e = sub.add_parser("exceedance")
    e.add_argument("--out", type=Path, required=True)
    e.add_argument("--depth", type=float, nargs="+", required=True, metavar="H")
    e.add_argument("--crs")
    e.add_argument("--rasters", type=Path)
    e.add_argument("--plot-file", default="plt", metavar="PREFIX")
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
    for k in ("duration", "pattern", "quartile", "percent", "step", "start",
              "areal_reduction"):
        if k in s:
            argv += [f"--{k.replace('_', '-')}", s[k]]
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
        if row["weight"] is not None:
            entry["weight"] = row["weight"]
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


def weight_of(s, out):
    """The weight of a scenario of the manifest (1 without a column weight)."""
    w = s.get("weight", 1.0)
    if isinstance(w, bool) or not isinstance(w, (int, float)) or not math.isfinite(w) or w <= 0:
        raise PrepError(f"--out {out}: {sc.MANIFEST}: scenario {label(s)}: weight {w!r}: a "
                        f"finite number above 0; write the scenarios again")
    return float(w)


def _stop_unready(a, missing, stale):
    if missing:
        raise PrepError(f"--out {a.out}: {len(missing)} scenario(s) did not finish: "
                        f"{', '.join(missing)} (no line 'FLUME: N step(s), time T s' in "
                        f"run.out); run them first")
    if stale:
        raise PrepError(f"--out {a.out}: {len(stale)} scenario(s) changed since they ran, "
                        f"or ran without a record of their inputs (run.hash): "
                        f"{', '.join(stale)}; run them again")


def _weight_sums(m, a):
    """Stops on a group whose weights do not sum to a finite number."""
    groups = {}
    for s in m["scenarios"]:
        groups.setdefault((s.get("site", ""), s["group"]), []).append(weight_of(s, a.out))
    for (site, g), ws in groups.items():
        ex.weight_sum(ws, f"group {g}{' at site ' + site if site else ''} "
                          f"(--out {a.out}, {sc.MANIFEST})")


def gather(a, log=print):
    out = a.out.resolve()
    m = sc.read_manifest(out)
    by_site = "sites" in m
    _weight_sums(m, a)
    if a.time_above is not None and (not math.isfinite(a.time_above) or a.time_above < 0.0):
        raise PrepError(f"--time-above {a.time_above!r}: s, finite and 0 or more")
    tag_names = sorted({k for s in m["scenarios"] for k in s["tags"]})
    assets, balance, bal_cols, missing, stale, weights = [], [], [], [], [], []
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
        weight = weight_of(s, a.out)
        for row in sc.read_asset_levels(folder / "asset_levels.txt"):
            flooded = 1 if row["first_above"] >= 0 else 0
            assets.append({**base, "asset": row["name"], "flooded": flooded,
                           **{k: row[k] for k in A_COLS if k != "flooded"}})
            weights.append(weight)       # of the row of assets beside it
        names, last = sc.read_balance(folder / "water_balance.txt")
        for c in names:
            if c not in bal_cols:
                bal_cols.append(c)
        balance.append({**base, **last})
    _stop_unready(a, missing, stale)
    lead = ["site"] if by_site else []
    sc.write_csv(out / "assets.csv",
                 [*lead, "scenario", "group", *tag_names, "asset", *A_COLS], assets)
    sc.write_csv(out / "balance.csv", [*lead, "scenario", "group", *tag_names, *bal_cols],
                 balance)
    # the spreads go per site (with sites) and group, in the order of the manifest
    keys = list(dict.fromkeys((s.get("site", ""), s["group"]) for s in m["scenarios"]))
    asset_names = list(dict.fromkeys(r["asset"] for r in assets))
    spread_a, exceed = [], []
    for site, g in keys:
        for name in asset_names:
            pick = [k for k, r in enumerate(assets)
                    if r["group"] == g and r["asset"] == name and r.get("site", "") == site]
            rs = [assets[k] for k in pick]
            if not rs:
                continue
            ws = [weights[k] for k in pick]
            over = [r["flooded"] == 1 for r in rs]
            erow = {"site": site, "group": g, "asset": name, "runs": len(rs),
                    "weight_sum": sum(ws), "exceeded_runs": sum(over),
                    "exceeded_fraction": ex.fraction(ws, over)}
            if a.time_above is not None:
                longer = [r["time_above"] > a.time_above for r in rs]
                erow.update(time_above_s=a.time_above, longer_runs=sum(longer),
                            longer_fraction=ex.fraction(ws, longer))
            exceed.append(erow)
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
    sc.write_csv(out / "exceedance_assets.csv",
                 [*lead, "group", "asset", "runs", "weight_sum", "exceeded_runs",
                  "exceeded_fraction",
                  *(["time_above_s", "longer_runs", "longer_fraction"]
                    if a.time_above is not None else [])], exceed)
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


def exceedance(a, log=print):
    """Per group, the weighted share of the runs whose largest depth is
    above each --depth, per cell, as GeoTIFF files."""
    import numpy as np
    from flume_prep import flood_maps as fm
    from flume_prep import plotfile
    from flume_prep.grid import check_metric_crs
    out = a.out.resolve()
    depths = ex.check_depths(a.depth)
    if (a.crs is None) == (a.rasters is None):
        raise PrepError("give exactly one of --crs and --rasters (a plotfile carries no "
                        "coordinate system)")
    ex.check_plot_file(a.plot_file)
    m = sc.read_manifest(out)
    by_site = "sites" in m
    if by_site and a.rasters is not None:
        raise PrepError(f"--rasters {a.rasters}: not with sites (each site has its own "
                        f"grid); give --crs")
    _weight_sums(m, a)
    # the maps go in --out/exceedance/[<site>/]<group>/: no run may own that folder,
    # and two groups of a site may not share one where names differ only in case
    spelt = {}
    for s in m["scenarios"]:
        was = spelt.setdefault((s.get("site", ""), s["group"].lower()), s["group"])
        if was != s["group"]:
            raise PrepError(f"--out {a.out}: groups {was} and {s['group']}"
                            f"{' at site ' + s['site'] if by_site else ''} differ only in "
                            f"case: their maps would share one folder on macOS and "
                            f"Windows; rename one")
        top = s["site"] if by_site else s["name"]
        if top.lower() == ex.FOLDER:
            raise PrepError(f"--out {a.out}: a {'site' if by_site else 'scenario'} is named "
                            f"{top}: {out / ex.FOLDER} is where the maps go")
        if not sc.NAME.match(s["group"]):
            raise PrepError(f"--out {a.out}: scenario {label(s)}: group {s['group']!r}: the "
                            f"maps of a group go in a folder of its name: letters, digits, _ "
                            f"and - only")
    missing, stale, runs = [], [], {}
    for s in m["scenarios"]:
        folder = folder_of(out, s)
        done = sc.finished(folder / "run.out")
        if done is None:
            missing.append(label(s))
        elif not sc.current(deck_of(m, s), folder):
            stale.append(label(s))
        else:
            runs.setdefault((s.get("site", ""), s["group"]), []).append(
                (s, folder / f"{a.plot_file}{done[0]:05d}"))
    _stop_unready(a, missing, stale)
    ref = fm.read_rasters_record(a.rasters)[0] if a.rasters is not None else None
    crs = ref.crs if ref is not None else a.crs
    check_metric_crs(crs, "--crs" if ref is None else f"--rasters {a.rasters}: crs")
    written, folders = 0, set()
    for (site, g), members in runs.items():
        grid, first, lines = None, None, []
        weights = [weight_of(s, a.out) for s, _ in members]
        fractions = ex.CellFractions(weights, depths)
        for s, plt in members:
            if not (plt / "Header").is_file():
                raise PrepError(f"scenario {label(s)}: no plotfile {plt} of its last step "
                                f"(--plot-file {a.plot_file}: give the run's "
                                f"flume.plot_file)")
            head, f = plotfile.read(plt, only=["max_depth"])
            if "max_depth" not in f:
                raise PrepError(f"{plt}: no max_depth (run with flume.flood_maps = 1)")
            d = f["max_depth"]
            if not np.isfinite(d).all():
                j, i = np.argwhere(~np.isfinite(d))[0]
                raise PrepError(f"{plt}: max_depth is not finite in cell ({i}, {j})")
            this = fm.plotfile_grid(plt, head, crs)
            if grid is None:
                grid, first = this, label(s)
                if ref is not None and not fm.same_grid(grid, fm.MapGrid.of(ref),
                                                        head["real_size"]):
                    raise PrepError(f"{plt}: {grid.nx} x {grid.ny} cells of {grid.dx!r} by "
                                    f"{grid.dy!r} m from ({grid.x0!r}, {grid.y0!r}), not the "
                                    f"grid of --rasters {a.rasters}")
            elif this != grid:
                raise PrepError(f"group {g}{' at site ' + site if site else ''}: scenario "
                                f"{label(s)} is on {this.nx} x {this.ny} cells from "
                                f"({this.x0!r}, {this.y0!r}) to ({this.x1!r}, {this.y1!r}), "
                                f"scenario {first} on {grid.nx} x {grid.ny} cells from "
                                f"({grid.x0!r}, {grid.y0!r}) to ({grid.x1!r}, {grid.y1!r}): "
                                f"the runs of a group must be on one grid")
            if lines and abs(head["time"] - lines[0][2]) > 1e-6 * max(abs(head["time"]),
                                                                      abs(lines[0][2])):
                raise PrepError(f"group {g}{' at site ' + site if site else ''}: scenario "
                                f"{label(s)} ended at {head['time']!r} s ({plt.name}), "
                                f"scenario {lines[0][0]} at {lines[0][2]!r} s: the largest "
                                f"depths of runs of different lengths are not compared; "
                                f"give the runs of a group one flume.stop_time")
            fractions.add(d, single=head["real_size"] == 4)
            lines.append((label(s), plt.relative_to(out).as_posix(), head["time"]))
        total = ex.weight_sum(weights, f"group {g}")
        rec = [f"date {dt.date.today().isoformat()}", f"out {out}",
               *([f"site {site}"] if site else []), f"group {g}", f"crs {grid.crs}",
               f"x0 {grid.x0!r}", f"y0 {grid.y0!r}", f"x1 {grid.x1!r}", f"y1 {grid.y1!r}",
               f"nx {grid.nx}", f"ny {grid.ny}", f"dx {grid.dx!r}", f"dy {grid.dy!r}",
               f"nodata {ex.NODATA!r}", f"runs {len(members)}", f"weight_sum {total!r}",
               f"effective_runs {ex.effective_number(weights)!r}",
               "# run weight share plotfile time_s"]
        rec += [f"run {name} {w!r} {w / total!r} {plt} {t!r}"
                for (name, plt, t), w in zip(lines, weights)]
        rec.append("# map depth_m cells_above_0 cells_at_1 largest_fraction")
        tag = {"group": g, "runs": str(len(members)), "weight_sum": repr(total),
               "written_by": "tools/run_scenarios.py exceedance",
               "value": "weighted share of the runs with max_depth above depth_m",
               **({"site": site} if site else {})}
        maps, tags = {}, {}
        for h, fr in zip(depths, fractions.result()):
            stem = f"depth_above_{ex.depth_label(h)}m"
            maps[stem] = fr = fr.astype(np.float32)     # as written: the record counts these
            tags[stem] = {**tag, "depth_m": repr(h), "map": stem}
            rec.append(f"map {stem}.tif {h!r} {int((fr > 0.0).sum())} "
                       f"{int((fr == 1.0).sum())} {float(fr.max())!r}")
        folder = out / ex.FOLDER / site / g if site else out / ex.FOLDER / g
        ex.write_maps(folder, grid, maps, tags, "\n".join(rec) + "\n")
        written += len(maps)
        folders.add(folder)
    # the maps of groups (or sites) that are no longer in the table do not stay
    ex.remove_old(out / ex.FOLDER, folders)
    log(f"run_scenarios.py: {written} maps of {len(runs)} group(s): {out / ex.FOLDER}")
    return out


def main(argv=None):
    a = parse(sys.argv[1:] if argv is None else argv)
    try:
        {"write": write, "run": run, "gather": gather, "exceedance": exceedance}[a.mode](a)
    except PrepError as e:
        sys.exit(f"run_scenarios.py: {e}")


if __name__ == "__main__":
    main()
