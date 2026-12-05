#!/usr/bin/env python3
"""Check the tables of tools/run_scenarios.py on the four runs of scenarios.csv.

    check_scenario_runs.py OUT [--single]

OUT is the --out directory of run_scenarios.py, after write, run and
gather. The checks read the files FLUME wrote with their own parser, not
with tools/flume_prep/scenarios.py:

1. The scenarios are pump_on, pump_out (group design), under_crest and
   overtopped (group river), in that order, each finished at 10800 s.
2. assets.csv: one row per scenario and asset of asset_levels.txt, in the
   file's order, with the file's values; flooded is 1 exactly when
   first_above >= 0. Every asset is flooded in overtopped (the river over
   the wall) and none in the other three runs, so both values are read.
3. balance.csv: one row per scenario, the last line of its
   water_balance.txt.
4. spread_assets.csv and spread_balance.csv: one row per group and asset
   (per group and column of the log), no more; runs, flooded_runs,
   above_at_end_runs and n; min, median, mean and max of time_above,
   max_over_level, max_surface_elevation and each column of the log; the
   min and median of first_above over the flooded runs only (group river
   has one flooded run and one dry run; group design none, so empty).
5. The rain column of each run is the 25-year 1-hour depth of Rock
   Valley, IA (2.53 in = 64.262 mm) over the 300 x 200 m domain,
   3855.72 m3, within a relative 1e-9 of it (1e-5 with --single, for a
   build in single precision).
6. The pump outage: in pump_out the pumped column does not move from 3610
   to 7200 s, and grows again after 7200 s; in pump_on it grows from 3610
   to 7200 s; pump_out pumps less in all, and its sump stands at least as
   high.
7. Each run closes its water balance to round-off at every line
   (Tests/check_balance.py), as run_case.py asks of the runs it starts.
"""
import argparse
import csv
import re
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_balance  # noqa: E402

RAIN_M3 = 2.53 * 25.4e-3 * 300.0 * 200.0   # 3855.72 m3
OUTAGE = (3600.0, 7200.0)
GROUP = {"pump_on": "design", "pump_out": "design", "under_crest": "river",
         "overtopped": "river"}
FLOODED = {"overtopped"}
ASSET_COLS = ("critical_elevation", "above_now", "first_above", "last_above", "time_above",
              "times_above", "max_surface_elevation", "max_time", "max_over_level",
              "max_depth")
STATS = ("min", "median", "mean", "max")


def fail(msg):
    sys.exit(f"FAIL: {msg}")


def table(path):
    """Columns and rows of a FLUME text file: the last '#' line before the values."""
    names, rows = None, []
    for ln in Path(path).read_text().splitlines():
        if ln.startswith("#"):
            if not rows:
                names = ln[1:].split()
        elif ln.strip():
            rows.append(ln.split())
    if names is None or not rows:
        fail(f"{path}: no column line or no values")
    return names, rows


def csv_rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def same(a, b, what):
    if b is None:
        if a != "":
            fail(f"{what}: {a} in the table, empty expected")
    elif a == "" or float(a) != float(b):
        fail(f"{what}: {a} in the table, {b} in the files")


def stats(v):
    return dict(zip(STATS, (min(v), statistics.median(v), statistics.fmean(v), max(v))))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("out", type=Path)
    p.add_argument("--single", action="store_true")
    opt = p.parse_args()
    out = opt.out
    m = json.loads((out / "scenarios.json").read_text())
    names = [s["name"] for s in m["scenarios"]]
    if names != list(GROUP):
        fail(f"scenarios {names}, not {list(GROUP)}")
    for n in names:
        if not re.search(r"^FLUME: \d+ step\(s\), time 10800 s$",
                         (out / n / "run.out").read_text(), re.M):
            fail(f"{n}: no line 'FLUME: N step(s), time 10800 s' in run.out")

    # 7. the water balance of each run
    for n in names:
        ok, msg, _ = check_balance.check(out / n / "water_balance.txt")
        if not ok:
            fail(f"{n}/water_balance.txt: {msg}")
        print(f"{n}: balance: {msg}")

    # 2. assets.csv
    rows = csv_rows(out / "assets.csv")
    per_run, k = {}, 0
    for n in names:
        cols, vals = table(out / n / "asset_levels.txt")
        per_run[n] = [dict(zip(cols, v)) for v in vals]
        for a in per_run[n]:
            if k >= len(rows):
                fail("assets.csv: fewer rows than asset_levels.txt")
            r = rows[k]
            k += 1
            if (r["scenario"], r["asset"], r["group"], r["tag_pump"]) != \
                    (n, a["name"], GROUP[n], "out" if n == "pump_out" else "on"):
                fail(f"assets.csv row {k}: {r['scenario']} {r['asset']} {r['group']} "
                     f"{r['tag_pump']}, file {n} {a['name']}")
            for c in ASSET_COLS:
                same(r[c], a[c], f"assets.csv {n} {a['name']} {c}")
            if r["flooded"] != ("1" if float(a["first_above"]) >= 0 else "0"):
                fail(f"assets.csv {n} {a['name']}: flooded {r['flooded']}, first_above "
                     f"{a['first_above']}")
            if r["flooded"] != ("1" if n in FLOODED else "0"):
                fail(f"{n} {a['name']}: flooded {r['flooded']}; the case floods every asset "
                     f"in {', '.join(FLOODED)} and none in the other runs")
    if k != len(rows):
        fail(f"assets.csv: {len(rows)} rows, {k} in the files")
    print(f"assets.csv: {k} rows = asset_levels.txt of {', '.join(names)}")

    # 3. balance.csv
    bal = csv_rows(out / "balance.csv")
    if [r["scenario"] for r in bal] != names:
        fail(f"balance.csv: scenarios {[r['scenario'] for r in bal]}, not {names}")
    logs = {}
    for n, r in zip(names, bal):
        cols, vals = table(out / n / "water_balance.txt")
        logs[n] = {c: [float(v[i]) for v in vals] for i, c in enumerate(cols)}
        for i, c in enumerate(cols):
            same(r[c], vals[-1][i], f"balance.csv {n} {c}")
    print("balance.csv: the last line of each water_balance.txt")

    # 4. the spreads
    sa_all = csv_rows(out / "spread_assets.csv")
    sb_all = csv_rows(out / "spread_balance.csv")
    groups = list(dict.fromkeys(GROUP.values()))
    assets = [a["name"] for a in per_run[names[0]]]
    if [(r["group"], r["asset"]) for r in sa_all] != [(g, a) for g in groups for a in assets]:
        fail("spread_assets.csv: not one row per group and asset")
    n_bal = 0
    for g in groups:
        runs = [n for n in names if GROUP[n] == g]
        for name in assets:
            r = next(x for x in sa_all if x["group"] == g and x["asset"] == name)
            mine = [next(x for x in per_run[n] if x["name"] == name) for n in runs]
            first = [float(x["first_above"]) for x in mine if float(x["first_above"]) >= 0]
            counts = (len(runs), len(first), sum(float(x["above_now"]) > 0 for x in mine))
            got = (int(r["runs"]), int(r["flooded_runs"]), int(r["above_at_end_runs"]))
            if got != counts:
                fail(f"spread_assets.csv {g} {name}: runs, flooded_runs, above_at_end_runs "
                     f"{got}; the files give {counts}")
            for c in ("time_above", "max_over_level", "max_surface_elevation"):
                for stat, want in stats([float(x[c]) for x in mine]).items():
                    same(r[f"{c}_{stat}"], want, f"spread_assets.csv {g} {name} {c}_{stat}")
            same(r["first_above_min"], min(first) if first else None,
                 f"spread_assets.csv {g} {name} first_above_min")
            same(r["first_above_median"], statistics.median(first) if first else None,
                 f"spread_assets.csv {g} {name} first_above_median")
        cols = [c for c in logs[runs[0]] if c != "step"]
        if [r["column"] for r in sb_all if r["group"] == g] != cols:
            fail(f"spread_balance.csv {g}: not one row per column of the log")
        n_bal += len(cols)
        for c in cols:
            r = next(x for x in sb_all if x["group"] == g and x["column"] == c)
            if r["n"] != str(len(runs)):
                fail(f"spread_balance.csv {g} {c}: n {r['n']}")
            for stat, want in stats([logs[n][c][-1] for n in runs]).items():
                same(r[stat], want, f"spread_balance.csv {g} {c} {stat}")
    if len(sb_all) != n_bal:
        fail(f"spread_balance.csv: {len(sb_all)} rows, {n_bal} expected")
    print("spread_assets.csv, spread_balance.csv: every cell worked out again from the files")

    # 5. the rain of the design storm
    tol = (1e-5 if opt.single else 1e-9) * RAIN_M3
    for n in names:
        rain = logs[n]["rain"][-1]
        if abs(rain - RAIN_M3) > tol:
            fail(f"{n}: rain {rain!r} m3, the storm holds {RAIN_M3!r} m3 (tol {tol:.3g})")
        print(f"{n}: rain {rain:.10g} m3 = 64.262 mm x 60000 m2 to {abs(rain - RAIN_M3):.2g}")

    # 6. the pump outage
    def pumped_in(n, t0, t1):
        t, p = logs[n]["time"], logs[n]["pumped_sump"]
        return [pi for ti, pi in zip(t, p) if t0 <= ti <= t1]
    off = pumped_in("pump_out", OUTAGE[0] + 10.0, OUTAGE[1])
    on = pumped_in("pump_on", OUTAGE[0] + 10.0, OUTAGE[1])
    after = pumped_in("pump_out", OUTAGE[1], 1e30)
    if len(off) < 2 or max(off) != min(off):
        fail(f"pump_out: pumped moves during the outage ({min(off)} to {max(off)} m3)")
    if not on or max(on) - min(on) <= 1.0:
        fail(f"pump_on: pumped {min(on)} to {max(on)} m3 over the outage span: the pump "
             f"must run there for the outage to be tested")
    if not after or max(after) - min(after) <= 1.0:
        fail("pump_out: the pump does not run again after the outage")
    p_on, p_off = logs["pump_on"]["pumped_sump"][-1], logs["pump_out"]["pumped_sump"][-1]
    if not p_off < p_on:
        fail(f"pump_out pumped {p_off} m3, not less than pump_on {p_on} m3")
    print(f"pump: {max(on) - min(on):.4g} m3 pumped over the outage span with the pump in "
          f"service, 0 out of service and {max(after) - min(after):.4g} after it; "
          f"{p_on:.4g} against {p_off:.4g} m3 in all")
    sump = {}
    for n in ("pump_on", "pump_out"):
        cols, vals = table(out / n / "gauge_sump.txt")
        sump[n] = max(float(v[cols.index("surface_elevation")]) for v in vals)
    if sump["pump_out"] < sump["pump_on"]:
        fail(f"sump peak {sump['pump_out']} m with the outage, {sump['pump_on']} m without")
    print(f"sump peak: {sump['pump_on']:.4f} m in service, {sump['pump_out']:.4f} m with the "
          f"outage")
    print("PASS")


if __name__ == "__main__":
    main()
