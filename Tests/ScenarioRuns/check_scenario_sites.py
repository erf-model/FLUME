#!/usr/bin/env python3
"""Check run_scenarios.py --sites against the one-site runs it repeats.

    check_scenario_sites.py SITES ONE

SITES is the --out directory of run_scenarios.py write --sites on
site_scenarios.csv and sites.csv of the setup (prepare_scenario_runs.py),
after run and gather; ONE is that of the CTest scenario_runs_* on
scenarios.csv. Site A runs the design flood with the pump in service, as
pump_on of ONE; site B with the pump out from 3600 to 7200 s, given by the
site's file outage.inputs, as pump_out of ONE, where the table's key gives
it. So:

1. SITES/assets.csv has the columns site, scenario, group, tag_pump, asset,
   then those of ONE/assets.csv after asset; its rows are A/design and
   B/design, and every column from asset on equals the row of pump_on (A)
   and pump_out (B) of ONE, cell for cell, in the same order of assets.
2. SITES/balance.csv: every column of the log equals pump_on (A) and
   pump_out (B) of ONE.
3. The spreads are per site: one row per site and asset of spread_assets.csv
   (runs 1, flooded_runs, above_at_end_runs and first_above_* those of the
   one run), one row per site and column of spread_balance.csv (n 1, every
   statistic the value of the one run). The cells are compared as text: a
   spread over one run writes its value as assets.csv does.
4. The decks: B/design/scenario.inputs includes outage.inputs, A/design's
   does not, and both name the same deck in scenarios.json.
5. Each run of SITES closes its water balance to round-off at every line
   (Tests/check_balance.py).

The tables are read with the csv module, not with tools/flume_prep.
"""
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_balance  # noqa: E402


def read(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        return r.fieldnames, list(r)


def main():
    sites, one = Path(sys.argv[1]), Path(sys.argv[2])
    errors = []
    for site in ("A", "B"):
        ok, msg, _ = check_balance.check(sites / site / "design" / "water_balance.txt")
        if not ok:
            errors.append(f"{site}/design/water_balance.txt: {msg}")
        print(f"site {site}: balance: {msg}")
    head1, assets1 = read(one / "assets.csv")
    head, assets = read(sites / "assets.csv")
    after = head1[head1.index("asset"):]
    if head != ["site", "scenario", "group", "tag_pump", *after]:
        errors.append(f"assets.csv: columns {head}")
    for site, scen in (("A", "pump_on"), ("B", "pump_out")):
        got = [[r[c] for c in after] for r in assets if r["site"] == site]
        want = [[r[c] for c in after] for r in assets1 if r["scenario"] == scen]
        if not want or got != want:
            errors.append(f"assets.csv: site {site} is not {scen} of {one}: {got} / {want}")
        if {(r["scenario"], r["group"]) for r in assets if r["site"] == site} != \
                {("design", "design")}:
            errors.append(f"assets.csv: site {site}: not only design/design")
        print(f"site {site} = {scen}: {len(got)} assets")
    if {r["site"] for r in assets} != {"A", "B"}:
        errors.append(f"assets.csv: sites {sorted({r['site'] for r in assets})}")
    tags = {(r["site"], r["tag_pump"]) for r in assets}
    if tags != {("A", "on"), ("B", "out")}:
        errors.append(f"assets.csv: tag_pump {sorted(tags)}")

    bhead1, bal1 = read(one / "balance.csv")
    bhead, bal = read(sites / "balance.csv")
    cols = bhead1[bhead1.index("tag_pump") + 1:]
    for site, scen in (("A", "pump_on"), ("B", "pump_out")):
        got = [[r[c] for c in cols] for r in bal if r["site"] == site]
        want = [[r[c] for c in cols] for r in bal1 if r["scenario"] == scen]
        if not want or got != want:
            errors.append(f"balance.csv: site {site} is not {scen}: {got} / {want}")

    _, sp = read(sites / "spread_assets.csv")
    names = [r["asset"] for r in assets if r["site"] == "A"]
    if [(r["site"], r["asset"], r["runs"]) for r in sp] != \
            [(s, n, "1") for s in ("A", "B") for n in names]:
        errors.append("spread_assets.csv: not one row per site and asset with runs 1")
    for r in sp:
        a = next(x for x in assets if x["site"] == r["site"] and x["asset"] == r["asset"])
        flooded = a["flooded"] == "1"
        want = {"flooded_runs": a["flooded"],
                "above_at_end_runs": "1" if float(a["above_now"]) > 0 else "0",
                "first_above_min": a["first_above"] if flooded else "",
                "first_above_median": a["first_above"] if flooded else ""}
        for c in ("time_above", "max_over_level", "max_surface_elevation"):
            want.update({f"{c}_{k}": a[c] for k in ("min", "median", "mean", "max")})
        # one run: every statistic is the cell of that run, written the same way
        bad = [c for c, v in want.items() if r[c] != v]
        if bad:
            errors.append(f"spread_assets.csv: {r['site']} {r['asset']} {bad}")
    _, sb = read(sites / "spread_balance.csv")
    for r in sb:
        b = next(x for x in bal if x["site"] == r["site"])
        if r["n"] != "1" or any(r[k] != b[r["column"]] for k in ("min", "median", "mean", "max")):
            errors.append(f"spread_balance.csv: {r['site']} {r['column']}")
    if sorted({r["site"] for r in sb}) != ["A", "B"]:
        errors.append("spread_balance.csv: not per site")

    m = json.loads((sites / "scenarios.json").read_text())
    if [(s["site"], s["name"]) for s in m["scenarios"]] != [("A", "design"), ("B", "design")] \
            or len({s["deck"] for s in m["scenarios"]}) != 1:
        errors.append("scenarios.json: not A/design and B/design on one deck")
    inc = {s: "outage.inputs" in (sites / s / "design" / "scenario.inputs").read_text()
           for s in ("A", "B")}
    if inc != {"A": False, "B": True}:
        errors.append(f"scenario.inputs: outage.inputs included at {inc}")
    if errors:
        sys.exit("FAIL: " + "\n".join(errors))
    print("PASS")


if __name__ == "__main__":
    main()
