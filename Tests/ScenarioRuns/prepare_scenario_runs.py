#!/usr/bin/env python3
"""Write the setup of the scenario runs: the substation of Tests/Substation.

    prepare_scenario_runs.py --out DIR

DIR gets the files of Tests/Substation/prepare_substation.py (bed,
buildings, river levels, wall, pump, outfall), and:

- assets.inputs: flume.gauges.<asset>.critical_elevation for each asset,
  the top of its pad or the door sill plus 0.01 m (FLOOD_MARGIN of
  Tests/Substation/check_substation.py), so that the film of rain on a
  pad does not count as a flood;
- stage_<peak>.txt and river_<peak>.inputs for each river peak of PEAKS,
  the river level of prepare_substation.py with that peak; the .inputs
  file sets flume.bc.river.file;
- scenarios.csv and sweep.csv, the tables of this folder, next to the
  river files that their files column names;
- sites.csv, site_scenarios.csv and outage.inputs for run_scenarios.py
  --sites: two sites on the substation deck and the Rock Valley depths,
  site B with the sump pump out of service from 3600 to 7200 s
  (outage.inputs), and one scenario, the design flood (river peak 1.7 m)
  with the 25-year 1-hour storm from 3600 s. Site A is then the scenario
  pump_on of scenarios.csv and site B pump_out, so their results must be
  the same.

Then tools/run_scenarios.py write takes DIR/scenarios.csv (README.md, How
to run).
"""
import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in the source tree
HERE = Path(__file__).resolve().parent
SUBSTATION = HERE.parent / "Substation"
sys.path.insert(0, str(SUBSTATION))
import prepare_substation as site  # noqa: E402

FLOOD_MARGIN = 0.01                 # m, as check_substation.py
PEAKS = (1.7, 2.2, 2.4, 2.6)        # m; the wall crest is 2.3 m
TABLES = ("scenarios.csv", "sweep.csv")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    out = a.out.resolve()
    if '"' in str(out):
        sys.exit(f"--out {a.out}: a path with a double quote cannot go in a FLUME deck")
    subprocess.run([sys.executable, str(SUBSTATION / "prepare_substation.py"), "--out",
                    str(out)], check=True)
    lines = ["# written by prepare_scenario_runs.py: critical levels, top of the pad or "
             f"sill + {FLOOD_MARGIN:g} m\n"]
    for name, _, level in site.critical_levels():
        lines.append(f"flume.gauges.{name}.critical_elevation = "
                     f"{level + FLOOD_MARGIN:.6f}\n")
    (out / "assets.inputs").write_text("".join(lines))
    t0, t1, t2, t3 = site.STAGE_TIMES
    for peak in PEAKS:
        stage = out / f"stage_{peak:g}.txt"
        stage.write_text(
            f"# river level at y = 0: time (s) and surface elevation (m), peak {peak:g} m\n"
            f"{t0:.1f} 0.0\n{t1:.1f} {peak:g}\n{t2:.1f} {peak:g}\n{t3:.1f} 0.0\n")
        (out / f"river_{peak:g}.inputs").write_text(
            f"# written by prepare_scenario_runs.py: river peak {peak:g} m\n"
            f'flume.bc.river.file = "{stage}"\n')
    for t in TABLES:
        shutil.copyfile(HERE / t, out / t)
    deck = SUBSTATION / "inputs_substation"
    pfds = HERE.parent / "DesignStorm" / "rock_valley_ia_pds_inches.csv"
    (out / "outage.inputs").write_text("# written by prepare_scenario_runs.py: site B\n"
                                       "flume.pumps.sump.outage = 3600 7200\n")
    with open(out / "sites.csv", "w", newline="") as f:
        f.write("# written by prepare_scenario_runs.py: two sites of one substation\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["name", "deck", "pfds", "files", "tag_pump"])
        w.writerow(["A", deck, pfds, "", "on"])
        w.writerow(["B", deck, pfds, "outage.inputs", "out"])
    (out / "site_scenarios.csv").write_text(
        "# written by prepare_scenario_runs.py: the design flood at every site\n"
        "name,group,files,storm_ari,storm_duration,storm_start\n"
        "design,design,river_1.7.inputs,25,1,3600\n")
    print(f"prepare_scenario_runs: assets.inputs, river peaks "
          f"{', '.join(f'{p:g}' for p in PEAKS)} m, {', '.join(TABLES)}, sites.csv and "
          f"site_scenarios.csv in {out}")


if __name__ == "__main__":
    main()
