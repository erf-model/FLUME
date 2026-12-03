#!/usr/bin/env python3
"""Write the two design storms of Tests/DesignStorm with tools/prepare_design_storm.py.

    prepare_design_storm_case.py OUT TOOLS

From the NOAA Atlas 14 files of this folder (Rock Valley, IA):

- OUT/nrcs_25y_1h: the 25-year 1-hour storm, NRCS nested distribution
  (NEH 630.0407), 6-minute steps;
- OUT/atlas14_100y_24h: the 100-year 24-hour storm, Atlas 14 Volume 8
  area 1, first-quartile cases, 50 %, 30-minute steps, from t = 1800 s.

Each is checked here against the Atlas 14 depth read from the CSV file by
this script (not by the tool): the hyetograph, held from one time to the
next, must hold that depth within 1e-9 of it.
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PFDS = HERE / "rock_valley_ia_pds_inches.csv"
TEMPORAL = HERE / "mw_1_24h_temporal.csv"
STORMS = {
    "nrcs_25y_1h": (["--ari", "25", "--duration", "1"], "60-min", 25),
    "atlas14_100y_24h": (["--ari", "100", "--pattern", "atlas14", "--temporal", str(TEMPORAL),
                          "--quartile", "first", "--percent", "50", "--start", "1800"],
                         "24-hr", 100),
}


def atlas14_depth_mm(row, ari):
    """The depth of `row` and `ari` years in the PFDS file, in mm."""
    aris = None
    for line in PFDS.read_text().splitlines():
        if line.startswith("by duration for ARI (years):"):
            aris = [float(c) for c in line.split(",")[1:]]
        elif line.startswith(row + ":,"):
            return float(line.split(",")[1:][aris.index(ari)]) * 25.4
    sys.exit(f"FAIL: {PFDS}: no row {row}")


def hyetograph_depth_mm(path):
    rows = []
    for line in path.read_text().splitlines():
        cells = line.split("#")[0].split()
        if cells:
            rows.append((float(cells[0]), float(cells[1])))
    return sum(r * (t1 - t0) / 3600.0 for (t0, r), (t1, _) in zip(rows, rows[1:])), rows


def main():
    out, tools = Path(sys.argv[1]), Path(sys.argv[2])
    errors = []
    for name, (opts, row, ari) in STORMS.items():
        subprocess.run([sys.executable, str(tools / "prepare_design_storm.py"),
                        "--pfds", str(PFDS), "--out", str(out / name), *opts], check=True)
        got, rows = hyetograph_depth_mm(out / name / "hyetograph.txt")
        want = atlas14_depth_mm(row, ari)
        print(f"{name}: {len(rows)} lines, depth {got:.9g} mm, Atlas 14 {row} "
              f"{ari} years {want:.9g} mm")
        if abs(got - want) > 1e-9 * want:
            errors.append(f"{name}: depth {got!r} mm, expected {want!r} mm")
        if rows[-1][1] != 0.0:
            errors.append(f"{name}: the last rate is {rows[-1][1]!r}, not 0")
    if errors:
        sys.exit("FAIL: " + "; ".join(errors))
    print("PASS")


if __name__ == "__main__":
    main()
