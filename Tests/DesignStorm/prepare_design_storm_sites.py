#!/usr/bin/env python3
"""Run tools/prepare_design_storm.py --sites on two sites, without the network.

    prepare_design_storm_sites.py OUT TOOLS ONE

Two sites (rock_valley and Rock-Valley.2, both at the point of the Rock
Valley, IA file of this folder) each get that file as their pfds.csv, with
the record a download would leave beside it, so the tool keeps them and
fetches nothing. The 25-year 1-hour storm (NRCS) of each site must be byte
for byte the hyetograph of the one-site run ONE (OUT/nrcs_25y_1h of
design_storm_prep), OUT/sites.csv must list both sites with the depth read
from the CSV file by this script, and each pfds.csv must be the file of
this folder unchanged.
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PFDS = HERE / "rock_valley_ia_pds_inches.csv"
LAT, LON = "43.2050", "-96.2950"
SITES = ("rock_valley", "Rock-Valley.2")
URL = ("https://hdsc.nws.noaa.gov/cgi-bin/new/fe_text_mean.csv"
       f"?lat={LAT}&lon={LON}&data=depth&units=english&series=pds")


def depth_in(row, ari):
    aris = None
    for line in PFDS.read_text().splitlines():
        if line.startswith("by duration for ARI (years):"):
            aris = [float(c) for c in line.split(",")[1:]]
        elif line.startswith(row + ":,"):
            return float(line.split(",")[1:][aris.index(ari)])
    sys.exit(f"FAIL: {PFDS}: no row {row}")


def main():
    out, tools, one = (Path(p).resolve() for p in sys.argv[1:4])
    for name in SITES:
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        (d / "pfds.csv").write_bytes(PFDS.read_bytes())
        (d / "pfds.csv.request.json").write_text(json.dumps(
            {"request": {"lat": LAT, "lon": LON, "data": "depth", "units": "english",
                         "series": "pds"}, "url": URL}, indent=1))
    sites = out / "sites_in.csv"
    sites.write_text("name,lon,lat\n" + "".join(f"{n},{LON},{LAT}\n" for n in SITES))
    subprocess.run([sys.executable, str(tools / "prepare_design_storm.py"), "--sites",
                    str(sites), "--download", "--ari", "25", "--duration", "1",
                    "--out", str(out)], check=True)
    errors = []
    want = (one / "hyetograph.txt").read_bytes()
    for name in SITES:
        if (out / name / "hyetograph.txt").read_bytes() != want:
            errors.append(f"{name}: hyetograph.txt is not that of {one}")
        if (out / name / "pfds.csv").read_bytes() != PFDS.read_bytes():
            errors.append(f"{name}: pfds.csv changed")
    rows = list(csv.DictReader((out / "sites.csv").open()))
    d = depth_in("60-min", 25)
    got = [(r["name"], r["lat"], r["lon"], float(r["depth_in"]), r["pfds_source"])
           for r in rows]
    expect = [(n, LAT, LON, d, "kept") for n in SITES]
    print(f"sites.csv: {got}")
    if got != expect:
        errors.append(f"sites.csv: {got}, expected {expect}")
    if errors:
        sys.exit("FAIL: " + "; ".join(errors))
    print("PASS")


if __name__ == "__main__":
    main()
