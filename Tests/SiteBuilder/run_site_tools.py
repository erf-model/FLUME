#!/usr/bin/env python3
"""Lay out the run of Tests/SiteBuilder with the tools alone
(Tests/SiteBuilder/README.md).

usage: run_site_tools.py <tools directory> <case directory> <out directory>
                         [outflow width | gauge]

Runs tools/prepare_site.py on rivers.geojson, then tools/prepare_gauges.py
with the grid options of the commands.txt and the sites.txt it wrote, on
the synthetic GEOGLOWS records of data/geoglows, and joins site.inputs and
gauges.inputs into <out>/run.inputs. No value passes by hand from one tool
to the next. With an outflow width (m) prepare_site.py gets --outflow-width.
With `gauge` it gets --gauges-source usgs on the synthetic USGS files of
data/usgs-gauges (search 0 m about the domain, the period of the run), and
prepare_gauges.py reads the gauge records of data/usgs.
"""
import shlex
import shutil
import subprocess
import sys
from pathlib import Path


def tool(*argv):
    r = subprocess.run([sys.executable, *map(str, argv)], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True)
    print(r.stdout, end="")
    if r.returncode != 0:
        sys.exit(f"run_site_tools.py: {Path(argv[0]).name} failed")


def main():
    tools, case, out = (Path(v).resolve() for v in sys.argv[1:4])
    mode = sys.argv[4] if len(sys.argv) > 4 else ""
    if mode == "gauge":
        extra = ("--gauges-source", "usgs", "--gauge-search", 0, "--gauge-period",
                 "2024-06-22T00:00", "2024-06-22T01:00", "--data", case / "data")
    else:
        extra = ("--outflow-width", mode) if mode else ()
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    tool(tools / "prepare_site.py", "--crs", "EPSG:26914", "--cell", 5, "--margin", 100,
         "--site", 720000, 4787000, "--rivers", case / "rivers.geojson",
         "--outflow-slope", 0.005, *extra, "--out", out / "site")
    grid = shlex.split([s for s in (out / "site" / "commands.txt").read_text().splitlines()
                        if s.startswith("--crs")][0])
    tool(tools / "prepare_gauges.py", *grid, "--start", "2024-06-22T00:00",
         "--end", "2024-06-22T01:00", "--sites", out / "site" / "sites.txt",
         "--data", case / "data", "--out", out / "gauges")
    (out / "run.inputs").write_text((out / "site" / "site.inputs").read_text()
                                    + (out / "gauges" / "gauges.inputs").read_text())
    print(f"run_site_tools.py: {out / 'run.inputs'}")


if __name__ == "__main__":
    main()
