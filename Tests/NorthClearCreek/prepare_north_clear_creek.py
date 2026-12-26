#!/usr/bin/env python3
"""Write the North Clear Creek case: the basin of USGS gauge 06718550,
North Clear Creek above mouth near Black Hawk, Colorado, under the storm
of September 2013 (README.md).

    prepare_north_clear_creek.py --data DIR --out DIR [--download]
                                 [--window peak|storm | --start TIME --end TIME]
                                 [--soil-water [--capacity drainable|porosity]
                                  [--capacity-factor F] [--initial-saturation S]
                                  [--percolation P] [--return-time K] [--deep-fraction D]]
                                 [--stream-area KM2 [--breach-streams]
                                  [--stream-manning N] [--stream-slopes]]
                                 [--conductivity texture|ssurgo] [--ssurgo-tables DIR]

The workflow, the files it writes and every option are those of the Bear
Creek case (tools/flume_prep/gauged_basin.py); this script gives it the
site: the grid the data are prepared on (880 x 550 cells of 30 m in UTM
zone 13N), the gauge, and a run domain that starts on the south face of
the gauge's row, so FLUME's out_south is the discharge at the gauge. The
creek runs south-south-east at the gauge and part of its basin lies east
of it, so the east face of Bear Creek cannot be used here. The few basin
cells south of that row (hillside beside the creek, at most
max_cut_cells) are left out of the run; case.txt counts them.

Needs numpy, rasterio, pyproj, shapely and the tools of the repository.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from flume_prep import gauged_basin  # noqa: E402

SITE = dict(
    prog="prepare_north_clear_creek.py",
    crs="EPSG:26913",              # UTM zone 13N, NAD83
    x0=442100.0, y0=4398100.0, nx=880, ny=550, cell=30.0,
    site="USGS-06718550",          # North Clear Creek above mouth near Black Hawk, CO
    usgs_area_mi2=60.0,            # drainage area of the gauge (NWIS site file)
    min_basin_km2=140.0,           # the snapped outlet must drain at least this
    gauge="black_hawk", outlet="south",
    max_cut_cells=25,              # basin cells south of the gauge's row
    manning_table=HERE / "manning_nlcd.csv")

if __name__ == "__main__":
    gauged_basin.run_case(SITE)
